// SPDX-License-Identifier: BSD-3-Clause
// The plane convolution's frames (PlaneConvolution.h): the bleach basis (in use, pending, made ahead on a thread), a frame from it, focus series and drift frames.

#include "imaging/PlaneConvolution.h"
#include "imaging/ImageShift.h"

#include "sample/Sample.h"
#include "motion/Drift.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/KernelSplat.h"

#include "insiliscope/insiliscope.h"
#include "base/AsyncTrash.h"
#include "base/MemoryReport.h"
#include "base/Parallel.h"
#include "base/Timing.h"

#include <algorithm>
#include <cmath>
#include <atomic>
#include <limits>
#include <deque>
#include <set>
#if !defined(__EMSCRIPTEN__)
#include <condition_variable>
#include <thread>
#endif

namespace sim {

namespace {

const double kPi = 3.14159265358979323846;

} // namespace

// ---- Async basis (SetAsyncBasis) -------------------------------------------

namespace {
struct AsyncStoppable
{
   virtual ~AsyncStoppable() = default;
   virtual void Stop() = 0;
};

// Every basis being made, for AsyncBasisShutdown (never destroyed: used from static destructors).
std::mutex& AsyncRegistryMutex()
{
   static std::mutex* m = new std::mutex;
   return *m;
}
std::set<AsyncStoppable*>& AsyncRegistry()
{
   static std::set<AsyncStoppable*>* s = new std::set<AsyncStoppable*>;
   return *s;
}
} // namespace

// The copy of the scene the basis is made on, its thread and its workers (half the cores: the live frames go on).
struct PlaneConvolution::AsyncBasis : AsyncStoppable
{
   std::unique_ptr<PlaneConvolution> scene;
   std::atomic<bool> cancel{false}, done{false};
   unsigned long long inputs = 0, focus = 0;
   bool keepSpectra = false;
   double seconds = 0.0;
#if !defined(__EMSCRIPTEN__)
   ParallelPool pool{BackgroundPriority, std::max(1u, HardwareThreads() / 2)};
   std::thread thread;
#endif
   AsyncBasis()
   {
      std::lock_guard<std::mutex> g(AsyncRegistryMutex());
      AsyncRegistry().insert(this);
   }
   ~AsyncBasis() override
   {
      {
         std::lock_guard<std::mutex> g(AsyncRegistryMutex());
         AsyncRegistry().erase(this);
      }
      Stop();
   }
   void Join()
   {
#if !defined(__EMSCRIPTEN__)
      if (thread.joinable())
         thread.join();
#endif
   }
   void Stop() override
   {
      cancel = true;
      Join();
#if !defined(__EMSCRIPTEN__)
      pool.Shutdown();
#endif
   }
};

void AsyncBasisShutdown()
{
   AsyncTrash::Get().Stop();   // (first, and not under the registry's lock: the bases it holds leave the registry)
   std::lock_guard<std::mutex> g(AsyncRegistryMutex());
   for (AsyncStoppable* a : AsyncRegistry())
      a->Stop();
}

PlaneConvolution::AsyncSlot::AsyncSlot() = default;
PlaneConvolution::AsyncSlot::~AsyncSlot() = default;
PlaneConvolution::AsyncSlot::AsyncSlot(const AsyncSlot&) {}
PlaneConvolution::AsyncSlot& PlaneConvolution::AsyncSlot::operator=(const AsyncSlot&)
{
   p.reset();
   return *this;
}
PlaneConvolution::AsyncSlot::AsyncSlot(AsyncSlot&&) noexcept = default;
PlaneConvolution::AsyncSlot& PlaneConvolution::AsyncSlot::operator=(AsyncSlot&&) noexcept = default;

void PlaneConvolution::SetAsyncBasis(bool on)
{
#if defined(__EMSCRIPTEN__)
   on = false;
#endif
   asyncOn_ = on;
   if (!on)
      async_.p.reset();
   else
      AsyncTrash::Get().Enable();
}

void PlaneConvolution::InvalidateBleach()
{
   bleachValid_ = false;
   ++basisInputs_;
   if (async_.p)
      async_.p->cancel = true;   // (stale: stopped, and dropped at the next take or start)
}

void PlaneConvolution::StartAsyncBasis(const std::vector<float>& wb)
{
#if defined(__EMSCRIPTEN__)
   (void)wb;
#else
   if (async_.p)
      AsyncTrash::Get().Put(std::shared_ptr<AsyncBasis>(std::move(async_.p)));
   const auto t0 = TimingClock::now();
   std::unique_ptr<AsyncBasis> ab(new AsyncBasis);
   // The copy: without the plane spectra, the bleach channels and the images (its own are new) and the host's parts
   // (accelerator, deferral).
   decltype(cache_) cache;
   std::vector<Channel> bleach;
   PlaneImages images;
   cache.swap(cache_);
   bleach.swap(bleach_);
   std::swap(images, images_);
   ab->scene.reset(new PlaneConvolution(*this));
   cache_.swap(cache);
   bleach_.swap(bleach);
   std::swap(images_, images);
   PlaneConvolution& s = *ab->scene;
   s.cacheBytes_ = 0;
   s.accel_ = nullptr;
   s.defer_ = false;
   s.asyncOn_ = false;
   s.cancel_ = &ab->cancel;
   s.pool_ = &ab->pool;
   ab->inputs = basisInputs_;
   ab->focus = focusSerial_;
   ab->keepSpectra = keepSpectra_;
   AsyncBasis* a = ab.get();
   a->thread = std::thread([a, wb] {
      BackgroundPriority();
      const auto t = TimingClock::now();
      a->scene->SetBleachWeights(wb, false);
      a->scene->kernels_ = std::make_shared<KernelStore>();   // (the take reads the basis, its spectra and images only)
      a->scene->dyes_ = DensityPlanes();
      a->seconds = TimingSince(t);
      a->done.store(true, std::memory_order_release);
   });
   async_.p = std::move(ab);
   TimingLog("wf.basis-async-start", TimingSince(t0));
#endif
}

bool PlaneConvolution::TakeAsyncBasis(bool wait)
{
   AsyncBasis* ab = async_.p.get();
   if (!ab)
      return false;
   if (ab->inputs != basisInputs_ || ab->cancel)
   {
      AsyncTrash::Get().Put(std::shared_ptr<AsyncBasis>(std::move(async_.p)));
      return false;
   }
   if (!wait && !ab->done.load(std::memory_order_acquire))
      return false;
   const auto t0 = TimingClock::now();
   ab->Join();
   PlaneConvolution& s = *ab->scene;
   if (!s.bleachValid_)
   {
      async_.p.reset();
      return false;
   }
   ++imagesVersion_;
   for (Channel& c : bleach_)
      DropChannel(c);
   bleach_ = std::move(s.bleach_);
   groupDose_ = std::move(s.groupDose_);
   cellChannel_ = std::move(s.cellChannel_);
   channelMax_ = std::move(s.channelMax_);
   cheb_ = s.cheb_;
   doseMax_ = s.doseMax_;
   wbRef_ = std::move(s.wbRef_);
   lwRef_ = std::move(s.lwRef_);
   chebRef_ = s.chebRef_;
   wbRefMax_ = s.wbRefMax_;
   spanTau_ = s.spanTau_;
   rateBinMax_ = std::move(s.rateBinMax_);
   basisRates_ = std::move(s.basisRates_);
   ++basisSerial_;   // (a DecayAnchor of the basis used meanwhile is stale)
   bleachValid_ = true;
   // Its plane spectra (keyed by its channels' versions, new), and its images unless the scene refocused or moved since.
   const unsigned long long stamp = ++cacheClock_;
   for (auto& kv : s.cache_)
   {
      CacheEntry& e = cache_[kv.first];
      cacheBytes_ += kv.second.spec.size() * sizeof(cfloat);
      e.spec.swap(kv.second.spec);
      e.used = stamp;
   }
   s.cache_.clear();
   const bool sameImages =
      ab->focus == focusSerial_ && ab->keepSpectra == keepSpectra_ && s.images_.bleach.size() == bleach_.size();
   if (sameImages)
   {
      images_.bleach = std::move(s.images_.bleach);
      images_.specBleach = std::move(s.images_.specBleach);
   }
   else if (haveSpec_ && psf_ && !defer_)
      MakeBleachImages();
   TrimCache(stamp);
   const std::string what = std::to_string(bleach_.size()) + (cheb_ ? " cheb" : " groups") + ", made in " +
                            std::to_string(static_cast<int>(ab->seconds * 1000.0)) + " ms" +
                            (sameImages ? "" : ", images made again");
   AsyncTrash::Get().Put(std::shared_ptr<AsyncBasis>(std::move(async_.p)));   // (its copy of the scene)
   TimingLog("wf.basis-async-take", TimingSince(t0), what.c_str());
   return true;
}

// ---- Bleaching -----------------------------------------------------------------

void PlaneConvolution::IndexFrameDoses()
{
   dDLevels_.clear();
   dDLevel_.clear();
   std::vector<float> levels(dD_.begin(), dD_.end());
   std::sort(levels.begin(), levels.end());
   levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
   if (levels.size() > kMaxDoseLevels)
      return;
   dDLevels_ = levels;
   dDLevel_.resize(dD_.size());
   for (size_t i = 0; i < dD_.size(); ++i)
      dDLevel_[i] = static_cast<uint16_t>(std::lower_bound(levels.begin(), levels.end(), dD_[i]) - levels.begin());
}

void PlaneConvolution::FreshBleachWeights(double framesBefore, std::vector<float>& wb) const
{
   wb.resize(dD_.size());
   const double B = spec_.phot.photonBudget;
   if (dDLevel_.size() == dD_.size() && !dDLevels_.empty())
   {
      // The same expression per column as below, evaluated once per distinct
      // dose (dDLevels_[dDLevel_[i]] == dD_[i] exactly).
      std::vector<float> perLevel(dDLevels_.size());
      for (size_t l = 0; l < dDLevels_.size(); ++l)
         perLevel[l] = static_cast<float>(
            WidefieldBleachingPhotons(spec_.eta, B, framesBefore * dDLevels_[l], dDLevels_[l]));
      for (size_t i = 0; i < dD_.size(); ++i)
         wb[i] = perLevel[dDLevel_[i]];
      return;
   }
   for (size_t i = 0; i < dD_.size(); ++i)
      wb[i] = static_cast<float>(WidefieldBleachingPhotons(spec_.eta, B, framesBefore * dD_[i], dD_[i]));
}

namespace {

// Chebyshev coefficients (y in [-1, 1]) of exp(-tau (y + 1) / 2), n terms,
// by interpolation at the Chebyshev nodes.
std::vector<double> ChebExp(double tau, unsigned n)
{
   std::vector<double> c(n, 0.0);
   for (unsigned j = 0; j < n; ++j)
   {
      double s = 0.0;
      for (unsigned k = 0; k < n; ++k)
      {
         const double th = kPi * (k + 0.5) / n;
         s += std::exp(-tau * (std::cos(th) + 1.0) / 2.0) * std::cos(j * th);
      }
      c[j] = (j == 0 ? 1.0 : 2.0) * s / n;
   }
   return c;
}

// The terms of a Chebyshev basis that holds exp(-tau (y + 1) / 2) to 1e-6 (the dropped coefficients' sum bounds the
// error; BleachCoefficients checks to 1e-5 of the largest weight): 3 .. kChebTerms. 5 terms hold to tau ~ 0.5, 6 to 1,
// 8 to 2, 12 to ~9.
unsigned ChebTermsFor(double tau, double tol = PlaneConvolution::kBasisTolerance)
{
   const std::vector<double> c = ChebExp(std::max(0.0, tau), 2 * PlaneConvolution::kChebTerms);
   double tail = 0.0;   // sum of |c_j|, j >= m
   unsigned m = static_cast<unsigned>(c.size());
   while (m > 3 && tail + std::fabs(c[m - 1]) <= tol)
      tail += std::fabs(c[--m]);
   return std::min(m, PlaneConvolution::kChebTerms);
}

} // namespace

void PlaneConvolution::BuildBleachChannels(const std::vector<float>& wb, bool single)
{
   for (Channel& c : bleach_)
      DropChannel(c);
   bleach_.clear();
   groupDose_.clear();
   cellChannel_.clear();
   channelMax_.clear();
   cheb_ = false;
   doseMax_ = 0.0f;
   ++basisSerial_;
   chebRef_ = 0;
   wbRefMax_ = 0.0;
   spanTau_ = 0.0;
   rateBinMax_.clear();
   wbRef_ = wb;
   const size_t n = wb.size();
   // The rates: SetWeightRates' (one per weight), else the frame dose (banded weights: per band, the same cells;
   // mapped weights: their cells').
   const bool hostRates = weightRates_ && weightRates_->size() == n;
   basisRates_ = hostRates ? weightRates_ : nullptr;
   if (dyes_.nBleaching == 0)
      return;
   if (!basisRates_ && weightMap_)
   {
      // (A uniform frame dose -- the mapped scenes' flat illumination -- for every entry, the lattice's nodes beyond the
      // grid too: one group.)
      const bool uniform = !dD_.empty() && std::all_of(dD_.begin(), dD_.end(), [&](float v) { return v == dD_[0]; });
      auto d = std::make_shared<std::vector<float>>(n, uniform ? dD_[0] : 0.0f);
      const size_t nw = weightMap_->count;
      for (size_t c = 0; !uniform && c < dD_.size() && c < weightMap_->tile.size(); ++c)
         for (size_t b = 0; weightMap_->tile[c] + nw * b < n; ++b)
            (*d)[weightMap_->tile[c] + nw * b] = dD_[c];
      basisRates_ = d;
   }
   // A group: a rate; single: one for every weight.
   auto groupOf = [&](size_t i) { return single ? 0.0f : RateOf(i); };
   std::vector<float> groups;
   for (size_t i = 0; i < n; ++i)
   {
      if (wb[i] == 0.0f)
         continue;
      doseMax_ = std::max(doseMax_, RateOf(i));
      if (groups.size() <= kMaxGroups && std::find(groups.begin(), groups.end(), groupOf(i)) == groups.end())
         groups.push_back(groupOf(i));
   }
   if (groups.size() <= kMaxGroups)
   {
      std::sort(groups.begin(), groups.end());
      for (float g : groups)
         groupDose_.push_back(g);   // (per channel)
      for (float g : groups)
      {
         Channel c;
         c.pop = 0;
         c.mapped = weightMap_ != nullptr;
         c.weight.assign(n, 0.0f);
         for (size_t i = 0; i < n; ++i)
            if (wb[i] != 0.0f && groupOf(i) == g)
               c.weight[i] = wb[i];
         if (c.mapped)
            LogWeights(c);
         c.version = NextSerial();
         bleach_.push_back(std::move(c));
      }
      // Each weight's channel and each channel's largest |weight| (the first
      // in index order), as BleachCoefficients would find them.
      cellChannel_.assign(n, -1);
      channelMax_.assign(bleach_.size(), 0);
      for (size_t i = 0; i < n; ++i)
         for (size_t g = 0; g < bleach_.size(); ++g)
            if (bleach_[g].weight[i] != 0.0f)
            {
               cellChannel_[i] = static_cast<int32_t>(g);
               if (std::fabs(bleach_[g].weight[i]) > std::fabs(bleach_[g].weight[channelMax_[g]]))
                  channelMax_[g] = i;
               break;
            }
      return;
   }
   cheb_ = true;
   // (Rates: the terms the host's decay span needs at the largest rate; few for a slow bleach, and every term is an
   // image to make at each refocus.)
   const unsigned terms = hostRates ? ChebTermsFor(rateTau_ * doseMax_, basisTol_) : kChebTerms;
   spanTau_ = hostRates ? rateTau_ * doseMax_ : 0.0;
   for (unsigned j = 0; j < terms; ++j)
   {
      Channel c;
      c.pop = 0;
      c.mapped = weightMap_ != nullptr;
      c.cheb = static_cast<int>(j);
      c.weight.assign(n, 0.0f);
      c.version = NextSerial();
      bleach_.push_back(std::move(c));
   }
   // The entry the coefficients read the decay from (BleachCoefficients): the largest weight x rate (the largest-rate
   // entries may be all but bleached, their weights denormal floats); and for RenderDecayed the largest weight and each
   // rate bin's.
   chebRef_ = n;
   double best = 0.0;
   rateBinMax_.assign(kRateBins, 0.0);
   for (size_t i = 0; i < n; ++i)
   {
      const double m = static_cast<double>(wb[i]) * RateOf(i);
      if (m > best)
      {
         best = m;
         chebRef_ = i;
      }
      const double w = std::fabs(static_cast<double>(wb[i]));
      wbRefMax_ = std::max(wbRefMax_, w);
      const double u = doseMax_ > 0.0f ? std::max(0.0, static_cast<double>(RateOf(i))) / doseMax_ : 0.0;
      const size_t bin = std::min<size_t>(kRateBins - 1, static_cast<size_t>(u * kRateBins));
      rateBinMax_[bin] = std::max(rateBinMax_[bin], w);
   }
   if (weightMap_)
   {
      lwRef_.resize(n);
      for (size_t i = 0; i < n; ++i)
         lwRef_[i] = wb[i] > 0.0f ? static_cast<float>(std::log(static_cast<double>(wb[i])))
                                  : -std::numeric_limits<float>::infinity();
   }
   for (size_t i = 0; i < n; ++i)
   {
      if (wb[i] == 0.0f)
         continue;
      const double y = 2.0 * RateOf(i) / doseMax_ - 1.0;
      double t0 = 1.0, t1 = y;
      for (unsigned j = 0; j < terms; ++j)
      {
         const double tj = j == 0 ? t0 : (j == 1 ? t1 : 0.0);
         double v = tj;
         if (j >= 2)
         {
            v = 2.0 * y * t1 - t0;
            t0 = t1;
            t1 = v;
         }
         bleach_[j].weight[i] = static_cast<float>(wb[i] * v);
      }
   }
}

void PlaneConvolution::SetBleachWeights(const std::vector<float>& wb, bool single)
{
   ++imagesVersion_;
   BuildBleachChannels(wb, single);
   bleachValid_ = true;
   if (!haveSpec_ || !psf_ || defer_)
      return;
   MakeBleachImages();
}

void PlaneConvolution::MakeBleachImages()
{
   std::vector<const Channel*> chans;
   for (const Channel& c : bleach_)
      chans.push_back(&c);
   if (accel_ && !keepSpectra_)
   {
      std::vector<std::vector<float>> imgs;
      if (AccelImages(plan_, chans, imgs))
      {
         images_.bleach = std::move(imgs);
         return;
      }
   }
   if (!Streaming())
      FillSpectra(chans, {&plan_});
   images_.bleach.resize(bleach_.size());
   images_.specBleach.assign(keepSpectra_ ? bleach_.size() : 0, std::vector<cfloat>());
   for (size_t j = 0; j < bleach_.size(); ++j)
      ChannelImage(bleach_[j], plan_, images_.bleach[j], keepSpectra_ ? &images_.specBleach[j] : nullptr);
}

bool PlaneConvolution::PrefetchTiles(SampleSource& src, double marginUm, double budgetMs)
{
   if (!haveSpec_ || !tiles_)
      return true;
   DensityGridSpec column = rect_;
   column.zMinUm = kColumnMinUm;
   column.zMaxUm = kColumnMaxUm;
   const int bMask = spec_.bleachingMask >= 0 ? spec_.bleachingMask : src.BleachingMask();
   const int pMask = spec_.persistentMask >= 0 ? spec_.persistentMask : src.PersistentMask();
   return tiles_->Prefetch(src, column, spec_.worldVersion, bMask, pMask, marginUm, budgetMs);
}

bool PlaneConvolution::RefocusBleachImages(unsigned long long serial)
{
   if (!bleachValid_ || serial != basisSerial_ || !haveSpec_ || !psf_ || defer_)
      return false;
   ++imagesVersion_;
   MakeBleachImages();
   return true;
}

bool PlaneConvolution::BleachCoefficients(const std::vector<float>& wb, std::vector<double>& a) const
{
   a.clear();
   if (!bleachValid_ || wb.size() != wbRef_.size())
      return false;
   if (bleach_.empty())
      return true; // no bleaching dyes: the weights draw nothing
   const size_t n = wb.size();
   a.assign(bleach_.size(), 0.0);
   const bool indexed = !cheb_ && cellChannel_.size() == n && channelMax_.size() == bleach_.size();
   if (indexed)
   {
      for (size_t g = 0; g < bleach_.size(); ++g)
      {
         const std::vector<float>& phi = bleach_[g].weight;
         const size_t iMax = channelMax_[g];
         a[g] = phi[iMax] != 0.0f ? static_cast<double>(wb[iMax]) / phi[iMax] : 0.0;
      }
   }
   else if (!cheb_)
   {
      for (size_t g = 0; g < bleach_.size(); ++g)
      {
         const std::vector<float>& phi = bleach_[g].weight;
         size_t iMax = 0;
         for (size_t i = 1; i < n; ++i)
            if (std::fabs(phi[i]) > std::fabs(phi[iMax]))
               iMax = i;
         a[g] = phi[iMax] != 0.0f ? static_cast<double>(wb[iMax]) / phi[iMax] : 0.0;
      }
   }
   else
   {
      // exp(-tau x), x = dD (rate) / doseMax, tau from the entry whose weight moves the most (chebRef_), at its own
      // rate.
      const size_t iRef = chebRef_;
      if (iRef >= n)
         return false;
      const double r = static_cast<double>(wb[iRef]) / wbRef_[iRef];
      if (!(r > 0.0))
         return false;
      a = ChebExp(-std::log(r) * doseMax_ / RateOf(iRef), static_cast<unsigned>(bleach_.size()));
      for (size_t j = coefTerms_; j < a.size(); ++j)
         a[j] = 0.0;   // (a basis still being made: its first terms, checked below like the whole one)
   }
   float wMax = 0.0f;
   for (float v : wb)
      wMax = std::max(wMax, std::fabs(v));
   // (the default tolerance: 1e-5, as before it was a setting; a looser one: twice it)
   const double tol = (basisTol_ > kBasisTolerance ? 2.0 * basisTol_ : 1e-5) * std::max(static_cast<double>(wMax), 1e-30);
   if (indexed)
   {
      // Disjoint supports: the sum has one term (the others add 0).
      for (size_t i = 0; i < n; ++i)
      {
         const int32_t g = cellChannel_[i];
         const double v = g < 0 ? 0.0 : a[static_cast<size_t>(g)] * bleach_[static_cast<size_t>(g)].weight[i];
         if (std::fabs(wb[i] - v) > tol)
            return false;
      }
      return true;
   }
   // (Each entry its own; a drifting movie asks per population and frame: on all cores. A nested call runs serially.)
   constexpr size_t kRun = 1 << 14;
   std::atomic<bool> off{ false };
   ParallelFor(static_cast<unsigned>((n + kRun - 1) / kRun), [&](unsigned c) {
      if (off.load(std::memory_order_relaxed))
         return;
      const size_t e = std::min(n, (static_cast<size_t>(c) + 1) * kRun);
      for (size_t i = static_cast<size_t>(c) * kRun; i < e; ++i)
      {
         double v = 0.0;
         for (size_t j = 0; j < bleach_.size(); ++j)
            v += a[j] * bleach_[j].weight[i];
         if (std::fabs(wb[i] - v) > tol)
         {
            off.store(true, std::memory_order_relaxed);
            return;
         }
      }
   });
   return !off.load();
}

bool PlaneConvolution::ScalarOfBleaching(const std::vector<float>& wb, double& c) const
{
   std::vector<double> a;
   if (!BleachCoefficients(wb, a) || a.size() > 1)
      return false;
   c = a.empty() ? 0.0 : a[0];
   return true;
}

std::vector<double> PlaneConvolution::AnchorCoefficients() const
{
   std::vector<double> a(bleach_.size(), cheb_ ? 0.0 : 1.0);
   if (cheb_ && !a.empty())
      a[0] = 1.0;
   return a;
}

void PlaneConvolution::NewBasis(const std::vector<float>& wb)
{
   // Not a combination of the basis: a new one (every channel's image; with host rates a new pose's first: wb alone).
   const auto t0 = TimingClock::now();
   const bool single = weightRates_ && !bleachValid_;
   SetBleachWeights(wb, single);
   lastFast_ = false;
   TimingLog(single ? "wf.basis-single" : "wf.basis", TimingSince(t0),
             (std::to_string(bleach_.size()) + (cheb_ ? " cheb" : " groups")).c_str());
}

bool PlaneConvolution::FitBasis(const std::vector<float>& wb, std::vector<double>& a)
{
   TakeAsyncBasis(false);   // (one made: its anchor is before this frame)
   if (!BleachCoefficients(wb, a))
      return TakeAsyncBasis(true) && BleachCoefficients(wb, a);
   // Late in a Chebyshev basis' span: the next one, anchored here, made meanwhile.
   if (asyncOn_ && cheb_ && spanTau_ > 0.0 && !async_.p && chebRef_ < wb.size() && !defer_)
   {
      const double r = static_cast<double>(wb[chebRef_]) / wbRef_[chebRef_];
      if (r > 0.0 && -std::log(r) * doseMax_ / RateOf(chebRef_) > kPrebuildAt * spanTau_)
         StartAsyncBasis(wb);
   }
   return true;
}

void PlaneConvolution::RenderFrame(const std::vector<float>& wb, std::vector<float>& cam)
{
   std::vector<double> a;
   lastFast_ = true;
   if (!FitBasis(wb, a))
   {
      NewBasis(wb);
      a = AnchorCoefficients();
   }
   images_.Render(a, cam);
}

void PlaneConvolution::RenderExact(const std::vector<float>& wb, std::vector<float>& cam)
{
   std::vector<double> a;
   lastFast_ = true;
   if (!BleachCoefficients(wb, a))
   {
      const auto t0 = TimingClock::now();
      SetBleachWeights(wb, true);
      lastFast_ = false;
      TimingLog("wf.basis-single", TimingSince(t0), "exact frame");
      a = AnchorCoefficients();
   }
   images_.Render(a, cam);
}

void PlaneConvolution::SwapBasis(BasisParts& b)
{
   std::swap(bleach_, b.bleach);
   std::swap(groupDose_, b.groupDose);
   std::swap(cellChannel_, b.cellChannel);
   std::swap(channelMax_, b.channelMax);
   std::swap(bleachValid_, b.valid);
   std::swap(cheb_, b.cheb);
   std::swap(doseMax_, b.doseMax);
   std::swap(wbRef_, b.wbRef);
   std::swap(lwRef_, b.lwRef);
   std::swap(chebRef_, b.chebRef);
   std::swap(wbRefMax_, b.wbRefMax);
   std::swap(spanTau_, b.spanTau);
   std::swap(rateBinMax_, b.rateBinMax);
   std::swap(basisRates_, b.basisRates);
   std::swap(images_.bleach, b.images);
}

double PlaneConvolution::ChebTau(const std::vector<float>& wb) const
{
   if (!bleachValid_ || !cheb_ || chebRef_ >= wb.size() || chebRef_ >= wbRef_.size() || !(wbRef_[chebRef_] > 0.0f))
      return -1.0;
   const double r = static_cast<double>(wb[chebRef_]) / wbRef_[chebRef_];
   return r > 0.0 ? -std::log(r) * doseMax_ / RateOf(chebRef_) : -1.0;
}

void PlaneConvolution::StartPending(const std::vector<float>& wb)
{
   // BuildBleachChannels on an empty basis swapped in (it reads the scene's rates, map and doses), then swapped out.
   const unsigned long long serial = basisSerial_;
   pending_ = Pending();
   SwapBasis(pending_.b);
   BuildBleachChannels(wb, false);
   bleachValid_ = true;
   SwapBasis(pending_.b);
   basisSerial_ = serial;   // (the basis in use is still the one its DecayAnchors read)
   pending_.b.images.assign(pending_.b.bleach.size(), std::vector<float>());
   pending_.active = true;
   pending_.inputs = basisInputs_;
   pending_.focus = focusSerial_;
}

void PlaneConvolution::MakePendingImage(size_t maxPlanes)
{
   if (!pending_.active || pending_.made >= pending_.b.bleach.size())
      return;
   const auto t0 = TimingClock::now();
   const size_t j = pending_.made;
   if (pending_.prepared)
      SwapPreparedInputs();
   SwapBasis(pending_.b);
   bool done = true;
   if (haveSpec_ && psf_)
   {
      // (The image's partial sums kept between calls: a few planes per frame, the same bits as one call. A scene that
      // keeps its spectra makes those of the planes this step adds first.)
      if (!Streaming())
         FillStepSpectra(bleach_[j], plan_, pending_.job, maxPlanes);
      done = ChannelImageStep(bleach_[j], plan_, pending_.job, maxPlanes);
      if (done)
      {
         ChannelImageFinish(pending_.job, images_.bleach[j], nullptr);
         pending_.job = ChannelJob();
      }
   }
   SwapBasis(pending_.b);
   if (pending_.prepared)
      SwapPreparedInputs();
   if (!done)
   {
      TimingLog("wf.basis-progressive", TimingSince(t0),
                (std::to_string(pending_.made) + " / " + std::to_string(pending_.b.bleach.size()) + ", part").c_str());
      return;
   }
   ++pending_.made;
   TimingLog("wf.basis-progressive", TimingSince(t0),
             (std::to_string(pending_.made) + " / " + std::to_string(pending_.b.bleach.size())).c_str());
}

void PlaneConvolution::AdoptPending()
{
   TimingLog("wf.basis-progressive-adopt", 0.0, (std::to_string(pending_.b.bleach.size()) + " terms, span tau " +
                                                std::to_string(pending_.b.spanTau)).c_str());
   for (Channel& c : bleach_)
      DropChannel(c);
   SwapBasis(pending_.b);
   pending_ = Pending();
   ++basisSerial_;
   ++imagesVersion_;
}

void PlaneConvolution::RenderOneOff(const std::vector<float>& wb, bool fromPending, std::vector<float>& cam)
{
   if (fromPending)
   {
      // The pending basis at its anchor: its first image alone (AnchorCoefficients: 1, 0, 0, ...).
      std::vector<double> a(pending_.b.bleach.size(), 0.0);
      if (!a.empty())
         a[0] = 1.0;
      if (!pending_.b.cheb)
         std::fill(a.begin(), a.end(), 1.0);
      std::swap(images_.bleach, pending_.b.images);
      images_.Render(a, cam);
      std::swap(images_.bleach, pending_.b.images);
      return;
   }
   // RenderExact's frame (SetBleachWeights(wb, true): its channel images, AnchorCoefficients) on a basis apart.
   const auto t0 = TimingClock::now();
   const unsigned long long serial = basisSerial_;
   BasisParts one;
   SwapBasis(one);
   BuildBleachChannels(wb, true);
   bleachValid_ = true;
   images_.bleach.assign(bleach_.size(), std::vector<float>());
   if (haveSpec_ && psf_)
      for (size_t j = 0; j < bleach_.size(); ++j)
         ChannelImage(bleach_[j], plan_, images_.bleach[j], nullptr);
   images_.Render(AnchorCoefficients(), cam);
   for (Channel& c : bleach_)
      DropChannel(c);
   SwapBasis(one);
   basisSerial_ = serial;
   TimingLog("wf.basis-single", TimingSince(t0), "one-off");
}

void PlaneConvolution::SwapPreparedInputs()
{
   std::swap(weightBands_, pending_.bands);
   std::swap(weightMap_, pending_.map);
   std::swap(weightRates_, pending_.rates);
   std::swap(rateTau_, pending_.rateTau);
}

bool PlaneConvolution::Prepared(const std::vector<double>& edgesUm, const std::shared_ptr<const BleachWeightMap>& map,
                              const std::shared_ptr<const std::vector<float>>& rates, double windowSec) const
{
   if (!pending_.active || !pending_.prepared || pending_.inputs != basisInputs_ || pending_.focus != focusSerial_ ||
       pending_.windowSec != windowSec)
      return false;
   std::shared_ptr<const BleachWeightMap> m = map && !map->tile.empty() && map->count ? map : nullptr;
   std::shared_ptr<const std::vector<float>> r = rates && !rates->empty() ? rates : nullptr;
   return pending_.bands == edgesUm && (pending_.map == m || (m && pending_.map && *m == *pending_.map)) &&
          (pending_.rates == r || (r && pending_.rates && *r == *pending_.rates));
}

void PlaneConvolution::PrepareNext(const std::vector<double>& edgesUm, std::shared_ptr<const BleachWeightMap> map,
                                 std::shared_ptr<const std::vector<float>> rates, double tauPerRate,
                                 const std::vector<float>& wb, double windowSec)
{
   if (Prepared(edgesUm, map, rates, windowSec) || defer_ || accel_ || keepSpectra_ || asyncOn_)
      return;
   if (map && (map->tile.empty() || map->count == 0))
      map.reset();
   if (rates && rates->empty())
      rates.reset();
   // StartPending with the window's inputs in the scene's place (it resets pending_: the inputs are held aside).
   std::vector<double> bands = edgesUm;
   double tau = tauPerRate;
   std::swap(weightBands_, bands);
   std::swap(weightMap_, map);
   std::swap(weightRates_, rates);
   std::swap(rateTau_, tau);
   StartPending(wb);
   // The scene's own back; pending_ holds the window's.
   std::swap(weightBands_, bands);
   std::swap(weightMap_, map);
   std::swap(weightRates_, rates);
   std::swap(rateTau_, tau);
   pending_.prepared = true;
   pending_.bands = std::move(bands);
   pending_.map = std::move(map);
   pending_.rates = std::move(rates);
   pending_.rateTau = tau;
   pending_.windowSec = windowSec;
   TimingLog("wf.basis-prepare", 0.0, (std::to_string(pending_.b.bleach.size()) + " terms").c_str());
}

bool PlaneConvolution::AdoptPrepared(const std::vector<double>& edgesUm,
                                   const std::shared_ptr<const BleachWeightMap>& map,
                                   const std::shared_ptr<const std::vector<float>>& rates, double tauPerRate,
                                   double windowSec)
{
   if (!Prepared(edgesUm, map, rates, windowSec) || pending_.rateTau != tauPerRate)
      return false;
   const auto t0 = TimingClock::now();
   const size_t left = pending_.b.bleach.size() - pending_.made;
   while (pending_.made < pending_.b.bleach.size())
      MakePendingImage();
   SwapPreparedInputs();   // the window's inputs are the scene's now (no InvalidateBleach: its basis comes with them)
   AdoptPending();
   TimingLog("wf.basis-prepared-taken", TimingSince(t0), (std::to_string(left) + " images left to make").c_str());
   return true;
}

void PlaneConvolution::RenderFrameProgressive(const std::vector<float>& wb, std::vector<float>& cam)
{
   lastFast_ = true;
   if (defer_ || accel_ || keepSpectra_ || asyncOn_)
   {
      RenderFrame(wb, cam);   // (the hosts that make their images elsewhere)
      return;
   }
   if (pending_.active && (pending_.inputs != basisInputs_ || pending_.focus != focusSerial_))
   {
      TimingLog("wf.basis-progressive-drop", 0.0, pending_.inputs != basisInputs_ ? "inputs" : "focus");
      pending_ = Pending();   // (made for other inputs or another focus)
   }
   std::vector<double> a;
   bool held = BleachCoefficients(wb, a);
   if (successorOnly_ && stepBasis_ && !held && !(pending_.active && pending_.made == pending_.b.bleach.size()))
   {
      // A plain scene after a step (2026-11-30, the user's choice: the whole basis in the frame after a step was
      // ~0.6-0.9 s in the viewer): a basis anchored here, its first image this frame's; the frames after it from the
      // images made so far while those hold the weights to the basis' tolerance (the first terms of the same
      // expansion: right after the anchor two do), another whole image where they do not, and
      // kStepPlanesPerFrame planes of the rest per frame. The frames are within that tolerance of the whole basis',
      // not bit for bit, and depend on how many frames were drawn since the step.
      lastFast_ = false;
      auto partial = [&]() {
         if (!pending_.active || !pending_.b.cheb || pending_.prepared || pending_.made == 0)
            return false;
         SwapBasis(pending_.b);
         coefTerms_ = pending_.made;
         const bool ok = BleachCoefficients(wb, a);
         coefTerms_ = ~size_t(0);
         SwapBasis(pending_.b);
         return ok;
      };
      // (whether the pending basis, were it whole, holds these weights: its weights say, the images are not read)
      auto whole = [&]() {
         if (!pending_.active || !pending_.b.cheb || pending_.prepared)
            return false;
         std::vector<double> all;
         SwapBasis(pending_.b);
         const bool ok = BleachCoefficients(wb, all);
         SwapBasis(pending_.b);
         return ok;
      };
      if (!whole())
      {
         // (none, or one anchored elsewhere or under other weights: a new one here)
         StartPending(wb);
         if (!pending_.b.cheb)
         {
            pending_ = Pending();
            RenderFrame(wb, cam);   // (dose groups need all their images)
            return;
         }
      }
      // (kRest: the rest of an image begun a few planes at a time; not the default "all", whose sum with the planes
      // done overflows in ChannelImageStep)
      constexpr size_t kRest = size_t(1) << 30;
      if (pending_.made == 0)
         MakePendingImage(kRest);
      bool ok = partial();
      while (!ok && pending_.made < pending_.b.bleach.size())
      {
         MakePendingImage(kRest);
         ok = partial();
      }
      if (ok && pending_.made < pending_.b.bleach.size())
      {
         std::swap(images_.bleach, pending_.b.images);
         images_.Render(a, cam);
         std::swap(images_.bleach, pending_.b.images);
         MakePendingImage(kStepPlanesPerFrame);
         return;
      }
      if (!ok)
      {
         pending_ = Pending();
         RenderFrame(wb, cam);
         return;
      }
      // (all made: adopted below)
   }
   else if (successorOnly_ && !held && !(pending_.active && pending_.made == pending_.b.bleach.size()))
   {
      // (A plain scene: the basis ended before its successor was made, or another pose or weights: RenderFrame's new
      // basis at once, the partial successor dropped. Made an image per frame instead, as a stepping pattern's state
      // below, a frame would depend on the frames rendered before it: ctest live_scope's replay and recording checks,
      // tried 2026-11-29.)
      pending_ = Pending();
      lastFast_ = false;
      RenderFrame(wb, cam);
      return;
   }
   if (!held && pending_.active && pending_.made == pending_.b.bleach.size())
   {
      AdoptPending();
      held = BleachCoefficients(wb, a);
   }
   if (held)
   {
      // Late in the span: the successor, an image per frame (a stepping pattern's windowed state, whose frames are few),
      // or kPendingPlanesPerFrame of its planes per frame (2026-11-13: an image per frame was ~100 ms each of a plain
      // WideField's frames, the whole basis at once ~170 ms every ~14 s).
      if (!pending_.active && !windowed_ && cheb_ && spanTau_ > 0.0 && ChebTau(wb) > kPrebuildAt * spanTau_)
         StartPending(wb);
      MakePendingImage(windowed_ ? std::numeric_limits<size_t>::max() : kPendingPlanesPerFrame);
      images_.Render(a, cam);
      return;
   }
   lastFast_ = false;
   if (!pending_.active)
   {
      // A new basis anchored here: a Chebyshev one's first image holds this frame; dose groups (disjoint channels) need
      // all of theirs, made now (RenderFrame's new basis).
      StartPending(wb);
      if (pending_.b.cheb)
      {
         MakePendingImage();
         RenderOneOff(wb, true, cam);
         return;
      }
      while (pending_.made < pending_.b.bleach.size())
         MakePendingImage();
      AdoptPending();
      if (!BleachCoefficients(wb, a))
         a = AnchorCoefficients();
      images_.Render(a, cam);
      return;
   }
   MakePendingImage();
   RenderOneOff(wb, false, cam);
}

void PlaneConvolution::RenderFrameShifted(const std::vector<float>& wb, double dxCells, double dyCells,
                                        std::vector<float>& cam)
{
   std::vector<double> a;
   lastFast_ = true;
   if (!FitBasis(wb, a))
   {
      NewBasis(wb);
      a = AnchorCoefficients();
   }
   RenderBasisShifted(a, dxCells, dyCells, cam);
}

void PlaneConvolution::RenderBasisShifted(const std::vector<double>& a, double dxCells, double dyCells,
                                        std::vector<float>& cam)
{
   // Images made before SetKeepSpectra (or adopted from a series made
   // without it) carry none: make them again, with spectra.
   if (keepSpectra_ && !images_.HasSpectra() && haveSpec_ && psf_ && !defer_)
      ComputeCpuImages();
   if (images_.HasSpectra())
      RenderShiftedImages(images_, nullptr, 0.0, a, dxCells, dyCells, cam);
   else
      images_.Render(a, cam);
}

bool PlaneConvolution::AnchorDecay(const std::vector<float>& wb0, DecayAnchor& an) const
{
   std::vector<double> a;
   if (!cheb_ || bleach_.empty() || !BleachCoefficients(wb0, a))
      return false;
   const size_t iRef = chebRef_;
   const double r = static_cast<double>(wb0[iRef]) / wbRef_[iRef];
   an.serial = basisSerial_;
   an.d0 = -std::log(r) / RateOf(iRef);
   // wb0's largest deviation from the anchor decayed by d0 (the frames carry it, decayed).
   double dev = 0.0;
   for (size_t i = 0; i < wb0.size(); ++i)
      if (wb0[i] != 0.0f || wbRef_[i] != 0.0f)
         dev = std::max(dev, std::fabs(static_cast<double>(wb0[i]) -
                                       static_cast<double>(wbRef_[i]) * std::exp(-an.d0 * RateOf(i))));
   an.dev = dev;
   return true;
}

bool PlaneConvolution::RenderDecayed(const DecayAnchor& an, double k, bool shifted, double dxCells, double dyCells,
                                   std::vector<float>& cam)
{
   if (!cheb_ || !bleachValid_ || bleach_.empty() || an.serial != basisSerial_ || !(doseMax_ > 0.0f))
      return false;
   // The frame's weights are the anchor's at decay d = d0 + k (+ the decayed deviation). The basis holds them when the
   // dropped Chebyshev terms (their coefficients' sum, twice for an interpolant, bounds each weight's error relative to
   // the anchor's) and the deviation stay within BleachCoefficients' tolerance, 1e-5 of the frame's largest weight --
   // from below: each rate bin's largest anchor weight at the bin's top rate, less the deviation.
   const double d = an.d0 + k, x = d * doseMax_;
   const unsigned m = static_cast<unsigned>(bleach_.size());
   const std::vector<double> c = ChebExp(x, 2 * kChebTerms);
   double tail = 0.0;
   for (size_t j = m; j < c.size(); ++j)
      tail += std::fabs(c[j]);
   double low = 0.0;
   for (size_t b = 0; b < rateBinMax_.size(); ++b)
      if (rateBinMax_[b] > 0.0)
         low = std::max(low, rateBinMax_[b] * std::exp(-d * doseMax_ * (b + 1.0) / kRateBins));
   if (!(an.dev + 2.0 * tail * wbRefMax_ <= 1e-5 * (low - an.dev)))
      return false;
   lastFast_ = true;
   const std::vector<double> a = ChebExp(x, m);
   if (shifted)
      RenderBasisShifted(a, dxCells, dyCells, cam);
   else
      images_.Render(a, cam);
   return true;
}

bool PlaneConvolution::AdoptFocus(double focusWorldUm, const PlaneImages& images, unsigned long long version)
{
   if (!haveSpec_ || !psf_ || version != imagesVersion_)
      return false;
   if (spec_.slabHalfUm > 0.0)
   {
      const double shift = focusWorldUm - spec_.focusWorldUm;
      spec_.slabCentreUm += shift;
      rect_.zMinUm += shift;
      rect_.zMaxUm += shift;
   }
   spec_.focusWorldUm = focusWorldUm;
   plan_ = PlanFocus(*psf_, focusWorldUm);
   ++focusSerial_;
   clamped_ = plan_.clamped;
   for (int L = 0; L < kLevels; ++L)
      planesPerLevel_[L] = plan_.perLevel[L];
   images_ = images;
   return true;
}

bool PlaneConvolution::FocusSeries(const std::vector<double>& focusWorldUm, std::vector<PlaneImages>& out,
                                 std::string& err)
{
   out.clear();
   if (!haveSpec_ || !psf_)
   {
      err = "WideField: scene not set up";
      return false;
   }
   // The slab follows the focus when it is limited, as for Update.
   const DensityGridSpec keep = rect_;
   std::vector<FocusPlan> plans(focusWorldUm.size());
   for (size_t i = 0; i < focusWorldUm.size(); ++i)
   {
      if (spec_.slabHalfUm > 0.0)
      {
         const double shift = focusWorldUm[i] - spec_.focusWorldUm;
         rect_.zMinUm = keep.zMinUm + shift;
         rect_.zMaxUm = keep.zMaxUm + shift;
      }
      plans[i] = PlanFocus(*psf_, focusWorldUm[i]);
   }
   rect_ = keep;
   out.resize(plans.size());
   if (accel_ && !keepSpectra_)
   {
      // One job per focus; the plane spectra stay resident between them.
      const std::vector<const Channel*> chans = ActiveChannels();
      bool ok = true;
      for (size_t i = 0; i < plans.size() && ok; ++i)
      {
         std::vector<std::vector<float>> imgs;
         ok = AccelImages(plans[i], chans, imgs);
         if (ok)
         {
            const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
            PlaneImages& o = out[i];
            o.cw = spec_.width * u;
            o.ch = spec_.height * u;
            o.upscale = u;
            size_t j = 0;
            if (!chans.empty() && chans[0] == &persistent_)
               o.persistent.swap(imgs[j++]);
            for (; j < imgs.size(); ++j)
               o.bleach.push_back(std::move(imgs[j]));
         }
      }
      if (ok)
         return true;
   }
   std::vector<const FocusPlan*> pp;
   for (const FocusPlan& p : plans)
      pp.push_back(&p);
   FillSpectra(ActiveChannels(), pp);
   ParallelFor(static_cast<unsigned>(plans.size()), [&](unsigned i) { ImagesFor(plans[i], out[i]); });
   return true;
}

// ---- Drift ---------------------------------------------------------------------

void PlaneDriftFrames::Begin(const DriftBounds& b, const std::vector<double>& baseFocusWorldUm)
{
   grid_ = DriftFocusGrid::For(b);
   base_ = baseFocusWorldUm;
   series_.clear();
   have_ = false;
}

bool PlaneDriftFrames::Refresh(PlaneConvolution& scene, std::string& err)
{
   if (have_ && version_ == scene.ImagesVersion())
      return true;
   // The sample sits dz higher: the focal plane is dz lower in it.
   std::vector<double> foci;
   for (double f : base_)
      for (int k = 0; k < grid_.n; ++k)
         foci.push_back(f - grid_.DzNm(k) / 1000.0);
   if (!scene.FocusSeries(foci, series_, err))
   {
      have_ = false;
      return false;
   }
   version_ = scene.ImagesVersion();
   have_ = true;
   return true;
}

void PlaneDriftFrames::Render(const PlaneConvolution& scene, size_t base, const DriftNm& d,
                                  const std::vector<double>& a, std::vector<float>& cam) const
{
   if (!have_ || base >= base_.size())
      return;
   int k = 0;
   double w = 0.0;
   grid_.Weights(d.z, k, w);
   const size_t i = base * static_cast<size_t>(grid_.n) + static_cast<size_t>(k);
   const PlaneImages* i1 = (w != 0.0 && k + 1 < grid_.n) ? &series_[i + 1] : nullptr;
   const double pitchNm = scene.Grid().pitchUm * 1000.0;
   RenderShiftedImages(series_[i], i1, i1 ? w : 0.0, a, d.x / pitchNm, d.y / pitchNm, cam);
}

} // namespace sim
