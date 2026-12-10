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
   basis_.valid = false;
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
   bleach.swap(basis_.bleach);
   std::swap(images, images_);
   ab->scene.reset(new PlaneConvolution(*this));
   cache_.swap(cache);
   basis_.bleach.swap(bleach);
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
   if (!s.basis_.valid)
   {
      async_.p.reset();
      return false;
   }
   ++imagesVersion_;
   for (Channel& c : basis_.bleach)
      DropChannel(c);
   basis_.bleach = std::move(s.basis_.bleach);
   basis_.groupDose = std::move(s.basis_.groupDose);
   basis_.cellChannel = std::move(s.basis_.cellChannel);
   basis_.channelMax = std::move(s.basis_.channelMax);
   basis_.cheb = s.basis_.cheb;
   basis_.doseMax = s.basis_.doseMax;
   basis_.wbRef = std::move(s.basis_.wbRef);
   basis_.lwRef = std::move(s.basis_.lwRef);
   basis_.chebRef = s.basis_.chebRef;
   basis_.wbRefMax = s.basis_.wbRefMax;
   basis_.spanTau = s.basis_.spanTau;
   basis_.rateBinMax = std::move(s.basis_.rateBinMax);
   basis_.basisRates = std::move(s.basis_.basisRates);
   ++basisSerial_;   // (a DecayAnchor of the basis used meanwhile is stale)
   basis_.valid = true;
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
      ab->focus == focusSerial_ && ab->keepSpectra == keepSpectra_ && s.images_.bleach.size() == basis_.bleach.size();
   if (sameImages)
   {
      images_.bleach = std::move(s.images_.bleach);
      images_.specBleach = std::move(s.images_.specBleach);
   }
   else if (haveSpec_ && psf_ && !defer_)
      MakeBleachImages();
   TrimCache(stamp);
   const std::string what = std::to_string(basis_.bleach.size()) + (basis_.cheb ? " cheb" : " groups") + ", made in " +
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

void PlaneConvolution::BuildBleachChannels(const std::vector<float>& wb, bool single)
{
   for (Channel& c : basis_.bleach)
      DropChannel(c);
   ++basisSerial_;
   BleachBasis::Inputs in;
   in.map = weightMap_;
   in.rates = weightRates_;
   in.rateTau = rateTau_;
   in.bleachingDyes = dyes_.nBleaching;
   in.tolerance = basisTol_;
   in.nextSerial = &PlaneConvolution::NextSerial;
   basis_.Build(wb, single, dD_, in);
}

void PlaneConvolution::SetBleachWeights(const std::vector<float>& wb, bool single)
{
   ++imagesVersion_;
   BuildBleachChannels(wb, single);
   basis_.valid = true;
   if (!haveSpec_ || !psf_ || defer_)
      return;
   MakeBleachImages();
}

void PlaneConvolution::MakeBleachImages()
{
   std::vector<const Channel*> chans;
   for (const Channel& c : basis_.bleach)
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
   images_.bleach.resize(basis_.bleach.size());
   images_.specBleach.assign(keepSpectra_ ? basis_.bleach.size() : 0, std::vector<cfloat>());
   for (size_t j = 0; j < basis_.bleach.size(); ++j)
      ChannelImage(basis_.bleach[j], plan_, images_.bleach[j], keepSpectra_ ? &images_.specBleach[j] : nullptr);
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
   if (!basis_.valid || serial != basisSerial_ || !haveSpec_ || !psf_ || defer_)
      return false;
   ++imagesVersion_;
   MakeBleachImages();
   return true;
}

bool PlaneConvolution::BleachCoefficients(const std::vector<float>& wb, std::vector<double>& a) const
{
   return basis_.Coefficients(wb, a, dD_, coefTerms_, basisTol_);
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
   return basis_.AnchorCoefficients();
}

void PlaneConvolution::NewBasis(const std::vector<float>& wb)
{
   // Not a combination of the basis: a new one (every channel's image; with host rates a new pose's first: wb alone).
   const auto t0 = TimingClock::now();
   const bool single = weightRates_ && !basis_.valid;
   SetBleachWeights(wb, single);
   lastFast_ = false;
   TimingLog(single ? "wf.basis-single" : "wf.basis", TimingSince(t0),
             (std::to_string(basis_.bleach.size()) + (basis_.cheb ? " cheb" : " groups")).c_str());
}

bool PlaneConvolution::FitBasis(const std::vector<float>& wb, std::vector<double>& a)
{
   TakeAsyncBasis(false);   // (one made: its anchor is before this frame)
   if (!BleachCoefficients(wb, a))
      return TakeAsyncBasis(true) && BleachCoefficients(wb, a);
   // Late in a Chebyshev basis' span: the next one, anchored here, made meanwhile.
   if (asyncOn_ && basis_.cheb && basis_.spanTau > 0.0 && !async_.p && basis_.chebRef < wb.size() && !defer_)
   {
      const double r = static_cast<double>(wb[basis_.chebRef]) / basis_.wbRef[basis_.chebRef];
      if (r > 0.0 && -std::log(r) * basis_.doseMax / RateOf(basis_.chebRef) > kPrebuildAt * basis_.spanTau)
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
   std::swap(basis_, b.basis);
   std::swap(images_.bleach, b.images);
}

double PlaneConvolution::ChebTau(const std::vector<float>& wb) const
{
   return basis_.ChebTau(wb, dD_);
}

void PlaneConvolution::StartPending(const std::vector<float>& wb)
{
   // BuildBleachChannels on an empty basis swapped in (it reads the scene's rates, map and doses), then swapped out.
   const unsigned long long serial = basisSerial_;
   pending_ = Pending();
   SwapBasis(pending_.b);
   BuildBleachChannels(wb, false);
   basis_.valid = true;
   SwapBasis(pending_.b);
   basisSerial_ = serial;   // (the basis in use is still the one its DecayAnchors read)
   pending_.b.images.assign(pending_.b.basis.bleach.size(), std::vector<float>());
   pending_.active = true;
   pending_.inputs = basisInputs_;
   pending_.focus = focusSerial_;
}

void PlaneConvolution::MakePendingImage(size_t maxPlanes)
{
   if (!pending_.active || pending_.made >= pending_.b.basis.bleach.size())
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
         FillStepSpectra(basis_.bleach[j], plan_, pending_.job, maxPlanes);
      done = ChannelImageStep(basis_.bleach[j], plan_, pending_.job, maxPlanes);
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
                (std::to_string(pending_.made) + " / " + std::to_string(pending_.b.basis.bleach.size()) + ", part").c_str());
      return;
   }
   ++pending_.made;
   TimingLog("wf.basis-progressive", TimingSince(t0),
             (std::to_string(pending_.made) + " / " + std::to_string(pending_.b.basis.bleach.size())).c_str());
}

void PlaneConvolution::AdoptPending()
{
   TimingLog("wf.basis-progressive-adopt", 0.0, (std::to_string(pending_.b.basis.bleach.size()) + " terms, span tau " +
                                                std::to_string(pending_.b.basis.spanTau)).c_str());
   for (Channel& c : basis_.bleach)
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
      std::vector<double> a(pending_.b.basis.bleach.size(), 0.0);
      if (!a.empty())
         a[0] = 1.0;
      if (!pending_.b.basis.cheb)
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
   basis_.valid = true;
   images_.bleach.assign(basis_.bleach.size(), std::vector<float>());
   if (haveSpec_ && psf_)
      for (size_t j = 0; j < basis_.bleach.size(); ++j)
         ChannelImage(basis_.bleach[j], plan_, images_.bleach[j], nullptr);
   images_.Render(AnchorCoefficients(), cam);
   for (Channel& c : basis_.bleach)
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
   TimingLog("wf.basis-prepare", 0.0, (std::to_string(pending_.b.basis.bleach.size()) + " terms").c_str());
}

bool PlaneConvolution::AdoptPrepared(const std::vector<double>& edgesUm,
                                   const std::shared_ptr<const BleachWeightMap>& map,
                                   const std::shared_ptr<const std::vector<float>>& rates, double tauPerRate,
                                   double windowSec)
{
   if (!Prepared(edgesUm, map, rates, windowSec) || pending_.rateTau != tauPerRate)
      return false;
   const auto t0 = TimingClock::now();
   const size_t left = pending_.b.basis.bleach.size() - pending_.made;
   while (pending_.made < pending_.b.basis.bleach.size())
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
   if (successorOnly_ && stepBasis_ && !held && !(pending_.active && pending_.made == pending_.b.basis.bleach.size()))
   {
      // A plain scene after a step (2026-11-30, the user's choice: the whole basis in the frame after a step was
      // ~0.6-0.9 s in the viewer): a basis anchored here, its first image this frame's; the frames after it from the
      // images made so far while those hold the weights to the basis' tolerance (the first terms of the same
      // expansion: right after the anchor two do), another whole image where they do not, and
      // kStepPlanesPerFrame planes of the rest per frame. The frames are within that tolerance of the whole basis',
      // not bit for bit, and depend on how many frames were drawn since the step.
      lastFast_ = false;
      auto partial = [&]() {
         if (!pending_.active || !pending_.b.basis.cheb || pending_.prepared || pending_.made == 0)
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
         if (!pending_.active || !pending_.b.basis.cheb || pending_.prepared)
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
         if (!pending_.b.basis.cheb)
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
      while (!ok && pending_.made < pending_.b.basis.bleach.size())
      {
         MakePendingImage(kRest);
         ok = partial();
      }
      if (ok && pending_.made < pending_.b.basis.bleach.size())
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
   else if (successorOnly_ && !held && !(pending_.active && pending_.made == pending_.b.basis.bleach.size()))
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
   if (!held && pending_.active && pending_.made == pending_.b.basis.bleach.size())
   {
      AdoptPending();
      held = BleachCoefficients(wb, a);
   }
   if (held)
   {
      // Late in the span: the successor, an image per frame (a stepping pattern's windowed state, whose frames are few),
      // or kPendingPlanesPerFrame of its planes per frame (2026-11-13: an image per frame was ~100 ms each of a plain
      // WideField's frames, the whole basis at once ~170 ms every ~14 s).
      if (!pending_.active && !windowed_ && basis_.cheb && basis_.spanTau > 0.0 && ChebTau(wb) > kPrebuildAt * basis_.spanTau)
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
      if (pending_.b.basis.cheb)
      {
         MakePendingImage();
         RenderOneOff(wb, true, cam);
         return;
      }
      while (pending_.made < pending_.b.basis.bleach.size())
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
   if (!basis_.DecayFrom(wb0, dD_, coefTerms_, basisTol_, an.d0, an.dev))
      return false;
   an.serial = basisSerial_;
   return true;
}

bool PlaneConvolution::RenderDecayed(const DecayAnchor& an, double k, bool shifted, double dxCells, double dyCells,
                                   std::vector<float>& cam)
{
   // The frame's weights are the anchor's at decay d = d0 + k (+ the decayed deviation): from the basis while its
   // series holds them (BleachBasis::DecayCoefficients).
   std::vector<double> a;
   if (an.serial != basisSerial_ || !basis_.DecayCoefficients(an.d0, an.dev, k, a))
      return false;
   lastFast_ = true;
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
