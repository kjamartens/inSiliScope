// SPDX-License-Identifier: BSD-3-Clause
// The plane convolution's focus work (PlaneConvolution.h): plane spectra and their cache, the channel images, the GPU job.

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

// Timing only: the cells' values' time in PlaneSpectrum, summed over threads (wf.cell-values).
static std::atomic<long long> cellValueNs_{0}, planeFftNs_{0};

void PlaneConvolution::PlaneSpectrum(const Channel& c, long k, const DensityPlane& pl, int level,
                                   std::vector<cfloat>& out) const
{
   const DensityGridSpec& g = rect_;
   const std::vector<uint32_t>& cells = pl.cell[c.pop];
   const std::vector<float>& counts = pl.count[c.pop];
   // Each cell's value (the plane factor's, once per cell).
   std::vector<float> vals;
   bool any = false;
   const bool timed = TimingEnabled();
   const auto tV = timed ? TimingClock::now() : TimingClock::time_point();
   CellValues(c, k, cells, counts, vals);
   for (size_t i = 0; i < cells.size(); ++i)
      any = any || vals[i] != 0.0f;
   if (timed)
      cellValueNs_.fetch_add(static_cast<long long>(1e9 * TimingSince(tV)), std::memory_order_relaxed);
   if (!any)
   {
      out.clear(); // nothing to add
      return;
   }
   const RealFft2d& fft = fft_[level];
   out.resize(fft.SpecSize());
   if (level == 0)
   {
      // (2026-10-29: a buffer per thread, zero but for this plane's cells, which are cleared after -- a fresh one was
      // 1.6 MB to allocate and clear per plane --, and the transform skips its empty rows; the same values.)
      thread_local std::vector<float> buf;
      const size_t n = static_cast<size_t>(g.nx) * g.ny;
      if (buf.size() != n)
         buf.assign(n, 0.0f);
      for (size_t i = 0; i < cells.size(); ++i)
         buf[cells[i]] = vals[i];
      const auto tF = timed ? TimingClock::now() : TimingClock::time_point();
      fft.Forward(buf.data(), g.nx, g.ny, g.nx, out.data(), true);
      if (timed)
         planeFftNs_.fetch_add(static_cast<long long>(1e9 * TimingSince(tF)), std::memory_order_relaxed);
      for (size_t i = 0; i < cells.size(); ++i)
         buf[cells[i]] = 0.0f;
      return;
   }
   // Cloud-in-cell onto the coarse cells (centres (f - 1) / 2 fine cells
   // from their first fine cell); cell -1 wraps (the padding is empty).
   const unsigned f = 1u << level, ncx = fft.Nx(), ncy = fft.Ny();
   const double delta = (f - 1) / 2.0;
   std::vector<float> buf(static_cast<size_t>(ncx) * ncy, 0.0f);
   for (size_t i = 0; i < cells.size(); ++i)
   {
      const float v = vals[i];
      if (v == 0.0f)
         continue;
      const double ux = (static_cast<double>(cells[i] % g.nx) - delta) / f;
      const double uy = (static_cast<double>(cells[i] / g.nx) - delta) / f;
      const long cx = static_cast<long>(std::floor(ux)), cy = static_cast<long>(std::floor(uy));
      const float fx = static_cast<float>(ux - cx), fy = static_cast<float>(uy - cy);
      const size_t x0 = static_cast<size_t>((cx + static_cast<long>(ncx)) % static_cast<long>(ncx));
      const size_t x1 = static_cast<size_t>((cx + 1 + static_cast<long>(ncx)) % static_cast<long>(ncx));
      const size_t y0 = static_cast<size_t>((cy + static_cast<long>(ncy)) % static_cast<long>(ncy));
      const size_t y1 = static_cast<size_t>((cy + 1 + static_cast<long>(ncy)) % static_cast<long>(ncy));
      buf[y0 * ncx + x0] += v * (1.0f - fx) * (1.0f - fy);
      buf[y0 * ncx + x1] += v * fx * (1.0f - fy);
      buf[y1 * ncx + x0] += v * (1.0f - fx) * fy;
      buf[y1 * ncx + x1] += v * fx * fy;
   }
   fft.Forward(buf.data(), ncx, ncy, ncx, out.data());
}

const std::vector<cfloat>* PlaneConvolution::CachedSpectrum(const Channel& c, long k, int level) const
{
   auto it = cache_.find(std::make_tuple(c.version, k, level));
   return it == cache_.end() ? nullptr : &it->second.spec;
}

void PlaneConvolution::FillSpectra(const std::vector<const Channel*>& chans, const std::vector<const FocusPlan*>& plans)
{
   const unsigned long long stamp = ++cacheClock_;
   struct Job { const Channel* c; long k; int level; };
   std::vector<Job> jobs;
   for (const Channel* c : chans)
      for (const FocusPlan* plan : plans)
         for (const FocusPlan::Dep& d : plan->deps)
         {
            const auto& pl = dyes_.planes.at(d.k);
            if (pl.Empty(c->pop))
               continue;
            auto key = std::make_tuple(c->version, d.k, d.level);
            auto it = cache_.find(key);
            if (it != cache_.end())
            {
               it->second.used = stamp;
               continue;
            }
            bool dup = false;
            for (const Job& j : jobs)
               dup = dup || (j.c == c && j.k == d.k && j.level == d.level);
            if (!dup)
               jobs.push_back({c, d.k, d.level});
         }
   if (jobs.empty())
      return;
   const auto tS = TimingClock::now();
   std::vector<std::vector<cfloat>> made(jobs.size());
   ParallelForOn(pool_, static_cast<unsigned>(jobs.size()), [&](unsigned i) {
      if (cancel_ && cancel_->load(std::memory_order_relaxed))
         return;   // (a stale async basis: never taken)
      PlaneSpectrum(*jobs[i].c, jobs[i].k, dyes_.planes.at(jobs[i].k), jobs[i].level, made[i]);
   });
   TimingLog(cancel_ ? "wf.plane-spectra-async" : "wf.plane-spectra", TimingSince(tS),
             std::to_string(jobs.size()).c_str());
   for (size_t i = 0; i < jobs.size(); ++i)
   {
      CacheEntry& e = cache_[std::make_tuple(jobs[i].c->version, jobs[i].k, jobs[i].level)];
      cacheBytes_ += made[i].size() * sizeof(cfloat);
      e.spec.swap(made[i]);
      e.used = stamp;
   }
   TrimCache(stamp);
}

void PlaneConvolution::AddMemory(MemoryReport& r) const
{
   double spectra = 0.0;
   for (const auto& kv : cache_)
      spectra += VectorBytes(kv.second.spec);
   r.Add("mf.plane-spectra", spectra);
   if (r.Once(kernels_.get()))
   {
      std::lock_guard<std::mutex> lk(kernels_->mutex);
      double k = 0.0;
      for (const auto& kv : kernels_->map)
         for (const std::vector<cfloat>& s : kv.second.spec)
            k += VectorBytes(s);
      r.Add("mf.kernel-spectra", k);
   }
   if (r.Once(tiles_.get()))
      r.Add("mf.dye-tiles", static_cast<double>(tiles_->Bytes()));
   double planes = 0.0;
   for (const auto& kv : dyes_.planes)
      for (int pop = 0; pop < 2; ++pop)
         planes += VectorBytes(kv.second.cell[pop]) + VectorBytes(kv.second.count[pop]) + 64.0;
   r.Add("mf.dye-planes", planes);
   double cells = VectorBytes(illum_) + VectorBytes(dD_) + VectorBytes(wp_) + VectorBytes(dDLevel_) +
                  VectorBytes(basis_.cellChannel) + VectorBytes(basis_.wbRef) + VectorBytes(basis_.lwRef) +
                  VectorBytes(persistent_.weight) + VectorBytes(persistent_.logw);
   for (const Channel& c : basis_.bleach)
      cells += VectorBytes(c.weight) + VectorBytes(c.logw);
   if (weightMap_ && r.Once(weightMap_.get()))
      cells += VectorBytes(weightMap_->tile) + VectorBytes(weightMap_->corner) + VectorBytes(weightMap_->fx) +
               VectorBytes(weightMap_->fy);
   r.Add("mf.cell-arrays", cells);
   double images = VectorBytes(images_.persistent) + VectorBytes(images_.specPersistent);
   for (const auto& b : images_.bleach)
      images += VectorBytes(b);
   for (const auto& b : images_.specBleach)
      images += VectorBytes(b);
   r.Add("mf.images", images);
}

void PlaneConvolution::ReleaseSpectra()
{
   const size_t budget = cacheBudget_;
   cacheBudget_ = 0;
   TrimCache(~0ull);
   cacheBudget_ = budget;
}

void PlaneConvolution::TrimCache(unsigned long long keepStamp)
{
   // Least recently used first (ties in key order), never what these plans use (used == keepStamp). (One sort: the
   // scan per victim took ~0.2 s when a basis's 1480 spectra pushed out as many.)
   if (cacheBytes_ <= cacheBudget_)
      return;
   std::vector<std::pair<unsigned long long, decltype(cache_)::iterator>> old;
   for (auto it = cache_.begin(); it != cache_.end(); ++it)
      if (it->second.used < keepStamp)
         old.emplace_back(it->second.used, it);
   std::stable_sort(old.begin(), old.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
   std::vector<std::vector<cfloat>> dead;
   for (const auto& o : old)
   {
      if (cacheBytes_ <= cacheBudget_)
         break;
      cacheBytes_ -= o.second->second.spec.size() * sizeof(cfloat);
      if (asyncOn_)
         dead.push_back(std::move(o.second->second.spec));
      cache_.erase(o.second);
   }
   TrashSpectra(std::move(dead));
}

void PlaneConvolution::ChannelImage(const Channel& c, const FocusPlan& plan, std::vector<float>& img,
                                  std::vector<cfloat>* keep) const
{
   ChannelJob job;
   ChannelImageStep(c, plan, job, std::numeric_limits<size_t>::max());
   ChannelImageFinish(job, img, keep);
}

bool PlaneConvolution::ChannelImageStep(const Channel& c, const FocusPlan& plan, ChannelJob& job, size_t maxPlanes) const
{
   // Streaming: the plan's spectra a batch at a time (made, added, dropped); the sums take the planes in plan order per
   // bin either way, so a batch boundary -- also one between two calls (2026-11-13: a live basis made a few planes per
   // frame) -- changes no bit.
   const bool stream = Streaming();
   const size_t kStreamBatch = 32;
   double streamSec = 0.0;
   size_t streamMade = 0, budget = maxPlanes;
   for (; job.L < levels_; ++job.L, job.q = 0)
   {
      const int L = job.L;
      std::vector<const FocusPlan::Dep*> all;
      for (const FocusPlan::Dep& d : plan.deps)
         if (d.level == L)
            all.push_back(&d);
      while (job.q < all.size())
      {
         if (budget == 0)
            break;
         const size_t q0 = job.q;
         // (budget >= what is left: no q0 + budget, which wraps for "all" once planes are done)
         const size_t q1 = std::min({ all.size(), q0 + (stream ? kStreamBatch : all.size()),
                                      budget >= all.size() - q0 ? all.size() : q0 + budget });
         budget -= q1 - q0;
         job.q = q1;
         std::vector<const FocusPlan::Dep*> deps;
         std::vector<const std::vector<cfloat>*> specs;
         std::vector<std::vector<cfloat>> made(stream ? q1 - q0 : 0);
         if (stream)
         {
            const auto tS = TimingClock::now();
            ParallelForOn(pool_, static_cast<unsigned>(q1 - q0), [&](unsigned i) {
               const FocusPlan::Dep& d = *all[q0 + i];
               const auto& pl = dyes_.planes.at(d.k);
               if (pl.Empty(c.pop) || CachedSpectrum(c, d.k, L) || (cancel_ && cancel_->load(std::memory_order_relaxed)))
                  return;
               PlaneSpectrum(c, d.k, pl, L, made[i]);
            });
            streamSec += TimingSince(tS);
            streamMade += q1 - q0;
         }
         for (size_t i = q0; i < q1; ++i)
         {
            const FocusPlan::Dep& d = *all[i];
            const std::vector<cfloat>* sp = CachedSpectrum(c, d.k, L);
            if (!sp && stream)
               sp = &made[i - q0];
            if (!sp || sp->empty())
               continue;
            deps.push_back(&d);
            specs.push_back(sp);
         }
         if (deps.empty())
            continue;
         job.any = true;
         const RealFft2d& fft = fft_[L];
         const unsigned W = fft.SpecW(), rows = fft.Ny();
         std::vector<cfloat>& SL = job.S[L];
         if (SL.empty())
            SL.assign(fft.SpecSize(), cfloat(0.0f, 0.0f));
         // Rows of the spectrum in parallel; planes in plan order per bin.
         const unsigned B = 8;
         ParallelForOn(pool_, (rows + B - 1) / B, [&](unsigned blk) {
            const unsigned r0 = blk * B, r1 = std::min(rows, r0 + B);
            const size_t b0 = static_cast<size_t>(r0) * W, b1 = static_cast<size_t>(r1) * W;
            float* s = reinterpret_cast<float*>(SL.data());
            for (size_t j = 0; j < deps.size(); ++j)
            {
               const FocusPlan::Dep& d = *deps[j];
               const float* a = reinterpret_cast<const float*>(specs[j]->data());
               const float* k0 = reinterpret_cast<const float*>(KernelAt(d.p0)->spec[L].data());
               const float* k1 = d.w1 > 0.0f ? reinterpret_cast<const float*>(KernelAt(d.p0 + 1)->spec[L].data()) : nullptr;
               const float w0 = d.w0, w1 = d.w1;
               for (size_t i = b0; i < b1; ++i)
               {
                  float kr = w0 * k0[2 * i], ki = w0 * k0[2 * i + 1];
                  if (k1)
                  {
                     kr += w1 * k1[2 * i];
                     ki += w1 * k1[2 * i + 1];
                  }
                  const float ar = a[2 * i], ai = a[2 * i + 1];
                  s[2 * i] += ar * kr - ai * ki;
                  s[2 * i + 1] += ar * ki + ai * kr;
               }
            }
         });
      }
      if (job.q < all.size())
         break;   // (the budget spent within this level)
   }
   if (stream)
   {
      TimingLog("wf.plane-spectra-streamed", streamSec, std::to_string(streamMade).c_str());
      // The cells' values (count x weight x plane factor) in them, summed over the threads.
      TimingLog("wf.cell-values", 1e-9 * static_cast<double>(cellValueNs_.exchange(0, std::memory_order_relaxed)));
      TimingLog("wf.plane-ffts", 1e-9 * static_cast<double>(planeFftNs_.exchange(0, std::memory_order_relaxed)),
                (std::to_string(nx_) + " x " + std::to_string(ny_)).c_str());
   }
   return job.L >= levels_;
}

void PlaneConvolution::FillStepSpectra(const Channel& c, const FocusPlan& plan, const ChannelJob& job, size_t maxPlanes)
{
   // The planes ChannelImageStep(c, plan, job, maxPlanes) takes: from (job.L, job.q) in level order, up to maxPlanes.
   FocusPlan sub;
   size_t budget = maxPlanes;
   for (int L = job.L; L < levels_ && budget > 0; ++L)
   {
      std::vector<const FocusPlan::Dep*> all;
      for (const FocusPlan::Dep& d : plan.deps)
         if (d.level == L)
            all.push_back(&d);
      const size_t start = L == job.L ? job.q : 0;
      for (size_t q = start; q < all.size() && budget > 0; ++q, --budget)
         sub.deps.push_back(*all[q]);
   }
   if (!sub.deps.empty())
      FillSpectra({ &c }, { &sub });
}

void PlaneConvolution::ChannelImageFinish(ChannelJob& job, std::vector<float>& img, std::vector<cfloat>* keep) const
{
   if (keep)
      keep->clear();
   const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
   const unsigned cw = spec_.width * u, ch = spec_.height * u;
   img.assign(static_cast<size_t>(cw) * ch, 0.0f);
   std::vector<cfloat>* S = job.S;
   if (!job.any)
      return;
   const unsigned nx = nx_, ny = ny_, W = nx / 2 + 1;
   if (S[0].empty())
      S[0].assign(fft_[0].SpecSize(), cfloat(0.0f, 0.0f));
   // Embed the coarse bands.
   for (int L = 1; L < levels_; ++L)
   {
      if (S[L].empty())
         continue;
      const unsigned ncy = fft_[L].Ny(), Wc = fft_[L].SpecW();
      for (unsigned cy = 0; cy < ncy; ++cy)
      {
         const long kys = cy < ncy / 2 ? static_cast<long>(cy) : static_cast<long>(cy) - static_cast<long>(ncy);
         const unsigned fy = static_cast<unsigned>(kys >= 0 ? kys : kys + static_cast<long>(ny));
         for (unsigned cx = 0; cx < Wc; ++cx)
            S[0][static_cast<size_t>(fy) * W + cx] += S[L][static_cast<size_t>(cy) * Wc + cx];
      }
   }
   if (keep)
      *keep = S[0];
   // Sub-cell shift to the camera: image(j + frac) = spectrum x
   // exp(+2 pi i k frac / n) (Nyquist bins: the real part, so the image
   // stays real).
   ApplyShiftRamp(S[0].data(), nx, ny, fracX_, fracY_);
   fft_[0].Inverse(S[0].data(), img.data(), fovY0_, ch, fovX0_, cw, cw);
}

void PlaneConvolution::ImagesFor(const FocusPlan& plan, PlaneImages& out) const
{
   const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
   out.cw = spec_.width * u;
   out.ch = spec_.height * u;
   out.upscale = u;
   out.persistent.clear();
   out.bleach.clear();
   out.specPersistent.clear();
   out.specBleach.clear();
   out.fft.reset();
   if (dyes_.nPersistent > 0)
      ChannelImage(persistent_, plan, out.persistent, keepSpectra_ ? &out.specPersistent : nullptr);
   if (basis_.valid)
   {
      out.bleach.resize(basis_.bleach.size());
      if (keepSpectra_)
         out.specBleach.resize(basis_.bleach.size());
      for (size_t j = 0; j < basis_.bleach.size(); ++j)
         ChannelImage(basis_.bleach[j], plan, out.bleach[j], keepSpectra_ ? &out.specBleach[j] : nullptr);
   }
   if (keepSpectra_)
   {
      out.fft = std::make_shared<RealFft2d>(fft_[0]);
      out.fovX0 = fovX0_;
      out.fovY0 = fovY0_;
      out.fracX = fracX_;
      out.fracY = fracY_;
   }
}

std::vector<const PlaneConvolution::Channel*> PlaneConvolution::ActiveChannels() const
{
   std::vector<const Channel*> chans;
   if (dyes_.nPersistent > 0)
      chans.push_back(&persistent_);
   if (basis_.valid)
      for (const Channel& c : basis_.bleach)
         chans.push_back(&c);
   return chans;
}

void PlaneConvolution::Refocus(const PlanePsf& psf)
{
   plan_ = PlanFocus(psf, spec_.focusWorldUm);
   ++focusSerial_;
   clamped_ = plan_.clamped;
   for (int L = 0; L < kLevels; ++L)
      planesPerLevel_[L] = plan_.perLevel[L];
   if (defer_)
   {
      images_ = PlaneImages();
      return;
   }
   if (accel_ && !keepSpectra_)
   {
      std::vector<std::vector<float>> imgs;
      if (AccelImages(plan_, ActiveChannels(), imgs))
      {
         SetImages(imgs);
         return;
      }
   }
   ComputeCpuImages();
}

void PlaneConvolution::ComputeCpuImages()
{
   if (!Streaming())
      FillSpectra(ActiveChannels(), {&plan_});
   ImagesFor(plan_, images_);
}

bool PlaneConvolution::JobFor(const FocusPlan& plan, const std::vector<const Channel*>& chans,
                            PlaneGpuJob& job) const
{
   job = PlaneGpuJob();
   if (!gpuMode_ || levels_ != 1 || nx_ > PlaneGpuJob::kMaxGpuFft || ny_ > PlaneGpuJob::kMaxGpuFft ||
       (nx_ & (nx_ - 1)) != 0 || (ny_ & (ny_ - 1)) != 0)
      return false;
   const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
   job.NX = nx_;
   job.NY = ny_;
   job.nx = rect_.nx;
   job.ny = rect_.ny;
   job.fovX0 = fovX0_;
   job.fovY0 = fovY0_;
   job.cw = spec_.width * u;
   job.ch = spec_.height * u;
   job.fracX = fracX_;
   job.fracY = fracY_;
   job.geometry = geometry_;
   job.hasPersistent = !chans.empty() && chans[0] == &persistent_;
   std::vector<int> ps;
   auto key = [](const Channel& c, long k) {
      return (static_cast<unsigned long long>(c.version) << 32) ^ static_cast<uint32_t>(k + 0x40000000L);
   };
   // Planes whose weighted dyes are all zero (unlit) have no spectrum: no dep.
   std::map<unsigned long long, bool> planeSeen; // key -> has values
   for (const Channel* c : chans)
   {
      std::vector<PlaneGpuJob::Dep> deps;
      for (const FocusPlan::Dep& d : plan.deps)
      {
         const DensityPlane& pl = dyes_.planes.at(d.k);
         if (pl.Empty(c->pop))
            continue;
         const unsigned long long kk = key(*c, d.k);
         auto seen = planeSeen.find(kk);
         if (seen == planeSeen.end())
         {
            bool any = accel_ && accel_->HasPlane(geometry_, kk);
            if (!any)
            {
               PlaneGpuJob::Plane jp;
               jp.key = kk;
               const std::vector<uint32_t>& cells = pl.cell[c->pop];
               const std::vector<float>& counts = pl.count[c->pop];
               std::vector<float> vals;
               CellValues(*c, d.k, cells, counts, vals);
               for (size_t i = 0; i < cells.size(); ++i)
               {
                  const float v = vals[i];
                  if (v == 0.0f)
                     continue;
                  jp.cells.push_back(cells[i]);
                  jp.values.push_back(v);
                  jp.absSum += std::fabs(v);
               }
               any = !jp.cells.empty();
               if (any)
                  job.planes.push_back(std::move(jp));
            }
            seen = planeSeen.insert({kk, any}).first;
         }
         if (!seen->second)
            continue;
         const bool two = d.w1 > 0.0f;
         deps.push_back({kk, d.p0, two ? d.p0 + 1 : d.p0, d.w0, two ? d.w1 : 0.0f, two});
         for (int p : {d.p0, d.p0 + 1})
            if ((p == d.p0 || two) && std::find(ps.begin(), ps.end(), p) == ps.end())
               ps.push_back(p);
      }
      job.channels.push_back(std::move(deps));
   }
   std::sort(ps.begin(), ps.end());
   for (int p : ps)
      job.kernels.push_back({p, &KernelAt(p)->spec[0]});
   return true;
}

bool PlaneConvolution::MakeGpuJob(PlaneGpuJob& job) const
{
   return JobFor(plan_, ActiveChannels(), job);
}

bool PlaneConvolution::AccelImages(const FocusPlan& plan, const std::vector<const Channel*>& chans,
                                 std::vector<std::vector<float>>& out)
{
   // The planes the job needs (resident or not): one per channel and dye plane.
   size_t need = 0;
   std::vector<long> ks;
   for (const Channel* c : chans)
   {
      ks.clear();
      for (const FocusPlan::Dep& d : plan.deps)
         if (!dyes_.planes.at(d.k).Empty(c->pop))
            ks.push_back(d.k);
      std::sort(ks.begin(), ks.end());
      need += static_cast<size_t>(std::unique(ks.begin(), ks.end()) - ks.begin());
   }
   if (!accel_->Fits(geometry_, nx_, ny_, need))
   {
      accelTooBig_ = true;
      gpuError_ = "WideField GPU: " + std::to_string(need) + " plane spectra do not fit on the GPU beside the other "
                  "scenes'; this scene renders on the CPU";
      accel_ = nullptr;
      return false;
   }
   PlaneGpuJob job;
   if (!JobFor(plan, chans, job))
   {
      gpuError_ = "WideField GPU: this scene cannot run on the GPU (FFT " + std::to_string(nx_) + "x" +
                  std::to_string(ny_) + ")";
      accel_ = nullptr;
      return false;
   }
   std::string err;
   const auto tG = TimingClock::now();
   const bool ok = accel_->Images(job, out, err);
   TimingLog("wf.accel-images", TimingSince(tG), (std::to_string(job.planes.size()) + " new planes, " +
                                                  std::to_string(job.channels.size()) + " channels").c_str());
   if (!ok || out.size() != job.channels.size())
   {
      gpuError_ = "WideField GPU failed: " + err;
      accel_ = nullptr;
      return false;
   }
   return true;
}

bool PlaneConvolution::SetImages(std::vector<std::vector<float>>& imgs)
{
   const std::vector<const Channel*> chans = ActiveChannels();
   if (imgs.size() != chans.size())
      return false;
   const unsigned u = static_cast<unsigned>(std::max(1, spec_.grid.upscale));
   images_.cw = spec_.width * u;
   images_.ch = spec_.height * u;
   images_.upscale = u;
   images_.persistent.clear();
   images_.bleach.clear();
   images_.specPersistent.clear();
   images_.specBleach.clear();
   images_.fft.reset();
   size_t i = 0;
   if (!chans.empty() && chans[0] == &persistent_)
      images_.persistent.swap(imgs[i++]);
   for (; i < imgs.size(); ++i)
      images_.bleach.push_back(std::move(imgs[i]));
   return true;
}

} // namespace sim
