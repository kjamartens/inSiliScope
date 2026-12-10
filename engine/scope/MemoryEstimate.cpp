// SPDX-License-Identifier: BSD-3-Clause
// The engine's memory: the report of its caches' bytes per owner (ScopeMemoryReport), the estimate of what a spec's
// movie will take (EstimateScopeMemory) and the refusal's text when that does not fit.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"

#include "scope/Setup.h"
#include "scope/Cache.h"
#include "scope/BrightfieldMovie.h"
#include "scope/MemoryBudget.h"
#include "base/MemoryReport.h"
#include "base/Timing.h"
#include "imaging/BackgroundMap.h"
#include "imaging/BeadMovie.h"
#include "imaging/PsfKernelCache.h"
#include "sample/DyeIndex.h"

#include "insiliscope/diagnostics.h"
#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

void ScopeMemoryReport(MemoryReport& r)
{
   AddPsfKernelMemory(r);
   AddFiducialMemory(r);
   r.Add("bg.maps", BgMapCache::Get().Bytes());
   r.Add("bg.finished", BgDoneMemo::Get().Bytes());
   MovieCache& c = SharedMovieCache();
   // (A movie in progress holds it: the viewer's WebGPU session between its begin and end.)
   std::unique_lock<std::mutex> lk(c.mutex, std::try_to_lock);
   if (!lk.owns_lock())
   {
      r.Add("(a movie in progress: its caches not read)", 0.0);
      return;
   }
   for (const auto& kv : c.meanField)
      if (kv.second)
      {
         kv.second->scene.AddMemory(r);
         AddPsfStackMemory(r, kv.second->psfCache);
      }
   // The core's dye-block cache, by owner (2026-11-27), and per dye.
   {
      double w[7] = {};
      isc::WorldMemoryOut(c.source.World(), w, 7);
      r.Add("world.dye-records", w[2]);
      r.Add("world.blinks-scheduled", w[3]);
      r.Add("world.blinks-persistent", w[4]);
      r.Add("world.clock-map-state", w[5]);
      r.Add("world.blocks", w[6]);
      if (TimingPrinting() && w[1] > 0)
         std::fprintf(stderr,
                      "ISC_MEMORY world: %.0f blocks, %.0f dyes; bytes per dye: records %.1f, scheduled blinks %.1f, "
                      "persistent blinks %.1f, clock-map state %.1f, blocks %.1f\n",
                      w[0], w[1], w[2] / w[1], w[3] / w[1], w[4] / w[1], w[5] / w[1], w[6] / w[1]);
   }
   double running = 0.0;
   for (const auto& kv : c.running)
      running += VectorBytes(kv.second.acc) + VectorBytes(kv.second.in) + VectorBytes(kv.second.key);
   r.Add("live.running-images", running);
#if !defined(__EMSCRIPTEN__)
   double ix = 0.0;
   for (const DyeIndex& d : c.dyeIndexes)
      for (const DyeIndex::Dyes& s : d.s)
         ix += VectorBytes(s.start) + VectorBytes(s.v);
   r.Add("dye-index", ix);
#endif
}

// ---- the memory estimate (ScopeMovie.h EstimateScopeMemory) ----
namespace {
// Fitted to measured peaks (private bytes, cli, 12 threads, 2026-11-18; spec/ALGORITHM.md "Memory estimate"), each on
// the high side: the default DNA-PAINT scene took ~30 (1024 px), 35 (2048 x 1152) and 43 (2048 px) bytes per dye
// beyond its kernels, a WideField label ~20, BrightField ~300-540 per pixel at quality 3.
constexpr double kEstBaseBytes = 0.40e9;           // the process, the world, the tables
constexpr double kEstKernelBytes = 0.40e9;         // one labelled target's PSF stack and its splat sums
constexpr double kEstContinuousDyeBytes = 25;      // a WideField dye: the core's and the dye index's
constexpr double kEstPixelBytes = 16;              // per pixel: noise maps, background map
constexpr double kEstFramePixelBytes = 14;         // per pixel and frame in flight: photons and ADU
constexpr double kEstWidefieldCellBytes = 600;     // per mean-field grid cell of a WideField target: spectra, images
constexpr double kEstBrightfieldCellBytes = 220;   // per BrightField grid cell, plus 5 per condenser source
constexpr double kEstSampleUm = 10;                // the dye count's sample windows: side, um
constexpr int kEstSamplesPerAxis = 4;              // ... and how many along x and y
// A movie's blink (2026-11-20, the viewer module's heap): the host's event (88 bytes) and its group's copy, the core's
// schedule, the query rows (80 x 1.25) while they are read; on the high side.
constexpr double kEstEventBytes = 300;
constexpr double kEstEventSpanSec = 20;            // the blinks counted over at most this much of the movie, scaled
} // namespace

bool EstimateScopeMemory(const ScopeSpec& spec, int framesInFlight, ScopeMemoryEstimate& out, std::string& err,
                         bool movieEvents)
{
   out = ScopeMemoryEstimate();
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   out.w = S.W;
   out.h = S.H;
   const double px = static_cast<double>(S.W) * S.H;
   bool epi = false, trans = false;
   ScopeLights(spec, epi, trans);
   out.baseBytes = kEstBaseBytes;
   out.imageBytes = px * (kEstPixelBytes + kEstFramePixelBytes * std::max(1, framesInFlight));
   if (trans)
   {
      BrightfieldSpec bs;
      if (ScopeBrightfieldSpec(spec, bs, err))
      {
         const double up = BrightfieldScene::UpscaleFor(bs);
         out.sceneBytes += px * up * up * (kEstBrightfieldCellBytes + 5.0 * bs.Resolved().sources);
      }
   }
   if (!epi)
      return true;
   // The BFP light maps: their volumes (computed here, memoized: the render takes the same).
   if (S.excite.Maps())
      out.sceneBytes += static_cast<double>(S.excite.Maps()->Bytes());
   // The labelled targets: a PSF stack each, their dyes counted by kind.
   int blinkMask = 0, contMask = 0, kernels = 0;
   for (size_t s = 0; s < S.labels.size(); ++s)
   {
      if (!S.Mounted(static_cast<int>(s)) || S.labels[s].off)
         continue;
      ++kernels;
      if (S.labels[s].mode == MODE_WIDEFIELD)
      {
         contMask |= 1 << s;
         const double up = std::max(1.0, ScopeSpecGet(spec, "wf-upscale"));
         out.sceneBytes += px * up * up * kEstWidefieldCellBytes;
      }
      else
         blinkMask |= 1 << s;
   }
   out.kernelBytes = kernels * kEstKernelBytes;
   const double x0 = S.q.x0Um, y0 = S.q.y0Um, x1 = S.q.x1Um, y1 = S.q.y1Um;
   out.fieldUm2 = std::max(0.0, x1 - x0) * std::max(0.0, y1 - y0);
   if (!(blinkMask | contMask) || !(out.fieldUm2 > 0))
      return true;
   // A world of its own, not the shared cache's: a live frame holds that one's lock for its whole render (minutes at
   // the largest fields), and the check is to come before. It keeps only the sample windows' cells and dyes.
   static std::mutex estMutex;
   static SampleSource estSource;
   // The last count's density, kept while the world and the labels stay, and the field's size while the field is
   // counted whole (a change of the exposure, the light or the camera, a stage move, or a strip height tried by
   // ScopeStripRows, is checked again at no cost; the cell field is taken as uniform at the field's scale, as the
   // sample windows take it).
   struct DensityMemo
   {
      bool have = false;
      SampleSettings cf;
      int blinkMask = 0, contMask = 0;
      double wUm = 0, hUm = 0, perUm2[2] = { 0, 0 };
   };
   static DensityMemo memo;
   std::lock_guard<std::mutex> lock(estMutex);
   const double inf = std::numeric_limits<double>::infinity();
   const double span = kEstSamplesPerAxis * kEstSampleUm;
   const bool sampled = (x1 - x0) * (y1 - y0) > span * span;
   const double wUm = sampled ? -1 : x1 - x0, hUm = sampled ? -1 : y1 - y0;
   // The rect itself when it is small, else a grid of sample windows (the core makes every dye of a window it counts:
   // a whole 4096 px field would be the very cost the estimate is to avoid); fn(a0, b0, a1, b1) on each.
   auto samples = [&](const std::function<void(double, double, double, double)>& fn) {
      if ((x1 - x0) * (y1 - y0) <= span * span)
         return fn(x0, y0, x1, y1);
      const int nx = std::max(1, std::min(kEstSamplesPerAxis, static_cast<int>(std::ceil((x1 - x0) / kEstSampleUm))));
      const int ny = std::max(1, std::min(kEstSamplesPerAxis, static_cast<int>(std::ceil((y1 - y0) / kEstSampleUm))));
      const double sx = std::min(kEstSampleUm, (x1 - x0) / nx), sy = std::min(kEstSampleUm, (y1 - y0) / ny);
      for (int j = 0; j < ny; ++j)
         for (int i = 0; i < nx; ++i)
         {
            const double cx = x0 + (i + 0.5) * (x1 - x0) / nx, cy = y0 + (j + 0.5) * (y1 - y0) / ny;
            fn(cx - sx / 2, cy - sy / 2, cx + sx / 2, cy + sy / 2);
         }
   };
   // The movie's blinks (movieEvents): counted in the sample windows over its first kEstEventSpanSec at the uniform
   // clock (no light map: the DNA-PAINT binding runs on the sample's time alone, and a beam lights the field's middle
   // at most at its centre's rate), in the movie's z range, scaled to the field and the movie's length.
   struct EventMemo
   {
      bool have = false;
      SampleSettings cf;
      int blinkMask = 0;
      double wUm = 0, hUm = 0, t0 = 0, sampled = 0, zLo = 0, zHi = 0, perUm2 = 0;
   };
   static EventMemo em;
   const bool wantEvents = movieEvents && blinkMask && S.N > 0 && S.q.frameSec > 0;
   const double t0 = S.q.tSec, length = S.N * S.q.frameSec, evSpan = std::min(length, kEstEventSpanSec);
   const double zLo = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm - S.q.zHalfRangeUm : -inf;
   const double zHi = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm + S.q.zHalfRangeUm : inf;
   const bool needEvents =
      wantEvents && !(em.have && em.cf.SameWorld(S.cf) && em.cf.SameLabels(S.cf) && em.blinkMask == blinkMask &&
                      em.wUm == wUm && em.hUm == hUm && em.t0 == t0 && em.sampled == evSpan && em.zLo == zLo &&
                      em.zHi == zHi);
   const bool needDyes = !(memo.have && memo.cf.SameWorld(S.cf) && memo.cf.SameLabels(S.cf) &&
                           memo.blinkMask == blinkMask && memo.contMask == contMask && memo.wUm == wUm && memo.hUm == hUm);
   if (needDyes || needEvents)
   {
      if (!estSource.Configure(S.cf, err))
         return false;
      // One pass over the windows: a window's blinks are queried while its dyes are in the world's cache (a second
      // pass made them again: the viewer's 1600 px plan took ~100 s).
      const auto tCount = TimingClock::now();
      double counted[2] = { 0, 0 }, events = 0, sampledUm2 = 0;
      samples([&](double a0, double b0, double a1, double b1) {
         float one = 0;
         const int masks[2] = { blinkMask, contMask };
         if (needDyes)
            for (int k = 0; k < 2; ++k)
               if (masks[k])
               {
                  const long n = estSource.Density3d(a0, b0, a1, b1, -inf, inf, 1, 1, 1, masks[k], &one);
                  if (n > 0)
                     counted[k] += static_cast<double>(n);
               }
         if (needEvents)
         {
            const int32_t k = isc_events_in_window(estSource.World(), a0, b0, a1, b1, zLo, zHi, t0, t0 + evSpan, nullptr, 0);
            if (k > 0)
               events += k;
         }
         sampledUm2 += (a1 - a0) * (b1 - b0);
      });
      TimingLog("mem.estimate-dyes", TimingSince(tCount));
      // The sample windows' dyes let go (the render's world is another; a heap that never shrinks in the viewer).
      estSource.TrimDyeCache(x0, y0);
      if (needDyes)
      {
         memo.have = true;
         memo.cf = S.cf;
         memo.blinkMask = blinkMask;
         memo.contMask = contMask;
         memo.wUm = wUm;
         memo.hUm = hUm;
         for (int k = 0; k < 2; ++k)
            memo.perUm2[k] = sampledUm2 > 0 ? counted[k] / sampledUm2 : 0.0;
      }
      if (needEvents)
         em = EventMemo{ true, S.cf, blinkMask, wUm, hUm, t0, evSpan, zLo, zHi, sampledUm2 > 0 ? events / sampledUm2 : 0.0 };
   }
   out.dyes = (memo.perUm2[0] + memo.perUm2[1]) * out.fieldUm2;
   out.dyeBytes = out.fieldUm2 * (memo.perUm2[0] * kEstBlinkDyeBytes + memo.perUm2[1] * kEstContinuousDyeBytes);
   if (wantEvents)
   {
      out.events = em.perUm2 * out.fieldUm2 * (length / evSpan);
      out.eventBytes = out.events * kEstEventBytes;
   }
   return true;
}

std::string ScopeMemoryRefusal(const ScopeSpec& spec, int framesInFlight)
{
   const double budget = MemoryBudgetBytes();
   if (!(budget > 0))
      return std::string();
   // A small field is not estimated (2026-11-29, the user's choice: 512 px a side and below; here also at most
   // kNoEstimateUm across, so a coarse pixel's wide field is still checked): the estimate counts the dyes in sample
   // windows of a world of its own, 0.12-0.7 s before every cold movie, and such a field's few GB at most are not
   // what the check is for.
   {
      constexpr unsigned kNoEstimatePx = 512;
      constexpr double kNoEstimateUm = 64.0;
      unsigned W = 0, H = 0;
      ScopeSensorDims(spec, W, H);
      const double um = ScopeSpecGet(spec, "pixel-nm") / 1000.0;
      if (W <= kNoEstimatePx && H <= kNoEstimatePx && std::max(W, H) * um <= kNoEstimateUm)
         return std::string();
   }
   ScopeMemoryEstimate e;
   std::string err;
   if (!EstimateScopeMemory(spec, framesInFlight, e, err) || e.Total() <= budget)
      return std::string();
   // The largest square FOV within the budget: everything but the base and the kernels grows with the area.
   const double fixed = e.baseBytes + e.kernelBytes, perPx = (e.Total() - fixed) / (static_cast<double>(e.w) * e.h);
   const double side = perPx > 0 && budget > fixed ? std::floor(std::sqrt((budget - fixed) / perPx)) : 0.0;
   const double GB = 1e9;
   char b[640];
   std::snprintf(b, sizeof b,
                 "A %u x %u px field of view would need about %.1f GB of memory (labelled dyes %.1f GB: ~%.3g dyes in "
                 "the field; images %.1f GB; grids %.1f GB; PSF kernels %.1f GB); this PC has %.1f GB of RAM, of which "
                 "%.1f GB may be used. Make the field of view smaller (about %.0f x %.0f px fits here), or label fewer "
                 "targets or a lower labelling percentage.",
                 e.w, e.h, e.Total() / GB, e.dyeBytes / GB, e.dyes, e.imageBytes / GB, e.sceneBytes / GB,
                 e.kernelBytes / GB, PhysicalMemoryBytes() / GB, budget / GB, side, side);
   return b;
}

} // namespace sim
