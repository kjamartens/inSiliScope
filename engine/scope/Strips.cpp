// SPDX-License-Identifier: BSD-3-Clause
// A movie in strips of sensor rows (RenderScopeMovieStrips): the margin, the strip height the memory budget allows,
// whether a spec needs strips, and the strips rendered one after the other.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"

#include "scope/Setup.h"
#include "scope/Cache.h"
#include "scope/ContextState.h"
#include "scope/MemoryBudget.h"
#include "outputs/GroundTruth.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

// ---- a movie in strips (ScopeMovie.h) ----

unsigned ScopeStripMarginPx(const ScopeSpec& spec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const double um = std::max(1e-3, O("pixel-nm") / 1000.0);
   // The farthest a light reaches into a strip from outside it: a blink's or a per-dye splat's kernel, the mean
   // field's kernel, the 500 nm core box of the ground truth; plus the drift's xy range.
   double reach = std::max(O("psf-kernel-half-width-nm") / 1000.0, O("wf-kernel-um")) + 0.5;
   ScopeSetup S;
   std::string err;
   if (MakeScopeSetup(spec, S, err) && S.driftOn)
      reach += S.driftRange.MaxXyNm() / 1000.0;
   return static_cast<unsigned>(std::ceil(reach / um)) + 2;
}

namespace {
// The strips' memory budget: the host's, else MemoryBudgetBytes (in WebAssembly 2.5 GB of the module's 4 GB heap).
double StripBudgetBytes(double budgetBytes)
{
   double budget = budgetBytes > 0 ? budgetBytes : MemoryBudgetBytes();
#if defined(__EMSCRIPTEN__)
   if (!(budget > 0))
      budget = 2.5 * 1073741824.0;   // (the viewer module's heap is 4 GB; the browser's rest)
#endif
   return budget;
}
// The share of it a strip's dyes may hold (2026-11-23): the core lets the blocks a query has finished with go past
// that many dyes (SampleSource::SetDyeHardCap, core ABI 21), so a strip's dyes are walked through, not held whole (a
// strip of a dense 1600 px field held ~3 GB of dyes, one of a 5000 px field ~8 GB).
constexpr double kStripDyeShare = 0.2;
double StripDyeHardCap(double budget)
{
   return budget > 0 ? std::max(4e6, kStripDyeShare * budget / kEstBlinkDyeBytes) : 1e15;
}
} // namespace

unsigned ScopeStripRows(const ScopeSpec& spec, int framesInFlight, double budgetBytes)
{
   unsigned W = 0, H = 0;
   ScopeSpec whole = spec;
   whole.erase("window-y0");
   whole["window-rows"] = 1;   // (the strips' sensor cap)
   ScopeSensorDims(whole, W, H);
   whole.erase("window-rows");
   const double budget = StripBudgetBytes(budgetBytes);
   const unsigned m = ScopeStripMarginPx(whole), least = std::min(H, std::max(64u, 4 * m));
   if (!(budget > 0))
      return H;
   // A strip's dyes are held up to the hard cap's (RenderScopeMovieStrips), the rest walked through.
   const double dyeCapBytes = StripDyeHardCap(budget) * kEstBlinkDyeBytes;
   for (unsigned rows = H;; rows = (rows + 1) / 2)
   {
      if (rows <= least)
         return least;
      ScopeSpec w = whole;
      w["window-y0"] = 0;
      w["window-rows"] = std::min(H, rows + 2 * m);
      ScopeMemoryEstimate est;
      std::string err;
      if (EstimateScopeMemory(w, framesInFlight, est, err, true) &&
          est.Total() - est.dyeBytes + std::min(est.dyeBytes, dyeCapBytes) <= budget)
         return rows;
   }
}

bool ScopeNeedsStrips(const ScopeSpec& spec, int framesInFlight, double budgetBytes)
{
   ScopeSpec whole = spec;
   whole.erase("window-y0");
   whole["window-rows"] = 1;
   unsigned W = 0, H = 0;
   ScopeSensorDims(whole, W, H);
   if (W > kMaxFovPx || H > kMaxFovPx)
      return true;
   whole.erase("window-rows");
   return ScopeStripRows(whole, framesInFlight, budgetBytes) < H;
}

bool RenderScopeMovieStrips(const ScopeSpec& spec, unsigned stripRows, const ScopeRows& onRows, ScopeMovieInfo& info,
                            std::string& err, const ScopeProgress* progress)
{
   if (ScopeSpecGet(spec, "window-rows") > 0)
   {
      err = "a movie in strips makes its own windows (window-rows is set)";
      return false;
   }
   ScopeSpec whole = spec;
   whole["window-rows"] = 1;   // (the strips' sensor cap: kMaxStripFovPx)
   unsigned W = 0, H = 0;
   ScopeSensorDims(whole, W, H);
   whole.erase("window-rows");
   const unsigned rows = stripRows > 0 ? std::min(stripRows, H) : ScopeStripRows(whole, 32);
   const unsigned m = ScopeStripMarginPx(whole);
   // The strips' dyes walked through past the hard cap (StripDyeHardCap), the cap lifted after.
   struct HardCap
   {
      explicit HardCap(double dyes) { Set(dyes); }
      ~HardCap() { Set(1e15); }
      static void Set(double dyes)
      {
         MovieCache& cache = scope::DefaultContext().State().movies;
         std::lock_guard<std::mutex> lock(cache.mutex);
         cache.source.SetDyeHardCap(dyes);
      }
   } hardCap(StripDyeHardCap(StripBudgetBytes(0)));
   const unsigned strips = (H + rows - 1) / rows;
   GroundTruth* const gt = ActiveGroundTruth();
   const long gtBase = gt ? gt->frameBase : 0;
   const size_t gtFrom = gt ? gt->emitters.size() : 0;
   const GroundTruth::Window gtWas = gt ? gt->window : GroundTruth::Window();
   const auto t0 = std::chrono::steady_clock::now();
   bool ok = true, stopped = false;
   for (unsigned s = 0; s < strips && ok && !stopped; ++s)
   {
      const unsigned y0 = s * rows, y1 = std::min(H, y0 + rows);
      const unsigned wy0 = y0 > m ? y0 - m : 0, wy1 = std::min(H, y1 + m);
      ScopeSpec w = spec;
      w["window-y0"] = wy0;
      w["window-rows"] = wy1 - wy0;
      if (gt)
      {
         gt->frameBase = gtBase;   // (every strip's frames are the movie's)
         gt->window.on = true;
         gt->window.frames = s == 0;
         gt->window.rowY0 = wy0;
         gt->window.ownY0 = s == 0 ? -std::numeric_limits<double>::infinity() : static_cast<double>(y0 - wy0);
         gt->window.ownY1 = s + 1 == strips ? std::numeric_limits<double>::infinity() : static_cast<double>(y1 - wy0);
      }
      ScopeProgress stripProgress;
      if (progress)
         stripProgress = [&](const char* stage, double frac, const std::string& detail) {
            (*progress)(stage, (s + std::max(0.0, std::min(1.0, frac))) / strips, detail);
         };
      ScopeMovieInfo si;
      const unsigned skip = y0 - wy0, n = y1 - y0;
      ok = RenderScopeMovie(
         w,
         [&](long f, const std::vector<uint16_t>& adu) {
            if (s == 0 && f == 0)
            {
               info = si;   // (the description, before the first rows: a host writes it with them)
               info.height = H;
            }
            if (!onRows(f, y0, n, adu.data() + static_cast<size_t>(skip) * W))
            {
               stopped = true;
               return false;
            }
            return true;
         },
         si, err, progress ? &stripProgress : nullptr);
      if (s == 0)
         info = si;
      else
         info.blinks += si.blinks;
      // The world's dye cache emptied before the next strip (2026-11-20): it kept this strip's dyes while the next
      // one's were made (the viewer's heap 2.0 -> 2.8 -> 3.0 GB over the first strips at 1600 px, then out of memory in a
      // 1000-frame Record). The margin rows' blocks are made again.
      if (ok && !stopped && s + 1 < strips)
      {
         MovieCache& cache = scope::DefaultContext().State().movies;
         std::lock_guard<std::mutex> lock(cache.mutex);
         cache.source.TrimDyeCache(ScopeSpecGet(spec, "x"), ScopeSpecGet(spec, "y"));
      }
   }
   if (gt)
   {
      gt->window = gtWas;
      gt->frameBase = gtBase + info.frames;
      // frame-major (each strip's rows in frame order, the strips in order within a frame)
      std::stable_sort(gt->emitters.begin() + static_cast<std::ptrdiff_t>(gtFrom), gt->emitters.end(),
                       [](const GroundTruth::Emitter& a, const GroundTruth::Emitter& b) { return a.frame < b.frame; });
   }
   info.height = H;
   info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   return ok;
}

} // namespace sim
