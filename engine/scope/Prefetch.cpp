// SPDX-License-Identifier: BSD-3-Clause
// Work done ahead of a movie: prepare (the world and the PSF kernels, no frames) and a live host's prefetch (the
// world's blocks around the field, the mean-field scenes' dye tiles, the background maps, the lamp's images).
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"

#include "scope/Setup.h"
#include "scope/Cache.h"
#include "scope/BrightfieldMovie.h"
#include "scope/ContextState.h"
#include "base/Timing.h"
#include "imaging/BackgroundMap.h"
#include "imaging/PsfKernelCache.h"
#include "lightfield/LightRecords.h"
#include "photons/ClockMapView.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

// prepare=1: the shared world (MovieCache) and, for Fluorescence, the PSF
// kernels of the labels' states (ComputePsfKernelCache's memo and, with
// disk-cache 2, its file), so a movie that follows finds both ready. No
// frames (JS renderScopeMovie's prepare).
bool PrepareScope(const ScopeSpec& spec, ScopeMovieInfo& info, std::string& err)
{
   const auto t0 = std::chrono::steady_clock::now();
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   MovieCache& cache = scope::DefaultContext().State().movies;
   std::lock_guard<std::mutex> lock(cache.mutex);
   if (!ConfigureShared(cache, S.cf, err))
      return false;
   // The FOV's cells: packs (or takes from the block store) the blocks the
   // movie's query will touch. Assets and dyes stay with the movie (they
   // depend on its z range and labels).
   if (isc_cells_in_window(cache.source.World(), S.q.x0Um, S.q.y0Um, S.q.x1Um, S.q.y1Um, nullptr, 0) < 0)
   {
      err = "cell-field query failed";
      return false;
   }
   const double tWorld = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   bool anyKernel = false;
   bool epi = false, trans = false;
   ScopeLights(spec, epi, trans);
   if (epi)
   {
      std::vector<double> lambdas;
      for (int s : S.mounted)
         for (const StatePhysics* st : { &S.labels[static_cast<size_t>(s)].main, &S.labels[static_cast<size_t>(s)].pre })
            if (st->emits && st->detectedFraction > 0)
               lambdas.push_back(KernelWavelengthNm(st->lambdaNm));
      scope::DefaultContext().State().kernels->SetEntries(lambdas.size() + 1);
      for (double lambda : lambdas)
      {
         PsfKernelCache kernel;
         if (!ScopePsfKernel(spec, lambda, kernel, err))
            return false;
         anyKernel = anyKernel || kernel.valid;
      }
   }
   info = ScopeMovieInfo();
   info.width = S.W;
   info.height = S.H;
   info.frames = 0;
   info.querySec = tWorld;
   info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   info.description = anyKernel ? "prepared GibsonLanniZernike" : "prepared Gaussian";
   return true;
}

bool PrefetchScope(const ScopeSpec& spec, double marginUm, double budgetMs, LightHistory* history,
                   const LightState* light)
{
   ScopeSetup S;
   std::string err;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   MovieCache& cache = scope::DefaultContext().State().movies;
   std::unique_lock<std::mutex> lock(cache.mutex, std::try_to_lock);
   if (!lock.owns_lock() || !cache.haveWorld || !cache.world.SameWorld(S.cf))
      return false;
   if (!history || !light)
      return cache.source.Prefetch(S.q, marginUm, budgetMs);
   // The history's map with the light there (the memo's other entry), each dye on its clock there.
   const double zLo = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm - S.q.zHalfRangeUm : -1e3;
   const double zHi = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm + S.q.zHalfRangeUm : 1e3;
   const double g = marginUm + kMapMarginUm;
   const auto tMap = TimingClock::now();
   const std::shared_ptr<const ClockMapView> map =
      history->BuildMap(spec, *light, S.q.x0Um - g, S.q.y0Um - g, S.q.x1Um + g, S.q.y1Um + g, zLo, zHi, err);
   TimingLog("prefetch.map", TimingSince(tMap));
   if (!map)
      return false;
   const auto tCore = TimingClock::now();
   const bool ok = cache.source.SetClockMap(&map->buffer) && cache.source.Prefetch(S.q, marginUm, budgetMs, true);
   cache.source.SetClockMap(nullptr);
   TimingLog("prefetch.core", TimingSince(tCore), (std::to_string(budgetMs) + " ms budget").c_str());
   return ok;
}

// The mean-field scenes' dye tiles around the FOV made ahead (PlaneConvolution::PrefetchTiles), in a live view's spare
// time. True when none is missing (or there is no scene of this world).
bool PrefetchScopeTiles(const ScopeSpec& spec, double marginUm, double budgetMs)
{
   const auto t0 = TimingClock::now();
   ScopeSetup S;
   std::string err;
   if (!MakeScopeSetup(spec, S, err))
      return true;
   scope::ContextState& ctx = scope::DefaultContext().State();
   MovieCache& cache = ctx.movies;
   std::unique_lock<std::mutex> lock(cache.mutex, std::try_to_lock);
   if (!lock.owns_lock() || !cache.haveWorld || !cache.world.SameWorld(S.cf))
      return true;
   bool all = true;
   for (auto& kv : cache.meanField)
   {
      if (!kv.second || !kv.second->has)
         continue;
      const double left = budgetMs - 1000.0 * TimingSince(t0);
      if (!(left > 0))
         return false;
      all = kv.second->scene.PrefetchTiles(cache.source, marginUm, left) && all;
   }
   // The free imager's background maps of the neighbouring foci, and the lamp's images at the foci a step goes to.
   double left = budgetMs - 1000.0 * TimingSince(t0);
   if (!(left > 0))
      return false;
   all = ctx.bgMaps.MakeWanted(left) && all;
   left = budgetMs - 1000.0 * TimingSince(t0);
   if (!(left > 0))
      return false;
   all = ctx.lamp.Ahead(cache, left) && all;
   return all;
}

} // namespace sim
