// SPDX-License-Identifier: BSD-3-Clause
// The movie cache (private to the orchestrator): what the movies of one process share -- the world, the mean-field
// scenes per population, the dye counts and height columns, the surveys and running images of a live host.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#pragma once

#include "base/Parallel.h"
#include "base/Timing.h"
#include "imaging/PlaneConvolution.h"
#include "imaging/PlanePsf.h"
#include "imaging/PsfKernelCache.h"
#include "photophysics/BleachWeightMap.h"
#include "sample/DyeIndex.h"
#include "sample/Sample.h"
#include "scope/BrightfieldRender.h"
#include "scope/ScopeMovie.h"

#include "insiliscope/diagnostics.h"   // (QueryTimesOut: diagnostics, not the ABI)
#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <list>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace sim {

// A population's weight entries on its mean-field scene under a host's clock map (MapEntriesFor, 2026-10-15): on the
// lattice of the structure's map (its finest grid's nodes, ((tx + 1/2) h, (ty + 1/2) h), h <= kLightTileUm) over the
// scene's grid and one node beyond (the slot's cellMap: each grid cell reads them log-bilinearly, as a dye reads the
// map), per height band when the map changes with height (edges: world um between the bands, SetWeightBands), each
// entry's clock pair (ClockPairAt) at its node and its band's middle dye plane, band-major ((band x nty + ty) x ntx +
// tx). A rate population's decay per entry (rates; null when it is the same everywhere: decay0) is fixed while the map
// is.
struct MapEntries
{
   size_t ntx = 0, nty = 0, nb = 1;
   std::vector<double> edges;
   std::vector<double> a, b;
   size_t nBounds = 0;   // DOSE: its epochs' bounds per entry (epochs - 1)
   std::vector<double> bounds;
   std::shared_ptr<const std::vector<float>> rates;
   double decay0 = 0;
   // The map changes with height (zDep): the bands hold for [tqSec, tqSec + 2 span], the next window's entries are
   // those of tqSec + span (a live state's next basis is made ahead for them, 2026-11-11).
   bool zDep = false;
   double tqSec = 0.0;
   size_t Count() const { return a.size(); }
   const double* Bounds(size_t i) const { return nBounds ? &bounds[i * nBounds] : nullptr; }
};

// Movies made by one process (the cli; the viewer's worker, one after the
// other) share one world, one BrightField scene and the mean-field scenes,
// so a repeat, or a new focus, frame count, PSF or noise setting, reuses the
// built cells, microtubules, dyes, dye tiles and spectra. The answers are
// the same as with fresh objects (every answer of the core is a pure
// function of seed, params, labels and window; the caches are for speed
// only); a mutex keeps concurrent callers serial.
struct MeanFieldSlot
{
   PlaneConvolution scene;
   std::unique_ptr<PlanePsf> psf;
   PsfKernelCache psfCache;
   int upscale = 0;
   double gauss[4] = { 0, 0, 0, 0 };
   bool gpuMode = false, has = false;
   // The accelerator could not keep the scene's planes (PlaneConvolution::AccelTooBig): the population's scenes are the
   // CPU's from then on (a new scene on the GPU's grid would first fail there and be made again).
   bool accelTooBig = false;
   long psfVersion = 0;
   // AnchorMeanField: the pose (FOV origin, world um) the scene is kept at.
   bool anchored = false;
   double anchorX = 0, anchorY = 0;
   // A varying pattern's state scene: the first frame of the movie that used it last (BuildMeanFieldNode).
   long frame0 = 0;
   bool frame0Set = false;
   // A host's map (MapEntriesFor): the grid (geometry) and lattice its entries were made for, each grid cell's place
   // between them (the scene's weight map), and the population's weight entries by (map, grid, population).
   std::vector<double> tileGeom;
   std::shared_ptr<const BleachWeightMap> cellMap;
   std::vector<double> entKey;
   std::shared_ptr<const MapEntries> ent;
};

// Two rects of one size, a rounding apart (CountRect, MovedColumn): um.
constexpr double kSameSizeUm = 1e-9;

struct MovieCache
{
   std::mutex mutex;
   // SetScopeShortcuts (ScopeMovie.h): the stage-move shortcuts on.
   std::atomic<bool> shortcuts{ true };
   // The scenes' background (the context's; set on every scene of a slot).
   PlaneBackground* background = nullptr;
#if !defined(__EMSCRIPTEN__)
   // The dye indexes made ahead (the context's; none: no index is made ahead).
   DyeIndexPrefetch* dyeAhead = nullptr;
#endif
   SampleSource source;
   SampleSettings world;
   bool haveWorld = false;
   uint64_t version = 0;      // the cells (seed, params): the BrightField scene
   uint64_t dyeVersion = 0;   // the dyes too (labels): the mean-field dye tiles
   BrightfieldScene brightfield;
   // Mean-field scenes by population (structure x 4 + state).
   std::map<int, std::unique_ptr<MeanFieldSlot>> meanField;
   // MapEntriesFor's entries by key, shared by the slots (a stepping pattern's state scenes ask for the same ones), the
   // most recently made last (kSharedEntries kept).
   std::vector<std::pair<std::vector<double>, std::shared_ptr<const MapEntries>>> sharedEntries;
   bool live = false;   // the movie is a live frame (CarryRunningImages)
   // SlabQuantiles' answers by rect, heights, structure and count while dyeVersion stands (2026-11-29): the survey of a
   // light that changes with height asked for the same quantiles every frame (~50 ms at 256 px, a walk over the dye
   // index); the dyes' heights are fixed by the world and labels, so the answer is the same.
   struct QuantileMemo
   {
      uint64_t version = 0;
      double box[6] = {};
      int s = 0, K = 0;
      bool ok = false;
      std::vector<double> z;
   };
   std::vector<QuantileMemo> quantileMemos;   // the most recently used last
   static constexpr size_t kQuantileMemos = 8;
   bool SlabQuantilesKept(double x0, double y0, double x1, double y1, double zLo, double zHi, int s, int K,
                          std::vector<double>& out)
   {
      const double box[6] = { x0, y0, x1, y1, zLo, zHi };
      for (size_t i = 0; i < quantileMemos.size(); ++i)
      {
         const QuantileMemo& q = quantileMemos[i];
         if (q.version == dyeVersion && q.s == s && q.K == K && std::equal(box, box + 6, q.box))
         {
            QuantileMemo keep = q;
            quantileMemos.erase(quantileMemos.begin() + static_cast<long>(i));
            quantileMemos.push_back(keep);
            out = keep.z;
            return keep.ok;
         }
      }
      QuantileMemo q;
      q.version = dyeVersion;
      std::copy(box, box + 6, q.box);
      q.s = s;
      q.K = K;
      q.ok = SlabQuantiles(x0, y0, x1, y1, zLo, zHi, s, K, out);
      q.z = out;
      if (!q.ok)
         return false;   // (a failed query is asked again)
      quantileMemos.push_back(std::move(q));
      if (quantileMemos.size() > kQuantileMemos)
         quantileMemos.erase(quantileMemos.begin());
      return true;
   }
#if !defined(__EMSCRIPTEN__)
   // Dye counts from dye indexes (DyeIndex): each spans the rect asked grown by kDyeIndexPadUm, so the FOV's slab, a
   // live FOV that drifts (a new rect every frame) and a focus scrub share one. Live (native) keeps one made ahead
   // kDyeIndexAheadUm around the query rect (DyeIndexPrefetch), asked for when the rect comes within kDyeIndexLowUm of
   // the edge of every index made or asked for. -1 on a core failure.
   std::vector<DyeIndex> dyeIndexes;   // the most recently made last
   static constexpr size_t kDyeIndexes = 2;
   static constexpr double kDyeIndexPadUm = 2.0;
   static constexpr double kDyeIndexNearUm = 1.0;   // live: a rect this close to one counted before is a moving FOV
#if !defined(__EMSCRIPTEN__)
   static constexpr double kDyeIndexAheadUm = 4.0, kDyeIndexLowUm = 2.5;
#endif
   const DyeIndex& KeepIndex(DyeIndex&& ix)
   {
      ix.version = dyeVersion;
      if (dyeIndexes.size() >= kDyeIndexes)
         dyeIndexes.erase(dyeIndexes.begin());
      dyeIndexes.push_back(std::move(ix));
      return dyeIndexes.back();
   }
   // Whether an index ahead is made, being made or asked for over the rect (live, native).
   bool IndexAhead(double x0, double y0, double x1, double y1)
   {
#if !defined(__EMSCRIPTEN__)
      return live && dyeAhead && dyeAhead->Ahead(world, x0, y0, x1, y1);
#else
      (void)x0, (void)y0, (void)x1, (void)y1;
      return false;
#endif
   }
   void PrefetchAround(double x0, double y0, double x1, double y1)
   {
#if !defined(__EMSCRIPTEN__)
      if (!live || !dyeAhead)
         return;
      for (const DyeIndex& ix : dyeIndexes)
         if (ix.version == dyeVersion && ix.Margin(x0, y0, x1, y1) >= kDyeIndexLowUm)
            return;
      const double l = kDyeIndexLowUm, a = kDyeIndexAheadUm;
      if (dyeAhead->Ahead(world, x0 - l, y0 - l, x1 + l, y1 + l))
         return;
      long box[4] = { static_cast<long>(std::floor(x0 - a)), static_cast<long>(std::floor(y0 - a)), 0, 0 };
      box[2] = static_cast<long>(std::ceil(x1 + a)) - box[0];
      box[3] = static_cast<long>(std::ceil(y1 + a)) - box[1];
      dyeAhead->Request(world, box);
#else
      (void)x0, (void)y0, (void)x1, (void)y1;
#endif
   }
   // An index over the rect: one kept, else (live) the one made ahead (with make, waited for while being made), else
   // with make one made now.
   const DyeIndex* IndexOver(double x0, double y0, double x1, double y1, bool make)
   {
      PrefetchAround(x0, y0, x1, y1);
      for (const DyeIndex& ix : dyeIndexes)
         if (ix.version == dyeVersion && ix.Covers(x0, y0, x1, y1))
            return &ix;
#if !defined(__EMSCRIPTEN__)
      if (live && dyeAhead)
      {
         DyeIndex ix;
         if (dyeAhead->Take(world, x0, y0, x1, y1, make, ix))
         {
            const DyeIndex& kept = KeepIndex(std::move(ix));
            PrefetchAround(x0, y0, x1, y1);
            return &kept;
         }
      }
#endif
      if (!make)
         return nullptr;
      DyeIndex ix;
      const double p = kDyeIndexPadUm;
      const long bx0 = static_cast<long>(std::floor(x0 - p)), by0 = static_cast<long>(std::floor(y0 - p));
      if (!BuildDyeIndex(source, bx0, by0, static_cast<long>(std::ceil(x1 + p)) - bx0,
                         static_cast<long>(std::ceil(y1 + p)) - by0, true, nullptr, ix, "fl.dye-index"))
         return nullptr;
      const DyeIndex& kept = KeepIndex(std::move(ix));
      PrefetchAround(x0, y0, x1, y1);
      return &kept;
   }
   // A rect no index spans is counted by the core (Density3d, one bin: the same count), the box's count kept; asked
   // again at other heights (a focus scrub), or in live close to one counted before (a drifting FOV), it gets an index
   // (live: the core still while one is made ahead). So a single movie builds none for a count it reads once (the FOV's
   // nSlab: 0.4 s of a 48 um WideField field in the viewer's WASM).
   struct SlabCount
   {
      double box[6];
      int mask;
      uint64_t version;
      long n;
   };
   std::vector<SlabCount> slabCounts;
   static constexpr size_t kSlabCounts = 16;
   long CountSlab(double x0, double y0, double x1, double y1, double zLo, double zHi, int mask)
   {
      const double rect[4] = { x0, y0, x1, y1 }, box[6] = { x0, y0, x1, y1, zLo, zHi };
      const DyeIndex* ix = IndexOver(x0, y0, x1, y1, false);
      if (!ix)
      {
         bool seen = false;
         for (const SlabCount& c : slabCounts)
         {
            if (c.version != dyeVersion)
               continue;
            if (std::equal(rect, rect + 4, c.box))
            {
               if (c.box[4] == zLo && c.box[5] == zHi)
               {
                  if (c.mask == mask)
                     return c.n;
               }
               else
                  seen = true;
            }
            else if (live)
            {
               bool near = true;
               for (int i = 0; i < 4; ++i)
                  near = near && std::fabs(c.box[i] - rect[i]) <= kDyeIndexNearUm;
               seen = seen || near;
            }
         }
         if (!seen || IndexAhead(x0, y0, x1, y1))
         {
            float one = 0;
            const long n = CountRect(x0, y0, x1, y1, zLo, zHi, mask);
            if (n >= 0)
            {
               if (slabCounts.size() >= kSlabCounts)
                  slabCounts.erase(slabCounts.begin());
               SlabCount c;
               std::copy(box, box + 6, c.box);
               c.mask = mask;
               c.version = dyeVersion;
               c.n = n;
               slabCounts.push_back(c);
            }
            return n;
         }
         ix = IndexOver(x0, y0, x1, y1, true);
         if (!ix)
            return -1;
      }
      long n = 0;
      for (size_t s = 0; s < ix->s.size(); ++s)
         if ((mask >> s) & 1)
            n += ix->Count(static_cast<int>(s), x0, y0, x1, y1, zLo, zHi);
      return n;
   }
   // The heights, sorted, of structure s's dyes in the index bins the rect's edge cuts (those inside the rect), at
   // every height: per index, rect and structure.
   struct CutMemo
   {
      const DyeIndex* ix = nullptr;
      uint64_t version = 0;
      double rect[4] = { 0, 0, 0, 0 };
      int s = 0;
      std::shared_ptr<const std::vector<double>> z;        // the bins' runs, one after another
      std::shared_ptr<const std::vector<size_t>> ends;     // run k = z[ends[k] .. ends[k + 1])
   };
   std::vector<CutMemo> cutMemos;   // the most recently made last
   CutMemo CutHeights(const DyeIndex& ix, int s, double x0, double y0, double x1, double y1)
   {
      const double rect[4] = { x0, y0, x1, y1 };
      for (const CutMemo& c : cutMemos)
         if (c.ix == &ix && c.version == ix.version && c.s == s && std::equal(rect, rect + 4, c.rect))
            return c;
      const double inf = std::numeric_limits<double>::infinity();
      auto z = std::make_shared<std::vector<double>>();
      // (Each bin's dyes are sorted by height already, so those of a bin that are in the rect are too: a run per
      // bin, z[ends[k] .. ends[k + 1]), none sorted again -- a rect that creeps under drift asks every frame, and
      // sorting the ~400 k heights of a 256 px field's edge bins was most of its survey.)
      auto ends = std::make_shared<std::vector<size_t>>(1, 0);
      ix.Bins(s, x0, y0, x1, y1, -inf, inf, [&](const DyeIndex::Dye* b, const DyeIndex::Dye* e, bool full) {
         if (full)
            return;
         for (const DyeIndex::Dye* p = b; p < e; ++p)
            if (DyeIndex::In(*p, x0, y0, x1, y1))
               z->push_back(p->z);
         if (z->size() > ends->back())
            ends->push_back(z->size());
      });
      CutMemo c;
      c.ix = &ix;
      c.version = ix.version;
      std::copy(rect, rect + 4, c.rect);
      c.s = s;
      c.z = z;
      c.ends = ends;
      if (cutMemos.size() >= 8)
         cutMemos.erase(cutMemos.begin());
      cutMemos.push_back(c);
      return c;
   }
   // The heights of structure s's dyes in the rect and [zLo, zHi) at K quantiles ((k + 1/2) / K: the m-th smallest,
   // m = floor((k + 1/2) / K n); none without dyes): the smallest height h with more than m of them at or below it, by
   // bisection over the doubles in order (their bits, sign folded), counting the bins' sorted heights.
   bool SlabQuantiles(double x0, double y0, double x1, double y1, double zLo, double zHi, int s, int K,
                      std::vector<double>& out)
   {
      out.clear();
      const DyeIndex* ix = IndexOver(x0, y0, x1, y1, true);
      if (!ix)
         return false;
      // The rect's heights in [zLo, zHi): whole bins as runs, the cut bins' dyes in the rect sorted in one -- that
      // one kept per rect at every height (CutHeights; 2026-11-29: the rect's edge bins hold ~400 k dyes at 128 px,
      // filtered and sorted again at every focus step, most of the survey's ~10 ms), its part in [zLo, zHi) here.
      std::vector<std::pair<const DyeIndex::Dye*, const DyeIndex::Dye*>> runs;
      size_t n = 0;
      ix->Bins(s, x0, y0, x1, y1, zLo, zHi, [&](const DyeIndex::Dye* b, const DyeIndex::Dye* e, bool full) {
         if (full)
         {
            runs.push_back({ b, e });
            n += static_cast<size_t>(e - b);
         }
      });
      const CutMemo cutAll = CutHeights(*ix, s, x0, y0, x1, y1);
      std::vector<std::pair<const double*, const double*>> cutRuns;
      for (size_t k = 0; k + 1 < cutAll.ends->size(); ++k)
      {
         const double* const b0 = cutAll.z->data() + (*cutAll.ends)[k];
         const double* const e0 = cutAll.z->data() + (*cutAll.ends)[k + 1];
         const double* const b = std::lower_bound(b0, e0, zLo);
         const double* const e = std::lower_bound(b, e0, zHi);
         if (e > b)
         {
            cutRuns.push_back({ b, e });
            n += static_cast<size_t>(e - b);
         }
      }
      auto key = [](double v) {
         uint64_t b;
         std::memcpy(&b, &v, sizeof b);
         return (b >> 63) ? ~b : b | (uint64_t(1) << 63);
      };
      auto value = [](uint64_t k) {
         const uint64_t b = (k >> 63) ? k & ~(uint64_t(1) << 63) : ~k;
         double v;
         std::memcpy(&v, &b, sizeof v);
         return v;
      };
      auto atOrBelow = [&](double t) {
         size_t c = 0;
         for (const auto& r : cutRuns)
            c += static_cast<size_t>(std::upper_bound(r.first, r.second, t) - r.first);
         for (const auto& r : runs)
            c += static_cast<size_t>(std::upper_bound(r.first, r.second, t, DyeIndex::Above) - r.first);
         return c;
      };
      // (Each quantile its own bisection: side by side, 2026-11-29 -- ~60 steps over every bin's heights each, most
      // of a live focus step's survey.)
      if (n > 0)
      {
         out.assign(static_cast<size_t>(K), 0.0);
         ParallelFor(static_cast<unsigned>(K), [&](unsigned k) {
            const size_t m = static_cast<size_t>((k + 0.5) / K * static_cast<double>(n));
            // atOrBelow(value(lo)) <= m < atOrBelow(value(hi)). Each run keeps the part the answer can still be in
            // (2026-11-29): the heights at or below the lower bound are counted for good (below), those above the
            // upper bound never count again, so a step searches what is left of each run, not the run -- the same
            // counts; ~60 steps over ~1700 runs' whole lengths were most of a survey on one thread.
            std::vector<std::pair<const DyeIndex::Dye*, const DyeIndex::Dye*>> rw = runs;
            std::vector<std::pair<const double*, const double*>> cw = cutRuns;
            std::vector<const DyeIndex::Dye*> ru(rw.size());
            std::vector<const double*> cu(cw.size());
            size_t below = 0;   // heights at or below the lower bound
            uint64_t lo = key(zLo) - 1, hi = key(zHi);
            while (hi - lo > 1)
            {
               const uint64_t mid = lo + (hi - lo) / 2;
               const double t = value(mid);
               size_t c = below;
               for (size_t i = 0; i < cw.size(); ++i)
               {
                  cu[i] = std::upper_bound(cw[i].first, cw[i].second, t);
                  c += static_cast<size_t>(cu[i] - cw[i].first);
               }
               for (size_t i = 0; i < rw.size(); ++i)
               {
                  ru[i] = std::upper_bound(rw[i].first, rw[i].second, t, DyeIndex::Above);
                  c += static_cast<size_t>(ru[i] - rw[i].first);
               }
               if (c > m)
               {
                  hi = mid;
                  for (size_t i = 0; i < cw.size(); ++i)
                     cw[i].second = cu[i];
                  for (size_t i = 0; i < rw.size(); ++i)
                     rw[i].second = ru[i];
               }
               else
               {
                  lo = mid;
                  below = c;
                  for (size_t i = 0; i < cw.size(); ++i)
                     cw[i].first = cu[i];
                  for (size_t i = 0; i < rw.size(); ++i)
                     rw[i].first = ru[i];
               }
            }
            out[k] = value(hi);
         });
      }
      return true;
   }
#else
   // Dye counts (the mean-field switch's nZ, nSlab, nZLit) from a column's dye heights, sorted per structure (one
   // sites query per column rect and dyeVersion): z in [zLo, zHi) and the rect as the core's ForEachDye filters, so a
   // count = Density3d's with one bin. The boxes' heights follow the focus, so a count per box (as until 2026-10-14)
   // missed at every focus step: 37-65 ms of each z step of a live WideField scrub. -1 on a core failure.
   // (2026-11-29: a moved column is its kept one's heights plus the strips entered less the strips left, each a
   // sorted piece shared with the columns it came from -- the heights are z + add - rem as a multiset --, not a new
   // list merged from the whole old one: that merge, of ~3 M heights per structure, was most of the dye count of a
   // stage move in the viewer. Past kColumnPieces pieces they are merged in, once.)
   using Heights = std::shared_ptr<const std::vector<double>>;
   struct SlabColumn
   {
      double rect[4];
      uint64_t version = 0;
      std::vector<Heights> z;                       // per structure, sorted (null: none)
      std::vector<std::vector<Heights>> add, rem;   // per structure: sorted pieces
      // The heights of structure s below t / at or below t.
      template <class Bound>
      size_t Count(size_t s, double t, Bound bound) const
      {
         size_t n = 0;
         if (s < z.size() && z[s])
            n += static_cast<size_t>(bound(z[s]->begin(), z[s]->end(), t) - z[s]->begin());
         if (s < add.size())
            for (const Heights& v : add[s])
               n += static_cast<size_t>(bound(v->begin(), v->end(), t) - v->begin());
         if (s < rem.size())
            for (const Heights& v : rem[s])
               n -= static_cast<size_t>(bound(v->begin(), v->end(), t) - v->begin());
         return n;
      }
      size_t Below(size_t s, double t) const
      {
         return Count(s, t, [](std::vector<double>::const_iterator a, std::vector<double>::const_iterator b, double v) {
            return std::lower_bound(a, b, v);
         });
      }
      size_t AtOrBelow(size_t s, double t) const
      {
         return Count(s, t, [](std::vector<double>::const_iterator a, std::vector<double>::const_iterator b, double v) {
            return std::upper_bound(a, b, v);
         });
      }
      bool Plain(size_t s) const { return (s >= add.size() || add[s].empty()) && (s >= rem.size() || rem[s].empty()); }
   };
   static constexpr size_t kColumnPieces = 24;
   // Structure s's pieces merged into its heights: the old list less each height left (once), merged with those
   // entered. False when a height left is not in the list (the column is then made anew).
   static bool CompactColumn(SlabColumn& c, size_t s)
   {
      static const std::vector<double> none;
      const std::vector<double>& old = s < c.z.size() && c.z[s] ? *c.z[s] : none;
      std::vector<double> a, r;
      for (const Heights& v : c.add[s])
         a.insert(a.end(), v->begin(), v->end());
      for (const Heights& v : c.rem[s])
         r.insert(r.end(), v->begin(), v->end());
      std::sort(a.begin(), a.end());
      std::sort(r.begin(), r.end());
      // old and the entered merged, less each height left once (one that entered since the old list was made too).
      std::vector<double> all(old.size() + a.size());
      std::merge(old.begin(), old.end(), a.begin(), a.end(), all.begin());
      std::vector<double> kept;
      kept.reserve(all.size());
      size_t j = 0;
      for (double v : all)
      {
         if (j < r.size() && r[j] == v)
         {
            ++j;
            continue;
         }
         if (j < r.size() && r[j] < v)
            return false;
         kept.push_back(v);
      }
      if (j != r.size())
         return false;
      c.z[s] = std::make_shared<const std::vector<double>>(std::move(kept));
      c.add[s].clear();
      c.rem[s].clear();
      return true;
   }
   std::vector<SlabColumn> slabColumns;
   static constexpr size_t kSlabColumns = 4;
   static constexpr double kSlabStripUm = 4;
   SlabColumn* Column(double x0, double y0, double x1, double y1)
   {
      const double rect[4] = { x0, y0, x1, y1 };
      for (SlabColumn& c : slabColumns)
         if (c.version == dyeVersion && std::equal(rect, rect + 4, c.rect))
            return &c;
      const double inf = std::numeric_limits<double>::infinity();
      SlabColumn c;
      std::copy(rect, rect + 4, c.rect);
      c.version = dyeVersion;
      if (MovedColumn(x0, y0, x1, y1, c))
      {
         if (slabColumns.size() >= kSlabColumns)
            slabColumns.erase(slabColumns.begin());
         slabColumns.push_back(std::move(c));
         return &slabColumns.back();
      }
      // In strips of kSlabStripUm (half-open in x as the core's filter, the boundaries shared, so each dye is in one
      // strip), keeping the heights only: a whole column's sites at once (5 doubles per dye, and the core's own copy)
      // took > 1 GB for the ~7 M dyes of a 48 um WideField field, past the viewer's 2 GB WASM heap (2026-10-16).
      const int strips = std::max(1, static_cast<int>(std::ceil((x1 - x0) / kSlabStripUm)));
      auto edge = [&](int k) { return k == 0 ? x0 : k == strips ? x1 : x0 + (x1 - x0) * k / strips; };
      std::vector<double> rows;
      std::vector<std::vector<double>> zs;
      for (int k = 0; k < strips; ++k)
      {
         if (!source.Sites(edge(k), y0, edge(k + 1), y1, -inf, inf, rows))
            return nullptr;
         for (size_t i = 0; i + ISC_SITE_STRIDE <= rows.size(); i += ISC_SITE_STRIDE)
         {
            const size_t s = static_cast<size_t>(rows[i + 4]);
            if (s >= zs.size())
               zs.resize(s + 1);
            zs[s].push_back(rows[i + 2]);
         }
      }
      c.z.clear();
      for (std::vector<double>& v : zs)
      {
         SortHeights(v);
         c.z.push_back(std::make_shared<const std::vector<double>>(std::move(v)));
      }
      c.add.assign(c.z.size(), {});
      c.rem.assign(c.z.size(), {});
      if (slabColumns.size() >= kSlabColumns)
         slabColumns.erase(slabColumns.begin());
      slabColumns.push_back(std::move(c));
      return &slabColumns.back();
   }
   // A moved rect's column (2026-11-13) from a kept column of the same size within half of it: its heights less those of
   // the strips the rect left, plus those of the strips it entered (the core's filter is half-open, so each dye is in
   // one piece: the same sorted heights as a column made anew). A live SIM stage move in the viewer made the survey's
   // column anew, ~220 ms. False (c untouched) when none is near, or on a core failure.
   bool MovedColumn(double x0, double y0, double x1, double y1, SlabColumn& c)
   {
      if (!shortcuts.load())
         return false;
      const double w = x1 - x0, h = y1 - y0;
      const SlabColumn* best = nullptr;
      double bestMove = 1.0;
      for (const SlabColumn& o : slabColumns)
         if (o.version == dyeVersion && std::fabs((o.rect[2] - o.rect[0]) - w) <= kSameSizeUm &&
             std::fabs((o.rect[3] - o.rect[1]) - h) <= kSameSizeUm)   // (within a rounding: CountRect)
         {
            const double mv = (std::fabs(o.rect[0] - x0) + std::fabs(o.rect[1] - y0)) / (0.5 * std::min(w, h));
            if (mv < bestMove)
               best = &o, bestMove = mv;
         }
      if (!best)
      {
         TimingLog("fl.column-anew.none", 0.0);
         return false;
      }
      const double inf = std::numeric_limits<double>::infinity();
      const double cx0 = best->rect[0], cy0 = best->rect[1], cx1 = best->rect[2], cy1 = best->rect[3];
      std::vector<std::vector<double>> add, rem;
      std::vector<double> rows;
      double colSites = 0, colCells = 0, colGenerate = 0, colBuilt = 0, colBlocks = 0, colDyes = 0;
      struct ColLog
      {
         double &s, &c, &g, &b, &k, &d;
         ~ColLog()
         {
            if (s > 0.02)
            {
               TimingLog("fl.column.sites", s);
               TimingLog("fl.column.cells", c);
               TimingLog("fl.column.generate", g);
            }
         }
      } colLog{ colSites, colCells, colGenerate, colBuilt, colBlocks, colDyes };
      auto take = [&](double a0, double b0, double a1, double b1, std::vector<std::vector<double>>& to) {
         if (!(a1 > a0) || !(b1 > b0))
            return true;
         const auto tS = TimingClock::now();
         if (!source.Sites(a0, b0, a1, b1, -inf, inf, rows))
            return false;
         // (what the strip's walk took in the core: the cells' assets, the dye blocks made; phases fl.column.*)
         double q[11] = { 0 };
         isc::QueryTimesOut(q, 11);
         colSites += TimingSince(tS);
         colCells += q[1];
         colGenerate += q[2];
         colBuilt += q[10];
         colBlocks += q[6];
         colDyes += static_cast<double>(rows.size() / ISC_SITE_STRIDE);
         for (size_t i = 0; i + ISC_SITE_STRIDE <= rows.size(); i += ISC_SITE_STRIDE)
         {
            const size_t st = static_cast<size_t>(rows[i + 4]);
            if (st >= to.size())
               to.resize(st + 1);
            to[st].push_back(rows[i + 2]);
         }
         return true;
      };
      // x first ([x0, x1) x [cy0, cy1)), then y; each edge by itself (take(a, b) with a >= b is empty).
      bool ok = take(x0, cy0, cx0, cy1, add) && take(cx0, cy0, x0, cy1, rem) && take(cx1, cy0, x1, cy1, add) &&
                take(x1, cy0, cx1, cy1, rem);
      ok = ok && take(x0, y0, x1, cy0, add) && take(x0, cy0, x1, y0, rem) && take(x0, cy1, x1, y1, add) &&
           take(x0, y1, x1, cy1, rem);
      if (!ok)
         return false;
      // The kept column's heights and pieces (shared), plus this move's strips as pieces.
      const size_t ns = std::max({ best->z.size(), add.size(), rem.size() });
      c.z = best->z;
      c.add = best->add;
      c.rem = best->rem;
      c.z.resize(ns);
      c.add.resize(ns);
      c.rem.resize(ns);
      for (size_t st = 0; st < ns; ++st)
      {
         if (st < add.size() && !add[st].empty())
         {
            std::sort(add[st].begin(), add[st].end());
            c.add[st].push_back(std::make_shared<const std::vector<double>>(std::move(add[st])));
         }
         if (st < rem.size() && !rem[st].empty())
         {
            std::sort(rem[st].begin(), rem[st].end());
            c.rem[st].push_back(std::make_shared<const std::vector<double>>(std::move(rem[st])));
         }
         if (c.add[st].size() + c.rem[st].size() > kColumnPieces && !CompactColumn(c, st))
         {
            TimingLog("fl.column-anew.lacks", 0.0);
            return false;   // (a height left that the column lacks: make the column anew)
         }
      }
      return true;
   }
   // A rect without a column is counted by the core (Density3d, one bin: the same count), the box's count kept; asked
   // again at other heights (a focus scrub) it gets its column. So a single movie builds no column for a count it
   // reads once (the FOV's nSlab: 0.4 s of a 48 um WideField field in the viewer's WASM).
   struct SlabCount
   {
      double box[6];
      int mask;
      uint64_t version;
      long n;
   };
   std::vector<SlabCount> slabCounts;
   long CountSlab(double x0, double y0, double x1, double y1, double zLo, double zHi, int mask)
   {
      const double rect[4] = { x0, y0, x1, y1 }, box[6] = { x0, y0, x1, y1, zLo, zHi };
      bool hasColumn = false, seen = false;
      for (const SlabColumn& c : slabColumns)
         hasColumn = hasColumn || (c.version == dyeVersion && std::equal(rect, rect + 4, c.rect));
      if (!hasColumn)
      {
         for (const SlabCount& c : slabCounts)
            if (c.version == dyeVersion && std::equal(rect, rect + 4, c.box))
            {
               if (c.box[4] == zLo && c.box[5] == zHi)
               {
                  if (c.mask == mask)
                     return c.n;
               }
               else
                  seen = true;
            }
         // (seen at other heights: the slabs between, when near; else, a focus scrub, the column below)
         const long n = CountRect(x0, y0, x1, y1, zLo, zHi, mask, !seen);
         if (n != -2)
         {
            if (n >= 0)
            {
               if (slabCounts.size() >= 4 * kSlabColumns)
                  slabCounts.erase(slabCounts.begin());
               SlabCount c;
               std::copy(box, box + 6, c.box);
               c.mask = mask;
               c.version = dyeVersion;
               c.n = n;
               slabCounts.push_back(c);
            }
            return n;
         }
      }
      const SlabColumn* col = Column(x0, y0, x1, y1);
      if (!col)
         return -1;
      long n = 0;
      for (size_t s = 0; s < col->z.size(); ++s)
         if ((mask >> s) & 1)
            n += static_cast<long>(col->Below(s, zHi)) - static_cast<long>(col->Below(s, zLo));
      return n;
   }
   // The heights of structure s's dyes in [zLo, zHi) of the column at K quantiles ((k + 1/2) / K; none without dyes).
   bool SlabQuantiles(double x0, double y0, double x1, double y1, double zLo, double zHi, int s, int K,
                      std::vector<double>& out)
   {
      out.clear();
      const SlabColumn* col = Column(x0, y0, x1, y1);
      if (!col)
         return false;
      if (s < 0 || static_cast<size_t>(s) >= col->z.size())
         return true;
      const size_t ss = static_cast<size_t>(s);
      const size_t lo = col->Below(ss, zLo), hi = col->Below(ss, zHi);
      if (col->Plain(ss))
      {
         for (int k = 0; hi > lo && k < K; ++k)
            out.push_back((*col->z[ss])[lo + static_cast<size_t>((k + 0.5) / K * static_cast<double>(hi - lo))]);
         return true;
      }
      // With pieces: the height of rank m among all (0-based) = the smallest height with more than m at or below it,
      // by bisection over the doubles in order (their bits, sign folded), as the dye index's quantiles.
      auto key = [](double v) {
         uint64_t b;
         std::memcpy(&b, &v, sizeof b);
         return (b >> 63) ? ~b : b | (uint64_t(1) << 63);
      };
      auto value = [](uint64_t q) {
         const uint64_t b = (q >> 63) ? q & ~(uint64_t(1) << 63) : ~q;
         double v;
         std::memcpy(&v, &b, sizeof v);
         return v;
      };
      for (int k = 0; hi > lo && k < K; ++k)
      {
         const size_t m = lo + static_cast<size_t>((k + 0.5) / K * static_cast<double>(hi - lo));
         uint64_t a = key(zLo) - 1, b = key(zHi);
         while (b - a > 1)
         {
            const uint64_t mid = a + (b - a) / 2;
            (col->AtOrBelow(ss, value(mid)) > m ? b : a) = mid;
         }
         out.push_back(value(b));
      }
      return true;
   }
#endif
   // A box's dye count (2026-11-13): from a kept count of the same rect size and mask nearby (moved in x and y by less
   // than half the rect, its z bounds by less than half its z range, or the same infinite ones), that count less the
   // strips and slabs the box left plus those it entered: the core's filter is half-open (x0 <= x < x1, zLo <= z < zHi),
   // so the pieces share their edges and each dye counts once -- the same number. A live stage move counted its whole
   // rect again (40-300 ms in the viewer's WASM), a first focus step there built a column of every dye's height
   // (~0.8 s for 5 M dyes). Else (none nearby) the core over the whole box when whole, or -2. -1 on a core failure.
   long CountRect(double x0, double y0, double x1, double y1, double zLo, double zHi, int mask, bool whole = true)
   {
      float one = 0;
      bool coreFailed = false;
      auto core = [&](double a0, double b0, double a1, double b1, double zl, double zh) -> long {
         if (!(a1 > a0) || !(b1 > b0) || !(zh > zl))
            return 0;
         // (what a piece's walk took in the core: phases fl.count.*)
         const auto tC = TimingClock::now();
         const long got = source.Density3d(a0, b0, a1, b1, zl, zh, 1, 1, 1, mask, &one);
         double q[11] = { 0 };
         isc::QueryTimesOut(q, 11);
         TimingLog("fl.count.core", TimingSince(tC));
         TimingLog("fl.count.generate", q[2]);
         if (got < 0)
         {
            coreFailed = true;
            return 0;
         }
         return got;
      };
      const double w = x1 - x0, h = y1 - y0;
      const bool zFinite = std::isfinite(zLo) && std::isfinite(zHi);
      const SlabCount* best = nullptr;
      double bestCost = 2.0;   // the moves as fractions of their limits
      if (shortcuts.load())
         for (const SlabCount& c : slabCounts)
         {
            // (The same size within a rounding, kSameSizeUm: x1 - x0 of a rect moved by the stage differs in its last
            // bit where an edge crosses a power of two -- 2, 4, 8, 16, 32 um --, and an exact test then counted the
            // whole field again, 0.5-2 s of a stage move in the viewer, 2026-11-29. The pieces below take each edge
            // by itself, so the sizes need not be equal.)
            if (c.version != dyeVersion || c.mask != mask || std::fabs((c.box[2] - c.box[0]) - w) > kSameSizeUm ||
                std::fabs((c.box[3] - c.box[1]) - h) > kSameSizeUm)
               continue;
            const double mv = (std::fabs(c.box[0] - x0) + std::fabs(c.box[1] - y0)) / (0.5 * std::min(w, h));
            double mz = 0.0;
            if (c.box[4] != zLo || c.box[5] != zHi)
            {
               if (!zFinite || !std::isfinite(c.box[4]) || !std::isfinite(c.box[5]))
                  continue;
               const double half = 0.5 * std::min(zHi - zLo, c.box[5] - c.box[4]);
               if (!(std::fabs(c.box[4] - zLo) < half && std::fabs(c.box[5] - zHi) < half))
                  continue;
               mz = (std::fabs(c.box[4] - zLo) + std::fabs(c.box[5] - zHi)) / half;
            }
            if (mv < 1.0 && mv + mz < bestCost)
               best = &c, bestCost = mv + mz;
         }
      if (!best)
      {
         if (!whole)
            return -2;
         TimingLog("fl.count.whole", 0.0);   // (no kept count nearby: the whole box)
         const long all = core(x0, y0, x1, y1, zLo, zHi);
         return coreFailed ? -1 : all;
      }
      const double cx0 = best->box[0], cy0 = best->box[1], cx1 = best->box[2], cy1 = best->box[3];
      const double cLo = best->box[4], cHi = best->box[5];
      long n = best->n;
      // x first ([x0, x1) x [cy0, cy1) at the kept z bounds), then y, then the z bounds over the new rect. Each edge
      // by itself: what the rect left there (core(a, b) with a < b counts, the other order is empty) and what it
      // entered.
      const long xl = core(x0, cy0, cx0, cy1, cLo, cHi) - core(cx0, cy0, x0, cy1, cLo, cHi);
      const long xr = core(cx1, cy0, x1, cy1, cLo, cHi) - core(x1, cy0, cx1, cy1, cLo, cHi);
      const long yl = core(x0, y0, x1, cy0, cLo, cHi) - core(x0, cy0, x1, y0, cLo, cHi);
      const long yr = core(x0, cy1, x1, y1, cLo, cHi) - core(x0, y1, x1, cy1, cLo, cHi);
      if (coreFailed)
         return -1;
      n += xl + xr + yl + yr;
      if (zLo != cLo || zHi != cHi)
      {
         // [zLo, zHi) = [cLo, cHi) + [zLo, cLo) - [cLo, zLo) + [cHi, zHi) - [zHi, cHi) (one of each pair empty)
         const long a0 = core(x0, y0, x1, y1, zLo, cLo), r0 = core(x0, y0, x1, y1, cLo, zLo);
         const long a1 = core(x0, y0, x1, y1, cHi, zHi), r1 = core(x0, y0, x1, y1, zHi, cHi);
         if (coreFailed)
            return -1;
         n += a0 - r0 + a1 - r1;
      }
      return n;
   }
   // Live: the per-dye populations' running images by population (structure x
   // 4 + state), carried from one movie to the next at the same geometry
   // (FluorescenceMovie::CarryRunningImages): the image, its geometry key and
   // the dyes in it (by identity, sorted).
   struct RunningImage
   {
      std::vector<uint64_t> key;
      std::vector<double> acc;
      std::vector<std::pair<uint64_t, BlinkEvent>> in;
      long carried = 0;   // movies since the last full build
   };
   std::map<int, RunningImage> running;
   // A host's map: each population's survey (FluorescenceMovie::Impl::Survey) by population (structure x 4 + state):
   // the clock pairs of its places the light reaches (DOSE: their epochs' bounds, nBounds each) and the count of all,
   // made per (map, query, heights, light).
   struct SurveyPoints
   {
      std::vector<double> key;
      std::vector<double> a, b, bounds;
      long n = 0;
   };
   std::map<int, SurveyPoints> surveys;
};

// Configures the shared source; bumps the versions when the world (and for
// dyeVersion the labels) change.
bool ConfigureShared(MovieCache& c, const SampleSettings& cf, std::string& err);

} // namespace sim
