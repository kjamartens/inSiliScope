// SPDX-License-Identifier: BSD-3-Clause
// A dye index: every dye of a rect of the world (height, x, y by structure, in 1 um bins sorted by height), so the
// dye counts of any rect and height range inside it are exact without another walk of the world; made ahead on a
// thread and a world of its own for a live host (DyeIndexPrefetch). The viewer (WASM) keeps sorted height columns
// instead (SortHeights).
// (Was in ScopeMovie.cpp; a file of the sample library since 2026-12-10.)
#pragma once

#include "base/Timing.h"
#include "sample/Sample.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace sim {

#if !defined(__EMSCRIPTEN__)
// Dye counts (the mean-field switch's nZ, nSlab, nZLit; Survey's heights) from a dye index (2026-10-29): every dye of a
// rect -- height, x, y by structure in 1 um world bins, each bin sorted by height -- counts any rect inside it at any
// heights exactly as the core's ForEachDye filters (x0 <= x < x1, y0 <= y < y1, zLo <= z < zHi), so a count =
// Density3d's with one bin: a bin inside the rect by its sorted heights, a bin the rect's edge cuts dye by dye. Until
// 2026-10-29: a column of heights per exact rect, the core for any other rect -- 70-90 ms of every live WideField frame
// under drift, and two columns (0.8 s) at a pose's first z step.
struct DyeIndex
{
   double rect[4] = { 0, 0, 0, 0 };   // whole um: x in [rect[0], rect[2]), y in [rect[1], rect[3])
   uint64_t version = 0;              // MovieCache::dyeVersion
   long bx0 = 0, by0 = 0, nbx = 0, nby = 0;
   struct Dye
   {
      double z, x, y;
   };
   struct Dyes
   {
      std::vector<uint32_t> start;   // per bin (column-major: (bx - bx0) nby + by - by0), then the end
      std::vector<Dye> v;            // by bin, in each by height
   };
   std::vector<Dyes> s;   // per structure
   static bool Below(const Dye& d, double z) { return d.z < z; }
   static bool Above(double z, const Dye& d) { return z < d.z; }
   bool Covers(double x0, double y0, double x1, double y1) const
   {
      return x0 >= rect[0] && y0 >= rect[1] && x1 <= rect[2] && y1 <= rect[3];
   }
   // The distance from the rect to the index's edge (negative: not covered).
   double Margin(double x0, double y0, double x1, double y1) const
   {
      return std::min(std::min(x0 - rect[0], y0 - rect[1]), std::min(rect[2] - x1, rect[3] - y1));
   }
   // Calls fn(begin, end, full) with the dyes of structure st in [zLo, zHi) per bin the rect meets: full when the bin
   // lies inside it (every dye passes the x and y filter).
   template <class Fn>
   void Bins(int st, double x0, double y0, double x1, double y1, double zLo, double zHi, Fn fn) const
   {
      if (st < 0 || static_cast<size_t>(st) >= s.size() || !(x1 > x0) || !(y1 > y0))
         return;
      const Dyes& d = s[static_cast<size_t>(st)];
      const long ax = static_cast<long>(std::floor(x0)), bx = static_cast<long>(std::ceil(x1));
      const long ay = static_cast<long>(std::floor(y0)), by = static_cast<long>(std::ceil(y1));
      for (long ix = ax; ix < bx; ++ix)
      {
         const bool fx = static_cast<double>(ix) >= x0 && static_cast<double>(ix + 1) <= x1;
         for (long iy = ay; iy < by; ++iy)
         {
            const bool fy = static_cast<double>(iy) >= y0 && static_cast<double>(iy + 1) <= y1;
            const size_t b = static_cast<size_t>((ix - bx0) * nby + (iy - by0));
            const Dye* lo = std::lower_bound(d.v.data() + d.start[b], d.v.data() + d.start[b + 1], zLo, Below);
            const Dye* hi = std::lower_bound(lo, d.v.data() + d.start[b + 1], zHi, Below);
            if (hi > lo)
               fn(lo, hi, fx && fy);
         }
      }
   }
   static bool In(const Dye& p, double x0, double y0, double x1, double y1)
   {
      return p.x >= x0 && p.x < x1 && p.y >= y0 && p.y < y1;
   }
   long Count(int st, double x0, double y0, double x1, double y1, double zLo, double zHi) const
   {
      long n = 0;
      Bins(st, x0, y0, x1, y1, zLo, zHi, [&](const Dye* b, const Dye* e, bool full) {
         if (full)
            n += static_cast<long>(e - b);
         else
            for (const Dye* p = b; p < e; ++p)
               n += In(*p, x0, y0, x1, y1) ? 1 : 0;
      });
      return n;
   }
};

// The index over the whole-um bins [bx0, bx0 + nbx) x [by0, by0 + nby) of source's world. In strips of 4 bin columns
// (half-open in x as the core's filter, so each dye is in one strip, and a strip's bins are consecutive), one strip's
// sites at a time: a whole rect's at once (5 doubles per dye, and the core's own copy) took > 1 GB for the ~7 M dyes of
// a 48 um WideField field, past the viewer's 2 GB WASM heap (2026-10-16). parallel: the bins sorted on the pool. False
// on a core failure or when cancel is set.
bool BuildDyeIndex(SampleSource& source, long bx0, long by0, long nbx, long nby, bool parallel,
                   const std::atomic<bool>* cancel, DyeIndex& ix, const char* phase);
#else
// The viewer (WASM) keeps the slab columns of before the dye index (heights only, per exact rect; MovieCache): an index
// is 24 bytes per dye over a padded rect, and beside a new cell's survey it took the viewer past its 2 GB heap
// (2026-10-29: rc16's gallery job aborted; the same counts and heights either way).
// v sorted ascending, the same vector as std::sort's: bucketed by height (a bucket's index never falls as z grows), the
// buckets sorted on all cores. The ~7 M heights of a 48 um WideField column took 0.65 s in one std::sort.
void SortHeights(std::vector<double>& v);
#endif

#if !defined(__EMSCRIPTEN__)
// Live (2026-10-29): a dye index made ahead, on a thread and a world of their own (a world is not thread-safe; the same
// settings give the same dyes, every dye a function of its address), so neither a focus step nor a drift waits for
// one. The world has no packed-block store (two worlds would write one file) and a small dye cache; the latest request
// replaces one not begun. Hosts that unload call DyeIndexPrefetchShutdown (it joins the thread, frees the world).
class DyeIndexPrefetch
{
public:
   static DyeIndexPrefetch& Get()
   {
      static DyeIndexPrefetch p;
      return p;
   }
   ~DyeIndexPrefetch() { Shutdown(); }

   // The index over the bins box (bx0, by0, nbx, nby) of world cf.
   void Request(const SampleSettings& cf, const long box[4])
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         queued_.cf = cf;
         queued_.cf.cacheDir.clear();
         std::copy(box, box + 4, queued_.box);
         haveQueued_ = true;
         if (!worker_.joinable())
         {
            stop_ = false;
            cancel_ = false;
            worker_ = std::thread([this] { Work(); });
         }
      }
      cv_.notify_all();
   }
   // Whether an index of world cf over the rect is made, being made or asked for.
   bool Ahead(const SampleSettings& cf, double x0, double y0, double x1, double y1)
   {
      std::lock_guard<std::mutex> lk(m_);
      return (done_ && Same(doneCf_, cf) && done_->Covers(x0, y0, x1, y1)) ||
             (busy_ && Same(busyJob_.cf, cf) && JobCovers(busyJob_, x0, y0, x1, y1)) ||
             (haveQueued_ && Same(queued_.cf, cf) && JobCovers(queued_, x0, y0, x1, y1));
   }
   // An index of world cf over the rect: the one made (moved into out), else, with wait, the one being made once made.
   bool Take(const SampleSettings& cf, double x0, double y0, double x1, double y1, bool wait, DyeIndex& out)
   {
      std::unique_lock<std::mutex> lk(m_);
      if (wait && busy_ && Same(busyJob_.cf, cf) && JobCovers(busyJob_, x0, y0, x1, y1))
      {
         const auto t = TimingClock::now();
         const uint64_t job = started_;   // (not a later one the thread may begin before this one wakes)
         cv_.wait(lk, [&] { return finished_ >= job; });
         TimingLog("fl.dye-index-wait", TimingSince(t));
      }
      if (!done_ || !Same(doneCf_, cf) || !done_->Covers(x0, y0, x1, y1))
         return false;
      out = std::move(*done_);
      done_.reset();
      return true;
   }
   void Shutdown()
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         stop_ = true;
         cancel_ = true;
         haveQueued_ = false;
      }
      cv_.notify_all();
      if (worker_.joinable())
         worker_.join();
      std::lock_guard<std::mutex> lk(m_);
      source_.reset();   // the world's thread pool goes with the last world (the DLL may unload)
      done_.reset();
   }

private:
   struct Job
   {
      SampleSettings cf;
      long box[4] = { 0, 0, 0, 0 };
   };
   static bool Same(const SampleSettings& a, const SampleSettings& b) { return a.SameWorld(b) && a.SameLabels(b); }
   static bool JobCovers(const Job& j, double x0, double y0, double x1, double y1)
   {
      return x0 >= j.box[0] && y0 >= j.box[1] && x1 <= j.box[0] + j.box[2] && y1 <= j.box[1] + j.box[3];
   }
   void Work()
   {
      std::unique_lock<std::mutex> lk(m_);
      for (;;)
      {
         cv_.wait(lk, [&] { return stop_ || haveQueued_; });
         if (stop_)
            return;
         busyJob_ = std::move(queued_);
         haveQueued_ = false;
         busy_ = true;
         ++started_;
         lk.unlock();
         auto ix = std::make_unique<DyeIndex>();
         std::string err;
         if (!source_)
            source_ = std::make_unique<SampleSource>();
         bool ok = source_->Configure(busyJob_.cf, err);
         if (ok && source_->World() != dyeCacheSet_)
         {
            isc_world_set_dye_cache(source_->World(), 2e6);
            dyeCacheSet_ = source_->World();
         }
         ok = ok && BuildDyeIndex(*source_, busyJob_.box[0], busyJob_.box[1], busyJob_.box[2], busyJob_.box[3], false,
                                  &cancel_, *ix, "fl.dye-index-ahead");
         lk.lock();
         busy_ = false;
         finished_ = started_;
         if (ok)
         {
            done_ = std::move(ix);
            doneCf_ = busyJob_.cf;
         }
         cv_.notify_all();
      }
   }

   std::mutex m_;
   std::condition_variable cv_;
   std::thread worker_;
   std::atomic<bool> cancel_{ false };
   bool stop_ = false, busy_ = false, haveQueued_ = false;
   uint64_t started_ = 0, finished_ = 0;   // jobs begun, done
   Job queued_, busyJob_;
   std::unique_ptr<SampleSource> source_;   // (used by the thread only)
   const IscWorld* dyeCacheSet_ = nullptr;
   std::unique_ptr<DyeIndex> done_;
   SampleSettings doneCf_;
};
#endif

} // namespace sim
