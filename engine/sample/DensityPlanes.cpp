// SPDX-License-Identifier: BSD-3-Clause
// The density planes (DensityPlanes.h): the dense dye grid, the sparse planes and the world-anchored dye tiles, from the world's density queries.

#include "sample/DensityPlanes.h"

#include "sample/Sample.h"
#include "base/Parallel.h"
#include "base/Timing.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace sim {

namespace {

// Largest dye grid (floats per population) BuildDensityGrid allocates.
constexpr double kMaxGridFloats = 400e6;
// A tile's counts over its whole column in one pass while that grid is at most this many cells (9 MB of floats: the
// default 100 nm planes; finer planes take the histogram first, as before).
constexpr size_t kOnePassCells = 2400000;

size_t DefaultTileBudget()
{
#if defined(__EMSCRIPTEN__)
   return size_t(256) << 20;
#else
   return size_t(1536) << 20;
#endif
}

long FloorDiv(long a, long b)
{
   return a >= 0 ? a / b : -((-a + b - 1) / b);
}

// Floor of x, snapping values within 1e-9 of an integer onto it (world
// coordinates / pitch that should land on a cell boundary).
long SnapFloor(double x)
{
   const double r = std::round(x);
   if (std::fabs(x - r) < 1e-9)
      return static_cast<long>(r);
   return static_cast<long>(std::floor(x));
}

} // namespace

// ---- Dye grid --------------------------------------------------------------

bool BuildDensityGrid(SampleSource& src, const DensityGridSpec& spec, DensityGrid& out,
                           std::string& err)
{
   out = DensityGrid();
   out.spec = spec;
   const double dz = spec.zPlaneUm;
   if (!(dz > 0.0) || spec.nx == 0 || spec.ny == 0 || !(spec.zMaxUm > spec.zMinUm))
   {
      err = "WideField: bad dye grid";
      return false;
   }
   const long kLo = static_cast<long>(std::floor(spec.zMinUm / dz));
   const long kHi = static_cast<long>(std::ceil(spec.zMaxUm / dz));
   const long nH = kHi - kLo;
   if (nH <= 0 || nH > 4000000)
   {
      err = "WideField: too many z planes (raise the plane thickness or narrow the z range)";
      return false;
   }
   const double x1 = spec.x0Um + spec.nx * spec.pitchUm, y1 = spec.y0Um + spec.ny * spec.pitchUm;
   std::vector<float> hist(static_cast<size_t>(nH));
   const long n = src.Density3d(spec.x0Um, spec.y0Um, x1, y1, kLo * dz, kHi * dz, 1, 1, static_cast<int>(nH),
                                SampleSource::AllStructures(), hist.data());
   if (n < 0)
   {
      err = "WideField: dye density query failed";
      return false;
   }
   if (n == 0)
      return true;
   long first = 0, last = nH - 1;
   while (first < nH && hist[static_cast<size_t>(first)] == 0.0f)
      ++first;
   while (last > first && hist[static_cast<size_t>(last)] == 0.0f)
      --last;
   // One spare plane each side: a dye on a plane boundary may bin either way.
   first = std::max(0L, first - 1);
   last = std::min(nH - 1, last + 1);
   out.k0 = kLo + first;
   out.nz = static_cast<unsigned>(last - first + 1);
   const double cells = static_cast<double>(spec.nx) * spec.ny * out.nz;
   if (cells > kMaxGridFloats)
   {
      err = "WideField: dye grid too large (lower the upscaling, raise the plane thickness or set a z range)";
      return false;
   }
   const double zA = out.k0 * dz, zB = (out.k0 + static_cast<long>(out.nz)) * dz;
   for (int pop = 0; pop < 2; ++pop)
   {
      std::vector<float>& g = pop == 0 ? out.bleaching : out.persistent;
      g.assign(static_cast<size_t>(cells), 0.0f);
      const long c = src.Density3d(spec.x0Um, spec.y0Um, x1, y1, zA, zB, static_cast<int>(spec.nx),
                                   static_cast<int>(spec.ny), static_cast<int>(out.nz),
                                   pop == 0 ? src.BleachingMask() : src.PersistentMask(), g.data());
      if (c < 0)
      {
         err = "WideField: dye density query failed";
         return false;
      }
      if (c == 0)
         std::vector<float>().swap(g);
      (pop == 0 ? out.nBleaching : out.nPersistent) = c;
   }
   return true;
}

// ---- Sparse dye planes and tiles ---------------------------------------------

DensityPlanes DensityPlanes::FromGrid(const DensityGrid& g)
{
   DensityPlanes out;
   out.rect = g.spec;
   const size_t n2 = static_cast<size_t>(g.spec.nx) * g.spec.ny;
   for (unsigned i = 0; i < g.nz; ++i)
   {
      DensityPlane pl;
      for (int pop = 0; pop < 2; ++pop)
      {
         const std::vector<float>& src = pop == 0 ? g.bleaching : g.persistent;
         if (src.empty())
            continue;
         for (size_t c = 0; c < n2; ++c)
         {
            const float v = src[i * n2 + c];
            if (v == 0.0f)
               continue;
            pl.cell[pop].push_back(static_cast<uint32_t>(c));
            pl.count[pop].push_back(v);
            (pop == 0 ? out.nBleaching : out.nPersistent) += static_cast<long>(v);
         }
      }
      if (!pl.Empty(0) || !pl.Empty(1))
         out.planes[g.k0 + static_cast<long>(i)] = std::move(pl);
   }
   return out;
}

DensityTiles::DensityTiles(size_t budgetBytes)
   : budget_(budgetBytes > 0 ? budgetBytes : DefaultTileBudget())
{
}

size_t DensityTiles::Bytes() const
{
   std::lock_guard<std::mutex> g(mutex_);
   return bytes_;
}

void DensityTiles::Clear()
{
   std::lock_guard<std::mutex> g(mutex_);
   tiles_.clear();
   bytes_ = 0;
}

bool DensityTiles::Fill(SampleSource& src, long tx, long ty, int bleachingMask, int persistentMask, Tile& t,
                             std::string& err) const
{
   const double p = pitch_, dz = zPlane_;
   const double x0 = static_cast<double>(tx * kTile) * p, x1 = static_cast<double>((tx + 1) * kTile) * p;
   const double y0 = static_cast<double>(ty * kTile) * p, y1 = static_cast<double>((ty + 1) * kTile) * p;
   const long kLo = SnapFloor(zMin_ / dz), kHi = -SnapFloor(-zMax_ / dz);
   const long nH = kHi - kLo;
   if (nH <= 0 || nH > 4000000)
   {
      err = "WideField: too many z planes (raise the plane thickness)";
      return false;
   }
   const size_t n2All = static_cast<size_t>(kTile) * kTile;
   t.bytes = sizeof(Tile);
   if (static_cast<size_t>(nH) * n2All <= kOnePassCells)
   {
      // One pass per population over the column's whole height (2026-11-29; the second one's walk is the core's
      // memo of the first, the window being the same): the height histogram first and then each population over
      // the planes it found were three walks of the tile's dye blocks -- most of a large field's cold start. The
      // planes are the same: plane k is [k dz, (k + 1) dz) either way, and no dye lies on a plane's edge (the dye
      // lattice's phase, core dyes at (g + kPhase) / 1e4 um).
      thread_local std::vector<float> all;
      all.resize(n2All * static_cast<size_t>(nH));
      for (int pop = 0; pop < 2; ++pop)
      {
         const int mask = pop == 0 ? bleachingMask : persistentMask;
         long c = 0;
         if (mask)
            c = src.Density3d(x0, y0, x1, y1, kLo * dz, kHi * dz, kTile, kTile, static_cast<int>(nH), mask, all.data());
         if (c < 0)
         {
            err = "WideField: dye density query failed";
            return false;
         }
         (pop == 0 ? t.nBleaching : t.nPersistent) = c;
         if (c == 0)
            continue;
         for (long i = 0; i < nH; ++i)
         {
            const float* row = all.data() + static_cast<size_t>(i) * n2All;
            for (size_t cell = 0; cell < n2All; ++cell)
            {
               const float v = row[cell];
               if (v == 0.0f)
                  continue;
               DensityPlane& pl = t.planes[kLo + i];
               pl.cell[pop].push_back(static_cast<uint32_t>(cell));
               pl.count[pop].push_back(v);
            }
         }
      }
      for (const auto& kv : t.planes)
         for (int pop = 0; pop < 2; ++pop)
            t.bytes += kv.second.cell[pop].size() * (sizeof(uint32_t) + sizeof(float)) + 64;
      return true;
   }
   std::vector<float> hist(static_cast<size_t>(nH));
   const long n = src.Density3d(x0, y0, x1, y1, kLo * dz, kHi * dz, 1, 1, static_cast<int>(nH),
                                bleachingMask | persistentMask, hist.data());
   if (n < 0)
   {
      err = "WideField: dye density query failed";
      return false;
   }
   if (n == 0)
      return true;
   long first = 0, last = nH - 1;
   while (first < nH && hist[static_cast<size_t>(first)] == 0.0f)
      ++first;
   while (last > first && hist[static_cast<size_t>(last)] == 0.0f)
      --last;
   // One spare plane each side: a dye on a plane boundary may bin either way.
   first = std::max(0L, first - 1);
   last = std::min(nH - 1, last + 1);
   const long k0 = kLo + first;
   const unsigned nz = static_cast<unsigned>(last - first + 1);
   const size_t n2 = static_cast<size_t>(kTile) * kTile;
   std::vector<float> g(n2 * nz);
   for (int pop = 0; pop < 2; ++pop)
   {
      std::fill(g.begin(), g.end(), 0.0f);
      const long c = src.Density3d(x0, y0, x1, y1, k0 * dz, (k0 + static_cast<long>(nz)) * dz, kTile, kTile,
                                   static_cast<int>(nz), pop == 0 ? bleachingMask : persistentMask, g.data());
      if (c < 0)
      {
         err = "WideField: dye density query failed";
         return false;
      }
      (pop == 0 ? t.nBleaching : t.nPersistent) = c;
      if (c == 0)
         continue;
      for (unsigned i = 0; i < nz; ++i)
         for (size_t cell = 0; cell < n2; ++cell)
         {
            const float v = g[i * n2 + cell];
            if (v == 0.0f)
               continue;
            DensityPlane& pl = t.planes[k0 + static_cast<long>(i)];
            pl.cell[pop].push_back(static_cast<uint32_t>(cell));
            pl.count[pop].push_back(v);
         }
   }
   for (const auto& kv : t.planes)
      for (int pop = 0; pop < 2; ++pop)
         t.bytes += kv.second.cell[pop].size() * (sizeof(uint32_t) + sizeof(float)) + 64;
   return true;
}

bool DensityTiles::Prefetch(SampleSource& src, const DensityGridSpec& rect, long world, int bleachingMask,
                                 int persistentMask, double marginUm, double budgetMs)
{
   const auto t0 = TimingClock::now();
   const long m = static_cast<long>(std::ceil(std::max(0.0, marginUm) / rect.pitchUm));
   const long tx0 = FloorDiv(rect.ix0 - m, kTile), tx1 = FloorDiv(rect.ix0 + static_cast<long>(rect.nx) - 1 + m, kTile);
   const long ty0 = FloorDiv(rect.iy0 - m, kTile), ty1 = FloorDiv(rect.iy0 + static_cast<long>(rect.ny) - 1 + m, kTile);
   const double cx = (rect.ix0 + 0.5 * rect.nx) / kTile - 0.5, cy = (rect.iy0 + 0.5 * rect.ny) / kTile - 0.5;
   std::vector<std::pair<double, std::pair<long, long>>> missing;
   {
      std::lock_guard<std::mutex> g(mutex_);
      if (pitch_ != rect.pitchUm || zPlane_ != rect.zPlaneUm || zMin_ != rect.zMinUm || zMax_ != rect.zMaxUm ||
          world_ != world || bleachingMask_ != bleachingMask || persistentMask_ != persistentMask)
         return true;
      for (long ty = ty0; ty <= ty1; ++ty)
         for (long tx = tx0; tx <= tx1; ++tx)
            if (!tiles_.count({ tx, ty }))
               missing.push_back({ std::hypot(tx - cx, ty - cy), { tx, ty } });
   }
   std::sort(missing.begin(), missing.end());
   size_t made = 0;
   for (const auto& mt : missing)
   {
      const double left = budgetMs - 1000.0 * TimingSince(t0);
      {
         std::lock_guard<std::mutex> g(mutex_);
         if (bytes_ > budget_)
            break;   // (no room: nothing is let go for a tile that may never be looked at)
      }
      // (At least most of what the last tile took; a refusal lowers the bar, so a slow tile -- new cells -- does not
      // keep every later one out: a tile now and then runs over the spare time rather than land in a frame.)
      if (!(left > 0) || left < 0.6 * lastFillMs_)
      {
         lastFillMs_ *= 0.7;
         TimingLog("wf.tiles-ahead", TimingSince(t0), (std::to_string(made) + " made, " + std::to_string(missing.size() - made) + " left").c_str());
         return false;
      }
      const auto tf = TimingClock::now();
      auto fresh = std::make_shared<Tile>();
      std::string err;
      if (!Fill(src, mt.second.first, mt.second.second, bleachingMask, persistentMask, *fresh, err))
         return true;
      lastFillMs_ = 1000.0 * TimingSince(tf);
      std::lock_guard<std::mutex> g(mutex_);
      if (pitch_ != rect.pitchUm || world_ != world || bleachingMask_ != bleachingMask || persistentMask_ != persistentMask)
         return true;
      fresh->used = clock_;
      if (tiles_.insert({ mt.second, fresh }).second)
         bytes_ += fresh->bytes;
      ++made;
   }
   if (made)
      TimingLog("wf.tiles-ahead", TimingSince(t0), (std::to_string(made) + " made, 0 left").c_str());
   return true;
}

bool DensityTiles::Planes(SampleSource& src, const DensityGridSpec& rect, long world, int bleachingMask,
                               int persistentMask, DensityPlanes& out, std::string& err)
{
   const long tx0 = FloorDiv(rect.ix0, kTile), tx1 = FloorDiv(rect.ix0 + static_cast<long>(rect.nx) - 1, kTile);
   const long ty0 = FloorDiv(rect.iy0, kTile), ty1 = FloorDiv(rect.iy0 + static_cast<long>(rect.ny) - 1, kTile);
   std::vector<std::pair<std::pair<long, long>, std::shared_ptr<Tile>>> use;
   unsigned long long stamp;
   {
      std::lock_guard<std::mutex> g(mutex_);
      if (pitch_ != rect.pitchUm || zPlane_ != rect.zPlaneUm || zMin_ != rect.zMinUm || zMax_ != rect.zMaxUm ||
          world_ != world || bleachingMask_ != bleachingMask || persistentMask_ != persistentMask)
      {
         bleachingMask_ = bleachingMask;
         persistentMask_ = persistentMask;
         tiles_.clear();
         bytes_ = 0;
         pitch_ = rect.pitchUm;
         zPlane_ = rect.zPlaneUm;
         zMin_ = rect.zMinUm;
         zMax_ = rect.zMaxUm;
         world_ = world;
      }
      stamp = ++clock_;
   }
   for (long ty = ty0; ty <= ty1; ++ty)
      for (long tx = tx0; tx <= tx1; ++tx)
      {
         std::shared_ptr<Tile> t;
         {
            std::lock_guard<std::mutex> g(mutex_);
            auto it = tiles_.find({tx, ty});
            if (it != tiles_.end())
            {
               t = it->second;
               t->used = stamp;
            }
         }
         if (!t)
         {
            // Filled outside the lock; a concurrent fill of the same tile
            // gives the same content, the first insert wins.
            auto fresh = std::make_shared<Tile>();
            if (!Fill(src, tx, ty, bleachingMask, persistentMask, *fresh, err))
               return false;
            fresh->used = stamp;
            std::lock_guard<std::mutex> g(mutex_);
            if (pitch_ != rect.pitchUm || world_ != world || bleachingMask_ != bleachingMask ||
                persistentMask_ != persistentMask)
            {
               err = "WideField: dye tile cache reconfigured concurrently";
               return false;
            }
            auto ins = tiles_.insert({{tx, ty}, fresh});
            if (ins.second)
               bytes_ += fresh->bytes;
            t = ins.first->second;
         }
         use.push_back({{tx, ty}, t});
      }
   {
      // Least recently used first, never the ones this call uses.
      std::lock_guard<std::mutex> g(mutex_);
      while (bytes_ > budget_)
      {
         auto victim = tiles_.end();
         for (auto it = tiles_.begin(); it != tiles_.end(); ++it)
            if (it->second->used < stamp && (victim == tiles_.end() || it->second->used < victim->second->used))
               victim = it;
         if (victim == tiles_.end())
            break;
         bytes_ -= victim->second->bytes;
         tiles_.erase(victim);
      }
   }

   out = DensityPlanes();
   out.rect = rect;
   const long gx1 = rect.ix0 + static_cast<long>(rect.nx), gy1 = rect.iy0 + static_cast<long>(rect.ny);
   for (const auto& e : use)
   {
      const long bx = e.first.first * kTile, by = e.first.second * kTile;
      for (const auto& kv : e.second->planes)
      {
         DensityPlane* dst = nullptr;
         for (int pop = 0; pop < 2; ++pop)
         {
            const std::vector<uint32_t>& cells = kv.second.cell[pop];
            const std::vector<float>& counts = kv.second.count[pop];
            for (size_t i = 0; i < cells.size(); ++i)
            {
               const long wx = bx + static_cast<long>(cells[i] % kTile), wy = by + static_cast<long>(cells[i] / kTile);
               if (wx < rect.ix0 || wx >= gx1 || wy < rect.iy0 || wy >= gy1)
                  continue;
               if (!dst)
                  dst = &out.planes[kv.first];
               dst->cell[pop].push_back(static_cast<uint32_t>((wy - rect.iy0) * static_cast<long>(rect.nx) + (wx - rect.ix0)));
               dst->count[pop].push_back(counts[i]);
               (pop == 0 ? out.nBleaching : out.nPersistent) += static_cast<long>(counts[i]);
            }
         }
      }
   }
   return true;
}

} // namespace sim
