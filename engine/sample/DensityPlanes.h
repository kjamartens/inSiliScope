// SPDX-License-Identifier: BSD-3-Clause
// The sample's dyes as density planes: counts per world-anchored z plane and grid cell, dense (a grid) or sparse (planes, cached in world-anchored tiles).
//
// The form the plane convolution (imaging/PlaneConvolution.h) takes its continuous dyes in: every labelled dye binned
// into z planes of zPlaneNm on a grid of upscale cells per camera pixel (isc_density3d_in_window, per population).
// Was part of PlaneConvolution.h until 2026-12-10.

#pragma once

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace sim {

class SampleSource;

// The z column dye tiles cover (world um): every cell of the model sits in it.
constexpr double kColumnMinUm = -5.0, kColumnMaxUm = 50.0;

struct DensityGridSettings
{
   int upscale = 1;        // grid cells per camera pixel, per axis
   double zPlaneNm = 25.0; // dye plane thickness (world-anchored)
};

// World-anchored upscaled xy grid and z slab of a dye grid: cell (i, j) is
// world [(ix0 + i) pitch, (ix0 + i + 1) pitch) x [(iy0 + j) pitch, ...), the
// same cells whatever the stage pose, so a dye is binned the same way from
// every pose.
struct DensityGridSpec
{
   long ix0 = 0, iy0 = 0;
   double x0Um = 0.0, y0Um = 0.0, pitchUm = 0.1; // x0Um = ix0 pitch
   unsigned nx = 0, ny = 0;
   double zMinUm = -5.0, zMaxUm = 50.0, zPlaneUm = 0.025;
   bool operator==(const DensityGridSpec& o) const
   {
      return ix0 == o.ix0 && iy0 == o.iy0 && pitchUm == o.pitchUm && nx == o.nx && ny == o.ny &&
             zMinUm == o.zMinUm && zMaxUm == o.zMaxUm && zPlaneUm == o.zPlaneUm;
   }
   bool operator!=(const DensityGridSpec& o) const { return !(*this == o); }
   bool SameRect(const DensityGridSpec& o) const
   {
      return ix0 == o.ix0 && iy0 == o.iy0 && pitchUm == o.pitchUm && nx == o.nx && ny == o.ny &&
             zPlaneUm == o.zPlaneUm;
   }
};

// Dye counts per population on the occupied world planes of a grid: plane i
// spans [(k0 + i) zPlane, (k0 + i + 1) zPlane). Dense; the reference layout
// for tests and synthetic samples.
struct DensityGrid
{
   DensityGridSpec spec;
   long k0 = 0;
   unsigned nz = 0;
   std::vector<float> bleaching, persistent; // nz * ny * nx each; empty if that population has no dye
   long nBleaching = 0, nPersistent = 0;
   double PlaneCentreUm(unsigned i) const { return (k0 + static_cast<long>(i) + 0.5) * spec.zPlaneUm; }
};

// Two passes: a z histogram (1 x 1 x planes) finds the occupied planes, then
// each population is binned over just those. False (with err) on a failure.
bool BuildDensityGrid(SampleSource& src, const DensityGridSpec& spec, DensityGrid& out,
                           std::string& err);

// Sparse dye counts: per world plane k and population, (cell, count) pairs,
// cell = row-major index in the grid rect it was made for.
struct DensityPlane
{
   std::vector<uint32_t> cell[2]; // [0] bleaching, [1] persistent
   std::vector<float> count[2];
   bool Empty(int pop) const { return cell[pop].empty(); }
};

struct DensityPlanes
{
   DensityGridSpec rect; // the xy rect (zMin/zMax: the column fetched)
   std::map<long, DensityPlane> planes; // world plane k -> dyes
   long nBleaching = 0, nPersistent = 0;
   static DensityPlanes FromGrid(const DensityGrid& g);
};

// World-anchored dye tiles (kTile x kTile cells, every occupied plane of the
// z column), filled from isc_density3d_in_window on first use and assembled
// into any grid rect of the same pitch and plane thickness. A small stage move
// then queries only the tiles that newly enter the view. Thread-safe (the
// live loop and a prefetch worker share one); each caller passes its own
// SampleSource. Cleared when the key (pitch, plane, column, world) changes;
// least recently used tiles are dropped beyond the memory budget.
class DensityTiles
{
public:
   static constexpr int kTile = 64;
   explicit DensityTiles(size_t budgetBytes = 0); // 0 = default for the platform
   // The planes of rect (its zMin/zMax: the z column, world um) for world
   // version `world`; the bleaching population = the dyes of the structures
   // in bleachingMask, the persistent one = persistentMask's (bit s =
   // ISC_STRUCT_s). False (with err) on a failure.
   bool Planes(SampleSource& src, const DensityGridSpec& rect, long world, int bleachingMask, int persistentMask,
               DensityPlanes& out, std::string& err);
   // A live view's spare time (2026-11-29): the tiles of rect grown by marginUm that are not held yet, the nearest
   // first, while the budget lasts (a tile is started only when the time left is most of the last one's) and the
   // cache has room -- so a stage move into them finds its dyes counted (a new row of tiles was the 0.5-1.5 s frame of
   // a move in the viewer). Nothing when the cache is another grid's or world's. True when none is missing.
   bool Prefetch(SampleSource& src, const DensityGridSpec& rect, long world, int bleachingMask, int persistentMask,
                 double marginUm, double budgetMs);
   size_t Bytes() const;
   void Clear();

private:
   struct Tile
   {
      std::map<long, DensityPlane> planes; // cells relative to the tile
      long nBleaching = 0, nPersistent = 0;
      size_t bytes = 0;
      unsigned long long used = 0;
   };
   bool Fill(SampleSource& src, long tx, long ty, int bleachingMask, int persistentMask, Tile& t,
             std::string& err) const;
   mutable std::mutex mutex_;
   std::map<std::pair<long, long>, std::shared_ptr<Tile>> tiles_;
   double pitch_ = 0.0, zPlane_ = 0.0, zMin_ = 0.0, zMax_ = 0.0;
   long world_ = -1;
   int bleachingMask_ = -1, persistentMask_ = -1;
   size_t bytes_ = 0, budget_ = 0;
   double lastFillMs_ = 0;   // (Prefetch: what a tile took)
   unsigned long long clock_ = 0;
};

} // namespace sim
