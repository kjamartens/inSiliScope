// The queryable world: cells packed on fixed blocks, their cytoplasm mesh
// and microtubules, and the labelled dyes on those, by world rectangle.
//
// Fixed-block packing (spec/PORT.md 4.3): the chunk grid is cut into
// absolutely aligned PACK_BLOCK_CHUNKS^2 blocks. A block is packed on its own
// candidates plus a margin of InteractionChunks(p) + 2 chunks and keeps only
// the cells whose home chunk lies in the block core, so a cell depends only
// on its block's address, never on the viewport or query order. Cells near a
// block border can differ slightly from what the neighbouring block would
// have decided for the same pair; that is accepted (deterministic).
// enablePacking = false uses the raw jittered candidates (some overlaps).
//
// Every cache here is for speed only: dropping it (DropCaches) gives the
// same answers.
#pragma once

#include "structure/blockstore.h"
#include "structure/cell_outline.h"
#include "structure/dye_sites.h"
#include "structure/cell_microtubules.h"
#include "structure/cell_pores.h"
#include "structure/cell_lamina.h"
#include "structure/origami.h"
#include "structure/testtarget.h"
#include "structure/beads.h"
#include "base/WorldPool.h"
#include "structure/params.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <functional>
#include <cmath>
#include <cstdint>
#include <limits>
#include <list>
#include <map>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace isc::structure {

constexpr int PACK_BLOCK_CHUNKS = 8;
// The structures that carry labels (issue 16; JS world.js STRUCTURES = the
// targets of data/specimens.json): one label each, indexed by their position:
// the microtubules, the nuclear pores (CellField, issue 15) and the nuclear
// lamina (CellField, 2026-10-27), and the docking strands (Nanorulers). A new structure (nucleus DNA, ...) adds a target there
// and its site generator here. A world holds one specimen (Params::specimen):
// its geometry -- the cell field, or an OrigamiField -- yields the dye blocks (the
// bead sample, specimen 2, and the fluorescent slide, 3, have none: only their fiducial beads);
// labels, schedules and the queries are shared, and a world never yields a
// structure of another specimen.
constexpr int STRUCTURE_MT = 0;
constexpr int STRUCTURE_NPC = 1;
constexpr int STRUCTURE_LAMIN = 2;     // ABI 16
constexpr int STRUCTURE_ORIGAMI = 3;   // 3 since ABI 16 (2 before)
constexpr int STRUCTURE_TT = 4;        // ABI 22: the test specimen's single-molecule sites (testtarget.h)
constexpr int STRUCTURE_COUNT = 5;
// Density3dInWindow's mask bit for the test specimen's chrome as equivalent dyes (testtarget.h TT_COVER_FLUOR; ABI 22
// ISC_DENSITY_TT_CHROME): analytic coverage, no dye records.
constexpr unsigned DENSITY_TT_CHROME = 1u << 30;

struct CellAssets {
   Cell cell;                                // shape + packed pose
   MtCellGeom geom;                          // direction table, area, cytoplasm mesh
   // The microtubules (and what hangs off them) are built on demand: the
   // viewer's cytoplasm-mesh request does not need them (World::Assets).
   bool mtsBuilt = false;
   std::vector<Microtubule> mts;
   std::vector<double> mtReach;              // per MT: max distance of a point from the cell centre (um)
   std::vector<std::unique_ptr<MtFrames>> frames;   // built lazily, per MT
   const MtFrames& Frames(size_t i);
   // Per MT, built lazily with Frames(i): the world x, y and the z of every
   // 1 um dye block's arc midpoint -- the values the block walk of a query
   // used to compute again for every block of every query.
   struct BlockMid { double wx, wy, z; };
   std::vector<std::vector<BlockMid>> mids;
   const std::vector<BlockMid>& Mids(size_t i);
   // The nuclear pores (npcs.h), built on demand (EnsureNpcs in world.cpp), and their dye blocks: the pores whose
   // centre lies in one cell-local NPC_BLOCK_UM cube, ordered (iz, iy, ix), pores in candidate order; each block's
   // cube centre (cell-local; wx, wy its world x, y). npcReachXY: the farthest pore centre from the cell centre (xy).
   bool npcsBuilt = false;
   std::vector<Npc> npcs;
   struct NpcBlock { int32_t ix, iy, iz; double x, y, z, wx, wy; std::vector<int32_t> ids; };
   std::vector<NpcBlock> npcBlocks;
   double npcReachXY = 0;
   double npcSites[NPC_SITES * 3] = {};
   // The nuclear lamina (BuildLaminForCell; needs the pores), on demand (EnsureLamin), its dye blocks as the pores'.
   bool laminBuilt = false;
   std::vector<LaminPoint> lamin;
   std::vector<NpcBlock> laminBlocks;
   double laminReachXY = 0;
};

struct WorldDye {
   double x, y, z;                           // world um (z above the coverslip)
   uint32_t id;                              // per-dye hash (stable across windows)
   int32_t cx, cy, mtIndex;                  // mtIndex -1 on a pore and the lamina
   int32_t k, n;                             // lattice address on the microtubule; pore: site, candidate index; lamina: 0, candidate index
   int32_t structure;                        // STRUCTURE_*
};

// Where the last dye-block query of this thread spent its time (seconds; a diagnostic, not part of the ABI: the
// engine's fl.events-core.* phases). walk = the whole block walk; generate / prep = its parallel parts (wall time);
// take = the serial per-block callbacks; rows = the C ABI's row copy. forks = ParallelFor calls with work.
struct QueryTimes {
   double walk = 0, cells = 0, generate = 0, prep = 0, take = 0, rows = 0;
   long blocks = 0, prepped = 0, forks = 0, nCells = 0;
   long cellsBuilt = 0;   // cell assets made in the walk (each frame: the window holds more cells than the cache)
};
QueryTimes& LastQueryTimes();
// ... as numbers for a host outside the core's headers: walk, cells, generate, prep, take, rows, blocks, prepped,
// forks, nCells, cellsBuilt (at most n).
void QueryTimesOut(double* out, int n);

struct WorldStats {
   long blocksPacked = 0, cellsBuilt = 0, framesBuilt = 0;
   long blocksInjected = 0;     // packed blocks taken from another world (SetPackedBlock)
   long blocksFromStore = 0;    // packed blocks taken from the disk store (SetCacheDir)
   long dyeBlocks = 0;          // 1 um dye blocks generated (cache misses)
   long dyeBlockHits = 0;       // served from the cache
};

// What a library above the structure keeps with a dye block (DyeBlock::side; photophysics: the block's schedules and
// clock-map state): made by that library on first use, gone with the block.
struct BlockSidecar {
   virtual ~BlockSidecar() = default;
   // Adds its bytes to World::MemoryOut's rows (v[3] cached blinks, v[4] persistent-site blinks, v[5] the clock map's
   // per-dye state, v[6] the block itself).
   virtual void AddMemory(double* v) const = 0;
};

class World {
public:
   // Caches: cell assets (LRU, cells) and dye blocks (LRU, bounded by the
   // number of dyes they hold; a 12.8 um FOV beside a nucleus is ~400k dyes
   // at the default 10% labelling, 16 bytes each (DyeStore) plus ~60 per blink). The
   // dye cap is soft: blocks the current query uses are never evicted, so a
   // window with more dyes than the cap is not regenerated on every query.
   World(uint32_t seed, const Params& p, size_t assetCacheCells = 48, size_t dyeCacheDyes = 2000000);
   World(World&&) = default;
   // What the dye-block cache holds (a diagnostic, not the ABI; bytes by capacity): out[0] blocks, [1] dyes, [2] the
   // dyes' records, [3] cached blinks (dSTORM / PALM schedules, parked ones too), [4] persistent-site blinks
   // (DNA-PAINT), [5] the clock map's per-dye state ([3]-[5] from the blocks' sidecars), [6] the blocks themselves
   // (list node, index entry, sidecar, walk memo).
   void MemoryOut(double* out, int n) const;
   World& operator=(World&&) = default;
   ~World();   // flushes the block store

   // Packed blocks kept across runs in dir/packed_blocks.bin (blockstore.h;
   // the C ABI's isc_world_set_cache_dir). False if the directory cannot be
   // used; "" turns the store off. Blocks packed so far are not written
   // retroactively. worldVersion: ISC_WORLD_VERSION, part of the store's key.
   bool SetCacheDir(const std::string& dir, const char* worldVersion);
   bool FlushCache();
   const BlockStore* Store() const { return store_.get(); }

   const Params& GetParams() const { return p_; }
   int Specimen() const { return (int)p_.specimen; }
   // A world without cells: the nanorulers, the bead sample (only the fiducial beads; ABI 17) and the slide (ABI 18).
   bool NoCells() const { return (int)p_.specimen != SPECIMEN_CELLFIELD; }
   // The test specimen's target (specimen 4), else null.
   const TestTarget* Tt() const { return tt_; }
   // The origami field of a Nanorulers world (nullptr in a cell field).
   OrigamiField* Origami() { return origami_.get(); }
   // The fiducial beads whose centre lies in [x0,x1) x [y0,y1) (fiducials.h; every specimen; none at fidDensity 0).
   void FiducialsInRect(double x0, double y0, double x1, double y1, std::vector<FiducialBead>& out)
   {
      fiducials_->InRect(x0, y0, x1, y1, out);
   }
   // The sample's surface height at (x, y), um: the highest cytoplasm over that point (the cells' mesh height, as
   // OpticalVolumeInWindow samples it), 0 on bare glass and in a nanoruler or bead world (JS world.js surfaceHeightAt).
   double SurfaceHeightAt(double x, double y);
   // Dye cache cap (dyes); a smaller one takes effect at the next query.
   void SetDyeCacheCap(size_t dyes) { dyeCap_ = dyes; }
   // ABI 21: past this many dyes a query lets the blocks it has finished with go (EvictFinished).
   void SetDyeCacheHardCap(size_t dyes) { dyeHardCap_ = dyes; }
   uint32_t Seed() const { return seed_; }

   // Cells (packed pose) whose footprint circle (rOuter) intersects the rect
   // (none in an origami world, as every other cell call).
   void CellsInRect(double x0, double y0, double x1, double y1, std::vector<Cell>& out);

   // Fluorescent dyes in [x0,x1) x [y0,y1) x [zMin,zMax), world um. Only the
   // 1 um blocks of microtubules that reach the rect are decorated.
   void SitesInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                      std::vector<WorldDye>& out);

   // Mean emission dipole of a dye from SitesInWindow (DyeOrientation; false
   // for Free), cell-local. A pore dye: Fixed about the pore axis and its
   // corner's direction.
   bool DyeOrientationOf(const WorldDye& d, Pt3& dir);
   // The binding site of a dye from SitesInWindow (where the label's linkage starts: the microtubule's surface, the
   // pore's Nup96 site, the lamina point), cell-local; false for a docking strand (its dye is its site) or a dye
   // whose element is gone.
   bool DyeSiteOf(const WorldDye& d, Pt3& site);
   // ABI 19 (ground truth): every dye of SitesInWindow (same order) with its binding site and mean emission dipole in
   // world coordinates (um; the dipole a unit vector). A docking strand's site is the dye; hasDir is false for Free.
   // only (if given): just the dyes whose id is in it.
   struct DyeDetail {
      WorldDye dye;
      Pt3 site, dir;
      bool hasSite, hasDir;
   };
   void DyeDetailsInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                           std::vector<DyeDetail>& out, const std::vector<uint32_t>* only = nullptr);

   // The pores of the cell of chunk (cx, cy) (cell-local, candidate order);
   // false if that chunk holds no cell (isc_cell_npcs).
   bool CellNpcs(int32_t cx, int32_t cy, std::vector<Npc>& out);
   // The lamina points of the cell at chunk (cx, cy) (cell-local, candidate order); false if there is no cell there.
   bool CellLamin(int32_t cx, int32_t cy, std::vector<LaminPoint>& out);

   // The packed cell of chunk (cx, cy); false if that chunk holds none.
   bool FindCell(int32_t cx, int32_t cy, Cell& out);

   // The packed cells of 8x8-chunk block (bx, by), in the block's order
   // (packed now if not cached).
   const std::vector<Cell>& BlockCells(int32_t bx, int32_t by);
   // Installs block (bx, by) from rows another world of the same seed and
   // params packed (`stride` doubles each: cx, cy, x, y, packRot first, as
   // the C ABI's cell rows); each cell's shape is recomputed from its
   // address. skipped = the block was cached already (nothing changes).
   // False (nothing changes) if a row is not a present cell of the block or
   // the rows are out of the block's (cx, then cy) order. Caches only.
   bool SetPackedBlock(int32_t bx, int32_t by, const double* rows, int32_t n, int stride, bool& skipped);

   // Fluorescent-dye counts on an nx x ny grid over the rect (row-major, y
   // outer), every structure; returns the total.
   long DensityInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                        int nx, int ny, float* out);

   // Fluorescent-dye counts on an nx x ny x nz grid over the rect and
   // [zMin, zMax), out[(k*ny + iy)*nx + ix]; plane k spans
   // [zMin + k*(zMax-zMin)/nz, ...). structureMask: bit s = structure s.
   // Bins straight from the dye blocks (no copy); returns the total.
   // zMin/zMax may be infinite only with nz = 1.
   long Density3dInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                          int nx, int ny, int nz, unsigned structureMask, float* out);

   // Optical volume (ABI 6, BrightField): per voxel of an nx x ny x nz grid
   // over the rect and [zMin, zMax) (finite), the volume fractions of
   // cytoplasm (cell body minus nucleus), nucleus and microtubule (12.5 nm
   // tubes), channel-major: out[((ch*nz + k)*ny + iy)*nx + ix], ch = 0, 1, 2.
   // Each column is sampled at sub x sub points per voxel footprint; the
   // z overlaps are exact (the body is a height field over the coverslip,
   // the nucleus an ellipsoid). Pure geometry: no optical constants. Cells
   // add (packing keeps them apart). Returns the number of cells that reach
   // the rect.
   long OpticalVolumeInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                              int nx, int ny, int nz, int sub, float* out);

   // The cell's assets; withMts = false may leave the microtubules unbuilt
   // (the cytoplasm mesh alone, for the viewer).
   CellAssets& Assets(const Cell& c, bool withMts = true);
   void DropCaches();
   const WorldStats& Stats() const { return stats_; }

private:
   // A microtubule dye's place on its axis (DyeSiteOf and DyeOrientationOf share it): frames, arc S, segment, theta.
   struct MtDyeAt {
      const MtFrames* fr;
      size_t seg;
      double S, theta;
   };
   bool MtDyeAtOf(CellAssets& A, const WorldDye& d, MtDyeAt& m);
   // DyeSiteOf / DyeOrientationOf on the dye's cell assets (mt: its MtDyeAt, nullptr when it has none).
   bool DyeSiteIn(CellAssets& A, const WorldDye& d, const MtDyeAt* mt, Pt3& site);
   bool DyeOrientationIn(CellAssets& A, const WorldDye& d, const MtDyeAt* mt, Pt3& dir);
public:
   // A dye of a block as the queries read it (issue 16: millions of dyes in a dense FOV, so the cell, microtubule and
   // structure are the block's): world position, id, and the lattice address kn = k << 24 | n.
   struct PackedDye {
      double x, y, z;
      uint32_t id, kn;
      int32_t K() const { return (int32_t)(kn >> 24); }
      int32_t N() const { return (int32_t)(kn & 0xFFFFFFu); }
   };
   // A block's dyes as kept (2026-11-27, spec/ALGORITHM.md "Dye positions at 0.1 nm"): 16 bytes each, was 32 (three
   // doubles) -- the dye record is the whole per-dye memory of a dense field (DNA-PAINT, WideField: 6.5 M dyes in a
   // 55 um window). A position is on a 0.1 nm lattice, step g = floor(v x 1e4 - kPhase + 0.5) per axis, kept as an int16
   // offset from the block's first dye (+-3.27 um: a 1 um block and its linkage; a block that reaches further keeps
   // int32 offsets, 20 bytes); the dye's position IS (g + kPhase) / 1e4 um, the same for every
   // reader: nothing downstream sees the generator's unrounded value. Only IEEE-rounded single operations (a product, sums,
   // floor, an integer's conversion, a quotient; no libm): the same bits on every platform and thread count.
   class DyeStore {
   public:
      static constexpr double kStepsPerUm = 10000.0;
      // The lattice sits a fixed part of a step off the round values (2 - the golden ratio): a host's grids (25 nm
      // dye planes and cells, pixel edges, 0.25 um tiles) have their edges on round numbers, and a dye exactly on an
      // edge is in one cell or its neighbour by the last bit of how that edge was computed -- ctest widefield's
      // "dye tiles == one density query" lost 12 of 139898 dyes on the round lattice. Off it, a dye is never nearer
      // than 0.038 nm to such an edge.
      static constexpr double kPhase = 0.3819660112501051;
      static int64_t Steps(double um) { return (int64_t)std::floor(um * kStepsPerUm - kPhase + 0.5); }
      static double Um(int64_t steps) { return ((double)steps + kPhase) / kStepsPerUm; }
      size_t size() const { return wide_.empty() ? rec_.size() : wide_.size(); }
      bool empty() const { return rec_.empty() && wide_.empty(); }
      void clear()
      {
         rec_.clear();
         wide_.clear();
         based_ = false;
      }
      void reserve(size_t n) { rec_.reserve(n); }
      size_t Bytes() const { return rec_.capacity() * sizeof(Rec) + wide_.capacity() * sizeof(Wide); }
      // Adds d at its 0.1 nm position, which it returns (the dye as every reader will see it).
      PackedDye push_back(const PackedDye& d)
      {
         const int64_t g[3] = { Steps(d.x), Steps(d.y), Steps(d.z) };
         if (!based_) {
            base_[0] = g[0]; base_[1] = g[1]; base_[2] = g[2];
            based_ = true;
         }
         const int64_t o[3] = { g[0] - base_[0], g[1] - base_[1], g[2] - base_[2] };
         auto fits = [](int64_t v) { return v >= INT16_MIN && v <= INT16_MAX; };
         if (wide_.empty() && fits(o[0]) && fits(o[1]) && fits(o[2])) {
            rec_.push_back({ (int16_t)o[0], (int16_t)o[1], (int16_t)o[2], 0, d.id, d.kn });
         } else {
            if (wide_.empty()) {
               wide_.reserve(std::max(rec_.capacity(), rec_.size() + 1));
               for (const Rec& r : rec_) wide_.push_back({ r.dx, r.dy, r.dz, r.id, r.kn });
               std::vector<Rec>().swap(rec_);
            }
            wide_.push_back({ (int32_t)o[0], (int32_t)o[1], (int32_t)o[2], d.id, d.kn });
         }
         return { Um(g[0]), Um(g[1]), Um(g[2]), d.id, d.kn };
      }
      PackedDye operator[](size_t i) const
      {
         if (wide_.empty()) {
            const Rec& r = rec_[i];
            return { Um(base_[0] + r.dx), Um(base_[1] + r.dy), Um(base_[2] + r.dz), r.id, r.kn };
         }
         const Wide& r = wide_[i];
         return { Um(base_[0] + r.dx), Um(base_[1] + r.dy), Um(base_[2] + r.dz), r.id, r.kn };
      }
      // (for (const PackedDye& d : dyes): each dye by value)
      struct Iter {
         const DyeStore* s;
         size_t i;
         PackedDye operator*() const { return (*s)[i]; }
         Iter& operator++() { ++i; return *this; }
         bool operator!=(const Iter& o) const { return i != o.i; }
      };
      Iter begin() const { return { this, 0 }; }
      Iter end() const { return { this, size() }; }

   private:
      struct Rec { int16_t dx, dy, dz; uint16_t pad; uint32_t id, kn; };
      struct Wide { int32_t dx, dy, dz; uint32_t id, kn; };
      int64_t base_[3] = { 0, 0, 0 };
      bool based_ = false;
      std::vector<Rec> rec_;
      std::vector<Wide> wide_;
   };
   struct DyeBlock {
      DyeStore dyes;                        // world coordinates, on the 0.1 nm grid
      int32_t cx = 0, cy = 0, mtIndex = 0;  // mtIndex -1 on a pore or lamina block
      uint32_t h1 = 0;                      // DyeH1 of the microtubule (NpcH1 / LaminH1 of the cell's pores / lamina)
      int32_t structure = STRUCTURE_MT;
      double zLo = 0, zHi = 0;              // z range of the dyes
      uint64_t used = 0;                    // last query that touched the block
      uint64_t done = 0;                    // last query that has finished with it (ForEachDyeBlock, ABI 21)
      uint32_t phase = 0;                   // per-block hash, staggers the extensions
      bool generated = false;               // dyes filled in (ForEachDyeBlock)
      // The dyes' xy extent (BlockBox, made on first use).
      bool box = false;
      double bx0 = 0, bx1 = 0, by0 = 0, by1 = 0;
      // What a library above keeps with the block (photophysics: its schedules and clock-map state), made by it on
      // first use and gone with the block.
      std::shared_ptr<BlockSidecar> side;
   };
   // ---- for the libraries above (photophysics/kinetics.h): the dye blocks, their walk, the labelling ----
   using BlockPrep = std::function<void(DyeBlock&)>;
   using BlockNeeds = std::function<bool(const DyeBlock&)>;
   // ForEachDyeBlock (below) for a caller outside this class; prep and needs may be null.
   void WalkDyeBlocks(double x0, double y0, double x1, double y1, double zMin, double zMax, const BlockPrep& prep,
                      const BlockNeeds& needs, const std::function<void(DyeBlock&)>& fn);
   // Every cached dye block (makes none).
   void ForEachCachedBlock(const std::function<void(DyeBlock&)>& f);
   // b's dye extent (bx0 .. by1), made on first use. Touches only b.
   static void BlockBox(DyeBlock& b);
   // The labelling of a structure (STRUCTURE_*). A change of density, fluorescent fraction or linkage redraws the dyes
   // (cells and microtubules stay cached; dyesChanged says so). A labelling without a linkage (hasLinkage false) gets
   // the structure's LegacyLinkage; the linkage is kept normalised (NormLinkage). False (nothing changes) for a bad
   // structure or an invalid labelling (ValidateLabelling).
   bool SetLabelling(int structure, const Labelling& l, bool* dyesChanged = nullptr);
   const Labelling& GetLabelling(int structure) const { return labels_[(size_t)structure]; }
   // The shared worker pool (a PoolScope around a walk), and what a cache over the blocks is keyed on: a count of the
   // blocks let go (evictions, DropCaches) and of the label changes.
   const std::shared_ptr<WorkerPool>& Pool() const { return pool_; }
   uint64_t Evictions() const { return evictions_; }
   uint64_t LabelVersion() const { return labelVersion_; }
   // A time limit for the walks that follow (a prefetch): past it a walk stops early. EndDeadline: whether one did.
   void BeginDeadline(const std::chrono::steady_clock::time_point* d)
   {
      deadline_ = d;
      stopped_ = false;
   }
   bool EndDeadline()
   {
      deadline_ = nullptr;
      const bool s = stopped_;
      stopped_ = false;
      return s;
   }

private:
   using BlockKey = std::array<int32_t, 5>; // cx, cy, structure, element (microtubule, molecule; 0 for pores, lamina), block
   struct BlockKeyHash {
      size_t operator()(const BlockKey& k) const
      {
         uint64_t h = 0x9E3779B97F4A7C15ull;
         for (int32_t v : k) {
            h ^= (uint32_t)v + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2);
            h *= 0xBF58476D1CE4E5B9ull;
         }
         return (size_t)(h ^ (h >> 31));
      }
   };
   // The cells the public CellsInRect returns, as pointers into blocks_
   // (valid until the next block is packed; the walks here pack nothing
   // after it ran).
   void CellsInRectPtr(double x0, double y0, double x1, double y1, std::vector<const Cell*>& out);
   std::vector<Cell> PackBlock(int32_t bx, int32_t by) const;
   // Builds the assets of those cells not cached yet, in parallel, for the
   // next Assets() calls to take (they keep the usual order).
   void PrebuildAssets(const std::vector<const Cell*>& cells);
   const std::vector<Cell>& PackedBlock(int32_t bx, int32_t by);
   // For every 1 um dye block that can reach the rect/z range, in a fixed
   // order: prep(DyeBlock&) -- work on that block alone, run in parallel
   // over the blocks of a cell (nullptr: none), needs(const DyeBlock&) says
   // whether a block has prep work -- then fn(DyeBlock&), serially, in that
   // order. Missing dye blocks and cell assets are built in parallel first.
   template <class Fn>
   void ForEachDyeBlock(double x0, double y0, double x1, double y1, double zMin, double zMax,
                        const BlockPrep& prep, const BlockNeeds& needs, Fn fn);
   DyeBlock& FindDyeBlock(const Cell& c, int structure, int element, int block);
   void GenerateDyes(DyeBlock& blk, const Cell& c, const std::vector<Pt3>& pts, const MtFrames& fr, int mtIndex,
                     int block) const;
   // The fluorescent pore dyes of pore block `block` of the cell (CellAssets::npcBlocks).
   void GenerateNpcDyes(DyeBlock& blk, const Cell& c, const CellAssets& A, int block) const;
   void GenerateLaminDyes(DyeBlock& blk, const Cell& c, const CellAssets& A, int block) const;
   // Whether the pores carry dyes (npcDensity, the pore label's density and fluorescent fraction > 0).
   bool NpcsLabelled() const;
   bool LaminLabelled() const;
   // The farthest a microtubule dye can be from the axis, and a pore dye from its pore's centre (um).
   double MtDyeReach() const;
   double NpcDyeReach() const;
   double LaminDyeReach() const;
   // The fluorescent docking strands of one origami molecule (cx, cy, mtIndex
   // = tile x, tile y, molecule index; k = spot, n = ring position).
   void GenerateOrigamiDyes(DyeBlock& blk, const OrigamiMolecule& m) const;
   template <class Fn>
   void ForEachTtBlock(double x0, double y0, double x1, double y1, const BlockPrep& prep, const BlockNeeds& needs,
                       Fn fn);
   void GenerateTtDyes(DyeBlock& blk, int32_t tx, int32_t ty) const;
   // ForEachDyeBlock of an origami world: one block per molecule in reach.
   template <class Fn>
   void ForEachOrigamiBlock(double x0, double y0, double x1, double y1, const BlockPrep& prep, const BlockNeeds& needs,
                            Fn fn);
   // Calls fn(block, dye) for every dye in the rect/z range, in block order.
   template <class Fn>
   void ForEachDye(double x0, double y0, double x1, double y1, double zMin, double zMax, Fn fn);
   static WorldDye DyeAt(const DyeBlock& b, const PackedDye& d)
   {
      return { d.x, d.y, d.z, d.id, b.cx, b.cy, b.mtIndex, d.K(), d.N(), b.structure };
   }
   uint32_t seed_;
   Params p_;
   std::unique_ptr<OrigamiField> origami_;   // specimen 1
   const TestTarget* tt_ = nullptr;           // specimen 4 (shared, built once per polarity)
   std::unique_ptr<FiducialField> fiducials_;   // every specimen
   size_t assetCap_;
   // The cells of the last dye-block walk's window: the asset cache holds at least these (2026-11-27). A window of
   // more cells than assetCap_ (48: a 2048 px field at 100 nm is ~60) evicted its first cells' assets while it
   // walked its last, and built them all again on the next walk.
   size_t assetFloor_ = 0;
   size_t dyeCap_;
   size_t dyeHardCap_ = std::numeric_limits<size_t>::max();   // (none; size_t is 32-bit in WebAssembly)
   std::map<std::pair<int32_t, int32_t>, std::vector<Cell>> blocks_;
   // LRU of cell assets, most recent first
   std::list<std::pair<std::pair<int32_t, int32_t>, std::unique_ptr<CellAssets>>> assets_;
   // LRU of dye blocks (most recent first), bounded by the number of dyes held
   std::list<std::pair<BlockKey, DyeBlock>> dyeLru_;
   std::unordered_map<BlockKey, std::list<std::pair<BlockKey, DyeBlock>>::iterator, BlockKeyHash> dyeIndex_;
   size_t dyeCount_ = 0;
   uint64_t query_ = 0;                    // counts queries, for DyeBlock::used
   uint64_t evictions_ = 0, labelVersion_ = 0;
   // The last walks of ForEachDyeBlock (2026-11-27): a window's blocks in walk order, kept while no block was evicted
   // and no label changed. A live view asks for the same window every frame; finding its blocks again (the cells'
   // assets, every block's midpoint test, a hash lookup and an LRU splice each) was ~11 of a 1024 px frame's 18 ms
   // events query, all on the calling thread. A cache only: the blocks and their order are the walk's.
   struct WalkMemo {
      double x0 = 0, y0 = 0, x1 = 0, y1 = 0, zMin = 0, zMax = 0;
      uint64_t evictions = 0, labelVersion = 0;
      bool valid = false;
      std::vector<DyeBlock*> blocks;
   };
   std::array<WalkMemo, 4> walkMemo_;
   size_t walkMemoNext_ = 0;
   // A walk's time limit while a prefetch runs (BeginDeadline; ForEachDyeBlock stops past it).
   bool PastDeadline();
   const std::chrono::steady_clock::time_point* deadline_ = nullptr;
   bool stopped_ = false;
   std::array<Labelling, STRUCTURE_COUNT> labels_;
   // Built ahead in parallel for the current walk (PackedBlock / Assets take
   // them from here instead of building).
   std::map<std::pair<int32_t, int32_t>, std::vector<Cell>> packPrebuilt_;
   std::map<std::pair<int32_t, int32_t>, std::unique_ptr<CellAssets>> assetPrebuilt_;
   WorldStats stats_;
   // The shared worker pool (parallel.h), installed for every public call.
   std::shared_ptr<WorkerPool> pool_;
   // The packed-block disk store (SetCacheDir), if any.
   std::unique_ptr<BlockStore> store_;
   // The cells of rows (cx, cy, x, y, packRot, ...; `stride` doubles per
   // row) as SetPackedBlock installs them: validated, rebuilt from their
   // address, the pose from the row. False if a row is not a present cell of
   // block (bx, by) in order.
   bool CellsFromRows(int32_t bx, int32_t by, const double* rows, int32_t n, int stride, std::vector<Cell>& out) const;
   // A stored block's cells, if the store has valid rows for it.
   bool StoredBlock(int32_t bx, int32_t by, std::vector<Cell>& out);
};

// Cell-local (lx, ly) -> world, as the JS localToWorld (packRot, then x/y).
void LocalToWorld(const Cell& c, double lx, double ly, double& wx, double& wy);

} // namespace isc::structure
