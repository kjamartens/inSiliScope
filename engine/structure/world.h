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
#include "structure/clockmap.h"
#include "structure/dyes.h"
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

namespace isc {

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

// One blink (state STATE_BLINK, aux 0) or continuous window (EventState) of
// one dye, in world um and simulated seconds.
struct WorldEvent {
   double x, y, z;
   double tOn, tOff, brightness;
   double aux;
   uint32_t id;
   uint8_t structure, state;
   uint64_t key = 0;   // a scheduled blink in its block: dye index << 32 | blink index (the map queries' order)
};

// A continuous window of a map query (ABI 14): the window in the sample's time and the dye's clock -- DOSE: its dose
// at tOpen and per second after; ACTIVATION: its activation time and 1; GLOBAL: tOpen and 1.
struct MapWindow {
   WorldEvent e;
   double clock, rate;
};

// A persistent-site blink cached in its dye block: dye index in the block,
// and (bin, j) to restore PersistentBlinks' order.
struct PersistentEvent {
   double tOn, tOff, brightness;
   uint32_t dye, bin, j;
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
   long schedulesBuilt = 0;     // blocks whose blink schedules were built
   long persistentBuilt = 0;    // persistent-blink bin ranges built
   long prefetches = 0;         // Prefetch passes that scanned
   long mapDyes = 0;            // ABI 14: dyes whose clock a map query read (each once per present)
   long mapWalks = 0;           // ... and activation walks over the steps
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
   // (DNA-PAINT), [5] the clock map's per-dye state, [6] the blocks themselves (list node, index entry, walk memo).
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

   // Blinks of the fluorescent dyes in the rect/z range with tOn < t1 and
   // tOff > t0 (simulated seconds, see Kinetics), state STATE_BLINK. Every
   // blink is a pure function of its dye's address (and, for DNA-PAINT, its
   // time bin), so the answer depends only on (seed, params, labels, rect,
   // t0, t1). Appends, ordered by block.
   void EventsInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                       double t0, double t1, std::vector<WorldEvent>& out);

   // The continuous windows (LabelSchedule: PRE, INITIAL_ON, ALWAYS_ON with
   // tOff infinite) of the dyes in the rect/z range that end after tMin, dye
   // order per block, brightness 1. Made on each call (not cached).
   void ContinuousInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax, double tMin,
                           std::vector<WorldEvent>& out);

   // Warms the caches for the rect/z range (cells, dye blocks, blink
   // schedules, persistent blinks around [t0, t1)) for up to budgetMs, e.g.
   // a margin around the window, in the time before the next query. Changes
   // no answer. True if the whole region is cached (a repeat over a region
   // already done returns at once), false if the budget ran out first.
   bool Prefetch(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                 double budgetMs);

   // The label of a structure (STRUCTURE_*). A change of density,
   // fluorescent fraction or linkage redraws the dyes (cells and microtubules
   // stay cached); any other change only drops the schedules. A label without
   // a linkage (hasLinkage false) gets the structure's LegacyLinkage; the
   // linkage is kept normalised (NormLinkage). False (nothing changes) for a
   // bad structure or an invalid label (ValidateLabel).
   bool SetLabel(int structure, const Label& l);
   const Label& GetLabel(int structure) const { return labels_[(size_t)structure]; }

   // ABI 11: the kinetics history of the following queries (EventsInWindow,
   // ContinuousInWindow, Prefetch): segment starts tStart (tStart[0] = 0,
   // increasing) and per segment the kinetics of every structure, kin[i *
   // STRUCTURE_COUNT + s]. Empty: none (each label's kinetics from t = 0). The
   // dye blocks keep a schedule per history, up to 1 + kParkedSlots (clock
   // regions sharing a block do not rebuild each other; a label change of the
   // kinetics alone keeps those made under a history). False (nothing
   // changes) on bad input.
   bool SetKineticsHistory(const std::vector<double>& tStart, const std::vector<Kinetics>& kin);
   // Structure s's history (nullptr: none).
   const KineticsHistory* HistoryOf(int s) const
   {
      return hist_[(size_t)s].Size() ? &hist_[(size_t)s] : nullptr;
   }

   // ABI 14 (clockmap.h): the clock map of the map queries below (the ABI 11 history stays for the others). False
   // (nothing changes) on bad input, with why in err. A DNA-PAINT label is always on the sample's time (its clock's
   // kinetics history; binding needs no light), and an activation clock applies to PALM only (others: on T).
   bool SetClockMap(ClockMap m, std::string* err = nullptr);
   void ClearClockMap() { map_.reset(); }
   const ClockMap* GetClockMap() const { return map_.get(); }
   // Blinks overlapping [t0, t1) of the sample's time T, each dye read on its own clock, times in T (state
   // STATE_BLINK). A dye at a dose rate 0 now is frozen and emits nothing. Order: by block, then (tOn, the blink's time
   // on its own clock, dye, blink) -- under a uniform map EventsInWindow's order and values.
   void EventsInMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                    std::vector<WorldEvent>& out);
   // The continuous windows ending after tMin (T), dye order per block, times in T, with each dye's clock.
   // structMask: the structures asked for (bit s); the others' blocks are skipped.
   void ContinuousInMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double tMin,
                        std::vector<MapWindow>& out, uint32_t structMask = ~0u);
   // Prefetch for the map queries over [t0, t1) of T.
   bool PrefetchMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                    double budgetMs);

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
   // The kinetics a schedule reads: a history (nullptr: the label's kinetics) and its fingerprint (0: none); dose: a
   // dose clock with epochs (each dye's history from its bounds; ABI 14).
   struct ClockView {
      const KineticsHistory* hist;
      uint64_t fp;
      const StructClock* dose;
   };
   ClockView ViewOf(int s) const { return { HistoryOf(s), histFp_[(size_t)s], nullptr }; }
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
      bool scheduled = false;
      double tLo = 0, horizon = 0;          // the blinks kept: ending after tLo, starting before horizon
      std::vector<WorldEvent> events;       // those blinks (dSTORM, PALM), by tOn
      double maxOn = 0;                     // longest of those (tOff - tOn)
      bool persistent = false;              // every dye a persistent (DNA-PAINT) site
      // Blinks of all persistent sites starting in time bins [pBin0, pBin1),
      // by tOn (PersistentCover extends them a range of bins at a time).
      std::vector<PersistentEvent> pEvents;
      long pBin0 = 0, pBin1 = 0;
      uint64_t used = 0;                    // last query that touched the block
      uint64_t done = 0;                    // last query that has finished with it (ForEachDyeBlock, ABI 21)
      uint32_t phase = 0;                   // per-block hash, staggers the extensions
      bool generated = false;               // dyes filled in (ForEachDyeBlock)
      // The kinetics history the schedule fields above (scheduled ... pBin1)
      // belong to (its fingerprint, 0 = none), and up to kParkedSlots others
      // (UseHistorySlot swaps them in).
      uint64_t fp = 0;
      struct Slot {
         uint64_t fp = 0;
         bool scheduled = false;
         double tLo = 0, horizon = 0, maxOn = 0;
         std::vector<WorldEvent> events;
         std::vector<PersistentEvent> pEvents;
         long pBin0 = 0, pBin1 = 0;
      };
      std::vector<Slot> parked;
      // ABI 14: the dyes' xy extent, and the clock map's state (MapState, made on first use).
      bool box = false;
      double bx0 = 0, bx1 = 0, by0 = 0, by1 = 0;
      struct MapState;
      std::shared_ptr<MapState> map;
   };
   // A shaped illumination's 1/16 dose steps make up to 16 histories in a FOV.
   static constexpr size_t kParkedSlots = 15;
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
   // Makes b.pEvents cover time bins [b0, b1] (the query ends at t1), and
   // extends them ahead of time at a per-block point of their last bin
   // (shortFirst: a first build reaches only one bin ahead). True if it built
   // anything. Touches only b (runs in parallel).
   bool PersistentCover(DyeBlock& b, long b0, long b1, double t1, bool shortFirst) const
   {
      return PersistentCover(b, b0, b1, t1, shortFirst, ViewOf(b.structure));
   }
   bool PersistentCover(DyeBlock& b, long b0, long b1, double t1, bool shortFirst, const ClockView& v) const;
   // Whether PersistentCover(b, b0, b1, t1) would build (the same test).
   bool CoverWouldBuild(const DyeBlock& b, long b0, long b1, double t1) const
   {
      return CoverWouldBuild(b, b0, b1, t1, histFp_[(size_t)b.structure]);
   }
   bool CoverWouldBuild(const DyeBlock& b, long b0, long b1, double t1, uint64_t fp) const;
   // ABI 14: the clock a map query reads for structure s (DNA-PAINT and a non-PALM activation clock: on T) and its
   // ClockView, b's dye extent, and the map's per-dye state of b.
   int MapMode(int s) const;
   ClockView MapView(int s) const;
   void BlockBox(DyeBlock& b) const;
   DyeBlock::MapState& MapStateOf(DyeBlock& b) const;
   // DOSE: dye i's dose at tOpen and per second (made once per present).
   void DoseOf(DyeBlock& b, uint32_t i, double& clock, double& rate) const;
   // ACTIVATION: the block's walks valid for the map's steps and, for a new present, its heap of dyes (ActHeap: those
   // not live and not ended by tNow, keyed by a lower bound of their activation); ExactAct: dye i's activation.
   void ActPrep(DyeBlock& b) const;
   void ActHeap(DyeBlock& b, double tNow) const;
   double ExactAct(DyeBlock& b, uint32_t i) const;
   // The map-query prep of one block over [t0, t1) of T (in parallel over blocks; touches only b).
   bool MapPrep(DyeBlock& b, double t0, double t1, bool shortFirst) const;
   bool MapNeeds(const DyeBlock& b, double t0, double t1) const;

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
   using BlockPrep = std::function<void(DyeBlock&)>;
   using BlockNeeds = std::function<bool(const DyeBlock&)>;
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
   // Builds b's blink schedule for a query [tLo, tMax) unless the cached one
   // covers it: the blinks ending after tLo and starting before the horizon
   // 2 tMax. A dye's blinks there do not depend on the query (DyeSchedule is
   // sequential from t = 0 and stops at the horizon), so any query history
   // gives the same blinks. True if it built (touches only b).
   bool Schedule(DyeBlock& b, double tLo, double tMax) const { return Schedule(b, tLo, tMax, ViewOf(b.structure)); }
   bool Schedule(DyeBlock& b, double tLo, double tMax, const ClockView& v) const;
   bool ScheduleCovers(const DyeBlock& b, double tLo, double tMax) const
   {
      return ScheduleCovers(b, tLo, tMax, histFp_[(size_t)b.structure]);
   }
   bool ScheduleCovers(const DyeBlock& b, double tLo, double tMax, uint64_t fp) const
   {
      return b.fp == fp && b.scheduled && b.horizon >= tMax && b.tLo <= tLo;
   }
   // Makes b's schedule fields those of the history of fingerprint fp:
   // a parked slot of that history, else empty ones (the old ones parked).
   // Touches only b.
   void UseHistorySlot(DyeBlock& b, uint64_t fp) const;
   // The DNA-PAINT bin range of a query [t0, t1) for structure s.
   struct PersistRange { bool persist; long b0, b1; };
   PersistRange PersistFor(int s, double t0, double t1) const { return PersistFor(s, t0, t1, ViewOf(s)); }
   PersistRange PersistFor(int s, double t0, double t1, const ClockView& v) const;
   // Calls fn(block, dye) for every dye in the rect/z range, in block order.
   template <class Fn>
   void ForEachDye(double x0, double y0, double x1, double y1, double zMin, double zMax, Fn fn);
   static WorldDye DyeAt(const DyeBlock& b, const PackedDye& d)
   {
      return { d.x, d.y, d.z, d.id, b.cx, b.cy, b.mtIndex, d.K(), d.N(), b.structure };
   }
   // The schedule + persistent-cover prep of EventsInWindow/Prefetch, with
   // the build counts added to stats_ afterwards.
   struct PrepCounts { std::atomic<long> schedules{0}, covers{0}; };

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
   // Prefetch: its time limit while it runs (ForEachDyeBlock stops past it)
   // and the last region it completed.
   bool PastDeadline();
   const std::chrono::steady_clock::time_point* deadline_ = nullptr;
   bool stopped_ = false;
   struct PrefetchRegion {
      double x0, y0, x1, y1, zMin, zMax;
      uint64_t evictions, labelVersion, histVersion;
      bool valid = false;
   };
   PrefetchRegion prefetchDone_ = {};
   std::array<Label, STRUCTURE_COUNT> labels_;
   // The kinetics history per structure (SetKineticsHistory; empty: none),
   // its fingerprint (0: none) and a count of its changes.
   std::array<KineticsHistory, STRUCTURE_COUNT> hist_;
   std::array<uint64_t, STRUCTURE_COUNT> histFp_ = {};
   uint64_t histVersion_ = 0;
   std::shared_ptr<const ClockMap> map_;   // ABI 14 (SetClockMap)
   uint64_t mapVersion_ = 0;
   std::vector<const PersistentEvent*> persistentScratch_;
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

} // namespace isc
