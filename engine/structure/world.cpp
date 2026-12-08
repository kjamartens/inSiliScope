#include "structure/world.h"

#include "base/jsmath.h"
#include "structure/cell_packing.h"
#include "base/WorldPool.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>

namespace isc::structure {

QueryTimes& LastQueryTimes()
{
   static thread_local QueryTimes t;
   return t;
}

void QueryTimesOut(double* out, int n)
{
   const QueryTimes& t = LastQueryTimes();
   const double v[11] = { t.walk, t.cells, t.generate, t.prep, t.take, t.rows, (double)t.blocks, (double)t.prepped,
                          (double)t.forks, (double)t.nCells, (double)t.cellsBuilt };
   for (int i = 0; i < n && i < 11; i++) out[i] = v[i];
}

namespace {

using QClock = std::chrono::steady_clock;
inline double QSince(QClock::time_point t0) { return std::chrono::duration<double>(QClock::now() - t0).count(); }

constexpr size_t BLOCK_CACHE_MAX = 4096;

inline int32_t FloorDiv(int32_t a, int32_t b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }

// Distance from (px, py) to the rect (0 inside).
inline double RectDist(double px, double py, double x0, double y0, double x1, double y1)
{
   const double dx = std::max(std::max(x0 - px, 0.0), px - x1);
   const double dy = std::max(std::max(y0 - py, 0.0), py - y1);
   return jsm::hypot(dx, dy);
}

Pt3 PointAtArc(const std::vector<Pt3>& pts, const MtFrames& fr, double S)
{
   const size_t seg = MtSegmentAt(fr, S);
   const double f = S - fr.cum[seg];
   const Pt3& t = fr.T[seg];
   return { pts[seg].x + t.x * f, pts[seg].y + t.y * f, pts[seg].z + t.z * f };
}

// Upper bound on how far a cell's footprint reaches from its home chunk:
// the worst-case rOuter (as InteractionChunks) twice over, plus a chunk for
// the packing displacement.
double CellReachUm(const Params& p)
{
   const double worstSemiMajor = (p.cellDiamMax / 2) / jsm::sqrt(std::max(0.05, p.cellElongMin));
   return 2 * worstSemiMajor * CELL_MOD_MAX * (p.cellRough > 0 && p.cellBlob > 0 ? 1 + TAIL_MAX : 1) + p.chunkSize;
}

// The microtubules of a cell's assets (and their reach), on demand.
void EnsureMts(uint32_t seed, CellAssets& a, const Params& p)
{
   if (a.mtsBuilt) return;
   a.mts = BuildMicrotubulesForCell(seed, a.cell, p, a.geom);
   a.mtReach.resize(a.mts.size());
   a.frames.resize(a.mts.size());
   a.mids.clear();
   for (size_t i = 0; i < a.mts.size(); i++) {
      double r = 0;
      for (const Pt3& q : a.mts[i].pts) r = std::max(r, jsm::hypot(q.x, q.y));
      a.mtReach[i] = r;
   }
   a.mtsBuilt = true;
}

// Points on the envelope (pores, lamina) in their dye blocks (JS world.js npcs(), lamin()): the points per
// NPC_BLOCK_UM cube, ordered (iz, iy, ix), points in candidate order within a block; reachXY: the farthest point from
// the cell centre (xy).
template <class T>
void EnvelopeBlocks(const Cell& c, const std::vector<T>& pts, std::vector<CellAssets::NpcBlock>& out, double& reachXYOut)
{
   std::map<std::array<int32_t, 3>, size_t> cubes;   // (iz, iy, ix) -> block: the map's order is the blocks' order
   std::vector<CellAssets::NpcBlock> blocks;
   double reachXY = 0;
   for (size_t i = 0; i < pts.size(); i++) {
      const T& q = pts[i];
      const int32_t ix = (int32_t)std::floor(q.c.x / NPC_BLOCK_UM), iy = (int32_t)std::floor(q.c.y / NPC_BLOCK_UM);
      const int32_t iz = (int32_t)std::floor(q.c.z / NPC_BLOCK_UM);
      auto it = cubes.find({ iz, iy, ix });
      if (it == cubes.end()) {
         it = cubes.emplace(std::array<int32_t, 3>{ iz, iy, ix }, blocks.size()).first;
         CellAssets::NpcBlock b;
         b.ix = ix; b.iy = iy; b.iz = iz;
         blocks.push_back(b);
      }
      blocks[it->second].ids.push_back((int32_t)i);
      reachXY = std::max(reachXY, jsm::hypot(q.c.x, q.c.y));
   }
   out.clear();
   out.reserve(blocks.size());
   for (const auto& kv : cubes) {
      CellAssets::NpcBlock b = std::move(blocks[kv.second]);
      b.x = (b.ix + 0.5) * NPC_BLOCK_UM;
      b.y = (b.iy + 0.5) * NPC_BLOCK_UM;
      b.z = (b.iz + 0.5) * NPC_BLOCK_UM;
      LocalToWorld(c, b.x, b.y, b.wx, b.wy);
      out.push_back(std::move(b));
   }
   reachXYOut = reachXY;
}

// The nuclear pores of a cell's assets and their dye blocks, on demand.
void EnsureNpcs(uint32_t seed, CellAssets& a, const Params& p)
{
   if (a.npcsBuilt) return;
   const Cell& c = a.cell;
   a.npcs = BuildNpcsForCell(seed, c.cx, c.cy, c, p);
   EnvelopeBlocks(c, a.npcs, a.npcBlocks, a.npcReachXY);
   NpcAttachmentPoints(p, a.npcSites);
   a.npcsBuilt = true;
}

// The nuclear lamina of a cell's assets (the pores first: it leaves them out) and its dye blocks, on demand.
void EnsureLamin(uint32_t seed, CellAssets& a, const Params& p)
{
   if (a.laminBuilt) return;
   EnsureNpcs(seed, a, p);
   const Cell& c = a.cell;
   a.lamin = BuildLaminForCell(seed, c.cx, c.cy, c, p, a.npcs);
   EnvelopeBlocks(c, a.lamin, a.laminBlocks, a.laminReachXY);
   a.laminBuilt = true;
}

// A cell's geometry and (withMts) microtubules (withNpcs: and pores; withLamin: and lamina): a pure function of seed,
// cell, params.
std::unique_ptr<CellAssets> BuildCellAssets(uint32_t seed, const Cell& c, const Params& p, bool withMts,
                                            bool withNpcs = false, bool withLamin = false)
{
   std::unique_ptr<CellAssets> a(new CellAssets());
   a->cell = c;
   a->geom = BuildMtCellGeom(c, p);
   if (withMts) EnsureMts(seed, *a, p);
   if (withNpcs) EnsureNpcs(seed, *a, p);
   if (withLamin) EnsureLamin(seed, *a, p);
   return a;
}

} // namespace

void LocalToWorld(const Cell& c, double lx, double ly, double& wx, double& wy)
{
   const double rot = c.packRot;
   if (rot == 0 || std::isnan(rot)) { wx = c.x + lx; wy = c.y + ly; return; }
   const double cr = jsm::cos(rot), sr = jsm::sin(rot);
   wx = c.x + lx * cr - ly * sr;
   wy = c.y + lx * sr + ly * cr;
}

const MtFrames& CellAssets::Frames(size_t i)
{
   if (!frames[i]) frames[i].reset(new MtFrames(BuildMtFrames(mts[i].pts)));
   return *frames[i];
}

const std::vector<CellAssets::BlockMid>& CellAssets::Mids(size_t i)
{
   if (mids.size() != mts.size()) mids.resize(mts.size());
   std::vector<BlockMid>& m = mids[i];
   if (m.empty() && mts[i].pts.size() >= 2) {
      const std::vector<Pt3>& pts = mts[i].pts;
      const MtFrames& fr = Frames(i);
      const double len = fr.Length();
      const int nBlocks = (int)std::ceil(len / DYE_BLOCK_UM);
      m.reserve((size_t)std::max(0, nBlocks));
      for (int b = 0; b < nBlocks; b++) {
         // Every point of block b lies within half a block (arc) of its midpoint.
         const Pt3 mid = PointAtArc(pts, fr, std::min((b + 0.5) * DYE_BLOCK_UM, len));
         double wx, wy;
         LocalToWorld(cell, mid.x, mid.y, wx, wy);
         m.push_back({ wx, wy, mid.z });
      }
   }
   return m;
}

World::World(uint32_t seed, const Params& p, size_t assetCacheCells, size_t dyeCacheDyes)
   : seed_(seed), p_(p), assetCap_(std::max<size_t>(1, assetCacheCells)), dyeCap_(dyeCacheDyes),
     pool_(AcquireWorkerPool())
{
   NormalizeParams(p_);
   NormalizeOrigamiParams(p_);
   if ((int)p_.specimen == SPECIMEN_NANORULERS) origami_.reset(new OrigamiField(seed_, p_));
   if ((int)p_.specimen == SPECIMEN_TESTTARGET) tt_ = &TestTargetFor(p_.ttPolarity >= 0.5);
   fiducials_.reset(new FiducialField(seed_, p_, [this](double x, double y) { return SurfaceHeightAt(x, y); }));
   for (int s = 0; s < STRUCTURE_COUNT; s++) {
      labels_[(size_t)s].linkage = NormLinkage(LegacyLinkage(s));
      labels_[(size_t)s].hasLinkage = true;
   }
}

bool World::NpcsLabelled() const
{
   const Labelling& l = labels_[STRUCTURE_NPC];
   return p_.npcDensity > 0 && l.density > 0 && l.fluorescentFraction > 0;
}

double World::MtDyeReach() const
{
   const Linkage& lk = labels_[STRUCTURE_MT].linkage;
   return (MT_RADIUS_NM + lk.binderNm + lk.binderFlexNm + lk.linkerMaxNm) * 1e-3;
}

double World::NpcDyeReach() const
{
   return NpcSiteReachUm(p_) + LinkageReachNm(labels_[STRUCTURE_NPC].linkage) * 1e-3;
}

bool World::LaminLabelled() const
{
   const Labelling& l = labels_[STRUCTURE_LAMIN];
   return p_.laminDensity > 0 && l.density > 0 && l.fluorescentFraction > 0;
}

double World::LaminDyeReach() const
{
   return LinkageReachNm(labels_[STRUCTURE_LAMIN].linkage) * 1e-3;
}

World::~World()
{
   if (store_) store_->Flush();
}

bool World::SetCacheDir(const std::string& dir, const char* worldVersion)
{
   if (store_) {
      store_->Flush();
      store_.reset();
   }
   if (dir.empty() || NoCells()) return true;   // the store holds packed cells: a cell field's only
   std::unique_ptr<BlockStore> s(new BlockStore());
   if (!s->Open(dir, BlockStoreKey(seed_, PackingFingerprint(p_), worldVersion))) return false;
   store_ = std::move(s);
   return true;
}

bool World::FlushCache() { return store_ ? store_->Flush() : false; }

namespace {
// The store's rows of packed cells: cx, cy, x, y, packRot.
std::vector<double> StoreRows(const std::vector<Cell>& cells)
{
   std::vector<double> rows;
   rows.reserve(cells.size() * BLOCK_STORE_STRIDE);
   for (const Cell& c : cells) {
      rows.push_back(c.cx); rows.push_back(c.cy);
      rows.push_back(c.x); rows.push_back(c.y); rows.push_back(c.packRot);
   }
   return rows;
}
} // namespace

bool World::StoredBlock(int32_t bx, int32_t by, std::vector<Cell>& out)
{
   const std::vector<double>* rows = store_->Find(bx, by);
   if (!rows) return false;
   if (CellsFromRows(bx, by, rows->data(), (int32_t)(rows->size() / BLOCK_STORE_STRIDE), BLOCK_STORE_STRIDE, out))
      return true;
   store_->Erase(bx, by);   // not this world's cells (another core version, a damaged file): repack
   out.clear();
   return false;
}

void World::DropCaches()
{
   blocks_.clear();
   assets_.clear();
   dyeLru_.clear();
   dyeIndex_.clear();
   dyeCount_ = 0;
   evictions_++;   // (what a cache above keyed on the blocks: gone)
   assetFloor_ = 0;
   for (WalkMemo& m : walkMemo_) m = WalkMemo();
}

std::vector<Cell> World::PackBlock(int32_t bx, int32_t by) const
{
   const int32_t cx0 = bx * PACK_BLOCK_CHUNKS, cy0 = by * PACK_BLOCK_CHUNKS;
   const int32_t cx1 = cx0 + PACK_BLOCK_CHUNKS - 1, cy1 = cy0 + PACK_BLOCK_CHUNKS - 1;
   std::vector<Cell> cells;
   if (p_.enablePacking) {
      const int32_t M = InteractionChunks(p_) + 2;
      CandidateMap m = BuildCandidateMap(seed_, cx0 - M, cy0 - M, cx1 + M, cy1 + M, p_);
      PackMap(m, p_);
      for (size_t i = 0; i < m.cells.size(); i++) {
         const Cell& c = m.cells[i];
         if (m.alive[i] && c.cx >= cx0 && c.cx <= cx1 && c.cy >= cy0 && c.cy <= cy1) cells.push_back(c);
      }
   } else {
      for (int32_t cx = cx0; cx <= cx1; cx++)
         for (int32_t cy = cy0; cy <= cy1; cy++) {
            Cell c = RawCandidate(seed_, cx, cy, p_);
            if (c.present) cells.push_back(c);
         }
   }
   return cells;
}

const std::vector<Cell>& World::PackedBlock(int32_t bx, int32_t by)
{
   const auto key = std::make_pair(bx, by);
   auto it = blocks_.find(key);
   if (it != blocks_.end()) return it->second;
   if (blocks_.size() >= BLOCK_CACHE_MAX) blocks_.clear();
   std::vector<Cell> cells;
   auto pre = packPrebuilt_.find(key);
   if (pre != packPrebuilt_.end()) {
      cells = std::move(pre->second);
      packPrebuilt_.erase(pre);
   } else if (store_ && StoredBlock(bx, by, cells)) {
      stats_.blocksFromStore++;
      return blocks_.emplace(key, std::move(cells)).first->second;
   } else {
      cells = PackBlock(bx, by);
   }
   stats_.blocksPacked++;
   if (store_) store_->Put(bx, by, StoreRows(cells));
   return blocks_.emplace(key, std::move(cells)).first->second;
}

void World::CellsInRect(double x0, double y0, double x1, double y1, std::vector<Cell>& out)
{
   std::vector<const Cell*> ptrs;
   CellsInRectPtr(x0, y0, x1, y1, ptrs);
   out.reserve(out.size() + ptrs.size());
   for (const Cell* c : ptrs) out.push_back(*c);
}

void World::CellsInRectPtr(double x0, double y0, double x1, double y1, std::vector<const Cell*>& out)
{
   if (NoCells()) return;
   PoolScope scope(pool_);
   const double S = p_.chunkSize, reach = CellReachUm(p_);
   const int32_t cxLo = (int32_t)std::floor((x0 - reach) / S), cxHi = (int32_t)std::floor((x1 + reach) / S);
   const int32_t cyLo = (int32_t)std::floor((y0 - reach) / S), cyHi = (int32_t)std::floor((y1 + reach) / S);
   const int32_t bx0 = FloorDiv(cxLo, PACK_BLOCK_CHUNKS), bx1 = FloorDiv(cxHi, PACK_BLOCK_CHUNKS);
   const int32_t by0 = FloorDiv(cyLo, PACK_BLOCK_CHUNKS), by1 = FloorDiv(cyHi, PACK_BLOCK_CHUNKS);
   // Pack the missing blocks in parallel (each is a pure function of its
   // address); PackedBlock below takes them in the usual order. With few
   // missing blocks the relaxation inside each block gets the threads
   // instead (Relax runs its cells in parallel when not nested).
   std::vector<std::pair<int32_t, int32_t>> missing;
   for (int32_t bx = bx0; bx <= bx1; bx++)
      for (int32_t by = by0; by <= by1; by++)
         if (!blocks_.count(std::make_pair(bx, by)) && !(store_ && store_->Find(bx, by)))
            missing.push_back(std::make_pair(bx, by));
   // The block cache's reset (PackedBlock) must not happen in the loop below:
   // the pointers returned would dangle. Reset here if it would.
   if (blocks_.size() + missing.size() >= BLOCK_CACHE_MAX) blocks_.clear();
   if (missing.size() > 1 && (int)missing.size() >= WorldThreads() / 2) {
      std::vector<std::vector<Cell>> built(missing.size());
      ParallelFor(missing.size(), 1, [&](size_t i) { built[i] = PackBlock(missing[i].first, missing[i].second); });
      for (size_t i = 0; i < missing.size(); i++) packPrebuilt_[missing[i]] = std::move(built[i]);
   }
   for (int32_t bx = bx0; bx <= bx1; bx++)
      for (int32_t by = by0; by <= by1; by++)
         for (const Cell& c : PackedBlock(bx, by))
            if (RectDist(c.x, c.y, x0, y0, x1, y1) <= c.rOuter) out.push_back(&c);
   packPrebuilt_.clear();
   if (store_ && store_->Pending() >= 16) store_->Flush();
}

CellAssets& World::Assets(const Cell& c, bool withMts)
{
   PoolScope scope(pool_);
   const auto key = std::make_pair(c.cx, c.cy);
   for (auto it = assets_.begin(); it != assets_.end(); ++it) {
      if (it->first != key) continue;
      if (it != assets_.begin()) assets_.splice(assets_.begin(), assets_, it);
      CellAssets& a = *assets_.front().second;
      if (withMts) EnsureMts(seed_, a, p_);
      return a;
   }
   std::unique_ptr<CellAssets> a;
   auto pre = assetPrebuilt_.find(key);
   if (pre != assetPrebuilt_.end()) {
      a = std::move(pre->second);
      assetPrebuilt_.erase(pre);
   } else {
      a = BuildCellAssets(seed_, c, p_, withMts);
   }
   if (withMts) EnsureMts(seed_, *a, p_);
   stats_.cellsBuilt++;
   assets_.emplace_front(key, std::move(a));
   while (assets_.size() > std::max(assetCap_, assetFloor_)) assets_.pop_back();
   return *assets_.front().second;
}

void World::PrebuildAssets(const std::vector<const Cell*>& cells)
{
   const bool withNpcs = NpcsLabelled(), withLamin = LaminLabelled();
   std::vector<const Cell*> missing;
   std::vector<CellAssets*> partial;   // cached from a mesh-only request: microtubules (or pores, lamina) still to build
   for (const Cell* cp : cells) {
      const Cell& c = *cp;
      const auto key = std::make_pair(c.cx, c.cy);
      bool known = assetPrebuilt_.count(key) > 0;
      CellAssets* have = nullptr;
      for (auto it = assets_.begin(); !known && it != assets_.end(); ++it)
         if (it->first == key) { known = true; have = it->second.get(); }
      if (!known) {
         missing.push_back(cp);
         assetPrebuilt_[key] = nullptr;
      } else if (have && (!have->mtsBuilt || (withNpcs && !have->npcsBuilt) || (withLamin && !have->laminBuilt))) {
         partial.push_back(have);
      }
   }
   assetPrebuilt_.clear();
   // Few cells: each cell's microtubules run in parallel instead (see CellsInRect).
   const size_t work = missing.size() + partial.size();
   if (work > 1 && (int)work >= WorldThreads() / 2) {
      std::vector<std::unique_ptr<CellAssets>> built(missing.size());
      ParallelFor(work, 1, [&](size_t i) {
         if (i < missing.size()) built[i] = BuildCellAssets(seed_, *missing[i], p_, true, withNpcs, withLamin);
         else {
            EnsureMts(seed_, *partial[i - missing.size()], p_);
            if (withNpcs) EnsureNpcs(seed_, *partial[i - missing.size()], p_);
            if (withLamin) EnsureLamin(seed_, *partial[i - missing.size()], p_);
         }
      });
      for (size_t i = 0; i < missing.size(); i++)
         assetPrebuilt_[std::make_pair(missing[i]->cx, missing[i]->cy)] = std::move(built[i]);
   }
}

template <class Fn>
void World::ForEachDyeBlock(double x0, double y0, double x1, double y1, double zMin, double zMax,
                            const BlockPrep& prep, const BlockNeeds& needs, Fn fn)
{
   query_++;
   QueryTimes& qt = LastQueryTimes();
   qt = QueryTimes();
   const QClock::time_point tWalk = QClock::now();
   struct WalkTime {
      QueryTimes& q; QClock::time_point t0;
      ~WalkTime() { q.walk = QSince(t0); }
   } walkTime{ qt, tWalk };
   if (origami_) {
      ForEachOrigamiBlock(x0, y0, x1, y1, prep, needs, fn);
      return;
   }
   if (tt_) {
      ForEachTtBlock(x0, y0, x1, y1, prep, needs, fn);
      return;
   }
   if (NoCells()) return;   // a bead sample: no labelled structure
   // The window walked before, nothing evicted since: its blocks as that walk found them (WalkMemo), their prep in
   // one parallel pass over all of them (was one per cell), then fn in the walk's order. Not under a deadline (that
   // walk may stop early) or a hard cap (that walk lets blocks go as it goes).
   // (a remembered walk makes no dyes, so under the hard cap now it stays under it)
   const bool memoOk = !deadline_ && dyeCount_ <= dyeHardCap_;
   bool hardEvicted = false;
   if (memoOk)
      for (WalkMemo& m : walkMemo_) {
         if (!m.valid || m.evictions != evictions_ || m.labelVersion != labelVersion_ || m.x0 != x0 || m.y0 != y0 ||
             m.x1 != x1 || m.y1 != y1 || m.zMin != zMin || m.zMax != zMax)
            continue;
         const std::vector<DyeBlock*>& bl = m.blocks;
         const uint64_t q = query_;
         constexpr size_t CHUNK = 64;
         QClock::time_point tPart = QClock::now();
         ParallelFor((bl.size() + CHUNK - 1) / CHUNK, 1, [&](size_t ci) {
            const size_t end = std::min(bl.size(), (ci + 1) * CHUNK);
            for (size_t k = ci * CHUNK; k < end; k++) {
               DyeBlock& b = *bl[k];
               b.used = q;
               if (prep && needs(b)) prep(b);
            }
         });
         qt.prep = QSince(tPart);
         qt.forks = 1;
         qt.blocks = (long)bl.size();
         qt.prepped = prep ? (long)bl.size() : 0;   // (at most: needs() is asked in the pass)
         tPart = QClock::now();
         for (DyeBlock* b : bl) {
            fn(*b);
            b->done = q;
         }
         qt.take = QSince(tPart);
         stats_.dyeBlockHits += (long)bl.size();
         while (dyeCount_ > dyeCap_ && !dyeLru_.empty() && dyeLru_.back().second.used != query_) {
            dyeCount_ -= dyeLru_.back().second.dyes.size();
            dyeIndex_.erase(dyeLru_.back().first);
            dyeLru_.pop_back();
            evictions_++;
         }
         m.evictions = evictions_;   // (whatever went was not this window's: it keeps the blocks it used)
         return;
      }
   std::vector<DyeBlock*> walked;
   std::vector<const Cell*> cells;
   CellsInRectPtr(x0, y0, x1, y1, cells);
   assetFloor_ = cells.size();   // (kept until the next walk: this window's cells stay cached)
   const long built0 = stats_.cellsBuilt;
   // The assets of the cells not cached, built in parallel (Assets takes them
   // in the usual order). Not under a deadline: that walk may stop early.
   if (!deadline_) PrebuildAssets(cells);
   qt.cells = QSince(tWalk);
   qt.nCells = (long)cells.size();
   const double mtReach = MtDyeReach(), blockReach = DYE_BLOCK_UM / 2 + mtReach;
   // The envelope's targets (JS world.js forEachDyeBlock): the pores' then the lamina's blocks reaching within rb of the
   // rect, after the microtubules'.
   const bool npcOn = NpcsLabelled(), laminOn = LaminLabelled();
   const double npcRb = std::sqrt(3.0) / 2 * NPC_BLOCK_UM + NpcDyeReach();
   const double laminRb = std::sqrt(3.0) / 2 * NPC_BLOCK_UM + LaminDyeReach();
   struct Item { DyeBlock* b; int structure, mt, block; };
   std::vector<Item> batch;
   std::vector<size_t> work;
   for (const Cell* cp : cells) {
      const Cell& c = *cp;
      if (PastDeadline()) break;
      CellAssets& A = Assets(c);
      const double centreDist = RectDist(c.x, c.y, x0, y0, x1, y1);
      batch.clear();
      for (size_t i = 0; i < A.mts.size(); i++) {
         if (A.mts[i].pts.size() < 2 || centreDist > A.mtReach[i] + mtReach) continue;
         // The blocks' midpoints (world x, y and z), kept with the assets.
         const std::vector<CellAssets::BlockMid>& mids = A.Mids(i);
         for (int b = 0; b < (int)mids.size(); b++) {
            const CellAssets::BlockMid& mid = mids[(size_t)b];
            if (mid.z + blockReach < zMin || mid.z - blockReach >= zMax) continue;
            if (RectDist(mid.wx, mid.wy, x0, y0, x1, y1) > blockReach) continue;
            if (PastDeadline()) break;
            batch.push_back({ &FindDyeBlock(c, STRUCTURE_MT, (int)i, b), STRUCTURE_MT, (int)i, b });
         }
      }
      auto envelope = [&](int s, const std::vector<CellAssets::NpcBlock>& blocks, double reachXY, double rb) {
         if (blocks.empty() || centreDist > reachXY + rb) return;
         for (int b = 0; b < (int)blocks.size(); b++) {
            const CellAssets::NpcBlock& blk = blocks[(size_t)b];
            if (blk.z + rb < zMin || blk.z - rb >= zMax) continue;
            if (RectDist(blk.wx, blk.wy, x0, y0, x1, y1) > rb) continue;
            if (PastDeadline()) break;
            batch.push_back({ &FindDyeBlock(c, s, 0, b), s, -1, b });
         }
      };
      if (npcOn) {
         EnsureNpcs(seed_, A, p_);
         envelope(STRUCTURE_NPC, A.npcBlocks, A.npcReachXY, npcRb);
      }
      if (laminOn) {
         EnsureLamin(seed_, A, p_);
         envelope(STRUCTURE_LAMIN, A.laminBlocks, A.laminReachXY, laminRb);
      }
      // This cell's new dye blocks, then the prep work, in parallel; each
      // item touches only its own block.
      work.clear();
      for (size_t k = 0; k < batch.size(); k++)
         if (!batch[k].b->generated) work.push_back(k);
      QClock::time_point tPart = QClock::now();
      ParallelFor(work.size(), 2, [&](size_t w) {
         const Item& it = batch[work[w]];
         if (it.structure == STRUCTURE_NPC) GenerateNpcDyes(*it.b, c, A, it.block);
         else if (it.structure == STRUCTURE_LAMIN) GenerateLaminDyes(*it.b, c, A, it.block);
         else GenerateDyes(*it.b, c, A.mts[it.mt].pts, *A.frames[it.mt], it.mt, it.block);
      });
      if (!work.empty()) {
         qt.generate += QSince(tPart);
         qt.forks++;
      }
      for (size_t k : work) dyeCount_ += batch[k].b->dyes.size();
      qt.blocks += (long)batch.size();
      if (prep) {
         work.clear();
         for (size_t k = 0; k < batch.size(); k++)
            if (needs(*batch[k].b)) work.push_back(k);
         tPart = QClock::now();
         ParallelFor(work.size(), 2, [&](size_t w) { prep(*batch[work[w]].b); });
         if (!work.empty()) {
            qt.prep += QSince(tPart);
            qt.forks++;
            qt.prepped += (long)work.size();
         }
      }
      tPart = QClock::now();
      for (const Item& it : batch) {
         fn(*it.b);
         it.b->done = query_;
      }
      qt.take += QSince(tPart);
      if (memoOk)
         for (const Item& it : batch) walked.push_back(it.b);
      // ABI 21: past the hard cap, the blocks this query has finished with go (each block is walked once a query;
      // the earlier cells' blocks lie behind this one's in the LRU), down to the cap: a window of more dyes than fit
      // in memory (a wide strip of a large movie) is walked through, not held whole.
      if (dyeCount_ > dyeHardCap_)
         while (dyeCount_ > dyeCap_ && !dyeLru_.empty() &&
                (dyeLru_.back().second.used != query_ || dyeLru_.back().second.done == query_)) {
            hardEvicted = true;
            dyeCount_ -= dyeLru_.back().second.dyes.size();
            dyeIndex_.erase(dyeLru_.back().first);
            dyeLru_.pop_back();
            evictions_++;
         }
   }
   assetPrebuilt_.clear();
   // Evict least recently used blocks only now, and never one this query
   // used (they are the most recent ones): evicting while the query runs
   // could drop blocks it has not reached yet and regenerate them, and a
   // window holding more dyes than the cap would do so on every query.
   while (dyeCount_ > dyeCap_ && !dyeLru_.empty() && dyeLru_.back().second.used != query_) {
      dyeCount_ -= dyeLru_.back().second.dyes.size();
      dyeIndex_.erase(dyeLru_.back().first);
      dyeLru_.pop_back();
      evictions_++;
   }
   qt.cellsBuilt = stats_.cellsBuilt - built0;
   if (memoOk && !hardEvicted && !stopped_) {
      WalkMemo& m = walkMemo_[walkMemoNext_++ % walkMemo_.size()];
      m.x0 = x0; m.y0 = y0; m.x1 = x1; m.y1 = y1; m.zMin = zMin; m.zMax = zMax;
      m.evictions = evictions_;
      m.labelVersion = labelVersion_;
      m.blocks.swap(walked);
      m.valid = true;
   }
}

template <class Fn>
void World::ForEachOrigamiBlock(double x0, double y0, double x1, double y1, const BlockPrep& prep, const BlockNeeds& needs,
                                Fn fn)
{
   // As the cell walk: the blocks in order (JS forEachDyeBlock: moleculesInRect), the new ones generated and the
   // prep work done in parallel (each item touches only its block), then fn serially.
   std::vector<OrigamiMolecule> mols;
   origami_->MoleculesInRect(x0, y0, x1, y1, mols);
   std::vector<DyeBlock*> batch;
   batch.reserve(mols.size());
   for (const OrigamiMolecule& m : mols) {
      if (PastDeadline()) break;
      const BlockKey key = { m.tx, m.ty, STRUCTURE_ORIGAMI, m.i, 0 };
      auto it = dyeIndex_.find(key);
      if (it != dyeIndex_.end()) {
         stats_.dyeBlockHits++;
         if (it->second != dyeLru_.begin()) dyeLru_.splice(dyeLru_.begin(), dyeLru_, it->second);
         dyeLru_.front().second.used = query_;
         batch.push_back(&dyeLru_.front().second);
         continue;
      }
      DyeBlock blk;
      blk.used = query_;
      stats_.dyeBlocks++;
      dyeLru_.emplace_front(key, std::move(blk));
      dyeIndex_[key] = dyeLru_.begin();
      batch.push_back(&dyeLru_.front().second);
   }
   std::vector<size_t> work;
   for (size_t k = 0; k < batch.size(); k++)
      if (!batch[k]->generated) work.push_back(k);
   QueryTimes& qt = LastQueryTimes();
   QClock::time_point tPart = QClock::now();
   ParallelFor(work.size(), 8, [&](size_t w) { GenerateOrigamiDyes(*batch[work[w]], mols[work[w]]); });
   qt.generate += QSince(tPart);
   for (size_t k : work) dyeCount_ += batch[k]->dyes.size();
   qt.blocks = (long)batch.size();
   if (prep) {
      work.clear();
      for (size_t k = 0; k < batch.size(); k++)
         if (needs(*batch[k])) work.push_back(k);
      tPart = QClock::now();
      ParallelFor(work.size(), 2, [&](size_t w) { prep(*batch[work[w]]); });
      qt.prep += QSince(tPart);
      qt.prepped = (long)work.size();
      qt.forks++;
   }
   tPart = QClock::now();
   for (DyeBlock* b : batch) fn(*b);
   qt.take += QSince(tPart);
   while (dyeCount_ > dyeCap_ && !dyeLru_.empty() && dyeLru_.back().second.used != query_) {
      dyeCount_ -= dyeLru_.back().second.dyes.size();
      dyeIndex_.erase(dyeLru_.back().first);
      dyeLru_.pop_back();
      evictions_++;
   }
}

void World::GenerateOrigamiDyes(DyeBlock& blk, const OrigamiMolecule& m) const
{
   const Labelling& label = labels_[STRUCTURE_ORIGAMI];
   std::vector<OrigamiSite> sites;
   OrigamiMoleculeSites(origami_->Design(), origami_->P(), m, origami_->Shape(m), label.density,
                        label.fluorescentFraction, sites);
   blk.dyes.clear();
   blk.dyes.reserve(sites.size());
   blk.cx = m.tx; blk.cy = m.ty; blk.mtIndex = m.i;
   blk.h1 = m.h1;
   blk.structure = STRUCTURE_ORIGAMI;
   blk.zLo = INFINITY; blk.zHi = -INFINITY;
   for (const OrigamiSite& d : sites) {
      const PackedDye q = blk.dyes.push_back({ d.x, d.y, d.z, d.id, ((uint32_t)d.k << 24) | ((uint32_t)d.n & 0xFFFFFFu) });
      blk.zLo = std::min(blk.zLo, q.z);
      blk.zHi = std::max(blk.zHi, q.z);
   }
   blk.phase = Pcg4d((uint32_t)m.tx, (uint32_t)m.ty, (uint32_t)m.i, ORIGAMI_SALT).a;
   blk.generated = true;
}

// The test specimen's sites: one block per TT_TILE_UM tile (key {tx, ty, STRUCTURE_TT, 0, 0}), its sites
// TestTarget::Sites at ttSiteSpacingNm, each a dye with chance label density x fluorescent fraction (its id's draw).
namespace {
constexpr double TT_TILE_UM = 2.0;
constexpr uint32_t TT_SALT = 0x54545354u;   // 'TTST'
}

template <class Fn>
void World::ForEachTtBlock(double x0, double y0, double x1, double y1, const BlockPrep& prep, const BlockNeeds& needs,
                           Fn fn)
{
   const Labelling& label = labels_[STRUCTURE_TT];
   if (!(label.density > 0) || !(label.fluorescentFraction > 0)) return;
   const int32_t tx0 = (int32_t)std::floor(x0 / TT_TILE_UM), tx1 = (int32_t)std::floor(x1 / TT_TILE_UM);
   const int32_t ty0 = (int32_t)std::floor(y0 / TT_TILE_UM), ty1 = (int32_t)std::floor(y1 / TT_TILE_UM);
   std::vector<DyeBlock*> batch;
   std::vector<std::pair<int32_t, int32_t>> tiles;
   for (int32_t ty = ty0; ty <= ty1; ty++)
      for (int32_t tx = tx0; tx <= tx1; tx++) {
         if (PastDeadline()) break;
         const BlockKey key = { tx, ty, STRUCTURE_TT, 0, 0 };
         auto it = dyeIndex_.find(key);
         if (it != dyeIndex_.end()) {
            stats_.dyeBlockHits++;
            if (it->second != dyeLru_.begin()) dyeLru_.splice(dyeLru_.begin(), dyeLru_, it->second);
            dyeLru_.front().second.used = query_;
            batch.push_back(&dyeLru_.front().second);
            tiles.push_back({ tx, ty });
            continue;
         }
         DyeBlock blk;
         blk.used = query_;
         stats_.dyeBlocks++;
         dyeLru_.emplace_front(key, std::move(blk));
         dyeIndex_[key] = dyeLru_.begin();
         batch.push_back(&dyeLru_.front().second);
         tiles.push_back({ tx, ty });
      }
   std::vector<size_t> work;
   for (size_t k = 0; k < batch.size(); k++)
      if (!batch[k]->generated) work.push_back(k);
   QueryTimes& qt = LastQueryTimes();
   QClock::time_point tPart = QClock::now();
   ParallelFor(work.size(), 2, [&](size_t w) { GenerateTtDyes(*batch[work[w]], tiles[work[w]].first, tiles[work[w]].second); });
   qt.generate += QSince(tPart);
   for (size_t k : work) dyeCount_ += batch[k]->dyes.size();
   qt.blocks = (long)batch.size();
   if (prep) {
      work.clear();
      for (size_t k = 0; k < batch.size(); k++)
         if (needs(*batch[k])) work.push_back(k);
      tPart = QClock::now();
      ParallelFor(work.size(), 2, [&](size_t w) { prep(*batch[work[w]]); });
      qt.prep += QSince(tPart);
      qt.prepped = (long)work.size();
      qt.forks++;
   }
   tPart = QClock::now();
   for (DyeBlock* b : batch) fn(*b);
   qt.take += QSince(tPart);
   while (dyeCount_ > dyeCap_ && !dyeLru_.empty() && dyeLru_.back().second.used != query_) {
      dyeCount_ -= dyeLru_.back().second.dyes.size();
      dyeIndex_.erase(dyeLru_.back().first);
      dyeLru_.pop_back();
      evictions_++;
   }
}

void World::GenerateTtDyes(DyeBlock& blk, int32_t tx, int32_t ty) const
{
   const Labelling& label = labels_[STRUCTURE_TT];
   const double keep = std::min(1.0, std::max(0.0, label.density)) *
                       std::min(1.0, std::max(0.0, label.fluorescentFraction));
   std::vector<double> xyz;
   std::vector<uint32_t> ids;
   tt_->Sites(tx * TT_TILE_UM, ty * TT_TILE_UM, (tx + 1) * TT_TILE_UM, (ty + 1) * TT_TILE_UM,
              std::max(0.001, p_.ttSiteSpacingNm / 1000.0), xyz, ids);
   blk.dyes.clear();
   blk.cx = tx; blk.cy = ty; blk.mtIndex = 0;
   blk.h1 = Pcg4d(seed_ ^ TT_SALT, (uint32_t)tx, (uint32_t)ty, 0).a;
   blk.structure = STRUCTURE_TT;
   blk.zLo = INFINITY; blk.zHi = -INFINITY;
   for (size_t i = 0; i < ids.size(); i++) {
      // The label draw: keyed by the site (its id) and the world's seed.
      const uint32_t id = Pcg4d(seed_ ^ TT_SALT, ids[i], (uint32_t)tx, (uint32_t)ty).a;
      if (keep < 1 && Pcg4d(seed_ ^ TT_SALT, ids[i], (uint32_t)tx, (uint32_t)ty).b / 4294967296.0 >= keep) continue;
      const PackedDye q = blk.dyes.push_back({ xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2], id, (uint32_t)(i & 0xFFFFFFu) });
      blk.zLo = std::min(blk.zLo, q.z);
      blk.zHi = std::max(blk.zHi, q.z);
   }
   blk.phase = blk.h1;
   blk.generated = true;
}

bool World::PastDeadline()
{
   if (!deadline_) return false;
   if (!stopped_ && std::chrono::steady_clock::now() >= *deadline_) stopped_ = true;
   return stopped_;
}

World::DyeBlock& World::FindDyeBlock(const Cell& c, int structure, int element, int block)
{
   const BlockKey key = { c.cx, c.cy, structure, element, block };
   auto it = dyeIndex_.find(key);
   if (it != dyeIndex_.end()) {
      stats_.dyeBlockHits++;
      if (it->second != dyeLru_.begin()) dyeLru_.splice(dyeLru_.begin(), dyeLru_, it->second);
      dyeLru_.front().second.used = query_;
      return dyeLru_.front().second;
   }
   // Filled in by GenerateDyes before anything reads it (ForEachDyeBlock),
   // counted in dyeCount_ then; evicted only at the end of a query.
   DyeBlock blk;
   blk.used = query_;
   stats_.dyeBlocks++;
   dyeLru_.emplace_front(key, std::move(blk));
   dyeIndex_[key] = dyeLru_.begin();
   return dyeLru_.front().second;
}

void World::GenerateDyes(DyeBlock& blk, const Cell& c, const std::vector<Pt3>& pts, const MtFrames& fr, int mtIndex,
                         int block) const
{
   const Labelling& label = labels_[STRUCTURE_MT];
   std::vector<Dye> dyes;
   // ~1625 lattice sites per block; the fluorescent fraction of them.
   dyes.reserve((size_t)(1625 * std::min(1.0, std::max(0.0, label.density)) *
                         std::min(1.0, std::max(0.0, label.fluorescentFraction))) + 16);
   DyesInBlock(seed_, c.cx, c.cy, mtIndex, pts, fr, block, label.density, label.fluorescentFraction, dyes, label.linkage);
   blk.dyes.clear();
   blk.dyes.reserve(dyes.size());
   blk.cx = c.cx; blk.cy = c.cy; blk.mtIndex = mtIndex;
   blk.h1 = DyeH1(seed_, c.cx, c.cy, mtIndex);
   blk.structure = STRUCTURE_MT;
   blk.zLo = INFINITY; blk.zHi = -INFINITY;
   // LocalToWorld's cos/sin of packRot once per block, not per dye (its branch kept).
   const double rot = c.packRot;
   const bool rotated = !(rot == 0 || std::isnan(rot));
   const double cr = rotated ? jsm::cos(rot) : 1, sr = rotated ? jsm::sin(rot) : 0;
   for (const Dye& d : dyes) {
      double wx, wy;
      if (!rotated) { wx = c.x + d.pos.x; wy = c.y + d.pos.y; }
      else { wx = c.x + d.pos.x * cr - d.pos.y * sr; wy = c.y + d.pos.x * sr + d.pos.y * cr; }
      const PackedDye q =
         blk.dyes.push_back({ wx, wy, d.pos.z, d.id, ((uint32_t)d.k << 24) | ((uint32_t)d.n & 0xFFFFFFu) });
      blk.zLo = std::min(blk.zLo, q.z);
      blk.zHi = std::max(blk.zHi, q.z);
   }
   blk.phase = Pcg4d((uint32_t)c.cx, (uint32_t)c.cy, (uint32_t)mtIndex, (uint32_t)block).a;
   blk.generated = true;
}

void World::GenerateNpcDyes(DyeBlock& blk, const Cell& c, const CellAssets& A, int block) const
{
   const Labelling& label = labels_[STRUCTURE_NPC];
   std::vector<NpcDye> dyes;
   NpcDyesInBlock(seed_, c.cx, c.cy, A.npcs, A.npcBlocks[(size_t)block].ids, A.npcSites, label.density,
                  label.fluorescentFraction, dyes, label.linkage);
   blk.dyes.clear();
   blk.dyes.reserve(dyes.size());
   blk.cx = c.cx; blk.cy = c.cy; blk.mtIndex = -1;
   blk.h1 = NpcH1(seed_, c.cx, c.cy);
   blk.structure = STRUCTURE_NPC;
   blk.zLo = INFINITY; blk.zHi = -INFINITY;
   // As GenerateDyes: LocalToWorld's cos/sin of packRot once per block (its branch kept).
   const double rot = c.packRot;
   const bool rotated = !(rot == 0 || std::isnan(rot));
   const double cr = rotated ? jsm::cos(rot) : 1, sr = rotated ? jsm::sin(rot) : 0;
   for (const NpcDye& d : dyes) {
      double wx, wy;
      if (!rotated) { wx = c.x + d.pos.x; wy = c.y + d.pos.y; }
      else { wx = c.x + d.pos.x * cr - d.pos.y * sr; wy = c.y + d.pos.x * sr + d.pos.y * cr; }
      const PackedDye q =
         blk.dyes.push_back({ wx, wy, d.pos.z, d.id, ((uint32_t)d.k << 24) | ((uint32_t)d.n & 0xFFFFFFu) });
      blk.zLo = std::min(blk.zLo, q.z);
      blk.zHi = std::max(blk.zHi, q.z);
   }
   blk.phase = Pcg4d((uint32_t)c.cx, (uint32_t)c.cy, 0x80000000u | (uint32_t)block, NPC_DYE_SALT).a;
   blk.generated = true;
}

void World::GenerateLaminDyes(DyeBlock& blk, const Cell& c, const CellAssets& A, int block) const
{
   const Labelling& label = labels_[STRUCTURE_LAMIN];
   std::vector<NpcDye> dyes;
   LaminDyesInBlock(seed_, c.cx, c.cy, A.lamin, A.laminBlocks[(size_t)block].ids, label.density, label.fluorescentFraction,
                    dyes, label.linkage);
   blk.dyes.clear();
   blk.dyes.reserve(dyes.size());
   blk.cx = c.cx; blk.cy = c.cy; blk.mtIndex = -1;
   blk.h1 = LaminH1(seed_, c.cx, c.cy);
   blk.structure = STRUCTURE_LAMIN;
   blk.zLo = INFINITY; blk.zHi = -INFINITY;
   const double rot = c.packRot;
   const bool rotated = !(rot == 0 || std::isnan(rot));
   const double cr = rotated ? jsm::cos(rot) : 1, sr = rotated ? jsm::sin(rot) : 0;
   for (const NpcDye& d : dyes) {
      double wx, wy;
      if (!rotated) { wx = c.x + d.pos.x; wy = c.y + d.pos.y; }
      else { wx = c.x + d.pos.x * cr - d.pos.y * sr; wy = c.y + d.pos.x * sr + d.pos.y * cr; }
      const PackedDye q =
         blk.dyes.push_back({ wx, wy, d.pos.z, d.id, ((uint32_t)d.k << 24) | ((uint32_t)d.n & 0xFFFFFFu) });
      blk.zLo = std::min(blk.zLo, q.z);
      blk.zHi = std::max(blk.zHi, q.z);
   }
   blk.phase = Pcg4d((uint32_t)c.cx, (uint32_t)c.cy, 0x80000000u | (uint32_t)block, LAMIN_DYE_SALT).a;
   blk.generated = true;
}

bool World::CellNpcs(int32_t cx, int32_t cy, std::vector<Npc>& out)
{
   PoolScope scope(pool_);
   Cell c;
   if (!FindCell(cx, cy, c)) return false;
   CellAssets& A = Assets(c, false);
   EnsureNpcs(seed_, A, p_);
   out = A.npcs;
   return true;
}

bool World::CellLamin(int32_t cx, int32_t cy, std::vector<LaminPoint>& out)
{
   PoolScope scope(pool_);
   Cell c;
   if (!FindCell(cx, cy, c)) return false;
   CellAssets& A = Assets(c, false);
   EnsureLamin(seed_, A, p_);
   out = A.lamin;
   return true;
}

bool World::FindCell(int32_t cx, int32_t cy, Cell& out)
{
   if (NoCells()) return false;
   PoolScope scope(pool_);
   for (const Cell& c : PackedBlock(FloorDiv(cx, PACK_BLOCK_CHUNKS), FloorDiv(cy, PACK_BLOCK_CHUNKS)))
      if (c.cx == cx && c.cy == cy) { out = c; return true; }
   return false;
}

const std::vector<Cell>& World::BlockCells(int32_t bx, int32_t by)
{
   static const std::vector<Cell> none;
   if (NoCells()) return none;
   PoolScope scope(pool_);
   return PackedBlock(bx, by);
}

bool World::SetPackedBlock(int32_t bx, int32_t by, const double* rows, int32_t n, int stride, bool& skipped)
{
   skipped = false;
   if (NoCells()) return false;
   const auto key = std::make_pair(bx, by);
   if (blocks_.count(key)) { skipped = true; return true; }
   std::vector<Cell> cells;
   if (!CellsFromRows(bx, by, rows, n, stride, cells)) return false;
   if (blocks_.size() >= BLOCK_CACHE_MAX) blocks_.clear();
   if (store_) store_->Put(bx, by, StoreRows(cells));
   blocks_.emplace(key, std::move(cells));
   stats_.blocksInjected++;
   return true;
}

bool World::CellsFromRows(int32_t bx, int32_t by, const double* rows, int32_t n, int stride, std::vector<Cell>& cells) const
{
   if (n < 0 || stride < 5 || (n > 0 && !rows)) return false;
   // Relax moves x, y, packRot and Prune drops cells: everything else of a
   // packed cell is RawCandidate's, recomputed here from the address.
   cells.clear();
   cells.reserve((size_t)n);
   int32_t prevCx = 0, prevCy = 0;
   for (int32_t i = 0; i < n; i++) {
      const double* r = rows + (size_t)i * stride;
      const double dcx = r[0], dcy = r[1];
      if (!(std::fabs(dcx) < 1e9) || !(std::fabs(dcy) < 1e9) || dcx != std::floor(dcx) || dcy != std::floor(dcy)) return false;
      const int32_t cx = (int32_t)dcx, cy = (int32_t)dcy;
      if (FloorDiv(cx, PACK_BLOCK_CHUNKS) != bx || FloorDiv(cy, PACK_BLOCK_CHUNKS) != by) return false;
      if (i > 0 && !(cx > prevCx || (cx == prevCx && cy > prevCy))) return false;
      if (!std::isfinite(r[2]) || !std::isfinite(r[3]) || !std::isfinite(r[4])) return false;
      prevCx = cx; prevCy = cy;
      Cell c = RawCandidate(seed_, cx, cy, p_);
      if (!c.present) return false;
      c.x = r[2]; c.y = r[3]; c.packRot = r[4];
      cells.push_back(c);
   }
   return true;
}

template <class Fn>
void World::ForEachDye(double x0, double y0, double x1, double y1, double zMin, double zMax, Fn fn)
{
   ForEachDyeBlock(x0, y0, x1, y1, zMin, zMax, nullptr, nullptr, [&](DyeBlock& b) {
      if (b.dyes.empty() || b.zHi < zMin || b.zLo >= zMax) return;
      for (const PackedDye& d : b.dyes)
         if (d.z >= zMin && d.z < zMax && d.x >= x0 && d.x < x1 && d.y >= y0 && d.y < y1) fn(b, d);
   });
}

void World::WalkDyeBlocks(double x0, double y0, double x1, double y1, double zMin, double zMax, const BlockPrep& prep,
                          const BlockNeeds& needs, const std::function<void(DyeBlock&)>& fn)
{
   ForEachDyeBlock(x0, y0, x1, y1, zMin, zMax, prep, needs, [&](DyeBlock& b) { fn(b); });
}

void World::ForEachCachedBlock(const std::function<void(DyeBlock&)>& f)
{
   for (auto& e : dyeLru_) f(e.second);
}

bool World::SetLabelling(int structure, const Labelling& l, bool* dyesChanged)
{
   if (structure < 0 || structure >= STRUCTURE_COUNT || ValidateLabelling(l)) return false;
   Labelling nl = l;
   nl.linkage = NormLinkage(nl.hasLinkage ? nl.linkage : LegacyLinkage(structure));
   nl.hasLinkage = true;
   Labelling& cur = labels_[(size_t)structure];
   const bool dyesChange = l.density != cur.density || l.fluorescentFraction != cur.fluorescentFraction ||
                           nl.linkage != cur.linkage;
   cur = nl;
   labelVersion_++;
   for (WalkMemo& m : walkMemo_) m = WalkMemo();   // (their blocks may go; the label version is in their key too)
   if (dyesChange) {
      dyeLru_.clear();
      dyeIndex_.clear();
      dyeCount_ = 0;
   }
   if (dyesChanged) *dyesChanged = dyesChange;
   return true;
}

void World::SitesInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                          std::vector<WorldDye>& out)
{
   PoolScope scope(pool_);
   ForEachDye(x0, y0, x1, y1, zMin, zMax, [&](const DyeBlock& b, const PackedDye& d) { out.push_back(DyeAt(b, d)); });
}

bool World::MtDyeAtOf(CellAssets& A, const WorldDye& d, MtDyeAt& m)
{
   if (d.mtIndex < 0 || (size_t)d.mtIndex >= A.mts.size()) return false;
   m.fr = &A.Frames((size_t)d.mtIndex);
   if (m.fr->T.empty()) return false;   // no segment (MtSegmentAt needs one)
   m.S = (MtProtofilamentOffsetNm(d.k) + d.n * MT_DIMER_NM) * 1e-3;
   m.theta = MtProtofilamentTheta(MtSeamPhase(seed_, d.cx, d.cy, d.mtIndex), d.k);
   m.seg = MtSegmentAt(*m.fr, m.S);
   return true;
}

bool World::DyeOrientationIn(CellAssets& A, const WorldDye& d, const MtDyeAt* mt, Pt3& dir)
{
   const Labelling& label = labels_[(size_t)d.structure];
   if (d.structure == STRUCTURE_NPC) {
      // Fixed: from the pore axis (its outward normal), azimuth from the corner's direction in the ring plane.
      const Orientation& o = label.orientation;
      if (DyeOrientationRandom(NpcH1(seed_, d.cx, d.cy), d.k, d.n, o, dir)) return true;
      EnsureNpcs(seed_, A, p_);
      const std::vector<Npc>& pores = A.npcs;
      if (pores.empty() || d.k < 0 || d.k >= NPC_SITES) return false;
      size_t lo = 0, hi = pores.size() - 1;
      while (lo < hi) {
         const size_t m = (lo + hi) / 2;
         if (pores[m].cand < d.n) lo = m + 1; else hi = m;
      }
      const Npc& q = pores[lo];
      if (q.cand != d.n) return false;
      const double th = ((d.k & 31) >> 2) * jsm::PI / 4, ct = jsm::cos(th), st = jsm::sin(th);
      const Pt3 r = { ct * q.e1.x + st * q.e2.x, ct * q.e1.y + st * q.e2.y, ct * q.e1.z + st * q.e2.z };
      dir = DyeOrientationFixed(o, q.n, r);
      return true;
   }
   if (d.structure == STRUCTURE_LAMIN) {
      // Fixed: from the envelope's outward normal at the point, azimuth from its Duff basis's f1 (JS duffBasis).
      const Orientation& o = label.orientation;
      if (DyeOrientationRandom(LaminH1(seed_, d.cx, d.cy), d.k, d.n, o, dir)) return true;
      EnsureLamin(seed_, A, p_);
      const std::vector<LaminPoint>& pts = A.lamin;
      if (pts.empty() || d.k != 0) return false;
      size_t lo = 0, hi = pts.size() - 1;
      while (lo < hi) {
         const size_t m = (lo + hi) / 2;
         if (pts[m].cand < d.n) lo = m + 1; else hi = m;
      }
      const LaminPoint& q = pts[lo];
      if (q.cand != d.n) return false;
      const double nx = q.n.x, ny = q.n.y, nz = q.n.z;
      const double sg = nz >= 0 ? 1 : -1;
      const double a = -1 / (sg + nz), b = nx * ny * a;
      const Pt3 f1 = { 1 + sg * nx * nx * a, sg * b, -sg * nx };
      dir = DyeOrientationFixed(o, q.n, f1);
      return true;
   }
   if (!mt) return false;
   return DyeOrientation(DyeH1(seed_, d.cx, d.cy, d.mtIndex), d.k, d.n, label, *mt->fr, mt->seg, mt->theta, dir);
}

bool World::DyeSiteIn(CellAssets& A, const WorldDye& d, const MtDyeAt* mt, Pt3& site)
{
   if (d.structure == STRUCTURE_NPC) {
      // NpcDyesInBlock's attachment point (attachNm 0: the site is the base).
      EnsureNpcs(seed_, A, p_);
      const std::vector<Npc>& pores = A.npcs;
      if (pores.empty() || d.k < 0 || d.k >= NPC_SITES) return false;
      size_t lo = 0, hi = pores.size() - 1;
      while (lo < hi) {
         const size_t m = (lo + hi) / 2;
         if (pores[m].cand < d.n) lo = m + 1; else hi = m;
      }
      const Npc& q = pores[lo];
      if (q.cand != d.n) return false;
      const double* s = A.npcSites;
      const double sa = s[3 * d.k] * 1e-3, sb = s[3 * d.k + 1] * 1e-3, sc = s[3 * d.k + 2] * 1e-3;
      site = { q.c.x + sa * q.e1.x + sb * q.e2.x + sc * q.n.x, q.c.y + sa * q.e1.y + sb * q.e2.y + sc * q.n.y,
               q.c.z + sa * q.e1.z + sb * q.e2.z + sc * q.n.z };
      return true;
   }
   if (d.structure == STRUCTURE_LAMIN) {
      EnsureLamin(seed_, A, p_);
      const std::vector<LaminPoint>& pts = A.lamin;
      if (pts.empty() || d.k != 0) return false;
      size_t lo = 0, hi = pts.size() - 1;
      while (lo < hi) {
         const size_t m = (lo + hi) / 2;
         if (pts[m].cand < d.n) lo = m + 1; else hi = m;
      }
      if (pts[lo].cand != d.n) return false;
      site = pts[lo].c;
      return true;
   }
   // DyesInBlock's site: the axis point at arc S, out by the radius along the protofilament's direction.
   if (!mt) return false;
   const std::vector<Pt3>& pts = A.mts[(size_t)d.mtIndex].pts;
   if (pts.size() < 2) return false;
   const MtFrames& fr = *mt->fr;
   const double S = mt->S;
   const double ct = jsm::cos(mt->theta), st = jsm::sin(mt->theta);
   const size_t seg = mt->seg;
   const Pt3& ft = fr.T[seg]; const Pt3& fu = fr.U[seg]; const Pt3& fv = fr.V[seg];
   const double f = S - fr.cum[seg];
   const double R = MT_RADIUS_NM * 1e-3;
   const Pt3 a = { ct * fu.x + st * fv.x, ct * fu.y + st * fv.y, ct * fu.z + st * fv.z };
   site = { pts[seg].x + ft.x * f + a.x * R, pts[seg].y + ft.y * f + a.y * R, pts[seg].z + ft.z * f + a.z * R };
   return true;
}

bool World::DyeOrientationOf(const WorldDye& d, Pt3& dir)
{
   PoolScope scope(pool_);
   const Labelling& label = labels_[(size_t)d.structure];
   if (label.orientation.mode == OrientationMode::Free) return false;
   // Docking strands: no orientation model (Free only; the JS refuses the others).
   if (d.structure != STRUCTURE_MT && d.structure != STRUCTURE_NPC && d.structure != STRUCTURE_LAMIN) return false;
   Cell c;
   if (!FindCell(d.cx, d.cy, c)) return false;
   CellAssets& A = Assets(c);
   MtDyeAt m;
   const bool isMt = d.structure == STRUCTURE_MT && MtDyeAtOf(A, d, m);
   return DyeOrientationIn(A, d, isMt ? &m : nullptr, dir);
}

bool World::DyeSiteOf(const WorldDye& d, Pt3& site)
{
   PoolScope scope(pool_);
   if (d.structure != STRUCTURE_MT && d.structure != STRUCTURE_NPC && d.structure != STRUCTURE_LAMIN) return false;
   Cell c;
   if (!FindCell(d.cx, d.cy, c)) return false;
   CellAssets& A = Assets(c);
   MtDyeAt m;
   const bool isMt = d.structure == STRUCTURE_MT && MtDyeAtOf(A, d, m);
   return DyeSiteIn(A, d, isMt ? &m : nullptr, site);
}

void World::DyeDetailsInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                               std::vector<DyeDetail>& out, const std::vector<uint32_t>* only)
{
   PoolScope scope(pool_);
   // only as an open-addressing table (every dye of the window is tested against it): slot = id + 1, 0 empty
   std::vector<uint64_t> table;
   uint32_t bits = 0;
   if (only) {
      while (bits < 31 && (size_t(1) << bits) < 2 * only->size() + 2) bits++;
      table.assign(size_t(1) << bits, 0);
      const size_t mask = table.size() - 1;
      for (uint32_t id : *only)
         for (size_t h = (size_t)((id * 0x9E3779B97F4A7C15ull) >> (64 - bits)); ; h = (h + 1) & mask) {
            if (table[h] == (uint64_t)id + 1) break;
            if (table[h] == 0) { table[h] = (uint64_t)id + 1; break; }
         }
   }
   const auto wanted = [&](uint32_t id) {
      const size_t mask = table.size() - 1;
      for (size_t h = (size_t)((id * 0x9E3779B97F4A7C15ull) >> (64 - bits)); ; h = (h + 1) & mask) {
         if (table[h] == (uint64_t)id + 1) return true;
         if (table[h] == 0) return false;
      }
   };
   std::vector<WorldDye> dyes;
   ForEachDye(x0, y0, x1, y1, zMin, zMax, [&](const DyeBlock& b, const PackedDye& d) {
      if (!only || wanted(d.id)) dyes.push_back(DyeAt(b, d));
   });
   out.reserve(out.size() + dyes.size());
   // Dyes come block by block, so a run of them shares a cell: its packing, rotation and assets are looked up once
   // per run (DyeSiteOf / DyeOrientationOf per dye, the same arithmetic).
   bool haveCell = false, cellFound = false;
   int32_t ccx = 0, ccy = 0;
   double cxw = 0, cyw = 0, cr = 1, sr = 0;
   CellAssets* A = nullptr;
   for (const WorldDye& d : dyes) {
      DyeDetail r;
      r.dye = d;
      r.site = { d.x, d.y, d.z };
      r.dir = { 0, 0, 0 };
      r.hasSite = r.hasDir = false;
      if (d.structure == STRUCTURE_ORIGAMI) {
         r.hasSite = true;   // the docking strand is the site
         out.push_back(r);
         continue;
      }
      if (!haveCell || d.cx != ccx || d.cy != ccy) {
         haveCell = true;
         ccx = d.cx;
         ccy = d.cy;
         Cell c;
         cellFound = FindCell(d.cx, d.cy, c);
         A = nullptr;
         if (cellFound) {
            const double rot = c.packRot;
            const bool rotated = !(rot == 0 || std::isnan(rot));
            cr = rotated ? jsm::cos(rot) : 1;
            sr = rotated ? jsm::sin(rot) : 0;
            cxw = c.x;
            cyw = c.y;
            A = &Assets(c);
         }
      }
      if (cellFound && (d.structure == STRUCTURE_MT || d.structure == STRUCTURE_NPC || d.structure == STRUCTURE_LAMIN)) {
         MtDyeAt m;
         const bool isMt = d.structure == STRUCTURE_MT && MtDyeAtOf(*A, d, m);
         Pt3 s, v;
         if (DyeSiteIn(*A, d, isMt ? &m : nullptr, s)) {
            r.site = { cxw + s.x * cr - s.y * sr, cyw + s.x * sr + s.y * cr, s.z };
            r.hasSite = true;
         }
         if (labels_[(size_t)d.structure].orientation.mode != OrientationMode::Free &&
             DyeOrientationIn(*A, d, isMt ? &m : nullptr, v)) {
            r.dir = { v.x * cr - v.y * sr, v.x * sr + v.y * cr, v.z };
            r.hasDir = true;
         }
      }
      out.push_back(r);
   }
}

long World::DensityInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                            int nx, int ny, float* out)
{
   // The nz = 1, every-structure case of Density3dInWindow: the same dyes
   // (SitesInWindow's filter), the same bins, integer counts in any order --
   // without materialising the site list.
   return Density3dInWindow(x0, y0, x1, y1, zMin, zMax, nx, ny, 1, (1u << STRUCTURE_COUNT) - 1, out);
}

long World::Density3dInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                              int nx, int ny, int nz, unsigned structureMask, float* out)
{
   PoolScope scope(pool_);
   std::fill(out, out + (size_t)nx * ny * nz, 0.0f);
   if (!structureMask) return 0;
   long chrome = 0;
   if (structureMask & DENSITY_TT_CHROME) {
      structureMask &= ~DENSITY_TT_CHROME;
      if (tt_)
         chrome = (long)std::llround(tt_->Coverage(x0, y0, x1, y1, zMin, zMax, nx, ny, nz, TT_COVER_FLUOR, out));
      if (!structureMask) return chrome;
   }
   // Same binning as DensityInWindow, so nz = 1 reproduces it.
   const double sx = nx / (x1 - x0), sy = ny / (y1 - y0);
   const double sz = nz > 1 ? nz / (zMax - zMin) : 0.0;
   long total = 0;
   // (Blocks of a structure outside the mask skipped whole: the same dyes counted.)
   ForEachDyeBlock(x0, y0, x1, y1, zMin, zMax, nullptr, nullptr, [&](DyeBlock& b) {
      if (b.dyes.empty() || b.zHi < zMin || b.zLo >= zMax || !((structureMask >> b.structure) & 1u)) return;
      for (const PackedDye& d : b.dyes) {
      if (!(d.z >= zMin && d.z < zMax && d.x >= x0 && d.x < x1 && d.y >= y0 && d.y < y1)) continue;
      const int ix = std::min(nx - 1, (int)std::floor((d.x - x0) * sx));
      const int iy = std::min(ny - 1, (int)std::floor((d.y - y0) * sy));
      const int iz = nz > 1 ? std::min(nz - 1, (int)std::floor((d.z - zMin) * sz)) : 0;
      out[((size_t)iz * ny + iy) * nx + ix] += 1;
      total++;
      }
   });
   return total + chrome;
}

namespace {
double Overlap(double a0, double a1, double b0, double b1)
{
   return std::max(0.0, std::min(a1, b1) - std::max(a0, b0));
}
} // namespace

double World::SurfaceHeightAt(double x, double y)
{
   if (NoCells()) return 0.0;
   std::vector<const Cell*> cells;
   CellsInRectPtr(x, y, x, y, cells);
   PrebuildAssets(cells);
   double h = 0.0;
   for (const Cell* cp : cells) {
      const Cell& c = *cp;
      CellAssets& A = Assets(c);
      const bool rotated = !(c.packRot == 0 || std::isnan(c.packRot));
      const double cr = rotated ? jsm::cos(c.packRot) : 1, sr = rotated ? jsm::sin(c.packRot) : 0;
      const double rIn = CellInnerRadiusBound(c);
      const double dx = x - c.x, dy = y - c.y, lx = dx * cr + dy * sr, ly = -dx * sr + dy * cr;
      const double rr = jsm::hypot(lx, ly);
      if (rr > c.rOuter || (rr > rIn && rr > CellRadiusAt(c, jsm::atan2(ly, lx)))) continue;
      const double hc = SampleCytoMeshHeight(c, A.geom.mesh, lx, ly);
      if (hc > h) h = hc;
   }
   return h;
}

long World::OpticalVolumeInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                                  int nx, int ny, int nz, int sub, float* out)
{
   PoolScope scope(pool_);
   const size_t plane = (size_t)nx * ny, chan = plane * nz;
   std::fill(out, out + chan * 3, 0.0f);
   std::vector<const Cell*> cells;
   CellsInRectPtr(x0, y0, x1, y1, cells);
   PrebuildAssets(cells);
   const double px = (x1 - x0) / nx, py = (y1 - y0) / ny, dz = (zMax - zMin) / nz;
   const double subW = 1.0 / ((double)sub * sub);
   const double mtArea = jsm::PI * (MT_RADIUS_NM / 1000) * (MT_RADIUS_NM / 1000);
   const double mtStep = 0.5 * std::min(px, std::min(py, dz));
   for (const Cell* cp : cells) {
      const Cell& c = *cp;
      CellAssets& A = Assets(c);
      const CytoMesh& mesh = A.geom.mesh;
      const bool rotated = !(c.packRot == 0 || std::isnan(c.packRot));
      const double cr = rotated ? jsm::cos(c.packRot) : 1, sr = rotated ? jsm::sin(c.packRot) : 0;
      const double rIn = CellInnerRadiusBound(c);
      const int ix0 = std::max(0, (int)std::floor((c.x - c.rOuter - x0) / px));
      const int ix1 = std::min(nx - 1, (int)std::floor((c.x + c.rOuter - x0) / px));
      const int iy0 = std::max(0, (int)std::floor((c.y - c.rOuter - y0) / py));
      const int iy1 = std::min(ny - 1, (int)std::floor((c.y + c.rOuter - y0) / py));
      if (ix0 <= ix1 && iy0 <= iy1) {
         // Rows in parallel: each writes only its own row of every plane.
         ParallelFor((size_t)(iy1 - iy0 + 1), 4, [&](size_t r) {
            const int iy = iy0 + (int)r;
            for (int ix = ix0; ix <= ix1; ix++) {
               for (int sv = 0; sv < sub; sv++)
                  for (int su = 0; su < sub; su++) {
                     const double dx = x0 + (ix + (su + 0.5) / sub) * px - c.x;
                     const double dy = y0 + (iy + (sv + 0.5) / sub) * py - c.y;
                     const double lx = dx * cr + dy * sr, ly = -dx * sr + dy * cr;
                     const double rr = jsm::hypot(lx, ly);
                     if (rr > c.rOuter || (rr > rIn && rr > CellRadiusAt(c, jsm::atan2(ly, lx)))) continue;
                     const double h = SampleCytoMeshHeight(c, mesh, lx, ly);
                     if (!(h > 0)) continue;
                     // Nucleus chord through this column (the shaped nucleus), clipped to the body.
                     double below = 0, above = 0, zn0 = 0, zn1 = 0;
                     if (NucleusColumnLocal(c, lx, ly, below, above) && (below > 0 || above > 0)) {
                        zn0 = std::max(0.0, c.nucZ - below);
                        zn1 = std::min(h, c.nucZ + above);
                        if (zn1 < zn0) zn0 = zn1 = 0;
                     }
                     const int k0 = std::max(0, (int)std::floor((0 - zMin) / dz));
                     const int k1 = std::min(nz - 1, (int)std::floor((h - zMin) / dz));
                     for (int k = k0; k <= k1; k++) {
                        const double zl = zMin + k * dz, zh = zl + dz;
                        const double nuc = Overlap(zl, zh, zn0, zn1);
                        const double body = Overlap(zl, zh, 0, h);
                        const size_t v = ((size_t)k * ny + iy) * nx + ix;
                        out[v] += (float)((body - nuc) / dz * subW);
                        out[chan + v] += (float)(nuc / dz * subW);
                     }
                  }
            }
         });
      }
      // Microtubules: their tube volume, deposited along the centrelines.
      const double voxVol = px * py * dz;
      for (const Microtubule& m : A.mts) {
         for (size_t i = 0; i + 1 < m.pts.size(); i++) {
            const Pt3& a = m.pts[i];
            const Pt3& b = m.pts[i + 1];
            const double len = jsm::hypot(b.x - a.x, b.y - a.y, b.z - a.z);
            if (!(len > 0)) continue;
            const int n = std::max(1, (int)std::ceil(len / mtStep));
            for (int j = 0; j < n; j++) {
               const double t = (j + 0.5) / n;
               const double lx = a.x + (b.x - a.x) * t, ly = a.y + (b.y - a.y) * t, z = a.z + (b.z - a.z) * t;
               const double wx = c.x + lx * cr - ly * sr, wy = c.y + lx * sr + ly * cr;
               if (!(wx >= x0 && wx < x1 && wy >= y0 && wy < y1 && z >= zMin && z < zMax)) continue;
               const int ix = std::min(nx - 1, (int)std::floor((wx - x0) / px));
               const int iy = std::min(ny - 1, (int)std::floor((wy - y0) / py));
               const int k = std::min(nz - 1, (int)std::floor((z - zMin) / dz));
               out[2 * chan + ((size_t)k * ny + iy) * nx + ix] += (float)(len / n * mtArea / voxVol);
            }
         }
      }
   }
   assetPrebuilt_.clear();
   return (long)cells.size();
}

void World::BlockBox(DyeBlock& b)
{
   if (b.box) return;
   double x0 = INFINITY, x1 = -INFINITY, y0 = INFINITY, y1 = -INFINITY;
   for (const PackedDye& d : b.dyes) {
      x0 = std::min(x0, d.x); x1 = std::max(x1, d.x);
      y0 = std::min(y0, d.y); y1 = std::max(y1, d.y);
   }
   b.bx0 = x0; b.bx1 = x1; b.by0 = y0; b.by1 = y1;
   b.box = true;
}

void World::MemoryOut(double* out, int n) const
{
   double v[7] = {};
   auto bytes = [](const auto& vec) { return (double)vec.capacity() * sizeof(vec[0]); };
   for (const auto& e : dyeLru_) {
      const DyeBlock& b = e.second;
      v[0] += 1;
      v[1] += (double)b.dyes.size();
      v[2] += (double)b.dyes.Bytes();
      if (b.side) b.side->AddMemory(v);
      // (the list node's two pointers, the index's node and bucket: ~4 pointers + the key again)
      v[6] += sizeof(std::pair<BlockKey, DyeBlock>) + sizeof(BlockKey) + 6 * sizeof(void*);
   }
   for (const WalkMemo& m : walkMemo_) v[6] += bytes(m.blocks);
   for (int i = 0; i < n && i < 7; i++) out[i] = v[i];
}

} // namespace isc::structure
