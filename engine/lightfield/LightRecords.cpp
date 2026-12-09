// SPDX-License-Identifier: BSD-3-Clause
// The light's records (LightRecords.h): footprints on a chapter's lattice, the sparse grids records merge into, the
// history's advance, and the doses read from it. (Was in LightHistory.cpp until 2026-12-09.)
#include "lightfield/LightRecords.h"

#include "base/Parallel.h"
#include "base/Timing.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <map>

namespace sim {

namespace {

constexpr double kH = kLightTileUm;

// Nodes of a chapter's lattice: node i at (i + 1/2) h.
double NodeAt(long i, double h) { return (static_cast<double>(i) + 0.5) * h; }
long NodeAtOrAbove(double v, double h) { return static_cast<long>(std::ceil(v / h - 0.5)); }
long NodeAtOrBelow(double v, double h) { return static_cast<long>(std::floor(v / h - 0.5)); }
long FloorDiv(long a, long b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }

// (The BFP light maps carry their own lateral shape: never the flat stop's nodes.)
bool FlatBeam(const Excitation& ex) { return ex.Spec().profile == ILLUM_FLAT && !ex.Mapped(); }
bool ShearedBeam(const Excitation& ex) { return !FlatBeam(ex) && ex.Tilted(); }
// A pose's axis in the chapter's coordinates: u = x - z tan theta_s, where the beam's axis at the pivot plane is
// ax - pivot tan theta_s.
double PoseU(const Excitation& ex, const LightPose& p) { return ShearedBeam(ex) ? p.ax - p.pivot * ex.TanS() : p.ax; }
// A Flat beam's nodes (its lattice is kLightTileUm): those within its field stop and one tile more (every point of
// the stop between four of them).
void StopNodes(const LightPose& p, long& i0, long& j0, long& i1, long& j1)
{
   i0 = static_cast<long>(std::ceil(p.x0 / kH - 1.5));
   i1 = static_cast<long>(std::floor(p.x1 / kH + 0.5));
   j0 = static_cast<long>(std::ceil(p.y0 / kH - 1.5));
   j1 = static_cast<long>(std::floor(p.y1 / kH + 0.5));
}
bool SamePose(const Excitation& ex, const LightPose& a, const LightPose& b)
{
   if (FlatBeam(ex))
   {
      long a0, b0, a1, b1, c0, d0, c1, d1;
      StopNodes(a, a0, b0, a1, b1);
      StopNodes(b, c0, d0, c1, d1);
      return a0 == c0 && b0 == d0 && a1 == c1 && b1 == d1;
   }
   return std::fabs(PoseU(ex, a) - PoseU(ex, b)) <= kLightPoseTolUm && std::fabs(a.ay - b.ay) <= kLightPoseTolUm;
}

// Bilinear in lerp form over nodes node(i, j) (core ClockGrid::At's arithmetic on the lattice of origin 1/2 h).
template <class Node>
double Bilinear(const Node& node, double u, double w, double h)
{
   const double fx = (u - 0.5 * h) / h, fy = (w - 0.5 * h) / h;
   const double ix = std::floor(fx), iy = std::floor(fy);
   const long i = static_cast<long>(ix), j = static_cast<long>(iy);
   const double tx = fx - ix, ty = fy - iy;
   const double v00 = node(i, j), v10 = node(i + 1, j), v01 = node(i, j + 1), v11 = node(i + 1, j + 1);
   const double a = v00 + (v10 - v00) * tx;
   const double b = v01 + (v11 - v01) * tx;
   return a + (b - a) * ty;
}

double FootprintAt(const LightHistory::Footprint& f, double u, double w, double h)
{
   return Bilinear(
      [&](long i, long j) {
         const long a = i - f.i0, b = j - f.j0;
         return a < 0 || a >= f.nx || b < 0 || b >= f.ny ? 0.0
                                                          : f.v[static_cast<size_t>(b) * f.nx + static_cast<size_t>(a)];
      },
      u, w, h);
}

} // namespace

double LightLatticeUm(const Excitation& ex)
{
   const double k = ex.MaxCurvature();
   double h = kLightTileUm;
   while (h > kLightTileUm / 16 && h * h / 8 * k > kLightLatticeErr)
      h /= 2;
   if (ex.Mapped())
   {
      const double R = ex.ReachUm(kLightReach);
      while (std::isfinite(R) && h < kLightTileUm && 2.0 * R / h > kLightMapNodes)
         h *= 2;
   }
   return h;
}

bool MergeLightStates(const std::vector<LightState>& frames, LightState& out, std::string& err)
{
   if (frames.empty())
   {
      err = "a movie's light needs its frames";
      return false;
   }
   const LightState& f0 = frames[0];
   std::vector<LightPose> poses;
   for (const LightState& f : frames)
   {
      if (f.lit != f0.lit || f.envKey != f0.envKey || f.lightKey != f0.lightKey || f.total != f0.total ||
          f.poses.size() != 1 || !f.ex)
      {
         err = "a movie's frames under different lights";
         return false;
      }
      poses.push_back(f.poses[0]);
   }
   return MergeLightPoses(f0, poses, out, err);
}

bool MergeLightPoses(const LightState& base, const std::vector<LightPose>& poses, LightState& out, std::string& err)
{
   if (poses.empty() || !base.ex)
   {
      err = "a movie's light needs its frames";
      return false;
   }
   std::vector<std::pair<LightPose, size_t>> groups;
   for (const LightPose& q : poses)
   {
      if (!groups.empty() && SamePose(*base.ex, groups.back().first, q))
         groups.back().second++;
      else
         groups.push_back({ q, 1 });
   }
   out = base;
   out.poses.clear();
   for (const auto& gr : groups)
   {
      LightPose p = gr.first;
      p.w = static_cast<double>(gr.second) / static_cast<double>(poses.size());
      out.poses.push_back(p);
   }
   return true;
}

// ---- the history ----

void LightHistory::SparseGrid::AddShared(const std::shared_ptr<const Footprint>& f, double a, double a2)
{
   if (!f || !f->nx || !f->ny)
      return;
   if (f.use_count() < 2 || f->v.size() < 4 * kChunkNodes)
   {
      Add(*f, a, a2);   // (its own, or small: as before)
      return;
   }
   Cover(*f);
   for (Held& h : held)
      if (h.f == f)
      {
         h.a += a;
         h.a2 += a2;
         return;
      }
   if (held.size() >= kHeld)
   {
      const Held old = held.front();
      held.erase(held.begin());
      Add(*old.f, old.a, old.a2);
   }
   held.push_back({ f, a, a2 });
}

void LightHistory::SparseGrid::Absorb(const SparseGrid& o)
{
   if (o.Empty())
      return;
   if (Empty())
   {
      i0 = o.i0;
      j0 = o.j0;
      i1 = o.i1;
      j1 = o.j1;
   }
   else
   {
      i0 = std::min(i0, o.i0);
      j0 = std::min(j0, o.j0);
      i1 = std::max(i1, o.i1);
      j1 = std::max(j1, o.j1);
   }
   for (const auto& kv : o.chunks)
   {
      Chunk& ch = chunks[kv.first];
      if (ch.g.empty())
      {
         ch = kv.second;
         continue;
      }
      for (size_t k = 0; k < kChunkNodes; ++k)
      {
         ch.g[k] += kv.second.g[k];
         ch.g2[k] += kv.second.g2[k];
      }
   }
   for (const Held& h : o.held)
      AddShared(h.f, h.a, h.a2);
}

void LightHistory::SparseGrid::Cover(const Footprint& f)
{
   const long fi1 = f.i0 + f.nx - 1, fj1 = f.j0 + f.ny - 1;
   if (Empty())
   {
      i0 = f.i0;
      j0 = f.j0;
      i1 = fi1;
      j1 = fj1;
   }
   else
   {
      i0 = std::min(i0, f.i0);
      j0 = std::min(j0, f.j0);
      i1 = std::max(i1, fi1);
      j1 = std::max(j1, fj1);
   }
}

void LightHistory::SparseGrid::Add(const Footprint& f, double a, double a2)
{
   if (!f.nx || !f.ny)
      return;
   const long fi1 = f.i0 + f.nx - 1, fj1 = f.j0 + f.ny - 1;
   if (Empty())
   {
      i0 = f.i0;
      j0 = f.j0;
      i1 = fi1;
      j1 = fj1;
   }
   else
   {
      i0 = std::min(i0, f.i0);
      j0 = std::min(j0, f.j0);
      i1 = std::max(i1, fi1);
      j1 = std::max(j1, fj1);
   }
   for (long cy = FloorDiv(f.j0, kChunk); cy <= FloorDiv(fj1, kChunk); ++cy)
      for (long cx = FloorDiv(f.i0, kChunk); cx <= FloorDiv(fi1, kChunk); ++cx)
      {
         const uint64_t key = (static_cast<uint64_t>(static_cast<uint32_t>(cx)) << 32) | static_cast<uint32_t>(cy);
         Chunk& ch = chunks[key];
         if (ch.g.empty())
         {
            ch.g.assign(kChunkNodes, 0.0);
            ch.g2.assign(kChunkNodes, 0.0f);
         }
         const long ja = std::max(f.j0, cy * kChunk), jb = std::min(fj1, cy * kChunk + kChunk - 1);
         const long ia = std::max(f.i0, cx * kChunk), ib = std::min(fi1, cx * kChunk + kChunk - 1);
         for (long j = ja; j <= jb; ++j)
         {
            const double* src = f.v.data() + static_cast<size_t>(j - f.j0) * f.nx + static_cast<size_t>(ia - f.i0);
            const size_t row = static_cast<size_t>(j - cy * kChunk) * kChunk;
            for (long i = ia; i <= ib; ++i, ++src)
            {
               const size_t k = row + static_cast<size_t>(i - cx * kChunk);
               ch.g[k] += a * *src;
               ch.g2[k] += static_cast<float>(a2 * (*src * *src));
            }
         }
      }
}

double LightHistory::SparseGrid::G(long i, long j) const
{
   const long cx = FloorDiv(i, kChunk), cy = FloorDiv(j, kChunk);
   auto it = chunks.find((static_cast<uint64_t>(static_cast<uint32_t>(cx)) << 32) | static_cast<uint32_t>(cy));
   double v = it == chunks.end() ? 0.0
                                 : it->second.g[static_cast<size_t>(j - cy * kChunk) * kChunk + static_cast<size_t>(i - cx * kChunk)];
   for (const Held& h : held)
   {
      const Footprint& f = *h.f;
      if (i >= f.i0 && i < f.i0 + f.nx && j >= f.j0 && j < f.j0 + f.ny)
         v += h.a * f.v[static_cast<size_t>(j - f.j0) * f.nx + static_cast<size_t>(i - f.i0)];
   }
   return v;
}

double LightHistory::SparseGrid::G2(long i, long j) const
{
   const long cx = FloorDiv(i, kChunk), cy = FloorDiv(j, kChunk);
   auto it = chunks.find((static_cast<uint64_t>(static_cast<uint32_t>(cx)) << 32) | static_cast<uint32_t>(cy));
   double v = it == chunks.end() ? 0.0
                                 : it->second.g2[static_cast<size_t>(j - cy * kChunk) * kChunk + static_cast<size_t>(i - cx * kChunk)];
   for (const Held& h : held)
   {
      const Footprint& f = *h.f;
      if (i >= f.i0 && i < f.i0 + f.nx && j >= f.j0 && j < f.j0 + f.ny)
      {
         const double x = f.v[static_cast<size_t>(j - f.j0) * f.nx + static_cast<size_t>(i - f.i0)];
         v += h.a2 * (x * x);
      }
   }
   return v;
}

void LightHistory::SetReference(Chapter& c, const LightState& light)
{
   c.lit = true;
   c.lightKey = light.lightKey;
   c.refEnv = light.env;
   c.refTotal = light.total;
   c.ex = light.ex;
   c.flat = FlatBeam(*light.ex);
   c.h = c.flat ? kLightTileUm : LightLatticeUm(*light.ex);
   c.comps.clear();
   for (int j = 0; j < light.ex->ComponentCount(); ++j)
   {
      const Excitation::Component& k = light.ex->ComponentAt(j);
      Chapter::Comp q;
      q.F = k.F;
      q.cosI = k.cosI;
      q.legacy = !light.ex->Patterned();
      // The legacy beam: sheared only when tilted (not TIRF); a pattern's component: its own shear vector.
      q.sheared = q.legacy ? ShearedBeam(*light.ex) : (!c.flat && (k.sx != 0.0 || k.sy != 0.0));
      q.sx = q.sheared ? (q.legacy ? k.tanS : k.sx) : 0.0;
      q.sy = q.sheared && !q.legacy ? k.sy : 0.0;
      c.comps.push_back(q);
   }
   c.grids.assign(c.comps.size(), SparseGrid());
   c.labels.reset();   // (a dark chapter's came from its env)
}

namespace {
// The maps' footprints kept (MakeFootprint): by the light object, the plane and the pose's place on the lattice.
struct FootprintKey
{
   std::shared_ptr<const BfpLight> maps;
   std::vector<double> n;
};
struct FootprintMemo
{
   std::mutex mutex;
   struct Item
   {
      std::weak_ptr<const BfpLight> maps;   // (weak: the memo keeps no light's volumes alive)
      std::vector<double> n;
      std::shared_ptr<const LightHistory::Footprint> fp;
   };
   std::vector<Item> items;   // most recent last
};
constexpr size_t kFootprintMemo = 512;   // (~20 focus steps' planes; ~30 KB each at a 256 px field)
// Where a maps' plane lies about its pose (um from the pose's axis: the box its footprint was cut to), per light and
// plane: a place on another part of the lattice step evaluates the plane there alone (FootprintExtent*).
struct FootprintExtentMemo
{
   struct Item
   {
      std::weak_ptr<const BfpLight> maps;
      std::vector<double> n;
      double box[4];   // x0, y0, x1, y1
   };
   std::mutex mutex;
   std::vector<Item> items;
};
FootprintExtentMemo& SharedFootprintExtents()
{
   static FootprintExtentMemo m;
   return m;
}
bool FootprintExtentFind(const std::shared_ptr<const BfpLight>& maps, const std::vector<double>& n, double box[4])
{
   FootprintExtentMemo& m = SharedFootprintExtents();
   std::lock_guard<std::mutex> g(m.mutex);
   for (const auto& it : m.items)
      if (it.n == n && it.maps.lock() == maps)
      {
         std::copy(it.box, it.box + 4, box);
         return true;
      }
   return false;
}
void FootprintExtentStore(const std::shared_ptr<const BfpLight>& maps, const std::vector<double>& n, const double box[4])
{
   FootprintExtentMemo& m = SharedFootprintExtents();
   std::lock_guard<std::mutex> g(m.mutex);
   m.items.erase(std::remove_if(m.items.begin(), m.items.end(),
                                [](const FootprintExtentMemo::Item& it) { return it.maps.expired(); }), m.items.end());
   for (auto& it : m.items)
      if (it.n == n && it.maps.lock() == maps)
      {
         it.box[0] = std::min(it.box[0], box[0]);
         it.box[1] = std::min(it.box[1], box[1]);
         it.box[2] = std::max(it.box[2], box[2]);
         it.box[3] = std::max(it.box[3], box[3]);
         return;
      }
   if (m.items.size() >= 256)
      m.items.erase(m.items.begin(), m.items.begin() + 64);
   FootprintExtentMemo::Item it;
   it.maps = maps;
   it.n = n;
   std::copy(box, box + 4, it.box);
   m.items.push_back(std::move(it));
}
// (set while a footprint is made over its whole window after the extent's box proved too small)
thread_local bool tFootprintWhole = false;

FootprintMemo& SharedFootprintMemo()
{
   static FootprintMemo m;
   return m;
}
std::shared_ptr<const LightHistory::Footprint> FootprintMemoFind(const FootprintKey& key)
{
   FootprintMemo& m = SharedFootprintMemo();
   std::lock_guard<std::mutex> g(m.mutex);
   for (size_t i = m.items.size(); i-- > 0;)
      if (m.items[i].n == key.n && m.items[i].maps.lock() == key.maps)
         return m.items[i].fp;
   return nullptr;
}
void FootprintMemoStore(FootprintKey&& key, std::shared_ptr<const LightHistory::Footprint> fp)
{
   FootprintMemo& m = SharedFootprintMemo();
   std::lock_guard<std::mutex> g(m.mutex);
   m.items.erase(std::remove_if(m.items.begin(), m.items.end(), [](const FootprintMemo::Item& it) { return it.maps.expired(); }),
                 m.items.end());
   if (m.items.size() >= kFootprintMemo)
      m.items.erase(m.items.begin(), m.items.begin() + static_cast<long>(kFootprintMemo / 4));
   m.items.push_back({ key.maps, std::move(key.n), std::move(fp) });
}
} // namespace

bool LightHistory::SameChapter(const Chapter& c, const LightState& light)
{
   return c.envKey == light.envKey && (!light.lit || !c.lit || c.lightKey == light.lightKey);
}

bool LightHistory::SamePoses(const Chapter& c, const std::vector<LightPose>& a, const std::vector<LightPose>& b)
{
   return a.size() == 1 && b.size() == 1 && SamePose(*c.ex, a[0], b[0]);
}

std::vector<std::shared_ptr<const LightHistory::Footprint>> LightHistory::MakeFootprints(
   const Chapter& c, const std::vector<LightPose>& poses)
{
   std::vector<std::shared_ptr<const Footprint>> out;
   for (size_t j = 0; j < c.comps.size(); ++j)
      out.push_back(MakeFootprint(c, static_cast<int>(j), poses));
   return out;
}

// Component j's footprint: the beam's envelope on the pivot plane in the chapter's sheared coordinates (u, w) = (x - z
// sx, y - z sy): value(u, w) = ComponentLateral(u - ax + pivot sx, w - ay + pivot sy, pivot) (= Lateral(x - ax,
// y - ay, z) at every height). The legacy beam keeps the old arithmetic: ProfileAt((u - au) cos theta_i, w - ay) with
// au = ax - pivot tan theta_s.
std::shared_ptr<const LightHistory::Footprint> LightHistory::MakeFootprint(const Chapter& c, int j,
                                                                           const std::vector<LightPose>& poses)
{
   auto fp = std::make_shared<Footprint>();
   const Chapter::Comp& q = c.comps[static_cast<size_t>(j)];
   const Excitation::Component& k = c.ex->ComponentAt(j);
   // A maps' plane (CSLM, light sheet, ...): its footprint is the plane's values on the lattice about the pose, the
   // same numbers at every focus while the light is the same object (its volumes are kept relative to the focus) --
   // kept (2026-11-29: a CSLM focus step spent ~170 ms making 25 of them again).
   FootprintKey fkey;
   const bool keyed = !c.flat && !q.legacy && k.depthTable && poses.size() == 1 && c.ex->Spec().maps &&
                      !c.ex->Spec().maps->IsSlim();
   if (keyed)
   {
      const LightPose& p = poses[0];
      const double d = c.ex->Spec().pivotUm - k.zMid;
      fkey.maps = c.ex->Spec().maps;
      fkey.n = { static_cast<double>(k.mapLine), static_cast<double>(k.mapPart), static_cast<double>(k.mapPlane), c.h,
                 p.ax, p.ay, k.ox, k.oy, q.cosI, c.ex->ReachUm(kLightReach), q.sx, q.sy, p.pivot * q.sx, p.pivot * q.sy,
                 d * k.sx, d * k.sy };
      if (auto hit = FootprintMemoFind(fkey))
         return hit;
      // A stage place a whole number of lattice steps from another has the same footprint, moved by those nodes
      // (2026-11-29: a CSLM stage move made its 25 planes again, 4 s on one thread at 256 px, 0.5-3 s in the
      // viewer). So a plane is made at the place within half a step of the origin (to 1e-9 um: the same numbers
      // whichever place asked first) and taken from there by the nodes between.
      const long kx = std::lround(p.ax / c.h), ky = std::lround(p.ay / c.h);
      const double ax0 = std::round((p.ax - static_cast<double>(kx) * c.h) * 1e9) / 1e9;
      const double ay0 = std::round((p.ay - static_cast<double>(ky) * c.h) * 1e9) / 1e9;
      if (p.ax != ax0 || p.ay != ay0)
      {
         LightPose p0 = p;
         p0.ax = ax0;
         p0.ay = ay0;
         const std::shared_ptr<const Footprint> base = MakeFootprint(c, j, std::vector<LightPose>(1, p0));
         auto moved = std::make_shared<Footprint>(*base);
         if (moved->nx && moved->ny)
         {
            moved->i0 += kx;
            moved->j0 += ky;
         }
         FootprintMemoStore(std::move(fkey), moved);
         return moved;
      }
   }
   const double R = c.flat ? 0.0 : c.ex->ReachUm(kLightReach), Rx = R / q.cosI;
   const double Ry = q.legacy ? R : R / q.cosI;
   constexpr long kExtentGuard = 3;
   bool clamped = false;
   std::vector<double> extKey;
   if (keyed)
   {
      const double d = c.ex->Spec().pivotUm - k.zMid;
      extKey = { static_cast<double>(k.mapLine), static_cast<double>(k.mapPart), static_cast<double>(k.mapPlane), c.h,
                 k.ox, k.oy, q.cosI, R, q.sx, q.sy, poses[0].pivot * q.sx, poses[0].pivot * q.sy, d * k.sx, d * k.sy };
   }
   std::vector<std::array<long, 4>> rects;
   long i0 = LONG_MAX, j0 = LONG_MAX, i1 = LONG_MIN, j1 = LONG_MIN;
   for (const LightPose& p : poses)
   {
      std::array<long, 4> r;
      if (c.flat)
         StopNodes(p, r[0], r[1], r[2], r[3]);
      else if (q.legacy)
      {
         const double au = PoseU(*c.ex, p);
         r = { NodeAtOrAbove(au - Rx, c.h), NodeAtOrAbove(p.ay - R, c.h), NodeAtOrBelow(au + Rx, c.h),
               NodeAtOrBelow(p.ay + R, c.h) };
      }
      else
      {
         // The envelope's centre in sheared coordinates: the axis + the tilt offset, moved to the coverslip.
         const double cu = p.ax + k.ox - p.pivot * q.sx, cw = p.ay + k.oy - p.pivot * q.sy;
         r = { NodeAtOrAbove(cu - Rx, c.h), NodeAtOrAbove(cw - Ry, c.h), NodeAtOrBelow(cu + Rx, c.h),
               NodeAtOrBelow(cw + Ry, c.h) };
         // A maps' plane made before at another place of the lattice step: only where it reached then, and
         // kExtentGuard nodes around (below: a box that comes out touching that edge is made over the whole window).
         double ext[4];
         if (keyed && !tFootprintWhole && FootprintExtentFind(c.ex->Spec().maps, extKey, ext))
         {
            const std::array<long, 4> e = { NodeAtOrBelow(p.ax + ext[0], c.h) - kExtentGuard,
                                            NodeAtOrBelow(p.ay + ext[1], c.h) - kExtentGuard,
                                            NodeAtOrAbove(p.ax + ext[2], c.h) + kExtentGuard,
                                            NodeAtOrAbove(p.ay + ext[3], c.h) + kExtentGuard };
            if (e[0] > r[0] || e[1] > r[1] || e[2] < r[2] || e[3] < r[3])
            {
               clamped = true;
               r = { std::max(r[0], e[0]), std::max(r[1], e[1]), std::min(r[2], e[2]), std::min(r[3], e[3]) };
            }
         }
      }
      rects.push_back(r);
      if (r[2] >= r[0] && r[3] >= r[1])
      {
         i0 = std::min(i0, r[0]);
         j0 = std::min(j0, r[1]);
         i1 = std::max(i1, r[2]);
         j1 = std::max(j1, r[3]);
      }
   }
   if (i1 < i0 || j1 < j0)
      return fp;
   fp->i0 = i0;
   fp->j0 = j0;
   fp->nx = static_cast<int>(i1 - i0 + 1);
   fp->ny = static_cast<int>(j1 - j0 + 1);
   fp->v.assign(static_cast<size_t>(fp->nx) * fp->ny, 0.0);
   const bool one = poses.size() == 1;
   for (size_t k = 0; k < poses.size(); ++k)
   {
      const LightPose& p = poses[k];
      const std::array<long, 4>& r = rects[k];
      if (r[2] < r[0] || r[3] < r[1])
         continue;
      const double au = c.flat || !q.legacy ? 0.0 : PoseU(*c.ex, p);
      ParallelFor(static_cast<unsigned>(r[3] - r[1] + 1), [&](unsigned jj) {
         const long jn = r[1] + static_cast<long>(jj);
         double* row = fp->v.data() + static_cast<size_t>(jn - fp->j0) * fp->nx;
         const double dy = NodeAt(jn, c.h) - p.ay;
         for (long i = r[0]; i <= r[2]; ++i)
         {
            double f;
            if (c.flat)
               f = 1.0;
            else if (q.legacy)
               f = c.ex->ProfileAt((NodeAt(i, c.h) - au) * q.cosI, dy);
            else
               // (On the envelope's own pivot plane: the pose's pivot moved the centre above; the Excitation's pivot
               // need not be this record's.)
               f = c.ex->ComponentLateral(j, NodeAt(i, c.h) - p.ax + p.pivot * q.sx, dy + p.pivot * q.sy,
                                          c.ex->Spec().pivotUm);
            double& v = row[i - fp->i0];
            v = one ? f : v + p.w * f;
         }
      });
   }
   if (keyed)
   {
      // A maps' plane is made over the whole light's window (a CSLM scan's out-of-focus cone: 943 x 943 nodes of a
      // 236 um square about a 13 um field, x 25 planes per focus visited: 180 MB a record, 1-2 s to merge 8). As any
      // footprint it reaches out to kLightReach of its peak: cut to the box of the nodes above that (0 beyond).
      double peak = 0.0;
      for (double v : fp->v)
         peak = std::max(peak, v);
      const double cut = kLightReach * peak;
      long a0 = fp->nx, a1 = -1, b0 = fp->ny, b1 = -1;
      for (long jj = 0; jj < fp->ny; ++jj)
      {
         const double* row = fp->v.data() + static_cast<size_t>(jj) * fp->nx;
         long ra = -1, rb = -1;
         for (long ii = 0; ii < fp->nx; ++ii)
            if (row[ii] > cut)
            {
               if (ra < 0)
                  ra = ii;
               rb = ii;
            }
         if (ra >= 0)
         {
            a0 = std::min(a0, ra);
            a1 = std::max(a1, rb);
            b0 = std::min(b0, jj);
            b1 = jj;
         }
      }
      auto cropped = std::make_shared<Footprint>();
      if (a1 >= a0 && b1 >= b0)
      {
         cropped->i0 = fp->i0 + a0;
         cropped->j0 = fp->j0 + b0;
         cropped->nx = static_cast<int>(a1 - a0 + 1);
         cropped->ny = static_cast<int>(b1 - b0 + 1);
         cropped->v.resize(static_cast<size_t>(cropped->nx) * cropped->ny);
         for (long jj = b0; jj <= b1; ++jj)
            std::copy(fp->v.begin() + static_cast<long>(jj * fp->nx + a0), fp->v.begin() + static_cast<long>(jj * fp->nx + a1 + 1),
                      cropped->v.begin() + static_cast<long>((jj - b0) * cropped->nx));
      }
      if (clamped && cropped->nx && cropped->ny &&
          (a0 <= kExtentGuard - 2 || b0 <= kExtentGuard - 2 || a1 >= fp->nx - (kExtentGuard - 1) ||
           b1 >= fp->ny - (kExtentGuard - 1)))
      {
         // (the plane reaches further here than where it was looked at: the whole window, as a first one)
         tFootprintWhole = true;
         const std::shared_ptr<const Footprint> whole = MakeFootprint(c, j, poses);
         tFootprintWhole = false;
         return whole;
      }
      if (cropped->nx && cropped->ny)
      {
         const LightPose& p = poses[0];
         const double box[4] = { NodeAt(cropped->i0, c.h) - p.ax, NodeAt(cropped->j0, c.h) - p.ay,
                                 NodeAt(cropped->i0 + cropped->nx - 1, c.h) - p.ax,
                                 NodeAt(cropped->j0 + cropped->ny - 1, c.h) - p.ay };
         FootprintExtentStore(c.ex->Spec().maps, extKey, box);
      }
      fp = cropped;
      FootprintMemoStore(std::move(fkey), fp);
   }
   return fp;
}

void LightHistory::Merge(const Record& r)
{
   Chapter& c = chapters_[r.chapter];
   const double dt = r.t1 - r.t0;
   c.mergedSec += dt;
   if (r.lit)
      for (size_t j = 0; j < r.fps.size() && j < c.grids.size(); ++j)
         if (r.fps[j])
            c.grids[j].AddShared(r.fps[j], r.mag * dt, r.mag * r.mag * dt);
}

void LightHistory::CloseOpen()
{
   if (!haveOpen_)
      return;
   recent_.push_back(std::move(open_));
   open_ = Record();
   haveOpen_ = false;
   ++version_;
   size_t n = 0;
   if (recent_.size() > static_cast<size_t>(kLightRecent))
      n = kLightMergeBatch;
   else if (recent_.front().t1 < T_ - 2 * kLightRecentSec)
      while (n < recent_.size() && recent_[n].t1 < T_ - kLightRecentSec)
         ++n;
   const auto tMerge = TimingClock::now();
   size_t nodes = 0;
   for (size_t i = 0; i < n; ++i)
   {
      Merge(recent_[i]);
      for (const auto& f : recent_[i].fps)
         nodes += f ? f->v.size() : 0;
   }
   if (n)
      TimingLog("lh.merge", TimingSince(tMerge), (std::to_string(n) + " records, " + std::to_string(nodes) + " nodes").c_str());
   recent_.erase(recent_.begin(), recent_.begin() + static_cast<long>(n));
   FoldEqualChapters();
}

// A closed maps' chapter whose records are all merged goes into an earlier chapter of the same light (the same
// focus step: LightState's lightKey) when every chapter between has the same kinetic env (one epoch: only the dose
// counts, not when it came): a focus scrubbed back and forth made a chapter per step, each 25 planes in every later
// map (2026-11-29). The sums are the chapters' apart, up to the additions' order.
void LightHistory::FoldEqualChapters()
{
   for (size_t ci = chapters_.size(); ci-- > 1;)
   {
      if (ci + 1 == chapters_.size())
         continue;   // (the last takes the next records)
      const Chapter& c = chapters_[ci];
      if (!c.lit || !c.ex || !c.ex->Mapped())
         continue;
      bool used = haveOpen_ && open_.chapter == ci;
      for (const Record& r : recent_)
         used = used || r.chapter == ci;
      if (used)
         continue;
      for (size_t e = ci; e-- > 0;)
      {
         Chapter& o = chapters_[e];
         if (o.envKey != c.envKey)
            break;
         if (!o.lit || o.lightKey != c.lightKey || o.h != c.h || o.refTotal != c.refTotal ||
             o.grids.size() != c.grids.size())
            continue;
         for (size_t j = 0; j < c.grids.size(); ++j)
            o.grids[j].Absorb(c.grids[j]);
         o.mergedSec += c.mergedSec;
         chapters_.erase(chapters_.begin() + static_cast<long>(ci));
         for (Record& r : recent_)
            if (r.chapter > ci)
               --r.chapter;
         if (haveOpen_ && open_.chapter > ci)
            --open_.chapter;
         ++version_;
         break;
      }
   }
}

void LightHistory::Advance(double dtSec, const LightState& light)
{
   if (!(dtSec > 0) || (light.lit && !light.ex))
      return;
   std::lock_guard<std::mutex> g(mutex_);
   if (chapters_.empty() || !SameChapter(chapters_.back(), light))
   {
      CloseOpen();
      // The chapter closed takes no more records (their footprints are made when they open): under BFP maps it keeps
      // its light without the volumes (100-200 MB for a lattice; every map tried in live stayed in memory).
      if (!chapters_.empty() && chapters_.back().ex)
         if (auto slim = chapters_.back().ex->Slimmed())
            chapters_.back().ex = slim;
      Chapter c;
      c.tStart = T_;
      c.envKey = light.envKey;
      c.env = light.env;
      chapters_.push_back(std::move(c));
      ++version_;
   }
   const size_t ci = chapters_.size() - 1;
   Chapter& c = chapters_.back();
   if (light.lit && !c.lit)
      SetReference(c, light);
   const double mag = light.lit ? light.total / c.refTotal : 0.0;
   const double t1 = T_ + dtSec;
   if (haveOpen_ && open_.chapter == ci && open_.lit == light.lit &&
       (!light.lit || (open_.mag == mag && SamePoses(c, open_.poses, light.poses))))
   {
      open_.t1 = t1;
   }
   else
   {
      CloseOpen();
      open_.t0 = T_;
      open_.t1 = t1;
      open_.chapter = ci;
      open_.lit = light.lit;
      open_.mag = mag;
      open_.poses = light.poses;
      open_.fps = light.lit ? MakeFootprints(c, light.poses) : std::vector<std::shared_ptr<const Footprint>>();
      haveOpen_ = true;
      ++version_;
   }
   T_ = t1;
}

double LightHistory::T() const
{
   std::lock_guard<std::mutex> g(mutex_);
   return T_;
}

double LightHistory::DoseAt(double xUm, double yUm, double* perSec) const
{
   std::lock_guard<std::mutex> g(mutex_);
   if (perSec)
      *perSec = 0.0;
   double ref = 0;
   for (const Chapter& c : chapters_)
      if (c.lit)
      {
         ref = c.refTotal;
         break;
      }
   if (!(ref > 0))
      return 0.0;
   double dose = 0;
   for (size_t ci = 0; ci < chapters_.size(); ++ci)
   {
      const Chapter& c = chapters_[ci];
      if (!c.lit)
         continue;
      for (size_t cj = 0; cj < c.comps.size(); ++cj)
      {
         const SparseGrid& grid = c.grids[cj];
         const double F = c.comps[cj].F;
         double v = grid.Empty() ? 0.0 : Bilinear([&](long i, long j) { return grid.G(i, j); }, xUm, yUm, c.h);
         for (const Record& r : recent_)
            if (r.chapter == ci && r.lit && cj < r.fps.size() && r.fps[cj])
               v += r.mag * (r.t1 - r.t0) * FootprintAt(*r.fps[cj], xUm, yUm, c.h);
         if (haveOpen_ && open_.chapter == ci && open_.lit && cj < open_.fps.size() && open_.fps[cj])
         {
            const double now = open_.mag * FootprintAt(*open_.fps[cj], xUm, yUm, c.h);
            v += (T_ - open_.t0) * now;
            if (perSec)
               *perSec += F * (c.refTotal / ref) * now;
         }
         dose += F * (c.refTotal / ref) * v;
      }
   }
   return dose;
}

void LightHistory::DosesAt(const LightState& light, const std::vector<double>& xy, std::vector<double>& doseNow,
                           std::vector<double>& doseOther, std::vector<double>& rate, double& peakRate) const
{
   const size_t n = xy.size() / 2;
   doseNow.assign(n, 0.0);
   doseOther.assign(n, 0.0);
   rate.assign(n, 0.0);
   peakRate = 0.0;
   std::lock_guard<std::mutex> g(mutex_);
   double ref = 0;
   for (const Chapter& c : chapters_)
      if (c.lit)
      {
         ref = c.refTotal;
         break;
      }
   // The chapter the light is in (DoseRate's): the last one if it is lit with this light.
   const bool last = light.lit && light.ex && !chapters_.empty() && SameChapter(chapters_.back(), light) &&
                     chapters_.back().lit;
   // DoseAt's sums, point by point, the light now's chapter apart.
   if (ref > 0)
      for (size_t ci = 0; ci < chapters_.size(); ++ci)
      {
         const Chapter& c = chapters_[ci];
         if (!c.lit)
            continue;
         for (size_t cj = 0; cj < c.comps.size(); ++cj)
         {
            const SparseGrid& grid = c.grids[cj];
            const double s = c.comps[cj].F * (c.refTotal / ref);
            for (size_t k = 0; k < n; ++k)
            {
               const double x = xy[2 * k], y = xy[2 * k + 1];
               double v = grid.Empty() ? 0.0 : Bilinear([&](long i, long j) { return grid.G(i, j); }, x, y, c.h);
               for (const Record& r : recent_)
                  if (r.chapter == ci && r.lit && cj < r.fps.size() && r.fps[cj])
                     v += r.mag * (r.t1 - r.t0) * FootprintAt(*r.fps[cj], x, y, c.h);
               if (haveOpen_ && open_.chapter == ci && open_.lit && cj < open_.fps.size() && open_.fps[cj])
                  v += (T_ - open_.t0) * (open_.mag * FootprintAt(*open_.fps[cj], x, y, c.h));
               (last && ci + 1 == chapters_.size() ? doseNow : doseOther)[k] += s * v;
            }
         }
      }
   // DoseRate's, with one footprint, and at the beam's peak (footprint 1).
   if (!light.lit || !light.ex)
      return;
   Chapter virt;
   if (!last)
      SetReference(virt, light);
   const Chapter& c = last ? chapters_.back() : virt;
   double rref = c.refTotal;
   for (const Chapter& ch : chapters_)
      if (ch.lit)
      {
         rref = ch.refTotal;
         break;
      }
   const double mag = light.total / c.refTotal;
   std::vector<std::shared_ptr<const Footprint>> fps;
   if (last && haveOpen_ && open_.chapter == chapters_.size() - 1 && open_.lit && open_.mag == mag &&
       SamePoses(c, open_.poses, light.poses))
      fps = open_.fps;
   else
      fps = MakeFootprints(c, light.poses);
   // (A beam set: the components summed; the peak = their F summed, as Excitation::F.)
   peakRate = 0.0;
   for (size_t cj = 0; cj < c.comps.size() && cj < fps.size(); ++cj)
   {
      if (!fps[cj])
         continue;
      const double s = c.comps[cj].F * (c.refTotal / rref);
      for (size_t k = 0; k < n; ++k)
         rate[k] += s * (mag * FootprintAt(*fps[cj], xy[2 * k], xy[2 * k + 1], c.h));
      peakRate += s * mag;
   }
}

bool LightHistory::Lit() const
{
   std::lock_guard<std::mutex> g(mutex_);
   for (const Chapter& c : chapters_)
      if (c.lit)
         return true;
   return false;
}

double LightHistory::DoseRate(const LightState& light, double xUm, double yUm) const
{
   if (!light.lit || !light.ex)
      return 0.0;
   std::lock_guard<std::mutex> g(mutex_);
   // The chapter the light is in (Build's): the last one if it is lit with this light, else one it starts.
   const bool last = !chapters_.empty() && SameChapter(chapters_.back(), light) && chapters_.back().lit;
   Chapter virt;
   if (!last)
      SetReference(virt, light);
   const Chapter& c = last ? chapters_.back() : virt;
   double ref = c.refTotal;
   for (const Chapter& ch : chapters_)
      if (ch.lit)
      {
         ref = ch.refTotal;
         break;
      }
   const double mag = light.total / c.refTotal;
   std::vector<std::shared_ptr<const Footprint>> fps;
   if (last && haveOpen_ && open_.chapter == chapters_.size() - 1 && open_.lit && open_.mag == mag &&
       SamePoses(c, open_.poses, light.poses))
      fps = open_.fps;   // the open record's light: its footprints
   else
      fps = MakeFootprints(c, light.poses);
   double r = 0.0;
   for (size_t cj = 0; cj < c.comps.size() && cj < fps.size(); ++cj)
      if (fps[cj])
         r += c.comps[cj].F * (c.refTotal / ref) * (mag * FootprintAt(*fps[cj], xUm, yUm, c.h));
   return r;
}

void LightHistory::Reset()
{
   std::lock_guard<std::mutex> g(mutex_);
   T_ = 0;
   ++version_;
   chapters_.clear();
   recent_.clear();
   haveOpen_ = false;
   open_ = Record();
   memo_[0] = {};
   memo_[1] = {};
}

size_t LightHistory::Chapters() const
{
   std::lock_guard<std::mutex> g(mutex_);
   return chapters_.size();
}

size_t LightHistory::Records() const
{
   std::lock_guard<std::mutex> g(mutex_);
   return recent_.size() + (haveOpen_ ? 1 : 0);
}

} // namespace sim
