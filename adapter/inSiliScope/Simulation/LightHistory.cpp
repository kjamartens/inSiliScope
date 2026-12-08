///////////////////////////////////////////////////////////////////////////////
// FILE:          LightHistory.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   See LightHistory.h.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "LightHistory.h"
#include "base/Timing.h"
#include "base/Parallel.h"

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

std::string Num(double v)
{
   char b[40];
   std::snprintf(b, sizeof b, "%.17g", v);
   return b;
}

bool IsLaserKey(const std::string& k) { return k.compare(0, 6, "laser-") == 0; }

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

void KinOf(const LabelPhysics& L, double* kin)
{
   for (int k = 0; k < ISC_KIN_COUNT; ++k)
      kin[k] = L.label[static_cast<size_t>(ISC_LABEL_ACTIVATION_RATE + k)];
}
bool SameKin(const double* a, const double* b, int from = 0)
{
   for (int k = from; k < ISC_KIN_COUNT; ++k)
      if (!(a[k] == b[k]))
         return false;
   return true;
}

} // namespace

// ---- the light of a frame ----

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

bool MakeLightState(const ScopeSpec& spec, bool lightOn, LightState& out, std::string& err)
{
   out = LightState();
   out.env = ScopeKineticEnv(spec);
   for (const auto& kv : out.env)
      if (!IsLaserKey(kv.first))
         out.envKey += kv.first + '=' + Num(kv.second) + ';';
   if (!ScopeSampleLines(spec, out.lines, err))
      return false;
   for (const LaserLine& l : out.lines)
      out.total += l.kWPerCm2;
   out.geo = ScopeExcitationSpec(spec);
   if (!out.geo.mapsError.empty())
   {
      err = "BFP light maps: " + out.geo.mapsError;
      return false;
   }
   auto ex = std::make_shared<Excitation>(out.geo);
   out.ex = ex;
   out.lit = lightOn && out.total > 0 && !ex->Clipped();
   const ExcitationSpec& g = out.geo;
   out.lightKey = "p" + Num(g.profile) + ";u" + Num(g.bfp) + ";na" + Num(g.na) + ";ni" + Num(g.nImm) + ";ns" +
                  Num(g.nMed);
   if (g.profile != ILLUM_FLAT)
      out.lightKey += ";fw" + Num(g.fwhmPct) + ";fov" + Num(g.fovSpanUm);
   out.lightKey += ScopeBeamMeanKey(g);   // a beam set: the components the kinetics run on (empty for one beam)
   if (g.maps && g.maps->Propagating())
   {
      // Maps: the light's planes are the focus's (a propagating volume is kept relative to it): a focus on another
      // 0.1 um step is another chapter.
      char b[48];
      std::snprintf(b, sizeof b, ";zf%.1f", std::round(g.pivotUm * 10.0) / 10.0);
      out.lightKey += b;
   }
   for (const LaserLine& l : out.lines)
   {
      char b[64];
      std::snprintf(b, sizeof b, ";%.17g:%.10g", l.nm, l.kWPerCm2 / out.total);
      out.lightKey += b;
   }
   out.poses.push_back(LightPoseOf(spec, g));
   return true;
}

LightPose LightPoseOf(const ScopeSpec& spec, const ExcitationSpec& g)
{
   unsigned W = 0, H = 0;
   ScopeSensorDims(spec, W, H);   // (a window: the light is the sensor's)
   const double um = ScopeSpecGet(spec, "pixel-nm") / 1000.0;
   const double x = ScopeSpecGet(spec, "x"), y = ScopeSpecGet(spec, "y");
   LightPose p;
   // The engine's optical axis: the FOV centre pixel's centre ((W - 1) / 2 px from the FOV's corner).
   p.ax = x - W * um / 2 + (W - 1) / 2.0 * um;
   p.ay = y - H * um / 2 + (H - 1) / 2.0 * um;
   // The HILO pivot on the mean-field dye planes' height grid (2026-11-13: wf-plane-nm, 100 nm by default, 25 at
   // Quality Exhaustive): foci within half a plane of a level share its records -- a focus scrub's small steps or a
   // drift in z no longer starts a record (6 more clock-map terms a focus under SIM) at each frame. A focus on the grid
   // keeps its pivot bit for bit.
   const double dzUm = std::min(500.0, std::max(5.0, ScopeSpecGet(spec, "wf-plane-nm"))) / 1000.0;
   const double level = std::round(g.pivotUm / dzUm) * dzUm;
   p.pivot = std::fabs(g.pivotUm - level) > 1e-9 ? level : g.pivotUm;
   p.x0 = x - W * um / 2 - kLightLitMarginUm;
   p.x1 = x + W * um / 2 + kLightLitMarginUm;
   p.y0 = y - H * um / 2 - kLightLitMarginUm;
   p.y1 = y + H * um / 2 + kLightLitMarginUm;
   return p;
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

// ---- the host's clock map ----

double MapGrid::At(double u, double w) const
{
   const double fx = (u - x0) / h, fy = (w - y0) / h;
   const double ix = std::floor(fx), iy = std::floor(fy);
   if (!(ix >= -1 && ix < nx && iy >= -1 && iy < ny))
      return 0.0;
   const int32_t i = static_cast<int32_t>(ix), j = static_cast<int32_t>(iy);
   const double tx = fx - ix, ty = fy - iy;
   auto node = [&](int32_t a, int32_t b) {
      return a < 0 || a >= nx || b < 0 || b >= ny ? 0.0 : v[static_cast<size_t>(b) * nx + static_cast<size_t>(a)];
   };
   const double v00 = node(i, j), v10 = node(i + 1, j), v01 = node(i, j + 1), v11 = node(i + 1, j + 1);
   const double a = v00 + (v10 - v00) * tx;
   const double b = v01 + (v11 - v01) * tx;
   return a + (b - a) * ty;
}

double MapDepth::At(double z) const
{
   const size_t n = v.size();
   if (!n)
      return 1.0;
   const double f = (z - z0) / dz;
   if (!(f > 0))
      return v[0];
   if (!(f < static_cast<double>(n - 1)))
      return v[n - 1];
   const double k = std::floor(f);
   const size_t i = static_cast<size_t>(k);
   return v[i] + (v[i + 1] - v[i]) * (f - k);
}

double ClockMapView::Term(const MapTerm& t, double x, double y, double z) const
{
   // The depth factor first: a term that is 0 at this height adds nothing, so its grid is not read (2026-11-29: of a
   // maps' ~25 planes per focus visited only the two whose tents hold z count; the sum is the same).
   const double d = t.depth >= 0 ? depths[static_cast<size_t>(t.depth)].At(z) : 1.0;
   if (d == 0.0)
      return 0.0;
   double g = 1.0;
   if (t.grid >= 0)
   {
      const double dz = z - t.zp;
      g = grids[static_cast<size_t>(t.grid)].At(x - t.ox - dz * t.sx, y - t.oy - dz * t.sy);
   }
   return t.scale * g * d;
}

double ClockMapView::Eval(const MapField& f, double x, double y, double z, double c) const
{
   double s0 = c;
   for (const MapTerm& t : f)
      s0 += Term(t, x, y, z);
   return s0;
}

void ClockMapView::EvalRow(const MapField& f, const double* xs, size_t n, double y, double z, double c, double* out) const
{
   for (size_t k = 0; k < n; ++k)
      out[k] = c;
   for (const MapTerm& t : f)
   {
      // Term(t, x, y, z) = t.scale * g * d, as there: d first, 0 adds nothing.
      const double d = t.depth >= 0 ? depths[static_cast<size_t>(t.depth)].At(z) : 1.0;
      if (d == 0.0)
      {
         for (size_t k = 0; k < n; ++k)
            out[k] += 0.0;
         continue;
      }
      if (t.grid < 0)
      {
         const double v = t.scale * 1.0 * d;
         for (size_t k = 0; k < n; ++k)
            out[k] += v;
         continue;
      }
      // MapGrid::At(u, w) with w's part once: the same numbers.
      const MapGrid& g = grids[static_cast<size_t>(t.grid)];
      const double dz = z - t.zp, w = y - t.oy - dz * t.sy;
      const double fy = (w - g.y0) / g.h, iy = std::floor(fy);
      const bool rowIn = iy >= -1 && iy < g.ny;
      const int32_t j = rowIn ? static_cast<int32_t>(iy) : 0;
      const double ty = fy - iy;
      const double* r0 = rowIn && j >= 0 && j < g.ny ? g.v.data() + static_cast<size_t>(j) * g.nx : nullptr;
      const double* r1 = rowIn && j + 1 >= 0 && j + 1 < g.ny ? g.v.data() + static_cast<size_t>(j + 1) * g.nx : nullptr;
      for (size_t k = 0; k < n; ++k)
      {
         double gv = 0.0;
         const double fx = (xs[k] - t.ox - dz * t.sx - g.x0) / g.h, ix = std::floor(fx);
         if (rowIn && ix >= -1 && ix < g.nx)
         {
            const int32_t i = static_cast<int32_t>(ix);
            const double tx = fx - ix;
            const bool c0 = i >= 0 && i < g.nx, c1 = i + 1 >= 0 && i + 1 < g.nx;
            const double v00 = r0 && c0 ? r0[i] : 0.0, v10 = r0 && c1 ? r0[i + 1] : 0.0;
            const double v01 = r1 && c0 ? r1[i] : 0.0, v11 = r1 && c1 ? r1[i + 1] : 0.0;
            const double a = v00 + (v10 - v00) * tx;
            const double b = v01 + (v11 - v01) * tx;
            gv = a + (b - a) * ty;
         }
         out[k] += t.scale * gv * d;
      }
   }
}

double ClockMapView::Clock(int st, double x, double y, double z) const
{
   const MapClock& c = s[static_cast<size_t>(st)];
   return Eval(c.total, x, y, z, c.totalC);
}

double ClockMapView::Rate(int st, double x, double y, double z) const
{
   const MapClock& c = s[static_cast<size_t>(st)];
   return Eval(c.rate, x, y, z, c.rateC);
}

double ClockMapView::ClockAt(int st, double x, double y, double z, double t) const
{
   const MapClock& c = s[static_cast<size_t>(st)];
   return Clock(st, x, y, z) + Rate(st, x, y, z) * (t - c.tOpen);
}

MapClock ClockMapView::SliceAt(int st, double z) const
{
   MapClock c = s[static_cast<size_t>(st)];
   auto cut = [&](MapField& f) {
      f.erase(std::remove_if(f.begin(), f.end(), [&](const MapTerm& t) {
                 return t.depth >= 0 && depths[static_cast<size_t>(t.depth)].At(z) == 0.0;
              }), f.end());
   };
   cut(c.total);
   cut(c.rate);
   cut(c.bleachTotal);
   cut(c.bleachRate);
   for (MapField& f : c.bound)
      cut(f);
   for (MapStep& p : c.steps)
      cut(p.field);
   return c;
}

double ClockMapView::Hazard(int st, double x, double y, double z, double t) const
{
   return HazardOf(s[static_cast<size_t>(st)], x, y, z, t);
}

double ClockMapView::HazardOf(const MapClock& c, double x, double y, double z, double t) const
{
   double H = 0;
   for (const MapStep& p : c.steps)
   {
      if (!(t > p.t0))
         break;
      const double inc = Eval(p.field, x, y, z, p.c);
      H += t >= p.t1 ? inc : inc * ((t - p.t0) / (p.t1 - p.t0));
   }
   if (t > c.tOpen)
      H += Eval(c.rate, x, y, z, c.rateC) * (t - c.tOpen);
   return H;
}

void ClockMapView::Encode()
{
   std::vector<double>& b = buffer;
   b.clear();
   b.push_back(ISC_CLOCK_MAP_FORMAT);
   b.push_back(static_cast<double>(grids.size()));
   b.push_back(static_cast<double>(depths.size()));
   for (const MapGrid& g : grids)
   {
      b.push_back(g.x0);
      b.push_back(g.y0);
      b.push_back(g.h);
      b.push_back(g.nx);
      b.push_back(g.ny);
      b.insert(b.end(), g.v.begin(), g.v.end());
   }
   for (const MapDepth& d : depths)
   {
      b.push_back(d.z0);
      b.push_back(d.dz);
      b.push_back(static_cast<double>(d.v.size()));
      b.insert(b.end(), d.v.begin(), d.v.end());
   }
   auto field = [&](const MapField& f) {
      b.push_back(static_cast<double>(f.size()));
      for (const MapTerm& t : f)
      {
         const double v[ISC_CLOCK_TERM] = { static_cast<double>(t.grid), static_cast<double>(t.depth), t.ox, t.oy, t.zp,
                                            t.sx, t.sy, t.scale };
         b.insert(b.end(), v, v + ISC_CLOCK_TERM);
      }
   };
   for (const MapClock& c : s)
   {
      b.push_back(c.mode);
      b.push_back(static_cast<double>(c.epochs.size()));
      for (const MapEpoch& e : c.epochs)
      {
         b.push_back(e.tStart);
         b.insert(b.end(), e.kin, e.kin + ISC_KIN_COUNT);
      }
      b.push_back(static_cast<double>(c.bound.size()));
      for (const MapField& f : c.bound)
         field(f);
      field(c.total);
      b.push_back(c.totalC);
      field(c.rate);
      b.push_back(c.rateC);
      b.push_back(c.tOpen);
      b.push_back(static_cast<double>(c.steps.size()));
      for (const MapStep& p : c.steps)
      {
         b.push_back(p.t0);
         b.push_back(p.t1);
         b.push_back(p.c);
         field(p.field);
      }
      field(c.bleachTotal);
      field(c.bleachRate);
   }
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

bool LightHistory::LabelsOf(Chapter& c, const ScopeSpec& cur, const std::string& curKey, std::string& err)
{
   if (c.labels && c.labelsKey == curKey)
      return true;
   auto labels = std::make_shared<std::vector<LabelPhysics>>();
   if (!ScopeEnvLabels(cur, c.lit ? c.refEnv : c.env, *labels, err))
      return false;
   c.labels = labels;
   c.labelsKey = curKey;
   return true;
}

std::shared_ptr<const ClockMapView> LightHistory::BuildMap(const ScopeSpec& cur, const LightState& light, double x0,
                                                           double y0, double x1, double y1, double z0, double z1,
                                                           std::string& err)
{
   std::lock_guard<std::mutex> g(mutex_);
   return Build(cur, light, x0, y0, x1, y1, z0, z1, err);
}

std::shared_ptr<const ClockMapView> LightHistory::Build(const ScopeSpec& cur, const LightState& light, double x0,
                                                        double y0, double x1, double y1, double z0, double z1,
                                                        std::string& err)
{
   if (light.lit && !light.ex)
   {
      err = "a lit light without its excitation";
      return nullptr;
   }
   z0 = std::max(z0, -2.0);
   z1 = std::min(z1, 20.0);
   if (!(z1 >= z0))
      z1 = z0;

   // The chapters the movie sees: the history's, the last with the light's reference if the light makes it lit, or a
   // new one the light starts.
   const bool sameChapter = !chapters_.empty() && SameChapter(chapters_.back(), light);
   std::vector<Chapter*> chs;
   for (Chapter& c : chapters_)
      chs.push_back(&c);
   Chapter virt;
   if (!sameChapter)
   {
      virt.tStart = T_;
      virt.envKey = light.envKey;
      virt.env = light.env;
      if (light.lit)
         SetReference(virt, light);
      chs.push_back(&virt);
   }
   else if (light.lit && !chapters_.back().lit)
   {
      virt = chapters_.back();   // a dark chapter: no grid
      SetReference(virt, light);
      chs.back() = &virt;
   }
   const size_t lightCh = chs.size() - 1;
   const Chapter& lc = *chs[lightCh];
   const double mag = light.lit ? light.total / lc.refTotal : 0.0;
   const bool extends = haveOpen_ && sameChapter && open_.chapter == lightCh && open_.lit == light.lit &&
                        (!light.lit || (open_.mag == mag && SamePoses(lc, open_.poses, light.poses)));

   // The memo.
   const KineticEnv curEnv = ScopeKineticEnv(cur);
   std::string curKey = "sp" + Num(ScopeSpecGet(cur, "specimen")) + ";";
   for (const auto& kv : curEnv)
      curKey += kv.first + '=' + Num(kv.second) + ';';
   std::string key = Num(static_cast<double>(version_)) + "|" + (extends ? std::string("x") : Num(T_)) + "|" + curKey +
                     "|" + Num(x0) + "," + Num(y0) + "," + Num(x1) + "," + Num(y1) + "," + Num(z0) + "," + Num(z1) +
                     "|" + (light.lit ? "L" : "D") + light.envKey + "|" + light.lightKey + "|" + Num(light.total);
   // (A light that extends the open record -- its poses within the pose tolerance of the record's -- makes the map
   // from the record's own footprints, whatever its poses: they are not in the key then. 2026-11-29: a field that
   // creeps under drift had a new key, a new map and new mean-field entries on it every frame.)
   if (!extends)
      for (const LightPose& p : light.poses)
         key += "|" + Num(p.ax) + "," + Num(p.ay) + "," + Num(p.pivot) + "," + Num(p.x0) + "," + Num(p.y0) + "," +
                Num(p.x1) + "," + Num(p.y1) + "," + Num(p.w);
   for (const auto& e : memo_)
      if (e.second && e.first == key)
         return e.second;

   // The labels: the current spec's, and each chapter's light's under it.
   auto tLh = TimingClock::now();
   std::vector<LabelPhysics> curLabels;
   if (!ScopeEnvLabels(cur, curEnv, curLabels, err))
      return nullptr;
   for (Chapter* c : chs)
      if (!LabelsOf(*c, cur, curKey, err))
         return nullptr;
   const std::vector<int> mounted = ScopeMountedStructures(cur);
   TimingLog("lh.map-labels", TimingSince(tLh));
   tLh = TimingClock::now();

   // The records: the closed ones (the open one too when the light is another), and the rate's.
   std::vector<const Record*> closed;
   for (const Record& r : recent_)
      closed.push_back(&r);
   Record rateRec;
   const Record* rate = nullptr;
   double tOpen = T_;
   if (extends)
   {
      if (open_.lit)
         rate = &open_;
      tOpen = open_.t0;
   }
   else
   {
      if (haveOpen_)
         closed.push_back(&open_);   // its t1 is T
      if (light.lit)
      {
         rateRec.t0 = T_;
         rateRec.t1 = T_;
         rateRec.chapter = lightCh;
         rateRec.lit = true;
         rateRec.mag = mag;
         rateRec.poses = light.poses;
         rateRec.fps = MakeFootprints(lc, light.poses);
         rate = &rateRec;
      }
   }

   TimingLog("lh.map-footprints", TimingSince(tLh));
   tLh = TimingClock::now();
   auto view = std::make_shared<ClockMapView>();
   ClockMapView& m = *view;
   static std::atomic<uint64_t> serials{ 0 };
   m.serial = ++serials;
   m.T = T_;
   m.s.assign(ISC_STRUCT_COUNT, MapClock());

   // The grids, each once: a chapter's merged G (and G2), a record's footprint (and its square), over the box in the
   // chapter's coordinates.
   auto nodeRect = [&](const Chapter& c, int cj, long& ia, long& ja, long& ib, long& jb) {
      const Chapter::Comp& q = c.comps[static_cast<size_t>(cj)];
      double ua = x0, ub = x1, wa = y0, wb = y1;
      if (q.sheared)
      {
         ua = std::min(x0 - z0 * q.sx, x0 - z1 * q.sx);
         ub = std::max(x1 - z0 * q.sx, x1 - z1 * q.sx);
         wa = std::min(y0 - z0 * q.sy, y0 - z1 * q.sy);
         wb = std::max(y1 - z0 * q.sy, y1 - z1 * q.sy);
      }
      ia = NodeAtOrBelow(ua, c.h) - 1;
      ib = NodeAtOrAbove(ub, c.h) + 1;
      ja = NodeAtOrBelow(wa, c.h) - 1;
      jb = NodeAtOrAbove(wb, c.h) + 1;
   };
   std::map<std::pair<const void*, int>, int32_t> gridOf;
   auto chapterGrid = [&](const Chapter& c, int cj, bool sq) -> int32_t {
      const SparseGrid& grid = c.grids[static_cast<size_t>(cj)];
      const std::pair<const void*, int> k(&grid, sq ? 1 : 0);
      auto it = gridOf.find(k);
      if (it != gridOf.end())
         return it->second;
      int32_t idx = -1;
      long ia, ja, ib, jb;
      nodeRect(c, cj, ia, ja, ib, jb);
      ia = std::max(ia, grid.i0);
      ja = std::max(ja, grid.j0);
      ib = std::min(ib, grid.i1);
      jb = std::min(jb, grid.j1);
      if (!grid.Empty() && ib >= ia && jb >= ja)
      {
         MapGrid gr;
         gr.x0 = NodeAt(ia, c.h);
         gr.y0 = NodeAt(ja, c.h);
         gr.h = c.h;
         gr.nx = static_cast<int32_t>(ib - ia + 1);
         gr.ny = static_cast<int32_t>(jb - ja + 1);
         gr.v.resize(static_cast<size_t>(gr.nx) * gr.ny);
         for (long j = ja; j <= jb; ++j)
            for (long i = ia; i <= ib; ++i)
               gr.v[static_cast<size_t>(j - ja) * gr.nx + static_cast<size_t>(i - ia)] =
                  sq ? grid.G2(i, j) : grid.G(i, j);
         idx = static_cast<int32_t>(m.grids.size());
         m.grids.push_back(std::move(gr));
      }
      gridOf[k] = idx;
      return idx;
   };
   // A footprint of component cj of chapter c over the box, once per map (a record's; a maps' plane's, which every
   // record at one stage place shares).
   auto footGrid = [&](const Footprint& f, const Chapter& c, int cj, bool sq) -> int32_t {
      const std::pair<const void*, int> k(&f, sq ? 1 : 0);
      auto it = gridOf.find(k);
      if (it != gridOf.end())
         return it->second;
      int32_t idx = -1;
      long ia, ja, ib, jb;
      nodeRect(c, cj, ia, ja, ib, jb);
      ia = std::max(ia, f.i0);
      ja = std::max(ja, f.j0);
      ib = std::min(ib, f.i0 + f.nx - 1);
      jb = std::min(jb, f.j0 + f.ny - 1);
      if (f.nx && f.ny && ib >= ia && jb >= ja)
      {
         MapGrid gr;
         gr.x0 = NodeAt(ia, c.h);
         gr.y0 = NodeAt(ja, c.h);
         gr.h = c.h;
         gr.nx = static_cast<int32_t>(ib - ia + 1);
         gr.ny = static_cast<int32_t>(jb - ja + 1);
         gr.v.resize(static_cast<size_t>(gr.nx) * gr.ny);
         for (long j = ja; j <= jb; ++j)
            for (long i = ia; i <= ib; ++i)
            {
               const double v = f.v[static_cast<size_t>(j - f.j0) * f.nx + static_cast<size_t>(i - f.i0)];
               gr.v[static_cast<size_t>(j - ja) * gr.nx + static_cast<size_t>(i - ia)] = sq ? v * v : v;
            }
         idx = static_cast<int32_t>(m.grids.size());
         m.grids.push_back(std::move(gr));
      }
      gridOf[k] = idx;
      return idx;
   };
   auto recordGrid = [&](const Record& r, int cj, bool sq) -> int32_t {
      if (static_cast<size_t>(cj) >= r.fps.size() || !r.fps[static_cast<size_t>(cj)])
         return -1;
      return footGrid(*r.fps[static_cast<size_t>(cj)], *chs[r.chapter], cj, sq);
   };
   // A chapter's component with its closed records folded in (2026-11-13; DOSE: only the dose counts, not when each
   // record's light came): its merged G plus each lit record's footprint x mag x dt, node by node, in time order -- the
   // sum of the separate terms (G's and each record's) up to the additions' order, as one grid. The records stay apart
   // in the history (PALM's activation steps). -1: nothing there.
   // (a group's fold is the same for every structure that folds the same chapters)
   std::map<std::pair<std::vector<size_t>, int>, int32_t> foldedOf;
   // (group: the chapters folded, in time order -- ci alone, or with the later ones of the same light, a maps' focus
   // visited again; each one's closed records are the run [rb, re) of its entry in runs.)
   auto foldedGrid = [&](const std::vector<size_t>& group, const std::vector<std::pair<size_t, size_t>>& runs,
                         int cj) -> int32_t {
      const size_t ci = group.front();
      const auto fk = std::make_pair(group, cj);
      const auto fit = foldedOf.find(fk);
      if (fit != foldedOf.end())
         return fit->second;
      const int32_t made = [&]() -> int32_t {
      const Chapter& c = *chs[ci];
      std::vector<const SparseGrid*> gridsIn;
      for (size_t g : group)
      {
         const Chapter& gc = *chs[g];
         if (static_cast<size_t>(cj) < gc.grids.size() && !gc.grids[static_cast<size_t>(cj)].Empty())
            gridsIn.push_back(&gc.grids[static_cast<size_t>(cj)]);
      }
      long ea = 0, eb = -1, fa = 0, fb = -1;
      bool any = false;
      auto cover = [&](long i0, long j0, long i1, long j1) {
         if (!any)
         {
            ea = i0, eb = i1, fa = j0, fb = j1;
            any = true;
            return;
         }
         ea = std::min(ea, i0), eb = std::max(eb, i1), fa = std::min(fa, j0), fb = std::max(fb, j1);
      };
      for (const SparseGrid* grid : gridsIn)
         cover(grid->i0, grid->j0, grid->i1, grid->j1);
      std::vector<std::pair<const Footprint*, double>> recs;
      for (size_t gi = 0; gi < group.size(); ++gi)
      for (size_t k = runs[group[gi]].first; k < runs[group[gi]].second; ++k)
      {
         const Record& r = *closed[k];
         if (!r.lit || static_cast<size_t>(cj) >= r.fps.size() || !r.fps[static_cast<size_t>(cj)])
            continue;
         const Footprint& f = *r.fps[static_cast<size_t>(cj)];
         if (!f.nx || !f.ny)
            continue;
         recs.push_back({ &f, r.mag * (r.t1 - r.t0) });
         cover(f.i0, f.j0, f.i0 + f.nx - 1, f.j0 + f.ny - 1);
      }
      if (!any)
         return -1;
      long ia, ja, ib, jb;
      nodeRect(c, cj, ia, ja, ib, jb);
      ia = std::max(ia, ea);
      ja = std::max(ja, fa);
      ib = std::min(ib, eb);
      jb = std::min(jb, fb);
      if (!(ib >= ia && jb >= ja))
         return -1;
      MapGrid gr;
      gr.x0 = NodeAt(ia, c.h);
      gr.y0 = NodeAt(ja, c.h);
      gr.h = c.h;
      gr.nx = static_cast<int32_t>(ib - ia + 1);
      gr.ny = static_cast<int32_t>(jb - ja + 1);
      gr.v.assign(static_cast<size_t>(gr.nx) * gr.ny, 0.0);
      for (long j = ja; j <= jb; ++j)
         for (long i = ia; i <= ib; ++i)
         {
            double v = 0.0;
            for (const SparseGrid* grid : gridsIn)
               v += grid->G(i, j);
            for (const auto& fr : recs)
            {
               const Footprint& f = *fr.first;
               if (i >= f.i0 && i < f.i0 + f.nx && j >= f.j0 && j < f.j0 + f.ny)
                  v += fr.second * f.v[static_cast<size_t>(j - f.j0) * f.nx + static_cast<size_t>(i - f.i0)];
            }
            gr.v[static_cast<size_t>(j - ja) * gr.nx + static_cast<size_t>(i - ia)] = v;
         }
      const int32_t idx = static_cast<int32_t>(m.grids.size());
      m.grids.push_back(std::move(gr));
      return idx;
      }();
      foldedOf[fk] = made;
      return made;
   };
   // TIRF's depth factor of a structure's main (or pre) state in a chapter's component (and its square), on
   // kLightDepthStepUm.
   std::map<std::pair<std::pair<const void*, int>, int>, int32_t> depthOf;
   auto depthFor = [&](const Chapter& c, int cj, int st, bool sq, bool pre = false) -> int32_t {
      const Excitation::Component& kc = c.ex->ComponentAt(cj);
      if (!c.lit || (!kc.tirf && !kc.depthTable))
         return -1;
      const auto k = std::make_pair(std::make_pair(static_cast<const void*>(&c.comps[static_cast<size_t>(cj)]), st),
                                    (sq ? 1 : 0) + (pre ? 2 : 0));
      auto it = depthOf.find(k);
      if (it != depthOf.end())
         return it->second;
      ExcitationShares sh;
      double dMax = 0;
      const LabelPhysics& C = (*c.labels)[static_cast<size_t>(st)];
      for (const StatePhysics::LineShare& l : (pre ? C.pre : C.main).lineShares)
      {
         sh.push_back({ l.nm, l.share });
         dMax = std::max(dMax, c.ex->ComponentDecayUm(cj, l.nm));
      }
      MapDepth d;
      d.z0 = 0;
      d.dz = kLightDepthStepUm;
      // TIRF: 30 decay lengths; a map plane's tent: to its upper end (then its last value carries on).
      const double top = std::max(kLightDepthStepUm, std::min(std::max(z1, 0.0) + kLightDepthStepUm,
                                                              kc.depthTable ? c.ex->ComponentDepthTopUm(cj) : 30.0 * dMax));
      const size_t n = static_cast<size_t>(std::ceil(top / d.dz)) + 1;
      if (c.depthKey != c.labelsKey)
      {
         c.depthMemo.clear();
         c.depthKey = c.labelsKey;
      }
      const std::array<long, 4> mk = { static_cast<long>(cj), static_cast<long>(st), (sq ? 1L : 0L) + (pre ? 2L : 0L),
                                       static_cast<long>(n) };
      auto kept = c.depthMemo.find(mk);
      if (kept != c.depthMemo.end())
      {
         const Chapter::KeptDepth& kd = kept->second;
         d.v.assign(n, 0.0);
         std::copy(kd.mid.begin(), kd.mid.end(), d.v.begin() + static_cast<long>(kd.lead));
         if (!kd.mid.empty())
            std::fill(d.v.begin() + static_cast<long>(kd.lead + kd.mid.size()), d.v.end(), kd.mid.back());
      }
      else
      {
         for (size_t i = 0; i < n; ++i)
         {
            const double v = c.ex->ComponentDepth(cj, static_cast<double>(i) * d.dz, sh);
            d.v.push_back(sq ? v * v : v);
         }
         if (c.depthMemo.size() < 4096)
         {
            Chapter::KeptDepth kd;
            size_t a = 0, b = n;
            while (a < n && d.v[a] == 0.0)
               ++a;
            while (b > a + 1 && d.v[b - 1] == d.v[b - 2])
               --b;
            kd.lead = a;
            kd.mid.assign(d.v.begin() + static_cast<long>(a), d.v.begin() + static_cast<long>(std::max(a, b)));
            c.depthMemo[mk] = std::move(kd);
         }
      }
      const int32_t idx = static_cast<int32_t>(m.depths.size());
      m.depths.push_back(std::move(d));
      depthOf[k] = idx;
      return idx;
   };

   // BFP maps (CSLM, ...): every focus step is a chapter of ~25 planes, each a footprint x its tent in z, and the
   // chapters at one stage place share the footprints (MakeFootprint's memo). A field's terms over them are then
   // sum_c scale_c w_c F_k(x, y) d_ck(z) = F_k(x, y) x sum_c scale_c w_c d_ck(z): one term per footprint with the
   // summed depth table (the tables are samples on one grid, kLightDepthStepUm from 0, read linearly: the same sum),
   // however many foci were visited (2026-11-29: 25 terms and a grid per focus in every map before). A chapter
   // takes part while its grids are footprints x weights alone (SparseGrid::held, no chunk written).
   auto planeChapter = [&](const Chapter& c) {
      if (!kLightFoldDose || !c.lit || !c.ex || !c.ex->Mapped() || c.comps.empty())
         return false;
      for (size_t j = 0; j < c.comps.size(); ++j)
         if (!c.ex->ComponentAt(static_cast<int>(j)).depthTable || (j < c.grids.size() && !c.grids[j].chunks.empty()))
            return false;
      return true;
   };
   struct PlaneSum
   {
      const Footprint* f = nullptr;
      const Chapter* c = nullptr;
      int cj = 0, key = 0;
      std::vector<double> v;   // the summed depth table (its last value carries on)
   };
   auto addPlane = [&](std::vector<PlaneSum>& ps, const Footprint* f, const Chapter& c, int cj, int key, int32_t depth,
                       double scale) {
      if (!f || !f->nx || !f->ny || depth < 0 || scale == 0.0)
         return;
      const std::vector<double>& d = m.depths[static_cast<size_t>(depth)].v;
      if (d.empty())
         return;
      const Chapter::Comp& q = c.comps[static_cast<size_t>(cj)];
      PlaneSum* p = nullptr;
      for (PlaneSum& o : ps)
      {
         const Chapter::Comp& oq = o.c->comps[static_cast<size_t>(o.cj)];
         if (o.f == f && o.key == key && o.c->h == c.h && oq.sx == q.sx && oq.sy == q.sy)
         {
            p = &o;
            break;
         }
      }
      if (!p)
      {
         PlaneSum n;
         n.f = f;
         n.c = &c;
         n.cj = cj;
         n.key = key;
         n.v.assign(d.size(), 0.0);
         ps.push_back(std::move(n));
         p = &ps.back();
      }
      if (p->v.size() < d.size())
         p->v.resize(d.size(), p->v.back());
      for (size_t i = 0; i < p->v.size(); ++i)
         p->v[i] += scale * (i < d.size() ? d[i] : d.back());
   };
   auto emitPlanes = [&](std::vector<PlaneSum>& ps, const std::function<void(const MapTerm&, int)>& out) {
      for (PlaneSum& p : ps)
      {
         const int32_t gi = footGrid(*p.f, *p.c, p.cj, false);
         if (gi < 0)
            continue;
         MapDepth d;
         d.z0 = 0;
         d.dz = kLightDepthStepUm;
         d.v = std::move(p.v);
         MapTerm t;
         t.grid = gi;
         t.depth = static_cast<int32_t>(m.depths.size());
         m.depths.push_back(std::move(d));
         t.sx = p.c->comps[static_cast<size_t>(p.cj)].sx;
         t.sy = p.c->comps[static_cast<size_t>(p.cj)].sy;
         t.scale = 1.0;
         out(t, p.key);
      }
   };
   // (planeTerms: a plane chapter's contributions to ps, its merged footprints and its closed records [rb, re).)
   auto planeTerms = [&](std::vector<PlaneSum>& ps, const Chapter& c, int cj, int key, int32_t depth, double scale,
                         size_t rb, size_t re) {
      if (static_cast<size_t>(cj) < c.grids.size())
         for (const SparseGrid::Held& h : c.grids[static_cast<size_t>(cj)].held)
            addPlane(ps, h.f.get(), c, cj, key, depth, scale * h.a);
      for (size_t k = rb; k < re; ++k)
      {
         const Record& r = *closed[k];
         if (r.lit && static_cast<size_t>(cj) < r.fps.size() && r.fps[static_cast<size_t>(cj)])
            addPlane(ps, r.fps[static_cast<size_t>(cj)].get(), c, cj, key, depth, scale * (r.mag * (r.t1 - r.t0)));
      }
   };
   std::vector<std::pair<size_t, size_t>> runs(chs.size(), { 0, 0 });   // each chapter's closed records
   for (size_t k = 0; k < closed.size();)
   {
      size_t e = k;
      while (e < closed.size() && closed[e]->chapter == closed[k]->chapter)
         ++e;
      runs[closed[k]->chapter] = { k, e };
      k = e;
   }

   for (int st = 0; st < ISC_STRUCT_COUNT; ++st)
   {
      MapClock& mc = m.s[static_cast<size_t>(st)];
      const LabelPhysics& L = curLabels[static_cast<size_t>(st)];
      const bool on = !L.off && std::find(mounted.begin(), mounted.end(), st) != mounted.end();
      mc.tOpen = tOpen;
      auto labelOf = [&](size_t ci) -> const LabelPhysics& { return (*chs[ci]->labels)[static_cast<size_t>(st)]; };
      if (!on || L.mode == MODE_DNA_PAINT || (L.mode != MODE_DSTORM && L.mode != MODE_WIDEFIELD && L.mode != MODE_PALM))
      {
         // GLOBAL: T and the chapters' rows (an off target: its own).
         mc.mode = ISC_CLOCK_GLOBAL;
         mc.rateC = 1;
         if (!on)
         {
            MapEpoch e;
            KinOf(L, e.kin);
            mc.epochs.push_back(e);
            continue;
         }
         for (size_t ci = 0; ci < chs.size(); ++ci)
         {
            MapEpoch e;
            e.tStart = mc.epochs.empty() ? 0.0 : chs[ci]->tStart;
            e.chapter = static_cast<int>(ci);
            KinOf(labelOf(ci), e.kin);
            if (mc.epochs.empty() || !SameKin(e.kin, mc.epochs.back().kin))
               mc.epochs.push_back(e);
         }
         continue;
      }
      if (L.mode != MODE_PALM)
      {
         // DOSE: epochs of the lit chapters that excite the structure, equal rows in one.
         mc.mode = ISC_CLOCK_DOSE;
         std::vector<int> epochOf(chs.size(), -1);
         for (size_t ci = 0; ci < chs.size(); ++ci)
         {
            const LabelPhysics& C = labelOf(ci);
            if (!chs[ci]->lit || !C.main.emits || !(C.main.excitationPerSec > 0))
               continue;
            MapEpoch e;
            KinOf(C, e.kin);
            if (mc.epochs.empty() || !SameKin(e.kin, mc.epochs.back().kin))
            {
               e.tStart = mc.epochs.empty() ? 0.0 : chs[ci]->tStart;
               e.xRef = C.main.excitationPerSec;
               e.chapter = static_cast<int>(ci);
               mc.epochs.push_back(e);
            }
            epochOf[ci] = static_cast<int>(mc.epochs.size()) - 1;
         }
         if (mc.epochs.empty())
         {
            MapEpoch e;
            KinOf(L, e.kin);
            mc.epochs.push_back(e);
         }
         // A term per merged grid and record (and component), in time order (each epoch's bound is the terms before
         // it).
         auto term = [&](size_t ci, int cj, int32_t grid, double factor) {
            const Chapter& c = *chs[ci];
            const Chapter::Comp& q = c.comps[static_cast<size_t>(cj)];
            const double dscale = labelOf(ci).main.excitationPerSec / mc.epochs[static_cast<size_t>(epochOf[ci])].xRef;
            MapTerm t;
            t.grid = grid;
            t.depth = depthFor(c, cj, st, false);
            t.sx = q.sx;
            t.sy = q.sy;
            t.scale = q.F * dscale * factor;
            return t;
         };
         std::vector<int> termEpoch;
         size_t ri = 0;
         std::vector<char> foldedInto(chs.size(), 0);
         std::vector<PlaneSum> planes;
         for (size_t ci = 0; ci < chs.size(); ++ci)
         {
            const bool counts = epochOf[ci] >= 0;
            const int nc = static_cast<int>(chs[ci]->comps.size());
            if (kLightFoldDose && foldedInto[ci])
            {
               while (ri < closed.size() && closed[ri]->chapter == ci)
                  ++ri;
               continue;   // (in an earlier chapter's terms)
            }
            if (counts && planeChapter(*chs[ci]))
            {
               // A maps' chapter of footprints: into the planes' sums, by epoch.
               for (int cj = 0; cj < nc; ++cj)
               {
                  const MapTerm t0 = term(ci, cj, -1, 1.0);
                  planeTerms(planes, *chs[ci], cj, epochOf[ci], t0.depth, t0.scale, runs[ci].first, runs[ci].second);
               }
               while (ri < closed.size() && closed[ri]->chapter == ci)
                  ++ri;
               continue;
            }
            if (counts && kLightFoldDose)
            {
               // One term per component: the merged grid and the closed records folded (a SIM focus scrub had made
               // 6 terms per focus visited, ~100 in every later map's every tile x band).
               size_t re = ri;
               while (re < closed.size() && closed[re]->chapter == ci)
                  ++re;
               // A maps' chapter: with the later chapters of the same light and epoch (a focus visited again).
               std::vector<size_t> group(1, ci);
               if (chs[ci]->ex && chs[ci]->ex->Mapped())
                  for (size_t cg = ci + 1; cg < chs.size(); ++cg)
                     if (epochOf[cg] == epochOf[ci] && chs[cg]->lit && chs[cg]->lightKey == chs[ci]->lightKey &&
                         chs[cg]->envKey == chs[ci]->envKey && chs[cg]->h == chs[ci]->h &&
                         chs[cg]->refTotal == chs[ci]->refTotal && chs[cg]->comps.size() == chs[ci]->comps.size() &&
                         !planeChapter(*chs[cg]))
                     {
                        group.push_back(cg);
                        foldedInto[cg] = 1;
                     }
               for (int cj = 0; cj < nc; ++cj)
               {
                  const int32_t gi = foldedGrid(group, runs, cj);
                  if (gi >= 0)
                  {
                     mc.total.push_back(term(ci, cj, gi, 1.0));
                     termEpoch.push_back(epochOf[ci]);
                  }
               }
               ri = re;
               continue;
            }
            if (counts)
               for (int cj = 0; cj < nc; ++cj)
               {
                  const int32_t gi = chapterGrid(*chs[ci], cj, false);
                  if (gi >= 0)
                  {
                     mc.total.push_back(term(ci, cj, gi, 1.0));
                     termEpoch.push_back(epochOf[ci]);
                  }
               }
            for (; ri < closed.size() && closed[ri]->chapter == ci; ++ri)
            {
               const Record& r = *closed[ri];
               if (!counts || !r.lit)
                  continue;
               for (int cj = 0; cj < nc; ++cj)
               {
                  const int32_t gi = recordGrid(r, cj, false);
                  if (gi >= 0)
                  {
                     mc.total.push_back(term(ci, cj, gi, r.mag * (r.t1 - r.t0)));
                     termEpoch.push_back(epochOf[ci]);
                  }
               }
            }
         }
         emitPlanes(planes, [&](const MapTerm& t, int epoch) {
            mc.total.push_back(t);
            termEpoch.push_back(epoch);
         });
         for (size_t e = 1; e < mc.epochs.size(); ++e)
         {
            MapField b;
            for (size_t k = 0; k < mc.total.size(); ++k)
               if (termEpoch[k] < static_cast<int>(e))
                  b.push_back(mc.total[k]);
            mc.bound.push_back(std::move(b));
         }
         if (rate && epochOf[rate->chapter] >= 0)
            for (int cj = 0; cj < static_cast<int>(chs[rate->chapter]->comps.size()); ++cj)
            {
               const int32_t gi = recordGrid(*rate, cj, false);
               if (gi >= 0)
                  mc.rate.push_back(term(rate->chapter, cj, gi, rate->mag));
            }
         continue;
      }
      // ACTIVATION (PALM): the hazard's steps and rate; blinks in T with the chapters' rows (their activation rates
      // unused).
      mc.mode = ISC_CLOCK_ACTIVATION;
      for (size_t ci = 0; ci < chs.size(); ++ci)
      {
         MapEpoch e;
         e.tStart = mc.epochs.empty() ? 0.0 : chs[ci]->tStart;
         e.chapter = static_cast<int>(ci);
         KinOf(labelOf(ci), e.kin);
         if (mc.epochs.empty() || !SameKin(e.kin, mc.epochs.back().kin, ISC_KIN_ON_SEC))
            mc.epochs.push_back(e);
      }
      auto lightTerms = [&](size_t ci, int cj, int32_t g1, int32_t g2, double a, MapField& f) {
         const Chapter& c = *chs[ci];
         const LabelPhysics& C = labelOf(ci);
         if (!c.lit)
            return;
         const Chapter::Comp& q = c.comps[static_cast<size_t>(cj)];
         if (C.actLin != 0 && g1 >= 0)
         {
            MapTerm t;
            t.grid = g1;
            t.depth = depthFor(c, cj, st, false);
            t.sx = q.sx;
            t.sy = q.sy;
            t.scale = C.actLin * q.F * a;
            f.push_back(t);
         }
         if (C.actQuad != 0 && g2 >= 0)
         {
            MapTerm t;
            t.grid = g2;
            t.depth = depthFor(c, cj, st, true);
            t.sx = q.sx;
            t.sy = q.sy;
            t.scale = C.actQuad * (q.F * q.F) * (a * a);
            f.push_back(t);
         }
      };
      double mergedSec = 0;
      for (Chapter* c : chs)
         mergedSec += c->mergedSec;
      if (mergedSec > 0)
      {
         MapStep p;
         p.t0 = 0;
         p.t1 = closed.empty() ? tOpen : closed.front()->t0;
         for (size_t ci = 0; ci < chs.size(); ++ci)
         {
            const Chapter& c = *chs[ci];
            p.c += labelOf(ci).actSpont * c.mergedSec;
            for (int cj = 0; cj < static_cast<int>(c.comps.size()); ++cj)
               if (!c.grids[static_cast<size_t>(cj)].Empty())
               {
                  // G and G2 hold mag and mag^2 already.
                  const LabelPhysics& C = labelOf(ci);
                  const int32_t g1 = C.actLin != 0 ? chapterGrid(c, cj, false) : -1;
                  const int32_t g2 = C.actQuad != 0 ? chapterGrid(c, cj, true) : -1;
                  lightTerms(ci, cj, g1, g2, 1.0, p.field);
               }
         }
         if (p.t1 > p.t0)
            mc.steps.push_back(std::move(p));
      }
      for (const Record* rp : closed)
      {
         const Record& r = *rp;
         const LabelPhysics& C = labelOf(r.chapter);
         MapStep p;
         p.t0 = r.t0;
         p.t1 = r.t1;
         const double dt = r.t1 - r.t0;
         p.c = C.actSpont * dt;
         if (r.lit)
         {
            // lin x mag dt, quad x mag^2 dt over the footprint and its square, per component.
            const Chapter& c = *chs[r.chapter];
            for (int cj = 0; cj < static_cast<int>(c.comps.size()); ++cj)
            {
               const int32_t g1 = C.actLin != 0 ? recordGrid(r, cj, false) : -1;
               const int32_t g2 = C.actQuad != 0 ? recordGrid(r, cj, true) : -1;
               const Chapter::Comp& q = c.comps[static_cast<size_t>(cj)];
               if (g1 >= 0)
               {
                  MapTerm t;
                  t.grid = g1;
                  t.depth = depthFor(c, cj, st, false);
                  t.sx = q.sx;
                  t.sy = q.sy;
                  t.scale = C.actLin * q.F * r.mag * dt;
                  p.field.push_back(t);
               }
               if (g2 >= 0)
               {
                  MapTerm t;
                  t.grid = g2;
                  t.depth = depthFor(c, cj, st, true);
                  t.sx = q.sx;
                  t.sy = q.sy;
                  t.scale = C.actQuad * (q.F * q.F) * (r.mag * r.mag) * dt;
                  p.field.push_back(t);
               }
            }
         }
         mc.steps.push_back(std::move(p));
      }
      const size_t rci = rate ? rate->chapter : lightCh;
      mc.rateC = labelOf(rci).actSpont;
      if (rate)
      {
         const LabelPhysics& C = labelOf(rate->chapter);
         for (int cj = 0; cj < static_cast<int>(chs[rate->chapter]->comps.size()); ++cj)
         {
            const int32_t g1 = C.actLin != 0 ? recordGrid(*rate, cj, false) : -1;
            const int32_t g2 = C.actQuad != 0 ? recordGrid(*rate, cj, true) : -1;
            lightTerms(rate->chapter, cj, g1, g2, rate->mag, mc.rate);
         }
      }
   }
   // Each epoch's labels, and the photon-budget bleach hazard of a WideField dye or a PALM pre state: per lit record
   // F x the state's emission at its light over the budget x mag x dt over its footprint (x the state's own depth
   // factor), the merged grids at mag dt already.
   for (int st = 0; st < ISC_STRUCT_COUNT; ++st)
   {
      MapClock& mc = m.s[static_cast<size_t>(st)];
      for (MapEpoch& e : mc.epochs)
         if (e.chapter >= 0)
            e.labels = chs[static_cast<size_t>(e.chapter)]->labels;
      const LabelPhysics& L = curLabels[static_cast<size_t>(st)];
      const bool on = !L.off && std::find(mounted.begin(), mounted.end(), st) != mounted.end();
      const bool pre = L.mode == MODE_PALM;
      if (!on || !(L.mode == MODE_WIDEFIELD || (pre && L.preState)))
         continue;
      auto lam = [&](size_t ci) {
         const LabelPhysics& C = (*chs[ci]->labels)[static_cast<size_t>(st)];
         const StatePhysics& sp = pre ? C.pre : C.main;
         const double budget = pre ? C.prePhotonBudget : C.photonBudget;
         return chs[ci]->lit && sp.emits && budget > 0 && sp.emissionPerSec > 0 ? sp.emissionPerSec / budget : 0.0;
      };
      auto term = [&](size_t ci, int cj, int32_t grid, double factor) {
         const Chapter& c = *chs[ci];
         const Chapter::Comp& q = c.comps[static_cast<size_t>(cj)];
         MapTerm t;
         t.grid = grid;
         t.depth = depthFor(c, cj, st, false, pre);
         t.sx = q.sx;
         t.sy = q.sy;
         t.scale = q.F * lam(ci) * factor;
         return t;
      };
      size_t ri = 0;
      std::vector<PlaneSum> planes;
      for (size_t ci = 0; ci < chs.size(); ++ci)
      {
         const bool counts = lam(ci) > 0;
         const int nc = static_cast<int>(chs[ci]->comps.size());
         if (counts && planeChapter(*chs[ci]))
         {
            for (int cj = 0; cj < nc; ++cj)
            {
               const MapTerm t0 = term(ci, cj, -1, 1.0);
               planeTerms(planes, *chs[ci], cj, 0, t0.depth, t0.scale, runs[ci].first, runs[ci].second);
            }
            while (ri < closed.size() && closed[ri]->chapter == ci)
               ++ri;
            continue;
         }
         if (counts)
            for (int cj = 0; cj < nc; ++cj)
            {
               const int32_t gi = chapterGrid(*chs[ci], cj, false);
               if (gi >= 0)
                  mc.bleachTotal.push_back(term(ci, cj, gi, 1.0));
            }
         for (; ri < closed.size() && closed[ri]->chapter == ci; ++ri)
         {
            const Record& r = *closed[ri];
            if (!counts || !r.lit)
               continue;
            for (int cj = 0; cj < nc; ++cj)
            {
               const int32_t gi = recordGrid(r, cj, false);
               if (gi >= 0)
                  mc.bleachTotal.push_back(term(ci, cj, gi, r.mag * (r.t1 - r.t0)));
            }
         }
      }
      emitPlanes(planes, [&](const MapTerm& t, int) { mc.bleachTotal.push_back(t); });
      if (rate && lam(rate->chapter) > 0)
         for (int cj = 0; cj < static_cast<int>(chs[rate->chapter]->comps.size()); ++cj)
         {
            const int32_t gi = recordGrid(*rate, cj, false);
            if (gi >= 0)
               mc.bleachRate.push_back(term(rate->chapter, cj, gi, rate->mag));
         }
   }
   TimingLog("lh.map-terms", TimingSince(tLh));
   tLh = TimingClock::now();
   m.Encode();
   TimingLog("lh.map-encode", TimingSince(tLh));
   memo_[1] = std::move(memo_[0]);
   memo_[0] = { key, view };
   return view;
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

size_t LightHistory::Bytes() const
{
   std::lock_guard<std::mutex> g(mutex_);
   size_t b = 0;
   auto fpBytes = [](const Record& r) {
      size_t n = 0;
      for (const auto& f : r.fps)
         n += f ? f->Bytes() : 0;
      return n;
   };
   for (const Chapter& c : chapters_)
   {
      b += sizeof(Chapter);
      for (const SparseGrid& g : c.grids)
         b += g.chunks.size() * (kChunkNodes * (sizeof(double) + sizeof(float)) + 64);
   }
   for (const Record& r : recent_)
      b += sizeof(Record) + fpBytes(r) + r.poses.size() * sizeof(LightPose);
   if (haveOpen_)
      b += sizeof(Record) + fpBytes(open_);
   for (const auto& e : memo_)
      if (e.second)
         b += e.second->buffer.capacity() * sizeof(double) * 2;   // the buffer and the grids it copies
   return b;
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
