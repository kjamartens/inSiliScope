// SPDX-License-Identifier: BSD-3-Clause
// The light history's clock map and a spec's light: LightHistory::BuildMap (the map of a movie that starts now: each
// structure's clock from the records, under the labels of the spec), LabelsOf, Bytes, and MakeLightState / LightPoseOf.
// Members and functions of lightfield/LightRecords.h, defined here because they need the labels (photons) and the
// spec's readers (ScopeLight.h). (Was in LightHistory.cpp until 2026-12-09; joins the orchestrator in phase 5.)
#include "lightfield/LightRecords.h"

#include "scope/ScopeLight.h"
#include "base/Parallel.h"
#include "base/Timing.h"
#include "photons/ClockMapView.h"
#include "photons/LabelPhysics.h"

#include "insiliscope/insiliscope.h"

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

// ---- the clock map ----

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

} // namespace sim
