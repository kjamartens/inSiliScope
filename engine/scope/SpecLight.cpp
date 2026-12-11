// SPDX-License-Identifier: BSD-3-Clause
// The light a spec asks for: its light preset (a library one or the labelled targets' combined), the light path,
// the spot's place in the back focal plane, the beam set and the excitation's description.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"
#include "scope/ContextState.h"

#include "catalog/Catalog.h"
#include "catalog/SlideDyes.h"
#include "lightfield/Excitation.h"
#include "lightfield/LightPath.h"
#include "lightfield/SimPattern.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace sim {

// A resolved light preset: a library preset, or the auto preset's combination of several.
struct ResolvedLightPreset
{
   std::string id, excitationFilter, dichroic, emissionFilter;
   std::vector<double> lasers;   // per LaserLines(), kW/cm^2
   double bfpPosition;           // the BFP position it sets (NaN: none)
   explicit ResolvedLightPreset(const LightPresetData& q)
      : id(q.id), excitationFilter(q.excitationFilter ? q.excitationFilter : "None"), dichroic(q.dichroic),
        emissionFilter(q.emissionFilter), lasers(q.lasers, q.lasers + LaserLines().size()), bfpPosition(q.bfpPosition)
   {
   }
};

// The light preset of target s's dye in its mode.
static const LightPresetData* TargetLightPreset(const ScopeSpec& spec, int s, std::string& err)
{
   EffectiveDye eff;
   int choice = 0;
   if (!ScopeStructureDye(spec, s, eff, choice, err))
      return nullptr;
   const char* id = eff.dye.modes[eff.mode].lightPreset;
   const LightPresetData* q = FindLightPreset(id ? id : "");
   if (!q)
      err = std::string("no light preset '") + (id ? id : "") + "' for " + eff.dye.id;
   return q;
}

// The auto light preset (JS autoLightPreset): the presets of the labelled targets' dyes in their modes, in target
// order. One distinct preset: it. Several: each laser line at its highest power over them; their excitation filter,
// dichroic and emission filter where all agree, else no clean-up filter and the multi-band set (light_path.json
// multiTarget). No labelled target: the first mounted target's preset (a dark sample, the light as if it were labelled).
static bool AutoLightPreset(const ScopeSpec& spec, std::vector<ResolvedLightPreset>& out, std::string& err)
{
   std::vector<const LightPresetData*> qs;
   for (int s = 0; s < ISC_STRUCT_COUNT; ++s)
   {
      if (!ScopeTargetOn(spec, s))
         continue;
      const LightPresetData* q = TargetLightPreset(spec, s, err);
      if (!q)
         return false;
      if (std::find(qs.begin(), qs.end(), q) == qs.end())
         qs.push_back(q);
   }
   if (qs.empty())
   {
      // None labelled: the specimen's (the bead sample: data/specimens.json lightPreset; the slide: its dye's,
      // SlideLightPresetId), else its first target's.
      const std::vector<int> mounted = ScopeMountedStructures(spec);
      const int sp = ScopeSpecimen(spec);
      const std::string slide = sp == ISC_SPECIMEN_SLIDE ? SlideLightPresetId(static_cast<int>(ScopeSpecGet(spec, "slide-dye"))) : "";
      const char* own = !slide.empty() ? slide.c_str()
                        : sp >= 0 && sp < static_cast<int>(SpecimenIds().size()) ? SpecimenAt(sp).lightPreset : nullptr;
      const LightPresetData* q = own ? FindLightPreset(own) : !mounted.empty() ? TargetLightPreset(spec, mounted[0], err) : nullptr;
      if (!q)
      {
         if (err.empty())
            err = std::string("auto light preset: no labelled target and no light preset '") + (own ? own : "") + "'";
         return false;
      }
      qs.push_back(q);
   }
   ResolvedLightPreset r(*qs[0]);
   if (qs.size() > 1)
   {
      auto same = [&](const char* LightPresetData::*f) {
         for (const LightPresetData* q : qs)
            if (std::strcmp(q->*f ? q->*f : "None", qs[0]->*f ? qs[0]->*f : "None"))
               return false;
         return true;
      };
      const bool filtersAgree = same(&LightPresetData::dichroic) && same(&LightPresetData::emissionFilter);
      for (size_t k = 1; k < qs.size(); ++k)
      {
         r.id += "+" + std::string(qs[k]->id);
         // The BFP position where all agree (NaN = none; JS autoLightPreset), else none (epi).
         const double b = qs[k]->bfpPosition;
         if (!(b == r.bfpPosition || (std::isnan(b) && std::isnan(r.bfpPosition))))
            r.bfpPosition = std::numeric_limits<double>::quiet_NaN();
         for (size_t l = 0; l < r.lasers.size(); ++l)
            r.lasers[l] = std::max(r.lasers[l], qs[k]->lasers[l]);
      }
      if (!(filtersAgree && same(&LightPresetData::excitationFilter)))
         r.excitationFilter = "None";
      if (!filtersAgree)
      {
         r.dichroic = MultiTargetDichroic();
         r.emissionFilter = MultiTargetEmissionFilter();
      }
   }
   out.assign(1, r);
   return true;
}

bool ScopeAutoLightPreset(const ScopeSpec& spec, ScopeLightPresetValues& out, std::string& err)
{
   std::vector<ResolvedLightPreset> r;
   if (!AutoLightPreset(spec, r, err))
      return false;
   out.id = r[0].id;
   out.excitationFilter = r[0].excitationFilter;
   out.dichroic = r[0].dichroic;
   out.emissionFilter = r[0].emissionFilter;
   out.lasers = r[0].lasers;
   out.bfpPosition = ScopePresetBfpPosition(spec, r[0].bfpPosition);
   return true;
}

const char* ScopeTargetRow(int s) { return TextOf(TargetAt(s)).row; }

// The light preset a spec asks for (JS scopeLightPreset): none (out empty), a library preset, or the auto one.
static bool ScopeLightPreset(const ScopeSpec& spec, std::vector<ResolvedLightPreset>& out, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   out.clear();
   const int i = static_cast<int>(O("light-preset"));
   if (i < 0)
      return true;
   if (i == 0)
      return AutoLightPreset(spec, out, err);
   const LightPresetData* q =
      i - 1 < static_cast<int>(LightPresetIds().size()) ? FindLightPreset(LightPresetIds()[static_cast<size_t>(i - 1)]) : nullptr;
   if (!q)
   {
      err = "light preset " + std::to_string(i) + " out of range";
      return false;
   }
   out.assign(1, ResolvedLightPreset(*q));
   return true;
}

// The light path of a spec (JS scopeLightPath): the light preset's values for
// the options the spec does not give.
bool MakeScopeLightPath(const ScopeSpec& specIn, const ScopeCamera& camera, LightPath& lp, std::string& err)
{
   std::vector<ResolvedLightPreset> preset;
   if (!ScopeLightPreset(specIn, preset, err))
      return false;
   ScopeSpec spec = specIn;
   const std::vector<int>& lines = LaserLines();
   if (!preset.empty())
   {
      const ResolvedLightPreset& q = preset[0];
      for (size_t l = 0; l < lines.size(); ++l)
      {
         const std::string k = "laser-" + std::to_string(lines[l]);
         if (!spec.count(k))
            spec[k] = q.lasers[l];
      }
      if (!spec.count("ex-filter"))
         spec["ex-filter"] = IndexOf(ExcitationFilterIds(), q.excitationFilter);
      if (!spec.count("dichroic"))
         spec["dichroic"] = IndexOf(DichroicIds(), q.dichroic);
      if (!spec.count("em-filter"))
         spec["em-filter"] = IndexOf(EmissionFilterIds(), q.emissionFilter);
   }
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   LightPathSettings s;
   for (int nm : lines)
      s.lasers.push_back({ static_cast<double>(nm), std::max(0.0, O(("laser-" + std::to_string(nm)).c_str())) });
   if (O("laser-custom-nm") > 0)
      s.lasers.push_back({ O("laser-custom-nm"), std::max(0.0, O("laser-custom")) });
   s.excitationFilter = static_cast<int>(O("ex-filter"));
   s.exLoNm = O("ex-lo-nm");
   s.exHiNm = O("ex-hi-nm");
   s.dichroic = static_cast<int>(O("dichroic"));
   s.dichroicEdgeNm = O("dichroic-edge-nm");
   s.emissionFilter = static_cast<int>(O("em-filter"));
   s.emLoNm = O("em-lo-nm");
   s.emHiNm = O("em-hi-nm");
   s.qeCurve = camera.qeCurve;
   s.qeFlat = camera.qeFlat;
   s.na = O("na");
   s.immersionIndex = O("immersion-index");
   s.chamberHeightUm = std::max(0.0, O("chamber-height-um"));
   return MakeLightPath(s, lp, err);
}

double ScopeBfpPosition(const ScopeSpec& spec)
{
   auto it = spec.find("illum-bfp");
   if (it != spec.end())
      return std::max(0.0, it->second);
   std::vector<ResolvedLightPreset> q;
   std::string err;
   if (!ScopeLightPreset(spec, q, err) || q.empty())
      return 0.0;
   return ScopePresetBfpPosition(spec, q[0].bfpPosition);
}

double ScopePresetBfpPosition(const ScopeSpec& spec, double presetBfp)
{
   if (std::isnan(presetBfp))
      return 0.0;
   const int sp = ScopeSpecimen(spec);
   const double own = sp >= 0 && sp < static_cast<int>(SpecimenIds().size()) ? SpecimenAt(sp).bfpPosition
                                                                             : std::numeric_limits<double>::quiet_NaN();
   return std::max(0.0, !std::isnan(own) ? own : presetBfp);
}

BeamSet ScopeBeamSet(const ScopeSpec& spec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const int type = std::max(0, std::min(static_cast<int>(SimTypeNames().size()) - 1, static_cast<int>(O("sim-type"))));
   const int pol = std::max(0, std::min(static_cast<int>(SimPolarizationNames().size()) - 1,
                                        static_cast<int>(O("sim-polarization"))));
   // The matrix's rows: beam j's columns given.
   std::map<int, std::vector<std::pair<int, double>>> rows;
   for (const auto& kv : spec)
   {
      int c = -1;
      const int j = BeamKeyIndex(kv.first, &c);
      if (j >= 0)
         rows[j].push_back({ c, kv.second });
   }
   if ((type == SIM_OFF && rows.empty()) || SimTypeIsMaps(type) || SimTypeIsScan(type))
      return BeamSet();   // the legacy single beam (Excitation::Make's old path); the BFP light maps carry no beams
   BeamSet set = MakeBeams(type, ScopeBfpPosition(spec), pol, O("sim-centre-amp"));
   if (O("sim-phases") > 0)
      set.phases = static_cast<int>(O("sim-phases"));
   if (O("sim-angles") > 0)
      set.angles = static_cast<int>(O("sim-angles"));
   set.order = O("sim-order") != 0 ? SIM_ORDER_PHASE_MAJOR : SIM_ORDER_ANGLE_MAJOR;
   set.angle0Deg = O("sim-angle0-deg");
   set.phase0 = O("sim-phase0");
   set.driftTurnsPerSqrtSec = std::max(0.0, O("sim-phase-drift-turns-per-sqrt-sec"));
   set.driftTurnsPerSec = O("sim-phase-drift-turns-per-sec");
   for (const auto& r : rows)
      ApplyBeamRow(set, r.first, r.second);
   // The phase matrix: the entries given over the program's differences, within its states x the opposing pairs.
   const std::vector<std::pair<int, int>> pairs = OpposingPairs(set);
   const int np = static_cast<int>(pairs.size());
   std::vector<double> given;
   for (const auto& kv : spec)
   {
      int k = -1;
      const int s = PhaseKeyIndex(kv.first, &k);
      if (s < 0 || s >= set.Period() || k >= np)
         continue;
      if (given.empty())
         for (int i = 0; i < set.Period() * np; ++i)
            given.push_back(PairPhaseDeg(set, pairs, i / np, i % np));
      given[static_cast<size_t>(s * np + k)] = kv.second;
   }
   set.pairPhaseDeg = std::move(given);
   return set;
}

// The beam set's key for the light that the kinetics run on (the cycle mean): what changes the components -- the
// beams, their polarization, the angles -- not the phases, the order or the drift.
std::string ScopeBeamMeanKey(const ExcitationSpec& e)
{
   if (e.maps)
   {
      char b[64];
      std::snprintf(b, sizeof b, ";maps%016llx", static_cast<unsigned long long>(e.maps->Hash()));
      return b;
   }
   if (e.beams.beams.empty())
      return std::string();
   char b[96];
   std::snprintf(b, sizeof b, ";beams[pol%d;a%d;a0%.10g;f%.10g;l%.10g]", e.beams.polarization, e.beams.angles,
                 e.beams.angle0Deg, e.fObjUm, e.lambdaRefNm);
   return std::string(b) + FormatBeamMatrix(e.beams.beams);
}

// The beam set's numbers for a numeric cache key (BgMapCache: the background and slide maps are the mean light's, which
// a beam set changes; 2026-10-31: an Off movie after a SIM2D movie in one process took the pair's map).
void AppendBeamKey(std::vector<double>& key, const ExcitationSpec& e)
{
   if (e.maps)
   {
      // The maps' content hash in two exact halves (a double holds 32 bits exactly).
      key.push_back(-1.0);
      key.push_back(static_cast<double>(e.maps->Hash() >> 32));
      key.push_back(static_cast<double>(e.maps->Hash() & 0xffffffffull));
      key.push_back(e.pivotUm);
   }
   key.push_back(static_cast<double>(e.beams.beams.size()));
   if (e.beams.beams.empty())
      return;
   key.push_back(static_cast<double>(e.beams.polarization));
   key.push_back(static_cast<double>(e.beams.angles));
   key.push_back(e.beams.angle0Deg);
   key.push_back(e.fObjUm);
   key.push_back(e.lambdaRefNm);
   for (const Beam& b : e.beams.beams)
      for (int c = 0; c < kBeamColumns; ++c)
         key.push_back(BeamColumn(b, c));
}

void ScopeRegisterBfpImage(const std::string& name, const uint8_t* data, size_t n)
{
   scope::DefaultContext().State().bfpImages.Register(name, data, n);
}

std::shared_ptr<const BfpImage> ScopeFindBfpImage(const std::string& name, std::string& err)
{
   return scope::DefaultContext().State().bfpImages.Find(name, err);
}

BfpImageStore& ScopeBfpImages()
{
   return scope::DefaultContext().State().bfpImages;
}

ExcitationSpec ScopeExcitationSpec(const ScopeSpec& spec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   unsigned W = 0, H = 0;
   ScopeSensorDims(spec, W, H);   // (a window: the beam is the sensor's)
   ExcitationSpec e;
   e.profile = static_cast<int>(O("illum-profile"));
   e.fwhmPct = std::min(300.0, std::max(10.0, O("illum-fwhm")));
   // illum-fwhm is a share of the FOV's longer side (the width of a square FOV, as before).
   e.fovSpanUm = std::max(W, H) * O("pixel-nm") / 1000.0;
   e.bfp = ScopeBfpPosition(spec);
   e.na = O("na");
   e.nImm = O("immersion-index");
   e.nMed = O("bf-n-medium");
   e.pivotUm = O("focus-um") + O("z");
   e.beams = ScopeBeamSet(spec);
   e.anchorFocus = O("sim-anchor") == 0;
   const int simType = static_cast<int>(O("sim-type"));
   const bool maps = SimTypeIsMaps(simType), scan = SimTypeIsScan(simType);
   if (!e.beams.beams.empty() || maps || scan)
   {
      // A beam set: the pupil's geometry, the lines the pattern is made for (the strongest at the sample sets the
      // envelope widths of a spot size), the phase drift's seed and frame time, the first frame.
      e.fObjUm = std::max(1.0, O("tube-length-mm")) * 1000.0 / std::max(1.0, O("magnification"));
      for (int nm : LaserLines())
         e.lineNm.push_back(nm);
      if (O("laser-custom-nm") > 0)
         e.lineNm.push_back(O("laser-custom-nm"));
      std::vector<LaserLine> lines;
      std::string err;
      double best = -1.0;
      e.lambdaRefNm = 640;
      if (ScopeSampleLines(spec, lines, err))
         for (const LaserLine& l : lines)
            if (l.kWPerCm2 > best)
            {
               best = l.kWPerCm2;
               e.lambdaRefNm = l.nm;
            }
      e.seed = static_cast<uint32_t>(static_cast<long>(O("seed")));
      e.expSec = std::max(1e-6, O("exposure-ms") / 1000.0);
      e.frame = static_cast<long long>(O("frame0"));
      if (maps)
      {
         // The BFP light maps (BfpField.h): the equations (bfp-maps; empty: the type's own), the lit lines.
         BfpLightParams p;
         p.text = ScopeSpecGetText(spec, "bfp-maps");
         if (p.text.find_first_not_of(" \t\r\n;") == std::string::npos)
            p.text = BfpTypeEquations(simType);
         for (const LaserLine& l : lines)
            if (l.kWPerCm2 > 0)
               p.lines.push_back(l.nm);
         p.lambdaRefNm = e.lambdaRefNm;
         p.na = e.na;
         p.nS = e.nMed;
         p.nI = e.nImm;
         p.fObjUm = e.fObjUm;
         p.bfp = e.bfp;
         p.envFwhmUm = e.fwhmPct / 100.0 * e.fovSpanUm;
         p.profile = e.profile;
         p.fovSpanUm = e.fovSpanUm;
         p.pivotUm = e.pivotUm;
         p.anchorFocus = e.anchorFocus;
         p.sheetTUm = std::max(0.05, O("sheet-thickness-um"));
         p.sheetWUm = O("sheet-width-um") > 0 ? O("sheet-width-um") : p.envFwhmUm;
         p.slots = O("bfp-slots") > 0 ? static_cast<int>(O("bfp-slots")) : BfpTypeSlots(simType);
         p.cycleFrames = std::max(0, static_cast<int>(O("bfp-cycle-frames")));
         p.zSampleUm = std::max(1.0, O("bfp-z-sample-um"));
         p.samplesPerPeriod = std::max(2.0, O("bfp-samples-per-period"));
         scope::ContextState& ctx = scope::DefaultContext().State();
         e.maps = BfpLight::Make(ctx.lights, ctx.bfpImages, p, e.mapsError);
      }
      if (scan)
      {
         // CSLM (ScanSpot.h): the scanned spot's light, made analytically.
         ScanLightParams p;
         for (const LaserLine& l : lines)
            if (l.kWPerCm2 > 0)
               p.lines.push_back(l.nm);
         p.lambdaRefNm = e.lambdaRefNm;
         p.na = e.na;
         p.nS = e.nMed;
         p.fieldUm = O("cslm-fov-um") > 0 ? O("cslm-fov-um") : e.fovSpanUm;
         p.pixelUm = std::max(1.0, O("cslm-pixel-nm")) / 1000.0;
         p.dwellSec = std::max(1e-3, O("cslm-dwell-us")) * 1e-6;
         p.flybackSec = std::max(0.0, O("cslm-flyback-us")) * 1e-6;
         p.fill = std::min(1.0, std::max(0.01, O("cslm-fill")));
         p.zSampleUm = std::max(1.0, O("bfp-z-sample-um"));
         e.maps = MakeScanLight(scope::DefaultContext().State().lights, p, e.mapsError);
      }
   }
   return e;
}

} // namespace sim
