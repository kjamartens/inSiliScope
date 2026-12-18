// SPDX-License-Identifier: BSD-3-Clause
// The labels a spec asks for: each target's dye, mode, linkage and photophysics under the light path, and the
// kinetic inputs of a spec (the light and dye keys) with the labels of a past epoch's.
// (Was in scope/Movie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/Movie.h"
#include "scope/ScopeInternal.h"

#include "catalog/Catalog.h"
#include "lightfield/LightPath.h"
#include "photons/LabelPhysics.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

namespace sim {

namespace {

// The dye slots and per-structure overrides of a spec (JS dyeOverrides).
void SpecOverrides(const ScopeSpec& spec, std::vector<DyeSlot>& slots, std::vector<DyeOverrides>& byStructure)
{
   slots.assign(3, DyeSlot());
   for (int n = 0; n < 3; ++n)
   {
      const std::string k = "dye" + std::to_string(n + 1) + ".source";
      slots[static_cast<size_t>(n)].source = static_cast<int>(ScopeSpecGet(spec, k.c_str()));
   }
   byStructure.assign(ISC_STRUCT_COUNT, DyeOverrides());
   for (const auto& kv : spec)
   {
      OverrideKey ok;
      if (!ParseOverrideKey(kv.first, ok) || ok.field == "source")
         continue;
      if (ok.slot >= 0)
         slots[static_cast<size_t>(ok.slot)].overrides[ok.field] = kv.second;
      else if (ok.structure >= 0)
         byStructure[static_cast<size_t>(ok.structure)][ok.field] = kv.second;
   }
}

std::string Opt(const char* prefix, const char* name)
{
   return std::string(prefix) + "-" + name;
}

} // namespace

// A structure's dye choice and mode request as the spec gives them, resolved (JS structureDyeChoice): <prefix>-mode
// -2 = the global mode option (-1 there: none); <prefix>-dye -1 = the target's typical dye in that mode (the library's
// default mode when none is asked).
static void StructureDyeChoice(const ScopeSpec& spec, int s, int& choice, int& mode)
{
   auto O = [&](const std::string& n) { return ScopeSpecGet(spec, n.c_str()); };
   const char* P = StructurePrefix(s);
   mode = static_cast<int>(O(Opt(P, "mode")));
   if (mode == -2)
      mode = static_cast<int>(O("mode"));
   if (mode < -1)
      mode = -1;
   choice = static_cast<int>(O(Opt(P, "dye")));
   if (choice == DyeNoneChoice())
      choice = -1;   // no label: resolved as Typical for the callers that ask; ScopeTargetOn is false
   if (choice == -1)
   {
      if (mode < 0)
         mode = DefaultDyeMode();
      choice = TargetAt(s).typicalDye[mode];
   }
}

bool ScopeStructureDye(const ScopeSpec& spec, int s, EffectiveDye& eff, int& choice, std::string& err)
{
   if (s < 0 || s >= ISC_STRUCT_COUNT)
   {
      err = "structure " + std::to_string(s) + " out of range";
      return false;
   }
   std::vector<DyeSlot> slots;
   std::vector<DyeOverrides> byStructure;
   SpecOverrides(spec, slots, byStructure);
   int mode = -1;
   StructureDyeChoice(spec, s, choice, mode);
   return MakeEffectiveDye(choice, slots, byStructure[static_cast<size_t>(s)], mode, eff, err);
}

double ScopeStructureLabelingPct(const ScopeSpec& spec, int s, int mode)
{
   const double pct = ScopeSpecGet(spec, Opt(StructurePrefix(s), "label-pct").c_str());
   return pct >= 0 ? pct : TargetAt(s).typicalPct[mode];
}

bool ScopeTargetOn(const ScopeSpec& spec, int s)
{
   const std::vector<int> mounted = ScopeMountedStructures(spec);
   if (std::find(mounted.begin(), mounted.end(), s) == mounted.end())
      return false;
   const char* P = StructurePrefix(s);
   if (static_cast<int>(ScopeSpecGet(spec, Opt(P, "dye").c_str())) == DyeNoneChoice() ||
       ScopeSpecGet(spec, Opt(P, "label-pct").c_str()) == 0)
      return false;
   const std::string density = Opt(P, "density");
   return !IsNamedOption(density) || ScopeSpecGet(spec, density.c_str()) > 0;
}

// An off target (ScopeTargetOn false; JS offLabel): no dyes (density 0; the label is dyes.js makeLabel({ density: 0,
// mode })), no emitting state (no PSF group, no population), no imager background.
static LabelPhysics OffLabel(const EffectiveDye& eff)
{
   LabelPhysics L;
   L.eff = eff;
   L.mode = eff.mode;
   L.off = true;
   L.label.assign(ISC_LABEL_COUNT, 0.0);
   L.label[ISC_LABEL_FLUORESCENT_FRACTION] = 1.0;
   L.label[ISC_LABEL_MODE] = eff.mode;
   L.label[ISC_LABEL_ACTIVATION_RATE] = 0.01;   // dyes.js DEFAULT_KINETICS
   L.label[ISC_LABEL_ON_SEC] = 0.05;
   L.label[ISC_LABEL_OFF_SEC] = 1.0;
   L.label[ISC_LABEL_BLEACH_PROB] = 1.0;
   L.label[ISC_LABEL_PHOTON_CV] = 0.5;
   L.label[ISC_LABEL_ORIENT_POLAR_DEG] = 90;
   for (int i = ISC_LABEL_BINDER_NM; i <= ISC_LABEL_LINKER_MAX_NM; ++i)
      L.label[static_cast<size_t>(i)] = std::numeric_limits<double>::quiet_NaN();
   return L;
}

// A target's label linkage (JS scopeLinkage): its <prefix>-binder preset (Legacy: the structure's built-in numbers),
// then each of -binder-nm, -binder-flex-nm, -linker-min-nm, -linker-max-nm that is >= 0; false for a target with no
// linkage model (the docking strands).
static bool ScopeLinkage(const ScopeSpec& spec, int s, double nm[4], std::string& err)
{
   const TargetData& t = TargetAt(s);
   if (t.linkageDefault < 0)
      return false;
   const char* P = t.prefix;
   const int i = static_cast<int>(ScopeSpecGet(spec, Opt(P, "binder").c_str()));
   if (i < 0 || i >= static_cast<int>(LinkagePresetIds().size()))
   {
      err = Opt(P, "binder") + ": no linkage preset " + std::to_string(i);
      return false;
   }
   const LinkagePresetData& q = LinkagePresetAt(i);
   if (q.structureDefault)
      LegacyLinkageNm(t.id, nm);
   else
      std::copy(q.nm, q.nm + 4, nm);
   const char* const opts[4] = { "binder-nm", "binder-flex-nm", "linker-min-nm", "linker-max-nm" };
   for (int k = 0; k < 4; ++k)
   {
      const double v = ScopeSpecGet(spec, Opt(P, opts[k]).c_str());
      if (v >= 0)
         nm[k] = v;
   }
   return true;
}

// Per structure: its effective dye, mode, world label and photophysics (JS scopeLabels).
bool MakeScopeLabels(const ScopeSpec& spec, const LightPath& lp, std::vector<LabelPhysics>& labels,
                            std::string& err)
{
   auto O = [&](const std::string& n) { return ScopeSpecGet(spec, n.c_str()); };
   labels.assign(ISC_STRUCT_COUNT, LabelPhysics());
   for (int s = 0; s < ISC_STRUCT_COUNT; ++s)
   {
      const char* P = StructurePrefix(s);
      EffectiveDye eff;
      int choice = 0;
      if (!ScopeStructureDye(spec, s, eff, choice, err))
         return false;
      if (!ScopeTargetOn(spec, s))
      {
         labels[static_cast<size_t>(s)] = OffLabel(eff);
         continue;
      }
      const double pct = ScopeStructureLabelingPct(spec, s, eff.mode);
      LabelPhysicsOptions o;
      o.density = std::min(1.0, std::max(0.0, pct / 100));
      o.imagerNm = O(Opt(P, "imager-nm"));
      o.paintKonPerMPerSec = O(Opt(P, "paint-kon"));
      o.paintOnSec = O(Opt(P, "paint-on-sec"));
      o.darkImager = s == ISC_STRUCT_TT_SITES;   // the test specimen: no imager background (the user's choice)
      o.orientationMode = static_cast<int>(O(Opt(P, "orient")));
      o.polarDeg = O(Opt(P, "orient-polar-deg"));
      o.azimuthDeg = O(Opt(P, "orient-azimuth-deg"));
      o.wobbleDeg = O(Opt(P, "wobble-deg"));
      o.motion = static_cast<int>(O(Opt(P, "motion")));
      if (TargetAt(s).linkageDefault >= 0)
      {
         if (!ScopeLinkage(spec, s, o.linkageNm, err))
            return false;
         o.hasLinkage = true;
      }
      if (!MakeLabelPhysics(eff, lp, o, labels[static_cast<size_t>(s)], err))
         return false;
   }
   return true;
}

// The kinetic inputs of a spec (scope/Movie.h KineticEnv): the light keys (the
// lasers, the light preset, excitation filter and dichroic, the imager
// concentrations and DNA-PAINT binding kinetics: they act from now on) and the
// dye keys (dye choices, modes, overrides).
static bool IsLightKey(const std::string& k)
{
   auto ends = [&](const char* e) {
      const size_t n = std::strlen(e);
      return k.size() >= n && k.compare(k.size() - n, n, e) == 0;
   };
   return k.compare(0, 6, "laser-") == 0 || k == "light-preset" || k == "ex-filter" || k == "ex-lo-nm" ||
          k == "ex-hi-nm" || k == "dichroic" || k == "dichroic-edge-nm" || ends("-imager-nm") || ends("-paint-kon") ||
          ends("-paint-on-sec");
}
static bool IsDyeKey(const std::string& k)
{
   auto ends = [&](const char* e) {
      const size_t n = std::strlen(e);
      return k.size() >= n && k.compare(k.size() - n, n, e) == 0;
   };
   OverrideKey ok;
   return k == "mode" || ends("-mode") || ends("-dye") || (ParseOverrideKey(k, ok) && (ok.slot >= 0 || ok.structure >= 0));
}

KineticEnv ScopeKineticEnv(const ScopeSpec& spec)
{
   KineticEnv e;
   for (const auto& kv : spec)
      if (IsLightKey(kv.first) || IsDyeKey(kv.first))
         e.insert(kv);
   return e;
}

double ScopeSampleIntensityKwCm2(const ScopeSpec& spec)
{
   ScopeCamera camera;
   LightPath lp;
   std::string err;
   if (!MakeScopeCamera(spec, camera, err) || !MakeScopeLightPath(spec, camera, lp, err))
      return 0.0;
   return LaserIntensityIn(lp, 0.0, 1e9);
}

// The spec a past epoch's rates come from: the current spec with the epoch's
// light keys, and its dye keys too when every structure's dye and mode are
// the current ones (an override change acts from then on); a dye or mode
// changed since: the current dye under the past light (spec/ALGORITHM.md).
static ScopeSpec EnvSpec(const ScopeSpec& cur, const KineticEnv& env)
{
   ScopeSpec out;
   bool sameDyes = true;
   for (int s = 0; s < ISC_STRUCT_COUNT; ++s)
   {
      int c0 = 0, m0 = 0, c1 = 0, m1 = 0;
      StructureDyeChoice(cur, s, c0, m0);
      StructureDyeChoice(env, s, c1, m1);
      sameDyes = sameDyes && c0 == c1 && m0 == m1;
   }
   for (const auto& kv : cur)
      if (!IsLightKey(kv.first) && !(sameDyes && IsDyeKey(kv.first)))
         out.insert(kv);
   for (const auto& kv : env)
      if (IsLightKey(kv.first) || sameDyes)
         out[kv.first] = kv.second;
   return out;
}

bool ScopeSampleLines(const ScopeSpec& spec, std::vector<LaserLine>& lines, std::string& err)
{
   lines.clear();
   ScopeCamera camera;
   LightPath lp;
   if (!MakeScopeCamera(spec, camera, err) || !MakeScopeLightPath(spec, camera, lp, err))
      return false;
   for (const LaserLine& l : lp.lasers)
   {
      const double I = l.kWPerCm2 * (1 - SampleAt(lp.dichroicT, l.nm));
      if (I > 0)
         lines.push_back({ l.nm, I });
   }
   return true;
}

bool ScopeEnvLabels(const ScopeSpec& cur, const KineticEnv& env, std::vector<LabelPhysics>& labels, std::string& err)
{
   const ScopeSpec es = EnvSpec(cur, env);
   ScopeCamera camera;
   LightPath lp;
   return MakeScopeCamera(es, camera, err) && MakeScopeLightPath(es, camera, lp, err) &&
          MakeScopeLabels(es, lp, labels, err);
}

} // namespace sim
