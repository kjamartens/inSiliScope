// SPDX-License-Identifier: BSD-3-Clause
// The catalog's data (DyeLibraryData.inc, generated from data/ by tools/gen_dye_library.mjs) and its accessors: dyes,
// filters, light presets, cameras, specimens and targets, linkage presets, fiducial beads; a structure's effective
// dye with its overrides (catalog/Catalog.h). (Was DyeLibrary.cpp, with the dye physics, until 2026-12-09.)
#include "catalog/Catalog.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

namespace sim {

namespace {
#include "catalog/DyeLibraryData.inc"

template <class T, size_t N>
constexpr size_t Count(const T (&)[N])
{
   return N;
}

std::vector<std::string> IdsOf(const FilterData* f, size_t n)
{
   std::vector<std::string> out;
   for (size_t i = 0; i < n; ++i)
      out.push_back(f[i].id);
   return out;
}

// A value the data gives (not the NaN sentinel).
inline bool Given(double v) { return !std::isnan(v); }
} // namespace

const std::vector<std::string>& DyeIds()
{
   static const std::vector<std::string> ids = [] {
      std::vector<std::string> v;
      for (const DyeData& d : kDyes)
         v.push_back(d.id);
      return v;
   }();
   return ids;
}

const std::vector<std::string>& DyeChoices()
{
   static const std::vector<std::string> ids = [] {
      std::vector<std::string> v = DyeIds();
      for (const char* s : { "Dye1", "Dye2", "Dye3", "None" })   // None appended: the indices before it stay
         v.push_back(s);
      return v;
   }();
   return ids;
}

int DyeNoneChoice() { return static_cast<int>(DyeChoices().size()) - 1; }

const std::vector<std::string>& DyeModeNames()
{
   static const std::vector<std::string> v = { "dSTORM", "PALM", "DNA-PAINT", "WideField" };
   return v;
}

const std::vector<std::string>& ExcitationFilterIds()
{
   static const std::vector<std::string> v = IdsOf(kExcitationFilters, Count(kExcitationFilters));
   return v;
}

const std::vector<std::string>& DichroicIds()
{
   static const std::vector<std::string> v = IdsOf(kDichroics, Count(kDichroics));
   return v;
}

const std::vector<std::string>& EmissionFilterIds()
{
   static const std::vector<std::string> v = IdsOf(kEmissionFilters, Count(kEmissionFilters));
   return v;
}

const std::vector<std::string>& CameraIds()
{
   static const std::vector<std::string> v = [] {
      std::vector<std::string> out;
      for (const CameraData& c : kCameras)
         out.push_back(c.id);
      return out;
   }();
   return v;
}

const std::vector<std::string>& LightPresetIds()
{
   static const std::vector<std::string> v = [] {
      std::vector<std::string> out;
      for (const LightPresetData& q : kLightPresets)
         out.push_back(q.id);
      return out;
   }();
   return v;
}

const std::vector<int>& LaserLines()
{
   static const std::vector<int> v(kLaserLines, kLaserLines + Count(kLaserLines));
   return v;
}

const DyeData& DyeAt(int i) { return kDyes[i]; }
const FilterData& ExcitationFilterAt(int i) { return kExcitationFilters[i]; }
const FilterData& DichroicAt(int i) { return kDichroics[i]; }
const FilterData& EmissionFilterAt(int i) { return kEmissionFilters[i]; }
const CameraData& CameraAt(int i) { return kCameras[i]; }

const LightPresetData* FindLightPreset(const std::string& id)
{
   for (const LightPresetData& q : kLightPresets)
      if (id == q.id)
         return &q;
   return nullptr;
}

const Spectrum* SpectrumByKey(const char* key)
{
   static const std::map<std::string, Spectrum> all = [] {
      std::map<std::string, Spectrum> m;
      for (const SpectrumData& s : kSpectra)
         m[s.key] = Spectrum(s.values, s.values + kSpectraGridN);
      return m;
   }();
   if (!key)
      return nullptr;
   auto it = all.find(key);
   return it == all.end() ? nullptr : &it->second;
}

bool DyeHasModeData(int dye, int mode)
{
   return dye >= 0 && dye < static_cast<int>(DyeIds().size()) && mode >= 0 && mode < MODE_COUNT &&
          !kDyes[dye].modes[mode].generic;
}

int DefaultDyeMode() { return IndexOf(DyeModeNames(), kDefaultDyeMode); }

int TargetCount() { return static_cast<int>(sizeof(kTargets) / sizeof(kTargets[0])); }
const TargetData& TargetAt(int i) { return kTargets[i]; }

const std::vector<std::string>& LinkagePresetIds()
{
   static const std::vector<std::string> v = [] {
      std::vector<std::string> out;
      for (const LinkagePresetData& q : kLinkagePresets)
         out.push_back(q.id);
      return out;
   }();
   return v;
}
const LinkagePresetData& LinkagePresetAt(int i) { return kLinkagePresets[i]; }

bool LegacyLinkageNm(const char* targetId, double out[4])
{
   // The numbers before the linkage model (core dyes.cpp LegacyLinkage, JS dyes.js LEGACY_LINKAGE): microtubules a
   // 12 nm binder tip off the 12.5 nm lattice radius with a 2-5 nm linker shell; pores webSMLM's 2-5 nm linker; the
   // lamina (newer than the model) the dye on the point.
   static const struct { const char* id; double nm[4]; } kLegacy[] = {
      { "microtubules", { 12, 0, 2, 5 } },
      { "npcs", { 0, 0, 2, 5 } },
      { "lamin", { 0, 0, 0, 0 } },
   };
   for (const auto& e : kLegacy)
      if (!std::strcmp(e.id, targetId))
      {
         std::copy(e.nm, e.nm + 4, out);
         return true;
      }
   return false;
}

const char* MultiTargetDichroic() { return kMultiTargetDichroic; }
const char* MultiTargetEmissionFilter() { return kMultiTargetEmissionFilter; }

const std::vector<std::string>& SpecimenIds()
{
   static const std::vector<std::string> v = [] {
      std::vector<std::string> ids;
      for (const SpecimenData& s : kSpecimens)
         ids.push_back(s.id);
      return ids;
   }();
   return v;
}

const SpecimenData& SpecimenAt(int i) { return kSpecimens[i]; }

const std::vector<std::string>& FiducialTypeIds()
{
   static const std::vector<std::string> v = [] {
      std::vector<std::string> ids;
      for (const FiducialTypeData& t : kFiducialTypes)
         ids.push_back(t.id);
      return ids;
   }();
   return v;
}
const FiducialTypeData& FiducialTypeAt(int i) { return kFiducialTypes[i]; }
const FiducialComponentData& FiducialComponentAt(int i) { return kFiducialComponents[i]; }
const FiducialDefaultsData& FiducialDefaults() { return kFiducialDefaults; }
double FiducialEquivalentExtCoeff() { return kFiducialEquivalentDye[0]; }
double FiducialEquivalentQy() { return kFiducialEquivalentDye[1]; }
const GoldMieData& GoldMie() { return kGoldMie; }

int IndexOf(const std::vector<std::string>& list, const std::string& id)
{
   const auto it = std::find(list.begin(), list.end(), id);
   return it == list.end() ? -1 : static_cast<int>(it - list.begin());
}

const char* DefaultExcitationFilter() { return kDefaultExcitationFilter; }
const char* DefaultDichroic() { return kDefaultDichroic; }
const char* DefaultEmissionFilter() { return kDefaultEmissionFilter; }
const char* DefaultCamera() { return kDefaultCamera; }

const std::vector<std::string>& DyeFieldNames()
{
   static const std::vector<std::string> v = {
      "fluorescent-pct", "qy", "ext-coeff", "pre-qy", "pre-ext-coeff", "ex-peak-nm", "em-peak-nm", "ex-width-nm",
      "em-width-nm", "on-sec", "off-sec", "bleach-prob", "photon-cv", "initial-on-sec", "activation-405",
      "spont-activation", "primed", "photon-budget", "pre-photon-budget", "lifetime-ns", "pre-lifetime-ns",
   };
   return v;
}

namespace {
// JS applyField.
bool ApplyField(DyeData& d, int mode, const std::string& k, double v, std::string& err)
{
   ModeData& m = d.modes[mode];
   if (k == "fluorescent-pct") { d.fluorescentFraction = v / 100; return true; }
   if (k == "qy" || k == "ext-coeff" || k == "pre-qy" || k == "pre-ext-coeff")
   {
      const bool pre = k.compare(0, 4, "pre-") == 0;
      StateData& st = pre ? d.pre : d.main;
      if (!st.present)
      {
         err = std::string(d.name) + " has no " + (pre ? "pre" : "main") + " state ('" + k + "')";
         return false;
      }
      (k == "qy" || k == "pre-qy" ? st.qy : st.extCoeff) = v;
      return true;
   }
   if (k == "lifetime-ns" || k == "pre-lifetime-ns")
   {
      const bool pre = k.compare(0, 4, "pre-") == 0;
      StateData& st = pre ? d.pre : d.main;
      if (!st.present)
      {
         err = std::string(d.name) + " has no " + (pre ? "pre" : "main") + " state ('" + k + "')";
         return false;
      }
      if (!(v > 0))
      {
         err = "'" + k + "' must be above 0";
         return false;
      }
      st.lifetimeNs = v;
      return true;
   }
   if (k == "ex-peak-nm" || k == "em-peak-nm" || k == "ex-width-nm" || k == "em-width-nm")
   {
      StateData& st = d.main;
      if (!st.parametric)
      {
         err = "'" + k + "' applies to parametric (Custom) dyes only";
         return false;
      }
      if (k == "ex-peak-nm") { st.exPeakNm = v; st.exMaxNm = v; }
      else if (k == "em-peak-nm") { st.emPeakNm = v; st.emMaxNm = v; }
      else if (k == "ex-width-nm") st.exWidthNm = v;
      else st.emWidthNm = v;
      return true;
   }
   if (k == "primed")
   {
      if (!m.primed.present)
         m.primed = { true, 470, 510, 690, 780, v };
      m.primed.perKWcm2SqPerSec = v;
      return true;
   }
   if (k == "on-sec") m.onSec = v;
   else if (k == "off-sec") (Given(m.offSecBetweenBlinks) ? m.offSecBetweenBlinks : m.offSec) = v;
   else if (k == "bleach-prob") m.bleachProb = v;
   else if (k == "photon-cv") m.photonCV = v;
   else if (k == "initial-on-sec") m.initialOnSec = v;
   else if (k == "activation-405") m.activation405PerKWcm2PerSec = v;
   else if (k == "spont-activation") m.spontaneousActivationPerSec = v;
   else if (k == "photon-budget") m.photonBudget = v;
   else if (k == "pre-photon-budget") m.prePhotonBudget = v;
   else
   {
      std::string all;
      for (const std::string& f : DyeFieldNames())
         all += (all.empty() ? "" : ", ") + f;
      err = "unknown dye field '" + k + "' (one of " + all + ")";
      return false;
   }
   return true;
}
} // namespace

bool MakeEffectiveDye(int choice, const std::vector<DyeSlot>& slots, const DyeOverrides& overrides, int modeIndex,
                      EffectiveDye& out, std::string& err)
{
   const int nLib = static_cast<int>(Count(kDyes));
   const DyeData* base = nullptr;
   std::vector<const DyeOverrides*> chain;
   if (choice >= nLib)
   {
      const size_t s = static_cast<size_t>(choice - nLib);
      if (s >= slots.size() || s >= 3)
      {
         err = "dye slot " + std::to_string(s + 1) + " is not set";
         return false;
      }
      if (slots[s].source < 0 || slots[s].source >= nLib)
      {
         err = "dye choice " + std::to_string(choice) + " out of range";
         return false;
      }
      base = &kDyes[slots[s].source];
      chain.push_back(&slots[s].overrides);
   }
   else if (choice >= 0)
      base = &kDyes[choice];
   if (!base)
   {
      err = "dye choice " + std::to_string(choice) + " out of range";
      return false;
   }
   chain.push_back(&overrides);
   out.dye = *base;
   if (modeIndex >= MODE_COUNT)
   {
      err = "mode " + std::to_string(modeIndex) + " out of range";
      return false;
   }
   out.mode = modeIndex >= 0 ? modeIndex : IndexOf(DyeModeNames(), out.dye.defaultMode);
   if (out.mode < 0 || !out.dye.modes[out.mode].present)
   {
      err = std::string(out.dye.name) + " has no block for that mode";
      return false;
   }
   for (const DyeOverrides* ov : chain)
      for (const auto& kv : *ov)
         if (!ApplyField(out.dye, out.mode, kv.first, kv.second, err))
            return false;
   return true;
}

} // namespace sim
