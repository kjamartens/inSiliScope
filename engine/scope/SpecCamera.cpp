// SPDX-License-Identifier: BSD-3-Clause
// The camera a spec asks for (the preset's values where the spec sets none) and which lights are on.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"

#include "catalog/Catalog.h"
#include "detector/CameraPresets.h"

#include <cmath>
#include <cstring>
#include <string>

namespace sim {

void ScopeLights(const ScopeSpec& spec, bool& epi, bool& trans)
{
   const double e = ScopeSpecGet(spec, "light-epi"), t = ScopeSpecGet(spec, "light-trans");
   const bool brightField = ScopeSpecGet(spec, "modality") == 1;
   epi = e >= 0 ? e != 0 : !brightField;
   trans = t >= 0 ? t != 0 : brightField;
}

// The preset's gain depends on the imaging (CameraPresetGain): the lamp on
// (BrightField, alone or with fluorescence), or every structure in WideField
// mode (JS wideFieldOrBrightField).
static bool WideFieldOrBrightField(const ScopeSpec& spec, bool& out, std::string& err)
{
   bool epi = false;
   ScopeLights(spec, epi, out);
   if (out)
      return true;
   out = true;
   int on = 0;
   for (int s : ScopeMountedStructures(spec))
   {
      if (!ScopeTargetOn(spec, s))
         continue;
      EffectiveDye eff;
      int choice = 0;
      if (!ScopeStructureDye(spec, s, eff, choice, err))
         return false;
      out = out && DyeModeNames()[static_cast<size_t>(eff.mode)] == "WideField";
      ++on;
   }
   out = out && on > 0;
   return true;
}

bool MakeScopeCamera(const ScopeSpec& spec, ScopeCamera& c, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const int pi = static_cast<int>(O("camera-preset"));
   if (pi < 0 || pi >= static_cast<int>(CameraIds().size()))
   {
      err = "camera preset " + std::to_string(pi) + " out of range";
      return false;
   }
   const CameraData& preset = CameraAt(pi);
   bool wide = false;
   if (!WideFieldOrBrightField(spec, wide, err))
      return false;
   auto C = [&](const char* n, CameraField f) {
      const double v = f == CAM_GAIN ? CameraPresetGain(preset, wide) : preset.v[f];
      return spec.count(n) || std::isnan(v) ? O(n) : v;
   };
   c.preset = preset.id;
   c.emccd = O("camera-type") >= 0 ? O("camera-type") == 1 : (preset.type && !std::strcmp(preset.type, "EMCCD"));
   c.qeCurve = O("qe-curve") >= 0 ? static_cast<int>(O("qe-curve")) : pi;
   c.qeFlat = C("qe", CAM_QE);
   c.darkPerSec = C("dark-per-sec", CAM_DARK);
   c.gainPhotonsPerAdu = C("gain", CAM_GAIN);
   c.offsetAdu = C("offset", CAM_OFFSET);
   c.offsetStdAdu = C("offset-std", CAM_OFFSET_STD);
   c.readNoiseElectrons = C("read-noise", CAM_READ_NOISE);
   c.gainStdFraction = C("gain-std-pct", CAM_GAIN_STD_PCT) / 100.0;
   c.readNoiseStdFraction = C("read-noise-std-pct", CAM_READ_NOISE_STD_PCT) / 100.0;
   c.emGain = O("em-gain") > 0 ? O("em-gain") : EmGainFromGain(CameraPreamp(preset), c.gainPhotonsPerAdu);
   c.cicElectrons = C("cic", CAM_CIC);
   c.bitDepth = C("bit-depth", CAM_BIT_DEPTH);
   return true;
}

} // namespace sim
