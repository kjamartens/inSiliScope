///////////////////////////////////////////////////////////////////////////////
// FILE:          Couplings.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     DeviceAdapters
//-----------------------------------------------------------------------------
// DESCRIPTION:   The couplings between settings (InSiliScopeHub.h): a preset
//                sets its members, a dye pick loads its mode's labelling and
//                light path, a camera preset its noise values. Each changes
//                the settings, then tells every device which ones changed
//                (InSiliScopeHub::Notify), so the property browser shows the
//                new values on whichever device they live.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "../InSiliScopeHub.h"

#include "../Simulation/DyeLibrary.h"
#include "detector/CameraPresets.h"
#include "scope/RenderPresets.h"
#include "imaging/ZernikeModes.h"
#include "../Simulation/ScopeMovie.h"

#include "SceneSettings.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <cstring>

void InSiliScopeHub::LoadTargetDye(int s, bool modeMayChange)
{
   using namespace sim;
   isc::SceneState& st = state_;
   if (s < 0 || s >= TargetCount() || s >= isc::SceneState::kMaxTargets)
      return;
   const std::string prefix = TargetAt(s).prefix;
   st.ClearDyeEditsWithPrefix(prefix + "-dye.");
   Notify(prefix + "-dye.fields");
   // The label as the engine resolves it (Typical, Global: ScopeStructureDye).
   EffectiveDye eff;
   int choice = 0;
   std::string err;
   if (!ScopeStructureDye(isc::BuildScopeSpec(st, 0, 0, 0, 0, 1), s, eff, choice, err))
   {
      Log(std::string(TargetAt(s).name) + " dye: " + err, false);
      return;
   }
   const bool modeChanged = eff.mode != st.lastTargetMode[s].load();
   if (modeMayChange && modeChanged)
   {
      st.SetOption(prefix + "-label-pct", TargetAt(s).typicalPct[eff.mode]);
      Notify(prefix + "-label-pct");
   }
   st.lastTargetMode[s] = eff.mode;
   // The camera gain follows the mounted specimen's first label, the light path its labelled targets together.
   if (SpecimenIds()[static_cast<size_t>(st.MountedSpecimen())] == TargetAt(s).specimen)
   {
      if (modeChanged)
         ApplyModeGain();
      ApplyLightPreset("Auto", false);   // (the lasers and filters; not the BFP position)
   }
   for (int i = 0; i < 3; ++i)
      Notify(prefix + "-readout-" + std::to_string(i));
   Notify(prefix + "-effective");
}

void InSiliScopeHub::MountSpecimen(int index)
{
   if (index < 0 || index >= static_cast<int>(sim::SpecimenIds().size()))
      return;
   if (state_.Option("specimen") == index)
      return;
   state_.SetOption("specimen", index);
   Notify("specimen");
   // The bead sample with no beads set: its density and, unclumped, its aggregation (data/specimens.json fiducials).
   const sim::SpecimenData& sp = sim::SpecimenAt(index);
   if (!std::isnan(sp.fiducialDensity) && !(state_.Option("fid-density") > 0))
   {
      state_.SetOption("fid-density", sp.fiducialDensity);
      Notify("fid-density");
   }
   if (!std::isnan(sp.fiducialAggregationPct) && !(state_.Option("fid-aggregation-pct") > 0))
   {
      state_.SetOption("fid-aggregation-pct", sp.fiducialAggregationPct);
      Notify("fid-aggregation-pct");
   }
   // No sample to sit on: the bead sample offers no OnTop (it is the glass there), so OnTop beads move to Coverslip.
   const std::vector<std::string>& heights = sim::ScopeFiducialHeightNames();
   if (index == ISC_SPECIMEN_BEADS && static_cast<int>(state_.Option("fid-height")) == sim::IndexOf(heights, "OnTop"))
   {
      state_.SetOption("fid-height", sim::IndexOf(heights, "Coverslip"));
      Notify("fid-height");
   }
   RefreshChoices("fid-height");
   // The camera's mode gain follows the mounted label (the lasers stay as set).
   ApplyModeGain();
}

std::vector<std::string> InSiliScopeHub::LabelChoices(int s)
{
   using namespace sim;
   std::vector<std::string> v = { "Typical" };
   EffectiveDye eff;
   int choice = 0;
   std::string err;
   if (!ScopeStructureDye(isc::BuildScopeSpec(state_, 0, 0, 0, 0, 1), s, eff, choice, err))
      return v;
   const int nLib = static_cast<int>(DyeIds().size());
   for (int i = 0; i < nLib; ++i)
      if (DyeHasModeData(i, eff.mode))
         v.push_back(DyeIds()[static_cast<size_t>(i)]);
   if (Shows(isc::Tier::Expert))
      for (size_t i = static_cast<size_t>(nLib); i < static_cast<size_t>(DyeNoneChoice()); ++i)
         v.push_back(DyeChoices()[i]);
   v.push_back("None");
   return v;
}

void InSiliScopeHub::TargetModeChanged(int s)
{
   if (s < 0 || s >= sim::TargetCount())
      return;
   const std::string key = std::string(sim::TargetAt(s).prefix) + "-dye";
   // A label the new mode has no data for becomes Typical (the mode's usual dye); None stays.
   const int v = static_cast<int>(state_.Option(key));
   if (v >= 0)
   {
      const std::vector<std::string> allowed = LabelChoices(s);
      if (std::find(allowed.begin(), allowed.end(), sim::DyeChoices()[static_cast<size_t>(v)]) == allowed.end())
         state_.SetOption(key, -1);
   }
   RefreshChoices(key);
   Notify(key);
   LoadTargetDye(s, true);
}

void InSiliScopeHub::ApplyLightPreset(const std::string& id, bool geometry)
{
   const std::vector<int>& lines = sim::LaserLines();
   if (id == "Auto")
   {
      sim::ScopeLightPresetValues q;
      std::string err;
      if (!sim::ScopeAutoLightPreset(isc::BuildScopeSpec(state_, 0, 0, 0, 0, 1), q, err))
      {
         Log("Lasers.Preset Auto: " + err, false);
         return;
      }
      state_.SetLight(id, q.lasers, q.excitationFilter, q.dichroic, q.emissionFilter);
      if (geometry)
         state_.SetOption("illum-bfp", q.bfpPosition);   // the geometry: DNA-PAINT HILO, the nanorulers TIRF, else epi
   }
   else
   {
      const sim::LightPresetData* q = sim::FindLightPreset(id);
      if (!q)
         return;
      state_.SetLight(id, std::vector<double>(q->lasers, q->lasers + lines.size()),
                      q->excitationFilter ? q->excitationFilter : "None", q->dichroic, q->emissionFilter);
      if (geometry)
         state_.SetOption("illum-bfp",
                          sim::ScopePresetBfpPosition(isc::BuildScopeSpec(state_, 0, 0, 0, 0, 1), q->bfpPosition));
   }
   for (size_t l = 0; l < lines.size(); ++l)
      Notify("laser-" + std::to_string(lines[l]));
   Notify("ex-filter");
   Notify("dichroic");
   Notify("em-filter");
   Notify("light-preset");
   Notify("illum-bfp");
}

void InSiliScopeHub::ClearLightPreset()
{
   if (state_.LightPreset() == "None")
      return;
   state_.SetLightPreset("None");
   Notify("light-preset");
}

// The drift presets: engine/scope/RenderPresets.h kDriftPresets (xy and z speed,
// xy and z random walk; the cli's --presets-json prints the same table).
const std::vector<std::string>& DriftPresetNames()
{
   static const std::vector<std::string> n = { "Off", "Low", "Medium", "High", "Extreme", "Custom" };
   return n;
}

void InSiliScopeHub::ApplyDriftPreset(int index)
{
   if (index < 0 || index >= static_cast<int>(DriftPresetNames().size()))
      return;
   isc::SceneState& st = state_;
   st.driftPreset = index;
   if (index < sim::kDriftPresetCount)
   {
      const sim::DriftPreset& d = sim::kDriftPresets[index];
      st.directedDrift[isc::DD_XY_SPEED] = d.speedNmPerSec;
      st.directedDrift[isc::DD_Z_SPEED] = d.speedNmPerSec;
      st.driftXyNmPerSqrtSec = d.walkNmPerSqrtSec;
      st.driftZNmPerSqrtSec = d.walkNmPerSqrtSec;
      Notify("drift-xy-speed");
      Notify("drift-z-speed");
      Notify("drift-xy-walk");
      Notify("drift-z-walk");
   }
   Notify("drift-preset");
}

void InSiliScopeHub::ClearDriftPreset()
{
   if (state_.driftPreset.load() == 5)
      return;
   state_.driftPreset = 5;
   Notify("drift-preset");
}

void InSiliScopeHub::ApplyCameraPreset(int index)
{
   if (index < 0 || index >= static_cast<int>(sim::CameraIds().size()))
      return;
   const sim::CameraData& c = sim::CameraAt(index);
   isc::SceneState& st = state_;
   st.cameraPreset = index;
   auto set = [&](std::atomic<double>& member, sim::CameraField f, const char* key) {
      if (!std::isnan(c.v[f]))
      {
         member = c.v[f];
         Notify(key);
      }
   };
   set(st.quantumEfficiency, sim::CAM_QE, "qe");
   set(st.readNoiseElectrons, sim::CAM_READ_NOISE, "read-noise");
   set(st.cicElectrons, sim::CAM_CIC, "cic");
   set(st.offsetAdu, sim::CAM_OFFSET, "offset");
   set(st.offsetStdAdu, sim::CAM_OFFSET_STD, "offset-std");
   set(st.darkCurrentPerSec, sim::CAM_DARK, "dark-per-sec");
   set(st.pixelGainStdPct, sim::CAM_GAIN_STD_PCT, "gain-std-pct");
   set(st.pixelReadNoiseStdPct, sim::CAM_READ_NOISE_STD_PCT, "read-noise-std-pct");
   set(st.sensorPixelUm, sim::CAM_PIXEL_UM, "sensor-pixel-um");
   Notify("pixel-nm");
   if (!std::isnan(c.v[sim::CAM_BIT_DEPTH]))
   {
      st.bitDepth = static_cast<int>(c.v[sim::CAM_BIT_DEPTH]);
      Notify("bit-depth");
   }
   if (c.type)
   {
      st.emccd = !std::strcmp(c.type, "EMCCD") ? 1 : 0;
      Notify("camera-type");
   }
   st.SetOption("qe-curve", index);
   Notify("qe-curve");
   const double gain =
      sim::CameraPresetGain(c, (st.transOpen.load() && !st.epiOpen.load()) ||
                                  st.MountedMode() == sim::IndexOf(sim::DyeModeNames(), "WideField"));
   if (!std::isnan(gain))
   {
      st.gainElectronsPerAdu = gain;
      Notify("gain");
   }
   Notify("em-gain");
   Notify("camera-preset");
}

void InSiliScopeHub::ApplyModeGain()
{
   isc::SceneState& st = state_;
   const int p = st.cameraPreset.load();
   if (p < 0 || p >= static_cast<int>(sim::CameraIds().size()))
      return;
   const sim::CameraData& c = sim::CameraAt(p);
   if (std::isnan(c.v[sim::CAM_GAIN_WF]))
      return;
   st.gainElectronsPerAdu =
      sim::CameraPresetGain(c, (st.transOpen.load() && !st.epiOpen.load()) ||
                                  st.MountedMode() == sim::IndexOf(sim::DyeModeNames(), "WideField"));
   Notify("gain");
   Notify("em-gain");
}

void InSiliScopeHub::ApplyZernikePreset(const std::string& name)
{
   state_.SetZernikePreset(name);
   state_.SetZernikeCoefficients(sim::FormatZernikeCoefficients(sim::ZernikePresetCoefficients(name)));
   Notify("zernike");
}

void InSiliScopeHub::DyeSlotSourceChanged(int slot)
{
   const std::string prefix = "dye" + std::to_string(slot + 1);
   state_.ClearDyeEditsWithPrefix(prefix + ".");
   for (int t = 0; t < sim::TargetCount(); ++t)
      if (static_cast<int>(state_.Option(std::string(sim::TargetAt(t).prefix) + "-dye")) ==
          static_cast<int>(sim::DyeIds().size()) + slot)
         LoadTargetDye(t, true);
   Notify(prefix + ".fields");
}
