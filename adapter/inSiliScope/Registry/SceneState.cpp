///////////////////////////////////////////////////////////////////////////////
// FILE:          SceneState.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     DeviceAdapters
//-----------------------------------------------------------------------------
// DESCRIPTION:   The simulated microscope's settings (SceneState.h): defaults
//                and the locked option/string accessors.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "SceneState.h"

#include "../Simulation/DyeLibrary.h"
#include "detector/CameraPresets.h"
#include "../Simulation/ScopeMovie.h"
#include "lightfield/SimPattern.h"
#include "SceneSettings.h"

#include <algorithm>
#include <cmath>

namespace isc {

const char* g_CellFieldCoreParam[CF_COUNT] = {
   nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
   "nucBaseMin",
   "nucBaseMax",
   "nucIrregMin",
   "nucIrregMax",
   "nucBendMin",
   "nucBendMax",
   "nucSmooth",
   "nucThickIrreg",
   "nucAsym",
   "nucWidestMin",
   "nucWidestMax",
   "mtStartDecayPct",
   "mtEndDecayPct",
   "mtDirKappa",
   nullptr,   // npcDensity: the engine option npc-density (BuildScopeSpec, BuildSampleSettings)
   "npcMinDistNm",
   "npcRadiusNm",
   "npcRingSepNm",
   "npcCornerSpreadNm",
   nullptr,   // laminDensity: the engine option lamin-density
   "laminNpcExclNm",
   "jitter",
   "cellElongMin",
   "cellElongMax",
   "cellBlob",
   "cellRough",
   "cellFractalDim",
   "nucLongMin",
   "nucLongMax",
   "nucRatioMin",
   "nucRatioMax",
   "nucHeightMin",
   "nucHeightMax",
   "nucOffsetFrac",
   "nucMargin",
   "cytoRimHeightMin",
   "cytoRimHeightMax",
   "cytoEdgeRiseMin",
   "cytoEdgeRiseMax",
   "cytoMidHeightMin",
   "cytoMidHeightMax",
   "cytoMidDistanceMin",
   "cytoMidDistanceMax",
   "cytoMaxSlope",
   "cytoDomeSlope",
   "cytoRelaxUm",
   "cytoRings",
   "cytoTheta",
   "allowPackRotation",
   "packFrac",
   "relaxIters",
   "relaxDamping",
   "mtWobbleTurn",
   "mtWobbleFactor",
   "mtStepLen",
   "mtSmoothLen",
   "mtMinTurnRadius",
   "mtMinSeparation",
   "mtMaxZSlope",
   "mtFootprintStartPct",
};

SceneState::SceneState()
{
   // CellField: the prototype's geometry (spec/PORT.md 4.2), a 7 um z slab
   // around the focal plane (0 = every dye), no focus offset (ZStage = 0 puts
   // the coverslip in focus), then the nucleus shape and microtubule start/end
   // at the core's defaults (engine/structure/params.h).
   // The nuclear pores at the core's defaults (engine/structure/params.h: 8 per um^2 of envelope, 180 nm apart, Nup96 rings of
   // 53.5 nm radius 50 nm apart, 12 nm corner arcs); the lamina at the engine's (2000 per um^2, an estimate; unlabelled by
   // default) and the core's 40 nm pore exclusion.
   const double cellFieldDefaults[CF_COUNT] = { 26.0, 0.70, 20.0, 30.0, 0.9, 0.0, 7.0,
      0.4, 0.9, 0.03, 0.2, 0.0, 0.3, 2.5, 0.1, 0.5, 0.2, 0.4, 1.6, 20.0, 1.5,
      8.0, 180.0, 53.5, 50.0, 12.0, 2000.0, 40.0,
      // the rest of the geometry: the core's defaults (engine/structure/params.h)
      1.0, 0.8, 1.0, 0.6, 0.05, 1.2, 8.0, 12.0, 0.6, 1.0, 0.2, 0.3, 0.1, 0.5, 0.2, 0.5, 0.1, 0.5, 2.0, 3.5, 0.1, 0.3, 2.0, 4.0, 1.0, 60.0, 256.0, 1.0, 1.0, 80.0, 0.55, 0.8, 1.05, 0.05, 1.5, 0.15, 0.05, 5.0,
      85.0 };
   for (int i = 0; i < CF_COUNT; ++i)
      cellField[i] = cellFieldDefaults[i];
   // Mean-field grid: 1 cell/pixel, 100 nm dye planes (the cli/viewer's wf-upscale / wf-plane-nm; 25 nm until
   // 2026-11-11, Quality Exhaustive; under TIRF the engine takes thinner ones, ScopeMovie.cpp kTirfPlanesPerDecay).
   const double wideFieldDefaults[WF_COUNT] = { 1.0, 100.0 };
   for (int i = 0; i < WF_COUNT; ++i)
      wideField[i] = wideFieldDefaults[i];
   // Directed drift: off (speeds 0), random direction per seed, no wander, 60 s correlation time.
   const double directedDriftDefaults[DD_COUNT] = { 0.0, 0.0, -1.0, 180.0, 0.0, 60.0, 0.0, 90.0 };
   for (int i = 0; i < DD_COUNT; ++i)
      directedDrift[i] = directedDriftDefaults[i];
   // BrightField: quality 3 (sources/upscaling/samples/slice 0 / -1 = from the
   // quality), condenser NA 0.4, 550 nm, 80000 photons/pixel/s, the PSF's
   // aberrations, the indices of medium / cytoplasm / nucleus / microtubule
   // (spec/BRIGHTFIELD.md), no absorption (unstained).
   const double brightFieldDefaults[BF_COUNT] = { 3, 0, 0, 0, -1, 0.4, 550, 80000, 1, 1.337, 1.35, 1.35, 1.48, 0 };
   for (int i = 0; i < BF_COUNT; ++i)
      brightField[i] = brightFieldDefaults[i];
   zernikeCoefficients_ = sim::FormatZernikeCoefficients(sim::ZernikePresetCoefficients(zernikePreset_));

   // The scope options with adapter defaults of their own: the labelling at
   // the default dye's mode suggestion, the QE curve of the default camera.
   // The labels: each target in its own mode (issue 15: no experiment-wide mode), the library's default (DNA-PAINT),
   // with its typical dye (Typical) -- microtubules ATTO 655, nuclear pores Cy3B, docking strands ATTO 655 -- or None
   // for a target that is off until labelled (the nuclear lamina: data/specimens.json defaultDye).
   using namespace sim;
   const int mode = DefaultDyeMode();
   for (int t = 0; t < TargetCount() && t < kMaxTargets; ++t)
   {
      const std::string prefix = TargetAt(t).prefix;
      options_[prefix + "-mode"] = mode;
      options_[prefix + "-dye"] = TargetAt(t).defaultNone ? DyeNoneChoice() : -1;
      options_[prefix + "-label-pct"] = TargetAt(t).typicalPct[mode];
      lastTargetMode[t] = mode;
   }
   options_["qe-curve"] = IndexOf(CameraIds(), DefaultCamera());
   cameraPreset = IndexOf(CameraIds(), DefaultCamera());
   // The light: the Auto preset (the labelled targets' presets combined: 561 + 640 nm, the multi-band filter set).
   ScopeLightPresetValues q;
   std::string err;
   if (ScopeAutoLightPreset(BuildScopeSpec(*this, 0, 0, 0, 0, 1), q, err))
   {
      SetLight("Auto", q.lasers, q.excitationFilter, q.dichroic, q.emissionFilter);
      options_["illum-bfp"] = q.bfpPosition;   // the geometry too (DNA-PAINT: HILO)
   }
}

int SceneState::MountedSpecimen() const
{
   const int n = static_cast<int>(sim::SpecimenIds().size());
   const int i = static_cast<int>(Option("specimen"));
   return i >= 0 && i < n ? i : 0;
}

int SceneState::MountedMode() const
{
   const int t = sim::SpecimenAt(MountedSpecimen()).firstTarget;
   return t >= 0 && t < kMaxTargets ? lastTargetMode[t].load() : -1;
}

double SceneState::EmGain() const
{
   const int p = cameraPreset.load();
   const double preamp = p >= 0 && p < static_cast<int>(sim::CameraIds().size()) ? sim::CameraPreamp(sim::CameraAt(p))
                                                                                  : sim::kDefaultPreampElectronsPerAdu;
   return sim::EmGainFromGain(preamp, gainElectronsPerAdu.load());
}

std::string SceneState::ZernikeCoefficients() const
{
   std::lock_guard<std::mutex> g(textMutex_);
   return zernikeCoefficients_;
}

void SceneState::SetZernikeCoefficients(const std::string& s)
{
   bool ok = false;
   const sim::ZernikeCoefficients z = sim::ParseZernikeCoefficients(s, ok);
   if (!ok)
      return;   // a malformed list leaves the previous (valid) one
   std::lock_guard<std::mutex> g(textMutex_);
   zernikeCoefficients_ = sim::FormatZernikeCoefficients(z);
}

std::string SceneState::ZernikePreset() const
{
   std::lock_guard<std::mutex> g(textMutex_);
   return zernikePreset_;
}

void SceneState::SetZernikePreset(const std::string& s)
{
   std::lock_guard<std::mutex> g(textMutex_);
   zernikePreset_ = s;
}

std::string SceneState::JavaHome() const
{
   std::lock_guard<std::mutex> g(textMutex_);
   return javaHome_;
}

void SceneState::SetJavaHome(const std::string& s)
{
   std::lock_guard<std::mutex> g(textMutex_);
   javaHome_ = s;
}

std::string SceneState::LightPreset() const
{
   std::lock_guard<std::mutex> g(textMutex_);
   return lightPreset_;
}

void SceneState::SetLightPreset(const std::string& s)
{
   std::lock_guard<std::mutex> g(textMutex_);
   lightPreset_ = s;
}

void SceneState::SetLight(const std::string& name, const std::vector<double>& lasers, const std::string& excitationFilter,
                          const std::string& dichroic, const std::string& emissionFilter)
{
   const std::vector<int>& lines = sim::LaserLines();
   for (size_t l = 0; l < lines.size() && l < lasers.size(); ++l)
      SetOption("laser-" + std::to_string(lines[l]), lasers[l]);
   SetOption("ex-filter", sim::IndexOf(sim::ExcitationFilterIds(), excitationFilter));
   SetOption("dichroic", sim::IndexOf(sim::DichroicIds(), dichroic));
   SetOption("em-filter", sim::IndexOf(sim::EmissionFilterIds(), emissionFilter));
   SetLightPreset(name);
}

std::string SceneState::GpuStatus() const
{
   std::lock_guard<std::mutex> g(textMutex_);
   return gpuStatus_;
}

void SceneState::SetGpuStatus(const std::string& s)
{
   std::lock_guard<std::mutex> g(textMutex_);
   gpuStatus_ = s;
}

double SceneState::Option(const std::string& option) const
{
   std::lock_guard<std::mutex> g(optionMutex_);
   auto it = options_.find(option);
   return it != options_.end() ? it->second : sim::ScopeSpecGet(sim::ScopeSpec(), option.c_str());
}

double SceneState::RescanMagnification() const
{
   if (static_cast<int>(Option("sim-type")) != sim::SIM_CSLM || !(Option("cslm-pinhole-au") > 0))
      return 1.0;
   return std::min(5.0, std::max(0.25, Option("cslm-rescan")));
}

void SceneState::SetOption(const std::string& option, double v)
{
   std::lock_guard<std::mutex> g(optionMutex_);
   options_[option] = v;
}

void SceneState::ClearOption(const std::string& option)
{
   std::lock_guard<std::mutex> g(optionMutex_);
   options_.erase(option);
}

bool SceneState::DyeEdit(const std::string& key, double& v) const
{
   std::lock_guard<std::mutex> g(optionMutex_);
   auto it = dyeEdits_.find(key);
   if (it == dyeEdits_.end())
      return false;
   v = it->second;
   return true;
}

void SceneState::SetDyeEdit(const std::string& key, double v)
{
   std::lock_guard<std::mutex> g(optionMutex_);
   dyeEdits_[key] = v;
}

void SceneState::ClearDyeEdit(const std::string& key)
{
   std::lock_guard<std::mutex> g(optionMutex_);
   dyeEdits_.erase(key);
}

void SceneState::ClearDyeEditsWithPrefix(const std::string& prefix)
{
   std::lock_guard<std::mutex> g(optionMutex_);
   for (auto it = dyeEdits_.begin(); it != dyeEdits_.end();)
      it = it->first.compare(0, prefix.size(), prefix) == 0 ? dyeEdits_.erase(it) : std::next(it);
}

std::map<std::string, double> SceneState::Options() const
{
   std::lock_guard<std::mutex> g(optionMutex_);
   return options_;
}

std::map<std::string, double> SceneState::DyeEdits() const
{
   std::lock_guard<std::mutex> g(optionMutex_);
   return dyeEdits_;
}

std::string SceneState::TextOption(const std::string& option) const
{
   std::lock_guard<std::mutex> g(optionMutex_);
   auto it = textOptions_.find(option);
   return it != textOptions_.end() ? it->second : sim::ScopeSpecGetText(sim::ScopeSpec(), option.c_str());
}

void SceneState::SetTextOption(const std::string& option, const std::string& v)
{
   std::lock_guard<std::mutex> g(optionMutex_);
   if (v.empty())
      textOptions_.erase(option);
   else
      textOptions_[option] = v;
}

std::map<std::string, std::string> SceneState::TextOptions() const
{
   std::lock_guard<std::mutex> g(optionMutex_);
   return textOptions_;
}

} // namespace isc
