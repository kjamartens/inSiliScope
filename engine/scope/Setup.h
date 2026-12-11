// SPDX-License-Identifier: BSD-3-Clause
// The setup of a spec (private to the orchestrator): everything a movie needs resolved once -- the frame's
// parameters, the world's settings and the field's query, the drift, the camera, light path, labels, excitation,
// beads, slide and test specimen.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#pragma once

#include "lightfield/Excitation.h"
#include "lightfield/LightPath.h"
#include "motion/Drift.h"
#include "photons/BeadEmission.h"
#include "photons/LabelPhysics.h"
#include "photons/SlideEmission.h"
#include "sample/Sample.h"
#include "sample/SampleForms.h"
#include "scope/ScopeInternal.h"
#include "scope/ScopeMovie.h"
#include "scope/SimulationParams.h"

#include <algorithm>
#include <vector>
#include <string>

namespace sim {

struct ScopeSetup
{
   SimulationParams p;
   SampleSettings cf;
   SampleQuery q;
   unsigned W = 0, H = 0;
   // A window of the sensor (window-rows; ScopeWindowRows): H of sensorH rows from rowY0; qWhole the whole sensor's
   // query. No window: sensorH = H, rowY0 = 0, qWhole = q.
   unsigned sensorH = 0, rowY0 = 0;
   bool window = false;
   SampleQuery qWhole;
   long N = 0;
   long seed = 0;
   double expSec = 0.05, t0Sec = 0.0;
   long frame0 = 0;   // the first frame's index in the sample's frame sequence (the frame program)
   // Sample drift: the per-frame displacement (nm, zero at frame 0) and its range.
   std::vector<DriftNm> drift;
   DriftBounds driftRange;
   bool driftOn = false;
   ScopeCamera camera;
   LightPath lp;
   std::vector<LabelPhysics> labels;
   Excitation excite;   // the excitation geometry (ScopeExcitationSpec)
   // The mounted specimen's structures (ScopeMountedStructures): only their labels render; another specimen's
   // labels exist in the world but have no sites (JS S.mounted).
   std::vector<int> mounted;
   bool Mounted(int s) const { return std::find(mounted.begin(), mounted.end(), s) != mounted.end(); }
   double meanFieldDensityPerUm2 = 20, meanFieldSlabNm = 500, meanFieldMaxEmitters = 5000;
   double blinkBinnedDensityPerUm2 = 12.5, blinkBinnedMaxEmitters = 1e9;
   double blinkMeanFieldDensityPerUm2 = 1e9, blinkMeanFieldMaxEmitters = 1e9;
   int blinkBinnedUpscale = 2;
   double blinkMinPhotons = 50;
   // fresh-basis: the mean-field bleach basis made for this movie (never an earlier movie's).
   bool freshBasis = false;
   // The fiducial beads (JS S.fid): on at fid-density > 0, the type and its components through the light path.
   bool fidOn = false;
   int fidType = 0;
   std::vector<FiducialComponent> fidComps;
   // The fluorescent slide (specimen 3): its thickness and dyes through the light path (none: off).
   sample::UniformLayers layers;   // the slide's dye layer and the chamber of free imager (sample/SampleForms.h)
   std::vector<SlideComponent> slideComps;
   // The test specimen (specimen 4) with its target unlabelled: its chrome's TetraSpeck components (perPxUmSec: detected
   // photons per equivalent dye per second; TestTargetPhotophysics), none otherwise.
   std::vector<SlideComponent> ttComps;
};

bool MakeScopeSetup(const ScopeSpec& spec, ScopeSetup& S, std::string& err);
void DriftInfo(const ScopeSetup& S, ScopeMovieInfo& info);
double DriftMarginUm(const ScopeSetup& S);

} // namespace sim
