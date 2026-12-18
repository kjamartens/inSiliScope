// SPDX-License-Identifier: BSD-3-Clause
// A structure's label in a light path: its dye in a mode, as the world label's kinetics vector
// (isc_world_set_label: dSTORM times scaled by the excitation relative to Dempsey et al. 2011's measurement
// conditions, the 405 nm and primed activation, the DNA-PAINT binding rate) and the photophysics of its states
// (photons/StatePhysics.h), with the free DNA-PAINT imager's light. (Was DyeLibrary.h until 2026-12-09; the data:
// catalog/Catalog.h.)
#pragma once

#include "photons/StatePhysics.h"

#include <string>
#include <vector>

namespace sim {

struct LabelPhysicsOptions
{
   double density = 0.7;     // site fraction
   double imagerNm = 0;      // DNA-PAINT imager concentration
   double paintKonPerMPerSec = 1e6, paintOnSec = 0.05;   // DNA-PAINT binding kinetics (the target's)
   // DNA-PAINT: the free imager emits nothing (the test specimen's perfect conditions): no imager background.
   bool darkImager = false;
   int orientationMode = 0;  // ISC_ORIENT_*
   double polarDeg = 90, azimuthDeg = 0, wobbleDeg = 0;
   int motion = 0;           // 0 = Static
   // The label linkage (ISC_LABEL_BINDER_NM .. LINKER_MAX_NM: binder, flexibility, linker min, max, nm); none = the
   // structure's built-in numbers (NaN in the label).
   bool hasLinkage = false;
   double linkageNm[4] = { 0, 0, 0, 0 };
};
// A structure's dye in its mode: the world label (isc_world_set_label
// layout) and per-state photophysics.
struct LabelPhysics
{
   EffectiveDye eff;
   int mode = 0;
   std::vector<double> label;   // ISC_LABEL_COUNT doubles
   StatePhysics main, pre;      // pre.emits only for a PALM dye with an emitting pre state
   double kActPerSec = 0, excitationScale = 1, onSecNow = 0;
   double photonBudget = 0, prePhotonBudget = 0;
   double imagerNm = 0, chamberHeightUm = 0;
   double initialOnSec = 0;     // the label's (scaled) dSTORM initial ON time
   // PALM: kActPerSec's parts (spontaneous, the 405 nm line's, the primed pair's): at a local excitation factor a the
   // activation is spont + lin a + quad a^2 (the activation lines taken to fall off as the main state's).
   bool hasActivationParts = false;
   double actSpont = 0, actLin = 0, actQuad = 0;
   bool preState = false;
   bool off = false;            // an off target (ScopeTargetOn false): density 0, no emitting state, no imager
   // The free imager's detected photons per pixel per second (DNA-PAINT):
   // c x N_A x chamber height x pixel area x its detected rate (no
   // depletion, no exclusion from cells; schnitzbauer2017).
   bool darkImager = false;   // LabelPhysicsOptions::darkImager: the two below are 0
   double ImagerBackgroundPerPxPerSec(double pixelUm) const;
   // ... per um of lit column (x the chamber height for epi; x the excitation's column integral otherwise).
   double ImagerPerPxPerUmPerSec(double pixelUm) const;
   // PALM: the activation's scale at excitation factor a ((spont + lin a + quad a^2) / kAct; 1 for the others).
   double ActivationScale(double a) const
   {
      return hasActivationParts && kActPerSec > 0 ? (actSpont + actLin * a + actQuad * a * a) / kActPerSec : 1.0;
   }
};
bool MakeLabelPhysics(const EffectiveDye& eff, const LightPath& lp, const LabelPhysicsOptions& o, LabelPhysics& out,
                      std::string& err);

} // namespace sim
