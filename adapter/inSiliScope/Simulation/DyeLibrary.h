///////////////////////////////////////////////////////////////////////////////
// FILE:          DyeLibrary.h
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   Dyes and their photophysics in a light path (issue 16).
//                From a dye
//                (library entry or one of three slots, with overrides), a
//                mode and the light path (LightPath.h) it gives, per
//                emitting state (main, pre): the excitation rate per dye
//                (sum over laser lines of cross section x photon flux x the
//                dichroic's reflectance), the emission rate (x QY), the
//                detected fraction (emission x dichroic T x emission filter
//                T x camera QE), the effective wavelength (the PSF's) and
//                the detected photons per second; and the world label's
//                kinetics (dSTORM times scaled by the excitation relative
//                to Dempsey et al. 2011's measurement conditions, the 405 nm
//                and primed activation, the DNA-PAINT binding rate).
//                Data: DyeLibraryData.inc, generated from data/dyes by
//                tools/gen_dye_library.mjs (never edit it by hand).
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#pragma once

#include "catalog/Catalog.h"
#include "lightfield/LightPath.h"
#include "catalog/Spectra.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace sim {

// Emission and detection of one state at illumination 1.
struct StatePhysics
{
   bool emits = false;   // false: a dark state (nothing else is set)
   double excitationPerSec = 0, emissionPerSec = 0, detectedFraction = 0, lambdaNm = 0, detectedPerSec = 0;
   const char* color = nullptr;
   double lifetimeSec = 0;   // the state's fluorescence lifetime (StateData::lifetimeNs)
   // Each laser line's share of the excitation (lines with none left out; Excitation.h: TIRF's depth depends on the
   // wavelength).
   struct LineShare { double nm, share; };
   std::vector<LineShare> lineShares;
};
bool StatePhotophysics(const StateData& st, const LightPath& lp, StatePhysics& out, std::string& err);
// A state's excitation and emission spectra on the spectra grid (the data's
// FPbase curves, or the parametric ones); false (with err) for a dark state.
bool StateSpectra(const StateData& st, Spectrum& ex, Spectrum& em, std::string& err);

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
