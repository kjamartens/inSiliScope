// SPDX-License-Identifier: BSD-3-Clause
// One dye state in a light path: its excitation rate per dye (sum over the laser lines of cross section x photon
// flux x the dichroic's reflectance), emission rate (x QY), detected fraction (emission x dichroic T x emission
// filter T x camera QE), the PSF's effective wavelength and the detected photons per second; and its spectra.
// (Was in DyeLibrary.h; a header of its own since 2026-12-09.)
#pragma once

#include "catalog/Catalog.h"
#include "catalog/Spectra.h"
#include "lightfield/LightPath.h"

#include <string>
#include <vector>

namespace sim {

// Emission and detection of one state at illumination 1.
struct StatePhysics
{
   bool emits = false;   // false: a dark state (nothing else is set)
   double excitationPerSec = 0, emissionPerSec = 0, detectedFraction = 0, lambdaNm = 0, detectedPerSec = 0;
   // The camera's quantum efficiency for this state's light at the sensor (2026-12-18): the QE curve weighted by the
   // emission through the dichroic and the emission filter. detectedPerSec (electrons) = photons at the sensor x qe.
   double qe = 1;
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

} // namespace sim
