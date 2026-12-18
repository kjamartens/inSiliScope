// SPDX-License-Identifier: BSD-3-Clause
// The fluorescent slide's emission: each of its dyes through a light path, as detected photons per pixel per um of
// layer per second and its bleach hazard, at excitation 1 (spec/ALGORITHM.md "Fluorescent slide": slide-conc-micromolar
// of each dye; Mix = TetraSpeck's four components as equivalent dyes, or one library dye's main state; the dyes bleach
// as their mean, at (kEm / kEm at 1 kW/cm^2 at the dye's excitation peak) x ln 2 / slide-bleach-half-sec, as the beads).
// (Was in Slide.h; a header of its own since 2026-12-09.)
#pragma once

#include "catalog/SlideDyes.h"
#include "lightfield/Excitation.h"
#include "lightfield/LightPath.h"

#include <string>
#include <vector>

namespace sim {

// The bleach half-time is given at this intensity, kW/cm^2, at the dye's excitation peak.
constexpr double kSlideBleachRefKWcm2 = 1.0;

struct SlideOptions
{
   int dye = 0;                  // SlideDyeNames() index
   double thicknessUm = 5, concMicroM = 10, halfSec = 900;
};
// One dye of the slide through a light path, at excitation 1.
struct SlideComponent
{
   std::string id;
   double perPxUmSec = 0;        // detected photons per pixel per um of layer per second
   double bleachPerSec = 0;      // the bleach hazard (0: does not bleach)
   double lambdaNm = 0;
   double qe = 1;                // the camera's quantum efficiency for its light (StatePhysics::qe)
   ExcitationShares lineShares;
};
// The slide's dyes through lp at camera pixels of pixelUm (left out: those no laser excites or the path does not detect).
// False (with err) on a bad dye.
bool SlidePhotophysics(const SlideOptions& o, const LightPath& lp, double pixelUm, std::vector<SlideComponent>& out,
                       std::string& err);

} // namespace sim
