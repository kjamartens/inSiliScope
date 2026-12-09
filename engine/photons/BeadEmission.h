// SPDX-License-Identifier: BSD-3-Clause
// A fiducial bead's light: each component of a bead type through a light path, per equivalent dye and at excitation 1.
// Light per component (FiducialPhotophysics): an equivalent dye
// (data/fiducials, balinovic2019) through the light path, a bead
// of diameter d holds emitters x (d / refDiameterNm)^3 of them;
// bleaching deterministic (the dyes bleach as their mean) at
// (kEm / kEm at the reference) x ln 2 / halfSec; gold also
// scatters each laser line (a Mie table) through the emission
// path, floored at 10^-blockingOD.
// (Was in Fiducials.h; a header of its own since 2026-12-09.)
#pragma once

#include "lightfield/Excitation.h"
#include "lightfield/LightPath.h"

#include <string>
#include <vector>

namespace sim {

// Gold's elastic scattering cross section at a wavelength and diameter, um^2 (the Mie table, bilinear, clamped to it;
// below its smallest sphere ~ d^6).
double GoldScatteringUm2(double lambdaNm, double dNm);

// One component of a bead type through a light path, at excitation 1 and per equivalent dye.
struct FiducialComponent
{
   std::string id, name;
   bool scatter = false;          // gold's elastic scatter of one laser line
   double lambdaNm = 0;           // its PSF wavelength
   double detectedPerSec = 0, detectedFraction = 0;
   ExcitationShares lineShares;
   double bleachPerSec = 0;       // the bleach hazard at excitation 1 (0: does not bleach)
   double emitters = 0, refDiameterNm = 100;
   double perUm2 = 0;             // scatter: detected photons per second per um^2 of cross section
};
struct FiducialLightOptions
{
   double dyes = -1;              // > 0: every component's equivalent dye count at the reference diameter
   double halfSec = 288, refKWcm2 = 1, blockingOD = 8;
};
// Bead type t (FiducialTypeIds() index) through lp (JS fiducialPhotophysics). False (with err) on a bad type.
bool FiducialPhotophysics(int t, const LightPath& lp, const FiducialLightOptions& o, std::vector<FiducialComponent>& out,
                          std::string& err);
// A component's detected photons per second from one bead of diameter dNm at excitation 1 (before bleaching).
double BeadRatePerSec(const FiducialComponent& c, double dNm);

} // namespace sim
