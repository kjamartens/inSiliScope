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
#include "sample/SampleForms.h"

#include <algorithm>
#include <cmath>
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
   double qe = 1;                 // the camera's quantum efficiency for its light (a dye's: StatePhysics::qe; scatter: at the line)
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

// A bead (or a clump drawn as one) as an emitter, in the FOV frame: its place and diameter (nm), its rate (detected
// photons per second at its excitation, before bleaching), its bleach rate and the time its decay starts at.
struct FiducialBeadSite
{
   double xUm, yUm, zNm, d;
   double rate, lambda, t0Sec;
};

namespace photons {

// The beads of one component as emitters, in the beads' order (2026-12-16: was written out in
// FluorescenceMovie::Begin). lightAt(xUm, yUm, zNm): the component's excitation factor at a bead; startAt(k, a): bead
// k's decay start for a factor a > 0; maxRate: the largest rate found.
template <class LightAt, class StartAt>
inline std::vector<FiducialBeadSite> BeadEmitters(const FiducialComponent& c, const sample::Beads& beads,
                                                  bool clumpsAsOne, double originXUm, double originYUm, double zRefUm,
                                                  LightAt&& lightAt, StartAt&& T0, double& maxRate)
{
   std::vector<FiducialBeadSite> out;
   for (size_t i = 0, j; i < beads.Count(); i = j)
   {
      // A clump (its beads share their address, consecutive) is drawn as one bead (fid-clumps-as-one, the user's
      // choice, 2026-10-30; Quality Exhaustive: each bead): a sphere of the beads' volume, d = (sum d^3)^(1/3), at
      // their centre of mass, with their summed light (gold too: its scatter is not by volume), its bleaching and
      // start the light-weighted means.
      for (j = i + 1; clumpsAsOne && j < beads.Count() && beads.SameClump(i, j); ++j) {}
      FiducialBeadSite e{ 0, 0, 0, 0, 0, 0, 0 };
      double vol = 0.0;
      for (size_t k = i; k < j; ++k)
      {
         const double dNm = beads.DiameterNm(k);
         const double xUm = beads.X(k) - originXUm, yUm = beads.Y(k) - originYUm,
                      zNm = (beads.Z(k) - zRefUm) * 1000.0;
         const double a = lightAt(xUm, yUm, zNm), rate = BeadRatePerSec(c, dNm) * a;
         if (!(rate > 0))
            continue;
         if (j - i == 1)
         {
            e = { xUm, yUm, zNm, dNm, rate, c.bleachPerSec * a, T0(k, a) };
            break;
         }
         const double v = dNm * dNm * dNm;
         e.xUm += v * xUm;
         e.yUm += v * yUm;
         e.zNm += v * zNm;
         vol += v;
         e.rate += rate;
         e.lambda += rate * c.bleachPerSec * a;
         e.t0Sec += rate * T0(k, a);
      }
      if (!(e.rate > 0))
         continue;
      if (j - i > 1)
      {
         e.xUm /= vol;
         e.yUm /= vol;
         e.zNm /= vol;
         e.d = std::cbrt(vol);
         e.lambda /= e.rate;
         e.t0Sec /= e.rate;
      }
      out.push_back(e);
      maxRate = std::max(maxRate, e.rate);
   }
   return out;
}

} // namespace photons

} // namespace sim
