// SPDX-License-Identifier: BSD-3-Clause
// The WideField label mode's photophysics in physical units: emission rate, bleaching by an emitted-photon budget, the photons of a frame.
//
// Per dye at pattern value I:
//   sigma = ln(10) 1000 eps / N_A      absorption cross-section
//   k_em  = QY sigma Phi I             emitted photons / s
//   S     = exp(-D / B)                surviving fraction at dose D
// Camera photons per frame from nb bleaching / np persistent dyes, frame-start dose D0, frame dose dD = k_em t_exp
// (eta the collection efficiency):
//   nb eta B exp(-D0/B) (1 - exp(-dD/B))   (exact frame integral)
//   np eta dD
// Was part of PlaneConvolution.h until 2026-12-10.

#pragma once

namespace sim {

struct WidefieldPhotophysics
{
   double excitationPhotonsPerUm2PerSec = 4e8; // Phi at pattern value 1 (~0.0125 W/cm^2 at 640 nm)
   double quantumYield = 0.7;
   double photonBudget = 5000.0;   // emitted photons per dye before it bleaches (1/e); <= 0: never bleaches
   double extinctionCoeff = 270000.0; // M^-1 cm^-1

   double CrossSectionUm2() const;                // 3.8235e-13 * eps
   double EmissionRatePerSec(double I) const;     // k_em
   double HalfTimeSec(double I) const;            // B ln2 / k_em (infinity if it never bleaches)
   bool Bleaches() const { return photonBudget > 0.0; }
};

// Camera photons per bleaching dye in one frame (before QE): the exact
// integral of eta k_em exp(-D/B) over the frame.
double WidefieldBleachingPhotons(double eta, double budget, double d0, double dD);

} // namespace sim
