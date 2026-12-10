// SPDX-License-Identifier: BSD-3-Clause
// The WideField label mode's photophysics (WidefieldBleach.h).

#include "photophysics/WidefieldBleach.h"

#include <cmath>
#include <limits>

namespace sim {

namespace {
constexpr double kAvogadro = 6.02214076e23;
}

double WidefieldPhotophysics::CrossSectionUm2() const
{
   // ln(10) * 1000 * eps / N_A in cm^2, x 1e8 um^2/cm^2.
   return std::log(10.0) * 1000.0 * extinctionCoeff / kAvogadro * 1e8;
}

double WidefieldPhotophysics::EmissionRatePerSec(double I) const
{
   return quantumYield * CrossSectionUm2() * excitationPhotonsPerUm2PerSec * I;
}

double WidefieldPhotophysics::HalfTimeSec(double I) const
{
   const double k = EmissionRatePerSec(I);
   if (!Bleaches() || !(k > 0.0))
      return std::numeric_limits<double>::infinity();
   return photonBudget * std::log(2.0) / k;
}

double WidefieldBleachingPhotons(double eta, double budget, double d0, double dD)
{
   if (!(budget > 0.0))
      return eta * dD;
   return eta * budget * std::exp(-d0 / budget) * (1.0 - std::exp(-dD / budget));
}

} // namespace sim
