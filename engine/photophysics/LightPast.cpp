// SPDX-License-Identifier: BSD-3-Clause
// A place's past light from its doses (LightPast.h). (Was in Slide.cpp until 2026-12-09.)
#include "photophysics/LightPast.h"

#include <algorithm>

namespace sim {

LightPast LightPastAt(double doseNow, double doseOther, double rate, double peakRate, double F)
{
   LightPast p;
   if (!(peakRate > 0))
      return p;   // dark now: nothing shows, no past needed
   const double r = rate / peakRate, bl = std::min(1.0, std::max(0.0, (r - 1e-3) / (1e-2 - 1e-3)));
   if (bl > 0)
      p.sec = bl * (doseNow / rate);
   const double other = (bl < 1 ? (1 - bl) * doseNow : 0.0) + doseOther;
   if (other > 0)
      p.exc = other * F / peakRate;
   return p;
}

} // namespace sim
