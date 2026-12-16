// SPDX-License-Identifier: BSD-3-Clause
// A continuous population's and a blink population's clocks on a host's clock map: the clock pair at a place, the
// epochs' decay rates, survival, and the mean photons per dye in a frame.
// (Was in scope/Movie.cpp; a file of photon generation since 2026-12-10.)
#include "photons/PopulationClock.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace sim {

// Whether a structure's clock changes with the height (TIRF's depth tables, HILO's shear).
bool MapZDependent(const ClockMapView& m, int st)
{
   const MapClock& mc = m.s[static_cast<size_t>(st)];
   auto dep = [](const MapField& f) {
      for (const MapTerm& t : f)
         if (t.depth >= 0 || t.sx != 0.0 || t.sy != 0.0)
            return true;
      return false;
   };
   bool z = dep(mc.total) || dep(mc.rate) || dep(mc.bleachTotal) || dep(mc.bleachRate);
   for (const MapField& f : mc.bound)
      z = z || dep(f);
   for (const MapStep& p : mc.steps)
      z = z || dep(p.field);
   return z;
}

// Each epoch's decay rate per clock second of a continuous population (PopulationLambda under the epoch's labels;
// none: the current spec's).
std::vector<double> EpochLambdas(const MapClock& mc, const std::vector<LabelPhysics>& cur, int st, int state)
{
   std::vector<double> lam;
   for (const MapEpoch& e : mc.epochs)
      lam.push_back(PopulationLambda(state, e.labels ? (*e.labels)[static_cast<size_t>(st)] : cur[static_cast<size_t>(st)]));
   return lam;
}

} // namespace sim
