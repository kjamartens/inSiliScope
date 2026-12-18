// SPDX-License-Identifier: BSD-3-Clause
// A dye state's spectra and its excitation, emission and detected rates under a light path (StatePhysics.h).
// (Was in DyeLibrary.cpp; a file of its own since 2026-12-09.)
#include "photons/StatePhysics.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

namespace sim {

namespace {
// A value the data gives (not the NaN sentinel).
inline bool Given(double v) { return !std::isnan(v); }
} // namespace

bool StateSpectra(const StateData& st, Spectrum& ex, Spectrum& em, std::string& err)
{
   if (st.parametric)
   {
      ex = ParametricExcitation(st.exPeakNm, st.exWidthNm);
      em = ParametricEmission(st.emPeakNm, st.emWidthNm);
      return true;
   }
   const Spectrum* a = SpectrumByKey(st.ex);
   const Spectrum* b = SpectrumByKey(st.em);
   if (!a || !b)
   {
      err = "state without spectra";
      return false;
   }
   ex = *a;
   em = *b;
   return true;
}

bool StatePhotophysics(const StateData& st, const LightPath& lp, StatePhysics& out, std::string& err)
{
   out = StatePhysics();
   if (st.isDark)
      return true;
   Spectrum ex, em;
   if (!StateSpectra(st, ex, em, err))
      return false;
   double kExc = 0;
   std::vector<StatePhysics::LineShare> perLine;
   for (const LaserLine& l : lp.lasers)
   {
      const double k = CrossSectionUm2(st.extCoeff, ex, l.nm) *
                       PhotonFluxPerUm2(l.kWPerCm2 * (1 - SampleAt(lp.dichroicT, l.nm)), l.nm);
      kExc += k;
      perLine.push_back({ l.nm, k });
   }
   const double kEm = st.qy * kExc;
   if (kExc > 0)
      for (const StatePhysics::LineShare& l : perLine)
         if (l.share > 0)
            out.lineShares.push_back({ l.nm, l.share / kExc });
   const Detection det = Detect(em, { &lp.dichroicT, &lp.emissionT, &lp.qe });
   out.emits = true;
   out.excitationPerSec = kExc;
   out.emissionPerSec = kEm;
   out.detectedFraction = det.fraction;
   out.lambdaNm = std::isfinite(det.lambdaNm) ? det.lambdaNm : st.emMaxNm;
   out.detectedPerSec = kEm * lp.eta * det.fraction;
   {
      const Detection atSensor = Detect(em, { &lp.dichroicT, &lp.emissionT });
      out.qe = atSensor.fraction > 0 ? std::min(1.0, det.fraction / atSensor.fraction) : 1.0;
   }
   out.color = st.emHex;
   out.lifetimeSec = Given(st.lifetimeNs) ? st.lifetimeNs * 1e-9 : 0.0;
   return true;
}

} // namespace sim
