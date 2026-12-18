// SPDX-License-Identifier: BSD-3-Clause
// A fiducial bead's light through a light path (BeadEmission.h). (Was in Fiducials.cpp until 2026-12-09.)
#include "photons/BeadEmission.h"

#include "catalog/Catalog.h"
#include "catalog/Spectra.h"
#include "photons/StatePhysics.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace sim {

namespace {
constexpr double kLn2 = 0.6931471805599453;   // JS Math.LN2
} // namespace

double GoldScatteringUm2(double lambdaNm, double dNm)
{
   const GoldMieData& M = GoldMie();
   auto at = [](double minNm, double maxNm, double stepNm, double v, int& i, double& f) {
      const int n = static_cast<int>(std::floor((maxNm - minNm) / stepNm + 0.5));
      const double x = std::min(static_cast<double>(n), std::max(0.0, (v - minNm) / stepNm));
      i = std::min(n - 1, static_cast<int>(std::floor(x)));
      f = x - i;
      return n;
   };
   int i, j;
   double fi, fj;
   at(M.diameterMinNm, M.diameterMaxNm, M.diameterStepNm, dNm, i, fi);
   const int nL = at(M.lambdaMinNm, M.lambdaMaxNm, M.lambdaStepNm, lambdaNm, j, fj) + 1;
   auto S = [&](int a, int b) { return M.scatteringUm2[static_cast<size_t>(a) * nL + b]; };
   const double v = (S(i, j) * (1 - fj) + S(i, j + 1) * fj) * (1 - fi) + (S(i + 1, j) * (1 - fj) + S(i + 1, j + 1) * fj) * fi;
   // Below the table's smallest sphere: the dipole limit, sigma ~ d^6.
   return dNm < M.diameterMinNm ? v * std::pow(dNm / M.diameterMinNm, 6.0) : v;
}

bool FiducialPhotophysics(int t, const LightPath& lp, const FiducialLightOptions& o, std::vector<FiducialComponent>& out,
                          std::string& err)
{
   out.clear();
   if (t < 0 || t >= static_cast<int>(FiducialTypeIds().size()))
   {
      err = "fid-type " + std::to_string(t) + ": not one of 0.." + std::to_string(FiducialTypeIds().size() - 1);
      return false;
   }
   const FiducialTypeData& T = FiducialTypeAt(t);
   const double eqExt = FiducialEquivalentExtCoeff(), eqQy = FiducialEquivalentQy();
   for (int ci = 0; ci < T.componentCount; ++ci)
   {
      const FiducialComponentData& c = FiducialComponentAt(T.firstComponent + ci);
      const Spectrum* ex = SpectrumByKey(c.ex);
      const Spectrum* em = SpectrumByKey(c.em);
      if (!ex || !em)
      {
         err = std::string("fiducial component ") + c.id + ": no spectra";
         return false;
      }
      double emMaxNm = 0, best = -1;
      for (int i = 0; i < kSpectraGridN; i++)
         if ((*em)[static_cast<size_t>(i)] > best)
         {
            best = (*em)[static_cast<size_t>(i)];
            emMaxNm = SpectraGridNm(i);
         }
      const StateData sd = { true, 0.0, emMaxNm, eqExt, eqQy, false, c.ex, c.em, nullptr, false, 0.0, 0.0, 0.0, 0.0 };
      StatePhysics st;
      if (!StatePhotophysics(sd, lp, st, err))
         return false;
      const double kEmRef = eqQy * CrossSectionUm2(eqExt, *ex, c.exPeakNm) * PhotonFluxPerUm2(o.refKWcm2, c.exPeakNm);
      FiducialComponent fc;
      fc.id = c.id;
      fc.name = c.name;
      fc.lambdaNm = st.lambdaNm;
      fc.detectedPerSec = st.detectedPerSec;
      fc.detectedFraction = st.detectedFraction;
      fc.qe = st.qe;
      for (const StatePhysics::LineShare& l : st.lineShares)
         fc.lineShares.push_back({ l.nm, l.share });
      fc.bleachPerSec = c.bleaches && o.halfSec > 0 && kEmRef > 0 ? st.emissionPerSec / kEmRef * kLn2 / o.halfSec : 0.0;
      fc.emitters = o.dyes > 0 ? o.dyes : c.emitters;
      fc.refDiameterNm = T.refDiameterNm;
      out.push_back(fc);
   }
   if (T.scatterGold)
   {
      const double floorT = std::pow(10.0, -std::max(0.0, o.blockingOD));
      for (const LaserLine& l : lp.lasers)
      {
         const double flux = PhotonFluxPerUm2(l.kWPerCm2 * (1 - SampleAt(lp.dichroicT, l.nm)), l.nm);
         const double tr = std::max(SampleAt(lp.dichroicT, l.nm) * SampleAt(lp.emissionT, l.nm), floorT) * SampleAt(lp.qe, l.nm);
         if (!(flux > 0))
            continue;
         char b[64];
         FiducialComponent fc;
         std::snprintf(b, sizeof b, "scatter%g", l.nm);
         fc.id = b;
         std::snprintf(b, sizeof b, "scattered %g nm", l.nm);
         fc.name = b;
         fc.scatter = true;
         fc.lambdaNm = l.nm;
         fc.perUm2 = flux * lp.eta * tr;
         fc.qe = SampleAt(lp.qe, l.nm);
         fc.lineShares.push_back({ l.nm, 1.0 });
         out.push_back(fc);
      }
   }
   return true;
}

double BeadRatePerSec(const FiducialComponent& c, double dNm)
{
   return c.scatter ? c.perUm2 * GoldScatteringUm2(c.lambdaNm, dNm)
                    : c.emitters * std::pow(dNm / c.refDiameterNm, 3.0) * c.detectedPerSec;
}

} // namespace sim
