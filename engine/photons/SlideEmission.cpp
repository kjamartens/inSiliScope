// SPDX-License-Identifier: BSD-3-Clause
// The fluorescent slide's dyes through a light path (SlideEmission.h). (Was in Slide.cpp until 2026-12-09.)
#include "photons/SlideEmission.h"

#include "catalog/Catalog.h"
#include "catalog/Spectra.h"
#include "photons/StatePhysics.h"

#include <algorithm>
#include <cmath>

namespace sim {

namespace {

constexpr double kLn2 = 0.6931471805599453;
constexpr double kAvogadroPerMicroMUm3 = 6.02214076e23 * 1e-6 * 1e-15;   // molecules per um^3 per uM

} // namespace

bool SlidePhotophysics(const SlideOptions& o, const LightPath& lp, double pixelUm, std::vector<SlideComponent>& out,
                       std::string& err)
{
   out.clear();
   if (o.dye < 0 || o.dye >= static_cast<int>(SlideDyeNames().size()))
   {
      err = "slide-dye " + std::to_string(o.dye) + ": not one of 0.." + std::to_string(SlideDyeNames().size() - 1);
      return false;
   }
   // The dyes as (id, state, the excitation peak the half-time is read at): Mix = TetraSpeck's components as equivalent
   // dyes (data/fiducials/types.json), else the library dye's main state.
   struct One { std::string id; StateData st; double exPeakNm; };
   std::vector<One> dyes;
   if (o.dye == 0)
   {
      const int t = IndexOf(FiducialTypeIds(), "TetraSpeck");
      if (t < 0)
      {
         err = "slide: no TetraSpeck type in data/fiducials";
         return false;
      }
      const FiducialTypeData& T = FiducialTypeAt(t);
      for (int ci = 0; ci < T.componentCount; ++ci)
      {
         const FiducialComponentData& c = FiducialComponentAt(T.firstComponent + ci);
         const Spectrum* em = SpectrumByKey(c.em);
         if (!SpectrumByKey(c.ex) || !em)
         {
            err = std::string("slide: fiducial component ") + c.id + ": no spectra";
            return false;
         }
         double emMaxNm = 0, best = -1;
         for (int i = 0; i < kSpectraGridN; i++)
            if ((*em)[static_cast<size_t>(i)] > best)
            {
               best = (*em)[static_cast<size_t>(i)];
               emMaxNm = SpectraGridNm(i);
            }
         dyes.push_back({ c.id, { true, 0.0, emMaxNm, FiducialEquivalentExtCoeff(), FiducialEquivalentQy(), false, c.ex,
                                  c.em, nullptr, false, 0.0, 0.0, 0.0, 0.0 }, c.exPeakNm });
      }
   }
   else
   {
      const DyeData& d = DyeAt(o.dye - 1);
      dyes.push_back({ d.id, d.main, d.main.parametric ? d.main.exPeakNm : d.main.exMaxNm });
   }
   const double perUm3 = std::max(0.0, o.concMicroM) * kAvogadroPerMicroMUm3;
   for (const One& d : dyes)
   {
      StatePhysics st;
      if (!StatePhotophysics(d.st, lp, st, err))
         return false;
      if (!st.emits || !(st.detectedPerSec > 0))
         continue;
      Spectrum ex, em;
      if (!StateSpectra(d.st, ex, em, err))
         return false;
      const double kEmRef = d.st.qy * CrossSectionUm2(d.st.extCoeff, ex, d.exPeakNm) *
                            PhotonFluxPerUm2(kSlideBleachRefKWcm2, d.exPeakNm);
      SlideComponent c;
      c.id = d.id;
      c.perPxUmSec = perUm3 * pixelUm * pixelUm * st.detectedPerSec;
      c.bleachPerSec = o.halfSec > 0 && kEmRef > 0 ? st.emissionPerSec / kEmRef * kLn2 / o.halfSec : 0.0;
      c.lambdaNm = st.lambdaNm;
      c.qe = st.qe;
      for (const StatePhysics::LineShare& l : st.lineShares)
         c.lineShares.push_back({ l.nm, l.share });
      out.push_back(c);
   }
   return true;
}

} // namespace sim
