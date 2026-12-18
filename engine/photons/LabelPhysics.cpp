// SPDX-License-Identifier: BSD-3-Clause
// A label's physics (LabelPhysics.h): the world label's kinetics vector from the dye, its mode and the light, and
// the free DNA-PAINT imager's detected light. (Was in DyeLibrary.cpp until 2026-12-09.)
#include "photons/LabelPhysics.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

namespace sim {

namespace {
// JS `v ?? d` for a NaN-sentinel value.
inline double Or(double v, double d) { return std::isnan(v) ? d : v; }

// AVOGADRO x 1e-9 x 1e-15: molecules per um^3 at 1 nM (JS AVOGADRO_PER_NM_UM3, same operand order).
const double kAvogadroPerNmUm3 = 6.02214076e23 * 1e-9 * 1e-15;
} // namespace

double LabelPhysics::ImagerPerPxPerUmPerSec(double pixelUm) const
{
   if (mode != MODE_DNA_PAINT || !main.emits || darkImager)
      return 0;
   return std::max(0.0, imagerNm) * kAvogadroPerNmUm3 * pixelUm * pixelUm * main.detectedPerSec;
}

double LabelPhysics::ImagerBackgroundPerPxPerSec(double pixelUm) const
{
   if (mode != MODE_DNA_PAINT || !main.emits || darkImager)
      return 0;
   return std::max(0.0, imagerNm) * kAvogadroPerNmUm3 * chamberHeightUm * pixelUm * pixelUm * main.detectedPerSec;
}

bool MakeLabelPhysics(const EffectiveDye& eff, const LightPath& lp, const LabelPhysicsOptions& o, LabelPhysics& out,
                      std::string& err)
{
   out = LabelPhysics();
   out.darkImager = o.darkImager;
   out.eff = eff;
   const DyeData& dye = out.eff.dye;
   const int mode = eff.mode;
   const ModeData& m = dye.modes[mode];
   out.mode = mode;
   if (!StatePhotophysics(dye.main, lp, out.main, err))
      return false;
   if (mode == MODE_PALM && dye.pre.present && !StatePhotophysics(dye.pre, lp, out.pre, err))
      return false;
   // kinetics: activationRatePerSec, onSec, offSec, bleachProb, photonCV, initialOnSec
   double act = 0, onSec = std::max(1e-6, Or(m.onSec, 0.05)), offSec = 1.0, bleachProb = 1.0;
   const double photonCV = std::max(0.0, Or(m.photonCV, 0.5));
   double initialOnSec = 0;
   double kAct = 0, excitationScale = 1;
   if (mode == MODE_DSTORM)
   {
      // ON time, spontaneous dark time and initial ON time are given at the
      // reference light path (Dempsey et al. 2011's measurement intensity)
      // and scale as 1 / (excitation rate / kExcRef); the 405 nm activation
      // adds to the return rate (dye_library.js labelPhotophysics).
      excitationScale = out.main.emits && m.kExcRef > 0 ? std::max(1e-6, out.main.excitationPerSec / m.kExcRef) : 1;
      onSec = std::max(1e-6, Or(m.onSec, 0.02) / excitationScale);
      kAct = excitationScale / std::max(1e-6, m.offSec) +
             Or(m.activation405PerKWcm2PerSec, 0) * LaserIntensityAt(lp, 405);
      act = kAct;
      offSec = 1 / kAct;
      bleachProb = m.bleachProb;
      initialOnSec = Or(m.initialOnSec, 0) / excitationScale;
   }
   else if (mode == MODE_PALM)
   {
      kAct = Or(m.spontaneousActivationPerSec, 0) + Or(m.activation405PerKWcm2PerSec, 0) * LaserIntensityAt(lp, 405);
      if (m.primed.present)
         kAct += m.primed.perKWcm2SqPerSec * LaserIntensityIn(lp, m.primed.primeLoNm, m.primed.primeHiNm) *
                 LaserIntensityIn(lp, m.primed.convertLoNm, m.primed.convertHiNm);
      out.hasActivationParts = true;
      out.actSpont = Or(m.spontaneousActivationPerSec, 0);
      out.actLin = Or(m.activation405PerKWcm2PerSec, 0) * LaserIntensityAt(lp, 405);
      out.actQuad = m.primed.present ? m.primed.perKWcm2SqPerSec *
                                          LaserIntensityIn(lp, m.primed.primeLoNm, m.primed.primeHiNm) *
                                          LaserIntensityIn(lp, m.primed.convertLoNm, m.primed.convertHiNm)
                                     : 0.0;
      act = kAct;
      offSec = Or(m.offSecBetweenBlinks, 0.5);
      bleachProb = Or(m.bleachProb, 1);
   }
   else if (mode == MODE_DNA_PAINT)
   {
      // The binding kinetics are the target's (o.paint*: data/specimens.json paint, <prefix>-paint-*), not the dye's.
      onSec = std::max(1e-6, o.paintOnSec);
      kAct = o.paintKonPerMPerSec * std::max(0.0, o.imagerNm) * 1e-9;
      act = kAct;
   }
   if (o.motion != 0)
   {
      err = "motion is not implemented yet (only Static)";
      return false;
   }
   if (o.orientationMode < 0 || o.orientationMode > 2)
   {
      err = "orientation is not one of Free, Fixed, Random";
      return false;
   }
   out.preState = out.pre.emits || (mode == MODE_PALM && dye.pre.present);
   out.label.assign(ISC_LABEL_COUNT, 0.0);
   out.label[ISC_LABEL_DENSITY] = o.density;
   out.label[ISC_LABEL_FLUORESCENT_FRACTION] = dye.fluorescentFraction;
   out.label[ISC_LABEL_MODE] = mode;
   out.label[ISC_LABEL_ACTIVATION_RATE] = act;
   out.label[ISC_LABEL_ON_SEC] = onSec;
   out.label[ISC_LABEL_OFF_SEC] = offSec;
   out.label[ISC_LABEL_BLEACH_PROB] = bleachProb;
   out.label[ISC_LABEL_PHOTON_CV] = photonCV;
   out.label[ISC_LABEL_INITIAL_ON_SEC] = initialOnSec;
   out.label[ISC_LABEL_PRE_STATE] = out.preState ? 1 : 0;
   out.label[ISC_LABEL_ORIENT_MODE] = o.orientationMode;
   out.label[ISC_LABEL_ORIENT_POLAR_DEG] = o.polarDeg;
   out.label[ISC_LABEL_ORIENT_AZIMUTH_DEG] = o.azimuthDeg;
   out.label[ISC_LABEL_WOBBLE_DEG] = o.wobbleDeg;
   for (int i = 0; i < 4; ++i)
      out.label[ISC_LABEL_BINDER_NM + i] = o.hasLinkage ? o.linkageNm[i] : std::numeric_limits<double>::quiet_NaN();
   out.kActPerSec = kAct;
   out.excitationScale = excitationScale;
   out.onSecNow = onSec;
   out.initialOnSec = initialOnSec;
   out.photonBudget = Or(m.photonBudget, mode == MODE_WIDEFIELD ? 100000 : 0);
   out.prePhotonBudget = Or(m.prePhotonBudget, 0);
   out.imagerNm = o.imagerNm;
   out.chamberHeightUm = lp.chamberHeightUm;
   return true;
}

} // namespace sim
