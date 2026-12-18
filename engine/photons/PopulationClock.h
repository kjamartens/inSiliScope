// SPDX-License-Identifier: BSD-3-Clause
// A continuous population's and a blink population's clocks on a host's clock map: the clock pair at a place, the
// epochs' decay rates, survival, and the mean photons per dye in a frame.
// (Was in scope/Movie.cpp; a file of photon generation since 2026-12-10. The helpers the per-cell and per-dye loops
// call are inline here: as functions of another file they cost live SIM3D WideField 8 %.)
#pragma once

#include "photons/ClockMapView.h"
#include "photons/LabelPhysics.h"
#include "photophysics/BlinkExpectation.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace sim {

// ---- a host's clock map (photons/ClockMapView.h; spec/ALGORITHM.md "Exact light history") ----
// A dye's clock there is a pair (a, b) at its place (ClockPairAt): its clock, or hazard, at T = tOpen and its rate
// per second after. Per mode:
//   GLOBAL (DNA-PAINT; a structure no light excites): the sample's time T itself;
//   DOSE (dSTORM, WideField): the dose a + b (T - tOpen), epoch e > 0 from the place's dose bound[e - 1] on; b = 0
//     (no light now): frozen, no photons;
//   ACTIVATION (PALM): the activation hazard a + b (T - tOpen) (a continuous population: its pre state, with the
//     photon budget's bleaching); the blinks run in T after their activation.

// Mean detected photons per dye of a decaying population in [t0, t1): rate x
// the integral of exp(-lambda t).
inline double MeanPhotons(double ratePerSec, double lambda, double t0, double t1)
{
   return lambda > 0 ? ratePerSec * (std::exp(-lambda * t0) - std::exp(-lambda * t1)) / lambda
                     : ratePerSec * (t1 - t0);
}

// A population's decay rate under a label's physics (per second): the
// WideField dyes' bleaching, the dSTORM initial ON's end, the PALM pre state's
// activation and bleaching.
inline double PopulationLambda(int state, const LabelPhysics& L)
{
   if (state == ISC_STATE_ALWAYS_ON)
      return L.photonBudget > 0 ? L.main.emissionPerSec / L.photonBudget : 0;
   if (state == ISC_STATE_INITIAL_ON)
      return L.initialOnSec > 0 ? 1 / L.initialOnSec : std::numeric_limits<double>::infinity();
   return L.kActPerSec + (L.prePhotonBudget > 0 ? L.pre.emissionPerSec / L.prePhotonBudget : 0);
}

// Whether a structure's clock changes with the height (TIRF's depth tables, HILO's shear).
bool MapZDependent(const ClockMapView& m, int st);

// A place's clock pair (world um) and, DOSE, its epochs' bounds (mc.bound.size() of them). blink: the blinks' (PALM:
// the activation alone), else a continuous population's (PALM's pre state: with its bleaching).
// (mc: the structure's clock, m.s[st], or its slice at z, ClockMapView::SliceAt: many places at one height.)
inline void ClockPairAt(const ClockMapView& m, const MapClock& mc, bool blink, double x, double y, double z, double& a,
                 double& b, double* bounds)
{
   if (mc.mode == ISC_CLOCK_GLOBAL)
   {
      a = mc.tOpen;
      b = 1.0;
      return;
   }
   if (mc.mode == ISC_CLOCK_DOSE)
   {
      a = m.Eval(mc.total, x, y, z, mc.totalC);
      b = m.Eval(mc.rate, x, y, z, mc.rateC);
      for (size_t e = 0; e < mc.bound.size(); ++e)
         bounds[e] = m.Eval(mc.bound[e], x, y, z);
      return;
   }
   a = m.HazardOf(mc, x, y, z, mc.tOpen);
   b = m.Eval(mc.rate, x, y, z, mc.rateC);
   if (!blink)
   {
      a += m.Eval(mc.bleachTotal, x, y, z);
      b += m.Eval(mc.bleachRate, x, y, z);
   }
}

inline void ClockPairAt(const ClockMapView& m, int st, bool blink, double x, double y, double z, double& a, double& b,
                 double* bounds)
{
   ClockPairAt(m, m.s[static_cast<size_t>(st)], blink, x, y, z, a, b, bounds);
}

// Each epoch's decay rate per clock second of a continuous population (PopulationLambda under the epoch's labels;
// none: the current spec's).
std::vector<double> EpochLambdas(const MapClock& mc, const std::vector<LabelPhysics>& cur, int st, int state);

// A continuous population's decay rate per second at a place's rate b (an infinite one: 0, it has no dye left).
inline double PopulationDecay(const MapClock& mc, const std::vector<double>& lam, double b)
{
   if (mc.mode == ISC_CLOCK_ACTIVATION)
      return b;
   const double r = mc.mode == ISC_CLOCK_GLOBAL ? 1.0 : b, l = lam.empty() ? 0.0 : lam.back();
   return r > 0 && std::isfinite(l) ? l * r : 0.0;
}

// ... its survival at the sample's time T at a place's clock pair (bounds: DOSE's) and its decay rate per second.
inline void PopulationAt(const MapClock& mc, const std::vector<double>& lam, double a, double b, const double* bounds,
                  double T, double& S, double& h)
{
   if (mc.mode == ISC_CLOCK_ACTIVATION)
   {
      S = std::exp(-(a + b * (T - mc.tOpen)));
      h = b;
      return;
   }
   const bool global = mc.mode == ISC_CLOCK_GLOBAL;
   const double tau = global ? T : a + b * (T - mc.tOpen);
   const size_t n = std::min(mc.epochs.size(), lam.size());
   auto start = [&](size_t e) { return e == 0 ? 0.0 : global ? mc.epochs[e].tStart : bounds[e - 1]; };
   double H = 0.0;
   for (size_t e = 0; e < n; ++e)
   {
      const double d = (e + 1 < n ? std::min(tau, start(e + 1)) : tau) - start(e);
      if (d > 0)
         H += lam[e] * d;
   }
   S = std::exp(-H);
   h = S > 0 ? PopulationDecay(mc, lam, b) : 0.0;
}

// The mean of exp(-h t) over [0, w) times w (exact for any h >= 0: expm1, no cancellation at a small h w).
inline double DecayWindow(double h, double w)
{
   return h > 0 ? -std::expm1(-h * w) / h : w;
}

// ... its mean photons per dye in [T, T + expSec) (rate: detected per second at the movie's light; the excitation's
// factor is the scene's plane factor): its survival at T x the window of its decay rate per second (a place the light
// barely reaches has a clock rate near 0: no difference of exponentials, which there is rounding noise).
inline double PopulationPhotons(const MapClock& mc, const std::vector<double>& lam, double rate, double a, double b,
                         const double* bounds, double T, double expSec)
{
   if (mc.mode == ISC_CLOCK_ACTIVATION)
      return rate * std::exp(-(a + std::max(0.0, b) * (T - mc.tOpen))) * DecayWindow(std::max(0.0, b), expSec);
   const bool global = mc.mode == ISC_CLOCK_GLOBAL;
   if (!global && !(b > 0))
      return 0.0;   // frozen: no light
   if (lam.size() == 1)
   {
      if (!std::isfinite(lam[0]))
         return 0.0;
      const double r = global ? 1.0 : b, tau = global ? T : a + b * (T - mc.tOpen);
      return rate * std::exp(-lam[0] * tau) * DecayWindow(lam[0] * r, expSec);
   }
   double S = 0, h = 0;
   PopulationAt(mc, lam, a, b, bounds, T, S, h);
   if (!(S > 0))
      return 0.0;
   return rate * S * DecayWindow(h, expSec);
}

// A kinetics row (ISC_KIN_*) as a blink segment from t0 on.
inline BlinkKineticsSegment KinSegment(const double* k, double t0)
{
   BlinkKineticsSegment g;
   g.tStart = t0;
   g.activationRatePerSec = k[ISC_KIN_ACTIVATION_RATE];
   g.onSec = k[ISC_KIN_ON_SEC];
   g.offSec = k[ISC_KIN_OFF_SEC];
   g.bleachProb = k[ISC_KIN_BLEACH_PROB];
   g.initialOnSec = k[ISC_KIN_INITIAL_ON_SEC];
   return g;
}

// A blink population at a place's clock pair: its clock at the sample's time T (t), the clock's rate (clock seconds
// per second; 0: frozen, no light) and its kinetics segments on that clock (ExpectedBlinkOnSeconds). PALM: the
// activation hazard a + b (T - tOpen) as the constant rate b since a / b before T, its blinks the last epoch's (without
// activation now: the hazard a spread over [0, tOpen]).
inline void BlinkClockAt(const MapClock& mc, double a, double b, const double* bounds, double T, double& t, double& rate,
                  std::vector<BlinkKineticsSegment>& segs)
{
   segs.clear();
   if (mc.mode == ISC_CLOCK_GLOBAL)
   {
      t = T;
      rate = 1.0;
      for (const MapEpoch& e : mc.epochs)
         segs.push_back(KinSegment(e.kin, e.tStart));
      return;
   }
   if (mc.mode == ISC_CLOCK_DOSE)
   {
      t = a + b * (T - mc.tOpen);
      rate = b;
      for (size_t e = 0; e < mc.epochs.size(); ++e)
         segs.push_back(KinSegment(mc.epochs[e].kin, e == 0 ? 0.0 : bounds[e - 1]));
      return;
   }
   rate = 1.0;
   segs.push_back(KinSegment(mc.epochs.back().kin, 0.0));
   if (b > 0)
   {
      t = a / b + (T - mc.tOpen);
      segs[0].activationRatePerSec = b;
      return;
   }
   t = T;
   segs[0].activationRatePerSec = mc.tOpen > 0 ? a / mc.tOpen : 0.0;
   if (mc.tOpen > 0)
   {
      segs.push_back(segs[0]);
      segs[1].tStart = mc.tOpen;
      segs[1].activationRatePerSec = 0.0;
   }
}

// ... its photons per dye in the exposure from clock t (rate: detected per second ON; clock rate r).
inline double BlinkPhotons(int mode, double rate, const std::vector<BlinkKineticsSegment>& segs, double t, double r,
                    double expSec)
{
   return r > 0 ? rate * ExpectedBlinkOnSeconds(mode, segs, t, t + r * expSec) / r : 0.0;
}

} // namespace sim
