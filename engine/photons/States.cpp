// SPDX-License-Identifier: BSD-3-Clause
// The photons per dye of a population's weight entries and of an unweighted population in a frame (photons/States.h).
#include "photons/States.h"

#include "base/Parallel.h"

#include <algorithm>
#include <limits>

namespace sim {
namespace photons {

void LabelSegments(const LabelPhysics& label, std::vector<BlinkKineticsSegment>& out)
{
   out.assign(1, KinSegment(&label.label[ISC_LABEL_ACTIVATION_RATE], 0.0));
}

void BlinkEntryWeights(const States& st, const MapEntries& E, int structure, int mode, double rate,
                       const std::vector<uint8_t>& used, long f, std::vector<float>& wb)
{
   const MapClock& mc = st.map->s[static_cast<size_t>(structure)];
   const size_t n = E.Count();
   wb.assign(n, 0.0f);
   constexpr size_t kChunk = 2048;
   const bool all = used.size() != n;
   ParallelFor(static_cast<unsigned>((n + kChunk - 1) / kChunk), [&](unsigned c) {
      std::vector<BlinkKineticsSegment> segs;
      double la = std::numeric_limits<double>::quiet_NaN(), lb = la;
      const double* lbd = nullptr;
      float lv = 0.0f;
      for (size_t i = c * kChunk, e = std::min(n, i + kChunk); i < e; ++i)
      {
         if (!all && !used[i])
            continue;
         const double* bd = E.Bounds(i);
         if (!(E.a[i] == la && E.b[i] == lb && (!bd || std::equal(bd, bd + E.nBounds, lbd))))
         {
            double t = 0, r = 0;
            BlinkClockAt(mc, E.a[i], E.b[i], bd, st.t0Sec, t, r, segs);
            lv = static_cast<float>(BlinkPhotons(mode, rate, segs, t + r * (f * st.expSec), r, st.expSec));
            la = E.a[i];
            lb = E.b[i];
            lbd = bd;
         }
         wb[i] = lv;
      }
   });
}

void EntryWeights(const States& st, const MapEntries& En, int structure, const std::vector<double>& lam, double rate,
                  double tSec, std::vector<float>& wb)
{
   const MapClock& mc = st.map->s[static_cast<size_t>(structure)];
   const size_t n = En.Count();
   wb.assign(n, 0.0f);
   // (In runs on all cores, 2026-11-29: an entry's value is its clock pair's alone, so a run's first entry is
   // made afresh and the values are the serial loop's.)
   constexpr size_t kRun = 1 << 13;
   ParallelFor(static_cast<unsigned>((n + kRun - 1) / kRun), [&](unsigned c) {
      double la = std::numeric_limits<double>::quiet_NaN(), lb = la;
      float lv = 0.0f;
      const size_t i0 = static_cast<size_t>(c) * kRun, i1 = std::min(n, i0 + kRun);
      for (size_t i = i0; i < i1; ++i)
      {
         const double* bd = En.Bounds(i);
         if (!(i > i0 && En.a[i] == la && En.b[i] == lb && (!bd || std::equal(bd, bd + En.nBounds, En.Bounds(i - 1)))))
         {
            lv = static_cast<float>(PopulationPhotons(mc, lam, rate, En.a[i], En.b[i], bd, tSec, st.expSec));
            la = En.a[i];
            lb = En.b[i];
         }
         wb[i] = lv;
      }
   });
}

double BlinkFramePhotons(const States& st, int mode, double rate, const std::vector<BlinkKineticsSegment>& segs,
                         double clock, double clockRate, long f)
{
   return BlinkPhotons(mode, rate, segs, clock + clockRate * (f * st.expSec), clockRate, st.expSec);
}

double RateFramePhotons(const States& st, double rate, double lambda, long f)
{
   const double tf0 = st.t0Sec + f * st.expSec;
   return MeanPhotons(rate, lambda, tf0, tf0 + st.expSec);
}

void BlinkMeanFieldFrames(BlinkRegime& r, int mode, long frames, double expSec, double fovAreaUm2, double densityPerUm2,
                          double maxEmitters)
{
   r.mfFrame.assign(static_cast<size_t>(frames), 0);
   r.allMf = r.nZ > 0;
   for (long f = 0; f < frames; ++f)
   {
      const double t = r.refClock + r.refRate * (f * expSec);
      const double on = BlinkPhotons(mode, 1.0, r.refSegs, t, r.refRate, expSec) / expSec;
      const bool mf = r.nZ > 0 && (r.nSlab * on / fovAreaUm2 > densityPerUm2 ||
                                   r.nZ * on > maxEmitters);
      r.mfFrame[static_cast<size_t>(f)] = mf;
      r.anyMf = r.anyMf || mf;
      r.allMf = r.allMf && mf;
   }
}

std::vector<int> ContinuousStates(const LabelPhysics& L)
{
   std::vector<int> states;
   if (L.mode == MODE_WIDEFIELD)
      states.push_back(ISC_STATE_ALWAYS_ON);
   if (L.mode == MODE_DSTORM && L.initialOnSec > 0)
      states.push_back(ISC_STATE_INITIAL_ON);
   if (L.mode == MODE_PALM && L.preState)
      states.push_back(ISC_STATE_PRE);
   return states;
}

PopulationKinetics StateKinetics(const LabelPhysics& L, int state)
{
   const bool pre = state == ISC_STATE_PRE;
   const StatePhysics& st = pre ? L.pre : L.main;
   PopulationKinetics kin;
   if (state == ISC_STATE_ALWAYS_ON)
   {
      kin.budget = L.photonBudget;
      kin.lambda = kin.budget > 0 ? st.emissionPerSec / kin.budget : 0;
   }
   else if (state == ISC_STATE_INITIAL_ON)
      kin.lambda = 1 / L.initialOnSec;
   else
   {
      kin.budget = L.prePhotonBudget;
      kin.lambda = L.kActPerSec + (kin.budget > 0 ? st.emissionPerSec / kin.budget : 0);
   }
   kin.emissionPerSec = st.emissionPerSec;
   kin.rate = st.detectedPerSec;
   return kin;
}

} // namespace photons
} // namespace sim
