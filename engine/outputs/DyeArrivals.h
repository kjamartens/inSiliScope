// SPDX-License-Identifier: BSD-3-Clause
// The photon arrivals of a movie's continuous dyes: a train per dye and frame of its window, each photon placed by its frame's drift and focus through the PSF plane there.
// (2026-12-16, the engine as libraries, phase 5e: was two lambdas in FluorescenceMovie::Begin, the statements
// unchanged. A train per frame, as a blink's: the list is the same however a recording is cut into movies.)
#pragma once

#include "imaging/PsfTypes.h"
#include "lightfield/LightField.h"
#include "motion/Drift.h"
#include "outputs/PhotonArrivals.h"
#include "photons/Emission.h"
#include "structure/BlinkEvent.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>

namespace sim {
namespace outputs {

struct DyeArrivals
{
   // The movie: the sink, its frames, pixel and focus, its drift per frame, its light, its span in the sample's time,
   // the sink's frame of its first frame, the dyes' seed, the window's first row, and whether the list is wanted.
   PhotonSink& ps;
   long N;
   double expSec, pixelNm, zStage;
   bool driftOn;
   const std::vector<DriftNm>& drift;
   lightfield::LightField& light;
   double t0, t1;
   long phBase;
   uint32_t phSeed;
   unsigned rowY0;
   bool on;
   std::vector<std::vector<Photon>> phLocal;   // per frame (sized by the caller: N when on)
   std::vector<double> phTimes;
   double phExp = 0, phSat = 0;
   long phSince = 0;

   // What a dye emits with: its group's kernel (not valid: the Gaussian of sigmaPx), colours and line shares, its
   // excitation and detected rates and lifetime, its population's detected rate, and whether its light steps with
   // the frame (a pattern, not the cycle mean).
   struct Source
   {
      const PsfKernelCache& kernel;
      double sigmaPx;
      const WavelengthSampler& colour;
      const ExcitationShares& shares;
      double excitationPerSec, detectedPerSec, lifetimeSec, rate;
      bool stepping;
   };

   // One dye: its window [tOn, tOff] in the sample's time, its factor a.
   void Dye(const BlinkEvent& e, const Source& g, double a, double tOn, double tOff)
   {
      if (!ps.Active() || !(g.excitationPerSec > 0))
         return;
      const double w0 = std::max(t0, tOn), w1 = std::min(t1, tOff);
      if (!(w1 > w0))
         return;
      const double pd = PhotonRound(g.detectedPerSec / g.excitationPerSec), tau = g.lifetimeSec;
      const uint32_t key = PhotonEmitterKey(e.id, e.structure, e.state);
      const bool ab = ps.opt.antibunch;
      const double xPx = e.xUm * 1000.0 / pixelNm, yPx = e.yUm * 1000.0 / pixelNm;
      int zLast = -1;
      std::shared_ptr<const PsfSampler::Table> table;
      const auto place = [&](PhotonRng& u) {
         for (double t : phTimes)
         {
            const long f = std::max(0L, std::min(N - 1, static_cast<long>(std::floor((t - t0) / expSec))));
            double dx = 0, dy = 0, zf = zStage;
            if (driftOn)
            {
               dx = drift[static_cast<size_t>(f)].x / pixelNm;
               dy = drift[static_cast<size_t>(f)].y / pixelNm;
               zf -= drift[static_cast<size_t>(f)].z / 1000.0;
            }
            double ox = 0, oy = 0;
            if (g.kernel.valid)
            {
               const int z = g.kernel.NearestZIndex(e.zNm / 1000.0 - zf);
               if (z != zLast || !table)
               {
                  table = ps.sampler.For(g.kernel, z);
                  zLast = z;
               }
               if (!table)
                  continue;
               table->Draw(u, ox, oy);
            }
            else
               PsfSampler::Gaussian(g.sigmaPx, u, ox, oy);
            const uint16_t nm = g.colour.Draw(u.Uniform());
            ps.Add(phLocal[static_cast<size_t>(f)], t, xPx + dx + ox, yPx + dy + oy, rowY0, PhotonDye,
                   e.id, nm);
         }
      };
      // A train per frame (as a blink's: the list is the same however a recording is cut into movies -- a live
      // sample's runs, a movie frame by frame), at that frame's light under a pattern stepping with the frame.
      const bool stepping = g.stepping;
      if (!stepping && !(a > 0))
         return;
      const long fa = std::max(0L, static_cast<long>(std::floor((w0 - t0) / expSec)));
      const long fb = std::min(N - 1, static_cast<long>(std::floor((w1 - t0) / expSec)));
      for (long f = fa; f <= fb; ++f)
      {
         const double s0 = std::max(w0, t0 + f * expSec), s1 = std::min(w1, t0 + (f + 1) * expSec);
         if (!(s1 > s0))
            continue;
         const double af = !stepping ? a : a > 0 ? photons::FrameFactor(light, f, g.shares, e) : 0.0;
         if (!(af > 0))
            continue;
         PhotonRng u(phSeed, static_cast<uint32_t>(phBase + f), key);
         phTimes.clear();
         const double kx = PhotonRound(g.excitationPerSec * af);   // (single precision: as a blink's)
         EmitterTrain(u, s0, s1, kx, pd, tau, ab, phTimes);
         phExp += g.rate * af * (s1 - s0);
         phSat += (g.rate * af - EmitterRate(kx, pd, tau, ab)) * (s1 - s0);
         place(u);
      }
      if (++phSince >= 4096)
      {
         // (the limit, checked as the dyes go: a refused list stops here)
         ps.saturated += phSat;
         ps.Expect(PhotonDye, phExp);
         phExp = phSat = 0;
         phSince = 0;
      }
   }
   // The photons made so far handed to the sink, the expectations with them.
   void Flush()
   {
      if (!on)
         return;
      ps.saturated += phSat;
      ps.Expect(PhotonDye, phExp);
      phExp = phSat = 0;
      phSince = 0;
      for (long f = 0; f < N; ++f)
         if (!phLocal[static_cast<size_t>(f)].empty())
         {
            ps.Take(phBase + f, std::move(phLocal[static_cast<size_t>(f)]));
            phLocal[static_cast<size_t>(f)].clear();
         }
   }
};

} // namespace outputs
} // namespace sim
