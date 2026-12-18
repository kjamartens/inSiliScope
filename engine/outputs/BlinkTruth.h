// SPDX-License-Identifier: BSD-3-Clause
// The ground truth of a group's drawn blinks in a frame: their rows, and their photon arrivals.
#pragma once

#include "base/Parallel.h"
#include "imaging/EmitterSplat.h"
#include "imaging/PsfTypes.h"
#include "outputs/GroundTruth.h"
#include "outputs/PhotonArrivals.h"
#include "structure/BlinkEvent.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>

namespace sim {
namespace outputs {

// The rows of a frame's blinks of one group as drawn (ev: the frame's events; binned: the binned regime drew them):
// each with its photons on the camera (x cfAt(xPx, yPx): a CSLM pinhole's sweep map, else 1) and the light under
// its PSF (bg: the frame before its blinks with its continuous light). The events in chunks on threads, the rows
// kept in event order. (2026-12-16: was written out in FluorescenceMovie::Render.)
template <class CfAt>
inline void BlinkRows(GroundTruth& gt, std::vector<std::vector<float>>& scratch, const std::vector<BlinkEvent>& ev,
                      bool binned, const PsfKernelCache* kern, double sigmaPx, double perFrame, double epd, int label,
                      long f, long gtBase, unsigned W, unsigned H, double pixelNm, double gdx, double gdy, double zf,
                      const std::vector<float>* illumField, double minPhotons, double coreHalf,
                      const std::vector<float>& gtBg, double originXUm, double originYUm, double zRefUm, CfAt&& cfAt)
{
   // The events in chunks on threads, each with a scratch image of its own; the rows kept in event order.
   const unsigned chunks = static_cast<unsigned>(std::min<size_t>(ev.size(), 16));
   if (scratch.size() < chunks)
      scratch.resize(chunks);
   std::vector<GroundTruth::Emitter> rows(ev.size());
   std::vector<char> keep(ev.size(), 0);
   ParallelFor(chunks, [&](unsigned c) {
      const size_t a = ev.size() * c / chunks, b = ev.size() * (c + 1) / chunks;
   std::vector<BlinkEvent> single(1);
   std::vector<FrameEmitter> one;
   for (size_t ei = a; ei < b; ++ei)
   {
      const BlinkEvent& e = ev[ei];
      single[0] = e;
      one.clear();
      CollectFrameEmitters(single, f, W, H, pixelNm, perFrame, gdx, gdy, kern, zf, illumField, one);
      if (one.empty())
         continue;
      const FrameEmitter& em = one[0];
      if (!gt.window.Owns(em.yPx))
         continue;   // (a movie in strips: another strip's)
      if (!binned && (em.photons < minPhotons || em.photons <= 0))
         continue;   // not drawn (blink-min-photons)
      if (em.photons < gt.minCorePhotons)
         continue;   // (in its core it is fewer still)
      // its core first: a blink short of the threshold there needs no footprint (the row is not kept)
      const double core = FootprintCore(W, H, kern, em.zIndex, sigmaPx, em.xPx, em.yPx, coreHalf);
      const double cfe = cfAt(em.xPx, em.yPx);
      if (!(em.photons * core * cfe >= gt.minCorePhotons))
         continue;
      const EmitterFootprint fp = FootprintWithCore(scratch[c], W, H, kern, em.zIndex, sigmaPx, em.xPx,
                                                    em.yPx, gtBg, core);
      GroundTruth::Emitter& r = rows[ei];
      r.frame = gtBase + f;
      r.kind = GroundTruth::Emitter_;
      r.regime = binned ? GroundTruth::Binned : GroundTruth::Splat;
      r.label = label;
      r.id = e.id;
      r.structure = e.structure;
      r.state = e.state;
      r.xUm = e.xUm + originXUm;
      r.yUm = e.yUm + originYUm;
      r.zUm = e.zNm / 1000.0 + zRefUm;
      r.xPx = em.xPx;
      r.yPx = em.yPx + gt.window.rowY0;
      r.zFocusNm = e.zNm - zf * 1000.0;
      r.onFraction = em.overlap;
      r.detected = em.photons;
      r.onCamera = em.photons * fp.onCamera * cfe;
      r.emitted = em.photons * epd;
      r.bg = fp.bg;
      r.bgCentre = fp.bgCentre;
      r.core = em.photons * fp.core * cfe;
      r.excite = e.excite;
      r.qe = label >= 0 && label < static_cast<int>(gt.labels.size()) ? gt.labels[static_cast<size_t>(label)].qe : 1.0;
      keep[ei] = r.core >= gt.minCorePhotons;
   }
   });
   for (size_t ei = 0; ei < ev.size(); ++ei)
      if (keep[ei])
         gt.emitters.push_back(rows[ei]);
}

// The photon arrivals of a frame's blinks of one group: every blink (no blink-min-photons, halo or core cut) as its
// dye's train over the part of the frame it is ON, each photon's landing point drawn from its PSF plane.
inline void BlinkArrivals(GroundTruth& gt, PhotonSink& ps, const std::vector<BlinkEvent>& ev, const PsfKernelCache* kern,
                          double sigmaPx, double perFrame, double excitationPerSec, double detectedPerSec,
                          double lifetimeSec, const WavelengthSampler& colour, long f, long gtBase, uint32_t phSeed,
                          unsigned W, unsigned H, double pixelNm, double gdx, double gdy, double zf,
                          const std::vector<float>* illumField, double t0Sec, double expSec)
{
   const double pd0 = detectedPerSec / excitationPerSec;
   const unsigned chunks = static_cast<unsigned>(std::min<size_t>(ev.size(), 16));
   std::vector<std::vector<Photon>> parts(chunks);
   std::vector<double> exps(chunks, 0.0), sats(chunks, 0.0);
   ParallelFor(chunks, [&](unsigned c) {
      std::vector<BlinkEvent> single(1);
      std::vector<FrameEmitter> one;
      std::vector<double> times;
      for (size_t ei = ev.size() * c / chunks; ei < ev.size() * (c + 1) / chunks; ++ei)
      {
         const BlinkEvent& e = ev[ei];
         single[0] = e;
         one.clear();
         CollectFrameEmitters(single, f, W, H, pixelNm, perFrame, gdx, gdy, kern, zf, illumField, one);
         if (one.empty())
            continue;
         const FrameEmitter& em = one[0];
         if (!gt.window.Owns(em.yPx) || !(em.photons > 0) || !(em.overlap > 0))
            continue;
         // Its light (the excitation's factor: the rate of its cycles) and its brightness (the
         // blink's own factor: the chance a cycle is detected).
         const double bright = e.brightness > 0 ? e.brightness : 1.0;
         const double light = em.photons / (perFrame * em.overlap * bright);
         // (to single precision: the excitation factor comes through the system's exp, whose last bit
         // differs between platforms; the list must not)
         const double kx = PhotonRound(excitationPerSec * light), pd = PhotonRound(pd0 * bright);
         const double a = std::max(static_cast<double>(f), e.tStart), b = std::min(f + 1.0, e.tEnd);
         const double s0 = t0Sec + a * expSec, s1 = t0Sec + b * expSec;
         PhotonRng u(phSeed, static_cast<uint32_t>(gtBase + f),
                     PhotonEmitterKey(e.id, e.structure, e.state) ^
                        static_cast<uint32_t>(std::llround((t0Sec + e.tStart * expSec) * 1e6)));
         times.clear();
         EmitterTrain(u, s0, s1, kx, pd, lifetimeSec, ps.opt.antibunch, times);
         exps[c] += em.photons;
         sats[c] += em.photons - EmitterRate(kx, pd, lifetimeSec, ps.opt.antibunch) * (s1 - s0);
         std::shared_ptr<const PsfSampler::Table> table = kern ? ps.sampler.For(*kern, em.zIndex) : nullptr;
         if (kern && !table)
            continue;
         for (double t : times)
         {
            double ox = 0, oy = 0;
            if (table)
               table->Draw(u, ox, oy);
            else
               PsfSampler::Gaussian(sigmaPx, u, ox, oy);
            const uint16_t nm = colour.Draw(u.Uniform());
            ps.Add(parts[c], t, em.xPx + ox, em.yPx + oy, gt.window.rowY0, PhotonDye, e.id, nm);
         }
      }
   });
   double ex = 0, sat = 0;
   for (unsigned c = 0; c < chunks; ++c)
   {
      ex += exps[c];
      sat += sats[c];
      if (c)
         parts[0].insert(parts[0].end(), parts[c].begin(), parts[c].end());
   }
   ps.saturated += sat;
   if (ps.Expect(PhotonDye, ex))
      ps.Take(gtBase + f, std::move(parts[0]));
}

} // namespace outputs
} // namespace sim
