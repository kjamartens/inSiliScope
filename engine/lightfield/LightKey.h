// SPDX-License-Identifier: BSD-3-Clause
// The numbers that say which light a movie has: the keys of the caches made under it (plane factors, mean-field scenes, background and slide maps).
// (2026-12-16, the engine as libraries, phase 5e: LightKey was written out in FluorescenceMovie::Begin, AppendBeamKey
// was in scope/SpecLight.cpp; the numbers and their order unchanged.)
#pragma once

#include "lightfield/BfpField.h"
#include "lightfield/Excitation.h"
#include "lightfield/ScanSpot.h"
#include "lightfield/SimPattern.h"

#include <vector>

namespace sim {

// The beam set's numbers for a numeric cache key (BgMapCache: the background and slide maps are the mean light's, which
// a beam set changes; 2026-10-31: an Off movie after a SIM2D movie in one process took the pair's map).
inline void AppendBeamKey(std::vector<double>& key, const ExcitationSpec& e)
{
   if (e.maps)
   {
      // The maps' content hash in two exact halves (a double holds 32 bits exactly).
      key.push_back(-1.0);
      key.push_back(static_cast<double>(e.maps->Hash() >> 32));
      key.push_back(static_cast<double>(e.maps->Hash() & 0xffffffffull));
      key.push_back(e.pivotUm);
   }
   key.push_back(static_cast<double>(e.beams.beams.size()));
   if (e.beams.beams.empty())
      return;
   key.push_back(static_cast<double>(e.beams.polarization));
   key.push_back(static_cast<double>(e.beams.angles));
   key.push_back(e.beams.angle0Deg);
   key.push_back(e.fObjUm);
   key.push_back(e.lambdaRefNm);
   for (const Beam& b : e.beams.beams)
      for (int c = 0; c < kBeamColumns; ++c)
         key.push_back(BeamColumn(b, c));
}

namespace lightfield {

// A movie's light as numbers: the beam, its axis in the FOV's frame, a beam set's program and beams, the BFP maps'
// content, a scan's exposure and pinhole (pinholeAu: its size, read only with one), and last the focus zRefUm.
inline std::vector<double> LightKey(const ExcitationSpec& es, double axisXUm, double axisYUm, double zRefUm,
                                    bool pinhole, double pinholeAu)
{
   // (The pivot at kExciteKeyPivot, the focus last: the plane factor's key leaves the focus out.)
   std::vector<double> key = { static_cast<double>(es.profile), es.fwhmPct, es.fovSpanUm, es.bfp, es.na, es.nImm, es.nMed,
                   es.pivotUm, axisXUm, axisYUm, zRefUm };
   // A beam set: its program and beams (before the focus, which stays last).
   if (!es.beams.beams.empty())
   {
      const BeamSet& b = es.beams;
      // The first frame's index only under a phase drift: otherwise a state's light is its program index's
      // (LightField::Of), whatever frame the movie starts at, so a live producer's next frame finds its caches (the
      // background map, plane factors, mean-field scenes). The survey keys its base state itself (Survey).
      const bool drifts = b.driftTurnsPerSqrtSec > 0 || b.driftTurnsPerSec != 0;
      std::vector<double> k = { static_cast<double>(b.type), static_cast<double>(b.polarization),
                                static_cast<double>(b.phases), static_cast<double>(b.angles),
                                static_cast<double>(b.order), b.angle0Deg, b.phase0, b.driftTurnsPerSqrtSec,
                                b.driftTurnsPerSec, es.fObjUm, es.lambdaRefNm, static_cast<double>(es.seed),
                                es.expSec, drifts ? static_cast<double>(es.frame) : 0.0 };
      for (const Beam& bm : b.beams)
         for (int c = 0; c < kBeamColumns; ++c)
            k.push_back(BeamColumn(bm, c));
      // The phase matrix (none: nothing, the key as before): the pairs' differences.
      if (!b.pairPhaseDeg.empty())
      {
         k.push_back(-2.0);
         k.push_back(static_cast<double>(b.pairPhaseDeg.size()));
         k.insert(k.end(), b.pairPhaseDeg.begin(), b.pairPhaseDeg.end());
      }
      key.insert(key.end() - 1, k.begin(), k.end());
   }
   if (es.maps)
   {
      // The BFP light maps: their content (BfpLight::Hash: the equations, files, geometry and lines; the focus too
      // when the light depends on it).
      std::vector<double> k;
      AppendBeamKey(k, es);
      // CSLM: the exposure sets every frame's sweeps; a scan that never repeats over the frames makes each frame its
      // own light (its first frame's index, as a phase drift's).
      if (const ScanLight* sc = es.maps->Scan())
      {
         k.push_back(-3.0);
         k.push_back(es.expSec);
         // (a pinhole: the emission's light is the setting's, the frames' sweeps on the camera)
         k.push_back(ScanPeriodFrames(es.expSec, sc->Program().scanSec) == 0 && !pinhole ? static_cast<double>(es.frame)
                                                                                           : 0.0);
         k.push_back(pinhole ? pinholeAu : 0.0);
      }
      key.insert(key.end() - 1, k.begin(), k.end());
   }
   return key;
}

} // namespace lightfield
} // namespace sim
