// SPDX-License-Identifier: BSD-3-Clause
// The photon generation's stage interface: the dye states that emit and their detected photons per frame, an emitter's excitation factor in the movie's light, and the free imager's and the flat background's photons per pixel per frame.
// (2026-12-11, the engine as libraries, phase 5c: was the group fill, the per-event factor calls and the background
// numbers of FluorescenceMovie::Begin / Render in ScopeMovie.cpp, the arithmetic unchanged. The factor per emitter is
// inline on purpose: it is called per blink and per dye window.)
#pragma once

#include "lightfield/Excitation.h"
#include "lightfield/LightField.h"
#include "photons/LabelPhysics.h"
#include "photons/StatePhysics.h"
#include "structure/BlinkEvent.h"

#include <vector>

namespace sim {
namespace photons {

// A (structure, state) detected less than this is skipped (no group, no kernel).
constexpr double kMinDetectedFraction = 1e-4;

// A mounted label's state that emits detected light: role 'pre' (PALM pre state), else 'main'.
struct EmittingState
{
   int s = 0;
   bool pre = false;
   const StatePhysics* st = nullptr;
};
// ... of the labels (mounted[s] != 0: structure s is of the mounted specimen), structure-major, main before pre.
std::vector<EmittingState> EmittingStates(const std::vector<LabelPhysics>& labels, const std::vector<char>& mounted);

// What a group emits: its structure and state, the detected light's PSF wavelength (the kernel's), the detected
// fraction and photons per second and per frame, the state's excitation rate and fluorescence lifetime (its
// single-photon cycle: the photon arrivals) and its excitation per laser line.
struct EmitterGroup
{
   int structure = 0;
   bool pre = false;       // role 'pre' (PALM pre state), else 'main'
   double lambdaNm = 0;
   double detectedFraction = 0, detectedPerSec = 0, perFrame = 0;
   double excitationPerSec = 0, lifetimeSec = 0;
   ExcitationShares shares;   // its state's excitation per laser line (Excitation.h)
};
// kernelLambdaNm: the state's detected wavelength on the kernels' grid; expSec: a frame.
EmitterGroup MakeEmitterGroup(const EmittingState& w, double kernelLambdaNm, double expSec);

// An emitter's excitation factor at its site in the movie's light: the excitation's, the frame's pattern state's,
// the cycle mean's (lightfield/LightField.h).
inline double Factor(const lightfield::LightField& light, const ExcitationShares& sh, const BlinkEvent& e)
{
   return light.At(sh, e.xUm, e.yUm, e.zNm);
}
inline double FrameFactor(lightfield::LightField& light, long f, const ExcitationShares& sh, const BlinkEvent& e)
{
   return light.AtFrame(f, sh, e.xUm, e.yUm, e.zNm);
}
inline double MeanFactor(const lightfield::LightField& light, const ExcitationShares& sh, const BlinkEvent& e)
{
   return light.MeanAt(sh, e.xUm, e.yUm, e.zNm);
}

// The free DNA-PAINT imager's detected photons per pixel per frame, the mounted labels' summed (uniform light, the
// whole chamber: LabelPhysics::ImagerBackgroundPerPxPerSec).
double ImagerPerFrame(const std::vector<LabelPhysics>& labels, const std::vector<char>& mounted, double pixelUm,
                      double expSec);
// ... through a detection that passes column[s] um of label s's column (a CSLM pinhole: the pass integrated over the
// chamber's heights; LabelPhysics::ImagerPerPxPerUmPerSec).
double ImagerPerFrameThrough(const std::vector<LabelPhysics>& labels, const std::vector<char>& mounted, double pixelUm,
                             double expSec, const std::vector<double>& column);
// The flat background per pixel per frame: the camera-side background photons plus the free imager's.
inline double FlatBackground(double backgroundPhotons, double imagerPerFrame) { return backgroundPhotons + imagerPerFrame; }

// A query's blinks kept for their groups (in place, the order kept): those whose structure has a main group
// (groupOf(structure) >= 0), each with its factor under a shaped beam (sharesOf(group): the group's line shares).
template <class GroupOf, class SharesOf>
inline void KeepGrouped(std::vector<BlinkEvent>& got, bool shaped, const lightfield::LightField& light, GroupOf&& groupOf,
                        SharesOf&& sharesOf)
{
   size_t kept = 0;
   for (BlinkEvent& e : got)
   {
      const int gi = groupOf(e.structure);
      if (gi < 0)
         continue;
      if (shaped)
         e.excite = Factor(light, sharesOf(gi), e);
      got[kept++] = e;
   }
   got.resize(kept);
}

} // namespace photons
} // namespace sim
