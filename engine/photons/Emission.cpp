// SPDX-License-Identifier: BSD-3-Clause
// The emitting states of the labels, a group's rates per frame and the free imager's photons per frame (photons/Emission.h).
#include "photons/Emission.h"

namespace sim {
namespace photons {

std::vector<EmittingState> EmittingStates(const std::vector<LabelPhysics>& labels, const std::vector<char>& mounted)
{
   std::vector<EmittingState> wanted;
   for (int s = 0; s < static_cast<int>(labels.size()); ++s)
      for (bool pre : { false, true })
      {
         if (!mounted[static_cast<size_t>(s)])
            continue;
         const StatePhysics& st = pre ? labels[static_cast<size_t>(s)].pre : labels[static_cast<size_t>(s)].main;
         if (st.emits && st.detectedFraction >= kMinDetectedFraction && st.detectedPerSec > 0)
            wanted.push_back({ s, pre, &st });
      }
   return wanted;
}

EmitterGroup MakeEmitterGroup(const EmittingState& w, double kernelLambdaNm, double expSec)
{
   EmitterGroup g;
   g.structure = w.s;
   g.pre = w.pre;
   g.lambdaNm = kernelLambdaNm;
   g.detectedFraction = w.st->detectedFraction;
   g.detectedPerSec = w.st->detectedPerSec;
   g.perFrame = w.st->detectedPerSec * expSec;
   g.qe = w.st->qe;
   g.excitationPerSec = w.st->excitationPerSec;
   g.lifetimeSec = w.st->lifetimeSec;
   for (const StatePhysics::LineShare& l : w.st->lineShares)
      g.shares.push_back({ l.nm, l.share });
   return g;
}

double ImagerPerFrame(const std::vector<LabelPhysics>& labels, const std::vector<char>& mounted, double pixelUm,
                      double expSec)
{
   double imagerPerFrame = 0;
   for (size_t s = 0; s < labels.size(); ++s)
      if (mounted[s])
         imagerPerFrame = imagerPerFrame + labels[s].ImagerBackgroundPerPxPerSec(pixelUm);
   imagerPerFrame *= expSec;
   return imagerPerFrame;
}

double ImagerPerFrameThrough(const std::vector<LabelPhysics>& labels, const std::vector<char>& mounted, double pixelUm,
                             double expSec, const std::vector<double>& column)
{
   double imagerPerFrame = 0;
   for (size_t s = 0; s < labels.size(); ++s)
      if (mounted[s] && labels[s].ImagerPerPxPerUmPerSec(pixelUm) > 0)
         imagerPerFrame += labels[s].ImagerPerPxPerUmPerSec(pixelUm) * column[s] * expSec;
   return imagerPerFrame;
}

} // namespace photons
} // namespace sim
