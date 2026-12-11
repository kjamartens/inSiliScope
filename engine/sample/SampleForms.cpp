// SPDX-License-Identifier: BSD-3-Clause
// The sample's forms filled: blinks into groups and frame buckets, and the event and window queries with their clock map.
#include "sample/SampleForms.h"

#include "base/Timing.h"
#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>

namespace sim {

std::vector<std::vector<uint32_t>> BucketEventsByFrame(const std::vector<BlinkEvent>& events, long nFrames)
{
   std::vector<std::vector<uint32_t>> buckets(static_cast<size_t>(std::max(0L, nFrames)));
   for (size_t i = 0; i < events.size(); ++i)
   {
      const BlinkEvent& e = events[i];
      if (!(e.tEnd > 0.0) || !(e.tStart < static_cast<double>(nFrames)))
         continue;
      long f0 = std::max(0L, static_cast<long>(std::floor(e.tStart)));
      long f1 = std::min(nFrames - 1, static_cast<long>(std::floor(e.tEnd)));
      for (long f = f0; f <= f1; ++f)
         buckets[static_cast<size_t>(f)].push_back(static_cast<uint32_t>(i));
   }
   return buckets;
}

namespace sample {

static_assert(ISC_FIDUCIAL_STRIDE == 7, "sample::Beads reads rows of 7 doubles");

void GroupEvents(const std::vector<BlinkEvent>& all, const std::vector<int>& mainStructure, long frames,
                 EmitterBlocks& out)
{
   const auto grouped = [&](int structure) {
      for (int s : mainStructure)
         if (s == structure)
            return true;
      return false;
   };
   out.count = 0;
   for (const BlinkEvent& e : all)
      if (grouped(e.structure))
         ++out.count;
   out.byGroup.assign(mainStructure.size(), {});
   out.buckets.assign(mainStructure.size(), {});
   for (size_t gi = 0; gi < mainStructure.size(); ++gi)
   {
      // (a main group's structure has a group: the blinks kept, in their order)
      if (mainStructure[gi] >= 0)
         for (const BlinkEvent& e : all)
            if (e.structure == mainStructure[gi])
               out.byGroup[gi].push_back(e);
      out.buckets[gi] = BucketEventsByFrame(out.byGroup[gi], frames);
   }
}

bool Events(SampleSource& source, const SampleQuery& q, const std::vector<double>* mapBuffer,
            std::vector<BlinkEvent>& out, double* mapSetSec)
{
   if (!mapBuffer)
      return source.Events(q, out);
   const auto tPart = TimingClock::now();
   const bool mapOk = source.SetClockMap(mapBuffer);
   if (mapSetSec)
      *mapSetSec = TimingSince(tPart);
   const bool ok = mapOk && source.EventsInMap(q, out);
   source.SetClockMap(nullptr);
   return ok;
}

bool Continuous(SampleSource& source, const SampleQuery& q, const std::vector<double>* mapBuffer, int32_t structMask,
                std::vector<BlinkEvent>& out, std::vector<double>* clockRate)
{
   if (!mapBuffer)
      return source.Continuous(q, out);
   const bool ok = source.SetClockMap(mapBuffer) && source.ContinuousInMap(q, out, clockRate, structMask);
   source.SetClockMap(nullptr);
   return ok;
}

} // namespace sample
} // namespace sim
