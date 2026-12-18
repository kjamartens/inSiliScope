// SPDX-License-Identifier: BSD-3-Clause
// The sample's stage interface: the forms the sample hands to the next stages -- blinks per group with their frame buckets, bead rows, the uniform layers -- and the queries that fill them.
// (2026-12-11, the engine as libraries, phase 5c. The density planes and the index volume are forms too:
// sample/DensityPlanes.h, sample/IndexVolume.h.)
#pragma once

#include "sample/Sample.h"
#include "structure/BlinkEvent.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace sim {

// Indices into events of the blinks overlapping each frame [f, f+1), for f in
// [0, nFrames), in event order -- so a frame renders only its own emitters
// (and in the same order as scanning the whole list would), instead of every
// frame scanning every event of the movie. (Was in imaging/EmitterSplat until 2026-12-11.)
std::vector<std::vector<uint32_t>> BucketEventsByFrame(const std::vector<BlinkEvent>& events, long nFrames);

namespace sample {

// A movie's blinks: per group its events in the query's order (the splats' summation order) and, per frame, the
// indices of the events overlapping it.
struct EmitterBlocks
{
   size_t count = 0;                                            // the blinks of structures with a main group
   std::vector<std::vector<BlinkEvent>> byGroup;
   std::vector<std::vector<std::vector<uint32_t>>> buckets;    // [group][frame] -> indices into byGroup[group]
};

// all's blinks sorted into the groups: mainStructure[g] is group g's structure when the group takes blinks (a main
// group), -1 when it takes none (a pre state: no events, empty buckets). frames: the movie's.
void GroupEvents(const std::vector<BlinkEvent>& all, const std::vector<int>& mainStructure, long frames,
                 EmitterBlocks& out);

// The blinks of q (SampleSource::Events), or under a clock map (mapBuffer: SampleSource::EventsInMap, every dye on its
// own clock): the map is set before the query and removed after it, also when the query fails. mapSetSec: the time
// setting the map took.
bool Events(SampleSource& source, const SampleQuery& q, const std::vector<double>* mapBuffer,
            std::vector<BlinkEvent>& out, double* mapSetSec = nullptr);

// The continuous windows of q (SampleSource::Continuous), or under a clock map (SampleSource::ContinuousInMap: the
// structures of structMask, each window's clock and rate appended to clockRate), the map set and removed as above.
bool Continuous(SampleSource& source, const SampleQuery& q, const std::vector<double>* mapBuffer, int32_t structMask,
                std::vector<BlinkEvent>& out, std::vector<double>* clockRate);

// The fiducial beads of a window (SampleSource::Fiducials: ISC_FIDUCIAL_STRIDE doubles each), by name.
class Beads
{
public:
   // The beads whose centre lies in q's x-y window. False on a core failure.
   bool Query(SampleSource& source, const SampleQuery& q)
   {
      return source.Fiducials(q.x0Um, q.y0Um, q.x1Um, q.y1Um, rows_);
   }
   size_t Count() const { return rows_.size() / kStride; }
   // World um; the diameter in nm.
   double X(size_t i) const { return rows_[i * kStride + 3]; }
   double Y(size_t i) const { return rows_[i * kStride + 4]; }
   double Z(size_t i) const { return rows_[i * kStride + 5]; }
   double DiameterNm(size_t i) const { return rows_[i * kStride + 6]; }
   // Beads of one clump (the same tile and clump index; consecutive rows).
   bool SameClump(size_t i, size_t j) const
   {
      const double *a = &rows_[i * kStride], *b = &rows_[j * kStride];
      return b[0] == a[0] && b[1] == a[1] && b[2] == a[2];
   }

private:
   static constexpr size_t kStride = 7;   // ISC_FIDUCIAL_STRIDE (checked in SampleForms.cpp)
   std::vector<double> rows_;
};

// The uniform layers on the coverslip, um: the fluorescent slide's dye layer and the chamber of free imager.
struct UniformLayers
{
   double slideThicknessUm = 0;
   double chamberHeightUm = 0;
};

} // namespace sample
} // namespace sim
