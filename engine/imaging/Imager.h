// SPDX-License-Identifier: BSD-3-Clause
// Image formation's stage interface: a frame's light terms (background, blinks, continuous dyes, beads, slide, test specimen, pinhole sweep), each added into the frame's expected photon image.
// (2026-12-11, the engine as libraries, phase 5c. The caller keeps the order of the terms: it is the frame's
// summation order, part of the output. An implementation: the movie's CPU imager, FluorescenceMovie::Impl::CpuImager
// (imaging/CpuImager.h); the GPU's blink splat wraps it, gpu/SplatStages.h.)
#pragma once

#include "imaging/ExpectedBatch.h"
#include "structure/BlinkEvent.h"

#include <cstddef>
#include <vector>

namespace sim {
namespace imaging {

// A frame as image formation sees it.
struct ImagerFrame
{
   long f = 0;
   double zUm = 0;       // the focus it is imaged at (the stage's, a drifting sample's dz lower)
   double zBaseUm = 0;   // the stage's focus
   double dxPx = 0, dyPx = 0;   // the sample's shift on the camera, pixels
   bool drift = false;   // the sample drifts (mean-field images at the frame's drift)
   bool rigid = true;    // no shift at all, the sample's or a host's: images that are the same every frame hold
};

// What drew a continuous population's frame.
enum class Drawn
{
   None,             // nothing (a blink population's frame drawn from its events)
   BlinkMeanField,   // a blinking label's mean-field frame
   MeanField,        // the mean-field scene's image
   PerDye            // its dye windows, splatted
};

class Imager
{
public:
   virtual ~Imager() = default;
   // A batch of frames f0 .. f0 + frames - 1: its start, before the frames' terms (the blinks of different frames may
   // come from different threads), and its end, after them: images[k] is frame f0 + k's expected photons, here or --
   // an imager of a device -- there (ExpectedBatch::device). The detector takes the batch (detector::Camera::Batch).
   virtual void BeginBatch(long f0, long frames)
   {
      (void)f0;
      (void)frames;
   }
   // sensor (2026-12-18), when given: the frames' expected photons at the sensor, images then being their expected
   // electrons (each term's photons x its quantum efficiency): the batch carries both.
   virtual ExpectedBatch EndBatch(long f0, long frames, std::vector<std::vector<float>>& images,
                                  std::vector<std::vector<float>>* sensor = nullptr)
   {
      (void)f0;
      ExpectedBatch b;
      b.host = sensor ? sensor : &images;
      b.electrons = sensor ? &images : nullptr;
      b.frames = frames;
      return b;
   }
   // The frame's background: assigns img (the first term).
   virtual void Background(const ImagerFrame& fr, std::vector<float>& img) = 0;
   // A group's blinks of the frame (+=): binned, else splatted.
   virtual void Blinks(const ImagerFrame& fr, size_t group, const std::vector<BlinkEvent>& events, bool binned,
                       std::vector<float>& img) = 0;
   // A continuous population's light (+=) into img and, when given, img2 alike.
   virtual Drawn Continuous(const ImagerFrame& fr, size_t population, std::vector<float>& img,
                            std::vector<float>* img2) = 0;
   // The fiducial beads, the fluorescent slide, the test specimen's chrome (+=).
   virtual void Beads(const ImagerFrame& fr, std::vector<float>& img) = 0;
   virtual void Slide(const ImagerFrame& fr, std::vector<float>& img) = 0;
   virtual void TestTarget(const ImagerFrame& fr, std::vector<float>& img) = 0;
   // A CSLM pinhole's sweep map of the frame over the fluorescence so far (x=), img and, when given, img2.
   virtual void PinholeSweep(const ImagerFrame& fr, std::vector<float>& img, std::vector<float>* img2) = 0;
};

} // namespace imaging
} // namespace sim
