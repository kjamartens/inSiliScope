// SPDX-License-Identifier: BSD-3-Clause
// The fluorescent slide's image (specimen 3; spec/ALGORITHM.md "Fluorescent slide"): a uniform layer of dye on the
// coverslip. Its light per pixel is the free imager's model (Excitation::ImagerMap): every height of the layer, lit
// by the beam, collected defocused onto the pixel -- exact for an unbleached layer. Bleaching is per pixel column
// (the user's choice, 2026-10-30): the pixel's light x the survival of the column under it, each height at its own
// excitation (HILO's tilted sheet, TIRF's depth) and the column's past light (photophysics/LightPast.h); the
// defocus blur of the bleached pattern is left out. Deterministic. (Was Slide.h until 2026-12-09; the dyes' emission:
// photons/SlideEmission.h.)
#pragma once

#include "imaging/PsfKernelCache.h"
#include "lightfield/Excitation.h"
#include "photons/SlideEmission.h"

#include <complex>
#include <map>
#include <memory>
#include <mutex>
#include <tuple>
#include <string>
#include <vector>

namespace sim {

// The heights a column's survival is read at (HILO and TIRF; epi's excitation is the same at every height: one).
constexpr int kSlideNodes = 8;
// The collected map's node grid (Excitation::ImagerMap): nodes per beam scale, bilinear within ~0.1 % of the peak (the
// background's 3 left ~1.4 % kinks, visible in a profile of the slide, whose whole image it is).
constexpr double kSlideNodesPerScale = 12;

// A structured pattern's fringes over the layer (sim-type; spec/ALGORITHM.md "Structured illumination": the slide),
// for one frame state: per geometry its fringe terms, each a lateral frequency (rad/um, in the pattern's frame: pixel
// (x, y) at (x0Um + x pxUm, y0Um + y pxUm)) and per pixel the complex coefficient c relative to the layer's mean light,
// so the frame's slide image is the mean's x (1 + sum_t Re[c_t e^{i (qx x + qy y)}]). Each height's fringe is imaged
// through the PSF at its defocus (its OTF at q: amplitude and phase), the heights weighted as the mean light's.
struct SlideFringes
{
   struct Term
   {
      double qx = 0, qy = 0;
      std::vector<std::complex<float>> c;
   };
   double x0Um = 0, y0Um = 0, pxUm = 0;
   std::vector<std::vector<Term>> geos;
};
// The slide of a movie (FluorescenceMovie::Begin): per component its unbleached photons per pixel per frame, and per
// excitation geometry (components with the same line shares share one) each pixel's excitation at kSlideNodes heights
// (or one), its emission weights, and each pixel's past light as seconds of the light now (t0).
struct SlideMovie
{
   struct Geometry
   {
      ExcitationShares shares;
      int nodes = 1;
      std::vector<float> a;      // nodes x W x H: the excitation at each height (0: dark)
   };
   struct Comp
   {
      SlideComponent c;
      size_t geo = 0;
      std::vector<float> base;   // photons per pixel per frame, unbleached
   };
   unsigned W = 0, H = 0;
   double expSec = 0.05;
   std::vector<Geometry> geos;
   std::vector<Comp> comps;
   // Per geometry: the heights the layer is read over (TIRF: ten decay lengths), its first dye's wavelength and (a
   // pattern) the PSF kernel at it for the fringes' OTF (!valid: the Gaussian PSF's).
   std::vector<double> zTop, lambdaNm;
   std::vector<PsfKernelCache> kernels;
   // A pattern: the fringes per pattern state (SlideFringesFor; RenderSlide takes the frame's).
   std::map<long, std::shared_ptr<const SlideFringes>> fringes;
   std::vector<long> fringeOrder;   // the states in fringes, least recently used first (Render keeps 32)
   // The past light: none (empty): t0Sec of the movie's own light at every height; under a light history per pixel
   // (LightPast) seconds of the light now (each height at its own excitation) plus seconds at excitation 1 (every
   // height alike), then the frames from t0Sec on at each height's own excitation.
   std::vector<float> pastSec, pastExc;
   double t0Sec = 0;
   double sec = 0;               // render time, s
};
// The slide's photons of frame f into img: each pixel's base x the mean survival of its column over the frame.
void RenderSlide(std::vector<float>& img, const SlideMovie& M, long f, const SlideFringes* fringes = nullptr);

// The PSF's OTF at lateral frequency (qx, qy) (rad/um) per z plane of a kernel: the sum over the plane of
// K e^{-i q . r} (the planes are sum 1, r from the plane's centre). Cached per kernel and q (rounded to 1e-6 rad/um),
// 64 entries (the slide's fringes, SlideFringesFor: a live frame re-begins its movie).
// (memo: a host's, scope::Context.)
struct SlideOtfMemo
{
   std::mutex mutex;
   std::map<std::tuple<unsigned long long, long, long>, std::shared_ptr<const std::vector<std::complex<double>>>> otf;
};
std::shared_ptr<const std::vector<std::complex<double>>> SlideOtf(SlideOtfMemo& memo, const PsfKernelCache& K, double qx,
                                                                  double qy, double pixelNm);

} // namespace sim
