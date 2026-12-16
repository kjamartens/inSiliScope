// SPDX-License-Identifier: BSD-3-Clause
// The fiducial beads of a movie: per component its beads with their rates and kernels, and their photons of a frame
// (one splat per bead and component, or Taylor images of the decay when nothing moves). (Was in Fiducials.h; a header
// of its own since 2026-12-09.)
#pragma once

#include "imaging/BeadKernel.h"
#include "photons/BeadEmission.h"

#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace sim {

// A component whose brightest bead gives fewer detected photons per frame is left out (no kernel, no splat).
constexpr double kFiducialMinPhotons = 1e-3;
// A bead component takes a dye group's kernel within this of its wavelength, else a kernel of its own.
constexpr double kFiducialKernelReuseNm = 10;
// Beyond the bead kernel's z span (fid-far-defocus on) a bead is a Gaussian of all its photons whose sigma grows with
// |dz|, matched at the span's edge to that plane's spread (BeadHalo::SigmaPx: the halo's second moment); over the last
// kBeadFarFadeUm of the span the kernel's plane fades into it (not physical, no defocus shape: the user's choice,
// 2026-10-30). Off: the beads beyond the span are not drawn.
constexpr double kBeadFarFadeUm = 0.5;
// The static (no drift) images: a Taylor series of each bead's decay about the movie's middle, of the lowest order
// whose remainder is below kFiducialTaylorTol, at most kFiducialTaylorMaxOrder (else splats per frame).
constexpr double kFiducialTaylorTol = 1e-9;
constexpr int kFiducialTaylorMaxOrder = 6;

// The beads of a movie (FluorescenceMovie: JS fiducialBeads's result): per component its beads in the FOV frame with
// their rate (detected photons per second at their excitation, before bleaching), bleach rate and the time their decay
// starts at (the movie's start, or a host's dose), the kernel.
struct FiducialBeadSite
{
   double xUm, yUm, zNm, d;
   double rate, lambda, t0Sec;
};
struct FiducialMovieComponent
{
   FiducialComponent c;
   std::vector<FiducialBeadSite> beads;
   double lambdaNm = 0, sigmaPx = 1;
   double farSigmaPxPerUm[2] = { 0, 0 };  // beyond the kernel's span, dz < 0 / > 0: sigma per um (kBeadFarFadeUm; 0 off)
   PsfKernelCache kernel;                 // !valid: the Gaussian of sigmaPx (+ the sphere)
   std::shared_ptr<BeadKernel> B;
   std::shared_ptr<const BeadHalo> halo;  // the wide halo (with a kernel)
   int taylorState = -1;                  // -1 not built, 0 per frame, 1 the images
   double taylorZ = 0;                    // the focus they were built at
   std::vector<std::vector<float>> taylor;
};
struct FiducialMovie
{
   int type = 0;
   size_t sites = 0;
   std::vector<FiducialMovieComponent> comps;
   double expSec = 0.05;
   long N = 0;
   double sec = 0;
   // A light that changes per frame (a structured pattern stepping with the frame): each bead's photons of frame f x
   // this (the frame's excitation over the cycle mean at the bead); set: no Taylor images (splatted per frame).
   std::function<double(long f, const FiducialMovieComponent& c, const FiducialBeadSite& e)> frameScale;
};
// The beads' photons of frame f into img (JS renderFiducials): per component, each bead's rate x the integral of its
// survival over the frame. staticFocus: no drift and the focus zf the same in every frame: through the Taylor images
// (built at the first frame), else splatted one by one at the drift (dx, dy) px.
void RenderFiducials(std::vector<float>& img, unsigned W, unsigned H, FiducialMovie& FM, long f, double zf,
                     double pixelNm, bool staticFocus, double dx, double dy);
// The ground truth (GroundTruth.h): one bead's detected photons in frame f (RenderFiducials' value without the Taylor
// images), and its image alone (photons of it at the drift dx, dy px) added into img.
double FiducialBeadPhotons(const FiducialMovie& FM, const FiducialMovieComponent& F, const FiducialBeadSite& e, long f);
// Of one photon of bead e as SplatFiducialBead draws it (focus zf, drift (dx, dy) px), the part in the square of half
// side half camera px centred on it and on the W x H camera (the ground truth's core photons; GroundTruth.h).
double FiducialBeadCore(const FiducialMovieComponent& F, const FiducialBeadSite& e, double zf, double pixelNm, double dx,
                        double dy, unsigned W, unsigned H, double half);
void SplatFiducialBead(std::vector<float>& img, unsigned W, unsigned H, const FiducialMovieComponent& F,
                       const FiducialBeadSite& e, double zf, double pixelNm, double photons, double dx, double dy);

namespace imaging {
// How many of the beads' components need a PSF kernel of their own: those no group's kernel serves (a group's serves
// within kFiducialKernelReuseNm when its z span covers the beads'). The wavelengths are the kernels'.
inline size_t OwnBeadKernels(const std::vector<double>& beadKernelNm, const std::vector<double>& groupKernelNm,
                             bool groupSpanServes)
{
   size_t own = 0;
   for (double c : beadKernelNm)
   {
      bool shared = false;
      if (groupSpanServes)
         for (double g : groupKernelNm)
            shared = shared || std::fabs(g - c) <= kFiducialKernelReuseNm;
      own += shared ? 0 : 1;
   }
   return own;
}
} // namespace imaging

} // namespace sim
