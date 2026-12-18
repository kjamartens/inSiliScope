// SPDX-License-Identifier: BSD-3-Clause
// What image formation needs that its host resolves from the settings: grid, kernel sizes, PSF kernel requests.
#pragma once

#include "imaging/PsfKernelCache.h"
#include "imaging/PsfTypes.h"

#include <string>
#include <vector>

namespace sim {
namespace imaging {

// A PSF kernel to make for one wavelength: a diffraction model's request, or none (the Gaussian: no kernel, not an
// error; err then says why a request could not be made, empty for the Gaussian).
struct KernelRequest
{
   bool diffraction = false;
   PsfGeneratorRequest req;
   std::string err;
};

// The kernel of a request through the memo: false with err when it cannot be made (the Gaussian: true, no kernel).
inline bool KernelFor(PsfKernelMemo& memo, const KernelRequest& r, PsfKernelCache& cache, std::string& err)
{
   cache = PsfKernelCache();
   err = r.err;
   if (!r.diffraction)
      return err.empty();
   return ComputePsfKernelCache(memo, r.req, cache, err);
}

struct ImagerSetup
{
   // The mean-field grid: cells per pixel (1-4), the dye planes' thickness, the kernel's cap.
   int upscale = 1;
   double zPlaneNm = 100, kernelCapUm = 0;
   // The optics' numbers of the Gaussian fallback, the blink splat's halo cut.
   double na = 0, immersionIndex = 0, haloCut = 0;
   // A CSLM pinhole: its radius in the sample per group (0: none), the re-scan magnification.
   double rescan = 1;
   // The sample drift's reach over the movie (um; the scenes' margin grows by it), and how far a mean-field scene may
   // lie from the FOV before it is made anew at it (um; a host that anchors its scenes).
   double driftMarginUm = 0, anchorUm = 1;
   std::vector<double> groupPinholeUm;
   // The kernels: the memo they are made through, a request per group and per test-specimen component.
   PsfKernelMemo* kernels = nullptr;
   std::vector<KernelRequest> groupKernels, ttKernels;
};

} // namespace imaging
} // namespace sim
