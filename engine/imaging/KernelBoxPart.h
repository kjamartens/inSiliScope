// SPDX-License-Identifier: BSD-3-Clause
// The part of one photon of a PSF that lands in the square core around its emitter, from a kernel plane or a Gaussian.
// (Was in GroundTruth.h; a header of its own since 2026-12-08, so the bead code needs no ground-truth header.
// Code: KernelBoxPart.cpp.)
#pragma once

namespace sim {

struct PsfKernelCache;

// The part of one photon that lands in an emitter's core, the square of half side half (camera px) centred on it, and
// on the W x H camera, from the PSF at its own sampling (not the camera's pixels: the same blink counts the same at any
// pixel size and at any place on the pixel grid). An oversampled plane: n x n cells of side 1 / os camera px, cell
// (c, c) centred on the emitter at camera (xPx, yPx), each cell's mass times its part inside the square and the camera.
double PlaneBoxPart(const float* plane, int n, int c, int os, unsigned W, unsigned H, double xPx, double yPx,
                    double half);
// A kernel's plane zIndex (PlaneBoxPart); a Gaussian of sigma camera px (its integral: erf).
double KernelBoxPart(const PsfKernelCache& k, int zIndex, unsigned W, unsigned H, double xPx, double yPx, double half);
double GaussianBoxPart(double sigma, unsigned W, unsigned H, double xPx, double yPx, double half);

} // namespace sim
