// SPDX-License-Identifier: BSD-3-Clause
// The sample's refractive-index volume as phase and attenuation screens per slice (BrightField's object; spec/BRIGHTFIELD.md).
//
// Only simulated structures make contrast: the cells' cytoplasm, nucleus and microtubules (the core's optical volume,
// volume fractions per voxel) or the test specimen's chrome. Was the first half of BrightfieldScene::Update until
// 2026-12-10.

#pragma once

#include <string>
#include <vector>

namespace sim {

class SampleSource;

struct IndexVolumeSpec
{
   // The grid's rect in world um (margins included) and its cells.
   double x0Um = 0.0, y0Um = 0.0, x1Um = 0.0, y1Um = 0.0;
   unsigned nx = 0, ny = 0;
   // The specimen fades out over this many cells from each edge (a cosine taper: the grid is periodic).
   unsigned taperCells = 0;
   double k0 = 0.0;      // 2 pi / lambda (vacuum), rad per um
   double sliceUm = 0.0; // the slice step; 0 = one thin screen
   int sub = 1;          // geometry samples per grid cell side
   double nMedium = 1.337, nCytoplasm = 1.35, nNucleus = 1.35, nMicrotubule = 1.48;
   double absorptionPerUm = 0.0;
};

struct IndexVolume
{
   int slices = 1;
   double dzUm = 0.0;
   // Height of the lowest screen (thin: the phase-weighted mean height).
   double objectZUm = 0.0;
   // Per slice (k = 0 lowest), nx x ny each: k0 dz dn, and the amplitude factor (empty: 1).
   std::vector<float> phase, atten;
   double ZTopUm() const { return dzUm * slices; }
};

// The screens of the sample over spec's grid, slices over [0, the tallest cell] (the test specimen: its highest
// chrome). False (with err) when a world query fails.
bool BuildIndexVolume(SampleSource& src, const IndexVolumeSpec& spec, IndexVolume& out, std::string& err);

} // namespace sim
