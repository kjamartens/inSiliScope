// SPDX-License-Identifier: BSD-3-Clause
// Image formation's scenes of one world, kept across movies: the mean-field slots, their weight entries, running images.
#pragma once

#include "imaging/PlaneConvolution.h"
#include "imaging/PlanePsf.h"
#include "imaging/PsfKernelCache.h"
#include "photons/States.h"
#include "photophysics/BleachWeightMap.h"
#include "structure/BlinkEvent.h"

#include <cstdint>
#include <map>
#include <memory>
#include <utility>
#include <vector>

namespace sim {

// A mean-field scene kept across movies (one per population and pattern state, per test-specimen component): the
// scene with its PSF, what it was made for, and under a host's map its weight entries.
struct MeanFieldSlot
{
   PlaneConvolution scene;
   std::unique_ptr<PlanePsf> psf;
   PsfKernelCache psfCache;
   int upscale = 0;
   double gauss[4] = { 0, 0, 0, 0 };
   bool gpuMode = false, has = false;
   // The accelerator could not keep the scene's planes (PlaneConvolution::AccelTooBig): the population's scenes are the
   // CPU's from then on (a new scene on the GPU's grid would first fail there and be made again).
   bool accelTooBig = false;
   long psfVersion = 0;
   // AnchorMeanField: the pose (FOV origin, world um) the scene is kept at.
   bool anchored = false;
   double anchorX = 0, anchorY = 0;
   // A varying pattern's state scene: the first frame of the movie that used it last (BuildMeanFieldNode).
   long frame0 = 0;
   bool frame0Set = false;
   // A host's map (MapEntriesFor): the grid (geometry) and lattice its entries were made for, each grid cell's place
   // between them (the scene's weight map), and the population's weight entries by (map, grid, population).
   std::vector<double> tileGeom;
   std::shared_ptr<const BleachWeightMap> cellMap;
   std::vector<double> entKey;
   std::shared_ptr<const MapEntries> ent;
};

namespace imaging {

// What the movies of one world share of image formation (its owner keeps callers serial: the movie cache's mutex).
struct SceneStore
{
   // The scenes' background (the host's; set on every scene of a slot).
   PlaneBackground* background = nullptr;
   // The world the scenes are made for: the cells (seed, params), and the dyes too (labels): the mean-field dye
   // tiles and the running images are remade when these move.
   uint64_t version = 0, dyeVersion = 0;
   // Mean-field scenes by population (structure x 4 + state) and pattern state; the test specimen's below 0.
   std::map<int, std::unique_ptr<MeanFieldSlot>> meanField;
   // The weight entries by key, shared by the slots (a stepping pattern's state scenes ask for the same ones), the
   // most recently made last.
   std::vector<std::pair<std::vector<double>, std::shared_ptr<const MapEntries>>> sharedEntries;
   bool live = false;   // the movie is a live frame
   // Live: the per-dye populations' running images by population (structure x
   // 4 + state), carried from one movie to the next at the same geometry
   // (a live host): the image, its geometry key and
   // the dyes in it (by identity, sorted).
   struct RunningImage
   {
      std::vector<uint64_t> key;
      std::vector<double> acc;
      std::vector<std::pair<uint64_t, BlinkEvent>> in;
      long carried = 0;   // movies since the last full build
   };
   std::map<int, RunningImage> running;
};

} // namespace imaging
} // namespace sim
