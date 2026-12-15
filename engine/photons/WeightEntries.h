// SPDX-License-Identifier: BSD-3-Clause
// A population's weight entries on a clock map (the lattice, the grid cells' stencil, the memo key, the entries with their height bands) and its survey (the places the light reaches, their mean survival).
// (2026-12-15, the engine as libraries, phase 5d: was the computation inside MapEntriesFor and
// FluorescenceMovie::Impl::Survey in scope/ScopeMovie.cpp, unchanged. The memos -- a mean-field slot's entries and
// cell map, the movie cache's shared entries and surveys -- stay the orchestrator's and are handed in.)
#pragma once

#include "lightfield/Excitation.h"
#include "lightfield/LightField.h"
#include "photons/ClockMapView.h"
#include "photons/States.h"
#include "photophysics/BleachWeightMap.h"
#include "sample/DensityPlanes.h"

#include <cstddef>
#include <memory>
#include <vector>

namespace sim {
namespace photons {

// The height bands of a map that changes with height: dye planes whose photons per dye differ from the band's first by
// at most kMapBandTol of the largest, judged on a raster of about kMapRasterUm; at most kMapBands bands (the tolerance
// doubled until they fit). A survey's raster: kSurveyStepUm.
constexpr double kMapBandTol = 0.01;
constexpr size_t kMapBands = 64;
constexpr double kMapRasterUm = 1.0;
constexpr double kSurveyStepUm = 1.0;

// The node spacing of structure st's map: its finest grid's (kLightTileUm without grids).
double MapLatticeUm(const ClockMapView& m, int st);

// The structure's map lattice over a scene's grid and one node beyond: its spacing, first node, counts, and the
// numbers that identify it (geom: a memo's key part).
struct EntryLattice
{
   double T = 0;
   long tx0 = 0, ty0 = 0;
   size_t ntx = 0, nty = 0;
   std::vector<double> geom;
};
EntryLattice LatticeOf(const ClockMapView& m, int structure, const DensityGridSpec& gr);

// Each grid cell's tile and stencil on the lattice (the cells read their entries log-bilinearly, as a dye reads the
// map).
std::shared_ptr<const BleachWeightMap> CellMapOf(const EntryLattice& L, const DensityGridSpec& gr);

// What a population's entries depend on: the key, whether the map changes with height over the grid (bands), and the
// start of the window the bands hold for.
struct EntryWindow
{
   bool zDep = false;
   double tqSec = 0.0;
   std::vector<double> key;
};
EntryWindow EntryKey(const ClockMapView& m, const EntryLattice& L, const DensityGridSpec& gr, int structure, int state,
                     const PopulationKinetics& kin, double t0Sec, double spanSec, double expSec);

// The entries: the bands (a map that changes with height), each entry's clock pair and bounds, a rate population's
// decay per entry.
std::shared_ptr<MapEntries> MakeMapEntries(const ClockMapView& m, const EntryLattice& L, const DensityGridSpec& gr,
                                           int structure, int state, const PopulationKinetics& kin,
                                           const EntryWindow& w, double spanSec, double expSec);

// A population's survey under a host's map: the clock pairs of its places the light reaches (DOSE: their epochs'
// bounds, nBounds each) and the count of all, made per key (map, query, heights, light).
struct SurveyPoints
{
   std::vector<double> key;
   std::vector<double> a, b, bounds;
   long n = 0;
};
// The places: a kSurveyStepUm raster of the rect at the heights zs (world um), kept where the light reaches (light:
// a shaped excitation's field in the frame at (originXUm, originYUm, zRefUm), with the state's line shares; nullptr:
// everywhere) and a DOSE clock runs.
void MakeSurveyPoints(SurveyPoints& sp, const ClockMapView& mp, int st, double x0Um, double y0Um, double x1Um,
                      double y1Um, double originXUm, double originYUm, double zRefUm, const std::vector<double>& zs,
                      const lightfield::LightField* light, const ExcitationShares& shares);
// The share of the places the light reaches, their mean survival at t0Sec, and the decay rate averaged with the
// survival as its weight (nZ: the population's dyes).
void SurveySurvival(const SurveyPoints& sp, const MapClock& mc, const std::vector<double>& lam, double t0Sec, long nZ,
                    Survival& out);

} // namespace photons
} // namespace sim
