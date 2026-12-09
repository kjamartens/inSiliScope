// SPDX-License-Identifier: BSD-3-Clause
// The host's copy of a clock map (core ABI 14, isc_world_set_clock_map; structure-side arithmetic: photophysics/clockmap.h):
// per structure the dyes' clocks as fields over the sample -- sums of scale x bilinear grid in sheared coordinates x
// depth table --, its buffer for the core and what the engine reads from it (a dye's clock, rate and hazard at its
// place). (Was in LightHistory.h; a header of its own since 2026-12-09. Built by LightHistory::BuildMap.)
#pragma once

#include "photons/LabelPhysics.h"

#include "insiliscope/insiliscope.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace sim {

// The host's copy of a clock map (core clockmap.h, the same arithmetic in its operand order): its buffer for
// isc_world_set_clock_map and what the engine reads from it.
struct MapGrid
{
   double x0 = 0, y0 = 0, h = 1;
   int32_t nx = 0, ny = 0;
   std::vector<double> v;
   double At(double u, double w) const;
};
struct MapDepth
{
   double z0 = 0, dz = 1;
   std::vector<double> v;
   double At(double z) const;
};
struct MapTerm
{
   int32_t grid = -1, depth = -1;
   double ox = 0, oy = 0, zp = 0, sx = 0, sy = 0, scale = 1;
};
using MapField = std::vector<MapTerm>;
struct MapStep
{
   double t0 = 0, t1 = 0, c = 0;
   MapField field;
};
// An epoch of a structure's clock: from tStart (T) on, these kinetics (ISC_KIN_*); xRef: DOSE's unit, the excitation
// per second of the epoch's reference light (its chapter's first lit record), 0 otherwise.
struct MapEpoch
{
   double tStart = 0;
   double kin[ISC_KIN_COUNT] = {};
   double xRef = 0;
   int chapter = -1;
   // That light's label physics under the current spec (the host's, not encoded).
   std::shared_ptr<const std::vector<LabelPhysics>> labels;
};
struct MapClock
{
   int mode = ISC_CLOCK_GLOBAL;
   std::vector<MapEpoch> epochs;
   std::vector<MapField> bound;   // DOSE: epochs.size() - 1
   MapField total, rate;
   double totalC = 0, rateC = 0, tOpen = 0;
   std::vector<MapStep> steps;    // ACTIVATION
   // The photon-budget bleaching of the structure's continuous state that has a budget (a WideField dye, a PALM pre
   // state) as a hazard -- each lit record's emission of that state at the dye over the budget, x its seconds -- by
   // tOpen (bleachTotal) and per second after (bleachRate). A dye bleaches when it reaches the dye's unit-exponential
   // draw (its window's aux): the core ends its windows there (clock map format 2). Empty: no budget.
   MapField bleachTotal, bleachRate;
};
class ClockMapView
{
public:
   std::vector<MapGrid> grids;
   std::vector<MapDepth> depths;
   std::vector<MapClock> s;       // ISC_STRUCT_COUNT
   double T = 0;                  // the sample's time it was made at (a movie under it starts there or later)
   uint64_t serial = 0;           // unique per map made (the engine's memos)
   std::vector<double> buffer;    // isc_world_set_clock_map's (Encode)
   void Encode();
   double Term(const MapTerm& t, double x, double y, double z) const;
   double Eval(const MapField& f, double x, double y, double z, double c = 0.0) const;
   // Eval at n places of one row (y, z; their x in xs): out[k] = Eval(f, xs[k], y, z, c), the same sums (each
   // place's terms added in the field's order), with what a term has per row -- its depth factor, the grid's rows
   // and their weight -- made once (2026-11-29: the mean field's map entries, a place at a time, were a third of a
   // stage move's frame in the viewer).
   void EvalRow(const MapField& f, const double* xs, size_t n, double y, double z, double c, double* out) const;
   // A dye's clock at tOpen and its rate (= the core's, isc_continuous_in_map), and its clock at T = t.
   double Clock(int st, double x, double y, double z) const;
   double Rate(int st, double x, double y, double z) const;
   // A structure's clock for places at one height: its fields without the terms whose depth factor is 0 at z (a maps'
   // planes away from z; the same sums). With HazardOf / Eval on it: what Clock, Rate, Hazard give there.
   MapClock SliceAt(int st, double z) const;
   double HazardOf(const MapClock& c, double x, double y, double z, double t) const;
   double ClockAt(int st, double x, double y, double z, double t) const;
   // ACTIVATION: the hazard a dye at (x, y, z) has had by T = t (the steps, then the rate).
   double Hazard(int st, double x, double y, double z, double t) const;
};

} // namespace sim
