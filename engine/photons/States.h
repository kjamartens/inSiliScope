// SPDX-License-Identifier: BSD-3-Clause
// The photophysical states' stage interface: the clock map as a movie reads it, a group's blink mean-field regime, a population's survey result, its weight entries on the map and the photons per dye they give in a frame.
// (2026-12-11, the engine as libraries, phase 5c: was FluorescenceMovie::Impl's map / GlobalClock / LabelSegments /
// BlinkWeights / FramePhotons, the weightsAt of BuildMeanFieldNode and scope/Cache.h's MapEntries, the arithmetic
// unchanged. The clock functions per dye stay inline in photons/PopulationClock.h; the rate is their argument.)
#pragma once

#include "photons/ClockMapView.h"
#include "photons/LabelPhysics.h"
#include "photons/PopulationClock.h"
#include "photophysics/BlinkExpectation.h"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace sim {

// A population's weight entries on its mean-field scene under a host's clock map (MapEntriesFor, 2026-10-15): on the
// lattice of the structure's map (its finest grid's nodes, ((tx + 1/2) h, (ty + 1/2) h), h <= kLightTileUm) over the
// scene's grid and one node beyond (the slot's cellMap: each grid cell reads them log-bilinearly, as a dye reads the
// map), per height band when the map changes with height (edges: world um between the bands, SetWeightBands), each
// entry's clock pair (ClockPairAt) at its node and its band's middle dye plane, band-major ((band x nty + ty) x ntx +
// tx). A rate population's decay per entry (rates; null when it is the same everywhere: decay0) is fixed while the map
// is.
struct MapEntries
{
   size_t ntx = 0, nty = 0, nb = 1;
   std::vector<double> edges;
   std::vector<double> a, b;
   size_t nBounds = 0;   // DOSE: its epochs' bounds per entry (epochs - 1)
   std::vector<double> bounds;
   std::shared_ptr<const std::vector<float>> rates;
   double decay0 = 0;
   // The map changes with height (zDep): the bands hold for [tqSec, tqSec + 2 span], the next window's entries are
   // those of tqSec + span (a live state's next basis is made ahead for them, 2026-11-11).
   bool zDep = false;
   double tqSec = 0.0;
   size_t Count() const { return a.size(); }
   const double* Bounds(size_t i) const { return nBounds ? &bounds[i * nBounds] : nullptr; }
};

namespace photons {

// The clocks a movie's dyes read: a clock map (a host's light history with this movie's light, or under a shaped beam
// the movie's own), or none: start-sec everywhere.
struct States
{
   std::shared_ptr<const ClockMapView> map;
   double t0Sec = 0;    // the movie's start on the sample's time
   double expSec = 0;   // a frame
   bool Mapped() const { return map != nullptr; }
   // A structure whose clock is the same everywhere (no map, or the map's GLOBAL: DNA-PAINT, a target no light excites).
   bool GlobalClock(int s) const { return !Mapped() || map->s[static_cast<size_t>(s)].mode == ISC_CLOCK_GLOBAL; }
};

// The blink mean-field regime of a main group of a blinking label: the label
// mode, its dyes in the z range / focal slab, the kinetics on the reference
// clock (start-sec, or a host's map at the FOV centre: the clock at frame 0
// and its rate, clock seconds per second) and which frames render
// mean-field (no events drawn for them).
struct BlinkRegime
{
   int mode = 0;
   long nZ = 0, nSlab = 0;
   std::vector<BlinkKineticsSegment> refSegs;
   double refClock = 0, refRate = 1;
   std::vector<char> mfFrame;
   bool anyMf = false, allMf = false;
};

// A host's map over a continuous population (the movie's Survey): its dyes at the places the light reaches (nZLit),
// the survival at frame 0 averaged over those places, and the decay rate averaged with the survival as its weight
// (the mean-field switch: meanSurvival exp(-surveyRate t)).
struct Survival
{
   bool surveyed = false;
   long nZLit = 0;
   double meanSurvival = 1.0, surveyRate = 0.0;
};

// A continuous population's kinetics and photons per dye (WideField dyes, a PALM pre state, the dSTORM initial ON,
// a blinking label's mean-field population).
struct PopulationKinetics
{
   // The decay rate (bleaching, conversion) per second of the reference light, the photon budget, the emitted and
   // the detected photons per second.
   double lambda = 0, budget = 0, emissionPerSec = 0, rate = 0;
   // A map: the mean-field image is frame 0's photons with each weight entry at its own clock (ent; wb0: mean photons
   // per dye); frame f is it x exp(-decay f exposure), or with rates each entry at its own. lam: each epoch's decay
   // rate per clock second (PopulationLambda under the epoch's labels).
   bool weighted = false;
   std::shared_ptr<const MapEntries> ent;
   std::vector<float> wb0;
   std::shared_ptr<const std::vector<float>> rates;
   double decay = 0;
   std::vector<double> lam;
   // A blink population (state ISC_STATE_BLINK, the blink mean-field regime): the label mode, its kinetics on its
   // clock (unweighted: the clock at the FOV centre at frame 0 and its rate).
   int mode = 0;
   std::vector<BlinkKineticsSegment> blinkSegs;
   double blinkClock = 0, blinkRate = 1;
   // A weighted blink population: the weight entries its scene's dye cells read (the others stay 0: each costs a
   // Markov chain per frame).
   std::vector<uint8_t> used;
   // A blink mode's continuous dyes (dSTORM's initial ON, PALM's pre state) under a varying pattern at the cycle-mean
   // light (sim-frame-pattern-continuous 0): one mean-field node (pattern state -1), the dyes' excitation the mean.
   bool meanLight = false;
};

// A structure's blink kinetics on start-sec's clock (no map): the label's, from 0.
void LabelSegments(const LabelPhysics& label, std::vector<BlinkKineticsSegment>& out);

// A weighted blink population's photons per dye in frame f, per weight entry its dye cells read (used; another size
// than the entries': all; the others 0), in chunks on the pool (consecutive entries with the same clock share the
// value).
void BlinkEntryWeights(const States& st, const MapEntries& E, int structure, int mode, double rate,
                       const std::vector<uint8_t>& used, long f, std::vector<float>& wb);

// A rate population's photons per dye per entry in the frame at tSec (PopulationPhotons; an entry like the one before
// it in its run: its value).
void EntryWeights(const States& st, const MapEntries& E, int structure, const std::vector<double>& lam, double rate,
                  double tSec, std::vector<float>& wb);

// An unweighted population's photons per dye in frame f: a blink population on its clock (the clock at frame 0 and
// its rate), a rate population from start-sec.
// A label's continuous states (ISC_STATE_*), in the populations' order: WideField's always-on dyes, dSTORM's initial
// ON, PALM's pre state.
std::vector<int> ContinuousStates(const LabelPhysics& L);
// A continuous state's kinetics constants: its photon budget, decay rate, emission and detected rates.
PopulationKinetics StateKinetics(const LabelPhysics& L, int state);
// Which of a movie's frames a blinking group renders mean-field (r.mfFrame, anyMf, allMf), from its dye counts and the
// expected ON emitters per frame on its reference clock: more than densityPerUm2 in the focal slab over the field, or
// more than maxEmitters in all.
void BlinkMeanFieldFrames(BlinkRegime& r, int mode, long frames, double expSec, double fovAreaUm2, double densityPerUm2,
                          double maxEmitters);
double BlinkFramePhotons(const States& st, int mode, double rate, const std::vector<BlinkKineticsSegment>& segs,
                         double clock, double clockRate, long f);
double RateFramePhotons(const States& st, double rate, double lambda, long f);

} // namespace photons
} // namespace sim
