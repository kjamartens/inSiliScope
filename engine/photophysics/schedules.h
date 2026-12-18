// When the dyes emit (spec/PORT.md 6.1, 16): the rates of a label, its blink schedule as a pure function of the dye's
// address, the kinetics history (ABI 11) and the persistent (DNA-PAINT) blinks per time bin. The draws are addressed
// by (h1, k, n) of the dye (structure/dye_sites.h) and a purpose channel (DYE_CH). (Was the kinetics half of dyes.h.)
#pragma once

#include "structure/dye_sites.h"

#include <cmath>
#include <cstdint>
#include <vector>

namespace isc::photophysics {

// Blink kinetics of every dye (spec/PORT.md 6.1), simulated seconds.
// A dark dye switches on at activationRatePerSec (per dye).
// Bleaching dyes: first activation after Exp(1 / rate); then ON for
// Exp(onSec), bleach with probability bleachProb (clamped to [0.01, 1], as
// the adapter's EmitterModel), else dark for Exp(offSec) and blink again.
// Non-bleaching (persistent, DNA-PAINT-like) sites: blinks start as a
// Poisson process of that rate for ever, each ON for Exp(onSec) (capped at
// PERSIST_ON_CAP x onSec). Per-blink brightness log-normal with mean 1 and
// CV photonCV (exactly 1 at 0).
// initialOnSec: dSTORM only, the dye is ON from t = 0 for Exp(initialOnSec)
// (0 = no initial ON phase) before its blinks (LabelSchedule).
struct KineticRates {
   double activationRatePerSec = 0.01;
   double onSec = 0.05;
   double offSec = 1.0;
   double bleachProb = 1.0;
   double photonCV = 0.5;
   double initialOnSec = 0.0;
};

// A dye clock split into segments of constant kinetics (ABI 11, spec/ALGORITHM.md "Rate history"): segment i holds
// from tStart[i] to tStart[i+1] (tStart[0] = 0, the last for ever). A schedule under a history spends each state's
// unit-exponential draw as the integral of that state's rate over the segments, so the same draws give the same
// past and a change of rates acts from its segment on (a change at T leaves every event before T as it was). One
// segment is the label's kinetics from t = 0 (the old schedules, bit for bit).
struct KineticsHistory {
   std::vector<double> tStart;
   std::vector<KineticRates> kin;
   size_t Size() const { return tStart.size(); }
   // The segment holding t (the last with tStart <= t; 0 before the first).
   size_t SegmentAt(double t) const;
};

// ---- the kinetic half of a label (issue 16; JS scope/dyes.js makeLabel) ----
// How a structure's dyes emit. The world model knows no spectra or light: the imaging side turns a dye + light path
// into these rates. Which sites carry a dye and where it sits is the structure's half (structure/dye_sites.h
// Labelling).
enum class LabelMode : int { dSTORM = 0, PALM = 1, DnaPaint = 2, WideField = 3 };   // = JS LABEL_MODES
// Event states (JS EVENT_STATE): a blink of the main state; the continuous
// windows of a PALM pre state, the dSTORM initial ON, a WideField dye.
enum EventState : uint8_t { STATE_BLINK = 0, STATE_PRE = 1, STATE_INITIAL_ON = 2, STATE_ALWAYS_ON = 3 };

struct LabelKinetics {
   LabelMode mode = LabelMode::DnaPaint;
   KineticRates kin;
   bool preState = false;              // PALM: emits in a pre state until its first activation
};

// A structure's label: its labelling (structure) and how the dye emits (the C ABI's ISC_LABEL_* vector).
struct Label : structure::Labelling, LabelKinetics {};

// nullptr if the label is valid, else why not (JS validateLabel; a non-Static
// motion and off-target binding are "not implemented yet").
const char* ValidateLabel(const Label& l);

// A continuous emission window from t = 0 (LabelSchedule): state PRE,
// INITIAL_ON or ALWAYS_ON (tOff infinite); aux a unit-exponential draw (AUX)
// the imaging side scales into the dye's own bleach time (0 for INITIAL_ON).
struct ContWindow { double tOn, tOff; uint8_t state; double aux; };
constexpr int DYE_MAX_BLINKS = 1000;    // cap, so a tiny bleachProb cannot loop forever
// Persistent blinks are addressed per time bin (dye, bin, j), so any time
// window can be answered without running the dye from t = 0.
constexpr double PERSIST_BIN_SEC = 1.0;
constexpr double PERSIST_ON_CAP = 20.0;  // ON times truncated at 20 x onSec (window lookback)

struct Blink { double tOn, tOff, brightness; };
// A persistent-site blink with its address within the site: time bin and
// index j in that bin (the order PersistentBlinks appends in).
struct BinBlink { double tOn, tOff, brightness; uint32_t bin, j; };

// Full blink lifetime of bleaching dye (k, n) of the microtubule with hash
// h1: a pure function of that address (never of a stream, window or time).
// Appends in time order. Nothing when the activation rate is 0.
// tMax: stop at the first blink starting at or after it (the blinks before it
// are the same; a movie needs only its own time span).
void DyeSchedule(uint32_t h1, int32_t k, int32_t n, const KineticRates& kin, std::vector<Blink>& out,
                 double tMax = INFINITY);
// The same under a history of two or more segments, in the dye's local time (absolute time - t0: the segments start
// at tStart - t0): first activation, ON, dark and bleach per segment (KineticsHistory). A blink cycle that ends in
// the segment it started in uses DyeSchedule's arithmetic, so the blinks before a later segment's start are
// DyeSchedule's (or this function's without that segment) bit for bit.
void DyeScheduleHistory(uint32_t h1, int32_t k, int32_t n, const KineticsHistory& h, double t0, std::vector<Blink>& out,
                        double tMax = INFINITY);
// The two from a given first activation t (ABI 14, an activation clock: the blinks after it, the same arithmetic).
void DyeScheduleFrom(uint32_t h1, int32_t k, int32_t n, const KineticRates& kin, double t, std::vector<Blink>& out,
                     double tMax = INFINITY);
void DyeScheduleHistoryFrom(uint32_t h1, int32_t k, int32_t n, const KineticsHistory& h, double t0, double t,
                            std::vector<Blink>& out, double tMax = INFINITY);

// The emission of label dye (k, n) (JS labelSchedule): blinks of the main
// state (dSTORM, PALM; DNA-PAINT blinks come from PersistentBlinks) and the
// continuous windows. dSTORM: ON from 0 for Exp(initialOnSec) (none at 0),
// then DyeSchedule shifted to start there. PALM: DyeSchedule; with a pre
// state, a PRE window until the first blink (never at activation rate 0).
// WideField: one ALWAYS_ON window. blinks / cont: nullptr to skip. tMax: as
// DyeSchedule's (in absolute time).
// hist (ABI 11): the label's kinetics per segment of the clock (nullptr: label.kin from t = 0; one segment: its
// kinetics from t = 0, the same code). dSTORM: the initial ON spends its draw over 1 / initialOnSec per segment
// (there is one iff segment 0 has initialOnSec > 0), the blinks run in local time from its end; PALM: the pre
// window ends at the first activation of DyeScheduleHistory.
void LabelSchedule(uint32_t h1, int32_t k, int32_t n, const LabelKinetics& label, std::vector<Blink>* blinks,
                   std::vector<ContWindow>* cont, double tMax = INFINITY, const KineticsHistory* hist = nullptr);
// A PALM dye under an activation clock (ABI 14): activated at tAct (infinity: not yet), its blinks from then on under
// hist (as LabelSchedule's; nullptr: label.kin), a pre state [0, tAct). Nothing for other modes.
void LabelScheduleActivated(uint32_t h1, int32_t k, int32_t n, const LabelKinetics& label, const KineticsHistory* hist,
                            double tAct, std::vector<Blink>* blinks, std::vector<ContWindow>* cont,
                            double tMax = INFINITY);
// The unit-exponential draw a dye's first activation spends (DYE_CH::ACT).
double ActivationDraw(uint32_t h1, int32_t k, int32_t n);

// Blinks of persistent site (k, n) overlapping [t0, t1) (t >= 0), a pure
// function of (address, time bin). Appends, by bin. hist (ABI 11): a bin's
// part in each segment has that segment's kinetics (nullptr or one segment:
// kin / that segment's for every bin): a change acts at once, and the blinks
// before it never change (PersistentGen in schedules.cpp).
void PersistentBlinks(uint32_t h1, int32_t k, int32_t n, const KineticRates& kin, double t0, double t1,
                      std::vector<Blink>& out, const KineticsHistory* hist = nullptr);

// Every blink of persistent site (k, n) starting in time bins [binLo, binHi]
// (bins of PERSIST_BIN_SEC), unfiltered. Same values as PersistentBlinks,
// which is this plus the overlap filter. Appends, by bin then j.
void PersistentBlinksInBins(uint32_t h1, int32_t k, int32_t n, const KineticRates& kin, long binLo, long binHi,
                            std::vector<BinBlink>& out, const KineticsHistory* hist = nullptr);

// The longest ON a persistent blink can have under kin / hist (PERSIST_ON_CAP x the largest onSec): the lookback of
// a window query.
double PersistentMaxOn(const KineticRates& kin, const KineticsHistory* hist);

} // namespace isc::photophysics
