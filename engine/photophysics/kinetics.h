// The dyes' kinetics over a world's dye blocks (spec/PORT.md 6.1, 16; ABI 11, 14): each label's rates, the blink
// schedules and persistent (DNA-PAINT) blinks cached per block, the kinetics history, and the clock map's queries
// (each dye read on its own clock). It keeps its state with the world's dye blocks (World::DyeBlock::side), so the
// block cache's LRU and eviction are the world's, and enters the block walk through its prep / needs callbacks.
// Every cache here is for speed only. (Was the kinetics half of world.h; here since 2026-12-08.)
#pragma once

#include "photophysics/clockmap.h"
#include "photophysics/schedules.h"
#include "structure/world.h"

#include <array>
#include <atomic>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace isc::photophysics {

// One blink (state STATE_BLINK, aux 0) or continuous window (EventState) of
// one dye, in world um and simulated seconds.
struct WorldEvent {
   double x, y, z;
   double tOn, tOff, brightness;
   double aux;
   uint32_t id;
   uint8_t structure, state;
   uint64_t key = 0;   // a scheduled blink in its block: dye index << 32 | blink index (the map queries' order)
};

// A continuous window of a map query (ABI 14): the window in the sample's time and the dye's clock -- DOSE: its dose
// at tOpen and per second after; ACTIVATION: its activation time and 1; GLOBAL: tOpen and 1.
struct MapWindow {
   WorldEvent e;
   double clock, rate;
};

// A persistent-site blink cached in its dye block: dye index in the block,
// and (bin, j) to restore PersistentBlinks' order.
struct PersistentEvent {
   double tOn, tOff, brightness;
   uint32_t dye, bin, j;
};

struct KineticsStats {
   long schedulesBuilt = 0;     // blocks whose blink schedules were built
   long persistentBuilt = 0;    // persistent-blink bin ranges built
   long prefetches = 0;         // Prefetch passes that scanned
   long mapDyes = 0;            // ABI 14: dyes whose clock a map query read (each once per present)
   long mapWalks = 0;           // ... and activation walks over the steps
};

class Kinetics {
public:
   // The kinetics of w's dyes (w outlives this; Rebind after w moved).
   explicit Kinetics(structure::World* w) : w_(w) {}
   void Rebind(structure::World* w) { w_ = w; }

   // Blinks of the fluorescent dyes in the rect/z range with tOn < t1 and
   // tOff > t0 (simulated seconds, see Kinetics), state STATE_BLINK. Every
   // blink is a pure function of its dye's address (and, for DNA-PAINT, its
   // time bin), so the answer depends only on (seed, params, labels, rect,
   // t0, t1). Appends, ordered by block.
   void EventsInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                       double t0, double t1, std::vector<WorldEvent>& out);

   // The continuous windows (LabelSchedule: PRE, INITIAL_ON, ALWAYS_ON with
   // tOff infinite) of the dyes in the rect/z range that end after tMin, dye
   // order per block, brightness 1. Made on each call (not cached).
   void ContinuousInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax, double tMin,
                           std::vector<WorldEvent>& out);

   // Warms the caches for the rect/z range (cells, dye blocks, blink
   // schedules, persistent blinks around [t0, t1)) for up to budgetMs, e.g.
   // a margin around the window, in the time before the next query. Changes
   // no answer. True if the whole region is cached (a repeat over a region
   // already done returns at once), false if the budget ran out first.
   bool Prefetch(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                 double budgetMs);

   // The label of a structure (STRUCTURE_*): its labelling goes to the world (World::SetLabelling: a change of
   // density, fluorescent fraction or linkage redraws the dyes; cells and microtubules stay cached), its kinetics stay
   // here; any other change only drops the schedules. False (nothing changes) for a bad structure or an invalid label
   // (ValidateLabel).
   bool SetLabel(int structure, const Label& l);
   Label GetLabel(int structure) const;

   // ABI 11: the kinetics history of the following queries (EventsInWindow,
   // ContinuousInWindow, Prefetch): segment starts tStart (tStart[0] = 0,
   // increasing) and per segment the kinetics of every structure, kin[i *
   // structure::STRUCTURE_COUNT + s]. Empty: none (each label's kinetics from t = 0). The
   // dye blocks keep a schedule per history, up to 1 + kParkedSlots (clock
   // regions sharing a block do not rebuild each other; a label change of the
   // kinetics alone keeps those made under a history). False (nothing
   // changes) on bad input.
   bool SetKineticsHistory(const std::vector<double>& tStart, const std::vector<KineticRates>& kin);
   // Structure s's history (nullptr: none).
   const KineticsHistory* HistoryOf(int s) const
   {
      return hist_[(size_t)s].Size() ? &hist_[(size_t)s] : nullptr;
   }

   // ABI 14 (clockmap.h): the clock map of the map queries below (the ABI 11 history stays for the others). False
   // (nothing changes) on bad input, with why in err. A DNA-PAINT label is always on the sample's time (its clock's
   // kinetics history; binding needs no light), and an activation clock applies to PALM only (others: on T).
   bool SetClockMap(ClockMap m, std::string* err = nullptr);
   void ClearClockMap() { map_.reset(); }
   const ClockMap* GetClockMap() const { return map_.get(); }
   // Blinks overlapping [t0, t1) of the sample's time T, each dye read on its own clock, times in T (state
   // STATE_BLINK). A dye at a dose rate 0 now is frozen and emits nothing. Order: by block, then (tOn, the blink's time
   // on its own clock, dye, blink) -- under a uniform map EventsInWindow's order and values.
   void EventsInMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                    std::vector<WorldEvent>& out);
   // The continuous windows ending after tMin (T), dye order per block, times in T, with each dye's clock.
   // structMask: the structures asked for (bit s); the others' blocks are skipped.
   void ContinuousInMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double tMin,
                        std::vector<MapWindow>& out, uint32_t structMask = ~0u);
   // Prefetch for the map queries over [t0, t1) of T.
   bool PrefetchMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                    double budgetMs);

   const KineticsStats& Stats() const { return stats_; }
   // A shaped illumination's 1/16 dose steps make up to 16 histories in a FOV.
   static constexpr size_t kParkedSlots = 15;

private:
   using World = structure::World;
   using DyeBlock = World::DyeBlock;
   using PackedDye = World::PackedDye;
   // What a dye block keeps of its dyes' kinetics (DyeBlock::side), made on first use.
   struct BlockState : structure::BlockSidecar {
      bool scheduled = false;
      double tLo = 0, horizon = 0;          // the blinks kept: ending after tLo, starting before horizon
      std::vector<WorldEvent> events;       // those blinks (dSTORM, PALM), by tOn
      double maxOn = 0;                     // longest of those (tOff - tOn)
      bool persistent = false;              // every dye a persistent (DNA-PAINT) site
      // Blinks of all persistent sites starting in time bins [pBin0, pBin1),
      // by tOn (PersistentCover extends them a range of bins at a time).
      std::vector<PersistentEvent> pEvents;
      long pBin0 = 0, pBin1 = 0;
      // The kinetics history the schedule fields above (scheduled ... pBin1)
      // belong to (its fingerprint, 0 = none), and up to kParkedSlots others
      // (UseHistorySlot swaps them in).
      uint64_t fp = 0;
      struct Slot {
         uint64_t fp = 0;
         bool scheduled = false;
         double tLo = 0, horizon = 0, maxOn = 0;
         std::vector<WorldEvent> events;
         std::vector<PersistentEvent> pEvents;
         long pBin0 = 0, pBin1 = 0;
      };
      std::vector<Slot> parked;
      // ABI 14: the clock map's state (MapState, made on first use).
      struct MapState;
      std::shared_ptr<MapState> map;
      void AddMemory(double* v) const override;
   };
   // b's state (made now if it has none); of a const block: its state, or an empty one's.
   static BlockState& St(DyeBlock& b)
   {
      if (!b.side) b.side = std::make_shared<BlockState>();
      return static_cast<BlockState&>(*b.side);
   }
   static const BlockState& St(const DyeBlock& b)
   {
      static const BlockState none;
      return b.side ? static_cast<const BlockState&>(*b.side) : none;
   }
   // The kinetics a schedule reads: a history (nullptr: the label's kinetics) and its fingerprint (0: none); dose: a
   // dose clock with epochs (each dye's history from its bounds; ABI 14).
   struct ClockView {
      const KineticsHistory* hist;
      uint64_t fp;
      const StructClock* dose;
   };
   ClockView ViewOf(int s) const { return { HistoryOf(s), histFp_[(size_t)s], nullptr }; }
   // Makes b.pEvents cover time bins [b0, b1] (the query ends at t1), and
   // extends them ahead of time at a per-block point of their last bin
   // (shortFirst: a first build reaches only one bin ahead). True if it built
   // anything. Touches only b (runs in parallel).
   bool PersistentCover(DyeBlock& b, long b0, long b1, double t1, bool shortFirst) const
   {
      return PersistentCover(b, b0, b1, t1, shortFirst, ViewOf(b.structure));
   }
   bool PersistentCover(DyeBlock& b, long b0, long b1, double t1, bool shortFirst, const ClockView& v) const;
   // Whether PersistentCover(b, b0, b1, t1) would build (the same test).
   bool CoverWouldBuild(const DyeBlock& b, long b0, long b1, double t1) const
   {
      return CoverWouldBuild(b, b0, b1, t1, histFp_[(size_t)b.structure]);
   }
   bool CoverWouldBuild(const DyeBlock& b, long b0, long b1, double t1, uint64_t fp) const;
   // ABI 14: the clock a map query reads for structure s (DNA-PAINT and a non-PALM activation clock: on T) and its
   // ClockView, b's dye extent, and the map's per-dye state of b.
   int MapMode(int s) const;
   ClockView MapView(int s) const;
   BlockState::MapState& MapStateOf(DyeBlock& b) const;
   // DOSE: dye i's dose at tOpen and per second (made once per present).
   void DoseOf(DyeBlock& b, uint32_t i, double& clock, double& rate) const;
   // ACTIVATION: the block's walks valid for the map's steps and, for a new present, its heap of dyes (ActHeap: those
   // not live and not ended by tNow, keyed by a lower bound of their activation); ExactAct: dye i's activation.
   void ActPrep(DyeBlock& b) const;
   void ActHeap(DyeBlock& b, double tNow) const;
   double ExactAct(DyeBlock& b, uint32_t i) const;
   // The map-query prep of one block over [t0, t1) of T (in parallel over blocks; touches only b).
   bool MapPrep(DyeBlock& b, double t0, double t1, bool shortFirst) const;
   bool MapNeeds(const DyeBlock& b, double t0, double t1) const;
   // Builds b's blink schedule for a query [tLo, tMax) unless the cached one
   // covers it: the blinks ending after tLo and starting before the horizon
   // 2 tMax. A dye's blinks there do not depend on the query (DyeSchedule is
   // sequential from t = 0 and stops at the horizon), so any query history
   // gives the same blinks. True if it built (touches only b).
   bool Schedule(DyeBlock& b, double tLo, double tMax) const { return Schedule(b, tLo, tMax, ViewOf(b.structure)); }
   bool Schedule(DyeBlock& b, double tLo, double tMax, const ClockView& v) const;
   bool ScheduleCovers(const DyeBlock& b, double tLo, double tMax) const
   {
      return ScheduleCovers(b, tLo, tMax, histFp_[(size_t)b.structure]);
   }
   bool ScheduleCovers(const DyeBlock& b, double tLo, double tMax, uint64_t fp) const
   {
      const BlockState& st = St(b);
      return st.fp == fp && st.scheduled && st.horizon >= tMax && st.tLo <= tLo;
   }
   // Makes b's schedule fields those of the history of fingerprint fp:
   // a parked slot of that history, else empty ones (the old ones parked).
   // Touches only b.
   void UseHistorySlot(DyeBlock& b, uint64_t fp) const;
   // The DNA-PAINT bin range of a query [t0, t1) for structure s.
   struct PersistRange { bool persist; long b0, b1; };
   PersistRange PersistFor(int s, double t0, double t1) const { return PersistFor(s, t0, t1, ViewOf(s)); }
   PersistRange PersistFor(int s, double t0, double t1, const ClockView& v) const;
   // The schedule + persistent-cover prep of EventsInWindow/Prefetch, with
   // the build counts added to stats_ afterwards.
   struct PrepCounts { std::atomic<long> schedules{0}, covers{0}; };
   // Prefetch: the last region it completed (void once the world let a block go, or a label or the history changed).
   struct PrefetchRegion {
      double x0, y0, x1, y1, zMin, zMax;
      uint64_t evictions, labelVersion, histVersion;
      bool valid = false;
   };
   PrefetchRegion prefetchDone_ = {};
   // The kinetics history per structure (SetKineticsHistory; empty: none),
   // its fingerprint (0: none) and a count of its changes.
   std::array<KineticsHistory, structure::STRUCTURE_COUNT> hist_;
   std::array<uint64_t, structure::STRUCTURE_COUNT> histFp_ = {};
   uint64_t histVersion_ = 0;
   std::shared_ptr<const ClockMap> map_;   // ABI 14 (SetClockMap)
   uint64_t mapVersion_ = 0;
   std::vector<const PersistentEvent*> persistentScratch_;
   World* w_;
   std::array<LabelKinetics, structure::STRUCTURE_COUNT> labels_;
   KineticsStats stats_;
};

} // namespace isc::photophysics
