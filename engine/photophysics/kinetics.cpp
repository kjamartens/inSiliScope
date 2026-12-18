// The dyes' kinetics over the world's dye blocks (kinetics.h): schedules, persistent blinks, the kinetics history and
// the clock map's queries. (Was the kinetics half of world.cpp; here since 2026-12-08, the arithmetic unchanged.)
#include "photophysics/kinetics.h"

#include "base/WorldPool.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>

namespace isc::photophysics {

using namespace structure;

namespace {

// A dose clock's kinetics history for a dye at (x, y, z) (ABI 14): epoch e >= 1 from its dose bound[e - 1] there; an
// epoch the dye had no dose in gives way to the next (the later kinetics from the same dose).
void DoseHistory(const ClockMap& m, const StructClock& c, double x, double y, double z, KineticsHistory& out)
{
   out.tStart.assign(1, 0.0);
   out.kin.assign(1, c.hist.kin[0]);
   for (size_t e = 1; e < c.hist.Size(); e++) {
      const double B = m.Eval(c.bound[e - 1], x, y, z);
      if (B > out.tStart.back()) {
         out.tStart.push_back(B);
         out.kin.push_back(c.hist.kin[e]);
      } else {
         out.kin.back() = c.hist.kin[e];
      }
   }
}

} // namespace

Kinetics::PersistRange Kinetics::PersistFor(int s, double t0, double t1, const ClockView& v) const
{
   const KineticRates& kin = labels_[(size_t)s].kin;
   const KineticsHistory* h = v.hist;
   const double maxOn = PersistentMaxOn(kin, h);
   bool any = kin.activationRatePerSec > 0;
   if (h) {
      any = false;
      for (const KineticRates& q : h->kin) any = any || q.activationRatePerSec > 0;
   }
   return { any && t1 > t0, std::max(0L, (long)std::floor((t0 - maxOn) / PERSIST_BIN_SEC)),
            (long)std::floor(t1 / PERSIST_BIN_SEC) };
}

bool Kinetics::Prefetch(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                     double budgetMs)
{
   PoolScope scope(w_->Pool());
   // Nothing new since the last complete prefetch of a region holding this one.
   const PrefetchRegion r = { x0, y0, x1, y1, zMin, zMax, w_->Evictions(), w_->LabelVersion(), histVersion_, true };
   const PrefetchRegion& d = prefetchDone_;
   if (d.valid && x0 >= d.x0 && y0 >= d.y0 && x1 <= d.x1 && y1 <= d.y1 && zMin >= d.zMin && zMax <= d.zMax &&
       d.evictions == w_->Evictions() && d.labelVersion == w_->LabelVersion() && d.histVersion == histVersion_)
      return true;
   const auto deadline = std::chrono::steady_clock::now() +
                         std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                            std::chrono::duration<double, std::milli>(std::max(0.0, budgetMs)));
   w_->BeginDeadline(&deadline);
   PrepCounts n;
   w_->WalkDyeBlocks(
      x0, y0, x1, y1, zMin, zMax,
      [&](DyeBlock& b) {
         if (Schedule(b, t0, t1)) n.schedules++;
         const PersistRange pr = PersistFor(b.structure, t0, t1);
         if (pr.persist && St(b).persistent && PersistentCover(b, pr.b0, pr.b1, t1, false)) n.covers++;
      },
      [&](const DyeBlock& b) {
         if (b.dyes.empty()) return false;
         if (!ScheduleCovers(b, t0, t1)) return true;
         const PersistRange pr = PersistFor(b.structure, t0, t1);
         return pr.persist && St(b).persistent && CoverWouldBuild(b, pr.b0, pr.b1, t1);
      },
      [](DyeBlock&) {});
   stats_.schedulesBuilt += n.schedules.load();
   stats_.persistentBuilt += n.covers.load();
   const bool complete = !w_->EndDeadline();
   if (complete) {
      // Whatever this pass evicted lay outside the region (it keeps the
      // blocks it used), so count from after it.
      prefetchDone_ = r;
      prefetchDone_.evictions = w_->Evictions();
      prefetchDone_.valid = true;
   }
   stats_.prefetches++;
   return complete;
}

void Kinetics::UseHistorySlot(DyeBlock& b, uint64_t fp) const
{
   BlockState& st = St(b);
   if (st.fp == fp) return;
   BlockState::Slot cur;
   cur.fp = st.fp;
   cur.scheduled = st.scheduled;
   cur.tLo = st.tLo;
   cur.horizon = st.horizon;
   cur.maxOn = st.maxOn;
   cur.events.swap(st.events);
   cur.pEvents.swap(st.pEvents);
   cur.pBin0 = st.pBin0;
   cur.pBin1 = st.pBin1;
   auto it = std::find_if(st.parked.begin(), st.parked.end(), [&](const BlockState::Slot& s) { return s.fp == fp; });
   if (it != st.parked.end()) {
      st.scheduled = it->scheduled;
      st.tLo = it->tLo;
      st.horizon = it->horizon;
      st.maxOn = it->maxOn;
      st.events.swap(it->events);
      st.pEvents.swap(it->pEvents);
      st.pBin0 = it->pBin0;
      st.pBin1 = it->pBin1;
      st.parked.erase(it);
   } else {
      st.scheduled = false;
      st.tLo = st.horizon = st.maxOn = 0;
      st.pBin0 = st.pBin1 = 0;
   }
   st.fp = fp;
   if (cur.scheduled || !cur.pEvents.empty()) {
      st.parked.push_back(std::move(cur));
      if (st.parked.size() > kParkedSlots) st.parked.erase(st.parked.begin());   // the oldest
   }
}

bool Kinetics::SetKineticsHistory(const std::vector<double>& tStart, const std::vector<KineticRates>& kin)
{
   const size_t n = tStart.size();
   if (kin.size() != n * STRUCTURE_COUNT) return false;
   for (size_t i = 0; i < n; i++)
      if (!std::isfinite(tStart[i]) || (i == 0 ? tStart[i] != 0 : !(tStart[i] > tStart[i - 1]))) return false;
   for (const KineticRates& q : kin)
      if (!std::isfinite(q.activationRatePerSec) || !(q.activationRatePerSec >= 0) || !std::isfinite(q.onSec) ||
          !(q.onSec > 0) || !std::isfinite(q.offSec) || !(q.offSec >= 0) || !std::isfinite(q.bleachProb) ||
          !(q.bleachProb > 0) || !std::isfinite(q.photonCV) || !(q.photonCV >= 0) || !std::isfinite(q.initialOnSec) ||
          !(q.initialOnSec >= 0))
         return false;
   bool changed = false;
   for (int s = 0; s < STRUCTURE_COUNT; s++) {
      KineticsHistory h;
      h.tStart = tStart;
      for (size_t i = 0; i < n; i++) h.kin.push_back(kin[i * STRUCTURE_COUNT + (size_t)s]);
      // FNV-1a over the segments' bits (0 is kept for "no history").
      uint64_t fp = 0;
      if (n) {
         fp = 0xcbf29ce484222325ull;
         auto mix = [&](double v) {
            uint64_t u;
            std::memcpy(&u, &v, sizeof u);
            for (int byte = 0; byte < 8; byte++) { fp ^= (u >> (8 * byte)) & 0xFF; fp *= 0x100000001b3ull; }
         };
         for (size_t i = 0; i < n; i++) {
            const KineticRates& q = h.kin[i];
            mix(h.tStart[i]); mix(q.activationRatePerSec); mix(q.onSec); mix(q.offSec);
            mix(q.bleachProb); mix(q.photonCV); mix(q.initialOnSec);
         }
         if (fp == 0) fp = 1;
      }
      if (fp != histFp_[(size_t)s]) changed = true;
      hist_[(size_t)s] = std::move(h);
      histFp_[(size_t)s] = fp;
   }
   if (changed) {
      // The prefetch's key: the histories themselves (two alternating
      // histories do not redo each other's prefetch).
      histVersion_ = 0;
      for (uint64_t f : histFp_) histVersion_ = (histVersion_ ^ f) * 0x100000001b3ull + 0x9E3779B97F4A7C15ull;
   }
   return true;
}

bool Kinetics::Schedule(DyeBlock& b, double tLo, double tMax, const ClockView& v) const
{
   BlockState& st = St(b);
   UseHistorySlot(b, v.fp);
   if (st.scheduled && st.horizon >= tMax && st.tLo <= tLo) return false;
   const double horizon = 2 * tMax;
   st.events.clear();
   st.maxOn = 0;
   const LabelKinetics& label = labels_[(size_t)b.structure];
   st.persistent = label.mode == LabelMode::DnaPaint;
   if (!st.persistent && label.mode != LabelMode::WideField) {
      std::vector<Blink> blinks;
      KineticsHistory own;   // a dose clock with epochs: each dye's history from its bounds (ABI 14)
      for (uint32_t i = 0; i < (uint32_t)b.dyes.size(); i++) {
         const PackedDye& d = b.dyes[i];
         blinks.clear();
         const KineticsHistory* h = v.hist;
         if (v.dose) {
            DoseHistory(*map_, *v.dose, d.x, d.y, d.z, own);
            h = &own;
         }
         LabelSchedule(b.h1, d.K(), d.N(), label, &blinks, nullptr, horizon, h);
         for (uint32_t j = 0; j < (uint32_t)blinks.size(); j++) {
            const Blink& bl = blinks[j];
            if (!(bl.tOff > tLo)) continue;
            WorldEvent e = { d.x, d.y, d.z, bl.tOn, bl.tOff, bl.brightness, 0.0, d.id, (uint8_t)b.structure,
                             STATE_BLINK };
            e.key = (uint64_t)i << 32 | j;
            st.events.push_back(e);
            st.maxOn = std::max(st.maxOn, bl.tOff - bl.tOn);
         }
      }
      // Stable order: by tOn, ties by dye order (deterministic either way).
      std::stable_sort(st.events.begin(), st.events.end(),
                       [](const WorldEvent& a, const WorldEvent& e) { return a.tOn < e.tOn; });
   }
   st.scheduled = true;
   st.horizon = horizon;
   st.tLo = tLo;
   return true;
}

bool Kinetics::CoverWouldBuild(const DyeBlock& b, long b0, long b1, double t1, uint64_t fp) const
{
   const BlockState& st = St(b);
   if (st.fp != fp || b0 < st.pBin0 || b0 >= st.pBin1) return true;
   const double frac = b.phase * (1.0 / 4294967296.0);
   return !(b1 < st.pBin1 && t1 < (st.pBin1 - 1 + frac) * PERSIST_BIN_SEC);
}

bool Kinetics::PersistentCover(DyeBlock& b, long b0, long b1, double t1, bool shortFirst, const ClockView& v) const
{
   BlockState& st = St(b);
   UseHistorySlot(b, v.fp);
   const KineticRates& kin = labels_[(size_t)b.structure].kin;
   const KineticsHistory* hist = v.hist;
   double rate = kin.activationRatePerSec;
   if (hist) {
      rate = 0;
      for (const KineticRates& q : hist->kin) rate = std::max(rate, q.activationRatePerSec);
   }
   // Bins per build: up to 16 or ~2048 expected blinks.
   const double perBin = (double)b.dyes.size() * rate * PERSIST_BIN_SEC;
   const long L = (long)std::min(16.0, std::max(1.0, std::floor(2048.0 / std::max(perBin, 1e-9))));
   // A build ends on the block's own bin modulo L (aligned(base): the first such bin after base, at most L on), so
   // the blocks of a window extend in different bins, each every L bins (2026-11-29: they all ended on the same
   // bin, and a live DNA-PAINT view made L bins of blinks for every block within one bin's frames -- a second at
   // twice the frame time or more, every L seconds). What a block holds is only how far ahead it is made.
   const long resid = (long)(((uint64_t)(b.phase * 0x9E3779B1u) >> 8) % (uint64_t)L);
   auto aligned = [&](long base) { return base + 1 + (((resid - (base + 1)) % L) + L) % L; };
   long lo, hi;
   if (b0 < st.pBin0 || b0 >= st.pBin1) {
      // First use, a jump in time or a new label: build from scratch -- for a
      // query (shortFirst) only one bin ahead, so a window full of new blocks
      // (a stage jump, a label change) builds what it shows now and the rest
      // in the staggered extensions below.
      st.pEvents.clear();
      st.pBin0 = lo = b0;
      hi = shortFirst ? b1 + 2 : aligned(b1 + 1);
   } else {
      // Extend ahead of time, once t1 passes a per-block point in the last
      // bin covered: the blocks of a window then spread their builds over
      // that bin's frames instead of all building on the frame that enters
      // the next bin (a stall every PERSIST_BIN_SEC).
      const double frac = b.phase * (1.0 / 4294967296.0);
      if (b1 < st.pBin1 && t1 < (st.pBin1 - 1 + frac) * PERSIST_BIN_SEC) return false;
      // Drop the bins the lookback no longer reaches (tOn, hence bin, ascends).
      st.pEvents.erase(st.pEvents.begin(),
                      std::partition_point(st.pEvents.begin(), st.pEvents.end(),
                                           [&](const PersistentEvent& e) { return (long)e.bin < b0; }));
      st.pBin0 = b0;
      lo = st.pBin1;
      hi = aligned(std::max(b1 + 1, st.pBin1));
   }
   const size_t start = st.pEvents.size();
   std::vector<BinBlink> bl;
   for (uint32_t i = 0; i < (uint32_t)b.dyes.size(); i++) {
      const PackedDye& d = b.dyes[i];
      bl.clear();
      PersistentBlinksInBins(b.h1, d.K(), d.N(), kin, lo, hi - 1, bl, hist);
      for (const BinBlink& e : bl) st.pEvents.push_back({ e.tOn, e.tOff, e.brightness, i, e.bin, e.j });
   }
   // The new bins all start after the kept ones, so sorting them keeps the
   // whole list sorted by tOn.
   std::sort(st.pEvents.begin() + start, st.pEvents.end(),
             [](const PersistentEvent& a, const PersistentEvent& e) { return a.tOn < e.tOn; });
   st.pBin1 = hi;
   return true;
}

bool Kinetics::SetLabel(int structure, const Label& l)
{
   if (structure < 0 || structure >= STRUCTURE_COUNT || ValidateLabel(l)) return false;
   const Labelling was = w_->GetLabelling(structure);
   LabelKinetics& cur = labels_[(size_t)structure];
   const bool restSame = l.mode == cur.mode && l.preState == cur.preState &&
                         l.orientation.mode == was.orientation.mode && l.orientation.polarDeg == was.orientation.polarDeg &&
                         l.orientation.azimuthDeg == was.orientation.azimuthDeg &&
                         l.orientation.wobbleDeg == was.orientation.wobbleDeg && l.motion == was.motion &&
                         l.offTargetCount == was.offTargetCount;
   // The structure's half: the dyes are redrawn where the density, fluorescent fraction or linkage changed (the
   // blocks, and with them their schedules, are gone then); the label version counts, so the last prefetch is void.
   bool dyesChange = false;
   if (!w_->SetLabelling(structure, l, &dyesChange)) return false;
   // Only the kinetics change: the schedules made under a kinetics history
   // (fp != 0) never read the label's kinetics, so they stay.
   const bool kinOnly = !dyesChange && restSame;
   cur = l;
   if (dyesChange) return true;
   w_->ForEachCachedBlock([&](DyeBlock& b) {
      if (b.structure != structure || !b.side) return;
      BlockState& st = St(b);
      if (kinOnly) {
         auto& pk = st.parked;
         pk.erase(std::remove_if(pk.begin(), pk.end(), [](const BlockState::Slot& x) { return x.fp == 0; }), pk.end());
         if (st.fp != 0) return;
      }
      st.scheduled = false;
      st.map.reset();
      std::vector<WorldEvent>().swap(st.events);
      std::vector<PersistentEvent>().swap(st.pEvents);
      st.pBin0 = st.pBin1 = 0;
      if (!kinOnly) st.parked.clear();
   });
   return true;
}

Label Kinetics::GetLabel(int structure) const
{
   Label l;
   static_cast<Labelling&>(l) = w_->GetLabelling(structure);
   static_cast<LabelKinetics&>(l) = labels_[(size_t)structure];
   return l;
}

void Kinetics::EventsInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax,
                           double t0, double t1, std::vector<WorldEvent>& out)
{
   PoolScope scope(w_->Pool());
   // Blocks the window can see: their schedules and persistent blinks are
   // built (in parallel) before the serial pass below reads them.
   auto visible = [&](const DyeBlock& b) { return !b.dyes.empty() && !(b.zHi < zMin || b.zLo >= zMax); };
   PrepCounts n;
   auto prep = [&](DyeBlock& b) {
      if (Schedule(b, t0, t1)) n.schedules++;
      const PersistRange pr = PersistFor(b.structure, t0, t1);
      if (pr.persist && St(b).persistent && PersistentCover(b, pr.b0, pr.b1, t1, true)) n.covers++;
   };
   w_->WalkDyeBlocks(
      x0, y0, x1, y1, zMin, zMax, prep,
      [&](const DyeBlock& b) {
         if (!visible(b)) return false;
         if (!ScheduleCovers(b, t0, t1)) return true;
         const PersistRange pr = PersistFor(b.structure, t0, t1);
         return pr.persist && St(b).persistent && CoverWouldBuild(b, pr.b0, pr.b1, t1);
      },
      [&](DyeBlock& b) {
         if (!visible(b)) return;
         // Built above; this only checks (a block the prep skipped needs nothing).
         prep(b);
         BlockState& st = St(b);
         // Only blinks with tOn in [t0 - maxOn, t1) can overlap [t0, t1).
         auto it = std::lower_bound(st.events.begin(), st.events.end(), t0 - st.maxOn,
                                    [](const WorldEvent& e, double t) { return e.tOn < t; });
         for (; it != st.events.end() && it->tOn < t1; ++it) {
            const WorldEvent& e = *it;
            if (e.tOff > t0 && e.z >= zMin && e.z < zMax && e.x >= x0 && e.x < x1 && e.y >= y0 && e.y < y1)
               out.push_back(e);
         }
         // DNA-PAINT sites never bleach, so their blinks are addressed per time
         // bin (see PersistentBlinks) and cached for a range of bins. The answer
         // is PersistentBlinks' for every site in the window, in its order
         // (site, bin, j).
         const PersistRange pr = PersistFor(b.structure, t0, t1);
         if (!st.persistent || !pr.persist) return;
         std::vector<const PersistentEvent*>& hit = persistentScratch_;
         hit.clear();
         auto p = std::lower_bound(st.pEvents.begin(), st.pEvents.end(), pr.b0 * PERSIST_BIN_SEC,
                                   [](const PersistentEvent& e, double t) { return e.tOn < t; });
         for (; p != st.pEvents.end() && p->tOn < t1; ++p) {
            if (p->bin < (uint32_t)pr.b0 || !(p->tOff > t0)) continue;
            const PackedDye& d = b.dyes[p->dye];
            if (d.z >= zMin && d.z < zMax && d.x >= x0 && d.x < x1 && d.y >= y0 && d.y < y1) hit.push_back(&*p);
         }
         std::sort(hit.begin(), hit.end(), [](const PersistentEvent* a, const PersistentEvent* e) {
            return a->dye != e->dye ? a->dye < e->dye : a->bin != e->bin ? a->bin < e->bin : a->j < e->j;
         });
         for (const PersistentEvent* e : hit) {
            const PackedDye& d = b.dyes[e->dye];
            out.push_back({ d.x, d.y, d.z, e->tOn, e->tOff, e->brightness, 0.0, d.id, (uint8_t)b.structure, STATE_BLINK });
         }
      });
   stats_.schedulesBuilt += n.schedules.load();
   stats_.persistentBuilt += n.covers.load();
}

void Kinetics::ContinuousInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax, double tMin,
                               std::vector<WorldEvent>& out)
{
   PoolScope scope(w_->Pool());
   std::vector<ContWindow> cont;
   w_->WalkDyeBlocks(x0, y0, x1, y1, zMin, zMax, nullptr, nullptr, [&](DyeBlock& b) {
      if (b.dyes.empty() || b.zHi < zMin || b.zLo >= zMax) return;
      const LabelKinetics& label = labels_[(size_t)b.structure];
      if (label.mode == LabelMode::DnaPaint) return;
      for (const PackedDye& d : b.dyes) {
         if (!(d.z >= zMin && d.z < zMax && d.x >= x0 && d.x < x1 && d.y >= y0 && d.y < y1)) continue;
         cont.clear();
         LabelSchedule(b.h1, d.K(), d.N(), label, nullptr, &cont, INFINITY, HistoryOf(b.structure));
         for (const ContWindow& w : cont)
            if (w.tOff > tMin)
               out.push_back({ d.x, d.y, d.z, w.tOn, w.tOff, 1.0, w.aux, d.id, (uint8_t)b.structure, w.state });
      }
   });
}

// A block's map state: made on first use, touched only by its block's prep (in parallel over blocks).
struct Kinetics::BlockState::MapState {
   // The present (the structure clock's fpNow): DOSE: per dye its dose at tOpen and per second after (valid where
   // mark == gen, made on demand); the bounds over the block of both (ACTIVATION: of the rate).
   uint64_t fpNow = 0;
   uint32_t gen = 0;
   std::vector<uint32_t> mark;
   std::vector<double> clock, rate;
   bool bounded = false;
   double cLo = 0, cHi = 0, rLo = 0, rHi = 0;
   // ACTIVATION: per dye its draw E and its walk over the steps (from: the steps summed, H: the hazard after them;
   // from = CROSSED: activated within them, at H), valid for the steps of fingerprint chain (the first chainLen; a
   // longer list with that prefix continues the walks); each step's increment bound over the block (stepHi, for the
   // steps up to fingerprint stepFp) and their suffix sums remHi. For the present (actFp = fpNow): tAct, the exact
   // activation where known (NaN: not yet; CROSSED: H), the end of its last blink (endAt, NaN: not known), and a
   // min-heap of the dyes not live (a lower bound of their activation, or it), popped as the queries reach it.
   static constexpr uint32_t CROSSED = 0xFFFFFFFFu;
   bool haveE = false;
   std::vector<double> E, H;
   std::vector<uint32_t> from;
   uint64_t chain = 0;
   size_t chainLen = 0;
   uint64_t stepFp = 0;
   std::vector<double> stepHi, remHi;
   bool haveAct = false;
   uint64_t actFp = 0;
   std::vector<double> tAct, endAt;
   std::vector<uint8_t> isLive;
   std::vector<std::pair<double, uint32_t>> heap;
   // The live dyes of EventsInMap: activated before the last query's end, each with its whole schedule in arena (the
   // blinks before next ended by liveT0; the dye dropped once all have). Time going back makes them anew.
   struct Live {
      uint32_t dye, begin, count, next;
   };
   double liveT0 = -INFINITY;
   std::vector<Live> live;
   std::vector<Blink> arena;
   // The continuous windows of a dose or global clock on the dye's own clock (made once per schedule fingerprint
   // contFp), sorted by their end (ties: dye order), each with its place in dye order.
   struct Cont {
      double on, off, aux;
      uint32_t dye, order;
      uint8_t state;
   };
   bool haveCont = false;
   uint64_t contFp = 0;
   std::vector<Cont> cont;
   // With a bleach (the clock's bleach fields): each window's answer in T (on, off -- its own end and its bleach's --,
   // the dye's clock and rate; off -INFINITY: never), made once per present (endFp) and window cache, and the windows
   // that are ever open by that end (byEnd).
   struct End {
      double on, off, clock, rate;
   };
   bool haveEnd = false;
   uint64_t endFp = 0;
   std::vector<End> end;
   std::vector<uint32_t> byEnd;
   // The query's answer for this block (made in the parallel prep, taken in block order), and its counts (schedules
   // built, dye clocks read, activation walks), summed into the stats by the serial pass.
   std::vector<WorldEvent> out;
   std::vector<MapWindow> contOut;
   long nSchedules = 0, nDyes = 0, nWalks = 0;
};

void Kinetics::BlockState::AddMemory(double* v) const
{
   auto bytes = [](const auto& vec) { return (double)vec.capacity() * sizeof(vec[0]); };
   v[3] += bytes(events);
   v[4] += bytes(pEvents);
   for (const Slot& s : parked) {
      v[3] += bytes(s.events) + sizeof(Slot);
      v[4] += bytes(s.pEvents);
   }
   if (map) {
      const MapState& m = *map;
      v[5] += sizeof(MapState) + bytes(m.mark) + bytes(m.clock) + bytes(m.rate) + bytes(m.E) + bytes(m.H) +
              bytes(m.from) + bytes(m.stepHi) + bytes(m.remHi) + bytes(m.tAct) + bytes(m.endAt) + bytes(m.isLive) +
              bytes(m.heap) + bytes(m.live) + bytes(m.arena) + bytes(m.cont) + bytes(m.end) + bytes(m.byEnd) +
              bytes(m.out) + bytes(m.contOut);
   }
   v[6] += sizeof(BlockState);
}

namespace {
struct MapQuery {
   double x0, y0, x1, y1, zMin, zMax, t0, t1;
   bool In(double x, double y, double z) const { return z >= zMin && z < zMax && x >= x0 && x < x1 && y >= y0 && y < y1; }
};
} // namespace

bool Kinetics::SetClockMap(ClockMap m, std::string* err)
{
   if (m.s.size() != (size_t)STRUCTURE_COUNT) {
      if (err) *err = "the clock map needs one clock per structure";
      return false;
   }
   if (const char* e = m.Finish()) {
      if (err) *err = e;
      return false;
   }
   map_ = std::make_shared<const ClockMap>(std::move(m));
   mapVersion_++;
   return true;
}

int Kinetics::MapMode(int s) const
{
   const StructClock& c = map_->s[(size_t)s];
   const LabelKinetics& label = labels_[(size_t)s];
   if (label.mode == LabelMode::DnaPaint) return CLOCK_GLOBAL;
   if (c.mode == CLOCK_ACTIVATION && label.mode != LabelMode::PALM) return CLOCK_GLOBAL;
   return c.mode;
}

Kinetics::ClockView Kinetics::MapView(int s) const
{
   const StructClock& c = map_->s[(size_t)s];
   const bool doseEpochs = MapMode(s) == CLOCK_DOSE && c.hist.Size() > 1;
   // A clock read on T where the map gives a dose or activation clock (MapMode): its kinetics as a history in T.
   if (MapMode(s) == CLOCK_GLOBAL && c.mode != CLOCK_GLOBAL) return { &c.hist, c.fpHistT, nullptr };
   return { &c.hist, c.fpSchedule, doseEpochs ? &c : nullptr };
}

Kinetics::BlockState::MapState& Kinetics::MapStateOf(DyeBlock& b) const
{
   if (!St(b).map) St(b).map = std::make_shared<BlockState::MapState>();
   BlockState::MapState& ms = *St(b).map;
   const StructClock& c = map_->s[(size_t)b.structure];
   if (ms.fpNow != c.fpNow || !ms.bounded) {
      ms.fpNow = c.fpNow;
      if (++ms.gen == 0) {
         std::fill(ms.mark.begin(), ms.mark.end(), 0u);
         ms.gen = 1;
      }
      World::BlockBox(b);
      map_->Bounds(c.total, b.bx0, b.bx1, b.by0, b.by1, b.zLo, b.zHi, c.totalC, ms.cLo, ms.cHi);
      map_->Bounds(c.rate, b.bx0, b.bx1, b.by0, b.by1, b.zLo, b.zHi, c.rateC, ms.rLo, ms.rHi);
      ms.bounded = true;
   }
   return ms;
}

void Kinetics::DoseOf(DyeBlock& b, uint32_t i, double& clock, double& rate) const
{
   BlockState::MapState& ms = *St(b).map;
   if (ms.mark.size() != b.dyes.size()) {   // made on the first dose read
      ms.mark.assign(b.dyes.size(), 0u);
      ms.clock.assign(b.dyes.size(), 0.0);
      ms.rate.assign(b.dyes.size(), 0.0);
   }
   if (ms.mark[i] != ms.gen) {
      const StructClock& c = map_->s[(size_t)b.structure];
      const PackedDye& d = b.dyes[i];
      ms.clock[i] = map_->Eval(c.total, d.x, d.y, d.z, c.totalC);
      ms.rate[i] = map_->Eval(c.rate, d.x, d.y, d.z, c.rateC);
      ms.mark[i] = ms.gen;
      ms.nDyes++;
   }
   clock = ms.clock[i];
   rate = ms.rate[i];
}

namespace {
using HeapItem = std::pair<double, uint32_t>;
// A min-heap on (time, dye).
bool HeapAfter(const HeapItem& a, const HeapItem& e) { return a > e; }
} // namespace

void Kinetics::ActPrep(DyeBlock& b) const
{
   BlockState::MapState& ms = MapStateOf(b);
   const StructClock& c = map_->s[(size_t)b.structure];
   const size_t n = b.dyes.size();
   const double nan = std::numeric_limits<double>::quiet_NaN();
   if (!ms.haveE || ms.E.size() != n) {
      ms.E.resize(n);
      for (size_t i = 0; i < n; i++) ms.E[i] = ActivationDraw(b.h1, b.dyes[i].K(), b.dyes[i].N());
      ms.haveE = true;
      ms.from.clear();
   }
   if (ms.from.size() != n || ms.chainLen > c.steps.size() ||
       (ms.chainLen > 0 && c.stepFp[ms.chainLen - 1] != ms.chain)) {
      // Steps other than those walked: every walk from the start.
      ms.from.assign(n, 0u);
      ms.H.assign(n, 0.0);
      ms.tAct.assign(n, nan);
      ms.endAt.assign(n, nan);
      ms.isLive.assign(n, 0);
      ms.live.clear();
      ms.arena.clear();
      ms.chainLen = 0;
      ms.chain = 0;
      ms.haveAct = false;
   }
   const uint64_t sfp = c.steps.empty() ? 0 : c.stepFp.back();
   if (ms.stepFp != sfp || ms.stepHi.size() != c.steps.size() || ms.remHi.size() != c.steps.size() + 1) {
      // The bounds of the steps both lists share (the same prefix), then the new ones.
      size_t keep = ms.stepHi.size();
      if (!(keep <= c.steps.size() && (keep == 0 || c.stepFp[keep - 1] == ms.stepFp))) keep = 0;
      World::BlockBox(b);
      ms.stepHi.resize(keep);
      for (size_t k = keep; k < c.steps.size(); k++) {
         double lo, hi;
         map_->Bounds(c.steps[k].field, b.bx0, b.bx1, b.by0, b.by1, b.zLo, b.zHi, c.steps[k].c, lo, hi);
         ms.stepHi.push_back(std::max(0.0, hi));
      }
      ms.remHi.assign(c.steps.size() + 1, 0.0);
      for (size_t k = c.steps.size(); k-- > 0;) ms.remHi[k] = ms.remHi[k + 1] + ms.stepHi[k];
      ms.stepFp = sfp;
   }
   if (ms.haveAct && ms.actFp == c.fpNow) return;
   // A new present: the activations after the steps are new (the live dyes activated in them stay).
   for (size_t i = 0; i < n; i++) {
      if (ms.from[i] == BlockState::MapState::CROSSED) {
         ms.tAct[i] = ms.H[i];
      } else {
         ms.tAct[i] = nan;
         ms.endAt[i] = nan;
      }
   }
   size_t k = 0;
   for (const BlockState::MapState::Live& L : ms.live) {
      if (ms.from[L.dye] == BlockState::MapState::CROSSED) ms.live[k++] = L;
      else ms.isLive[L.dye] = 0;
   }
   ms.live.resize(k);
   ActHeap(b, ms.liveT0);
   ms.haveAct = true;
   ms.actFp = c.fpNow;
}

void Kinetics::ActHeap(DyeBlock& b, double tNow) const
{
   BlockState::MapState& ms = *St(b).map;
   const StructClock& c = map_->s[(size_t)b.structure];
   ms.heap.clear();
   for (uint32_t i = 0; i < (uint32_t)b.dyes.size(); i++) {
      if (ms.isLive[i] || ms.endAt[i] <= tNow) continue;   // live, or every blink ended by now
      double key = ms.tAct[i];
      if (std::isnan(key)) {
         // A lower bound: the hazard still missing after every remaining step's most, at the block's highest rate.
         const size_t f = ms.from[i];
         const double g = ms.E[i] - ms.H[i] - ms.remHi[f];
         if (g <= 0) key = f < c.steps.size() ? c.steps[f].t0 : c.tOpen;
         else key = ms.rHi > 0 ? c.tOpen + g / ms.rHi : INFINITY;
      }
      if (key < INFINITY) ms.heap.push_back({ key, i });
   }
   std::make_heap(ms.heap.begin(), ms.heap.end(), HeapAfter);
}

double Kinetics::ExactAct(DyeBlock& b, uint32_t i) const
{
   BlockState::MapState& ms = *St(b).map;
   if (!std::isnan(ms.tAct[i])) return ms.tAct[i];
   const StructClock& c = map_->s[(size_t)b.structure];
   const PackedDye& d = b.dyes[i];
   size_t f = ms.from[i];
   double H = ms.H[i];
   if (f < c.steps.size()) {
      const double t = ActivationInSteps(*map_, c, d.x, d.y, d.z, ms.E[i], f, H);
      ms.nWalks++;
      const size_t used = std::isnan(t) ? f : f + 1;
      if (used > ms.chainLen) {
         ms.chainLen = used;
         ms.chain = c.stepFp[used - 1];
      }
      if (!std::isnan(t)) {
         ms.from[i] = BlockState::MapState::CROSSED;
         ms.H[i] = t;
         return ms.tAct[i] = t;
      }
      ms.from[i] = (uint32_t)f;
      ms.H[i] = H;
   }
   // After the steps: the open record's rate.
   const double S = map_->Eval(c.rate, d.x, d.y, d.z, c.rateC);
   ms.nDyes++;
   return ms.tAct[i] = S > 0 ? c.tOpen + (ms.E[i] - H) / S : INFINITY;
}

bool Kinetics::MapNeeds(const DyeBlock& b, double, double) const
{
   return !b.dyes.empty();
}

bool Kinetics::MapPrep(DyeBlock& b, double t0, double t1, bool shortFirst) const
{
   if (b.dyes.empty()) return false;
   const int s = b.structure;
   const int mode = MapMode(s);
   const StructClock& c = map_->s[(size_t)s];
   bool built = false;
   if (mode == CLOCK_GLOBAL) {
      const ClockView v = MapView(s);
      built = Schedule(b, t0, t1, v);
      const PersistRange pr = PersistFor(s, t0, t1, v);
      if (pr.persist && St(b).persistent && PersistentCover(b, pr.b0, pr.b1, t1, shortFirst, v)) built = true;
      return built;
   }
   BlockState::MapState& ms = MapStateOf(b);
   if (mode == CLOCK_DOSE) {
      if (!(ms.rHi > 0)) return false;   // frozen everywhere: nothing to show
      const double d0 = t0 - c.tOpen, d1 = t1 - c.tOpen;
      const double lo = ms.cLo + (d0 >= 0 ? ms.rLo * d0 : ms.rHi * d0);
      const double hi = ms.cHi + (d1 >= 0 ? ms.rHi * d1 : ms.rLo * d1);
      // From a whole second of dose below (the bounds' rounding margin moves with them: a pose change that leaves a
      // block's least dose alone must not rebuild its schedule).
      return Schedule(b, std::max(0.0, std::floor(lo) - 1.0), hi, MapView(s));
   }
   // ACTIVATION: every dye's activation for the present (no schedule: the blinks are made per live dye).
   ActPrep(b);
   return false;
}

void Kinetics::EventsInMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                        std::vector<WorldEvent>& out)
{
   if (!map_) {
      EventsInWindow(x0, y0, x1, y1, zMin, zMax, t0, t1, out);
      return;
   }
   PoolScope scope(w_->Pool());
   const MapQuery q = { x0, y0, x1, y1, zMin, zMax, t0, t1 };
   auto visible = [&](const DyeBlock& b) { return !b.dyes.empty() && !(b.zHi < zMin || b.zLo >= zMax); };
   // Each block's answer is made in the parallel prep (it reads and builds only its own caches), then taken in order.
   auto emit = [&](DyeBlock& b) {
      const bool built = MapPrep(b, t0, t1, true);
      BlockState& st = St(b);
      MapStateOf(b).nSchedules += built;
      std::vector<WorldEvent> res;
      const int s = b.structure;
      const int mode = MapMode(s);
      const StructClock& c = map_->s[(size_t)s];
      if (mode == CLOCK_GLOBAL) {
         // As EventsInWindow, on T.
         const ClockView v = MapView(s);
         auto it = std::lower_bound(st.events.begin(), st.events.end(), t0 - st.maxOn,
                                    [](const WorldEvent& e, double t) { return e.tOn < t; });
         for (; it != st.events.end() && it->tOn < t1; ++it)
            if (it->tOff > t0 && q.In(it->x, it->y, it->z)) res.push_back(*it);
         const PersistRange pr = PersistFor(s, t0, t1, v);
         if (st.persistent && pr.persist) {
            std::vector<const PersistentEvent*> hit;
            auto p = std::lower_bound(st.pEvents.begin(), st.pEvents.end(), pr.b0 * PERSIST_BIN_SEC,
                                      [](const PersistentEvent& e, double t) { return e.tOn < t; });
            for (; p != st.pEvents.end() && p->tOn < t1; ++p) {
               if (p->bin < (uint32_t)pr.b0 || !(p->tOff > t0)) continue;
               const PackedDye& d = b.dyes[p->dye];
               if (q.In(d.x, d.y, d.z)) hit.push_back(&*p);
            }
            std::sort(hit.begin(), hit.end(), [](const PersistentEvent* a, const PersistentEvent* e) {
               return a->dye != e->dye ? a->dye < e->dye : a->bin != e->bin ? a->bin < e->bin : a->j < e->j;
            });
            for (const PersistentEvent* e : hit) {
               const PackedDye& d = b.dyes[e->dye];
               res.push_back({ d.x, d.y, d.z, e->tOn, e->tOff, e->brightness, 0.0, d.id, (uint8_t)s, STATE_BLINK });
            }
         }
      } else {
         BlockState::MapState& ms = MapStateOf(b);
         struct Cand { double tOn, own; uint64_t key; WorldEvent e; };
         std::vector<Cand> cand;
         if (mode == CLOCK_DOSE && ms.rHi > 0) {
            // The block's events on the dose clock that some dye's window can reach, each against its own window,
            // mapped to T at its dye's rate now.
            const double d0 = t0 - c.tOpen, d1 = t1 - c.tOpen;
            const double lo = ms.cLo + (d0 >= 0 ? ms.rLo * d0 : ms.rHi * d0);
            const double hi = ms.cHi + (d1 >= 0 ? ms.rHi * d1 : ms.rLo * d1);
            auto it = std::lower_bound(st.events.begin(), st.events.end(), lo - st.maxOn,
                                       [](const WorldEvent& e, double t) { return e.tOn < t; });
            for (; it != st.events.end() && it->tOn < hi; ++it) {
               const WorldEvent& e = *it;
               if (!(e.tOff > lo) || !q.In(e.x, e.y, e.z)) continue;
               double tau, R;
               DoseOf(b, (uint32_t)(e.key >> 32), tau, R);
               if (!(R > 0)) continue;
               const double a0 = tau + R * d0, a1 = tau + R * d1;
               if (!(e.tOn < a1 && e.tOff > a0)) continue;
               WorldEvent o = e;
               o.tOn = c.tOpen + (e.tOn - tau) / R;
               o.tOff = c.tOpen + (e.tOff - tau) / R;
               cand.push_back({ o.tOn, e.tOn, e.key, o });
            }
         } else if (mode == CLOCK_ACTIVATION) {
            // The live dyes: those activated before t1 whose blinks have not all ended by t0, taken from the heap.
            using Live = BlockState::MapState::Live;
            if (t0 < ms.liveT0) {   // time went back: anew from t0
               for (const BlockState::MapState::Live& L : ms.live) ms.isLive[L.dye] = 0;
               ms.live.clear();
               ms.arena.clear();
               ActHeap(b, t0);
            }
            ms.liveT0 = t0;
            std::vector<Blink> bl;
            const LabelKinetics& label = labels_[(size_t)s];
            while (!ms.heap.empty() && ms.heap.front().first < t1) {
               std::pop_heap(ms.heap.begin(), ms.heap.end(), HeapAfter);
               const uint32_t i = ms.heap.back().second;
               ms.heap.pop_back();
               const double tA = ExactAct(b, i);
               if (!(tA < t1)) {   // later: back with its exact time
                  if (tA < INFINITY) {
                     ms.heap.push_back({ tA, i });
                     std::push_heap(ms.heap.begin(), ms.heap.end(), HeapAfter);
                  }
                  continue;
               }
               if (ms.endAt[i] <= t0) continue;   // every blink ended before (NaN: not known yet)
               const PackedDye& d = b.dyes[i];
               bl.clear();
               LabelScheduleActivated(b.h1, d.K(), d.N(), label, &c.hist, tA, &bl, nullptr);
               ms.endAt[i] = bl.empty() ? tA : bl.back().tOff;
               if (ms.endAt[i] <= t0) continue;
               ms.isLive[i] = 1;
               ms.live.push_back({ i, (uint32_t)ms.arena.size(), (uint32_t)bl.size(), 0u });
               ms.arena.insert(ms.arena.end(), bl.begin(), bl.end());
            }
            size_t kept = 0;
            for (size_t k = 0; k < ms.live.size();) {
               Live& L = ms.live[k];
               const Blink* a = ms.arena.data() + L.begin;
               while (L.next < L.count && !(a[L.next].tOff > t0)) L.next++;
               if (L.next == L.count) {   // all ended: never again (time goes on)
                  ms.isLive[L.dye] = 0;
                  ms.live[k] = ms.live.back();
                  ms.live.pop_back();
                  continue;
               }
               kept += L.count;
               const PackedDye& d = b.dyes[L.dye];
               if (q.In(d.x, d.y, d.z))
                  for (uint32_t j = L.next; j < L.count && a[j].tOn < t1; j++) {
                     WorldEvent e = { d.x, d.y, d.z, a[j].tOn, a[j].tOff, a[j].brightness, 0.0, d.id, (uint8_t)s,
                                      STATE_BLINK };
                     e.key = (uint64_t)L.dye << 32 | j;
                     cand.push_back({ e.tOn, e.tOn, e.key, e });
                  }
               k++;
            }
            if (ms.arena.size() > 4096 && ms.arena.size() > 4 * kept) {   // drop the dead dyes' blinks
               std::vector<Blink> a;
               a.reserve(kept);
               for (Live& L : ms.live) {
                  const uint32_t at = (uint32_t)a.size();
                  a.insert(a.end(), ms.arena.begin() + L.begin, ms.arena.begin() + L.begin + L.count);
                  L.begin = at;
               }
               ms.arena.swap(a);
            }
         }
         std::sort(cand.begin(), cand.end(), [](const Cand& a, const Cand& e) {
            return a.tOn != e.tOn ? a.tOn < e.tOn : a.own != e.own ? a.own < e.own : a.key < e.key;
         });
         res.reserve(cand.size());
         for (const Cand& k : cand) res.push_back(k.e);
      }
      MapStateOf(b).out.swap(res);
   };
   w_->WalkDyeBlocks(
      x0, y0, x1, y1, zMin, zMax, emit, [&](const DyeBlock& b) { return visible(b); },
      [&](DyeBlock& b) {
         if (!visible(b) || !St(b).map) return;
         BlockState::MapState& ms = *St(b).map;
         out.insert(out.end(), ms.out.begin(), ms.out.end());
         ms.out.clear();
         stats_.schedulesBuilt += ms.nSchedules;
         stats_.mapDyes += ms.nDyes;
         stats_.mapWalks += ms.nWalks;
         ms.nSchedules = ms.nDyes = ms.nWalks = 0;
      });
}

void Kinetics::ContinuousInMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double tMin,
                            std::vector<MapWindow>& out, uint32_t structMask)
{
   if (!map_) {
      std::vector<WorldEvent> ev;
      ContinuousInWindow(x0, y0, x1, y1, zMin, zMax, tMin, ev);
      for (const WorldEvent& e : ev) out.push_back({ e, 0.0, 1.0 });
      return;
   }
   PoolScope scope(w_->Pool());
   auto visible = [&](const DyeBlock& b) {
      return !b.dyes.empty() && ((structMask >> b.structure) & 1u) && !(b.zHi < zMin || b.zLo >= zMax) &&
             labels_[(size_t)b.structure].mode != LabelMode::DnaPaint;
   };
   auto in = [&](const PackedDye& d) { return d.z >= zMin && d.z < zMax && d.x >= x0 && d.x < x1 && d.y >= y0 && d.y < y1; };
   auto emit = [&](DyeBlock& b) {
      const int s = b.structure;
      const LabelKinetics& label = labels_[(size_t)s];
      const int mode = MapMode(s);
      const StructClock& c = map_->s[(size_t)s];
      BlockState::MapState& ms = MapStateOf(b);
      std::vector<MapWindow>& res = ms.contOut;
      res.clear();
      std::vector<ContWindow> cont;
      // A budgeted window (a WideField dye's, a PALM pre state's) ends at its bleach when that is earlier.
      const bool bleach = HasBleach(c);
      auto bleached = [&](const PackedDye& d, uint8_t state, double aux, double off) {
         return bleach && (state == STATE_ALWAYS_ON || state == STATE_PRE)
                   ? std::min(off, BleachEnd(*map_, c, d.x, d.y, d.z, aux)) : off;
      };
      if (mode == CLOCK_ACTIVATION) {
         // The pre windows end at each dye's activation (made per query from the walk's memo).
         ActPrep(b);
         for (uint32_t i = 0; i < (uint32_t)b.dyes.size(); i++) {
            const PackedDye& d = b.dyes[i];
            if (!in(d)) continue;
            cont.clear();
            const double tA = ExactAct(b, i);
            LabelScheduleActivated(b.h1, d.K(), d.N(), label, &c.hist, tA, nullptr, &cont);
            for (const ContWindow& w : cont) {
               const double off = bleached(d, w.state, w.aux, w.tOff);
               if (off > tMin)
                  res.push_back({ { d.x, d.y, d.z, w.tOn, off, 1.0, w.aux, d.id, (uint8_t)s, w.state }, tA, 1.0 });
            }
         }
         return;
      }
      // Dose and global clocks: the windows on the dye's own clock, cached per schedule fingerprint.
      const ClockView v = MapView(s);
      if (!ms.haveCont || ms.contFp != v.fp) {
         ms.cont.clear();
         KineticsHistory own;
         uint32_t order = 0;
         for (uint32_t i = 0; i < (uint32_t)b.dyes.size(); i++) {
            const PackedDye& d = b.dyes[i];
            const KineticsHistory* h = v.hist;
            if (v.dose) {
               DoseHistory(*map_, *v.dose, d.x, d.y, d.z, own);
               h = &own;
            }
            cont.clear();
            LabelSchedule(b.h1, d.K(), d.N(), label, nullptr, &cont, INFINITY, h);
            for (const ContWindow& w : cont) ms.cont.push_back({ w.tOn, w.tOff, w.aux, i, order++, w.state });
         }
         std::stable_sort(ms.cont.begin(), ms.cont.end(),
                          [](const BlockState::MapState::Cont& a, const BlockState::MapState::Cont& e) { return a.off < e.off; });
         ms.haveCont = true;
         ms.contFp = v.fp;
         ms.haveEnd = false;
      }
      // A window in T: its own times mapped at its dye's dose (DOSE; frozen: a window holding its dose lasts, the
      // others never are: false), a budgeted one's end at its bleach.
      using Cont = BlockState::MapState::Cont;
      auto inT = [&](const Cont& w, double& on, double& off, double& clock, double& rate) {
         on = w.on;
         off = w.off;
         clock = c.tOpen;
         rate = 1.0;
         if (mode == CLOCK_DOSE) {
            DoseOf(b, w.dye, clock, rate);
            if (rate > 0) {
               on = c.tOpen + (w.on - clock) / rate;
               off = c.tOpen + (w.off - clock) / rate;
            } else {
               if (w.on > clock || !(w.off > clock)) return false;
               on = -INFINITY;
               off = INFINITY;
            }
         }
         off = bleached(b.dyes[w.dye], w.state, w.aux, off);
         return true;
      };
      std::vector<uint32_t> hit;   // the windows open after tMin (their places in cont)
      if (bleach) {
         // Every window's answer in T once per present, the windows by its end: a query takes those still open (a
         // bleached sample costs its live dyes, not all of them, frame after frame).
         if (!ms.haveEnd || ms.endFp != c.fpNow) {
            ms.end.resize(ms.cont.size());
            ms.byEnd.clear();
            for (uint32_t k = 0; k < (uint32_t)ms.cont.size(); k++) {
               BlockState::MapState::End& e = ms.end[k];
               if (!inT(ms.cont[k], e.on, e.off, e.clock, e.rate)) e.off = -INFINITY;
               if (e.off > -INFINITY) ms.byEnd.push_back(k);
            }
            std::sort(ms.byEnd.begin(), ms.byEnd.end(), [&](uint32_t a, uint32_t e) {
               return ms.end[a].off != ms.end[e].off ? ms.end[a].off < ms.end[e].off : a < e;
            });
            ms.haveEnd = true;
            ms.endFp = c.fpNow;
         }
         auto it = std::upper_bound(ms.byEnd.begin(), ms.byEnd.end(), tMin,
                                    [&](double t, uint32_t k) { return t < ms.end[k].off; });
         for (; it != ms.byEnd.end(); ++it)
            if (in(b.dyes[ms.cont[*it].dye])) hit.push_back(*it);
      } else {
         // Only windows ending after the block's least clock at tMin can still be open.
         double lo = tMin;
         if (mode == CLOCK_DOSE) {
            const double d0 = tMin - c.tOpen;
            lo = ms.cLo + (d0 >= 0 ? ms.rLo * d0 : ms.rHi * d0);
         }
         auto it = std::upper_bound(ms.cont.begin(), ms.cont.end(), lo, [](double t, const Cont& w) { return t < w.off; });
         for (; it != ms.cont.end(); ++it) {
            if (!in(b.dyes[it->dye])) continue;
            double on, off, clock, rate;
            if (inT(*it, on, off, clock, rate) && off > tMin) hit.push_back((uint32_t)(it - ms.cont.begin()));
         }
      }
      // In dye order (each window's place in it), the rows made last (inT again: the same numbers).
      std::sort(hit.begin(), hit.end(), [&](uint32_t a, uint32_t e) { return ms.cont[a].order < ms.cont[e].order; });
      res.reserve(hit.size());
      for (uint32_t k : hit) {
         const Cont& w = ms.cont[k];
         const PackedDye& d = b.dyes[w.dye];
         double on, off, clock, rate;
         if (bleach) {
            const BlockState::MapState::End& e = ms.end[k];
            on = e.on;
            off = e.off;
            clock = e.clock;
            rate = e.rate;
         } else {
            inT(w, on, off, clock, rate);
         }
         res.push_back({ { d.x, d.y, d.z, on, off, 1.0, w.aux, d.id, (uint8_t)s, w.state }, clock, rate });
      }
   };
   w_->WalkDyeBlocks(
      x0, y0, x1, y1, zMin, zMax, emit, [&](const DyeBlock& b) { return visible(b); },
      [&](DyeBlock& b) {
         if (!visible(b) || !St(b).map) return;
         BlockState::MapState& ms = *St(b).map;
         out.insert(out.end(), ms.contOut.begin(), ms.contOut.end());
         std::vector<MapWindow>().swap(ms.contOut);
         stats_.mapDyes += ms.nDyes;
         stats_.mapWalks += ms.nWalks;
         ms.nDyes = ms.nWalks = 0;
      });
}

bool Kinetics::PrefetchMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                        double budgetMs)
{
   if (!map_) return Prefetch(x0, y0, x1, y1, zMin, zMax, t0, t1, budgetMs);
   PoolScope scope(w_->Pool());
   const auto deadline = std::chrono::steady_clock::now() +
                         std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                            std::chrono::duration<double, std::milli>(std::max(0.0, budgetMs)));
   w_->BeginDeadline(&deadline);
   w_->WalkDyeBlocks(
      x0, y0, x1, y1, zMin, zMax, [&](DyeBlock& b) { MapPrep(b, t0, t1, false); },
      [&](const DyeBlock& b) { return MapNeeds(b, t0, t1); }, [](DyeBlock&) {});
   const bool complete = !w_->EndDeadline();
   stats_.prefetches++;
   return complete;
}

} // namespace isc::photophysics
