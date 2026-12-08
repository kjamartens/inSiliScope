// A world with its dyes' kinetics, as the white-box checks and benches use them: structure's World plus photophysics'
// Kinetics behind the calls World had before the two were split (2026-12-08). The engine's own pairing is the C ABI's
// handle (engine/world_abi/capi.cpp).
#pragma once

#include "photophysics/kinetics.h"
#include "structure/world.h"

#include <string>
#include <utility>
#include <vector>

namespace isc::photophysics {

struct KineticWorldStats : structure::WorldStats, KineticsStats {};

class KineticWorld : public structure::World {
   using World = structure::World;
   using WorldStats = structure::WorldStats;

public:
   KineticWorld(uint32_t seed, const structure::Params& p, size_t assetCacheCells = 48, size_t dyeCacheDyes = 2000000)
      : World(seed, p, assetCacheCells, dyeCacheDyes), k_(this)
   {
   }
   KineticWorld(KineticWorld&& o) : World(std::move(o)), k_(std::move(o.k_)) { k_.Rebind(this); }
   KineticWorld& operator=(KineticWorld&& o)
   {
      World::operator=(std::move(o));
      k_ = std::move(o.k_);
      k_.Rebind(this);
      return *this;
   }

   bool SetLabel(int structure, const Label& l) { return k_.SetLabel(structure, l); }
   Label GetLabel(int structure) const { return k_.GetLabel(structure); }
   bool SetKineticsHistory(const std::vector<double>& tStart, const std::vector<KineticRates>& kin)
   {
      return k_.SetKineticsHistory(tStart, kin);
   }
   const KineticsHistory* HistoryOf(int s) const { return k_.HistoryOf(s); }
   bool SetClockMap(ClockMap m, std::string* err = nullptr) { return k_.SetClockMap(std::move(m), err); }
   void ClearClockMap() { k_.ClearClockMap(); }
   const ClockMap* GetClockMap() const { return k_.GetClockMap(); }
   void EventsInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                       std::vector<WorldEvent>& out)
   {
      k_.EventsInWindow(x0, y0, x1, y1, zMin, zMax, t0, t1, out);
   }
   void ContinuousInWindow(double x0, double y0, double x1, double y1, double zMin, double zMax, double tMin,
                           std::vector<WorldEvent>& out)
   {
      k_.ContinuousInWindow(x0, y0, x1, y1, zMin, zMax, tMin, out);
   }
   bool Prefetch(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                 double budgetMs)
   {
      return k_.Prefetch(x0, y0, x1, y1, zMin, zMax, t0, t1, budgetMs);
   }
   void EventsInMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                    std::vector<WorldEvent>& out)
   {
      k_.EventsInMap(x0, y0, x1, y1, zMin, zMax, t0, t1, out);
   }
   void ContinuousInMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double tMin,
                        std::vector<MapWindow>& out, uint32_t structMask = ~0u)
   {
      k_.ContinuousInMap(x0, y0, x1, y1, zMin, zMax, tMin, out, structMask);
   }
   bool PrefetchMap(double x0, double y0, double x1, double y1, double zMin, double zMax, double t0, double t1,
                    double budgetMs)
   {
      return k_.PrefetchMap(x0, y0, x1, y1, zMin, zMax, t0, t1, budgetMs);
   }
   // The world's counts and the kinetics' in one.
   KineticWorldStats Stats() const
   {
      KineticWorldStats s;
      static_cast<WorldStats&>(s) = World::Stats();
      static_cast<KineticsStats&>(s) = k_.Stats();
      return s;
   }

private:
   Kinetics k_;
};

} // namespace isc::photophysics
