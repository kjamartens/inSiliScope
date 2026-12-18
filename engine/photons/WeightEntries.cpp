// SPDX-License-Identifier: BSD-3-Clause
// The weight entries of a population on a clock map and its survey (photons/WeightEntries.h).
#include "photons/WeightEntries.h"

#include "base/Parallel.h"
#include "base/Timing.h"
#include "lightfield/LightRecords.h"
#include "photons/PopulationClock.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <utility>

namespace sim {
namespace photons {

double MapLatticeUm(const ClockMapView& m, int st)
{
   const MapClock& mc = m.s[static_cast<size_t>(st)];
   double h = kLightTileUm;
   auto scan = [&](const MapField& f) {
      for (const MapTerm& t : f)
         if (t.grid >= 0)
            h = std::min(h, m.grids[static_cast<size_t>(t.grid)].h);
   };
   scan(mc.total);
   scan(mc.rate);
   scan(mc.bleachTotal);
   scan(mc.bleachRate);
   for (const MapField& f : mc.bound)
      scan(f);
   for (const MapStep& q : mc.steps)
      scan(q.field);
   return h;
}


EntryLattice LatticeOf(const ClockMapView& m, int structure, const DensityGridSpec& gr)
{
   const double T = MapLatticeUm(m, structure);
   auto X = [&](unsigned i) { return gr.x0Um + (i + 0.5) * gr.pitchUm; };
   auto Y = [&](unsigned jy) { return gr.y0Um + (jy + 0.5) * gr.pitchUm; };
   long tx0 = 0, ty0 = 0;
   size_t ntx = 0, nty = 0;
   if (gr.nx && gr.ny)
   {
      tx0 = static_cast<long>(std::floor(X(0) / T)) - 1;
      ty0 = static_cast<long>(std::floor(Y(0) / T)) - 1;
      ntx = static_cast<size_t>(static_cast<long>(std::floor(X(gr.nx - 1) / T)) - tx0 + 2);
      nty = static_cast<size_t>(static_cast<long>(std::floor(Y(gr.ny - 1) / T)) - ty0 + 2);
   }
   const std::vector<double> geom = { gr.x0Um, gr.y0Um, gr.pitchUm, static_cast<double>(gr.nx),
                                      static_cast<double>(gr.ny), T, static_cast<double>(tx0), static_cast<double>(ty0) };
   EntryLattice L;
   L.T = T;
   L.tx0 = tx0;
   L.ty0 = ty0;
   L.ntx = ntx;
   L.nty = nty;
   L.geom = geom;
   return L;
}

std::shared_ptr<const BleachWeightMap> CellMapOf(const EntryLattice& L, const DensityGridSpec& gr)
{
   const double T = L.T;
   const long tx0 = L.tx0, ty0 = L.ty0;
   const size_t ntx = L.ntx, nty = L.nty;
   auto X = [&](unsigned i) { return gr.x0Um + (i + 0.5) * gr.pitchUm; };
   auto Y = [&](unsigned jy) { return gr.y0Um + (jy + 0.5) * gr.pitchUm; };
   // A cell's tile (the one it lies in) and its stencil: the nodes below and left of it.
   std::vector<uint32_t> txOf(gr.nx), tyOf(gr.ny), sxOf(gr.nx), syOf(gr.ny);
   std::vector<float> fxOf(gr.nx), fyOf(gr.ny);
   auto axis = [&](double v, long t0, uint32_t& tile, uint32_t& lo, float& f) {
      tile = static_cast<uint32_t>(static_cast<long>(std::floor(v / T)) - t0);
      const double u = v / T - 0.5 - static_cast<double>(t0);
      const double fl = std::floor(u);
      lo = static_cast<uint32_t>(static_cast<long>(fl));
      f = static_cast<float>(u - fl);
   };
   for (unsigned i = 0; i < gr.nx; ++i)
      axis(X(i), tx0, txOf[i], sxOf[i], fxOf[i]);
   for (unsigned jy = 0; jy < gr.ny; ++jy)
      axis(Y(jy), ty0, tyOf[jy], syOf[jy], fyOf[jy]);
   auto wm = std::make_shared<BleachWeightMap>();
   const size_t nc = static_cast<size_t>(gr.nx) * gr.ny;
   wm->count = ntx * nty;
   wm->nx = ntx;
   wm->tile.resize(nc);
   wm->corner.resize(nc);
   wm->fx.resize(nc);
   wm->fy.resize(nc);
   for (unsigned jy = 0; jy < gr.ny; ++jy)
      for (unsigned i = 0; i < gr.nx; ++i)
      {
         const size_t c = static_cast<size_t>(gr.nx) * jy + i;
         wm->tile[c] = static_cast<uint32_t>(tyOf[jy] * ntx + txOf[i]);
         const bool in = sxOf[i] + 1 < ntx && syOf[jy] + 1 < nty;
         wm->corner[c] = in ? static_cast<uint32_t>(syOf[jy] * ntx + sxOf[i]) : BleachWeightMap::kNone;
         wm->fx[c] = fxOf[i];
         wm->fy[c] = fyOf[jy];
      }
   return wm;
}

EntryWindow EntryKey(const ClockMapView& m, const EntryLattice& L, const DensityGridSpec& gr, int structure, int state,
                     const PopulationKinetics& kin, double t0Sec, double spanSec, double expSec)
{
   const size_t ntx = L.ntx, nty = L.nty;
   const std::vector<double>& geom = L.geom;
   const int st = structure;
   const double dz = gr.zPlaneUm;
   const bool zDep = MapZDependent(m, st) && dz > 0 && ntx && nty;
   // The bands hold for [Tq, Tq + 2 span], Tq the movie's start on a grid of the span (a host's next movies share them
   // while their start is below Tq + span).
   const double Tq = zDep && spanSec > 0 ? std::floor(t0Sec / spanSec) * spanSec : 0.0;
   std::vector<double> key = geom;
   key.insert(key.end(), { static_cast<double>(m.serial), gr.zMinUm, gr.zMaxUm, gr.zPlaneUm, static_cast<double>(st),
                           static_cast<double>(state), Tq, zDep ? spanSec : 0.0, zDep ? expSec : 0.0 });
   key.insert(key.end(), kin.lam.begin(), kin.lam.end());
   EntryWindow w;
   w.zDep = zDep;
   w.tqSec = Tq;
   w.key.swap(key);
   return w;
}

std::shared_ptr<MapEntries> MakeMapEntries(const ClockMapView& m, const EntryLattice& L, const DensityGridSpec& gr,
                                           int structure, int state, const PopulationKinetics& kin,
                                           const EntryWindow& w, double spanSec, double expSec)
{
   const double T = L.T;
   const long tx0 = L.tx0, ty0 = L.ty0;
   const size_t ntx = L.ntx, nty = L.nty;
   const int st = structure;
   const bool blink = state == ISC_STATE_BLINK;
   const double dz = gr.zPlaneUm;
   const bool zDep = w.zDep;
   const double Tq = w.tqSec;
   const auto t0 = TimingClock::now();
   auto E = std::make_shared<MapEntries>();
   E->zDep = zDep;
   E->tqSec = Tq;
   E->ntx = ntx;
   E->nty = nty;
   const MapClock& mc = m.s[static_cast<size_t>(st)];
   E->nBounds = mc.mode == ISC_CLOCK_DOSE ? mc.bound.size() : 0;
   auto tileX = [&](size_t tx) { return (static_cast<double>(tx0 + static_cast<long>(tx)) + 0.5) * T; };
   auto tileY = [&](size_t ty) { return (static_cast<double>(ty0 + static_cast<long>(ty)) + 0.5) * T; };
   // The bands: the grid's dye planes (centres (k + 1/2) dz, within the map's heights), merged.
   std::vector<double> bandZ;
   if (zDep)
   {
      const long k0 = static_cast<long>(std::floor(std::max(gr.zMinUm, -2.0) / dz));
      const long k1 = static_cast<long>(std::floor(std::min(gr.zMaxUm, 20.0) / dz));
      std::vector<std::pair<double, double>> pts;
      const size_t step = std::max<size_t>(1, static_cast<size_t>(std::lround(kMapRasterUm / T)));
      for (size_t ty = 0; ty < nty; ty += step)
         for (size_t tx = 0; tx < ntx; tx += step)
            pts.push_back({ tileX(tx), tileY(ty) });
      const size_t np = pts.size(), nk = k1 >= k0 ? static_cast<size_t>(k1 - k0 + 1) : 0;
      constexpr size_t kTimes = 3;
      const double Ts[kTimes] = { Tq, Tq + spanSec, Tq + 2 * spanSec };
      std::vector<double> V(nk * np * kTimes);
      ParallelFor(static_cast<unsigned>(nk), [&](unsigned kk) {
         std::vector<double> bd(mc.bound.size());
         std::vector<BlinkKineticsSegment> segs;
         const double z = (static_cast<double>(k0 + static_cast<long>(kk)) + 0.5) * dz;
         const MapClock atZ = m.SliceAt(st, z);   // (the terms that count at this height)
         for (size_t i = 0; i < np; ++i)
         {
            double A = 0, B = 0;
            ClockPairAt(m, atZ, blink, pts[i].first, pts[i].second, z, A, B, bd.data());
            for (size_t t = 0; t < kTimes; ++t)
            {
               double v = 0;
               if (blink)
               {
                  double tc = 0, r = 0;
                  BlinkClockAt(mc, A, B, bd.data(), Ts[t], tc, r, segs);
                  v = BlinkPhotons(kin.mode, kin.rate, segs, tc, r, expSec);
               }
               else
                  v = PopulationPhotons(mc, kin.lam, kin.rate, A, B, bd.data(), Ts[t], expSec);
               V[(kk * np + i) * kTimes + t] = v;
            }
         }
      });
      double vMax = 0.0;
      for (double v : V)
         vMax = std::max(vMax, std::fabs(v));
      for (double tol = kMapBandTol; nk; tol *= 2)
      {
         std::vector<size_t> starts(1, 0);
         size_t s0 = 0;
         for (size_t k = 1; k < nk; ++k)
         {
            bool fits = true;
            for (size_t i = 0; i < np * kTimes && fits; ++i)
               fits = std::fabs(V[k * np * kTimes + i] - V[s0 * np * kTimes + i]) <= tol * vMax;
            if (!fits)
            {
               starts.push_back(k);
               s0 = k;
            }
         }
         if (starts.size() > kMapBands)
            continue;
         for (size_t j = 0; j < starts.size(); ++j)
         {
            const size_t ks = starts[j], ke = j + 1 < starts.size() ? starts[j + 1] - 1 : nk - 1;
            if (j > 0)
               E->edges.push_back(static_cast<double>(k0 + static_cast<long>(ks)) * dz);
            bandZ.push_back((static_cast<double>(k0 + static_cast<long>((ks + ke) / 2)) + 0.5) * dz);
         }
         break;
      }
   }
   if (bandZ.empty())
      bandZ.push_back(0.0);   // (any height: the same everywhere)
   E->nb = bandZ.size();
   const size_t nt = ntx * nty, n = nt * E->nb;
   E->a.resize(n);
   E->b.resize(n);
   E->bounds.resize(n * E->nBounds);
   ParallelFor(static_cast<unsigned>(E->nb * nty), [&](unsigned row) {
      const size_t band = row / nty, ty = row % nty;
      std::vector<double> bd(mc.bound.size());
      const MapClock atZ = m.SliceAt(st, bandZ[band]);
      if (atZ.mode == ISC_CLOCK_DOSE)
      {
         // A DOSE clock's pair and bounds are fields read at the row's places: a row at a time (EvalRow: ClockPairAt's
         // numbers).
         thread_local std::vector<double> xs, row;
         xs.resize(ntx);
         row.resize(ntx);
         for (size_t tx = 0; tx < ntx; ++tx)
            xs[tx] = tileX(tx);
         const size_t i0 = band * nt + ty * ntx;
         const double y = tileY(ty), z = bandZ[band];
         m.EvalRow(atZ.total, xs.data(), ntx, y, z, atZ.totalC, E->a.data() + i0);
         m.EvalRow(atZ.rate, xs.data(), ntx, y, z, atZ.rateC, E->b.data() + i0);
         for (size_t e = 0; e < E->nBounds; ++e)
         {
            m.EvalRow(atZ.bound[e], xs.data(), ntx, y, z, 0.0, row.data());
            for (size_t tx = 0; tx < ntx; ++tx)
               E->bounds[(i0 + tx) * E->nBounds + e] = row[tx];
         }
         return;
      }
      for (size_t tx = 0; tx < ntx; ++tx)
      {
         const size_t i = band * nt + ty * ntx + tx;
         ClockPairAt(m, atZ, blink, tileX(tx), tileY(ty), bandZ[band], E->a[i], E->b[i], bd.data());
         std::copy(bd.begin(), bd.begin() + static_cast<long>(E->nBounds), E->bounds.begin() + static_cast<long>(i * E->nBounds));
      }
   });
   // A rate population's decay per entry: one number, or the rates (the scene's basis by rate).
   if (!blink && n)
   {
      auto r = std::make_shared<std::vector<float>>(n);
      const double h0 = PopulationDecay(mc, kin.lam, E->b[0]);
      std::atomic<bool> differs{ false };
      constexpr size_t kRun = 1 << 14;
      ParallelFor(static_cast<unsigned>((n + kRun - 1) / kRun), [&](unsigned c) {
         bool d = false;
         const size_t i1 = std::min(n, (static_cast<size_t>(c) + 1) * kRun);
         for (size_t i = static_cast<size_t>(c) * kRun; i < i1; ++i)
         {
            const double h = PopulationDecay(mc, kin.lam, E->b[i]);
            (*r)[i] = static_cast<float>(h);
            d = d || h != h0;
         }
         if (d)
            differs.store(true, std::memory_order_relaxed);
      });
      const bool equal = !differs.load();
      E->decay0 = h0;
      if (!equal)
         E->rates = r;
   }
   char b[96];
   std::snprintf(b, sizeof b, "%zu entries, %zu bands, map %llu", n, E->nb, static_cast<unsigned long long>(m.serial));
   TimingLog("fl.mean-field-entries", TimingSince(t0), b);
   return E;
}

void MakeSurveyPoints(SurveyPoints& sp, const ClockMapView& mp, int st, double x0Um, double y0Um, double x1Um,
                      double y1Um, double originXUm, double originYUm, double zRefUm, const std::vector<double>& zs,
                      const lightfield::LightField* light, const ExcitationShares& shares)
{
   const MapClock& mc = mp.s[static_cast<size_t>(st)];
   const size_t nb = mc.mode == ISC_CLOCK_DOSE ? mc.bound.size() : 0;
   // The places in raster order, each one's light and clock pair on all cores (2026-11-29: ~10 ms of a live
   // focus step at 128 px, one by one), then kept in that order: the same points and sums.
   std::vector<double> xs, ys;
   for (double y = y0Um + kSurveyStepUm / 2; y < y1Um; y += kSurveyStepUm)
      for (double x = x0Um + kSurveyStepUm / 2; x < x1Um; x += kSurveyStepUm)
      {
         xs.push_back(x);
         ys.push_back(y);
      }
   const size_t nz = zs.size(), np = xs.size() * nz, nbAll = mc.bound.size();
   std::vector<char> keep(np, 0);
   std::vector<double> pa(np), pb(np), pbd(np * nb);
   constexpr size_t kRun = 256;
   ParallelFor(static_cast<unsigned>((np + kRun - 1) / kRun), [&](unsigned c) {
      std::vector<double> bd(nbAll);
      const size_t i1 = std::min(np, (static_cast<size_t>(c) + 1) * kRun);
      for (size_t i = static_cast<size_t>(c) * kRun; i < i1; ++i)
      {
         const double x = xs[i / nz], y = ys[i / nz], z = zs[i % nz];
         if (light && !(light->At(shares, x - originXUm, y - originYUm, (z - zRefUm) * 1000.0) > 0))
            continue;
         double a = 0, b = 0;
         ClockPairAt(mp, st, false, x, y, z, a, b, bd.data());
         if (mc.mode == ISC_CLOCK_DOSE && !(b > 0))
            continue;
         keep[i] = 1;
         pa[i] = a;
         pb[i] = b;
         std::copy(bd.begin(), bd.begin() + static_cast<long>(nb), pbd.begin() + static_cast<long>(i * nb));
      }
   });
   sp.n = static_cast<long>(np);
   for (size_t i = 0; i < np; ++i)
      if (keep[i])
      {
         sp.a.push_back(pa[i]);
         sp.b.push_back(pb[i]);
         sp.bounds.insert(sp.bounds.end(), pbd.begin() + static_cast<long>(i * nb), pbd.begin() + static_cast<long>((i + 1) * nb));
      }
}

void SurveySurvival(const SurveyPoints& sp, const MapClock& mc, const std::vector<double>& lam, double t0Sec, long nZ,
                    Survival& out)
{
   const size_t nb = mc.mode == ISC_CLOCK_DOSE ? mc.bound.size() : 0;
   double sumS = 0, sumSH = 0;
   const size_t lit = sp.a.size();
   {
      // (Each place's survival on all cores, summed in order.)
      std::vector<double> sv(lit), sh(lit);
      constexpr size_t kRun = 1024;
      ParallelFor(static_cast<unsigned>((lit + kRun - 1) / kRun), [&](unsigned c) {
         const size_t i1 = std::min(lit, (static_cast<size_t>(c) + 1) * kRun);
         for (size_t i = static_cast<size_t>(c) * kRun; i < i1; ++i)
         {
            double Sv = 0, h = 0;
            PopulationAt(mc, lam, sp.a[i], sp.b[i], nb ? &sp.bounds[i * nb] : nullptr, t0Sec, Sv, h);
            sv[i] = Sv;
            sh[i] = Sv * h;
         }
      });
      for (size_t i = 0; i < lit; ++i)
      {
         sumS += sv[i];
         sumSH += sh[i];
      }
   }
   out.surveyed = true;
   out.nZLit = sp.n ? static_cast<long>(std::llround(static_cast<double>(nZ) * static_cast<double>(lit) /
                                                   static_cast<double>(sp.n)))
                  : 0;
   out.meanSurvival = lit ? sumS / static_cast<double>(lit) : 0.0;
   out.surveyRate = sumS > 0 ? sumSH / sumS : 0.0;
}

} // namespace photons
} // namespace sim
