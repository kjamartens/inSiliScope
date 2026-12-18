// SPDX-License-Identifier: BSD-3-Clause
// A dye index: every dye of a rect of the world (height, x, y by structure, in 1 um bins sorted by height), so the
// dye counts of any rect and height range inside it are exact without another walk of the world; made ahead on a
// thread and a world of its own for a live host (DyeIndexPrefetch). The viewer (WASM) keeps sorted height columns
// instead (SortHeights).
// (Was in scope/Movie.cpp; a file of the sample library since 2026-12-10.)
#include "sample/DyeIndex.h"

#include "base/Parallel.h"

#include <cstdio>
#include <limits>

namespace sim {

#if !defined(__EMSCRIPTEN__)
bool BuildDyeIndex(SampleSource& source, long bx0, long by0, long nbx, long nby, bool parallel,
                   const std::atomic<bool>* cancel, DyeIndex& ix, const char* phase)
{
   constexpr long kStripBins = 4;
   const double inf = std::numeric_limits<double>::infinity();
   const auto t0 = TimingClock::now();
   ix = DyeIndex();
   ix.bx0 = bx0;
   ix.by0 = by0;
   ix.nbx = nbx;
   ix.nby = nby;
   ix.rect[0] = static_cast<double>(bx0);
   ix.rect[1] = static_cast<double>(by0);
   ix.rect[2] = static_cast<double>(bx0 + nbx);
   ix.rect[3] = static_cast<double>(by0 + nby);
   std::vector<double> rows;
   std::vector<uint32_t> key, at, runHist;
   std::vector<size_t> base;   // per structure: its first slot in this strip, less at[] of its first bin
   size_t dyes = 0;
   double sitesSec = 0;
   for (long c0 = 0; c0 < nbx; c0 += kStripBins)
   {
      if (cancel && cancel->load())
         return false;
      const long c1 = std::min(nbx, c0 + kStripBins);
      const auto tS = TimingClock::now();
      if (!source.Sites(static_cast<double>(bx0 + c0), ix.rect[1], static_cast<double>(bx0 + c1), ix.rect[3], -inf, inf,
                        rows))
         return false;
      sitesSec += TimingSince(tS);
      const size_t n = rows.size() / ISC_SITE_STRIDE, nb = static_cast<size_t>((c1 - c0) * nby);
      size_t nst = ix.s.size();
      for (size_t i = 0; i < n; ++i)
         nst = std::max(nst, static_cast<size_t>(rows[i * ISC_SITE_STRIDE + 4]) + 1);
      // A structure first seen in this strip: the bins before are empty.
      while (ix.s.size() < nst)
      {
         ix.s.emplace_back();
         ix.s.back().start.assign(static_cast<size_t>(c0 * nby) + 1, 0);
      }
      // By (structure, bin) (counting sort), then each bin by height. In runs of rows (2026-11-29, on all cores when
      // parallel): each run counts its keys, a run's rows go after the earlier runs' of the same key -- the slots
      // the one loop over the rows gave.
      key.resize(n);
      at.assign(nst * nb + 1, 0);
      constexpr size_t kRun = 1 << 16;
      const size_t nRuns = (n + kRun - 1) / kRun, nk = nst * nb;
      runHist.assign(nRuns * nk, 0);
      std::atomic<bool> bad{ false };
      auto countRun = [&](size_t c) {
         uint32_t* h = runHist.data() + c * nk;
         const size_t e = std::min(n, (c + 1) * kRun);
         for (size_t i = c * kRun; i < e; ++i)
         {
            const double* r = &rows[i * ISC_SITE_STRIDE];
            const long bx = static_cast<long>(std::floor(r[0])) - bx0 - c0;
            const long by = static_cast<long>(std::floor(r[1])) - by0;
            if (bx < 0 || bx >= c1 - c0 || by < 0 || by >= nby)
            {
               bad.store(true);   // (the core's filter says it cannot be)
               return;
            }
            key[i] = static_cast<uint32_t>(static_cast<size_t>(r[4]) * nb + static_cast<size_t>(bx * nby + by));
            h[key[i]]++;
         }
      };
      if (parallel)
         ParallelFor(static_cast<unsigned>(nRuns), [&](unsigned c) { countRun(c); });
      else
         for (size_t c = 0; c < nRuns; ++c)
            countRun(c);
      if (bad.load())
         return false;
      // (a run's histogram becomes its keys' first slots, relative to the key's first)
      for (size_t k = 0; k < nk; ++k)
      {
         uint32_t sum = 0;
         for (size_t c = 0; c < nRuns; ++c)
         {
            const uint32_t v = runHist[c * nk + k];
            runHist[c * nk + k] = sum;
            sum += v;
         }
         at[k + 1] = sum;
      }
      for (size_t k = 0; k < nk; ++k)
         at[k + 1] += at[k];
      base.resize(nst);
      for (size_t st = 0; st < nst; ++st)
      {
         DyeIndex::Dyes& d = ix.s[st];
         base[st] = d.v.size();   // + at[k] - at[st nb] = bin k's first slot
         d.v.resize(d.v.size() + (at[(st + 1) * nb] - at[st * nb]));
      }
      auto placeRun = [&](size_t c) {
         uint32_t* h = runHist.data() + c * nk;
         const size_t e = std::min(n, (c + 1) * kRun);
         for (size_t i = c * kRun; i < e; ++i)
         {
            const double* r = &rows[i * ISC_SITE_STRIDE];
            const size_t st = key[i] / nb;
            ix.s[st].v[base[st] + at[key[i]] + h[key[i]]++ - at[st * nb]] = { r[2], r[0], r[1] };
         }
      };
      if (parallel)
         ParallelFor(static_cast<unsigned>(nRuns), [&](unsigned c) { placeRun(c); });
      else
         for (size_t c = 0; c < nRuns; ++c)
            placeRun(c);
      auto sortBins = [&](size_t k0, size_t k1) {
         for (size_t k = k0; k < k1; ++k)
         {
            const size_t st = k / nb, f = at[st * nb];
            DyeIndex::Dye* p = ix.s[st].v.data() + base[st];
            std::sort(p + (at[k] - f), p + (at[k + 1] - f), [](const DyeIndex::Dye& a, const DyeIndex::Dye& b) { return a.z < b.z; });
         }
      };
      if (parallel)
         ParallelFor(static_cast<unsigned>((nst * nb + 63) / 64),
                     [&](unsigned j) { sortBins(64 * size_t(j), std::min(nst * nb, 64 * (size_t(j) + 1))); });
      else
         sortBins(0, nst * nb);
      for (size_t st = 0; st < nst; ++st)
         for (size_t b = 0; b < nb; ++b)
            ix.s[st].start.push_back(static_cast<uint32_t>(base[st] + at[st * nb + b + 1] - at[st * nb]));
      dyes += n;
   }
   char b[96];
   std::snprintf(b, sizeof b, "%zu dyes, sites %.3f s", dyes, sitesSec);
   TimingLog(phase, TimingSince(t0), b);
   return true;
}
#else
void SortHeights(std::vector<double>& v)
{
   if (v.size() < (1u << 16))
   {
      std::sort(v.begin(), v.end());
      return;
   }
   const auto mm = std::minmax_element(v.begin(), v.end());
   const double lo = *mm.first, hi = *mm.second;
   if (!(hi > lo))
      return;
   const size_t B = std::min<size_t>(v.size() / 256, size_t(1) << 16);
   const double scale = static_cast<double>(B) / (hi - lo);
   auto bucket = [&](double z) { return std::min(B - 1, static_cast<size_t>((z - lo) * scale)); };
   std::vector<size_t> start(B + 1, 0);
   for (double z : v)
      start[bucket(z) + 1]++;
   for (size_t b = 0; b < B; ++b)
      start[b + 1] += start[b];
   std::vector<size_t> pos(start.begin(), start.end() - 1);
   std::vector<double> out(v.size());
   for (double z : v)
      out[pos[bucket(z)]++] = z;
   const unsigned chunks = 64;
   ParallelFor(chunks, [&](unsigned k) {
      for (size_t b = B * k / chunks; b < B * (k + 1) / chunks; ++b)
         std::sort(out.begin() + static_cast<std::ptrdiff_t>(start[b]), out.begin() + static_cast<std::ptrdiff_t>(start[b + 1]));
   });
   v.swap(out);
}
#endif

} // namespace sim
