// SPDX-License-Identifier: BSD-3-Clause
// A PSF kernel stack seen through the confocal pinhole (PinholeKernel: each plane x the pass of the scanned spot and
// the pinhole disk, with a re-scan magnification) and such a kernel's pass over defocus (PinholePass).
// (Was in ScopeMovie.cpp; a file of image formation since 2026-12-10.)
#include "imaging/PinholeKernel.h"

#include "base/Timing.h"
#include "lightfield/ScanSpot.h"

namespace sim {

PsfKernelCache PinholeKernel(const PsfKernelCache& base, const std::shared_ptr<const BfpLight>& light, double aUm,
                             const ExcitationShares& shares, double pixelNm, double rescan)
{
   const ScanLight* sc = light ? light->Scan() : nullptr;
   if (!base.valid || !sc || !(aUm > 0) || base.Planes().empty())
      return base;
   // The lines' weights (the shares at the scan's lines; none: equal).
   std::vector<double> w(static_cast<size_t>(sc->LineCount()), 0.0);
   double tot = 0.0;
   for (int l = 0; l < sc->LineCount(); ++l)
      for (const ExcitationLine& s : shares)
         if (std::fabs(s.nm - sc->Spot(l).Nm()) < 0.5)
            w[static_cast<size_t>(l)] += s.share;
   for (double v : w)
      tot += v;
   for (double& v : w)
      v = tot > 0 ? v / tot : 1.0 / w.size();
   struct Entry
   {
      uint64_t serial = 0;
      double a = 0, pixelNm = 0;
      std::vector<double> w;
      std::shared_ptr<const BfpLight> light;
      PsfKernelCache kernel;
      double rescan = 1.0;
   };
   static std::mutex mu;
   static std::list<Entry> memo;
   {
      std::lock_guard<std::mutex> lk(mu);
      for (auto it = memo.begin(); it != memo.end(); ++it)
         if (it->serial == base.Serial() && it->a == aUm && it->pixelNm == pixelNm && it->w == w && it->light == light &&
             it->rescan == rescan)
         {
            memo.splice(memo.begin(), memo, it);
            return it->kernel;
         }
   }
   const auto tk = TimingClock::now();
   const int os = std::max(1, base.oversampling), S = base.sizeOversampled, hw = base.halfWidthOversampled;
   const double pitch = pixelNm / 1000.0 / os;   // um per oversampled sample
   const double dr = pitch / 2;
   const int nr = static_cast<int>(std::ceil(hw * std::sqrt(2.0) * pitch / dr)) + 3;
   PsfKernelPlanes d;
   d.planes = base.Planes();
   const int nz = static_cast<int>(d.planes.size());
   const double M = rescan;
   // The M = 1 pass of plane iz: P(r) on steps dr (the lines' shares).
   auto passOf = [&](int iz, std::vector<double>& P) {
      const double dz = std::fabs((iz - nz / 2) * base.zStepNm / 1000.0);
      std::vector<double> one;
      P.assign(static_cast<size_t>(nr), 0.0);
      for (int l = 0; l < sc->LineCount(); ++l)
      {
         if (!(w[static_cast<size_t>(l)] > 0))
            continue;
         sc->Spot(l).PinholePassProfile(aUm, dz, dr, nr, one);
         for (int i = 0; i < nr; ++i)
            P[static_cast<size_t>(i)] += w[static_cast<size_t>(l)] * one[static_cast<size_t>(i)];
      }
   };
   auto passAt = [&](const std::vector<double>& P, int x, int y) {
      const double r = std::hypot(x - hw, y - hw) * pitch / dr;
      const int i = std::min(nr - 2, static_cast<int>(r));
      const double t = std::min(1.0, r - i);
      return (1 - t) * P[static_cast<size_t>(i)] + t * P[static_cast<size_t>(i) + 1];
   };
   if (M != 1.0)
   {
      // Per plane (dz): the excitation spot's FWHM there, w (from its radial profile).
      // - w > 8 a: the M = 1 formula h_em P (the shifts p / M and (1 - 1/M) p are under a / w of the widths: the shape
      //   within ~2 %; the sum is the M = 1 one anyway).
      // - else the disk's quadrature, rings of points about s apart, s an eighth of the narrower of the two factors'
      //   widths in p (h_ex over p / M: M w; h_em over (1 - 1/M) p: ~1.2 w / |1 - 1/M|), between 0.1 a and a / 2, over
      //   the box of half side 3 w + a about the centre; the M = 1 formula outside it (both factors' tails far apart).
      // Each plane's sum is then set to the M = 1 one, which is exact for every M: int K du = int_{|p| < a} (h_ex *
      // h_em)(p) dp, the correlation at p / M + (1 - 1/M) p = p (the quadrature alone was 1-4 % high at this spacing).
      // Each point is two shifted copies with fixed sub-sample fractions: h_ex laid out on the box's grid (with a
      // margin of the largest shift) and the emission plane, each read bilinearly, then multiplied and added.
      constexpr double kPi = 3.14159265358979323846;
      const double c = 1.0 - 1.0 / M;
      const double drx = pitch / 2;
      const int mg = static_cast<int>(std::ceil(aUm / M / pitch)) + 2;
      const int nx = static_cast<int>(std::ceil((hw + mg) * std::sqrt(2.0) * pitch / drx)) + 3;
      struct Pt { double ex, ey, gx, gy, w; };   // h_ex's offset p / M (um), h_em's c p (grid samples), area (um^2)
      ParallelFor(static_cast<unsigned>(nz), [&](unsigned iz) {
         const double dz = std::fabs((static_cast<int>(iz) - nz / 2) * base.zStepNm / 1000.0);
         const std::vector<float>& src = base.Planes()[iz];
         std::vector<float>& out = d.planes[iz];
         std::vector<double> P;
         passOf(static_cast<int>(iz), P);
         std::vector<double> hx(static_cast<size_t>(nx), 0.0), one;
         for (int l = 0; l < sc->LineCount(); ++l)
         {
            if (!(w[static_cast<size_t>(l)] > 0))
               continue;
            sc->Spot(l).RadialProfile(dz, drx, nx, one);
            for (int i = 0; i < nx; ++i)
               hx[static_cast<size_t>(i)] += w[static_cast<size_t>(l)] * one[static_cast<size_t>(i)];
         }
         int ih = 1;
         while (ih < nx && hx[static_cast<size_t>(ih)] > 0.5 * hx[0])
            ++ih;
         const double wEx = 2.0 * ih * drx;
         // the M = 1 formula, the whole plane (the box overwrites its part)
         std::vector<double> acc(static_cast<size_t>(S) * S);
         for (int y = 0; y < S; ++y)
            for (int x = 0; x < S; ++x)
               acc[static_cast<size_t>(y) * S + x] = src[static_cast<size_t>(y) * S + x] * passAt(P, x, y);
         if (wEx <= 8.0 * aUm)
         {
            const double wEm = std::fabs(c) > 1e-9 ? 1.2 * wEx / std::fabs(c) : 1e9;
            const double sp = std::min(aUm / 2, std::max(0.1 * aUm, std::min(M * wEx, wEm) / 8));
            std::vector<Pt> pts;
            const int nRing = std::max(1, static_cast<int>(std::ceil(aUm / sp)));
            for (int i = 0; i < nRing; ++i)
            {
               const double r0 = aUm * i / nRing, r1 = aUm * (i + 1) / nRing, r = 0.5 * (r0 + r1);
               const int nPhi = std::max(3, static_cast<int>(std::ceil(2 * kPi * r / sp)));
               const double area = kPi * (r1 * r1 - r0 * r0) / nPhi;
               for (int k = 0; k < nPhi; ++k)
               {
                  const double ph = 2 * kPi * (k + 0.5 * (i % 2)) / nPhi, px = r * std::cos(ph), py = r * std::sin(ph);
                  pts.push_back({ px / M, py / M, c * px / pitch, c * py / pitch, area });
               }
            }
            // the box: samples b0 .. b1 - 1 on both axes; HX on the box + mg on each side
            const int B = std::min(hw, static_cast<int>(std::ceil((3.0 * wEx + aUm) / pitch)));
            const int b0 = hw - B, b1 = hw + B + 1, nb = b1 - b0, G = nb + 2 * mg;
            std::vector<double> HX(static_cast<size_t>(G) * G);
            for (int y = 0; y < G; ++y)
               for (int x = 0; x < G; ++x)
               {
                  const double rr = std::hypot(x - B - mg, y - B - mg) * pitch / drx;
                  const int i = std::min(nx - 2, static_cast<int>(rr));
                  const double t = std::min(1.0, rr - i);
                  HX[static_cast<size_t>(y) * G + x] = hx[static_cast<size_t>(i)] + t * (hx[static_cast<size_t>(i) + 1] - hx[static_cast<size_t>(i)]);
               }
            for (int y = b0; y < b1; ++y)
               std::fill(acc.begin() + static_cast<size_t>(y) * S + b0, acc.begin() + static_cast<size_t>(y) * S + b1, 0.0);
            for (const Pt& q : pts)
            {
               // h_ex at u - p / M: HX at (x - b0 + mg - ex / pitch); the emission at (x + gx).
               const double hxs = mg - q.ex / pitch, hys = mg - q.ey / pitch;
               const int hx0 = static_cast<int>(std::floor(hxs)), hy0 = static_cast<int>(std::floor(hys));
               const double hfx = hxs - hx0, hfy = hys - hy0;
               const int ex0 = static_cast<int>(std::floor(q.gx)), ey0 = static_cast<int>(std::floor(q.gy));
               const double efx = q.gx - ex0, efy = q.gy - ey0;
               // the emission's samples in range: 0 <= x + ex0 and x + ex0 + 1 < S
               const int xlo = std::max(b0, -ex0), xhi = std::min(b1, S - 1 - ex0);
               const int ylo = std::max(b0, -ey0), yhi = std::min(b1, S - 1 - ey0);
               for (int y = ylo; y < yhi; ++y)
               {
                  const double* h0 = &HX[static_cast<size_t>(y - b0 + hy0) * G + hx0];   // (column x - b0)
                  const double* h1 = h0 + G;
                  const float* e0 = &src[static_cast<size_t>(y + ey0) * S + ex0];
                  const float* e1 = e0 + S;
                  double* o = &acc[static_cast<size_t>(y) * S];
                  for (int x = xlo; x < xhi; ++x)
                  {
                     const int xb = x - b0;
                     const double hex = (1 - hfy) * ((1 - hfx) * h0[xb] + hfx * h0[xb + 1]) + hfy * ((1 - hfx) * h1[xb] + hfx * h1[xb + 1]);
                     const double em = (1 - efy) * ((1 - efx) * e0[x] + efx * e0[x + 1]) + efy * ((1 - efx) * e1[x] + efx * e1[x + 1]);
                     o[x] += q.w * hex * em;
                  }
               }
            }
         }
         // the plane's sum = the M = 1 pass's
         double want = 0.0, have = 0.0;
         for (int y = 0; y < S; ++y)
            for (int x = 0; x < S; ++x)
            {
               want += src[static_cast<size_t>(y) * S + x] * passAt(P, x, y);
               have += acc[static_cast<size_t>(y) * S + x];
            }
         const double k = have > 0 ? want / have : 0.0;
         for (size_t j2 = 0; j2 < acc.size(); ++j2)
            out[j2] = static_cast<float>(acc[j2] * k);
      });
   }
   else
   ParallelFor(static_cast<unsigned>(nz), [&](unsigned iz) {
      std::vector<double> P;
      passOf(static_cast<int>(iz), P);
      std::vector<float>& pl = d.planes[iz];
      for (int y = 0; y < S; ++y)
         for (int x = 0; x < S; ++x)
         {
            float& v = pl[static_cast<size_t>(y) * S + x];
            v = static_cast<float>(v * passAt(P, x, y));
         }
   });
   PsfKernelCache K = base;
   K.halo.reset();
   K.SetData(std::move(d));
   TimingLog("fl.pinhole-kernel", TimingSince(tk));
   std::lock_guard<std::mutex> lk(mu);
   memo.push_front({ base.Serial(), aUm, pixelNm, w, light, K, rescan });
   while (memo.size() > 6)
      memo.pop_back();
   return K;
}

} // namespace sim
