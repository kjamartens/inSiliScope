// Copyright (c) 2026 insiliscope contributors
// SPDX-License-Identifier: BSD-3-Clause
// ctest photon_arrivals: the ground truth's single photon arrivals (engine/outputs/PhotonArrivals.h, spec/ALGORITHM.md
// "Photon arrivals").
//   - a dye's train: the cycle's rate p k / (1 + k tau) at low and at saturating power, fewer short gaps than a
//     Poisson source's (antibunching), a Poisson source with the cycle off;
//   - light with no emitter: Poisson per pixel, inside its pixel and frame, the same from any split of the rows;
//   - wavelengths from a detected spectrum; the options text;
//   - movies: the frames bit for bit with and without the list; every photon inside the movie and on the sensor,
//     in time order; the dyes' and beads' photons = the localizations' expected photons on the camera (within
//     counting noise); a second run and a movie in strips give the same file; WideField dyes; the slide; the limit;
//   - the files: .npy's header and rows, .npz's entries, .csv's rows.
//
//   photon_arrivals_check          exit code 0 = all checks passed
#include "outputs/GroundTruth.h"
#include "outputs/PhotonArrivals.h"
#include "scope/Movie.h"
#include "catalog/Spectra.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unordered_map>
#include <array>
#include <cstdint>
#include <map>
#include <vector>

using namespace sim;

namespace {

int g_failures = 0;

void Check(bool ok, const std::string& what)
{
   std::printf("%s  %s\n", ok ? "ok  " : "FAIL", what.c_str());
   if (!ok)
      g_failures++;
}

struct Row
{
   double t;
   unsigned x, y;
   float xs, ys;
   unsigned source, id;
   float nm;
};

// The photons file of a ground truth (its parts joined), and an .npy with every column read back.
std::string PhotonFile(const GroundTruth& gt, std::string* name = nullptr)
{
   std::string bytes;
   gt.Files([&](const std::string& n, std::string&& b) {
      if (n.compare(0, 8, "photons.") == 0 || n.compare(0, 12, "photon_bins.") == 0)
      {
         bytes += b;
         if (name)
            *name = n;
      }
   }, gt.minCorePhotons, 0, 0);
   return bytes;
}
bool ReadNpy(const std::string& b, std::vector<Row>& rows, std::string& header)
{
   rows.clear();
   if (b.size() < 10 || std::memcmp(b.data(), "\x93NUMPY\x01\x00", 8) != 0)
      return false;
   const size_t hl = static_cast<unsigned char>(b[8]) | (static_cast<unsigned char>(b[9]) << 8);
   if ((10 + hl) % 64 != 0 || b.size() < 10 + hl)
      return false;
   header = b.substr(10, hl);
   const size_t rowBytes = 8 + 2 + 2 + 4 + 4 + 1 + 4 + 4;
   if ((b.size() - 10 - hl) % rowBytes)
      return false;
   const size_t n = (b.size() - 10 - hl) / rowBytes;
   if (header.find("(" + std::to_string(n) + ",)") == std::string::npos)
      return false;
   const char* p = b.data() + 10 + hl;
   for (size_t i = 0; i < n; ++i, p += rowBytes)
   {
      Row r;
      uint16_t x, y;
      uint8_t s;
      uint32_t id;
      std::memcpy(&r.t, p, 8);
      std::memcpy(&x, p + 8, 2);
      std::memcpy(&y, p + 10, 2);
      std::memcpy(&r.xs, p + 12, 4);
      std::memcpy(&r.ys, p + 16, 4);
      std::memcpy(&s, p + 20, 1);
      std::memcpy(&id, p + 21, 4);
      std::memcpy(&r.nm, p + 25, 4);
      r.x = x;
      r.y = y;
      r.source = s;
      r.id = id;
      rows.push_back(r);
   }
   return true;
}

void AllColumns(GroundTruth& gt, const char* more = "")
{
   std::string err;
   ParsePhotonOptions(std::string("on=1 subpixel=1 columns=source,id,wavelength sources=dyes,beads,background,dark ") + more,
                      gt.photons.opt, err);
}

bool Movie(const std::string& text, GroundTruth* gt, std::vector<uint16_t>& frames, std::string& err, unsigned stripRows = 0)
{
   ScopeSpec spec;
   if (!ParseScopeSpec(text, spec, err))
      return false;
   frames.clear();
   GroundTruthScope scope(gt);
   ScopeMovieInfo info;
   if (!stripRows)
      return RenderScopeMovie(spec, [&](long, const std::vector<uint16_t>& adu) {
         frames.insert(frames.end(), adu.begin(), adu.end());
         return true;
      }, info, err);
   return RenderScopeMovieStrips(spec, stripRows, [&](long, unsigned, unsigned, const uint16_t*) { return true; }, info, err);
}

// |n - mean| within s sigma of a Poisson count (and a relative slack).
bool Near(double n, double mean, double s = 6, double rel = 0)
{
   return std::fabs(n - mean) <= s * std::sqrt(std::max(mean, 1.0)) + rel * mean;
}

// A minimal zlib inflater (stored, fixed and dynamic Huffman blocks; RFC 1950/1951): reads the deflated stacks and
// checks vox::Deflate. Throws on a malformed stream.
struct InBits
{
   const unsigned char* p;
   size_t n, i = 0;
   uint32_t acc = 0;
   int k = 0;
   int Get(int bits)
   {
      while (k < bits)
      {
         if (i >= n)
            throw 1;
         acc |= static_cast<uint32_t>(p[i++]) << k;
         k += 8;
      }
      const int v = static_cast<int>(acc & ((1u << bits) - 1));
      acc = bits == 32 ? 0 : acc >> bits;
      k -= bits;
      return v;
   }
};
struct Huff
{
   int count[16] = {};
   std::vector<int> sym;
   void Build(const int* len, int n)
   {
      std::fill(count, count + 16, 0);
      for (int i = 0; i < n; ++i)
         count[len[i]]++;
      int offs[16] = {};
      for (int l = 1; l < 15; ++l)
         offs[l + 1] = offs[l] + count[l];
      sym.assign(static_cast<size_t>(n), 0);
      for (int i = 0; i < n; ++i)
         if (len[i])
            sym[static_cast<size_t>(offs[len[i]]++)] = i;
   }
   int Decode(InBits& b) const
   {
      int code = 0, first = 0, index = 0;
      for (int l = 1; l < 16; ++l)
      {
         code |= b.Get(1);
         const int c = count[l];
         if (code - c < first)
            return sym[static_cast<size_t>(index + (code - first))];
         index += c;
         first = (first + c) << 1;
         code <<= 1;
      }
      throw 2;
   }
};
bool Inflate(const unsigned char* p, size_t n, std::string& out)
{
   static const int lbase[29] = { 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99,
                                  115, 131, 163, 195, 227, 258 };
   static const int lext[29] = { 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0 };
   static const int dbase[30] = { 1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025,
                                  1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577 };
   static const int dext[30] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12,
                                 13, 13 };
   try
   {
      if (n < 6 || (p[0] & 15) != 8 || ((p[0] << 8) | p[1]) % 31)
         return false;
      InBits b{ p + 2, n - 6 };
      int last;
      do
      {
         last = b.Get(1);
         const int type = b.Get(2);
         if (type == 0)
         {
            b.acc = 0;
            b.k = 0;
            if (b.i + 4 > b.n)
               return false;
            const size_t len = b.p[b.i] | (b.p[b.i + 1] << 8);
            b.i += 4;
            if (b.i + len > b.n)
               return false;
            out.append(reinterpret_cast<const char*>(b.p + b.i), len);
            b.i += len;
            continue;
         }
         if (type == 3)
            return false;
         Huff lit, dist;
         int len[320];
         int nlen = 288, ndist = 30;
         if (type == 1)
         {
            for (int i = 0; i < 288; ++i)
               len[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8;
            for (int i = 0; i < 30; ++i)
               len[288 + i] = 5;
         }
         else
         {
            nlen = b.Get(5) + 257;
            ndist = b.Get(5) + 1;
            const int ncode = b.Get(4) + 4;
            static const int order[19] = { 16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15 };
            int cl[19] = {};
            for (int i = 0; i < ncode; ++i)
               cl[order[i]] = b.Get(3);
            Huff lc;
            lc.Build(cl, 19);
            int at = 0;
            while (at < nlen + ndist)
            {
               const int sy = lc.Decode(b);
               if (sy < 16)
                  len[at++] = sy;
               else
               {
                  int v = 0, r;
                  if (sy == 16)
                  {
                     if (!at)
                        return false;
                     v = len[at - 1];
                     r = 3 + b.Get(2);
                  }
                  else if (sy == 17)
                     r = 3 + b.Get(3);
                  else
                     r = 11 + b.Get(7);
                  if (at + r > nlen + ndist)
                     return false;
                  while (r--)
                     len[at++] = v;
               }
            }
            std::memmove(len + 288, len + nlen, sizeof(int) * static_cast<size_t>(ndist));
         }
         lit.Build(len, nlen);
         dist.Build(len + 288, ndist);
         for (;;)
         {
            const int sy = lit.Decode(b);
            if (sy < 256)
               out.push_back(static_cast<char>(sy));
            else if (sy == 256)
               break;
            else
            {
               if (sy > 285)
                  return false;
               const size_t l = static_cast<size_t>(lbase[sy - 257] + b.Get(lext[sy - 257]));
               const int ds = dist.Decode(b);
               if (ds > 29)
                  return false;
               const size_t d = static_cast<size_t>(dbase[ds] + b.Get(dext[ds]));
               if (d > out.size())
                  return false;
               for (size_t k = 0; k < l; ++k)
                  out.push_back(out[out.size() - d]);
            }
         }
      } while (!last);
      // the Adler-32 after the deflate stream (byte aligned)
      const unsigned char* t = b.p + b.i;
      uint32_t a = 1, s2 = 0;
      for (unsigned char c : out)
      {
         a = (a + c) % 65521;
         s2 = (s2 + a) % 65521;
      }
      const uint32_t want = (static_cast<uint32_t>(t[0]) << 24) | (static_cast<uint32_t>(t[1]) << 16) |
                            (static_cast<uint32_t>(t[2]) << 8) | t[3];
      return want == ((s2 << 16) | a);
   }
   catch (int)
   {
      return false;
   }
}

// The photon bins' stack (a classic little-endian TIFF, an IFD per image, deflated strips): the pages as raw bytes, the
// size, the bit depth and the description.
struct Stack
{
   uint32_t w = 0, h = 0;
   int bits = 0;
   std::string desc;
   std::vector<std::string> pages;
   std::string Get(const std::string& key) const
   {
      const size_t at = desc.find("\n" + key + "=");
      if (at == std::string::npos)
         return "";
      const size_t from = at + key.size() + 2;
      return desc.substr(from, desc.find('\n', from) - from);
   }
   // the count of image k at (x, y)
   uint32_t At(size_t k, unsigned x, unsigned y) const
   {
      const std::string& p = pages[k];
      const size_t i = static_cast<size_t>(y) * w + x;
      if (bits == 8)
         return static_cast<unsigned char>(p[i]);
      if (bits == 16)
         return static_cast<unsigned char>(p[2 * i]) | (static_cast<unsigned char>(p[2 * i + 1]) << 8);
      float f;
      std::memcpy(&f, p.data() + 4 * i, 4);
      return static_cast<uint32_t>(f);
   }
};
bool ReadStack(const std::string& b, Stack& s)
{
   s = Stack();
   if (b.size() < 8 || b.compare(0, 4, std::string("II*\0", 4)) != 0)
      return false;
   uint32_t ifd;
   std::memcpy(&ifd, b.data() + 4, 4);
   while (ifd)
   {
      if (ifd + 2 > b.size())
         return false;
      uint16_t n;
      std::memcpy(&n, b.data() + ifd, 2);
      uint32_t off = 0, count = 0, desc = 0, comp = 1;
      for (uint16_t i = 0; i < n; ++i)
      {
         const char* e = b.data() + ifd + 2 + 12 * i;
         uint16_t tag, type;
         uint32_t v;
         std::memcpy(&tag, e, 2);
         std::memcpy(&type, e + 2, 2);
         std::memcpy(&v, e + 8, 4);
         if (type == 3)
            v &= 0xFFFF;
         if (tag == 256) s.w = v;
         if (tag == 257) s.h = v;
         if (tag == 258) s.bits = static_cast<int>(v);
         if (tag == 259) comp = v;
         if (tag == 273) off = v;
         if (tag == 279) count = v;
         if (tag == 270) desc = v;
      }
      if (desc && s.desc.empty())
         s.desc = "\n" + std::string(b.data() + desc);
      std::string raw;
      if (comp != 8 || !Inflate(reinterpret_cast<const unsigned char*>(b.data()) + off, count, raw) ||
          raw.size() != static_cast<size_t>(s.w) * s.h * static_cast<size_t>(s.bits / 8))
         return false;
      s.pages.push_back(std::move(raw));
      std::memcpy(&ifd, b.data() + ifd + 2 + 12 * n, 4);
   }
   return !s.pages.empty();
}


} // namespace

int main()
{
   const auto t0 = std::chrono::steady_clock::now();
   char b[400];

   // ---- a dye's train ----
   {
      const double p = 0.05, tau = 3e-9;
      for (double k : { 1e6, 1e9 })
      {
         std::vector<double> t;
         PhotonRng u(1, 2, static_cast<uint32_t>(k));
         const double T = k > 1e8 ? 0.02 : 4.0;
         EmitterTrain(u, 10.0, 10.0 + T, k, p, tau, true, t);
         const double want = EmitterRate(k, p, tau, true) * T;
         std::snprintf(b, sizeof b, "the cycle's rate at k = %g /s: %zu photons, %.0f expected (the engine's rate: %.0f)", k,
                       t.size(), want, p * k * T);
         Check(Near(static_cast<double>(t.size()), want) && std::fabs(want - p * k * T / (1 + k * tau)) < 1e-6 * want, b);
         bool in = true, up = true;
         for (size_t i = 0; i < t.size(); ++i)
         {
            in = in && t[i] >= 10.0 && t[i] < 10.0 + T;
            up = up && (!i || t[i] > t[i - 1]);
         }
         Check(in && up, "its photons inside the interval, each after the one before");
         // short gaps: fewer than a Poisson source of the same rate gives
         // (well inside one cycle: 1 / k + tau)
         const double cut = k > 1e8 ? 0.3e-9 : 2e-9, rate = t.size() / T;
         size_t shortGaps = 0;
         for (size_t i = 1; i < t.size(); ++i)
            shortGaps += t[i] - t[i - 1] < cut ? 1 : 0;
         const double poisson = (1 - std::exp(-rate * cut)) * t.size();
         std::snprintf(b, sizeof b, "antibunched: %zu gaps below %g ns, a Poisson source %.1f", shortGaps, cut * 1e9, poisson);
         Check(k > 1e8 ? shortGaps < 0.5 * poisson : shortGaps <= poisson + 3, b);
      }
      std::vector<double> t;
      PhotonRng u(1, 2, 3);
      EmitterTrain(u, 0.0, 4.0, 1e6, p, tau, false, t);
      Check(Near(static_cast<double>(t.size()), 1e6 * p * 4.0), "the cycle off: a Poisson source at the engine's rate");
      std::vector<double> t2;
      PhotonRng u2(1, 2, 3);
      EmitterTrain(u2, 0.0, 4.0, 1e6, p, tau, false, t2);
      Check(t == t2, "the same key, the same train");
      std::vector<double> none;
      EmitterTrain(u, 0.0, 1.0, 0.0, p, tau, true, none);
      EmitterTrain(u, 1.0, 1.0, 1e6, p, tau, true, none);
      Check(none.empty(), "no light or no time: no photons");
   }

   // ---- light with no emitter ----
   {
      PhotonSink sink;
      sink.opt.on = true;
      sink.width = 32;
      sink.height = 32;
      std::vector<float> img(32 * 32, 3.0f);
      std::vector<Photon> all, lo, hi;
      PixelPhotons(sink, img.data(), 32, 0, 32, 0, 11, 5, 1, 60.0, 0.05, 1.0, PhotonBackground, nullptr, all);
      PixelPhotons(sink, img.data(), 32, 0, 10, 0, 11, 5, 1, 60.0, 0.05, 1.0, PhotonBackground, nullptr, lo);
      PixelPhotons(sink, img.data(), 32, 10, 32, 0, 11, 5, 1, 60.0, 0.05, 1.0, PhotonBackground, nullptr, hi);
      bool in = true;
      for (const Photon& ph : all)
         in = in && ph.t >= 60.0 && ph.t < 60.05 && ph.x >= -0.5f && ph.x < 31.5f && ph.y >= -0.5f && ph.y < 31.5f;
      std::snprintf(b, sizeof b, "a flat image of 3 photons a pixel: %zu photons (3072 expected), in the frame and on the sensor",
                    all.size());
      Check(in && Near(static_cast<double>(all.size()), 3072), b);
      bool same = lo.size() + hi.size() == all.size();
      for (size_t i = 0; same && i < all.size(); ++i)
      {
         const Photon& q = i < lo.size() ? lo[i] : hi[i - lo.size()];
         same = q.t == all[i].t && q.x == all[i].x && q.y == all[i].y;
      }
      Check(same, "the rows in two parts: the same photons");
      // a window whose row 0 is the sensor's row 8: the same photons as those rows of the whole
      std::vector<Photon> part;
      PixelPhotons(sink, img.data(), 32, 0, 4, 8, 11, 5, 1, 60.0, 0.05, 1.0, PhotonBackground, nullptr, part);
      std::vector<Photon> whole;
      PixelPhotons(sink, img.data(), 32, 8, 12, 0, 11, 5, 1, 60.0, 0.05, 1.0, PhotonBackground, nullptr, whole);
      same = part.size() == whole.size();
      for (size_t i = 0; same && i < part.size(); ++i)
         same = part[i].t == whole[i].t && part[i].x == whole[i].x && part[i].y == whole[i].y;
      Check(same && !part.empty(), "a strip's rows: the sensor's photons there");
   }

   // ---- wavelengths, the options text ----
   {
      WavelengthSampler w;
      std::vector<double> em(static_cast<size_t>(kSpectraGridN), 0.0), pass(static_cast<size_t>(kSpectraGridN), 0.0);
      for (int i = 0; i < kSpectraGridN; ++i)
      {
         em[static_cast<size_t>(i)] = std::exp(-0.5 * std::pow((SpectraGridNm(i) - 600) / 20.0, 2));
         pass[static_cast<size_t>(i)] = SpectraGridNm(i) >= 610 && SpectraGridNm(i) <= 650 ? 1.0 : 0.0;
      }
      w.Mix(em, { &pass });
      w.Finish();
      PhotonRng u(4, 5, 6);
      bool in = !w.Empty();
      double mean = 0;
      for (int i = 0; i < 20000; ++i)
      {
         const double nm = w.Draw(u.Uniform()) / 64.0;
         in = in && nm >= 609.5 && nm <= 650.5;
         mean += nm / 20000;
      }
      std::snprintf(b, sizeof b, "wavelengths inside the filter's band, mean %.1f nm (the spectrum's part there: ~622)", mean);
      Check(in && mean > 618 && mean < 626, b);
      WavelengthSampler line;
      line.MixLine(640);
      line.Finish();
      Check(std::fabs(line.Draw(0.3) / 64.0 - 640) <= 0.5 && WavelengthSampler().Draw(0.5) == 0, "a line; none: 0");

      PhotonOptions o;
      std::string err;
      Check(ParsePhotonOptions("", o, err) && !o.on, "an empty options text: off");
      Check(ParsePhotonOptions("on=1 format=npz sources=dyes,beads subpixel=1 columns=id,wavelength max=1e6 antibunch=0", o, err) &&
               o.on && o.format == PhotonOptions::Npz && o.sources[PhotonDye] && o.sources[PhotonBead] &&
               !o.sources[PhotonBackground] && !o.sources[PhotonDark] && o.subPixel && o.withId && o.withWavelength &&
               !o.withSource && o.maxPhotons == 1000000 && !o.antibunch,
            "the options text read");
      Check(!ParsePhotonOptions("on=1 format=hdf5", o, err) && !ParsePhotonOptions("colour=1", o, err) &&
               !ParsePhotonOptions("sources=moon", o, err),
            "an unknown format, key or source refused");
   }

   // ---- movies: dSTORM nanorulers with beads ----
   std::string err;
   const std::string base = "specimen=1 world-seed=7 seed=7 size=64 psf-kernel-half-width-nm=1500 psf-halo-cut=0 "
                            "blink-min-photons=0 disk-cache=0 ";
   const std::string storm = base + "ruler-mode=dSTORM ruler-dye=AF647 frames=12 fid-density=0.02 background-per-sec=400";
   std::vector<uint16_t> plain, with;
   GroundTruth gt;
   gt.minCorePhotons = 0;
   AllColumns(gt);
   const bool ok = Movie(storm, nullptr, plain, err) && Movie(storm, &gt, with, err);
   Check(ok, "a dSTORM movie with beads and its photon list" + (ok ? std::string() : ": " + err));
   Check(ok && plain == with, "the frames bit for bit with and without the list");
   std::string name, header;
   const std::string file = PhotonFile(gt, &name);
   std::vector<Row> rows;
   Check(name == "photons.npy" && ReadNpy(file, rows, header) && static_cast<int64_t>(rows.size()) == gt.photons.Total() &&
            !rows.empty(),
         "photons.npy: its header and " + std::to_string(rows.size()) + " rows");
   Check(header.find("('t', '<f8'), ('x', '<u2'), ('y', '<u2'), ('x_sub', '<f4'), ('y_sub', '<f4'), ('source', '|u1'), "
                     "('id', '<u4'), ('wavelength_nm', '<f4')") != std::string::npos,
         "its columns");
   {
      const double ts = gt.frames.empty() ? 0 : gt.frames.front().tSec;
      const double te = gt.frames.empty() ? 0 : gt.frames.back().tSec + gt.frames.back().expSec;
      bool in = true, up = true, px = true, colour = true;
      std::string bad;
      double n[PhotonSourceCount] = { 0, 0, 0, 0 };
      for (size_t i = 0; i < rows.size(); ++i)
      {
         const Row& r = rows[i];
         in = in && r.t >= ts && r.t < te && r.x < 64 && r.y < 64;
         up = up && (!i || r.t >= rows[i - 1].t);
         px = px && std::floor(r.xs + 0.5) == r.x && std::floor(r.ys + 0.5) == r.y;
         const bool c = r.source == PhotonDark ? r.nm == 0 : (r.nm >= 299.5 && r.nm <= 900.5);
         if (!c && bad.empty())
            bad = " (a " + std::string(PhotonSourceName(static_cast<int>(r.source))) + " photon at " + std::to_string(r.nm) + " nm)";
         colour = colour && c;
         n[r.source < PhotonSourceCount ? r.source : 0] += 1;
      }
      Check(in && up, "every photon inside the movie and on the sensor, in time order");
      Check(px, "the pixel is the landing point's");
      Check(colour, "a wavelength for every photon but the dark counts" + bad);
      // the dyes' and the beads' photons against the rows' expected photons on the camera
      double dye = 0, bead = 0;
      for (const GroundTruth::Emitter& e : gt.emitters)
         (e.kind == GroundTruth::Fiducial ? bead : dye) += e.onCamera / e.qe;   // (photons at the sensor)
      std::snprintf(b, sizeof b, "dyes: %.0f photons, the blinks' expected photons on the camera %.0f", n[PhotonDye], dye);
      Check(dye > 1000 && Near(n[PhotonDye], dye, 6, 0.01), b);
      std::snprintf(b, sizeof b, "beads: %.0f photons, their expected photons on the camera %.0f", n[PhotonBead], bead);
      Check(bead > 1000 && Near(n[PhotonBead], bead, 6, 0.01), b);
      std::snprintf(b, sizeof b, "background: %.0f photons (%.0f expected), dark counts %.0f (%.1f expected)", n[PhotonBackground],
                    gt.photons.expected[PhotonBackground], n[PhotonDark], gt.photons.expected[PhotonDark]);
      Check(n[PhotonBackground] > 1000 && Near(n[PhotonBackground], gt.photons.expected[PhotonBackground]) &&
               Near(n[PhotonDark], gt.photons.expected[PhotonDark]),
            b);
      // a blink's photons lie in the frames its rows are in
      bool inRows = true;
      size_t checked = 0;
      for (size_t i = 0; i < rows.size() && checked < 20000; i += 7)
      {
         const Row& r = rows[i];
         if (r.source != PhotonDye)
            continue;
         ++checked;
         const long f = static_cast<long>(std::floor((r.t - ts) / gt.frames.front().expSec));
         bool found = false;
         for (const GroundTruth::Emitter& e : gt.emitters)
            if (e.id == r.id && e.frame == f)
            {
               found = true;
               break;
            }
         inRows = inRows && found;
      }
      Check(inRows && checked > 100, "a dye's photons in the frames it has a localization row in");
   }
   {
      GroundTruth again;
      again.minCorePhotons = 0;
      AllColumns(again);
      std::vector<uint16_t> f2;
      Check(Movie(storm, &again, f2, err) && PhotonFile(again) == file, "a second run: the same file");
      GroundTruth strips;
      strips.minCorePhotons = 0;
      AllColumns(strips);
      const bool okS = Movie(storm, &strips, f2, err, 16);
      const std::string fs = okS ? PhotonFile(strips) : std::string();
      Check(okS && fs == file, "the movie in strips of 16 rows: the same file" + (okS ? std::string() : ": " + err));
      // the other formats
      GroundTruth z;
      z.minCorePhotons = 0;
      AllColumns(z, "format=npz sources=dyes,beads");
      std::string zn;
      const bool okZ = Movie(storm, &z, f2, err);
      const std::string zf = okZ ? PhotonFile(z, &zn) : std::string();
      size_t entries = 0;
      for (size_t i = 0; i + 4 <= zf.size(); ++i)
         entries += std::memcmp(zf.data() + i, "PK\x01\x02", 4) == 0 ? 1 : 0;
      Check(okZ && zn == "photons.npz" && zf.compare(0, 4, "PK\x03\x04") == 0 && entries == 8 &&
               zf.find("wavelength_nm.npy") != std::string::npos,
            "photons.npz: a zip of a column each");
      z.photons.opt.format = PhotonOptions::Csv;
      const std::string cf = PhotonFile(z, &zn);
      const size_t lines = static_cast<size_t>(std::count(cf.begin(), cf.end(), '\n'));
      // its times to the picosecond: every row's against the .npy's
      z.photons.opt.format = PhotonOptions::Npy;
      std::vector<Row> zr;
      std::string zh;
      bool times = ReadNpy(PhotonFile(z), zr, zh) && !zr.empty();
      size_t at = cf.find('\n') + 1;
      for (size_t i = 0; times && i < zr.size(); ++i)
      {
         times = std::fabs(std::strtod(cf.c_str() + at, nullptr) - zr[i].t) <= 1e-12;
         at = cf.find('\n', at) + 1;
      }
      Check(times, "photons.csv: the times of the .npy, to a picosecond");
      Check(zn == "photons.csv" && cf.rfind("t_s,x_px,y_px,x_sub_px,y_sub_px,source,id,wavelength_nm\n", 0) == 0 &&
               static_cast<int64_t>(lines) == z.photons.Total() + 1,
            "photons.csv: a header and a row a photon");
      // the limit
      GroundTruth cap;
      AllColumns(cap, "max=2000");
      const bool okC = Movie(storm, &cap, f2, err);
      std::string capName, readme;
      cap.Files([&](const std::string& n, std::string&& bytes) {
         if (n.compare(0, 8, "photons.") == 0)
            capName = n;
         if (n == "README.txt")
            readme = bytes;
      }, 300, 0, 0);
      Check(okC && f2 == plain && cap.photons.refused && capName.empty() && readme.find("NOT WRITTEN") != std::string::npos,
            "past the limit: the movie as before, no list, the README says so");
   }

   // ---- counts per time bin (bin-ms): an image stack ----
   {
      GroundTruth bg;
      bg.minCorePhotons = 0;
      AllColumns(bg, "bin-ms=1");
      std::vector<uint16_t> fb;
      const bool okB = Movie(storm, &bg, fb, err);
      std::string bn;
      const std::string bf = okB ? PhotonFile(bg, &bn) : std::string();
      Stack st;
      Check(okB && fb == plain && bn == "photon_bins.tif" && ReadStack(bf, st), "bin-ms=1: photon_bins.tif read back (deflated pages)");
      // the same counts from the list's rows (sources summed)
      std::map<std::array<int64_t, 3>, int64_t> want;   // (bin, y, x)
      int64_t lo = INT64_MAX, hi = INT64_MIN;
      for (const Row& r : rows)
      {
         const int64_t bin = static_cast<int64_t>(std::floor(r.t / 1e-3));
         ++want[{ bin, static_cast<int64_t>(r.y), static_cast<int64_t>(r.x) }];
         lo = std::min(lo, bin);
         hi = std::max(hi, bin);
      }
      const int64_t first = std::atoll(st.Get("insiliscope.first-bin").c_str());
      const int64_t pages = static_cast<int64_t>(st.pages.size());
      std::snprintf(b, sizeof b, "the stack: %u x %u px, %lld images from bin %lld, %d-bit, covers the photons' bins %lld..%lld",
                    st.w, st.h, static_cast<long long>(pages), static_cast<long long>(first), st.bits, static_cast<long long>(lo),
                    static_cast<long long>(hi));
      Check(st.w == 64 && st.h == 64 && st.bits == 8 && first <= lo && first + pages - 1 >= hi, b);
      // every pixel of every image = the list counted
      bool same = true;
      int64_t sum = 0, cells = 0;
      for (int64_t k = 0; same && k < pages; ++k)
         for (unsigned y = 0; same && y < st.h; ++y)
            for (unsigned x = 0; x < st.w; ++x)
            {
               const uint32_t v = st.At(static_cast<size_t>(k), x, y);
               auto it = want.find({ first + k, static_cast<int64_t>(y), static_cast<int64_t>(x) });
               if (v != (it == want.end() ? 0 : it->second))
               {
                  same = false;
                  break;
               }
               sum += v;
               cells += v > 0;
            }
      std::snprintf(b, sizeof b, "every pixel of every image = the list counted per ms (%lld photons of %lld, %lld cells with photons)",
                    static_cast<long long>(sum), static_cast<long long>(bg.photons.Total()), static_cast<long long>(cells));
      Check(same && sum == bg.photons.Total() && cells == static_cast<int64_t>(want.size()), b);
      Check(st.Get("insiliscope.bin-ms") == "1" && std::fabs(std::atof(st.Get("finterval").c_str()) - 0.001) < 1e-12 &&
               std::atoll(st.Get("images").c_str()) == pages && std::atoll(st.Get("frames").c_str()) == pages &&
               std::fabs(std::atof(st.Get("insiliscope.t0-s").c_str()) - first * 1e-3) < 1e-9 &&
               std::fabs(std::atof(st.Get("insiliscope.pixel-um").c_str()) - 0.1) < 1e-9,
            "the description: bin size (finterval, insiliscope.bin-ms), images = frames, t0, pixel size");
      // the span is the movie's frames, not the photons': 12 frames of 50 ms in 1 ms bins
      Check(pages == 600, "the stack spans the movie: 600 images of 1 ms (a pixel may be empty in the first or last)");
      // the format option does not apply: one stack
      bg.photons.opt.format = PhotonOptions::Csv;
      std::string cn;
      const std::string again = PhotonFile(bg, &cn);
      Check(cn == "photon_bins.tif" && again == bf, "the format and the columns do not apply: the same stack, a second Files call too");
      // a bin that is not a divisor of the frame (7 ms in 50 ms frames): still every photon once (a run of its own)
      GroundTruth g7;
      g7.minCorePhotons = 0;
      AllColumns(g7, "bin-ms=7");
      Stack s7;
      const bool ok7 = Movie(storm, &g7, fb, err) && ReadStack(PhotonFile(g7), s7);
      int64_t sum7 = 0;
      for (size_t k = 0; ok7 && k < s7.pages.size(); ++k)
         for (unsigned y = 0; y < s7.h; ++y)
            for (unsigned x = 0; x < s7.w; ++x)
               sum7 += s7.At(k, x, y);
      Check(ok7 && sum7 == g7.photons.Total() && g7.photons.Total() == bg.photons.Total() && s7.Get("insiliscope.bin-ms") == "7" &&
               (s7.pages.size() == 86 || s7.pages.size() == 87),
            "bin-ms=7: a run of its own, the same photons, every one in one bin (86 or 87 images)");
      // a bin of 1 s: counts past 255 take 16 bits
      GroundTruth g1;
      g1.minCorePhotons = 0;
      AllColumns(g1, "bin-ms=1000");
      Stack s1;
      const bool ok1 = Movie(storm, &g1, fb, err) && ReadStack(PhotonFile(g1), s1);
      Check(ok1 && s1.bits == 16 && s1.pages.size() == 1, "bin-ms=1000: one 16-bit image (the counts pass 255)");
      // the limit counts cells when binned: 590000 is under the list's 603363 photons and over the cells
      GroundTruth capL, capB;
      AllColumns(capL, "max=590000");
      AllColumns(capB, "max=590000 bin-ms=1");
      const bool okL = Movie(storm, &capL, fb, err), okBc = Movie(storm, &capB, fb, err);
      std::string nameB;
      const std::string fileB = PhotonFile(capB, &nameB);
      std::snprintf(b, sizeof b, "max=590000: the list refused (%s), the same photons binned written (%s, %lld cells of %lld photons)",
                    capL.photons.refused ? "yes" : "NO", nameB.c_str(), static_cast<long long>(capB.photons.Rows()),
                    static_cast<long long>(capB.photons.Total()));
      Check(okL && okBc && capL.photons.refused && !capB.photons.refused && nameB == "photon_bins.tif" && !fileB.empty(), b);
      GroundTruth capR;
      AllColumns(capR, "max=100000 bin-ms=1");
      std::string readme;
      const bool okR = Movie(storm, &capR, fb, err);
      capR.Files([&](const std::string& n, std::string&& bytes) {
         if (n == "README.txt")
            readme = bytes;
      }, 300, 0, 0);
      Check(okR && capR.photons.refused && readme.find("NOT WRITTEN: more than 100000 cells") != std::string::npos,
            "max=100000 cells binned: refused, the README says cells");
      // far too many bins: refused with the reason, the movie as before
      GroundTruth many;
      AllColumns(many, "bin-ms=0.0001");
      std::string readmeM, nameM;
      const bool okM = Movie(storm, &many, fb, err);
      many.Files([&](const std::string& n, std::string&& bytes) {
         if (n == "README.txt")
            readmeM = bytes;
         if (n.compare(0, 12, "photon_bins.") == 0)
            nameM = n;
      }, 300, 0, 0);
      Check(okM && fb == plain && many.photons.refused && nameM.empty() && readmeM.find("NOT WRITTEN: ") != std::string::npos &&
               readmeM.find("larger bins") != std::string::npos,
            "bins of 0.1 us: no stack, the README says use larger bins, the movie as before");
      PhotonOptions po;
      Check(ParsePhotonOptions("on=1 bin-ms=1", po, err) && po.binMs == 1 && !ParsePhotonOptions("bin-ms=-3", po, err) &&
               !ParsePhotonOptions("bin-ms=x", po, err),
            "bin-ms read; a negative or a word refused");
   }

   // ---- WideField dyes ----
   {
      const std::string wf = base + "ruler-mode=WideField frames=4";
      GroundTruth g;
      AllColumns(g, "sources=dyes");
      std::vector<uint16_t> f;
      const bool okW = Movie(wf, &g, f, err);
      double total = 0;
      for (const GroundTruth::Dye& d : g.Dyes())
         total += d.detectedTotal;
      std::vector<Row> r;
      std::string h;
      const bool read = okW && ReadNpy(PhotonFile(g), r, h);
      bool ids = true;
      for (size_t i = 0; i < r.size(); i += 5)
         ids = ids && r[i].source == PhotonDye && r[i].id != 0;
      // The dyes well inside the sensor (their photons' mean landing point a PSF window from every edge) lose none:
      // their photons against their expected ones.
      struct Sum { double n = 0, x = 0, y = 0; };
      std::unordered_map<uint32_t, Sum> by;
      for (const Row& q : r)
      {
         Sum& s = by[q.id];
         s.n += 1;
         s.x += q.xs;
         s.y += q.ys;
      }
      double got = 0, want = 0;
      for (const GroundTruth::Dye& d : g.Dyes())
      {
         const auto it = by.find(d.id);
         if (it == by.end() || it->second.n < 3)
            continue;
         const double mx = it->second.x / it->second.n, my = it->second.y / it->second.n;
         if (mx < 20 || mx > 43 || my < 20 || my > 43)
            continue;
         got += it->second.n;
         want += d.detectedTotal;
      }
      std::snprintf(b, sizeof b, "WideField: %zu photons of %zu dyes (expected %.0f, some off the sensor); the dyes well "
                    "inside: %.0f photons, %.0f expected", r.size(), g.Dyes().size(), total, got, want);
      Check(read && ids && want > 300 && r.size() <= total + 6 * std::sqrt(total) && Near(got, want, 6, 0.03), b);
   }

   // ---- the slide ----
   {
      GroundTruth g;
      AllColumns(g);
      std::vector<uint16_t> f;
      const bool okS = Movie("specimen=3 seed=3 size=24 frames=2 disk-cache=0 slide-conc-micromolar=0.02", &g, f, err);
      std::snprintf(b, sizeof b, "the slide: %lld background photons, %.0f expected", static_cast<long long>(g.photons.count[PhotonBackground]),
                    g.photons.expected[PhotonBackground]);
      Check(okS && g.photons.count[PhotonBackground] > 1000 &&
               Near(static_cast<double>(g.photons.count[PhotonBackground]), g.photons.expected[PhotonBackground]),
            b + (okS ? std::string() : ": " + err));
   }

   std::printf("photon_arrivals_check: %d failure(s), %.2f s\n", g_failures,
               std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
   return g_failures ? 1 : 0;
}
