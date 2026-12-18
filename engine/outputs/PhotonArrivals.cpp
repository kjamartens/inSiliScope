///////////////////////////////////////////////////////////////////////////////
// FILE:          PhotonArrivals.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   Single photon arrivals on the sensor (PhotonArrivals.h).
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "outputs/PhotonArrivals.h"

#include "base/CsvNumber.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/KernelSplat.h"
#include "catalog/Spectra.h"
#include "base/Parallel.h"
#include "outputs/Voxelize.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <sstream>

namespace sim {

const char* PhotonSourceName(int s)
{
   static const char* names[PhotonSourceCount] = { "dye", "bead", "background", "dark" };
   return s >= 0 && s < PhotonSourceCount ? names[s] : "?";
}

int64_t PhotonOptions::DefaultMax()
{
#if defined(__EMSCRIPTEN__)
   return 20000000;
#else
   return 50000000;
#endif
}

bool PhotonOptions::SameRun(const PhotonOptions& o) const
{
   if (on != o.on)
      return false;
   if (!on)
      return true;
   for (int s = 0; s < PhotonSourceCount; ++s)
      if (sources[s] != o.sources[s])
         return false;
   return antibunch == o.antibunch && maxPhotons == o.maxPhotons && binMs == o.binMs;
}

bool ParsePhotonOptions(const std::string& text, PhotonOptions& out, std::string& err)
{
   out = PhotonOptions();
   std::string t = text;
   for (char& c : t)
      if (c == ';')
         c = ' ';
   std::istringstream in(t);
   std::string kv;
   auto flag = [&](const std::string& k, const std::string& v, bool& into) {
      if (v == "1" || v == "true" || v == "on")
         into = true;
      else if (v == "0" || v == "false" || v == "off")
         into = false;
      else
      {
         err = "photons: '" + k + "' takes 0 or 1, not '" + v + "'";
         return false;
      }
      return true;
   };
   while (in >> kv)
   {
      const size_t eq = kv.find('=');
      if (eq == std::string::npos)
      {
         err = "photons: '" + kv + "' is not key=value";
         return false;
      }
      const std::string k = kv.substr(0, eq), v = kv.substr(eq + 1);
      if (k == "on") { if (!flag(k, v, out.on)) return false; }
      else if (k == "antibunch") { if (!flag(k, v, out.antibunch)) return false; }
      else if (k == "subpixel") { if (!flag(k, v, out.subPixel)) return false; }
      else if (k == "format")
      {
         if (v == "npy") out.format = PhotonOptions::Npy;
         else if (v == "npz") out.format = PhotonOptions::Npz;
         else if (v == "csv") out.format = PhotonOptions::Csv;
         else
         {
            err = "photons: format is npy, npz or csv, not '" + v + "'";
            return false;
         }
      }
      else if (k == "bin-ms" || k == "bin")
      {
         char* end = nullptr;
         const double ms = std::strtod(v.c_str(), &end);
         if (end == v.c_str() || *end || !(ms >= 0) || !(ms <= 1e6))
         {
            err = "photons: " + k + " is a bin size in ms (0: no bins), not '" + v + "'";
            return false;
         }
         out.binMs = ms;
      }
      else if (k == "max")
      {
         char* end = nullptr;
         const double n = std::strtod(v.c_str(), &end);
         if (end == v.c_str() || *end || !(n >= 1) || !(n <= 4e12))
         {
            err = "photons: max is a number of photons, not '" + v + "'";
            return false;
         }
         out.maxPhotons = static_cast<int64_t>(n);
      }
      else if (k == "sources" || k == "columns")
      {
         if (k == "sources")
            for (bool& b : out.sources)
               b = false;
         else
            out.withSource = out.withId = out.withWavelength = false;
         std::string item;
         std::istringstream list(v);
         while (std::getline(list, item, ','))
         {
            if (item.empty() || item == "none")
               continue;
            bool known = false;
            if (k == "sources")
            {
               const char* alias[PhotonSourceCount] = { "dyes", "beads", "background", "dark" };
               for (int s = 0; s < PhotonSourceCount; ++s)
                  if (item == alias[s] || item == PhotonSourceName(s))
                  {
                     out.sources[s] = true;
                     known = true;
                  }
            }
            else if (item == "source") { out.withSource = true; known = true; }
            else if (item == "id") { out.withId = true; known = true; }
            else if (item == "wavelength") { out.withWavelength = true; known = true; }
            if (!known)
            {
               err = "photons: unknown " + std::string(k == "sources" ? "source" : "column") + " '" + item + "'";
               return false;
            }
         }
      }
      else
      {
         err = "photons: unknown option '" + k + "' (on, format, sources, max, subpixel, columns, antibunch, bin-ms)";
         return false;
      }
   }
   return true;
}

uint32_t PhotonSeed(long seed) { return static_cast<uint32_t>(seed) ^ 0x50484F54u; }   // "PHOT"

uint32_t PhotonEmitterKey(uint32_t id, int structure, int state)
{
   uint32_t a = id, b = static_cast<uint32_t>(structure) + 1u, c = static_cast<uint32_t>(state) + 1u, d = 0x454D4954u;
   Pcg4d(a, b, c, d);
   return a;
}

// The natural logarithm from exact operations only (frexp, + - * /): the same bits on every platform. The system's
// log, cos and exp round their last bit differently in WASM (musl) and natively (2026-11-29: 0.1 % of a list's times
// were one ulp apart between the viewer and the cli), so the draws below use this, the polar method for normals (no
// cos) and exponential waits for a Poisson number (no exp). x = m 2^e with m in [sqrt 1/2, sqrt 2): ln x = e ln 2 +
// 2 atanh(s), s = (m - 1) / (m + 1), |s| <= 0.1716, its series to s^21 (the next term below 1e-18).
double PhotonLog(double x)
{
   if (!(x > 0))
      return -745.0;
   int e = 0;
   double m = std::frexp(x, &e);   // [0.5, 1)
   if (m < 0.70710678118654752)
   {
      m *= 2.0;
      e -= 1;
   }
   const double s = (m - 1.0) / (m + 1.0), s2 = s * s;
   double sum = 0.0;
   for (int k = 21; k >= 1; k -= 2)
      sum = sum * s2 + 1.0 / k;
   return e * 0.69314718055994531 + 2.0 * s * sum;
}

double PhotonExponential(PhotonRng& u) { return -PhotonLog(u.Uniform()); }

namespace {
// Two independent normals (Marsaglia's polar method).
void GaussPair(PhotonRng& u, double& a, double& b)
{
   for (int it = 0; it < 1000; ++it)
   {
      const double x = 2.0 * u.Uniform() - 1.0, y = 2.0 * u.Uniform() - 1.0, s = x * x + y * y;
      if (s >= 1.0 || !(s > 0.0))
         continue;
      const double f = std::sqrt(-2.0 * PhotonLog(s) / s);
      a = x * f;
      b = y * f;
      return;
   }
   a = b = 0.0;
}
double Gauss(PhotonRng& u)
{
   double a, b;
   GaussPair(u, a, b);
   return a;
}
} // namespace

double PhotonGamma(double k, PhotonRng& u)
{
   if (k <= 6.0)
   {
      // a sum of k unit exponentials
      double p = 1.0;
      for (int i = 0; i < static_cast<int>(k + 0.5); ++i)
         p *= u.Uniform();
      return -PhotonLog(p);
   }
   // Marsaglia-Tsang (as CounterGamma)
   const double d = k - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
   for (int it = 0; it < 1000; ++it)
   {
      const double x = Gauss(u), t = 1.0 + c * x;
      if (t <= 0.0)
         continue;
      const double v = t * t * t, w = u.Uniform();
      if (w < 1.0 - 0.0331 * x * x * x * x)
         return d * v;
      if (PhotonLog(w) < 0.5 * x * x + d * (1.0 - v + PhotonLog(v)))
         return d * v;
   }
   return d;
}

double PhotonPoisson(double l, PhotonRng& u)
{
   if (!(l > 0.0))
      return 0.0;
   if (l > 60.0)
      return std::max(0.0, std::floor(l + std::sqrt(l) * Gauss(u) + 0.5));
   // the arrivals of a unit-rate process before l (no exp: the exponential waits summed)
   int k = 0;
   double sum = 0.0;
   for (; k < 2000; ++k)
   {
      sum += -PhotonLog(u.Uniform());
      if (!(sum < l))
         break;
   }
   return static_cast<double>(k);
}

double EmitterRate(double k, double p, double tau, bool antibunch)
{
   if (!(k > 0) || !(p > 0))
      return 0.0;
   p = std::min(p, 1.0);
   return antibunch && tau > 0 ? p * k / (1.0 + k * tau) : p * k;
}

void EmitterTrain(PhotonRng& u, double t0, double t1, double k, double p, double tau, bool antibunch,
                  std::vector<double>& out)
{
   if (!(t1 > t0) || !(k > 0) || !(p > 0) || !std::isfinite(k))
      return;
   p = std::min(p, 1.0);
   double t = t0;
   if (!antibunch || !(tau > 0))
   {
      const double mean = 1.0 / (p * k);
      for (;;)
      {
         t += mean * PhotonExponential(u);
         if (!(t < t1))
            return;
         out.push_back(t);
      }
   }
   const double lq = p < 1.0 ? PhotonLog(1.0 - p) : 0.0;
   const double ik = 1.0 / k;
   for (;;)
   {
      // the cycles up to and with the detected one
      const double n = p < 1.0 ? 1.0 + std::floor(PhotonLog(u.Uniform()) / lq) : 1.0;
      const double excite = PhotonGamma(n, u);
      const double decay = PhotonGamma(n, u);
      t += excite * ik + decay * tau;
      if (!(t < t1))
         return;
      out.push_back(t);
   }
}

// ---- the PSF sampler ----

size_t PsfSampler::Cap()
{
#if defined(__EMSCRIPTEN__)
   return 24;
#else
   return 128;
#endif
}

std::shared_ptr<const PsfSampler::Table> PsfSampler::For(const PsfKernelCache& k, int zIndex)
{
   const auto& planes = k.Planes();
   if (!k.valid || zIndex < 0 || zIndex >= static_cast<int>(planes.size()))
      return nullptr;
   const std::vector<float>& plane = planes[static_cast<size_t>(zIndex)];
   const void* key = plane.data();
   {
      std::lock_guard<std::mutex> lock(mutex_);
      for (Entry& e : entries_)
         if (e.plane == key)
         {
            e.use = ++clock_;
            return e.t;
         }
   }
   auto t = std::make_shared<Table>();
   const int n = k.sizeOversampled;
   t->n = n;
   t->c = k.halfWidthOversampled;
   t->os = std::max(1, k.oversampling);
   t->rowCdf.resize(static_cast<size_t>(n));
   t->cellCdf.resize(static_cast<size_t>(n) * n);
   double total = 0;
   for (int j = 0; j < n; ++j)
   {
      const float* row = plane.data() + static_cast<size_t>(j) * n;
      double rs = 0;
      for (int i = 0; i < n; ++i)
         rs += row[i] > 0 ? row[i] : 0;
      float* out = t->cellCdf.data() + static_cast<size_t>(j) * n;
      double acc = 0;
      for (int i = 0; i < n; ++i)
      {
         acc += row[i] > 0 ? row[i] : 0;
         out[i] = rs > 0 ? static_cast<float>(acc / rs) : 0.0f;
      }
      if (rs > 0)
         out[n - 1] = 1.0f;
      total += rs;
      t->rowCdf[static_cast<size_t>(j)] = total;
   }
   if (!(total > 0))
      return nullptr;
   for (double& v : t->rowCdf)
      v /= total;
   t->rowCdf.back() = 1.0;
   std::lock_guard<std::mutex> lock(mutex_);
   for (Entry& e : entries_)
      if (e.plane == key)
         return e.t;   // (another thread made it meanwhile)
   if (entries_.size() >= Cap())
   {
      size_t oldest = 0;
      for (size_t i = 1; i < entries_.size(); ++i)
         if (entries_[i].use < entries_[oldest].use)
            oldest = i;
      entries_.erase(entries_.begin() + static_cast<long>(oldest));
   }
   entries_.push_back({ key, ++clock_, t });
   return t;
}

void PsfSampler::Table::Draw(PhotonRng& u, double& dx, double& dy) const
{
   const double ur = u.Uniform();
   int j = static_cast<int>(std::upper_bound(rowCdf.begin(), rowCdf.end(), ur) - rowCdf.begin());
   j = std::min(j, n - 1);
   const float* row = cellCdf.data() + static_cast<size_t>(j) * n;
   const float uc = static_cast<float>(u.Uniform());
   int i = static_cast<int>(std::upper_bound(row, row + n, uc) - row);
   i = std::min(i, n - 1);
   dx = (i - c + u.Uniform() - 0.5) / os;
   dy = (j - c + u.Uniform() - 0.5) / os;
}

void PsfSampler::Gaussian(double sigmaPx, PhotonRng& u, double& dx, double& dy)
{
   double a, b;
   GaussPair(u, a, b);
   dx = sigmaPx * a;
   dy = sigmaPx * b;
}

// ---- wavelengths ----

void WavelengthSampler::Mix(const std::vector<double>& em, const std::vector<const std::vector<double>*>& curves,
                            double weight)
{
   if (!(weight > 0) || em.size() < static_cast<size_t>(kSpectraGridN))
      return;
   std::vector<double> d(static_cast<size_t>(kSpectraGridN));
   double sum = 0;
   for (size_t i = 0; i < d.size(); ++i)
   {
      double v = std::max(0.0, em[i]);
      for (const std::vector<double>* c : curves)
         v *= c && i < c->size() ? std::max(0.0, (*c)[i]) : 1.0;
      d[i] = v;
      sum += v;
   }
   if (!(sum > 0))
      return;
   if (density_.empty())
      density_.assign(d.size(), 0.0);
   for (size_t i = 0; i < d.size(); ++i)
      density_[i] += weight * d[i] / sum;
   total_ += weight;
}

void WavelengthSampler::MixLine(double nm, double weight)
{
   if (!(weight > 0) || !(nm >= kSpectraGridMinNm) || !(nm <= kSpectraGridMaxNm))
      return;
   if (density_.empty())
      density_.assign(static_cast<size_t>(kSpectraGridN), 0.0);
   density_[static_cast<size_t>(std::lround((nm - kSpectraGridMinNm) / kSpectraGridStepNm))] += weight;
   total_ += weight;
}

void WavelengthSampler::Finish()
{
   cdf_.clear();
   if (!(total_ > 0))
      return;
   cdf_.resize(density_.size());
   double acc = 0;
   for (size_t i = 0; i < cdf_.size(); ++i)
   {
      acc += density_[i];
      cdf_[i] = acc / total_;
   }
   cdf_.back() = 1.0;
}

uint16_t WavelengthSampler::Draw(double u01) const
{
   if (cdf_.empty())
      return 0;
   const size_t i = std::min(cdf_.size() - 1,
                             static_cast<size_t>(std::upper_bound(cdf_.begin(), cdf_.end(), u01) - cdf_.begin()));
   // inside the bin: where u01 falls in its share
   const double lo = i ? cdf_[i - 1] : 0.0, w = cdf_[i] - lo;
   const double nm = SpectraGridNm(static_cast<int>(i)) + (w > 0 ? (u01 - lo) / w : 0.5) - 0.5;
   return static_cast<uint16_t>(std::max(1.0, std::min(65535.0, std::floor(nm * 64.0 + 0.5))));
}

// ---- the sink ----

int64_t PhotonSink::Total() const
{
   int64_t n = 0;
   for (int64_t c : count)
      n += c;
   return n;
}

bool PhotonSink::Expect(PhotonSource s, double mean)
{
   if (!Active())
      return false;
   if (mean > 0)
      expected[s] += mean;
   double all = 0;
   for (double e : expected)
      all += e;
   // (binned: the photons are counted as they come, only the rows are limited, in Take)
   if (opt.binMs <= 0 && (all > static_cast<double>(opt.maxPhotons) || Total() > opt.maxPhotons))
   {
      Refuse();
      return false;
   }
   return true;
}

void PhotonSink::Refuse() const
{
   refused = true;
   std::vector<std::vector<Photon>>().swap(frames_);
   std::vector<BinCell>().swap(bins_);
   std::string().swap(stack_);
}

void PhotonSink::NoteSpan(double t0, double t1)
{
   if (!(t1 > t0))
      return;
   if (!(spanT1_ > spanT0_))
   {
      spanT0_ = t0;
      spanT1_ = t1;
      return;
   }
   spanT0_ = std::min(spanT0_, t0);
   spanT1_ = std::max(spanT1_, t1);
}

void PhotonSink::MergeCells(std::vector<BinCell>& cells)
{
   std::sort(cells.begin(), cells.end(), [](const BinCell& a, const BinCell& b) {
      if (a.bin != b.bin) return a.bin < b.bin;
      if (a.yx != b.yx) return a.yx < b.yx;
      return a.src < b.src;
   });
   size_t w = 0;
   for (size_t i = 0; i < cells.size(); ++i)
   {
      if (w && cells[w - 1].bin == cells[i].bin && cells[w - 1].yx == cells[i].yx && cells[w - 1].src == cells[i].src)
         cells[w - 1].n += cells[i].n;
      else
         cells[w++] = cells[i];
   }
   cells.resize(w);
}

void PhotonSink::Add(std::vector<Photon>& into, double t, double x, double y, unsigned rowY0, PhotonSource s,
                     uint32_t id, uint16_t nm64) const
{
   const double ys = y + rowY0;
   if (!(x >= -0.5) || !(x < width - 0.5) || !(ys >= -0.5) || !(ys < height - 0.5))
      return;
   Photon p;
   p.t = t;
   p.x = static_cast<float>(x);
   p.y = static_cast<float>(ys);
   // (a float just below a pixel's upper edge rounds onto it: keep it inside)
   if (p.x >= width - 0.5f)
      p.x = std::nextafter(width - 0.5f, 0.0f);
   if (p.y >= height - 0.5f)
      p.y = std::nextafter(height - 0.5f, 0.0f);
   p.id = id;
   p.nm64 = nm64;
   p.source = static_cast<uint8_t>(s);
   into.push_back(p);
}

void PhotonSink::Take(long frame, std::vector<Photon>&& part)
{
   if (!Active() || frame < 0)
      return;
   for (const Photon& p : part)
      ++count[p.source < PhotonSourceCount ? p.source : 0];
   if (opt.binMs > 0)
   {
      // counted at once: the frame's photons are not kept
      const double binS = opt.binMs * 1e-3;
      std::vector<BinCell> cells;
      cells.reserve(part.size());
      for (const Photon& p : part)
      {
         const uint32_t px = static_cast<uint32_t>(std::floor(static_cast<double>(p.x) + 0.5));
         const uint32_t py = static_cast<uint32_t>(std::floor(static_cast<double>(p.y) + 0.5));
         cells.push_back({ static_cast<int64_t>(std::floor(p.t / binS)), (py << 16) | (px & 0xFFFF), 1u, p.source });
      }
      MergeCells(cells);
      bins_.insert(bins_.end(), cells.begin(), cells.end());
      if (bins_.size() > 2 * binsMerged_ + (size_t(1) << 20))
      {
         MergeCells(bins_);
         binsMerged_ = bins_.size();
      }
      if (static_cast<int64_t>(bins_.size()) > opt.maxPhotons)
      {
         MergeCells(bins_);
         binsMerged_ = bins_.size();
         if (static_cast<int64_t>(bins_.size()) > opt.maxPhotons)
            Refuse();
      }
      return;
   }
   if (Total() > opt.maxPhotons)
   {
      Refuse();
      return;
   }
   if (static_cast<size_t>(frame) >= frames_.size())
      frames_.resize(static_cast<size_t>(frame) + 1);
   std::vector<Photon>& f = frames_[static_cast<size_t>(frame)];
   if (f.empty())
      f = std::move(part);
   else
      f.insert(f.end(), part.begin(), part.end());
   sorted_ = false;
}

void PhotonSink::Sort() const
{
   if (sorted_)
      return;
   // Photons are kept per frame, but a dye's train of a whole movie is filed by its time: all in time order.
   for (std::vector<Photon>& f : frames_)
      std::sort(f.begin(), f.end(), [](const Photon& a, const Photon& b) {
         if (a.t != b.t) return a.t < b.t;
         if (a.y != b.y) return a.y < b.y;
         if (a.x != b.x) return a.x < b.x;
         if (a.source != b.source) return a.source < b.source;
         return a.id < b.id;
      });
   sorted_ = true;
}

namespace {

const size_t kRowsPerPart = size_t(1) << 20;

struct Column
{
   const char* name;
   const char* descr;
   size_t bytes;
};

std::vector<Column> ColumnsOf(const PhotonOptions& o)
{
   std::vector<Column> c = { { "t", "<f8", 8 }, { "x", "<u2", 2 }, { "y", "<u2", 2 } };
   if (o.subPixel)
   {
      c.push_back({ "x_sub", "<f4", 4 });
      c.push_back({ "y_sub", "<f4", 4 });
   }
   if (o.withSource)
      c.push_back({ "source", "|u1", 1 });
   if (o.withId)
      c.push_back({ "id", "<u4", 4 });
   if (o.withWavelength)
      c.push_back({ "wavelength_nm", "<f4", 4 });
   return c;
}

// (little-endian hosts only: x86, WASM)
template <typename T> void Put(std::string& s, T v) { s.append(reinterpret_cast<const char*>(&v), sizeof v); }

void PutColumn(std::string& s, const Photon& p, const std::string& name)
{
   if (name == "t") Put<double>(s, p.t);
   else if (name == "x") Put<uint16_t>(s, static_cast<uint16_t>(std::floor(static_cast<double>(p.x) + 0.5)));
   else if (name == "y") Put<uint16_t>(s, static_cast<uint16_t>(std::floor(static_cast<double>(p.y) + 0.5)));
   else if (name == "x_sub") Put<float>(s, p.x);
   else if (name == "y_sub") Put<float>(s, p.y);
   else if (name == "source") Put<uint8_t>(s, p.source);
   else if (name == "wavelength_nm") Put<float>(s, p.nm64 / 64.0f);
   else Put<uint32_t>(s, p.id);
}

// An .npy header (format 1.0; 3.0 past its 65535 bytes: never here), padded so the data starts on 64 bytes.
std::string NpyHeader(const std::string& descr, int64_t rows)
{
   std::string dict = "{'descr': " + descr + ", 'fortran_order': False, 'shape': (" + std::to_string(rows) + ",), }";
   const size_t unpadded = 10 + dict.size() + 1;
   dict.append((64 - unpadded % 64) % 64, ' ');
   dict += '\n';
   std::string h("\x93NUMPY\x01\x00", 8);
   Put<uint16_t>(h, static_cast<uint16_t>(dict.size()));
   return h + dict;
}

uint32_t Crc32(const unsigned char* b, size_t n, uint32_t crc = 0)
{
   static uint32_t table[256];
   static bool made = false;
   if (!made)
   {
      for (uint32_t i = 0; i < 256; ++i)
      {
         uint32_t c = i;
         for (int k = 0; k < 8; ++k)
            c = c & 1 ? 0xEDB88320u ^ (c >> 1) : c >> 1;
         table[i] = c;
      }
      made = true;
   }
   crc = ~crc;
   for (size_t i = 0; i < n; ++i)
      crc = table[(crc ^ b[i]) & 0xFF] ^ (crc >> 8);
   return ~crc;
}

} // namespace

std::string PhotonSink::FileName() const
{
   if (opt.binMs > 0)
      return "photon_bins.tif";
   // An .npz column past 4 GB would need Zip64: the plain .npy then.
   const bool npz = opt.format == PhotonOptions::Npz && static_cast<double>(Total()) * 8 < 4.0e9;
   if (opt.format == PhotonOptions::Csv)
      return "photons.csv";
   return npz ? "photons.npz" : "photons.npy";
}

bool PhotonSink::Prepare() const
{
   if (!opt.on || opt.binMs <= 0 || stackBuilt_)
      return !refused;
   stackBuilt_ = true;
   if (refused)
      return false;
   const double binS = opt.binMs * 1e-3;
   // The counts per (bin, pixel), the sources summed.
   std::vector<BinCell> cells = bins_;
   for (BinCell& c : cells)
      c.src = 0;
   MergeCells(cells);
   // The span: the frames', widened by any cell outside it (a photon of a bin edge).
   int64_t first = 0, last = 0;
   bool have = false;
   if (spanT1_ > spanT0_)
   {
      first = static_cast<int64_t>(std::floor(spanT0_ / binS + 1e-9));
      last = static_cast<int64_t>(std::ceil(spanT1_ / binS - 1e-9)) - 1;
      last = std::max(first, last);
      have = true;
   }
   if (!cells.empty())
   {
      first = have ? std::min(first, cells.front().bin) : cells.front().bin;
      last = have ? std::max(last, cells.back().bin) : cells.back().bin;
   }
   const auto fail = [&](const std::string& why) {
      stackNote_ = why;
      Refuse();
      return false;
   };
#if defined(__EMSCRIPTEN__)
   const double kMaxPages = 1.0e6, kMaxRaw = 4.0e9;
#else
   const double kMaxPages = 4.0e6, kMaxRaw = 6.4e10;
#endif
   const uint64_t px = static_cast<uint64_t>(width) * height;
   if (px == 0)
      return fail("no sensor size");
   const int64_t nPages = last - first + 1;
   if (static_cast<double>(nPages) > kMaxPages)
   {
      char b[200];
      std::snprintf(b, sizeof b, "%.3g bins of %g ms are more than a stack of at most %.3g images: use larger bins or record fewer frames",
                    static_cast<double>(nPages), opt.binMs, kMaxPages);
      return fail(b);
   }
   struct Item { int64_t bin; size_t a, b; };
   std::vector<Item> items;
   uint32_t maxN = 0;
   for (size_t i = 0; i < cells.size();)
   {
      size_t j = i;
      while (j < cells.size() && cells[j].bin == cells[i].bin)
         maxN = std::max(maxN, cells[j].n), ++j;
      items.push_back({ cells[i].bin, i, j });
      i = j;
   }
   // pageItem[k]: the item that holds page k; the empty pages share one (the first empty page's)
   std::vector<int64_t> pageItem(static_cast<size_t>(nPages), -1);
   for (size_t w = 0; w < items.size(); ++w)
      pageItem[static_cast<size_t>(items[w].bin - first)] = static_cast<int64_t>(w);
   int64_t firstEmpty = -1;
   for (int64_t k = 0; k < nPages; ++k)
      if (pageItem[static_cast<size_t>(k)] < 0)
      {
         firstEmpty = k;
         break;
      }
   if (firstEmpty >= 0)
   {
      pageItem[static_cast<size_t>(firstEmpty)] = static_cast<int64_t>(items.size());
      items.push_back({ first + firstEmpty, 0, 0 });
   }
   const int bits = maxN <= 255 ? 8 : maxN <= 65535 ? 16 : 32;   // 32: float (counts exact to 2^24)
   const size_t bytes = static_cast<size_t>(px) * (bits / 8);
   if (static_cast<double>(items.size()) * static_cast<double>(bytes) > kMaxRaw)
   {
      char b[200];
      std::snprintf(b, sizeof b, "the %.3g bins with photons (%u x %u px each) are more than %.3g GB of images: use larger bins, "
                    "a smaller field or fewer frames", static_cast<double>(items.size()), width, height, kMaxRaw / 1e9);
      return fail(b);
   }
   std::vector<std::string> planes(items.size());
   ParallelFor(static_cast<unsigned>(items.size()), [&](unsigned i) {
      thread_local std::vector<unsigned char> q;
      q.assign(bytes, 0);
      for (size_t j = items[i].a; j < items[i].b; ++j)
      {
         const size_t at = static_cast<size_t>(cells[j].yx >> 16) * width + (cells[j].yx & 0xFFFF);
         if (at >= px)
            continue;
         const uint32_t n = cells[j].n;
         if (bits == 8)
            q[at] = static_cast<unsigned char>(n);
         else if (bits == 16)
         {
            q[2 * at] = static_cast<unsigned char>(n & 255);
            q[2 * at + 1] = static_cast<unsigned char>(n >> 8);
         }
         else
         {
            const float f = static_cast<float>(n);
            std::memcpy(&q[4 * at], &f, 4);
         }
      }
      vox::Deflate(q.data(), q.size(), planes[i]);
   });
   std::vector<uint64_t> sizes(static_cast<size_t>(nPages));
   std::vector<int64_t> sameAs(static_cast<size_t>(nPages), -1);
   for (int64_t k = 0; k < nPages; ++k)
   {
      int64_t& it = pageItem[static_cast<size_t>(k)];
      if (it < 0)
      {
         it = pageItem[static_cast<size_t>(firstEmpty)];
         sameAs[static_cast<size_t>(k)] = firstEmpty;
      }
      sizes[static_cast<size_t>(k)] = planes[static_cast<size_t>(it)].size();
   }
   std::string desc = "ImageJ=1.11a\nimages=" + std::to_string(nPages) + "\nframes=" + std::to_string(nPages) + "\n";
   char b[400];
   if (pixelUm > 0)
      desc += "unit=micron\n";
   std::snprintf(b, sizeof b, "finterval=%.9g\nloop=false\nmin=0\nmax=%u\n", binS, bits == 8 ? 255u : bits == 16 ? 65535u : maxN);
   desc += b;
   desc += "insiliscope.value=detected photons per time bin and pixel (the sources summed)\n";
   std::snprintf(b, sizeof b, "insiliscope.bin-ms=%.9g\ninsiliscope.first-bin=%lld\ninsiliscope.t0-s=%.9g\ninsiliscope.bins=%lld\n",
                 opt.binMs, static_cast<long long>(first), static_cast<double>(first) * binS, static_cast<long long>(nPages));
   desc += b;
   if (pixelUm > 0)
   {
      std::snprintf(b, sizeof b, "insiliscope.pixel-um=%.9g\n", pixelUm);
      desc += b;
   }
   desc += "insiliscope.sources=";
   {
      bool any = false;
      for (int k = 0; k < PhotonSourceCount; ++k)
         if (opt.sources[k])
         {
            desc += std::string(any ? "," : "") + PhotonSourceName(k);
            any = true;
         }
   }
   desc += "\n";
   const vox::TiffLayout lay = vox::LayoutTiff(sizes, &sameAs, width, height, bits, pixelUm > 0 ? 1.0 / pixelUm : 1.0, desc, {}, 8);
   if (!lay.error.empty())
   {
      std::snprintf(b, sizeof b, "the stack of %lld images would pass a TIFF's 4 GB: use larger bins, a smaller field or fewer frames",
                    static_cast<long long>(nPages));
      return fail(b);
   }
   stack_ = lay.head;
   for (int64_t k = 0; k < nPages; ++k)
      if (sameAs[static_cast<size_t>(k)] < 0)
         stack_ += planes[static_cast<size_t>(pageItem[static_cast<size_t>(k)])];
   stack_.resize(static_cast<size_t>(lay.first), '\0');
   stack_ += lay.ifd;
   stackPages_ = nPages;
   stackFirst_ = first;
   stackBits_ = bits;
   return true;
}

namespace {
void WriteNpz(const std::vector<Column>& cols, int64_t rows,
              const std::function<void(const std::string&, std::string&)>& fill,
              const std::function<void(std::string&&)>& part);
}

void PhotonSink::Write(const std::function<void(std::string&&)>& part) const
{
   if (opt.binMs > 0)
   {
      // the stack Prepare made, in one part (a TIFF's planes are not in rows)
      if (!stack_.empty())
         part(std::move(stack_));
      std::string().swap(stack_);
      stackBuilt_ = false;
      return;
   }
   Sort();
   const std::vector<Column> cols = ColumnsOf(opt);
   const int64_t rows = Total();
   const std::string name = FileName();
   // every photon in order, handed to f; flush() between parts of kRowsPerPart
   auto each = [&](const std::function<void(const Photon&)>& f, const std::function<void()>& flush) {
      size_t k = 0;
      for (const std::vector<Photon>& fr : frames_)
         for (const Photon& p : fr)
         {
            f(p);
            if (++k % kRowsPerPart == 0)
               flush();
         }
      flush();
   };
   if (name == "photons.csv")
   {
      std::string s = "t_s,x_px,y_px";
      if (opt.subPixel)
         s += ",x_sub_px,y_sub_px";
      if (opt.withSource)
         s += ",source";
      if (opt.withId)
         s += ",id";
      if (opt.withWavelength)
         s += ",wavelength_nm";
      s += "\n";
      each([&](const Photon& p) {
         {
            // seconds with 12 decimals (ps): whole seconds, then the fraction as an integer (AppendCsvNumber's formats
            // hold one digit of precision)
            double whole = std::floor(std::fabs(p.t));
            long long frac = std::llround((std::fabs(p.t) - whole) * 1e12);
            if (frac >= 1000000000000LL)
            {
               frac -= 1000000000000LL;
               whole += 1;
            }
            char tb[48];
            std::snprintf(tb, sizeof tb, "%s%.0f.%012lld", p.t < 0 ? "-" : "", whole, frac);
            s += tb;
         }
         s += ',';
         s += std::to_string(static_cast<long>(std::floor(static_cast<double>(p.x) + 0.5)));
         s += ',';
         s += std::to_string(static_cast<long>(std::floor(static_cast<double>(p.y) + 0.5)));
         if (opt.subPixel)
         {
            s += ',';
            AppendCsvNumber(s, p.x, "%.4f");
            s += ',';
            AppendCsvNumber(s, p.y, "%.4f");
         }
         if (opt.withSource)
         {
            s += ',';
            s += PhotonSourceName(p.source);
         }
         if (opt.withId)
         {
            s += ',';
            s += std::to_string(p.id);
         }
         if (opt.withWavelength)
         {
            s += ',';
            if (p.nm64)
               AppendCsvNumber(s, p.nm64 / 64.0, "%.2f");
         }
         s += '\n';
      }, [&]() {
         if (!s.empty())
            part(std::move(s));
         s.clear();
      });
      return;
   }
   if (name == "photons.npy")
   {
      std::string descr = "[";
      for (size_t c = 0; c < cols.size(); ++c)
         descr += std::string(c ? ", " : "") + "('" + cols[c].name + "', '" + cols[c].descr + "')";
      descr += "]";
      std::string s = NpyHeader(descr, rows);
      each([&](const Photon& p) {
         for (const Column& c : cols)
            PutColumn(s, p, c.name);
      }, [&]() {
         if (!s.empty())
            part(std::move(s));
         s.clear();
      });
      return;
   }
   WriteNpz(cols, rows, [&](const std::string& cname, std::string& raw) {
      for (const std::vector<Photon>& fr : frames_)
         for (const Photon& p : fr)
            PutColumn(raw, p, cname);
   }, part);
}

namespace {

// .npz: a zip of one .npy per column (numpy.load gives them by name), each deflated when that is smaller; fill appends
// a column's rows to its raw bytes.
void WriteNpz(const std::vector<Column>& cols, int64_t rows,
              const std::function<void(const std::string&, std::string&)>& fill,
              const std::function<void(std::string&&)>& part)
{
   struct Entry { std::string name; uint32_t crc, packed, size, at; uint16_t method; };
   std::vector<Entry> entries;
   uint64_t at = 0;
   for (const Column& c : cols)
   {
      std::string raw = NpyHeader(std::string("'") + c.descr + "'", rows);
      raw.reserve(raw.size() + static_cast<size_t>(rows) * c.bytes);
      const std::string cname = c.name;
      fill(cname, raw);
      Entry e;
      e.name = cname + ".npy";
      e.crc = Crc32(reinterpret_cast<const unsigned char*>(raw.data()), raw.size());
      e.size = static_cast<uint32_t>(raw.size());
      e.at = static_cast<uint32_t>(at);
      std::string z;
      vox::Deflate(reinterpret_cast<const unsigned char*>(raw.data()), raw.size(), z);
      // (a zlib stream: 2 bytes of header and 4 of Adler-32 around the raw deflate data a zip holds)
      const bool packed = z.size() > 6 && z.size() - 6 < raw.size();
      e.method = packed ? 8 : 0;
      e.packed = packed ? static_cast<uint32_t>(z.size() - 6) : e.size;
      std::string s;
      Put<uint32_t>(s, 0x04034b50u);
      Put<uint16_t>(s, 20);
      Put<uint16_t>(s, 0);
      Put<uint16_t>(s, e.method);
      Put<uint16_t>(s, 0);
      Put<uint16_t>(s, 0x21);   // 1980-01-01
      Put<uint32_t>(s, e.crc);
      Put<uint32_t>(s, e.packed);
      Put<uint32_t>(s, e.size);
      Put<uint16_t>(s, static_cast<uint16_t>(e.name.size()));
      Put<uint16_t>(s, 0);
      s += e.name;
      if (packed)
      {
         std::string().swap(raw);
         s.append(z, 2, z.size() - 6);
      }
      else
         s += raw;
      at += s.size();
      entries.push_back(e);
      part(std::move(s));
   }
   std::string cd;
   for (const Entry& e : entries)
   {
      Put<uint32_t>(cd, 0x02014b50u);
      Put<uint16_t>(cd, 20);
      Put<uint16_t>(cd, 20);
      Put<uint16_t>(cd, 0);
      Put<uint16_t>(cd, e.method);
      Put<uint16_t>(cd, 0);
      Put<uint16_t>(cd, 0x21);
      Put<uint32_t>(cd, e.crc);
      Put<uint32_t>(cd, e.packed);
      Put<uint32_t>(cd, e.size);
      Put<uint16_t>(cd, static_cast<uint16_t>(e.name.size()));
      Put<uint16_t>(cd, 0);
      Put<uint16_t>(cd, 0);
      Put<uint16_t>(cd, 0);
      Put<uint16_t>(cd, 0);
      Put<uint32_t>(cd, 0);
      Put<uint32_t>(cd, e.at);
      cd += e.name;
   }
   const uint32_t cdSize = static_cast<uint32_t>(cd.size());
   Put<uint32_t>(cd, 0x06054b50u);
   Put<uint16_t>(cd, 0);
   Put<uint16_t>(cd, 0);
   Put<uint16_t>(cd, static_cast<uint16_t>(entries.size()));
   Put<uint16_t>(cd, static_cast<uint16_t>(entries.size()));
   Put<uint32_t>(cd, cdSize);
   Put<uint32_t>(cd, static_cast<uint32_t>(at));
   Put<uint16_t>(cd, 0);
   part(std::move(cd));
}

} // namespace

std::string PhotonSink::Readme() const
{
   char b[600];
   std::string s;
   if (refused)
   {
      double all = 0;
      for (double e : expected)
         all += e;
      if (opt.binMs > 0 && !stackNote_.empty())
      {
         s = "photons            NOT WRITTEN: " + stackNote_ + ".\n";
         return s;
      }
      if (opt.binMs > 0)
         std::snprintf(b, sizeof b, "photons            NOT WRITTEN: more than %lld cells (bins and pixels with a photon; the limit). "
                       "Up to frame %ld of %ld the counts asked for ~%.3g photons:", static_cast<long long>(opt.maxPhotons),
                       framesSeen, framesOf, all);
      else
         std::snprintf(b, sizeof b, "photons            NOT WRITTEN: more than %lld photons (the limit). Up to frame %ld of %ld the "
                       "list asked for ~%.3g photons:", static_cast<long long>(opt.maxPhotons), framesSeen, framesOf, all);
      s = b;
      for (int k = 0; k < PhotonSourceCount; ++k)
         if (expected[k] > 0)
         {
            std::snprintf(b, sizeof b, " %s %.3g", PhotonSourceName(k), expected[k]);
            s += b;
         }
      s += opt.binMs > 0 ? ". Use larger bins, leave a source out (the background alone fills every pixel of every bin), record fewer "
                           "frames or a smaller field, or raise the limit.\n"
                         : ". Leave a source out, record fewer frames or a smaller field, or raise the limit.\n";
      return s;
   }
   const std::string name = FileName();
   if (opt.binMs > 0)
      std::snprintf(b, sizeof b, "%-18s single photon arrivals counted in time bins of %g ms: %lld images of %u x %u px, "
                    "%lld photons at the sensor:", name.c_str(), opt.binMs, static_cast<long long>(stackPages_), width, height,
                    static_cast<long long>(Total()));
   else
      std::snprintf(b, sizeof b, "%-18s single photon arrivals on the sensor (before its quantum efficiency), %lld photons in time order:",
                    name.c_str(), static_cast<long long>(Total()));
   s = b;
   for (int k = 0; k < PhotonSourceCount; ++k)
      if (opt.sources[k])
      {
         std::snprintf(b, sizeof b, " %s %lld", PhotonSourceName(k), static_cast<long long>(count[k]));
         s += b;
      }
   if (opt.binMs > 0)
   {
      char t0[220];
      std::snprintf(t0, sizeof t0, ".\n"
           "                   A stack, one image per bin (a pixel's value is its photons in the bin, the sources summed;\n"
           "                   %d-bit, deflated). Image k covers the sample's time [t0 + k x %g ms, t0 + (k + 1) x %g ms), t0 = %.9g s\n"
           "                   (bin number %lld: bins count from the sample's time 0). The bin size and t0 are in the file's\n"
           "                   description (ImageJ's finterval, insiliscope.bin-ms, insiliscope.t0-s)",
           stackBits_, opt.binMs, opt.binMs, static_cast<double>(stackFirst_) * opt.binMs * 1e-3, static_cast<long long>(stackFirst_));
      s += t0;
   }
   else
   {
   s += ".\n"
        "                   t: the sample's time in s (frames.csv's t; a frame lasts its exposure); x, y: the pixel\n"
        "                   (0, 0 = the image's top-left pixel)";
   if (opt.subPixel)
      s += "; x_sub, y_sub: the landing point in pixels (an integer = a\n                   pixel's centre)";
   if (opt.withSource)
      s += "; source: 0 dye, 1 bead, 2 background (imager, slide)";
   if (opt.withId)
      s += "; id: the dye's id as in the other tables (0: no single emitter)";
   if (opt.withWavelength)
      s += "; wavelength_nm: drawn from the source's spectrum at the sensor\n                   (emission x dichroic x "
           "emission filter; 0: none)";
   }
   s += ".\n"
        "                   A random draw of its own of the light the frames show (not the movie's shot noise).\n";
   if (opt.antibunch)
      s += "                   A dye emits one photon per cycle of excitation and decay (its fluorescence lifetime):\n"
           "                   its photons are antibunched and its rate saturates; beads and background are Poisson.\n"
           "                   The camera's dark counts are electrons made in the sensor, not photons: they are not here.\n";
   else
      s += "                   Every source is Poisson (the dyes' single-photon cycle is off).\n";
   if (opt.binMs > 0)
      s += "                   python: tifffile.imread('photon_bins.tif') is (bins, height, width).\n";
   else if (name == "photons.npy")
      s += "                   numpy: a = numpy.load('photons.npy'); a['t'], a['x'], a['y'].\n";
   else if (name == "photons.npz")
      s += "                   numpy: a = numpy.load('photons.npz'); a['t'], a['x'], a['y'].\n";
   if (saturated > 0 && expected[PhotonDye] > 0)
   {
      std::snprintf(b, sizeof b, "                   The dyes' cycle gives %.3g %% fewer photons than the frames' expected values.\n",
                    100 * saturated / expected[PhotonDye]);
      s += b;
   }
   return s;
}

// ---- per-pixel light ----

namespace {
void PixelDraw(const PhotonSink& sink, double mean, unsigned col, unsigned row, unsigned W, unsigned rowY0, uint32_t seed,
               uint32_t frame, double t0, double exp, PhotonSource s, const WavelengthSampler* colour,
               std::vector<Photon>& out)
{
   if (!(mean > 0))
      return;
   PhotonRng u(seed, frame, (row + rowY0) * W + col);
   const long n = static_cast<long>(PhotonPoisson(mean, u));
   for (long i = 0; i < n; ++i)
   {
      const double t = t0 + exp * u.Uniform();
      const double x = col + u.Uniform() - 0.5, y = row + u.Uniform() - 0.5;
      const double uw = u.Uniform();
      sink.Add(out, t, x, y, rowY0, s, 0, colour ? colour->Draw(uw) : 0);
   }
}
} // namespace

void PixelPhotons(const PhotonSink& sink, const float* image, unsigned W, unsigned row0, unsigned row1, unsigned rowY0,
                  uint32_t seed, uint32_t frame, uint32_t salt, double t0, double exp, double scale, PhotonSource s,
                  const WavelengthSampler* colour, std::vector<Photon>& out)
{
   const uint32_t sd = seed ^ (salt * 0x9E3779B9u);
   for (unsigned row = row0; row < row1; ++row)
      for (unsigned col = 0; col < W; ++col)
         PixelDraw(sink, static_cast<double>(image[static_cast<size_t>(row) * W + col]) * scale, col, row, W, rowY0, sd,
                   frame, t0, exp, s, colour, out);
}

void FlatPhotons(const PhotonSink& sink, double mean, unsigned W, unsigned row0, unsigned row1, unsigned rowY0,
                 uint32_t seed, uint32_t frame, uint32_t salt, double t0, double exp, PhotonSource s,
                 std::vector<Photon>& out)
{
   const uint32_t sd = seed ^ (salt * 0x9E3779B9u);
   for (unsigned row = row0; row < row1; ++row)
      for (unsigned col = 0; col < W; ++col)
         PixelDraw(sink, mean, col, row, W, rowY0, sd, frame, t0, exp, s, nullptr, out);
}

} // namespace sim
