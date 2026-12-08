#include "imaging/PsfKernelCache.h"
#include "imaging/KernelSplat.h"
#include "base/FftRadix2.h"
#include "imaging/jvm/JvmPsf.h"
#include "imaging/SplatKernel.h"
#include "imaging/ZernikePsf.h"
#include "base/MemoryReport.h"
#include "base/Parallel.h"
#include "base/Timing.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iomanip>
#include <memory>
#include <mutex>
#include <sstream>
#include <thread>
#if !defined(__EMSCRIPTEN__)
#include <filesystem>
#include <fstream>
#endif

namespace sim {

namespace {

// Everything the computed planes depend on: the request minus interpMode
// (copied into the cache, not used to compute it) and javaHome (only picks
// the JVM, which is created once per process).
bool SameKernel(const PsfGeneratorRequest& a, const PsfGeneratorRequest& b)
{
   return a.model == b.model && a.wavelengthNm == b.wavelengthNm && a.na == b.na &&
          a.immersionIndex == b.immersionIndex && a.sampleIndex == b.sampleIndex &&
          a.workingDistanceUm == b.workingDistanceUm && a.sampleDepthNm == b.sampleDepthNm &&
          a.pixelSizeNm == b.pixelSizeNm && a.zernikeCoefficients == b.zernikeCoefficients &&
          a.maskType == b.maskType && a.maskModes == b.maskModes && a.maskWaist == b.maskWaist &&
          a.oversampling == b.oversampling && a.kernelHalfWidthPx == b.kernelHalfWidthPx && a.nz == b.nz &&
          a.zStepNm == b.zStepNm && a.pupilSamples == b.pupilSamples;
}

// ---- the opt-in disk store of the last kernel (SetPsfKernelDiskCacheDir) ----
std::mutex g_psfDiskMutex;
std::string g_psfDiskDir;
#if !defined(__EMSCRIPTEN__)
constexpr char kPsfFileMagic[8] = { 'I', 'S', 'C', 'P', 'S', 'F', '0', '1' };
// Bump when the kernel computation changes (ZernikePsf.cpp, the JVM models'
// request mapping): planes stored by an older version are not taken.
constexpr const char* kPsfKernelCodeVersion = "2026-10-07";   // the pupil grid follows the window
constexpr double kPsfDiskMaxBytes = 512.0 * 1024 * 1024;

uint64_t FnvMix(uint64_t h, const void* data, size_t n)
{
   const unsigned char* b = static_cast<const unsigned char*>(data);
   for (size_t i = 0; i < n; i++)
   {
      h ^= b[i];
      h *= 1099511628211ull;
   }
   return h;
}

// The request as SameKernel compares it, plus the code version.
uint64_t KernelFingerprint(const PsfGeneratorRequest& r)
{
   uint64_t h = 14695981039346656037ull;
   h = FnvMix(h, kPsfKernelCodeVersion, std::strlen(kPsfKernelCodeVersion));
   const int32_t ints[7] = { static_cast<int32_t>(r.model), static_cast<int32_t>(r.maskType), r.maskModes,
                             r.oversampling, r.kernelHalfWidthPx, r.nz, r.pupilSamples };
   h = FnvMix(h, ints, sizeof ints);
   const double dbls[9] = { r.wavelengthNm, r.na, r.immersionIndex, r.sampleIndex, r.workingDistanceUm,
                            r.sampleDepthNm, r.pixelSizeNm, r.maskWaist, r.zStepNm };
   h = FnvMix(h, dbls, sizeof dbls);
   h = FnvMix(h, r.zernikeCoefficients.data(), r.zernikeCoefficients.size());
   return h;
}

std::filesystem::path PsfDiskPath()
{
   std::lock_guard<std::mutex> g(g_psfDiskMutex);
   if (g_psfDiskDir.empty())
      return std::filesystem::path();
   return std::filesystem::u8path(g_psfDiskDir) / "psf_kernel.bin";
}
#endif

bool LoadKernelFromDisk(const PsfGeneratorRequest& req, PsfKernelCache& out)
{
#if defined(__EMSCRIPTEN__)
   (void)req; (void)out;
   return false;
#else
   namespace fs = std::filesystem;
   const fs::path path = PsfDiskPath();
   if (path.empty())
      return false;
   std::ifstream in(path, std::ios::binary);
   if (!in)
      return false;
   char magic[8];
   uint64_t fp = 0;
   int32_t geom[5] = { 0, 0, 0, 0, 0 };   // oversampling, halfWidthOversampled, sizeOversampled, nz, blockSumWidth
   double zStepNm = 0.0;
   in.read(magic, 8);
   in.read(reinterpret_cast<char*>(&fp), 8);
   in.read(reinterpret_cast<char*>(geom), sizeof geom);
   in.read(reinterpret_cast<char*>(&zStepNm), 8);
   if (!in || std::memcmp(magic, kPsfFileMagic, 8) != 0 || fp != KernelFingerprint(req))
      return false;
   const int os = geom[0], half = geom[1], size = geom[2], nz = geom[3], bw = geom[4];
   if (os < 1 || os > 64 || half < 0 || size != 2 * half + 1 || size > 8192 || nz < 1 || nz > 4096 || bw != size + os - 1)
      return false;
   PsfKernelPlanes d;
   d.planes.assign(static_cast<size_t>(nz), std::vector<float>());
   for (int z = 0; z < nz; z++)
   {
      d.planes[z].resize(static_cast<size_t>(size) * size);
      in.read(reinterpret_cast<char*>(d.planes[z].data()), static_cast<std::streamsize>(d.planes[z].size() * sizeof(float)));
      if (!in)
         return false;
   }
   out = PsfKernelCache();
   out.oversampling = os;
   out.halfWidthOversampled = half;
   out.sizeOversampled = size;
   out.nz = nz;
   out.zStepNm = zStepNm;
   out.interpMode = req.interpMode;
   out.blockSumWidth = bw;
   out.SetData(std::move(d));
   out.valid = true;
   return true;
#endif
}

void SaveKernelToDisk(const PsfGeneratorRequest& req, const PsfKernelCache& c)
{
#if defined(__EMSCRIPTEN__)
   (void)req; (void)c;
#else
   namespace fs = std::filesystem;
   const fs::path path = PsfDiskPath();
   if (path.empty() || !c.valid || c.Planes().empty())
      return;
   const double bytes = static_cast<double>(c.nz) * c.sizeOversampled * c.sizeOversampled * sizeof(float);
   if (bytes > kPsfDiskMaxBytes)
      return;
   std::error_code ec;
   fs::create_directories(path.parent_path(), ec);
   const fs::path tmp = path.string() + ".tmp";
   {
      std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
      if (!out)
         return;
      const uint64_t fp = KernelFingerprint(req);
      const int32_t geom[5] = { c.oversampling, c.halfWidthOversampled, c.sizeOversampled, c.nz, c.blockSumWidth };
      out.write(kPsfFileMagic, 8);
      out.write(reinterpret_cast<const char*>(&fp), 8);
      out.write(reinterpret_cast<const char*>(geom), sizeof geom);
      out.write(reinterpret_cast<const char*>(&c.zStepNm), 8);
      for (const std::vector<float>& plane : c.Planes())
         out.write(reinterpret_cast<const char*>(plane.data()), static_cast<std::streamsize>(plane.size() * sizeof(float)));
      if (!out)
         return;
   }
   fs::rename(tmp, path, ec);
   if (ec)
      fs::remove(tmp, ec);
#endif
}

// The last few kernels computed in this process: a live-mode config change
// or a new stack that leaves the PSF parameters alone (exposure, gain,
// seed, ...) gets the kernel it would recompute. inFlight: the requests
// being computed right now (a second requester waits for the first).
struct KernelMemo
{
   std::mutex mutex;
   std::condition_variable cv;
   std::vector<std::pair<PsfGeneratorRequest, std::shared_ptr<const PsfKernelCache>>> entries; // most recent first
   std::vector<PsfGeneratorRequest> inFlight;
};

KernelMemo& Memo()
{
   static KernelMemo* memo = new KernelMemo(); // never destroyed (DLL unload order)
   return *memo;
}

// Kernels the memo keeps (SetPsfKernelMemoEntries; >= 2).
std::atomic<size_t> g_kernelMemoEntries{2};

// GibsonLanniZernike: the C++ port (ZernikePsf.cpp; the Java class stays as
// its reference). RichardsWolf / GibsonLanni: the JVM, Windows only.
bool ComputePsfKernelCacheUncached(const PsfGeneratorRequest& req, PsfKernelCache& outCache, std::string& outError,
                                   const std::function<void(const std::string&)>& logCallback)
{
   if (req.model == PsfModelKind::GibsonLanniZernike)
   {
      const auto startTime = std::chrono::steady_clock::now();
      if (logCallback)
      {
         std::ostringstream msg;
         msg << "PSF: computing the GibsonLanniZernike kernel (C++, " << (2 * std::max(1, req.kernelHalfWidthPx) * std::max(1, req.oversampling) + 1)
             << " px square, " << std::max(3, req.nz) << " Z planes)...";
         logCallback(msg.str());
      }
      if (!BuildZernikePsfKernelCache(req, outCache, outError))
         return false;
      if (logCallback)
      {
         const double elapsedS = std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count();
         std::ostringstream msg;
         msg << "PSF: GibsonLanniZernike kernel finished in " << std::fixed << std::setprecision(2) << elapsedS << "s";
         logCallback(msg.str());
      }
      return true;
   }
#ifdef _WIN32
   return ComputePsfKernelCacheJvm(req, outCache, outError, logCallback);
#else
   (void)logCallback;
   outCache = PsfKernelCache();
   outError = "The RichardsWolf/GibsonLanni models need the embedded PSFGenerator JVM bridge, only implemented for Windows.";
   return false;
#endif
}

} // namespace

bool PsfRequestsSameKernel(const PsfGeneratorRequest& a, const PsfGeneratorRequest& b)
{
   return SameKernel(a, b);
}

void SetPsfKernelMemoEntries(size_t n)
{
   g_kernelMemoEntries.store(std::max<size_t>(2, n));
}

void SetPsfKernelDiskCacheDir(const std::string& dir)
{
   std::lock_guard<std::mutex> g(g_psfDiskMutex);
   g_psfDiskDir = dir;
}

std::string PsfKernelDiskCacheDir()
{
   std::lock_guard<std::mutex> g(g_psfDiskMutex);
   return g_psfDiskDir;
}

bool ComputePsfKernelCache(const PsfGeneratorRequest& req, PsfKernelCache& outCache, std::string& outError,
                            const std::function<void(const std::string&)>& logCallback)
{
   outError.clear();
   const auto tStart = TimingClock::now();
   KernelMemo& m = Memo();
   {
      std::unique_lock<std::mutex> g(m.mutex);
      for (;;)
      {
         bool hit = false;
         for (size_t i = 0; i < m.entries.size() && !hit; ++i)
         {
            if (!SameKernel(m.entries[i].first, req))
               continue;
            outCache = *m.entries[i].second;
            outCache.interpMode = req.interpMode;
            std::rotate(m.entries.begin(), m.entries.begin() + i, m.entries.begin() + i + 1);
            hit = true;
         }
         if (hit)
         {
            if (logCallback)
               logCallback("PSF: kernel unchanged, reusing the one already computed.");
            TimingLog("psf.memo-hit", TimingSince(tStart));
            return true;
         }
         // Another thread is computing this very kernel (the adapter's
         // start-up preload and its live loop, or two stacks): wait for it
         // and take its memo entry instead of computing a second time.
         bool busy = false;
         for (const PsfGeneratorRequest& r : m.inFlight)
            busy = busy || SameKernel(r, req);
         if (!busy)
            break;
         m.cv.wait(g);
      }
      m.inFlight.push_back(req);
   }
   struct InFlightGuard
   {
      KernelMemo& m;
      const PsfGeneratorRequest& req;
      ~InFlightGuard()
      {
         std::lock_guard<std::mutex> g(m.mutex);
         for (auto it = m.inFlight.begin(); it != m.inFlight.end(); ++it)
            if (SameKernel(*it, req)) { m.inFlight.erase(it); break; }
         m.cv.notify_all();
      }
   } inFlight{ m, req };
   if (LoadKernelFromDisk(req, outCache))
   {
      if (logCallback)
         logCallback("PSF: kernel read from the disk cache (" + PsfKernelDiskCacheDir() + ").");
      TimingLog("psf.disk-hit", TimingSince(tStart));
   }
   else
   {
      if (!ComputePsfKernelCacheUncached(req, outCache, outError, logCallback))
         return false;
      TimingLog("psf.compute", TimingSince(tStart));
      const auto tDisk = TimingClock::now();
      SaveKernelToDisk(req, outCache);
      TimingLog("psf.disk-store", TimingSince(tDisk));
   }
   const auto tStore = TimingClock::now();
   std::lock_guard<std::mutex> g(m.mutex);
   m.entries.insert(m.entries.begin(), std::make_pair(req, std::make_shared<const PsfKernelCache>(outCache)));
   const size_t keep = g_kernelMemoEntries.load();
   if (m.entries.size() > keep)
      m.entries.resize(keep);
   TimingLog("psf.memo-store", TimingSince(tStore));
   return true;
}



void AddPsfStackMemory(MemoryReport& r, const PsfKernelCache& c)
{
   if (!c.data || !r.Once(c.data.get()))
      return;
   double planes = 0.0, sums = 0.0;
   for (const auto& p : c.data->planes)
      planes += VectorBytes(p);
   if (c.data->sums && c.data->sums->built.load())
   {
      for (const auto& p : c.data->sums->block)
         sums += VectorBytes(p);
      for (const auto& p : c.data->sums->poly)
         sums += VectorBytes(p);
   }
   r.Add("psf.planes", planes);
   r.Add("psf.splat-sums", sums);
}

void AddPsfKernelMemory(MemoryReport& r)
{
   KernelMemo& m = Memo();
   std::lock_guard<std::mutex> g(m.mutex);
   for (const auto& e : m.entries)
      if (e.second)
         AddPsfStackMemory(r, *e.second);
}

int PsfKernelHalfWidthPx(double halfWidthNm, double pixelSizeNm, double wavelengthNm, double na)
{
   int requested = static_cast<int>(std::lround(halfWidthNm / pixelSizeNm));
   requested = std::max(requested, 1);
   const double naSafe = na > 0.0 ? na : 0.01;
   const double rayleighRadiusNm = 0.61 * wavelengthNm / naSafe;
   int minHalf = static_cast<int>(std::ceil(3.0 * rayleighRadiusNm / pixelSizeNm));
   minHalf = std::min(std::max(minHalf, 2), 48);
   return std::max(requested, minHalf);
}

int CappedPsfOversampling(int oversampling, double pixelSizeNm, double maxSampleNm)
{
   oversampling = std::max(1, oversampling);
   if (!(maxSampleNm > 0.0) || !(pixelSizeNm > 0.0))
      return oversampling;
   // 1e-9: a pixel of exactly n x the cap takes n samples, not n + 1.
   const int need = static_cast<int>(std::ceil(pixelSizeNm / maxSampleNm - 1e-9));
   return std::min(oversampling, std::max(1, need));
}

namespace {

// Solves the n x n system A x = b by Gaussian elimination with partial
// pivoting (A, b copied). Returns false if A is (numerically) singular.
bool SolveLinear(std::vector<std::vector<double>> a, std::vector<double> b, std::vector<double>& x)
{
   const size_t n = b.size();
   for (size_t c = 0; c < n; ++c)
   {
      size_t piv = c;
      for (size_t r = c + 1; r < n; ++r)
         if (std::fabs(a[r][c]) > std::fabs(a[piv][c]))
            piv = r;
      if (!(std::fabs(a[piv][c]) > 1e-300))
         return false;
      std::swap(a[c], a[piv]);
      std::swap(b[c], b[piv]);
      for (size_t r = c + 1; r < n; ++r)
      {
         double f = a[r][c] / a[c][c];
         for (size_t k = c; k < n; ++k)
            a[r][k] -= f * a[c][k];
         b[r] -= f * b[c];
      }
   }
   x.assign(n, 0.0);
   for (size_t i = n; i-- > 0;)
   {
      double acc = b[i];
      for (size_t k = i + 1; k < n; ++k)
         acc -= a[i][k] * x[k];
      x[i] = acc / a[i][i];
   }
   return true;
}

struct CrlbPlane
{
   double zNm, xNm, yNm, zSigNm;
};

} // namespace

std::string DescribePsfCramerRao(const PsfKernelCache& cache, double photons, double bgPerPx, double cameraPxNm)
{
   if (!cache.valid || cache.nz < 3)
      return std::string();
   const int os = std::max(1, cache.oversampling);
   const int n = cache.sizeOversampled;
   const int bw = n / os, bh = n / os;
   if (bw < 5 || bh < 5)
      return std::string();

   // Camera-pixel PSF per plane, mass-normalized.
   std::vector<std::vector<double>> binned(static_cast<size_t>(cache.nz),
                                           std::vector<double>(static_cast<size_t>(bw) * bh, 0.0));
   for (int k = 0; k < cache.nz; ++k)
   {
      const std::vector<float>& s = cache.Planes()[static_cast<size_t>(k)];
      std::vector<double>& img = binned[static_cast<size_t>(k)];
      for (int y = 0; y < bh * os; ++y)
         for (int x = 0; x < bw * os; ++x)
            img[static_cast<size_t>(y / os) * bw + x / os] += s[static_cast<size_t>(y) * n + x];
      double sum = 0.0;
      for (double v : img)
         sum += v;
      if (sum > 0.0)
         for (double& v : img)
            v /= sum;
   }

   const double N = std::max(1.0, photons), bg = std::max(1e-6, bgPerPx), dz = cache.zStepNm;
   const int focus = cache.nz / 2;
   const double nan = std::nan("");
   std::vector<CrlbPlane> out;
   for (int k = 1; k < cache.nz - 1; ++k)
   {
      const std::vector<double>& p = binned[static_cast<size_t>(k)];
      const std::vector<double>& pz = binned[static_cast<size_t>(k + 1)];
      const std::vector<double>& pm = binned[static_cast<size_t>(k - 1)];
      std::vector<std::vector<double>> F(5, std::vector<double>(5, 0.0));
      for (int y = 1; y < bh - 1; ++y)
         for (int x = 1; x < bw - 1; ++x)
         {
            const size_t i = static_cast<size_t>(y) * bw + x;
            const double mu = N * p[i] + bg;
            if (!(mu > 0.0))
               continue;
            // d/dx of the MODEL is -N*dp/dx: moving the emitter right moves the pattern right.
            const double du[5] = {-N * (p[i + 1] - p[i - 1]) / 2.0, -N * (p[i + bw] - p[i - bw]) / 2.0, p[i], 1.0,
                                  N * (pz[i] - pm[i]) / (2.0 * dz)};
            for (int a = 0; a < 5; ++a)
               for (int b = a; b < 5; ++b)
               {
                  double v = du[a] * du[b] / mu;
                  F[a][b] += v;
                  if (b != a)
                     F[b][a] += v;
               }
         }
      std::vector<double> ex, ey, ez;
      bool okx = SolveLinear(F, {1, 0, 0, 0, 0}, ex);
      bool oky = SolveLinear(F, {0, 1, 0, 0, 0}, ey);
      bool okz = SolveLinear(F, {0, 0, 0, 0, 1}, ez);
      out.push_back({(k - focus) * dz, okx && ex[0] > 0 ? std::sqrt(ex[0]) * cameraPxNm : nan,
                     oky && ey[1] > 0 ? std::sqrt(ey[1]) * cameraPxNm : nan,
                     okz && ez[4] > 0 ? std::sqrt(ez[4]) : nan});
   }

   const CrlbPlane* best = nullptr;
   const CrlbPlane* atFocus = nullptr;
   for (const CrlbPlane& c : out)
   {
      if (!std::isfinite(c.zSigNm))
         continue;
      if (!best || c.zSigNm < best->zSigNm)
         best = &c;
      if (!atFocus || std::fabs(c.zNm) < std::fabs(atFocus->zNm))
         atFocus = &c;
   }
   if (!best)
      return std::string();

   // Widest contiguous span whose z bound stays within 3x the best -- quoting
   // only the best figure would flatter a PSF that is excellent in one plane
   // and blind everywhere else (which is exactly what an unaberrated PSF is).
   const double lim = 3.0 * best->zSigNm;
   int run = -1;
   bool haveSpan = false;
   double span0 = 0.0, span1 = 0.0;
   for (size_t i = 0; i <= out.size(); ++i)
   {
      bool ok = i < out.size() && std::isfinite(out[i].zSigNm) && out[i].zSigNm <= lim;
      if (ok && run < 0)
         run = static_cast<int>(i);
      if (!ok && run >= 0)
      {
         double z0 = out[static_cast<size_t>(run)].zNm, z1 = out[i - 1].zNm;
         if (!haveSpan || (z1 - z0) > (span1 - span0))
         {
            span0 = z0;
            span1 = z1;
            haveSpan = true;
         }
         run = -1;
      }
   }

   std::ostringstream msg;
   msg << std::fixed << std::setprecision(1) << "PSF depth information (Cramer-Rao bound at " << N << " photons, "
       << bg << " bg photons/px): best sigma_z " << best->zSigNm << " nm at z=" << std::setprecision(0) << best->zNm
       << " nm, " << std::setprecision(1) << atFocus->zSigNm << " nm at focus (lateral " << atFocus->xNm << " nm)";
   if (haveSpan)
      msg << std::setprecision(0) << ", staying within 3x of best over " << span0 << ".." << span1 << " nm";
   msg << ". No fitter can do better than this -- it is the yardstick, not a measurement of any fit.";
   return msg.str();
}

} // namespace sim
