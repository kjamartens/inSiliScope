#include "PsfGeneratorBridge.h"
#include "base/FftRadix2.h"
#include "JvmPsf.h"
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

int PsfKernelCache::NearestZIndex(double zUm, bool* outClamped) const
{
   if (outClamped)
      *outClamped = false;
   if (nz <= 1 || zStepNm <= 0.0)
      return 0;
   double idxF = zUm * 1000.0 / zStepNm + (nz - 1) / 2.0;
   int idx = static_cast<int>(std::lround(idxF));
   if (idx < 0)
   {
      idx = 0;
      if (outClamped)
         *outClamped = true;
   }
   if (idx >= nz)
   {
      idx = nz - 1;
      if (outClamped)
         *outClamped = true;
   }
   return idx;
}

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

std::vector<float> BuildBlockSums(const float* kernel, int n, int os)
{
   // Port of webSMLM's buildSummedKernel(): horizontal block sums per kernel
   // row, then vertical sums of those. B spans a in [-(os-1), n-1] (every
   // block that overlaps the kernel at all), stored with offset off = os-1.
   const int off = os - 1, bw = n + off;
   std::vector<double> hsum(static_cast<size_t>(bw) * n);
   for (int y = 0; y < n; ++y)
      for (int bi = 0; bi < bw; ++bi)
      {
         const int b = bi - off, x0 = std::max(0, b), x1 = std::min(n - 1, b + off);
         double acc = 0.0;
         for (int x = x0; x <= x1; ++x)
            acc += kernel[static_cast<size_t>(y) * n + x];
         hsum[static_cast<size_t>(y) * bw + bi] = acc;
      }
   std::vector<float> out(static_cast<size_t>(bw) * bw);
   for (int ai = 0; ai < bw; ++ai)
   {
      const int a = ai - off, y0 = std::max(0, a), y1 = std::min(n - 1, a + off);
      for (int bi = 0; bi < bw; ++bi)
      {
         double acc = 0.0;
         for (int y = y0; y <= y1; ++y)
            acc += hsum[static_cast<size_t>(y) * bw + bi];
         out[static_cast<size_t>(ai) * bw + bi] = static_cast<float>(acc);
      }
   }
   return out;
}

std::vector<float> BuildPolyphaseSums(const float* blockSums, int bw, int os)
{
   std::vector<float> out;
   if (bw <= 0 || os <= 0 || bw % os != 0)
      return out;
   const int qw = bw / os;
   out.resize(static_cast<size_t>(bw) * bw);
   for (int r = 0; r < bw; ++r)
   {
      const float* src = blockSums + static_cast<size_t>(r) * bw;
      float* dst = out.data() + static_cast<size_t>(r) * os * qw;
      for (int c = 0; c < bw; ++c)
         dst[static_cast<size_t>(c % os) * qw + c / os] = src[c];
   }
   return out;
}

const PsfKernelPlanes::SplatSums& PsfKernelPlanes::Sums() const
{
   std::call_once(sums->once, [&] {
      const auto t0 = TimingClock::now();
      const int os = std::max(1, oversampling), bw = blockSumWidth, n = bw - os + 1;
      const size_t nz = planes.size();
      const bool poly = bw > 0 && bw % os == 0;
      (poly ? sums->poly : sums->block).assign(nz, std::vector<float>());
      ParallelFor(static_cast<unsigned>(nz), [&](unsigned z) {
         std::vector<float> B = BuildBlockSums(planes[z].data(), n, os);
         if (poly)
            sums->poly[z] = BuildPolyphaseSums(B.data(), bw, os);
         else
            sums->block[z] = std::move(B);
      });
      sums->built = true;
      TimingLog("psf.block-sums", TimingSince(t0));
   });
   return *sums;
}

std::vector<float> BlockSumsView::RowMajor() const
{
   if (B)
      return std::vector<float>(B, B + static_cast<size_t>(bw) * bw);
   std::vector<float> out(P ? static_cast<size_t>(bw) * bw : 0);
   if (P)
      for (int r = 0; r < bw; ++r)
         for (int c = 0; c < bw; ++c)
            out[static_cast<size_t>(r) * bw + c] = At(r, c);
   return out;
}

BlockSumsView PsfKernelCache::BlockSums(int z) const
{
   BlockSumsView v;
   if (!data || z < 0 || static_cast<size_t>(z) >= data->planes.size())
      return v;
   const PsfKernelPlanes::SplatSums& s = data->Sums();
   v.bw = data->blockSumWidth;
   v.os = std::max(1, data->oversampling);
   v.qw = v.bw / v.os;
   if (!s.poly.empty())
      v.P = s.poly[static_cast<size_t>(z)].data();
   else
      v.B = s.block[static_cast<size_t>(z)].data();
   return v;
}

namespace {
std::atomic<uint64_t> g_kernelSerial{0};
} // namespace

void PsfKernelCache::SetData(PsfKernelPlanes&& d)
{
   d.serial = ++g_kernelSerial;
   d.oversampling = std::max(1, oversampling);
   d.blockSumWidth = blockSumWidth > 0 ? blockSumWidth : sizeOversampled + d.oversampling - 1;
   data = std::make_shared<const PsfKernelPlanes>(std::move(d));
}

namespace {

// The spans of PsfHaloSpans for one plane's block sums B (bw x bw). Camera
// pixel dx of a splat reads block-sum columns c0 + i, c0 = bx + dx*os + os-1,
// taps i < nTaps; over every sub-pixel position and interpolation (bx in
// [kc - os - 1, kc] with kc = halfOv, SplatSetup) that is
// [kc - 2 + dx*os, kc + os + 1 + dx*os]; rows likewise.
void HaloPlaneSpans(const BlockSumsView& B, int halfOv, int camRad, double thr, int16_t* lo, int16_t* hi,
                    long& kept, int32_t& radius2)
{
   const int n = 2 * camRad + 1, bw = B.bw, os = B.os;
   std::vector<float> colMax(static_cast<size_t>(bw) * n);   // [r][dx]: max over the pixel's columns
   std::vector<float> rowBuf(static_cast<size_t>(bw));
   for (int r = 0; r < bw; ++r)
   {
      for (int c = 0; c < bw; ++c)
         rowBuf[c] = B.At(r, c);
      const float* row = rowBuf.data();
      for (int dx = -camRad; dx <= camRad; ++dx)
      {
         const int c0 = std::max(0, halfOv - 2 + dx * os), c1 = std::min(bw - 1, halfOv + os + 1 + dx * os);
         float m = 0.0f;
         for (int c = c0; c <= c1; ++c)
            m = std::max(m, row[c]);
         colMax[static_cast<size_t>(r) * n + (dx + camRad)] = m;
      }
   }
   kept = 0;
   radius2 = -1;
   for (int dy = -camRad; dy <= camRad; ++dy)
   {
      const int r0 = std::max(0, halfOv - 2 + dy * os), r1 = std::min(bw - 1, halfOv + os + 1 + dy * os);
      int l = camRad + 1, h = -camRad - 1;
      for (int dx = -camRad; dx <= camRad; ++dx)
      {
         float m = 0.0f;
         for (int r = r0; r <= r1; ++r)
            m = std::max(m, colMax[static_cast<size_t>(r) * n + (dx + camRad)]);
         if (static_cast<double>(m) >= thr)
         {
            l = std::min(l, dx);
            h = std::max(h, dx);
         }
      }
      lo[dy + camRad] = static_cast<int16_t>(l);
      hi[dy + camRad] = static_cast<int16_t>(h);
      if (l <= h)
      {
         kept += h - l + 1;
         radius2 = std::max(radius2, dy * dy + std::max(l * l, h * h));
      }
   }
}

} // namespace

PsfKernelCache WithHaloCut(const PsfKernelCache& cache, double threshold)
{
   PsfKernelCache out = cache;
   out.halo.reset();
   const int os = std::max(1, cache.oversampling);
   const int camRad = cache.halfWidthOversampled / os;
   if (!(threshold > 0.0) || !cache.valid || cache.Planes().size() != static_cast<size_t>(cache.nz) ||
       camRad < 1 || camRad > 16000)
      return out;
   static std::mutex mutex;
   static std::vector<std::pair<std::pair<uint64_t, double>, std::shared_ptr<const PsfHaloSpans>>> memo;   // newest first
   const std::pair<uint64_t, double> key(cache.Serial(), threshold + 10.0 * static_cast<int>(cache.interpMode));
   {
      std::lock_guard<std::mutex> lock(mutex);
      for (const auto& e : memo)
         if (e.first == key)
         {
            out.halo = e.second;
            return out;
         }
   }
   auto h = std::make_shared<PsfHaloSpans>();
   h->threshold = threshold;
   h->camRad = camRad;
   h->nz = cache.nz;
   const size_t n = static_cast<size_t>(2 * camRad + 1);
   h->lo.assign(n * cache.nz, 0);
   h->hi.assign(n * cache.nz, 0);
   h->radius2.assign(static_cast<size_t>(cache.nz), -1);
   std::vector<long> kept(static_cast<size_t>(cache.nz), 0);
   // Catmull-Rom weights sum to at most 1.25 in absolute value per axis, so a
   // cubic (or Fourier-shifted) read can exceed the largest block sum it
   // reads by 1.25^2: the spans keep a margin for it.
   const double overshoot =
      cache.interpMode == PsfInterpMode::Cubic || cache.interpMode == PsfInterpMode::Fft ? 1.5625 : 1.0;
   cache.PrepareSplat();
   ParallelFor(static_cast<unsigned>(cache.nz), [&](unsigned z) {
      HaloPlaneSpans(cache.BlockSums(static_cast<int>(z)), cache.halfWidthOversampled, camRad,
                     threshold / overshoot, h->lo.data() + z * n, h->hi.data() + z * n, kept[z], h->radius2[z]);
   });
   double sum = 0.0;
   for (long k : kept)
      sum += static_cast<double>(k);
   h->keptFraction = sum / (static_cast<double>(n) * n * cache.nz);
   h->serial = ++g_kernelSerial;
   std::shared_ptr<const PsfHaloSpans> hc = h;
   {
      std::lock_guard<std::mutex> lock(mutex);
      memo.insert(memo.begin(), { key, hc });
      if (memo.size() > 8)
         memo.pop_back();
   }
   out.halo = hc;
   return out;
}

namespace {

// JS Math.round (ties toward +infinity), which webSMLM's splat uses.
double RoundHalfUp(double v)
{
   return std::floor(v + 0.5);
}

void CatmullRomWeights(double f, double* w)
{
   const double f2 = f * f, f3 = f2 * f;
   w[0] = -0.5 * f3 + f2 - 0.5 * f;
   w[1] = 1.5 * f3 - 2.5 * f2 + 1.0;
   w[2] = -1.5 * f3 + 2.0 * f2 + 0.5 * f;
   w[3] = 0.5 * f3 - 0.5 * f2;
}

// Shifts one zero-padded complex line (length N, first n entries live) by
// `shift` samples via the Fourier shift theorem: g(i) = f(i+shift), wrapped
// (k >= N/2 -> k-N) frequencies. phase[k] = exp(+2*pi*i*kk*shift/N) is
// precomputed by the caller (one table per axis), and so are the forward and
// inverse twiddles.
void FourierShiftLine(std::vector<double>& re, std::vector<double>& im, int N, const std::vector<double>& pc,
                      const std::vector<double>& ps, const FftTwiddles& fwd, const FftTwiddles& inv)
{
   Fft1d(re.data(), im.data(), fwd);
   for (int k = 0; k < N; ++k)
   {
      const double r = re[k], i = im[k];
      re[k] = r * pc[k] - i * ps[k];
      im[k] = r * ps[k] + i * pc[k];
   }
   Fft1d(re.data(), im.data(), inv);
   const double norm = 1.0 / N;
   for (int k = 0; k < N; ++k)
   {
      re[k] *= norm;
      im[k] *= norm;
   }
}

// Port of webSMLM's fftShiftKernelTile(): shifts a real n x n kernel tile by
// a continuous (shiftX, shiftY), in kernel-grid units, via the Fourier
// shift theorem on a zero-padded (>= 2x) buffer -- g(i) = f(i+shift),
// using wrapped (k >= N/2 -> k-N) frequencies. webSMLM does one N x N 2D
// FFT pair plus N^2 phase factors; the shift phase exp(i(kx sx + ky sy)) is
// separable, so this does the IDENTICAL linear operation as 1D shifts along
// every row and then every column (the intermediate kept complex, outputs
// outside the n x n tile never needed) -- the same result, ~N/n times less
// work and 2N instead of N^2 trig pairs. Still one transform per emitter,
// so Fft remains the slowest placement mode.
std::vector<float> FftShiftKernelTile(const float* kernel, int n, double shiftX, double shiftY, bool parallel)
{
   int N = 1;
   while (N < 2 * n)
      N <<= 1;
   const int half = N / 2;
   auto phaseTable = [&](double shift, std::vector<double>& pc, std::vector<double>& ps) {
      pc.resize(N);
      ps.resize(N);
      for (int k = 0; k < N; ++k)
      {
         const int kk = k < half ? k : k - N;
         const double ang = 2.0 * 3.14159265358979323846 * kk * shift / N;
         pc[k] = std::cos(ang);
         ps[k] = std::sin(ang);
      }
   };
   std::vector<double> xc, xs, yc, ys;
   phaseTable(shiftX, xc, xs);
   phaseTable(shiftY, yc, ys);
   static const FftTwiddles* cached[2] = {nullptr, nullptr};
   static std::mutex cachedMutex;
   const FftTwiddles *fwd, *inv;
   {
      // One pair per process for the current N (N depends only on the
      // kernel size); rebuilt, never freed while in use, when N changes.
      std::lock_guard<std::mutex> g(cachedMutex);
      static std::vector<std::unique_ptr<FftTwiddles>> keep;
      if (!cached[0] || cached[0]->n != N)
      {
         keep.emplace_back(new FftTwiddles(MakeTwiddles(N, -1)));
         cached[0] = keep.back().get();
         keep.emplace_back(new FftTwiddles(MakeTwiddles(N, 1)));
         cached[1] = keep.back().get();
      }
      fwd = cached[0];
      inv = cached[1];
   }
   // Lines are independent (each with its own buffers), so they run on any
   // number of threads with the same result.
   auto forLines = [&](const std::function<void(int, std::vector<double>&, std::vector<double>&)>& line) {
      if (!parallel)
      {
         std::vector<double> re(N), im(N);
         for (int k = 0; k < n; ++k)
            line(k, re, im);
         return;
      }
      const unsigned chunks = 16;
      ParallelFor(chunks, [&](unsigned c) {
         std::vector<double> re(N), im(N);
         for (int k = static_cast<int>(c * n / chunks); k < static_cast<int>((c + 1) * n / chunks); ++k)
            line(k, re, im);
      });
   };

   // Row pass: n rows, each zero-padded to N; keep the first n (complex) outputs.
   std::vector<double> midRe(static_cast<size_t>(n) * n), midIm(static_cast<size_t>(n) * n);
   forLines([&](int y, std::vector<double>& re, std::vector<double>& im) {
      std::fill(re.begin(), re.end(), 0.0);
      std::fill(im.begin(), im.end(), 0.0);
      for (int x = 0; x < n; ++x)
         re[x] = kernel[static_cast<size_t>(y) * n + x];
      FourierShiftLine(re, im, N, xc, xs, *fwd, *inv);
      for (int x = 0; x < n; ++x)
      {
         midRe[static_cast<size_t>(y) * n + x] = re[x];
         midIm[static_cast<size_t>(y) * n + x] = im[x];
      }
   });
   // Column pass on the complex intermediate; the real part is the answer.
   std::vector<float> out(static_cast<size_t>(n) * n);
   forLines([&](int x, std::vector<double>& re, std::vector<double>& im) {
      std::fill(re.begin(), re.end(), 0.0);
      std::fill(im.begin(), im.end(), 0.0);
      for (int y = 0; y < n; ++y)
      {
         re[y] = midRe[static_cast<size_t>(y) * n + x];
         im[y] = midIm[static_cast<size_t>(y) * n + x];
      }
      FourierShiftLine(re, im, N, yc, ys, *fwd, *inv);
      for (int y = 0; y < n; ++y)
         out[static_cast<size_t>(y) * n + x] = static_cast<float>(re[y]);
   });
   return out;
}

} // namespace

SplatSetupResult SplatSetup(const PsfKernelCache& cache, double xPx, double yPx, PsfInterpMode interpMode)
{
   // tx,ty: kernel-grid coordinate of camera pixel (x0,y0)'s first sub-cell
   // centre, mapped straight from the emitter position (never rounded to a
   // whole camera pixel first -- that is what gives genuine sub-pixel
   // placement). Pixel (x0+dx)'s is tx + dx*os, an integer step away, so the
   // fraction and every tap weight are shared by the whole splat.
   SplatSetupResult r;
   const int os = std::max(1, cache.oversampling);
   const double kc = (cache.sizeOversampled - 1) / 2.0;
   r.x0 = static_cast<int>(RoundHalfUp(xPx));
   r.y0 = static_cast<int>(RoundHalfUp(yPx));
   const double tx = kc + (r.x0 - xPx - 0.5) * os + 0.5;
   const double ty = kc + (r.y0 - yPx - 0.5) * os + 0.5;
   if (interpMode == PsfInterpMode::Nearest || interpMode == PsfInterpMode::Fft)
   {
      r.bx = static_cast<int>(std::floor(tx + 0.5));
      r.by = static_cast<int>(std::floor(ty + 0.5));
      r.nTaps = 1;
      return r;
   }
   const int bx = static_cast<int>(std::floor(tx)), by = static_cast<int>(std::floor(ty));
   const double fx = tx - bx, fy = ty - by;
   if (interpMode == PsfInterpMode::Cubic)
   {
      r.bx = bx - 1; // taps -1..2
      r.by = by - 1;
      r.nTaps = 4;
      CatmullRomWeights(fx, r.wx);
      CatmullRomWeights(fy, r.wy);
      return r;
   }
   r.bx = bx;
   r.by = by;
   r.nTaps = 2;
   r.wx[0] = 1.0 - fx;
   r.wx[1] = fx;
   r.wy[0] = 1.0 - fy;
   r.wy[1] = fy;
   return r;
}

bool PlanSplat(const PsfKernelCache& cache, int zIndex, double xPx, double yPx, double totalPhotons,
               PsfInterpMode interpMode, SplatPlan& plan, bool parallelFft)
{
   if (!cache.valid || totalPhotons <= 0.0)
      return false;
   if (zIndex < 0 || zIndex >= cache.nz || cache.Planes().size() != static_cast<size_t>(cache.nz))
      return false;

   const int os = std::max(1, cache.oversampling);
   const int n = cache.sizeOversampled;
   plan.zIndex = zIndex;
   plan.B = nullptr;
   plan.P = nullptr;
   if (interpMode != PsfInterpMode::Fft)
   {
      const BlockSumsView v = cache.BlockSums(zIndex);   // the plane's sums in the stack's one layout
      plan.B = v.B;
      plan.P = v.P;
   }
   if (interpMode == PsfInterpMode::Fft)
   {
      // Align the shared sub-cell fraction onto the grid with ONE Fourier
      // shift of the raw kernel, then read its block sums nearest.
      plan.st = SplatSetup(cache, xPx, yPx, PsfInterpMode::Nearest);
      const double kc = (n - 1) / 2.0;
      const double tx = kc + (plan.st.x0 - xPx - 0.5) * os + 0.5, ty = kc + (plan.st.y0 - yPx - 0.5) * os + 0.5;
      const double rx = RoundHalfUp(tx), ry = RoundHalfUp(ty);
      std::vector<float> shifted =
         FftShiftKernelTile(cache.Planes()[static_cast<size_t>(zIndex)].data(), n, tx - rx, ty - ry, parallelFft);
      plan.shiftedSums = BuildBlockSums(shifted.data(), n, os);
      plan.B = plan.shiftedSums.data();
      plan.P = nullptr;
      plan.st.bx = static_cast<int>(rx);
      plan.st.by = static_cast<int>(ry);
   }
   else
   {
      plan.st = SplatSetup(cache, xPx, yPx, interpMode);
   }
   return true;
}

void SplatRows(std::vector<float>& img, unsigned width, unsigned height, int rowLo, int rowHi,
               const PsfKernelCache& cache, const SplatPlan& plan, double totalPhotons)
{
   // The per-pixel arithmetic lives in SplatKernel.inl (two copies: the
   // baseline instruction set and AVX2, chosen here at run time; identical
   // results, ctest sr_render).
   SplatArgs a;
   a.img = img.data();
   a.width = width;
   a.yLo = std::max(0, rowLo);
   a.yHi = std::min(static_cast<int>(height), rowHi);
   a.os = std::max(1, cache.oversampling);
   a.camRad = cache.halfWidthOversampled / a.os;
   a.bw = cache.blockSumWidth;
   a.qw = a.bw % a.os == 0 ? a.bw / a.os : 0;
   a.B = plan.B;
   a.P = a.qw > 0 ? plan.P : nullptr;
   a.x0 = plan.st.x0;
   a.y0 = plan.st.y0;
   a.bx = plan.st.bx;
   a.by = plan.st.by;
   a.nTaps = plan.st.nTaps;
   a.wx = plan.st.wx;
   a.wy = plan.st.wy;
   a.photons = totalPhotons;
   if (cache.halo && plan.zIndex >= 0 && plan.zIndex < cache.halo->nz && cache.halo->camRad == a.camRad)
   {
      const size_t row0 = static_cast<size_t>(plan.zIndex) * (2 * a.camRad + 1);
      a.spanLo = cache.halo->lo.data() + row0;
      a.spanHi = cache.halo->hi.data() + row0;
   }
   if (splat_avx2::Available())
      splat_avx2::SplatRows(a);
   else
      splat_sse2::SplatRows(a);
}

void SplatPsfKernel(std::vector<float>& img, unsigned width, unsigned height, const PsfKernelCache& cache,
                     int zIndex, double xPx, double yPx, double totalPhotons, PsfInterpMode interpMode)
{
   SplatPlan plan;
   if (PlanSplat(cache, zIndex, xPx, yPx, totalPhotons, interpMode, plan))
      SplatRows(img, width, height, 0, static_cast<int>(height), cache, plan, totalPhotons);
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
