///////////////////////////////////////////////////////////////////////////////
// FILE:          PlaneGpuHost.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   See PlaneGpuHost.h. Mirrors web/wf_gpu.js step for step.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "gpu/PlaneGpuHost.h"

#include "lightfield/Illumination.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <random>
#include <sstream>

namespace sim {

namespace {

constexpr uint32_t kNone = 0xffffffffu;

uint32_t Bits(float f)
{
   uint32_t b;
   std::memcpy(&b, &f, 4);
   return b;
}

using Buf = GpuBackend::BufPtr;

} // namespace

struct PlaneGpuHost::State
{
   GpuBackend& gpu;
   explicit State(GpuBackend& g) : gpu(g) {}

   // The FFT grid (its size: shape) and the resident spectra (as wf_gpu.js): one pool of plane slots for the grid,
   // and per scene geometry (PlaneGpuJob::geometry) its planes' slots and its kernel spectra, the kMaxGeometries
   // used last kept (2026-10-29: two mean-field scenes take turns, one per labelled target; with one geometry each job
   // dropped the other's planes and kernels, and a live WideField z step re-made ~500 plane spectra, 0.5 s).
   std::string shape;
   unsigned NX = 0, NY = 0, W = 0;
   size_t SS = 0, PS = 0;
   Buf spec16, work, tw;
   unsigned slotCap = 0, pairCap = 1;
   std::vector<unsigned> freeSlots;
   struct PlaneEntry
   {
      unsigned slot;
      unsigned long long used;
      float scale;
   };
   struct Resident
   {
      std::map<unsigned long long, PlaneEntry> planes;
      std::map<int, unsigned> kslots;
      Buf kspec;
      unsigned kcap = 0;
      unsigned long long used = 0;
      size_t need = 0;          // the planes its last job needed (Fits)
      unsigned long long job = 0;   // that job's number
   };
   unsigned long long jobs = 0;   // jobs run after a Fits
   unsigned long long askGeometry = 0;
   size_t askNeed = 0;
   static constexpr unsigned long long kRecentJobs = 8;   // scenes served within this many jobs share the pool
   static constexpr size_t kMaxGeometries = 4;
   std::map<unsigned long long, Resident> resident;
   Resident* cur = nullptr;
   unsigned long long clock = 0;

   // The resident pool's slots for a half spectrum of SS complex fp16 pairs: at most 512 MB, at most one binding.
   size_t PoolBytes(size_t mb) const { return std::min<size_t>(gpu.MaxBinding(), mb << 20); }

   // The geometry's resident state (made, and the least recently used beyond kMaxGeometries dropped, its slots freed).
   Resident& Use(unsigned long long geometry)
   {
      Resident& r = resident[geometry];
      r.used = ++clock;
      while (resident.size() > kMaxGeometries)
      {
         auto victim = resident.end();
         for (auto it = resident.begin(); it != resident.end(); ++it)
            if (it->first != geometry && (victim == resident.end() || it->second.used < victim->second.used))
               victim = it;
         for (const auto& kv : victim->second.planes)
            freeSlots.push_back(kv.second.slot);
         resident.erase(victim);
      }
      return r;
   }

   bool Make(size_t bytes, const void* data, Buf& out, std::string& err)
   {
      out = gpu.Make(bytes, data, err);
      return out != nullptr;
   }

   // One dispatch: parameters, then buffers at bindings 1.. in order.
   bool Dispatch(const char* name, std::initializer_list<uint32_t> params, std::initializer_list<GpuBackend::Buffer*> bufs,
                 unsigned x, unsigned y, unsigned z, std::string& err)
   {
      std::vector<uint32_t> p(params);
      std::vector<GpuBackend::Buffer*> b(bufs);
      return gpu.Dispatch(name, p.data(), p.size(), b.data(), b.size(), x, y, z, err);
   }

   static void Grid256(size_t count, unsigned& x, unsigned& y, unsigned& rowLen)
   {
      const size_t groups = std::max<size_t>(1, (count + 255) / 256);
      x = static_cast<unsigned>(std::min<size_t>(groups, 65535));
      y = static_cast<unsigned>((groups + x - 1) / x);
      rowLen = x * 256;
   }

   bool Reset(const PlaneGpuJob& job, std::string& err)
   {
      NX = job.NX;
      NY = job.NY;
      W = NX / 2 + 1;
      SS = static_cast<size_t>(W) * NY;
      PS = static_cast<size_t>(NX) * NY;
      resident.clear();
      cur = nullptr;
      spec16.reset();
      work.reset();
      // Resident fp16 plane spectra (up to 512 MB), work grids (up to 256 MB).
      slotCap = static_cast<unsigned>(std::max<size_t>(4, PoolBytes(512) / (SS * 4)));
      if (!Make(slotCap * SS * 4, nullptr, spec16, err))
      {
         slotCap = static_cast<unsigned>(std::max<size_t>(4, PoolBytes(128) / (SS * 4)));
         if (!Make(slotCap * SS * 4, nullptr, spec16, err))
            return false;
      }
      freeSlots.clear();
      for (unsigned i = slotCap; i-- > 0;)
         freeSlots.push_back(i);
      pairCap = static_cast<unsigned>(std::max<size_t>(1, std::min<size_t>(32, PoolBytes(256) / (PS * 8))));
      if (!Make(pairCap * PS * 8, nullptr, work, err))
         return false;
      std::vector<float> t(static_cast<size_t>(NX) + NY);
      const double pi = 3.14159265358979323846;
      for (int pass = 0; pass < 2; ++pass)
      {
         const unsigned n = pass == 0 ? NX : NY, off = pass == 0 ? 0 : NX / 2;
         for (unsigned k = 0; k < n / 2; ++k)
         {
            const double a = -2.0 * pi * k / n;
            t[2 * (off + k)] = static_cast<float>(std::cos(a));
            t[2 * (off + k) + 1] = static_cast<float>(std::sin(a));
         }
      }
      return Make(t.size() * 4, t.data(), tw, err);
   }

   static unsigned Log2(unsigned n)
   {
      unsigned l = 0;
      while ((1u << l) < n)
         ++l;
      return l;
   }

   bool Fft2(unsigned pairs, bool inverse, std::string& err)
   {
      const uint32_t inv = inverse ? 1u : 0u;
      return Dispatch("wf_fft", {NX, Log2(NX), 1, NX, static_cast<uint32_t>(PS), inv, 0, 0}, {work.get(), tw.get()},
                      NY, 1, pairs, err) &&
             Dispatch("wf_fft", {NY, Log2(NY), NX, 1, static_cast<uint32_t>(PS), inv, NX / 2, 0},
                      {work.get(), tw.get()}, NX, 1, pairs, err);
   }

   bool EnsureKernels(const PlaneGpuJob& job, std::string& err)
   {
      Resident& r = *cur;
      std::vector<const PlaneGpuJob::Kernel*> missing;
      for (const PlaneGpuJob::Kernel& k : job.kernels)
         if (!r.kslots.count(k.p))
            missing.push_back(&k);
      if (missing.empty())
         return true;
      const size_t need = r.kslots.size() + missing.size(), bytes = SS * 8;
      if (need > r.kcap)
      {
         const unsigned cap = static_cast<unsigned>(std::max<size_t>(need, std::max<size_t>(16, 2 * r.kcap)));
         Buf nb;
         if (!Make(cap * bytes, nullptr, nb, err))
            return false;
         if (r.kspec && !r.kslots.empty() && !gpu.Copy(*nb, *r.kspec, r.kslots.size() * bytes, err))
            return false;
         r.kspec = nb;
         r.kcap = cap;
      }
      for (const PlaneGpuJob::Kernel* k : missing)
      {
         const unsigned slot = static_cast<unsigned>(r.kslots.size());
         r.kslots[k->p] = slot;
         if (!gpu.Write(*r.kspec, slot * bytes, k->spec->data(), bytes, err))
            return false;
      }
      return true;
   }

   bool EnsurePlanes(const PlaneGpuJob& job, std::string& err)
   {
      std::map<unsigned long long, PlaneEntry>& planes = cur->planes;
      const unsigned long long stamp = ++clock;
      for (const auto& ch : job.channels)
         for (const PlaneGpuJob::Dep& d : ch)
         {
            auto it = planes.find(d.key);
            if (it != planes.end())
               it->second.used = stamp;
         }
      std::vector<const PlaneGpuJob::Plane*> todo;
      for (const PlaneGpuJob::Plane& p : job.planes)
         if (!planes.count(p.key) && !p.cells.empty())
            todo.push_back(&p);
      if (todo.size() > freeSlots.size())
      {
         // (A job that cannot fit evicts nothing: the other scenes keep their planes.)
         size_t evictable = 0;
         for (const auto& r : resident)
            for (const auto& kv : r.second.planes)
               evictable += kv.second.used < stamp ? 1 : 0;
         if (todo.size() > freeSlots.size() + evictable)
         {
            err = "GPU plane spectra do not fit";
            return false;
         }
         // Least recently used first, of any geometry (never this job's).
         struct Victim
         {
            unsigned long long used;
            std::map<unsigned long long, PlaneEntry>* owner;
            unsigned long long key;
            bool operator<(const Victim& o) const { return used < o.used; }
         };
         std::vector<Victim> victims;
         for (auto& r : resident)
            for (const auto& kv : r.second.planes)
               if (kv.second.used < stamp)
                  victims.push_back({kv.second.used, &r.second.planes, kv.first});
         std::sort(victims.begin(), victims.end());
         for (size_t v = 0; v < victims.size() && todo.size() > freeSlots.size(); ++v)
         {
            freeSlots.push_back((*victims[v].owner)[victims[v].key].slot);
            victims[v].owner->erase(victims[v].key);
         }
         if (todo.size() > freeSlots.size())
         {
            err = "GPU plane spectra do not fit";
            return false;
         }
      }
      for (const PlaneGpuJob::Plane* p : todo)
      {
         planes[p->key] = {freeSlots.back(), stamp, p->absSum};
         freeSlots.pop_back();
      }
      for (size_t b0 = 0; b0 < todo.size(); b0 += 2 * pairCap)
      {
         const size_t b1 = std::min(todo.size(), b0 + 2 * pairCap);
         const unsigned pairs = static_cast<unsigned>((b1 - b0 + 1) / 2);
         std::vector<uint32_t> entries, slots(4 * pairs, 0);
         for (size_t i = b0; i < b1; ++i)
         {
            const PlaneGpuJob::Plane& p = *todo[i];
            const uint32_t pair = static_cast<uint32_t>((i - b0) / 2), comp = static_cast<uint32_t>((i - b0) & 1);
            for (size_t j = 0; j < p.cells.size(); ++j)
            {
               entries.push_back(pair);
               entries.push_back(p.cells[j]);
               entries.push_back(Bits(p.values[j]));
               entries.push_back(comp);
            }
            slots[4 * pair + comp] = planes[p.key].slot;
            slots[4 * pair + 2 + comp] = Bits(1.0f / p.absSum);
            if (comp == 0)
               slots[4 * pair + 1] = kNone;
         }
         unsigned cx, cy, cl, sx, sy, sl;
         Grid256(pairs * PS, cx, cy, cl);
         if (!Dispatch("wf_clear", {static_cast<uint32_t>(pairs * PS), cl, 0, 0}, {work.get()}, cx, cy, 1, err))
            return false;
         const size_t n = entries.size() / 4;
         Buf eb, sb;
         if (!Make(entries.size() * 4, entries.data(), eb, err) || !Make(slots.size() * 4, slots.data(), sb, err))
            return false;
         Grid256(n, sx, sy, sl);
         if (!Dispatch("wf_scatter", {static_cast<uint32_t>(n), job.nx, NX, static_cast<uint32_t>(PS), sl, 0, 0, 0},
                       {eb.get(), work.get()}, sx, sy, 1, err) ||
             !Fft2(pairs, false, err) ||
             !Dispatch("wf_split", {NX, NY, W, static_cast<uint32_t>(SS), static_cast<uint32_t>(PS), pairs, 0, 0},
                       {work.get(), sb.get(), spec16.get()}, (W + 15) / 16, (NY + 15) / 16, pairs, err))
            return false;
      }
      return true;
   }
};

PlaneGpuHost::PlaneGpuHost(std::shared_ptr<GpuBackend> backend)
   : backend_(std::move(backend)), s_(new State(*backend_))
{
}

PlaneGpuHost::~PlaneGpuHost() = default;

bool PlaneGpuHost::HasPlane(unsigned long long geometry, unsigned long long key) const
{
   std::lock_guard<std::recursive_mutex> lock(backend_->mu);
   auto it = s_->resident.find(geometry);
   return it != s_->resident.end() && it->second.planes.count(key) != 0;
}

bool PlaneGpuHost::Fits(unsigned long long geometry, unsigned NX, unsigned NY, size_t planes)
{
   std::lock_guard<std::recursive_mutex> lock(backend_->mu);
   State& m = *s_;
   const size_t SS = static_cast<size_t>(NX / 2 + 1) * NY;
   const bool sameShape = m.NX == NX && m.NY == NY && m.slotCap > 0;
   // (Another shape resets the pool: Reset's first try.)
   const size_t cap = sameShape ? m.slotCap : std::max<size_t>(4, m.PoolBytes(512) / (SS * 4));
   size_t others = 0;
   if (sameShape)
      for (const auto& r : m.resident)
         if (r.first != geometry && r.second.job + State::kRecentJobs > m.jobs && r.second.job > 0)
            others += r.second.need;
   if (planes + others > cap)
      return false;
   m.askGeometry = geometry;   // (recorded when its job runs: a job on another shape resets the pool first)
   m.askNeed = planes;
   return true;
}

bool PlaneGpuHost::Images(const PlaneGpuJob& job, std::vector<std::vector<float>>& out, std::string& err)
{
   std::lock_guard<std::recursive_mutex> lock(backend_->mu);
   try
   {
      return ImagesImpl(job, out, err);
   }
   catch (const std::exception& e)
   {
      err = std::string("exception: ") + e.what();
   }
   catch (...)
   {
      err = "exception";
   }
   out.clear();
   return false;
}

bool PlaneGpuHost::ImagesImpl(const PlaneGpuJob& job, std::vector<std::vector<float>>& out, std::string& err)
{
   State& m = *s_;
   out.clear();
   std::ostringstream shape;
   shape << job.NX << 'x' << job.NY;
   if (shape.str() != m.shape)
   {
      m.shape = shape.str();
      if (!m.Reset(job, err))
      {
         m.shape.clear();
         return false;
      }
   }
   m.cur = &m.Use(job.geometry);
   if (m.askGeometry == job.geometry)
   {
      m.cur->need = m.askNeed;
      m.cur->job = ++m.jobs;
      m.askGeometry = 0;
   }
   if (!m.EnsureKernels(job, err) || !m.EnsurePlanes(job, err))
      return false;
   const unsigned nChan = static_cast<unsigned>(job.channels.size());
   if (nChan == 0)
      return true;
   std::vector<uint32_t> depI, chans;
   std::vector<float> depW;
   for (const auto& ch : job.channels)
   {
      chans.push_back(static_cast<uint32_t>(depW.size() / 2));
      chans.push_back(static_cast<uint32_t>(ch.size()));
      for (const PlaneGpuJob::Dep& d : ch)
      {
         const State::Resident& r = *m.cur;
         auto pe = r.planes.find(d.key);
         auto k0 = r.kslots.find(d.p0), k1 = r.kslots.find(d.p1);
         if (pe == r.planes.end() || k0 == r.kslots.end() || (d.two && k1 == r.kslots.end()))
         {
            std::ostringstream os;
            os << "job refers to " << (pe == r.planes.end() ? "a plane" : "a kernel") << " it does not carry (key "
               << d.key << ", planes " << r.planes.size() << ", job planes " << job.planes.size() << ", p " << d.p0
               << "/" << d.p1 << ", kernels " << r.kslots.size() << ")";
            err = os.str();
            return false;
         }
         depI.push_back(pe->second.slot);
         depI.push_back(k0->second);
         depI.push_back(d.two ? k1->second : kNone);
         depI.push_back(Bits(pe->second.scale));
         depW.push_back(d.w0);
         depW.push_back(d.w1);
      }
   }
   if (depI.empty())
   {
      depI.assign(4, 0);
      depW.assign(2, 0.0f);
   }
   Buf chanSpec, bI, bW, bC, imgs;
   const size_t cs = static_cast<size_t>(job.cw) * job.ch;
   if (!m.Make(nChan * m.SS * 8, nullptr, chanSpec, err) || !m.Make(depI.size() * 4, depI.data(), bI, err) ||
       !m.Make(depW.size() * 4, depW.data(), bW, err) || !m.Make(chans.size() * 4, chans.data(), bC, err) ||
       !m.Make(nChan * cs * 4, nullptr, imgs, err))
      return false;
   unsigned mx, my, ml;
   State::Grid256(m.SS, mx, my, ml);
   if (!m.Dispatch("wf_mac", {static_cast<uint32_t>(m.SS), nChan, ml, 0},
                   {m.spec16.get(), m.cur->kspec.get(), bI.get(), bW.get(), bC.get(), chanSpec.get()}, mx, my, nChan,
                   err))
      return false;
   std::vector<uint32_t> pairList;
   for (unsigned c = 0; c < nChan; c += 2)
   {
      pairList.push_back(c);
      pairList.push_back(c + 1 < nChan ? c + 1 : kNone);
   }
   const unsigned nPairs = static_cast<unsigned>(pairList.size() / 2);
   for (unsigned p0 = 0; p0 < nPairs; p0 += m.pairCap)
   {
      const unsigned pairs = std::min(m.pairCap, nPairs - p0);
      Buf pb;
      if (!m.Make(pairs * 8, pairList.data() + 2 * p0, pb, err))
         return false;
      if (!m.Dispatch("wf_expand",
                      {m.NX, m.NY, m.W, static_cast<uint32_t>(m.SS), static_cast<uint32_t>(m.PS), pairs,
                       Bits(static_cast<float>(job.fracX)), Bits(static_cast<float>(job.fracY))},
                      {chanSpec.get(), pb.get(), m.work.get()}, (m.NX + 15) / 16, (m.NY + 15) / 16, pairs, err) ||
          !m.Fft2(pairs, true, err) ||
          !m.Dispatch("wf_crop",
                      {m.NX, static_cast<uint32_t>(m.PS), job.fovX0, job.fovY0, job.cw, job.ch,
                       Bits(1.0f / (static_cast<float>(m.NX) * static_cast<float>(m.NY))), 0},
                      {m.work.get(), pb.get(), imgs.get()}, (job.cw + 15) / 16, (job.ch + 15) / 16, pairs, err))
         return false;
   }
   std::vector<float> all(nChan * cs);
   if (!m.gpu.ReadBack(*imgs, all.size() * 4, all.data(), err))
      return false;
   out.resize(nChan);
   for (unsigned c = 0; c < nChan; ++c)
      out[c].assign(all.begin() + c * cs, all.begin() + (c + 1) * cs);
   return true;
}

// Self-check: a synthetic scene (random dyes over a few planes, Gaussian
// PSF, sub-cell shift, both populations) on the GPU against the CPU.
bool PlaneGpuHost::SelfCheck(std::string& err)
{
   PlaneConvolutionSpec s;
   s.originXUm = 3.037;
   s.originYUm = -1.981;
   s.width = s.height = 48;
   s.pixelUm = 0.1;
   s.focusWorldUm = s.slabCentreUm = 1.0;
   s.slabHalfUm = 1.0;
   s.grid.upscale = 1;
   s.eta = 0.3;
   SquareIllumination ill(4.8, 4.8);
   const DensityGridSpec g = PlaneConvolution::GridSpecFor(ill, s);
   GaussianPlanePsf psf(g.pitchUm, 660, 1.4, 1.518);
   DensityGrid G;
   G.spec = g;
   G.k0 = static_cast<long>(std::floor(0.7 / g.zPlaneUm));
   G.nz = 24;
   const size_t n = static_cast<size_t>(g.nx) * g.ny * G.nz;
   std::mt19937 rng(12345);
   G.bleaching.resize(n);
   G.persistent.resize(n);
   for (size_t i = 0; i < n; ++i)
   {
      G.bleaching[i] = rng() % 23 == 0 ? static_cast<float>(1 + rng() % 3) : 0.0f;
      G.persistent[i] = rng() % 17 == 0 ? 1.0f : 0.0f;
      G.nBleaching += static_cast<long>(G.bleaching[i]);
      G.nPersistent += static_cast<long>(G.persistent[i]);
   }
   PlaneConvolution cpu;
   cpu.SetGpuMode(true);
   if (!cpu.UpdateFromGrid(G, ill, s, psf, err))
      return false;
   std::vector<float> wb;
   cpu.FreshBleachWeights(3, wb);
   cpu.SetBleachWeights(wb);
   PlaneGpuJob job;
   if (!cpu.MakeGpuJob(job))
   {
      err = "self-check job";
      return false;
   }
   std::vector<std::vector<float>> imgs;
   if (!Images(job, imgs, err))
      return false;
   const PlaneImages& ref = cpu.Images();
   std::vector<const std::vector<float>*> want;
   if (!ref.persistent.empty())
      want.push_back(&ref.persistent);
   for (const auto& b : ref.bleach)
      want.push_back(&b);
   if (imgs.size() != want.size())
   {
      err = "self-check: channel count";
      return false;
   }
   double e2 = 0.0, s2 = 0.0;
   for (size_t c = 0; c < want.size(); ++c)
      for (size_t i = 0; i < want[c]->size() && i < imgs[c].size(); ++i)
      {
         const double d = imgs[c][i] - (*want[c])[i];
         e2 += d * d;
         s2 += (*want[c])[i] * (*want[c])[i];
      }
   const double rms = s2 > 0 ? std::sqrt(e2 / s2) : 1.0;
   if (!(rms < 1e-3))
   {
      std::ostringstream os;
      os << "self-check: GPU images differ from the CPU's by " << rms << " rms";
      err = os.str();
      return false;
   }
   return true;
}

} // namespace sim
