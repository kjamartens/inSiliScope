#include "gpu/SplatD3D11.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#ifdef _WIN32
#include <d3d11.h>
#include <d3dcompiler.h>
#include <dxgi.h>
#include <wrl/client.h>
#pragma comment(lib, "d3d11.lib")
#pragma comment(lib, "dxgi.lib")
#pragma comment(lib, "d3dcompiler.lib")
#endif

namespace sim {

#ifdef _WIN32

namespace {

using Microsoft::WRL::ComPtr;

// The splat and the noise kernels, one source compiled two ways (PASS): 1 = the splat pass (image formation: a
// frame's expected photons per pixel, kept in Out as their float bits), 2 = the noise pass (the detector: reads them
// there and leaves the frame in ADU in the same place, so the expected image never leaves the GPU and takes no memory
// of its own; one fused pass until 2026-12-16: the same frames). The RNG and noise
// transforms mirror CounterRng.h LINE FOR LINE (change one, change both); the splat mirrors SplatPsfKernel's
// block-sum read (PsfKernelCache.cpp) and the noise chain mirrors ApplyNoiseChain (Camera.cpp).
const char kShaderSource[] = R"HLSL(
cbuffer Params : register(b0)
{
   uint W; uint H; uint NFrames; uint Seed;
   uint Emccd; float Qe; float Dark; float Cic;
   float EmGain; float MaxAdu; uint PixBase; float Pad1;   // PixBase: the first pixel's index on the sensor (a window)
};

// Per kernel k (an emitter's plane >> 16): KGeo[k] = camera radius,
// oversampling, block-sum width (= height), offset; KMisc[k] = plane stride,
// halo spans on, the first span of its planes in Spans, its Sums buffer.
cbuffer Kernels : register(b1)
{
   int4 KGeo[4];
   uint4 KMisc[4];
   // (2026-12-18) Per kernel 1 / the quantum efficiency of its light, the same of the background, and whether the
   // detector takes the QE per pixel (GpuSimulator::SetLightQe; else the camera's Qe).
   float4 KRq;
   float BgRq; uint QeMap; float KPad0; float KPad1;
};

// One frame of the batch: its emitters are Ems[emStart .. emStart+emCount);
// extra != 0xffffffff: its image of other light (W x H: electrons in the mean) starts at Extra[extra]; extraP: the
// same light as photons at the sensor (0xffffffff: the same image).
struct FrameInfo
{
   uint emStart; uint emCount; uint frame; float bgScale; uint extra; uint extraP;
};

struct Em
{
   int x0; int y0; int bx; int by;
   int plane; int nt; float photons; int cutR2;
   float4 wx; float4 wy;
};

StructuredBuffer<float> Sums : register(t0);
StructuredBuffer<Em> Ems : register(t1);
StructuredBuffer<float4> Pix : register(t2); // offset ADU, gain photons/ADU, read noise e-, background
StructuredBuffer<FrameInfo> Frames : register(t3);
StructuredBuffer<float> Extra : register(t4);   // photons added before the noise (continuous populations, a lamp)
StructuredBuffer<int2> Spans : register(t5);    // the halo cut: columns [x, y] per (plane, dy) (PsfHaloSpans)
// The other kernels' block sums (one buffer each: a default kernel is ~200 MB).
StructuredBuffer<float> Sums1 : register(t6);
StructuredBuffer<float> Sums2 : register(t7);
StructuredBuffer<float> Sums3 : register(t8);
RWStructuredBuffer<uint> Out : register(u0);

// One emitter's taps from block-sum plane `base` of kernel buffer S.
float Taps(StructuredBuffer<float> S, uint base, int r0, int c0, int bw, Em em)
{
   float s = 0.0f;
   [loop] for (int j = 0; j < em.nt; j++)
   {
      int r = r0 + j;
      if (r < 0 || r >= bw)
         continue;
      float row = 0.0f;
      [loop] for (int ii = 0; ii < em.nt; ii++)
      {
         int c = c0 + ii;
         if (c >= 0 && c < bw)
            row += em.wx[ii] * S[base + (uint)(r * bw + c)];
      }
      s += em.wy[j] * row;
   }
   return s;
}

void Pcg4d(inout uint4 v)
{
   v = v * 1664525u + 1013904223u;
   v.x += v.y * v.w; v.y += v.z * v.x; v.z += v.x * v.y; v.w += v.y * v.z;
   v ^= v >> 16u;
   v.x += v.y * v.w; v.y += v.z * v.x; v.z += v.x * v.y; v.w += v.y * v.z;
}

static uint g_frame;
static uint g_pix;
static uint g_seed;
static uint g_ctr;
static uint4 g_buf;
static uint g_k;

float Uniform()
{
   if (g_k == 4u)
   {
      uint4 v = uint4(g_seed, g_frame, g_pix, g_ctr);
      Pcg4d(v);
      g_buf = v;
      g_ctr++;
      g_k = 0u;
   }
   uint x = g_buf[g_k];
   g_k++;
   return ((float)(x >> 9u) + 0.5f) * 1.1920928955078125e-7f;
}

float Gauss()
{
   float r = sqrt(-2.0f * log(Uniform()));
   return r * cos(6.283185307179586f * Uniform());
}

float Poisson(float l)
{
   if (l > 60.0f)
      return max(0.0f, floor(l + sqrt(l) * Gauss() + 0.5f));
   if (!(l > 0.0f))
      return 0.0f;
   float L = exp(-l);
   int k = 0;
   float p = 1.0f;
   [loop] do
   {
      k++;
      p *= Uniform();
   } while (p > L && k < 1000);
   return (float)(k - 1);
}

// Binomial(n, q): the photons a pixel of quantum efficiency q keeps (CounterBinomial, base/CounterRng.h).
float Binomial(float n, float q)
{
   if (!(n > 0.0f) || !(q > 0.0f))
      return 0.0f;
   if (q >= 1.0f)
      return n;
   bool lost = q > 0.5f;
   float p = lost ? 1.0f - q : q, mean = n * p;
   float k;
   if (mean > 60.0f)
      k = min(n, max(0.0f, floor(mean + sqrt(mean * (1.0f - p)) * Gauss() + 0.5f)));
   else
   {
      float x = Uniform(), odds = p / (1.0f - p);
      float pk = exp(n * log(1.0f - p)), cum = pk;
      k = 0.0f;
      [loop] while (x > cum && k < n && k < 1000.0f)
      {
         pk *= (n - k) / (k + 1.0f) * odds;
         k += 1.0f;
         cum += pk;
      }
   }
   return lost ? n - k : k;
}

void Stream(uint seed, uint frame, uint i)
{
   g_seed = seed;
   g_frame = frame;
   g_pix = PixBase + i;
   g_ctr = 0u;
   g_k = 4u;
   g_buf = uint4(0u, 0u, 0u, 0u);
}

float GammaDraw(float k)
{
   float d = k - 1.0f / 3.0f, c = 1.0f / sqrt(9.0f * d);
   [loop] for (int it = 0; it < 1000; it++)
   {
      float x = Gauss(), t = 1.0f + c * x;
      if (t <= 0.0f)
         continue;
      float v = t * t * t, w = Uniform();
      if (w < 1.0f - 0.0331f * x * x * x * x)
         return d * v;
      if (log(w) < 0.5f * x * x + d * (1.0f - v + log(v)))
         return d * v;
   }
   return d;
}

// A pixel's expected photons at the sensor -> ADU: image formation's shot noise on its stream (the seed ^ "SHOT":
// imaging::DrawShotNoise), then the detector on its own (seed): the photons kept with the quantum efficiency qe, the
// dark counts, on the EMCCD the clock-induced charge, the register; read noise, gain, offset (ApplyDetectorChain).
uint NoiseAdu(float acc, float qe, float4 px, uint frame, uint i)
{
   Stream(Seed ^ 0x53484F54u, frame, i);
   float photons = Poisson(max(acc, 0.0f));
   Stream(Seed, frame, i);
   float adu;
   if (Emccd != 0u)
   {
      float ne = Binomial(photons, qe);
      ne += Poisson(Dark);
      ne += Poisson(Cic);
      float o = ne > 0.0f ? GammaDraw(ne) : 0.0f;
      adu = floor(px.x + (o + (px.z / EmGain) * Gauss()) / px.y + 0.5f);
      adu = clamp(adu, 0.0f, MaxAdu);
   }
   else
   {
      float ne = Binomial(photons, qe);
      ne += Poisson(Dark);
      adu = px.x + (ne + px.z * Gauss()) / px.y;
      adu = floor(clamp(adu, 0.0f, 65535.0f) + 0.5f);
   }
   return (uint)adu;
}

#if PASS == 2

[numthreads(16, 16, 1)]
void main(uint3 id : SV_DispatchThreadID, uint3 gid : SV_GroupID)
{
   if (id.x >= W || id.y >= H)
      return;
   uint i = id.y * W + id.x;
   uint at = id.z * W * H + i;
   float qe = QeMap != 0u ? asfloat(Out[NFrames * W * H + at]) : Qe;
   Out[at] = NoiseAdu(asfloat(Out[at]), qe, Pix[i], Frames[gid.z].frame, i);
}

#else

// The group's 16 x 16 pixels share the frame's emitter list: it is staged
// through group-shared memory in chunks of 256 (one record per thread), so a
// record is read from the buffer once per group instead of once per pixel.
#define CHUNK 256
groupshared Em sEm[CHUNK];

[numthreads(16, 16, 1)]
void main(uint3 id : SV_DispatchThreadID, uint gi : SV_GroupIndex, uint3 gid : SV_GroupID)
{
   // Every thread of the group takes part in the staging (barriers), also
   // those outside the frame; one group is one frame (gid.z < NFrames).
   const bool inside = id.x < W && id.y < H;
   uint i = id.y * W + id.x;
   float4 px = inside ? Pix[i] : float4(0.0f, 0.0f, 1.0f, 0.0f);
   FrameInfo fi = Frames[gid.z];

   // Splat: gather this frame's emitters, in list order, onto this pixel.
   // (acc: the expected electrons, each term's photons x its quantum efficiency; accP: the photons at the sensor)
   float acc = px.w * fi.bgScale;
   float accP = acc * BgRq;
   int X = (int)id.x, Y = (int)id.y;
   [loop] for (uint e0 = 0; e0 < fi.emCount; e0 += CHUNK)
   {
      uint cnt = min((uint)CHUNK, fi.emCount - e0);
      if (gi < cnt)
         sEm[gi] = Ems[fi.emStart + e0 + gi];
      GroupMemoryBarrierWithGroupSync();
      [loop] for (uint k = 0; k < cnt; k++)
      {
         const uint kk = (uint)sEm[k].plane >> 16u;
         const int4 g = KGeo[kk];   // camRad, os, bw, off
         int dx = X - sEm[k].x0, dy = Y - sEm[k].y0;
         if (!inside || abs(dx) > g.x || abs(dy) > g.x)
            continue;
         Em em = sEm[k];
         if (dx * dx + dy * dy > em.cutR2)
            continue;
         const uint4 q = KMisc[kk];   // plane stride, spans on, span base, buffer
         const uint plane = (uint)em.plane & 0xffffu;
         if (q.y != 0u)
         {
            int2 sp = Spans[q.z + plane * (uint)(2 * g.x + 1) + (uint)(dy + g.x)];
            if (dx < sp.x || dx > sp.y)
               continue;
         }
         int r0 = em.by + dy * g.y + g.w, c0 = em.bx + dx * g.y + g.w;
         uint base = plane * q.x;
         float s;
         [branch] if (q.w == 0u)
            s = Taps(Sums, base, r0, c0, g.z, em);
         else if (q.w == 1u)
            s = Taps(Sums1, base, r0, c0, g.z, em);
         else if (q.w == 2u)
            s = Taps(Sums2, base, r0, c0, g.z, em);
         else
            s = Taps(Sums3, base, r0, c0, g.z, em);
         acc += em.photons * s;
         accP += em.photons * s * KRq[min(kk, 3u)];
      }
      GroupMemoryBarrierWithGroupSync();
   }
   if (!inside)
      return;
   if (fi.extra != 0xffffffffu)
   {
      float x = Extra[fi.extra + i];
      acc += x;
      accP += fi.extraP != 0xffffffffu ? Extra[fi.extraP + i] : x;
   }
   // (imaging::DrawShotNoise's map: the electrons over the photons, within 0..1, 0 where no light falls)
   float photons = max(accP, 0.0f);
   float qe = photons > 0.0f ? min(1.0f, max(acc, 0.0f) / photons) : 0.0f;
   uint at = id.z * W * H + i;
   if (QeMap != 0u)
   {
      Out[at] = asuint(accP);
      Out[NFrames * W * H + at] = asuint(qe);
   }
   else
      Out[at] = asuint(acc);
}

#endif
)HLSL";

struct alignas(16) ParamsCB
{
   uint32_t w, h, nFrames, seed;
   uint32_t emccd;
   float qe, dark, cic;
   float emGain, maxAdu;
   uint32_t pixBase;
   float pad1;
};
static_assert(sizeof(ParamsCB) == 48, "cbuffer layout");

struct KernelsCB
{
   int32_t geo[4][4];     // camRad, os, bw, off
   uint32_t misc[4][4];   // planeStride, useSpans, spanBase, buffer
   float rq[4] = {1, 1, 1, 1};   // 1 / QE per kernel
   float bgRq = 1;
   uint32_t qeMap = 0;
   float pad[2] = {};
};
static_assert(sizeof(KernelsCB) == 160, "cbuffer layout");
static_assert(sizeof(GpuSplatEmitter) == 64, "emitter layout must match the HLSL struct Em");

struct FrameInfoCpu
{
   uint32_t emStart, emCount, frame;
   float bgScale;
   uint32_t extra;
   uint32_t extraP;
};
static_assert(sizeof(FrameInfoCpu) == 24, "frame layout must match the HLSL struct FrameInfo");
constexpr uint32_t kNoExtra = 0xffffffffu;

// Output buffer budget: frames per dispatch = this / (4 bytes * pixels).
constexpr size_t kBatchBytes = 64ull << 20;
constexpr size_t kMaxBatchFrames = 64;

std::string Narrow(const wchar_t* w)
{
   std::string s;
   for (; *w; ++w)
      s += (*w < 128) ? static_cast<char>(*w) : '?';
   return s;
}

std::string HrText(HRESULT hr)
{
   std::ostringstream os;
   os << "HRESULT 0x" << std::hex << static_cast<unsigned long>(hr);
   return os.str();
}

} // namespace

struct GpuSimulator::Impl
{
   ComPtr<ID3D11Device> dev;
   ComPtr<ID3D11DeviceContext> ctx;
   ComPtr<ID3D11ComputeShader> csSplat, csNoise;   // the splat pass; the noise pass
   uint32_t pixBase = 0;
   ComPtr<ID3D11Buffer> cb;
   ComPtr<ID3D11Buffer> kcb;   // KernelsCB

   // One block-sum buffer per distinct kernel (t0, t6, t7, t8), the spans of
   // all in one.
   ComPtr<ID3D11Buffer> sums[GpuSimulator::kMaxKernels];
   ComPtr<ID3D11ShaderResourceView> sumsSrv[GpuSimulator::kMaxKernels];
   ComPtr<ID3D11Buffer> spans;
   ComPtr<ID3D11ShaderResourceView> spansSrv;
   KernelsCB kernels = {};

   ComPtr<ID3D11Buffer> ems;
   ComPtr<ID3D11ShaderResourceView> emsSrv;
   size_t emsCapacity = 0;

   ComPtr<ID3D11Buffer> frames;
   ComPtr<ID3D11ShaderResourceView> framesSrv;
   size_t framesCapacity = 0;

   ComPtr<ID3D11Buffer> extra;
   ComPtr<ID3D11ShaderResourceView> extraSrv;
   size_t extraCapacity = 0;

   ComPtr<ID3D11Buffer> pix;
   ComPtr<ID3D11ShaderResourceView> pixSrv;
   ComPtr<ID3D11Buffer> out;
   ComPtr<ID3D11UnorderedAccessView> outUav;
   ComPtr<ID3D11Buffer> staging;
   unsigned w = 0, h = 0;

   bool MakeStructured(UINT stride, UINT count, const void* data, bool dynamic, ComPtr<ID3D11Buffer>& buf,
                       ComPtr<ID3D11ShaderResourceView>& srv, std::string& err)
   {
      D3D11_BUFFER_DESC d = {};
      d.ByteWidth = stride * std::max<UINT>(1, count);
      d.Usage = dynamic ? D3D11_USAGE_DYNAMIC : D3D11_USAGE_IMMUTABLE;
      d.BindFlags = D3D11_BIND_SHADER_RESOURCE;
      d.CPUAccessFlags = dynamic ? D3D11_CPU_ACCESS_WRITE : 0;
      d.MiscFlags = D3D11_RESOURCE_MISC_BUFFER_STRUCTURED;
      d.StructureByteStride = stride;
      std::vector<uint8_t> zeros;
      D3D11_SUBRESOURCE_DATA init = {};
      if (!data)
      {
         zeros.assign(d.ByteWidth, 0);
         data = zeros.data();
      }
      init.pSysMem = data;
      buf.Reset();
      srv.Reset();
      HRESULT hr = dev->CreateBuffer(&d, &init, &buf);
      if (FAILED(hr))
      {
         err = "CreateBuffer failed: " + HrText(hr);
         return false;
      }
      D3D11_SHADER_RESOURCE_VIEW_DESC sd = {};
      sd.Format = DXGI_FORMAT_UNKNOWN;
      sd.ViewDimension = D3D11_SRV_DIMENSION_BUFFER;
      sd.Buffer.FirstElement = 0;
      sd.Buffer.NumElements = std::max<UINT>(1, count);
      hr = dev->CreateShaderResourceView(buf.Get(), &sd, &srv);
      if (FAILED(hr))
      {
         err = "CreateShaderResourceView failed: " + HrText(hr);
         return false;
      }
      return true;
   }
};

GpuSimulator::GpuSimulator(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
GpuSimulator::~GpuSimulator() = default;

std::unique_ptr<GpuSimulator> GpuSimulator::Create(std::string& outInfo)
{
   auto impl = std::make_unique<Impl>();
   D3D_FEATURE_LEVEL levels[] = {D3D_FEATURE_LEVEL_11_1, D3D_FEATURE_LEVEL_11_0};
   D3D_FEATURE_LEVEL got;
   HRESULT hr = D3D11CreateDevice(nullptr, D3D_DRIVER_TYPE_HARDWARE, nullptr, 0, levels, 2, D3D11_SDK_VERSION,
                                  &impl->dev, &got, &impl->ctx);
   if (FAILED(hr))
      hr = D3D11CreateDevice(nullptr, D3D_DRIVER_TYPE_HARDWARE, nullptr, 0, levels + 1, 1, D3D11_SDK_VERSION,
                             &impl->dev, &got, &impl->ctx);
   if (FAILED(hr))
   {
      outInfo = "no hardware Direct3D 11 device (" + HrText(hr) + ")";
      return nullptr;
   }

   ComPtr<IDXGIDevice> dxgiDev;
   ComPtr<IDXGIAdapter> adapter;
   DXGI_ADAPTER_DESC desc = {};
   if (SUCCEEDED(impl->dev.As(&dxgiDev)) && SUCCEEDED(dxgiDev->GetAdapter(&adapter)) &&
       SUCCEEDED(adapter->GetDesc(&desc)))
   {
      outInfo = Narrow(desc.Description);
      // 0x1414 = Microsoft: the WARP / Basic Render Driver software adapter.
      if (desc.VendorId == 0x1414)
      {
         outInfo = "only a software adapter is available (" + outInfo + ")";
         return nullptr;
      }
   }

   // The two ways of the one source: the splat pass, the noise pass.
   const struct
   {
      const char* pass;
      ComPtr<ID3D11ComputeShader>* cs;
   } ways[2] = { { "1", &impl->csSplat }, { "2", &impl->csNoise } };
   for (const auto& way : ways)
   {
      const D3D_SHADER_MACRO defines[2] = { { "PASS", way.pass }, { nullptr, nullptr } };
      ComPtr<ID3DBlob> blob, errors;
      hr = D3DCompile(kShaderSource, sizeof(kShaderSource) - 1, "SimSplatNoise", defines, nullptr, "main", "cs_5_0",
                      D3DCOMPILE_OPTIMIZATION_LEVEL3 | D3DCOMPILE_IEEE_STRICTNESS, 0, &blob, &errors);
      if (FAILED(hr))
      {
         outInfo = "HLSL compile failed: " +
                   (errors ? std::string(static_cast<const char*>(errors->GetBufferPointer()), errors->GetBufferSize())
                           : HrText(hr));
         return nullptr;
      }
      hr = impl->dev->CreateComputeShader(blob->GetBufferPointer(), blob->GetBufferSize(), nullptr, way.cs->GetAddressOf());
      if (FAILED(hr))
      {
         outInfo = "CreateComputeShader failed: " + HrText(hr);
         return nullptr;
      }
   }

   D3D11_BUFFER_DESC cbd = {};
   cbd.ByteWidth = sizeof(ParamsCB);
   cbd.Usage = D3D11_USAGE_DYNAMIC;
   cbd.BindFlags = D3D11_BIND_CONSTANT_BUFFER;
   cbd.CPUAccessFlags = D3D11_CPU_ACCESS_WRITE;
   hr = impl->dev->CreateBuffer(&cbd, nullptr, &impl->cb);
   if (SUCCEEDED(hr))
   {
      cbd.ByteWidth = sizeof(KernelsCB);
      hr = impl->dev->CreateBuffer(&cbd, nullptr, &impl->kcb);
   }
   if (FAILED(hr))
   {
      outInfo = "constant buffer: " + HrText(hr);
      return nullptr;
   }
   return std::unique_ptr<GpuSimulator>(new GpuSimulator(std::move(impl)));
}

bool GpuSimulator::SetKernels(const std::vector<const PsfKernelCache*>& kernels, std::string& outError)
{
   if (kernels.empty() || kernels.size() > kMaxKernels)
   {
      outError = "the GPU splat takes 1 to " + std::to_string(kMaxKernels) + " kernels, not " +
                 std::to_string(kernels.size());
      return false;
   }
   Impl& m = *impl_;
   {
      // (the light's quantum efficiencies stay: SetLightQe)
      const KernelsCB was = m.kernels;
      m.kernels = {};
      std::memcpy(m.kernels.rq, was.rq, sizeof was.rq);
      m.kernels.bgRq = was.bgRq;
      m.kernels.qeMap = was.qeMap;
   }
   for (ComPtr<ID3D11Buffer>& b : m.sums)
      b.Reset();
   for (ComPtr<ID3D11ShaderResourceView>& v : m.sumsSrv)
      v.Reset();
   // The spans of every kernel (one dummy entry without any cut: the slot is bound either way).
   std::vector<int32_t> spans(2, 0);
   std::vector<const PsfKernelPlanes*> held;   // the distinct kernels' stacks, by buffer
   for (size_t k = 0; k < kernels.size(); ++k)
   {
      const PsfKernelCache* cache = kernels[k];
      if (!cache || !cache->valid || !cache->data || cache->Planes().empty())
      {
         outError = "no kernel block sums";
         return false;
      }
      const int os = std::max(1, cache->oversampling);
      const int bw = cache->blockSumWidth;
      const int camRad = cache->halfWidthOversampled / os;
      int32_t* geo = m.kernels.geo[k];
      uint32_t* misc = m.kernels.misc[k];
      geo[0] = camRad;
      geo[1] = os;
      geo[2] = bw;
      geo[3] = os - 1;
      misc[0] = static_cast<uint32_t>(bw) * static_cast<uint32_t>(bw);
      const bool useSpans = cache->halo && cache->halo->camRad == camRad &&
                            cache->halo->nz == static_cast<int>(cache->Planes().size());
      misc[1] = useSpans ? 1u : 0u;
      misc[2] = static_cast<uint32_t>(spans.size() / 2);
      if (useSpans)
         for (size_t i = 0; i < cache->halo->lo.size(); ++i)
         {
            spans.push_back(cache->halo->lo[i]);
            spans.push_back(cache->halo->hi[i]);
         }
      // The same planes as an earlier kernel (groups at one wavelength): its buffer.
      size_t b = 0;
      while (b < held.size() && held[b] != cache->data.get())
         ++b;
      misc[3] = static_cast<uint32_t>(b);
      if (b < held.size())
         continue;
      std::vector<float> all;
      // Row-major, as the shader reads them (the stack keeps the polyphase layout: rebuilt per plane here).
      const int nz = static_cast<int>(cache->Planes().size());
      all.reserve(static_cast<size_t>(misc[0]) * nz);
      cache->PrepareSplat();
      for (int z = 0; z < nz; ++z)
      {
         const std::vector<float> p = cache->BlockSums(z).RowMajor();
         all.insert(all.end(), p.begin(), p.end());
      }
      if (!m.MakeStructured(sizeof(float), static_cast<UINT>(all.size()), all.data(), false, m.sums[b], m.sumsSrv[b],
                            outError))
         return false;
      held.push_back(cache->data.get());
   }
   return m.MakeStructured(2 * sizeof(int32_t), static_cast<UINT>(spans.size() / 2), spans.data(), false, m.spans,
                           m.spansSrv, outError);
}

bool GpuSimulator::SetStatic(unsigned width, unsigned height, const std::vector<float>& offset,
                             const std::vector<float>& gain, const std::vector<float>& readNoise,
                             const std::vector<float>& background, double flatBg, const CameraNoiseParams& cam,
                             std::string& outError)
{
   Impl& m = *impl_;
   const size_t n = static_cast<size_t>(width) * height;
   std::vector<float> pix(4 * n);
   for (size_t i = 0; i < n; ++i)
   {
      pix[4 * i + 0] = offset.size() == n ? offset[i] : 0.0f;
      pix[4 * i + 1] = gain.size() == n ? gain[i] : static_cast<float>(cam.gainPhotonsPerAdu);
      pix[4 * i + 2] = readNoise.size() == n ? readNoise[i] : static_cast<float>(cam.readNoiseElectrons);
      pix[4 * i + 3] = background.size() == n ? background[i] : static_cast<float>(flatBg);
   }
   if (!m.MakeStructured(4 * sizeof(float), static_cast<UINT>(n), pix.data(), false, m.pix, m.pixSrv, outError))
      return false;

   if (m.w != width || m.h != height || !m.out)
   {
      const size_t batch = std::max<size_t>(1, std::min(kMaxBatchFrames, kBatchBytes / (sizeof(uint32_t) * n)));
      D3D11_BUFFER_DESC d = {};
      // (twice the frames: their photons at the sensor, then their quantum efficiency per pixel)
      d.ByteWidth = static_cast<UINT>(2 * sizeof(uint32_t) * n * batch);
      d.Usage = D3D11_USAGE_DEFAULT;
      d.BindFlags = D3D11_BIND_UNORDERED_ACCESS;
      d.MiscFlags = D3D11_RESOURCE_MISC_BUFFER_STRUCTURED;
      d.StructureByteStride = sizeof(uint32_t);
      m.out.Reset();
      m.outUav.Reset();
      m.staging.Reset();
      HRESULT hr = m.dev->CreateBuffer(&d, nullptr, &m.out);
      if (FAILED(hr))
      {
         outError = "output buffer: " + HrText(hr);
         return false;
      }
      D3D11_UNORDERED_ACCESS_VIEW_DESC ud = {};
      ud.Format = DXGI_FORMAT_UNKNOWN;
      ud.ViewDimension = D3D11_UAV_DIMENSION_BUFFER;
      ud.Buffer.NumElements = static_cast<UINT>(n * batch);
      hr = m.dev->CreateUnorderedAccessView(m.out.Get(), &ud, &m.outUav);
      if (FAILED(hr))
      {
         outError = "output UAV: " + HrText(hr);
         return false;
      }
      D3D11_BUFFER_DESC sd = {};
      sd.ByteWidth = d.ByteWidth;
      sd.Usage = D3D11_USAGE_STAGING;
      sd.CPUAccessFlags = D3D11_CPU_ACCESS_READ;
      hr = m.dev->CreateBuffer(&sd, nullptr, &m.staging);
      if (FAILED(hr))
      {
         outError = "staging buffer: " + HrText(hr);
         return false;
      }
      m.w = width;
      m.h = height;
   }
   return true;
}

void GpuSimulator::SetLightQe(const std::vector<double>& kernelQe, double backgroundQe)
{
   Impl& m = *impl_;
   for (size_t k = 0; k < kMaxKernels; ++k)
      m.kernels.rq[k] = static_cast<float>(1.0 / (k < kernelQe.size() && kernelQe[k] > 0 ? kernelQe[k] : 1.0));
   m.kernels.bgRq = static_cast<float>(1.0 / (backgroundQe > 0 ? backgroundQe : 1.0));
   m.kernels.qeMap = backgroundQe > 0 ? 1u : 0u;
}

void GpuSimulator::SetPixelBase(uint32_t pixelBase)
{
   impl_->pixBase = pixelBase;
}

size_t GpuSimulator::MaxBatchFrames() const
{
   const size_t n = std::max<size_t>(1, static_cast<size_t>(impl_->w) * impl_->h);
   return std::max<size_t>(1, std::min(kMaxBatchFrames, kBatchBytes / (sizeof(uint32_t) * n)));
}

bool GpuSimulator::RenderFrame(const std::vector<GpuSplatEmitter>& emitters, const CameraNoiseParams& cam,
                               double backgroundScale, uint32_t noiseSeed, uint32_t frame,
                               std::vector<uint16_t>& out, std::string& outError, const std::vector<float>* extra,
                               const std::vector<float>* extraSensor)
{
   const std::vector<const std::vector<float>*> extras{extra};
   const std::vector<const std::vector<float>*> sensors{extraSensor};
   return RenderFrames({emitters}, {frame}, {backgroundScale}, cam, noiseSeed, {&out}, outError,
                       extra ? &extras : nullptr, extra && extraSensor ? &sensors : nullptr);
}

bool GpuSimulator::RenderFrames(const std::vector<std::vector<GpuSplatEmitter>>& emitters,
                                const std::vector<uint32_t>& frames, const std::vector<double>& backgroundScales,
                                const CameraNoiseParams& cam, uint32_t noiseSeed,
                                const std::vector<std::vector<uint16_t>*>& outs, std::string& outError,
                                const std::vector<const std::vector<float>*>* extras,
                                const std::vector<const std::vector<float>*>* extrasSensor)
{
   Impl& m = *impl_;
   if (!m.sumsSrv[0] || !m.pixSrv || !m.outUav)
   {
      outError = "GPU simulator not set up";
      return false;
   }
   const size_t maxBatch = MaxBatchFrames();
   if (frames.size() > maxBatch)
   {
      // Split into dispatch-sized pieces.
      for (size_t s = 0; s < frames.size(); s += maxBatch)
      {
         size_t e = std::min(frames.size(), s + maxBatch);
         std::vector<std::vector<GpuSplatEmitter>> em(emitters.begin() + s, emitters.begin() + e);
         std::vector<uint32_t> fr(frames.begin() + s, frames.begin() + e);
         std::vector<double> bs(backgroundScales.begin() + s, backgroundScales.begin() + e);
         std::vector<std::vector<uint16_t>*> os(outs.begin() + s, outs.begin() + e);
         std::vector<const std::vector<float>*> ex;
         std::vector<const std::vector<float>*> exS;
         if (extras)
            ex.assign(extras->begin() + s, extras->begin() + e);
         if (extras && extrasSensor)
            exS.assign(extrasSensor->begin() + s, extrasSensor->begin() + e);
         if (!RenderFrames(em, fr, bs, cam, noiseSeed, os, outError, extras ? &ex : nullptr,
                           extras && extrasSensor ? &exS : nullptr))
            return false;
      }
      return true;
   }
   const size_t nf = frames.size();
   if (nf == 0)
      return true;

   // Concatenate the batch's emitter lists and extra images; each frame gets
   // its ranges.
   const size_t n = static_cast<size_t>(m.w) * m.h;
   std::vector<GpuSplatEmitter> all;
   std::vector<float> allExtra;
   std::vector<FrameInfoCpu> info(nf);
   for (size_t k = 0; k < nf; ++k)
   {
      info[k].emStart = static_cast<uint32_t>(all.size());
      info[k].emCount = static_cast<uint32_t>(emitters[k].size());
      info[k].frame = frames[k];
      info[k].bgScale = static_cast<float>(backgroundScales[k]);
      info[k].extra = kNoExtra;
      info[k].extraP = kNoExtra;
      all.insert(all.end(), emitters[k].begin(), emitters[k].end());
      const std::vector<float>* x = extras && k < extras->size() ? (*extras)[k] : nullptr;
      if (x)
      {
         if (x->size() != n)
         {
            outError = "extra photon image of the wrong size";
            return false;
         }
         info[k].extra = static_cast<uint32_t>(allExtra.size());
         allExtra.insert(allExtra.end(), x->begin(), x->end());
         const std::vector<float>* xs = extrasSensor && k < extrasSensor->size() ? (*extrasSensor)[k] : nullptr;
         if (xs && xs->size() == n)
         {
            info[k].extraP = static_cast<uint32_t>(allExtra.size());
            allExtra.insert(allExtra.end(), xs->begin(), xs->end());
         }
      }
   }

   // Dynamic buffers, grown (by doubling) when needed.
   auto upload = [&](const void* data, size_t count, size_t stride, ComPtr<ID3D11Buffer>& buf,
                     ComPtr<ID3D11ShaderResourceView>& srv, size_t& capacity) {
      if (count > capacity || !buf)
      {
         size_t cap = std::max<size_t>(256, capacity);
         while (cap < count)
            cap *= 2;
         if (!m.MakeStructured(static_cast<UINT>(stride), static_cast<UINT>(cap), nullptr, true, buf, srv, outError))
            return false;
         capacity = cap;
      }
      if (count == 0)
         return true;
      D3D11_MAPPED_SUBRESOURCE ms;
      HRESULT hr = m.ctx->Map(buf.Get(), 0, D3D11_MAP_WRITE_DISCARD, 0, &ms);
      if (FAILED(hr))
      {
         outError = "map: " + HrText(hr);
         return false;
      }
      std::memcpy(ms.pData, data, count * stride);
      m.ctx->Unmap(buf.Get(), 0);
      return true;
   };
   if (!upload(all.data(), all.size(), sizeof(GpuSplatEmitter), m.ems, m.emsSrv, m.emsCapacity) ||
       !upload(info.data(), info.size(), sizeof(FrameInfoCpu), m.frames, m.framesSrv, m.framesCapacity) ||
       !upload(allExtra.data(), allExtra.size(), sizeof(float), m.extra, m.extraSrv, m.extraCapacity))
      return false;

   ParamsCB p = {};
   p.w = m.w;
   p.h = m.h;
   p.nFrames = static_cast<uint32_t>(nf);
   p.seed = noiseSeed;
   p.emccd = cam.emccd ? 1u : 0u;
   p.qe = static_cast<float>(cam.quantumEfficiency);
   p.dark = static_cast<float>(cam.darkCurrentElectrons);
   p.cic = static_cast<float>(cam.cicElectrons);
   p.emGain = static_cast<float>(std::max(1.0, cam.emGain));
   p.maxAdu = static_cast<float>(std::ldexp(1.0, std::min(16, std::max(1, cam.bitDepth))) - 1.0);
   p.pixBase = m.pixBase;
   {
      D3D11_MAPPED_SUBRESOURCE ms;
      HRESULT hr = m.ctx->Map(m.cb.Get(), 0, D3D11_MAP_WRITE_DISCARD, 0, &ms);
      if (FAILED(hr))
      {
         outError = "map constants: " + HrText(hr);
         return false;
      }
      std::memcpy(ms.pData, &p, sizeof(p));
      m.ctx->Unmap(m.cb.Get(), 0);
      hr = m.ctx->Map(m.kcb.Get(), 0, D3D11_MAP_WRITE_DISCARD, 0, &ms);
      if (FAILED(hr))
      {
         outError = "map kernel constants: " + HrText(hr);
         return false;
      }
      std::memcpy(ms.pData, &m.kernels, sizeof(m.kernels));
      m.ctx->Unmap(m.kcb.Get(), 0);
   }

   // The unused kernel slots are bound to the first kernel's buffer (never read).
   auto sumsAt = [&](size_t b) { return m.sumsSrv[b] ? m.sumsSrv[b].Get() : m.sumsSrv[0].Get(); };
   ID3D11ShaderResourceView* srvs[9] = {sumsAt(0),        m.emsSrv.Get(), m.pixSrv.Get(),
                                        m.framesSrv.Get(), m.extraSrv.Get(), m.spansSrv.Get(),
                                        sumsAt(1),        sumsAt(2),      sumsAt(3)};
   ID3D11UnorderedAccessView* uavs[1] = {m.outUav.Get()};
   ID3D11Buffer* cbs[2] = {m.cb.Get(), m.kcb.Get()};
   m.ctx->CSSetShaderResources(0, 9, srvs);
   m.ctx->CSSetUnorderedAccessViews(0, 1, uavs, nullptr);
   m.ctx->CSSetConstantBuffers(0, 2, cbs);
   // Image formation, then the detector: the frames' expected photons stay in Out between the two.
   m.ctx->CSSetShader(m.csSplat.Get(), nullptr, 0);
   m.ctx->Dispatch((m.w + 15) / 16, (m.h + 15) / 16, static_cast<UINT>(nf));
   m.ctx->CSSetShader(m.csNoise.Get(), nullptr, 0);
   m.ctx->Dispatch((m.w + 15) / 16, (m.h + 15) / 16, static_cast<UINT>(nf));
   ID3D11UnorderedAccessView* nullUav[1] = {nullptr};
   m.ctx->CSSetUnorderedAccessViews(0, 1, nullUav, nullptr);
   D3D11_BOX box = {0, 0, 0, static_cast<UINT>(sizeof(uint32_t) * n * nf), 1, 1};
   m.ctx->CopySubresourceRegion(m.staging.Get(), 0, 0, 0, 0, m.out.Get(), 0, &box);

   D3D11_MAPPED_SUBRESOURCE ms;
   HRESULT hr = m.ctx->Map(m.staging.Get(), 0, D3D11_MAP_READ, 0, &ms);
   if (FAILED(hr))
   {
      outError = "read back: " + HrText(hr);
      return false;
   }
   const uint32_t* src = static_cast<const uint32_t*>(ms.pData);
   for (size_t k = 0; k < nf; ++k)
   {
      std::vector<uint16_t>& out = *outs[k];
      out.resize(n);
      for (size_t i = 0; i < n; ++i)
         out[i] = static_cast<uint16_t>(src[k * n + i]);
   }
   m.ctx->Unmap(m.staging.Get(), 0);
   return true;
}

#else // !_WIN32

struct GpuSimulator::Impl
{
};
GpuSimulator::GpuSimulator(std::unique_ptr<Impl> impl) : impl_(std::move(impl)) {}
GpuSimulator::~GpuSimulator() = default;
std::unique_ptr<GpuSimulator> GpuSimulator::Create(std::string& outInfo)
{
   outInfo = "the Direct3D 11 GPU path is Windows-only";
   return nullptr;
}
bool GpuSimulator::SetKernels(const std::vector<const PsfKernelCache*>&, std::string& e)
{
   e = "unsupported";
   return false;
}
bool GpuSimulator::SetStatic(unsigned, unsigned, const std::vector<float>&, const std::vector<float>&,
                             const std::vector<float>&, const std::vector<float>&, double, const CameraNoiseParams&,
                             std::string& e)
{
   e = "unsupported";
   return false;
}
bool GpuSimulator::RenderFrame(const std::vector<GpuSplatEmitter>&, const CameraNoiseParams&, double, uint32_t,
                               uint32_t, std::vector<uint16_t>&, std::string& e, const std::vector<float>*,
                               const std::vector<float>*)
{
   e = "unsupported";
   return false;
}
bool GpuSimulator::RenderFrames(const std::vector<std::vector<GpuSplatEmitter>>&, const std::vector<uint32_t>&,
                                const std::vector<double>&, const CameraNoiseParams&, uint32_t,
                                const std::vector<std::vector<uint16_t>*>&, std::string& e,
                                const std::vector<const std::vector<float>*>*,
                                const std::vector<const std::vector<float>*>*)
{
   e = "unsupported";
   return false;
}
void GpuSimulator::SetPixelBase(uint32_t) {}
void GpuSimulator::SetLightQe(const std::vector<double>&, double) {}
size_t GpuSimulator::MaxBatchFrames() const { return 1; }

#endif

} // namespace sim
