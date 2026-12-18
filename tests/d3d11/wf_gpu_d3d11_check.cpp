// The adapter's WideField GPU host (engine/gpu/PlaneGpuD3D11) against the
// CPU on a real cell-field scene: focus changes through the accelerator
// (plane spectra resident across them), images within 1e-3 rms of the CPU's.
//
//   Windows: ctest wf_gpu_d3d11 (skipped -- exit code 77, SKIP_RETURN_CODE -- when there is no hardware
//            Direct3D 11 device).
//   Linux:   tools/wine_wf_gpu_check.sh (mingw-w64 + Wine + Mesa lavapipe).
#include "gpu/PlaneGpuD3D11.h"
#include "sample/Sample.h"
#include "insiliscope/insiliscope.h"
#include <chrono>
#include <cmath>
#include <cstdio>
using namespace sim;
static double now(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}
static double rms(const PlaneImages& a, const PlaneImages& b) {
  double e=0,s=0; auto acc=[&](const std::vector<float>& x,const std::vector<float>& y){ for(size_t i=0;i<x.size()&&i<y.size();i++){double d=x[i]-y[i]; e+=d*d; s+=y[i]*(double)y[i];} };
  acc(a.persistent,b.persistent); for(size_t j=0;j<a.bleach.size()&&j<b.bleach.size();j++) acc(a.bleach[j],b.bleach[j]); return s>0?std::sqrt(e/s):-1; }
int main() {
  std::string info; auto gpu = PlaneGpuD3D11::Create(info);
  std::printf("create: %s %s\n", gpu ? "OK" : "unavailable", info.c_str());
  if (!gpu) { std::printf("no usable Direct3D 11 device: skipped\n"); return 77; }
  SampleSource src; SampleSettings cf; cf.seed = 42 ^ 0x43454C4Cu; std::string err;
  cf.labels = { MakeLabelVector(ISC_MODE_PALM, 0.6, 1, 0.01, 0.05, 1, 1, 0.5) };
  src.Configure(cf, err);
  PlaneConvolutionSpec s; s.width=s.height=64; s.pixelUm=0.1; s.originXUm=-3.2+0.0123; s.originYUm=-3.2-0.031;
  s.focusWorldUm=s.slabCentreUm=1.0; s.slabHalfUm=3.5; s.eta=0.3; s.exposureSec=0.05;
  SquareIllumination ill(6.4,6.4); GaussianPlanePsf psf(0.1,660,1.4,1.518);
  PlaneConvolution g, c; g.SetGpuMode(true); c.SetGpuMode(true); g.SetAccelerator(gpu.get());
  bool okAll = true;
  for (double f : {1.0, 1.3, 0.4}) {
    s.focusWorldUm = s.slabCentreUm = f;
    double t=now(); bool ok = g.Update(src, ill, s, psf, err); double tg=now()-t;
    t=now(); c.Update(src, ill, s, psf, err); double tc=now()-t;
    std::vector<float> wb; g.FreshBleachWeights(5, wb); c.FreshBleachWeights(5, wb);
    std::vector<float> a,b; g.RenderFrame(wb,a); c.RenderFrame(wb,b);
    double r = rms(g.Images(), c.Images());
    std::printf("focus %.2f: FFT %ux%u, GPU %s (%.3f s) vs CPU (%.3f s): images rms %.2e, accel %d %s\n", f, g.FftSizeX(), g.FftSizeY(), ok?"ok":"FAIL", tg, tc, r, g.UsingAccelerator(), g.GpuError().c_str());
    okAll = okAll && ok && g.UsingAccelerator() && r >= 0 && r < 1e-3;
  }
  std::printf(okAll ? "ALL OK\n" : "FAILED\n");
  return okAll ? 0 : 1;
}
