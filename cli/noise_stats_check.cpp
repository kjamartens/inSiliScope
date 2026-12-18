// SPDX-License-Identifier: BSD-3-Clause
// The camera chain's statistics against theory (ctest noise_stats): a flat field's mean and variance in ADU per
// camera type, light level and quantum efficiency, and the properties every host relies on (the same call gives
// the same frame, frames differ, a window with its pixel base is the whole frame's rows, row bands = one thread).
//
// It does not compare pixels with a stored frame, so it holds across a change of the draws (2026-12-18: written on
// the one-draw chain, Poisson(photons x QE + dark), before the shot noise moved to image formation and the QE became
// a draw of its own; the distribution is the same). Only Chain() below knows how a frame is made.
//
// Theory, with m = photons x QE + dark (+ CIC on the EMCCD) electrons, g the gain in e-/ADU, r the read noise:
//   sCMOS: mean = offset + m / g, variance = (m + r^2) / g^2 + 1/12 (the rounding to whole ADU)
//   EMCCD: the register is Gamma(shape = electrons, scale 1): mean = offset + m / g,
//          variance = (2 m + (r / EM gain)^2) / g^2 + 1/12
#include "detector/Camera.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

using namespace sim;

namespace {

int g_fail = 0;
void Check(bool ok, const char* what)
{
   if (!ok) { ++g_fail; std::printf("FAIL %s\n", what); }
}

struct Maps
{
   PixelOffsetMap offset;
   PixelGainMap gain;
   PixelReadNoiseMap read;
};

// One frame of the chain: a flat field of `photons` at the sensor, of which a fraction qe becomes electrons.
void Chain(const std::vector<float>& photons, double qe, CameraNoiseParams cam, const Maps& maps, unsigned W, unsigned H,
           uint32_t seed, uint32_t frame, bool parallel, uint32_t pixelBase, std::vector<uint16_t>& adu)
{
   cam.quantumEfficiency = qe;
   ApplyNoiseChain(photons, adu, W, H, cam, maps.offset, maps.gain, maps.read, seed, frame, parallel, pixelBase);
}

struct Moments { double mean, var, m4; size_t n; };

Moments Of(const std::vector<std::vector<uint16_t>>& frames)
{
   double s = 0; size_t n = 0;
   for (const auto& f : frames) for (uint16_t v : f) { s += v; ++n; }
   const double mean = s / static_cast<double>(n);
   double s2 = 0, s4 = 0;
   for (const auto& f : frames) for (uint16_t v : f) { const double d = v - mean; s2 += d * d; s4 += d * d * d * d; }
   return { mean, s2 / static_cast<double>(n), s4 / static_cast<double>(n), n };
}

void FlatField(const char* name, bool emccd, double photons, double qe)
{
   const unsigned W = 256, H = 256; const int F = 8;
   CameraNoiseParams cam;
   cam.emccd = emccd;
   cam.darkCurrentElectrons = 0.4;
   // A spread of an ADU or more at every level, so the rounding to whole ADU adds its 1/12.
   cam.gainPhotonsPerAdu = emccd ? 0.5 : 0.25;
   cam.readNoiseElectrons = emccd ? 150.0 : 1.2;
   cam.emGain = 300.0;
   cam.cicElectrons = 0.01;
   cam.bitDepth = 16;
   const double offset = 100.0;
   Maps maps;
   maps.offset.width = W; maps.offset.height = H; maps.offset.offset.assign(static_cast<size_t>(W) * H, static_cast<float>(offset));

   const std::vector<float> img(static_cast<size_t>(W) * H, static_cast<float>(photons));
   std::vector<std::vector<uint16_t>> frames(F);
   for (int f = 0; f < F; ++f)
      Chain(img, qe, cam, maps, W, H, 12345u, static_cast<uint32_t>(f), false, 0, frames[static_cast<size_t>(f)]);
   const Moments mo = Of(frames);

   const double m = photons * qe + cam.darkCurrentElectrons + (emccd ? cam.cicElectrons : 0.0);
   const double g = cam.gainPhotonsPerAdu;
   const double r = emccd ? cam.readNoiseElectrons / cam.emGain : cam.readNoiseElectrons;
   const double mean = offset + m / g;
   const double var = ((emccd ? 2.0 : 1.0) * m + r * r) / (g * g) + 1.0 / 12.0;
   // Five standard errors of the sample mean and of the sample variance (its error from the sample's own fourth
   // moment), plus a small absolute allowance: the Poisson draw is a rounded normal above a mean of 60, and the
   // rounding's 1/12 is exact only for a spread of several ADU.
   const double N = static_cast<double>(mo.n);
   const double tolMean = 5.0 * std::sqrt(var / N) + 0.02;
   const double tolVar = 5.0 * std::sqrt(std::max(0.0, mo.m4 - mo.var * mo.var) / N) + 0.02 * var + 0.05;
   const bool okMean = std::fabs(mo.mean - mean) <= tolMean, okVar = std::fabs(mo.var - var) <= tolVar;
   std::printf("%-6s photons %7.1f QE %.2f: mean %10.3f (theory %10.3f, tol %.3f)  var %12.3f (theory %12.3f, tol %.3f)%s\n",
               name, photons, qe, mo.mean, mean, tolMean, mo.var, var, tolVar, okMean && okVar ? "" : "  <-- off");
   Check(okMean, "flat field mean");
   Check(okVar, "flat field variance");
}

void Properties(bool emccd)
{
   const unsigned W = 96, H = 64;
   CameraNoiseParams cam;
   cam.emccd = emccd;
   cam.darkCurrentElectrons = 0.3;
   cam.gainPhotonsPerAdu = emccd ? 4.0 : 0.25;
   Maps maps;
   maps.offset.width = W; maps.offset.height = H; maps.offset.offset.assign(static_cast<size_t>(W) * H, 100.0f);
   std::vector<float> img(static_cast<size_t>(W) * H);
   for (size_t i = 0; i < img.size(); ++i)   // dark to bright across the frame: both Poisson branches
      img[i] = static_cast<float>(0.002 * static_cast<double>(i % W) * static_cast<double>(i / W + 1) * 40.0);
   std::vector<uint16_t> a, b, c, par;
   Chain(img, 0.8, cam, maps, W, H, 7u, 3u, false, 0, a);
   Chain(img, 0.8, cam, maps, W, H, 7u, 3u, false, 0, b);
   Chain(img, 0.8, cam, maps, W, H, 7u, 4u, false, 0, c);
   Chain(img, 0.8, cam, maps, W, H, 7u, 3u, true, 0, par);
   Check(a == b, "the same call gives the same frame");
   Check(a != c, "another frame number gives another frame");
   Check(a == par, "row bands on all cores = one thread");

   // Rows 20..43 as a window with its pixel base = those rows of the whole frame.
   const unsigned y0 = 20, rows = 24;
   std::vector<float> win(img.begin() + static_cast<size_t>(y0) * W, img.begin() + static_cast<size_t>(y0 + rows) * W);
   Maps wm;
   wm.offset.width = W; wm.offset.height = rows; wm.offset.offset.assign(static_cast<size_t>(W) * rows, 100.0f);
   std::vector<uint16_t> w;
   Chain(win, 0.8, cam, wm, W, rows, 7u, 3u, false, y0 * W, w);
   bool same = w.size() == static_cast<size_t>(W) * rows;
   for (size_t i = 0; same && i < w.size(); ++i)
      same = w[i] == a[static_cast<size_t>(y0) * W + i];
   Check(same, "a window with its pixel base = the whole frame's rows");
}

} // namespace

int main()
{
   for (int e = 0; e < 2; ++e)
      for (double photons : { 0.0, 3.0, 40.0, 90.0, 700.0, 6000.0 })
         for (double qe : { 1.0, 0.85, 0.45 })
            FlatField(e ? "EMCCD" : "sCMOS", e != 0, photons, qe);
   Properties(false);
   Properties(true);
   std::printf(g_fail ? "noise_stats: %d FAILED\n" : "noise_stats: all passed\n", g_fail);
   return g_fail ? 1 : 0;
}
