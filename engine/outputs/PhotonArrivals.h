///////////////////////////////////////////////////////////////////////////////
// FILE:          PhotonArrivals.h
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   Single photon arrivals on the sensor (2026-11-29, spec/ALGORITHM.md
//                "Photon arrivals", docs/ground-truth.md): an optional part of the
//                ground truth, a list of detected photons (time, pixel, optionally
//                the sub-pixel landing point, the source and the emitter's id).
//                It is a random draw of its own of the light the movie's frames
//                show the expectation of -- the same blinks, ON intervals, dyes,
//                drift and pattern -- not the frames' shot noise.
//
//                A dye is a single-photon emitter: one cycle is an excitation
//                (rate k) and the excited state's decay (lifetime tau), and a
//                cycle ends in a photon at the sensor with probability p (quantum
//                yield x collection x light path; before the sensor's QE since
//                2026-12-18). The gap between two
//                such photons is the sum of n ~ Geometric(p) cycles:
//                Gamma(n) / k + Gamma(n) tau (EmitterTrain). Its mean rate is
//                p k / (1 + k tau): the engine's at low power, saturating at
//                p / tau. Light of many emitters (beads, the slide, the
//                background and free imager) is Poisson per pixel,
//                uniform in the frame (PixelPhotons).
//
//                Every draw is a counter-based function of (seed, frame, emitter
//                id or sensor pixel): the list does not depend on threads, on a
//                movie's strips or on the order of the queries.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#pragma once

#include "base/CounterRng.h"

#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

struct PsfKernelCache;

enum PhotonSource : uint8_t { PhotonDye = 0, PhotonBead = 1, PhotonBackground = 2, PhotonDark = 3, PhotonSourceCount = 4 };
const char* PhotonSourceName(int s);

struct PhotonOptions
{
   bool on = false;
   // The light that goes in: dyes (blinking and continuous: single-photon emitters), beads, the light with no emitter
   // (background, free imager, slide, mean-field blink frames, the transmitted lamp). The fourth, the camera's dark
   // counts, gives nothing since 2026-12-18 (electrons made in the sensor, not photons arriving at it); the name is
   // still taken.
   bool sources[PhotonSourceCount] = { true, true, true, false };
   bool antibunch = true;       // false: a dye is a Poisson source at the engine's rate (no cycle, no saturation)
   bool subPixel = false;       // columns x_sub, y_sub: the landing point (camera px, an integer = a pixel's centre)
   bool withSource = false;     // column source (PhotonSource)
   bool withId = false;         // column id (a dye's id as in localizations.csv / dyes.csv; 0 for the others)
   bool withWavelength = false; // column wavelength_nm: drawn from the source's spectrum at the sensor (0: none)
   // More photons than this: the list is refused (PhotonSink::refused) and the run goes on without it.
   int64_t maxPhotons = DefaultMax();
   enum Format { Npy = 0, Npz = 1, Csv = 2 } format = Npy;
   // > 0: not the list of photons but the photons counted per time bin of this many ms: an image stack, one image per
   // bin (photon_bins.tif, deflated TIFF, the bin size in its description), bins counted from the sample's time 0. The
   // photons are counted as they come (a frame's photons are let go at once), so there is no limit on photons: `max`
   // is then the limit on counted cells (a bin and pixel with a photon). The format and columns do not apply.
   double binMs = 0;
   static int64_t DefaultMax();   // 50 M natively, 20 M in WASM (24 bytes a photon while held)
   // The parts of an options text that change the run (not the file's format or columns): two runs alike in these
   // hold the same photons.
   bool SameRun(const PhotonOptions& o) const;
};
// "key=value" pairs separated by spaces or ';' (the cli's flags and the module's one text argument): on=1
// format=npy|npz|csv sources=dyes,beads,background,dark max=<n> subpixel=0|1 columns=source,id,wavelength
// antibunch=0|1 bin-ms=<ms> (0: the list of photons; else the image stack of the counts per bin; the viewer's Save box
// offers 1).
// An empty text: off. False (with err) on an unknown key or value.
bool ParsePhotonOptions(const std::string& text, PhotonOptions& out, std::string& err);

struct Photon
{
   double t = 0;          // the sample's time (s)
   float x = 0, y = 0;    // camera px on the whole sensor (an integer: a pixel's centre)
   uint32_t id = 0;
   uint16_t nm64 = 0;     // its wavelength in 1/64 nm (0: none)
   uint8_t source = PhotonDye;
};

// A photon's wavelength: drawn from a detected spectrum (an emission spectrum x the light path's curves, or a mix of
// several), on the spectra grid (1 nm bins, uniform inside a bin).
class WavelengthSampler
{
public:
   // weight x (em x every curve), all on the spectra grid (Spectra.h); a line: weight at one wavelength.
   void Mix(const std::vector<double>& em, const std::vector<const std::vector<double>*>& curves, double weight = 1);
   void MixLine(double nm, double weight = 1);
   // Makes the table the draws read (call once, before threads draw).
   void Finish();
   bool Empty() const { return cdf_.empty(); }
   // In 1/64 nm (Photon::nm64); 0 when empty.
   uint16_t Draw(double u01) const;

private:
   std::vector<double> density_, cdf_;
   double total_ = 0;
};

// Uniforms of 53 bits on a key (seed, a, b): two per pcg4d call. (CounterRng's 23 bits are 6 ns of a 50 ms frame.)
class PhotonRng
{
public:
   PhotonRng(uint32_t seed, uint32_t a, uint32_t b) : seed_(seed), a_(a), b_(b) {}
   double Uniform()
   {
      if (k_ == 2)
      {
         uint32_t v[4] = { seed_, a_, b_, ctr_++ };
         Pcg4d(v[0], v[1], v[2], v[3]);
         buf_[0] = ((v[0] >> 5) * 67108864.0 + (v[1] >> 6) + 0.5) * (1.0 / 9007199254740992.0);
         buf_[1] = ((v[2] >> 5) * 67108864.0 + (v[3] >> 6) + 0.5) * (1.0 / 9007199254740992.0);
         k_ = 0;
      }
      return buf_[k_++];
   }

private:
   uint32_t seed_, a_, b_, ctr_ = 0;
   double buf_[2] = { 0, 0 };
   int k_ = 2;
};
// The photon draws' seed of a movie seed, and an emitter's key of its id, structure and state.
uint32_t PhotonSeed(long seed);
uint32_t PhotonEmitterKey(uint32_t id, int structure, int state);

// The draws use no system log / cos / exp (their last bit differs between platforms): the list is the same bytes in
// the viewer's WASM and natively.
double PhotonLog(double x);                      // ln x from exact operations (within ~1e-16)
// A rate or probability a host computed through the system's math, at single precision: what the draws take.
inline double PhotonRound(double v) { return static_cast<double>(static_cast<float>(v)); }
double PhotonExponential(PhotonRng& u);          // mean 1
double PhotonGamma(double shape, PhotonRng& u);  // shape >= 1 (an integer here), scale 1
double PhotonPoisson(double mean, PhotonRng& u);
// The detected photons of one emitter over [t0, t1) (s), appended to out: excitation rate k (/s), detection
// probability per cycle p, lifetime tau (s). antibunch false (or tau and k not both > 0 ... a Poisson process of
// rate p k). The first photon waits one gap from t0.
void EmitterTrain(PhotonRng& u, double t0, double t1, double k, double p, double tau, bool antibunch,
                  std::vector<double>& out);
// The cycle's mean detected rate, p k / (1 + k tau) (antibunch) or p k.
double EmitterRate(double k, double p, double tau, bool antibunch);

// One photon's landing offset from its emitter (camera px), drawn from a PSF kernel plane (its cells' masses, the
// cell (c, c) on the emitter, uniform inside a cell) or a Gaussian. Tables per (kernel, plane), made on first use and
// kept (the least recently used let go beyond the cap).
class PsfSampler
{
public:
   struct Table
   {
      int n = 0, c = 0, os = 1;
      std::vector<double> rowCdf;   // n: cumulative row masses / the plane's sum
      std::vector<float> cellCdf;   // n x n: per row, cumulative cell masses / the row's sum
      void Draw(PhotonRng& u, double& dx, double& dy) const;
   };
   // nullptr: no such plane.
   std::shared_ptr<const Table> For(const PsfKernelCache& k, int zIndex);
   static void Gaussian(double sigmaPx, PhotonRng& u, double& dx, double& dy);
   static size_t Cap();

private:
   struct Entry { const void* plane; uint64_t use; std::shared_ptr<const Table> t; };
   std::mutex mutex_;
   std::vector<Entry> entries_;
   uint64_t clock_ = 0;
};

// The photons a movie's ground truth collects (GroundTruth::photons).
class PhotonSink
{
public:
   PhotonOptions opt;
   unsigned width = 0, height = 0;   // the whole sensor (a strip: the movie's, not the window's)
   mutable bool refused = false;     // more than opt.maxPhotons: the photons let go, none added
   int64_t count[PhotonSourceCount] = { 0, 0, 0, 0 };
   double expected[PhotonSourceCount] = { 0, 0, 0, 0 };   // the mean number asked for so far, per source
   double saturated = 0;             // dyes: expected photons at the engine's rate less those of the cycle
   long framesSeen = 0, framesOf = 0;   // (the refusal's note: how far the movies were)
   PsfSampler sampler;

   bool Active() const { return opt.on && !refused; }
   bool Wants(PhotonSource s) const { return Active() && opt.sources[s]; }
   // Before a batch of a source: its mean number. False when the list is (now) refused.
   bool Expect(PhotonSource s, double mean);
   // A photon at (x, y) camera px of a window whose row 0 is the sensor's rowY0: dropped off the sensor.
   void Add(std::vector<Photon>& into, double t, double x, double y, unsigned rowY0, PhotonSource s, uint32_t id,
            uint16_t nm64 = 0) const;
   // A frame's photons (any order; frame: the recording's frame number).
   void Take(long frame, std::vector<Photon>&& part);
   int64_t Total() const;
   // The cells held (binned: bins and pixels counted so far, duplicates among them until merged).
   int64_t Rows() const { return static_cast<int64_t>(bins_.size()); }
   // The frames' time span in the sample's time (s): the stack covers it (a movie calls it per frame).
   void NoteSpan(double t0, double t1);
   double pixelUm = 0;               // the sample's pixel (um), for the stack's calibration (0: unknown)
   // Binned: makes the stack (before FileName / Write / Readme); false (and refused, with the reason in the README)
   // when it cannot be made. Does nothing for the list.
   bool Prepare() const;

   // The file: its name, and its bytes in parts in order (a part per ~1 M rows / per column of an .npz).
   std::string FileName() const;
   void Write(const std::function<void(std::string&&)>& part) const;
   // The README's lines on the list (or on why there is none).
   std::string Readme() const;

private:
   mutable std::vector<std::vector<Photon>> frames_;
   mutable bool sorted_ = false;
   void Sort() const;
   // Binned (opt.binMs > 0): the counts per (bin, pixel, source), merged when they pass twice the merged size.
   struct BinCell { int64_t bin; uint32_t yx; uint32_t n; uint8_t src; };
   mutable std::vector<BinCell> bins_;
   mutable size_t binsMerged_ = 0;
   double spanT0_ = 0, spanT1_ = 0;      // the frames' span (NoteSpan); spanT1_ <= spanT0_: none noted
   mutable bool stackBuilt_ = false;     // (Write hands the stack out and lets it go: a later Prepare makes it again)
   mutable std::string stack_;           // the TIFF, made by Prepare, handed out by Write
   mutable std::string stackNote_;       // why there is none
   mutable int64_t stackPages_ = 0, stackFirst_ = 0;
   mutable int stackBits_ = 8;
   static void MergeCells(std::vector<BinCell>& cells);
   void Refuse() const;
};

// The photons of an expected image over one frame: per pixel of the window's rows [row0, row1) a Poisson number,
// uniform in [t0, t0 + exp) and in the pixel; keyed by the sensor's pixel (rowY0: the window's first sensor row;
// sensorW its width = the image's). salt: apart per source and term.
void PixelPhotons(const PhotonSink& sink, const float* image, unsigned W, unsigned row0, unsigned row1, unsigned rowY0,
                  uint32_t seed, uint32_t frame, uint32_t salt, double t0, double exp, double scale, PhotonSource s,
                  const WavelengthSampler* colour, std::vector<Photon>& out);
// A constant mean per pixel (the dark counts).
void FlatPhotons(const PhotonSink& sink, double mean, unsigned W, unsigned row0, unsigned row1, unsigned rowY0,
                 uint32_t seed, uint32_t frame, uint32_t salt, double t0, double exp, PhotonSource s,
                 std::vector<Photon>& out);

} // namespace sim
