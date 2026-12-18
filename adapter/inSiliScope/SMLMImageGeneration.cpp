///////////////////////////////////////////////////////////////////////////////
// FILE:          SMLMImageGeneration.cpp
// PROJECT:       demoCam_SMLM_MM
// SUBSYSTEM:     DeviceAdapters
//-----------------------------------------------------------------------------
// DESCRIPTION:   The glue between the MM camera device and the standalone
//                simulation engine (engine/scope/Movie.h): the
//                always-running live producer thread, precomputed-stack
//                generation (Test rows), and frame delivery into ImgBuffer.
//                Every setting is read from the hub (Registry/SceneSettings.h).
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "InSiliScopeCamera.h"
#include "LiveClock.h"
#include "base/CacheDir.h"
#include "base/Parallel.h"
#include "catalog/Catalog.h"
#include "detector/CameraStage.h"
#include "Simulation/SharedStageState.h"
#include "scope/BrightfieldLive.h"
#include "base/Timing.h"
#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <chrono>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <sstream>
#include <thread>

///////////////////////////////////////////////////////////////////////////////
// Parameter snapshot / invalidation helpers
///////////////////////////////////////////////////////////////////////////////

sim::StackShapingFields CInSiliScopeCamera::ShapingFields(unsigned w, unsigned h) const
{
   return isc::BuildShapingFields(St(), w, h, nullptr);
}

namespace {
// Live mode pre-loads this far around the FOV (all of the z column), in the
// time left before the next frame minus this slack.
constexpr double kCellFieldPrefetchMarginUm = 3.0;
constexpr double kCellFieldPrefetchSlackMs = 2.0;
} // namespace

// The WideField GPU host for this thread, when General_UseGpu is On and a
// usable Direct3D 11 device passes its self-check (General_GpuStatus says
// which, or why not). Created once per thread and kept.
sim::PlaneGpuD3D11* CInSiliScopeCamera::WideFieldGpu(std::unique_ptr<sim::PlaneGpuD3D11>& gpu, bool& tried)
{
   if (!St().useGpu.load())
   {
      SetGpuStatus("CPU (Renderer UseGpu is Off)");
      return nullptr;
   }
   thread_local std::string name; // this thread's host
   if (!gpu && !tried)
   {
      tried = true;
      std::string info;
      gpu = sim::PlaneGpuD3D11::Create(info);
      if (!gpu)
      {
         SetGpuStatus("CPU (WideField: " + info + ")");
         LogMessage("WideField GPU unavailable, convolving on the CPU: " + info, false);
         return nullptr;
      }
      LogMessage("WideField GPU on " + info);
      name = info;
   }
   if (gpu)
      SetGpuStatus("GPU: " + name + " (WideField)");
   return gpu.get();
}

void CInSiliScopeCamera::RenderBrightfieldStack(std::vector<std::vector<uint16_t>>& stack, long stackLength,
                                                unsigned w, unsigned h, const sim::SimulationParams& params,
                                                const sim::SampleSettings& cellField, double stageXUm,
                                                double stageYUm, const sim::PixelOffsetMap& offsetMap,
                                                const sim::PixelGainMap& gainMap,
                                                const sim::PixelReadNoiseMap& readNoiseMap, uint32_t noiseSeed,
                                                const std::vector<sim::DriftNm>& drift)
{
   // A drifting sample: frames are the grid's image shifted in its spectrum
   // and interpolated on a focus grid (TransmittedDriftFrames).
   const bool drifting = params.drift.On() && drift.size() >= static_cast<size_t>(stackLength);
   const sim::DriftBounds driftRange = drifting ? sim::DriftRange(drift) : sim::DriftBounds();
   auto t0 = std::chrono::steady_clock::now();
   std::string err;
   sim::SampleSource source;
   // As WideField: an armed z sequence gives frame f the position
   // seq[f % n]; otherwise the Z stage, read per batch of frames.
   const sim::SharedStageState::ZSequence zseq = Stg().GetZSequence();
   const bool useSeq = zseq.armed && !zseq.positions.empty();
   stackZSeqVersion_ = useSeq ? zseq.version : -1;
   auto focusOf = [&](double z) {
      return isc::SampleQueryFor(St(), stageXUm, stageYUm, z, w, h, params, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 0.0).zCullCentreUm;
   };
   const sim::SampleQuery q =
      isc::SampleQueryFor(St(), stageXUm, stageYUm, 0.0, w, h, params, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 0.0);
   sim::BrightfieldSpec spec = isc::BuildBrightfieldSpec(St(), params, q, w, h);
   if (drifting)
      spec.marginUm = spec.Resolved().marginUm +
                      (std::ceil(driftRange.MaxXyNm() / params.pixelSizeNm) + 1.0) * params.pixelSizeNm / 1000.0;
   sim::BrightfieldScene scene;
   bool ok = source.Configure(cellField, err) && scene.Update(source, spec, 1, err);
   if (!ok)
      LogMessage("BrightField: nothing rendered (" + err + ")", false);
   else
   {
      const sim::BrightfieldQuality bq = spec.Resolved();
      std::ostringstream m;
      m << "BrightField: quality " << spec.quality << ", " << scene.Sources() << " sources, " << scene.Slices()
        << " slices, " << scene.GridNx() << "x" << scene.GridNy() << " grid (upscaling " << bq.upscale
        << ", geometry samples " << bq.sub << ") at stage (" << stageXUm << ", " << stageYUm << ") um ("
        << std::fixed << std::setprecision(2)
        << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s setup)";
      LogMessage(m.str());
   }
   // Photons per pixel of the empty field per frame.
   const double flux = std::max(0.0, St().brightField[isc::BF_PHOTONS_PER_PX_PER_SEC].load()) * params.frameDurationSec;
   std::map<double, std::vector<float>> images; // world focus -> transmitted intensity
   auto imageAt = [&](double focus) -> const std::vector<float>* {
      auto it = images.find(focus);
      if (it != images.end())
         return &it->second;
      std::vector<float> img;
      if (!ok || !scene.Image(focus, img, err))
         return nullptr;
      for (float& v : img)
         v = static_cast<float>(v * flux);
      return &(images[focus] = std::move(img));
   };
   const sim::CameraNoiseParams cam = params.Camera();
   const unsigned nThreads = std::max(1u, std::min(std::thread::hardware_concurrency(), 32u));
   const long batch = static_cast<long>(nThreads) * 4;
   const std::vector<float> dark(static_cast<size_t>(w) * h, 0.0f);
   // Drift: the focus grid around each focus a frame can have.
   sim::TransmittedDriftFrames driftFrames;
   std::map<double, size_t> driftBase;
   double driftZ = std::numeric_limits<double>::quiet_NaN();
   for (long f0 = 0; f0 < stackLength; f0 += batch)
   {
      const long f1 = std::min(stackLength, f0 + batch);
      std::vector<const std::vector<float>*> src(static_cast<size_t>(f1 - f0));
      std::vector<size_t> base(static_cast<size_t>(f1 - f0), 0);
      std::vector<bool> drawn(static_cast<size_t>(f1 - f0), false);
      const double zNow = Stg().zPositionUm.load();
      if (drifting && ok && (useSeq ? driftBase.empty() : zNow != driftZ))
      {
         std::vector<double> foci;
         driftBase.clear();
         for (double z : useSeq ? zseq.positions : std::vector<double>(1, zNow))
            if (!driftBase.count(focusOf(z)))
            {
               driftBase[focusOf(z)] = foci.size();
               foci.push_back(focusOf(z));
            }
         driftFrames.Begin(driftRange, foci);
         driftZ = zNow;
      }
      for (long f = f0; f < f1; ++f)
      {
         const double z = useSeq ? zseq.positions[static_cast<size_t>(f) % zseq.positions.size()] : zNow;
         if (drifting && ok)
         {
            const size_t b = driftBase[focusOf(z)];
            if (driftFrames.Refresh(scene, b, err))
            {
               base[static_cast<size_t>(f - f0)] = b;
               drawn[static_cast<size_t>(f - f0)] = true;
               src[static_cast<size_t>(f - f0)] = nullptr;
               continue;
            }
         }
         const std::vector<float>* img = drifting ? nullptr : imageAt(focusOf(z));
         src[static_cast<size_t>(f - f0)] = img ? img : &dark;
      }
      std::atomic<long> next{f0};
      auto worker = [&]() {
         std::vector<float> photons;
         ++sim::ParallelDepth(); // one frame per thread: no nested pools in the FFTs
         for (long f; (f = next.fetch_add(1)) < f1;)
         {
            const size_t k = static_cast<size_t>(f - f0);
            if (drawn[k])
            {
               driftFrames.Image(scene, base[k], drift[static_cast<size_t>(f)], photons);
               for (float& v : photons)
                  v = static_cast<float>(v * flux);
            }
            sim::detector::MakeCameraOver(offsetMap, gainMap, readNoiseMap, w, h, cam, noiseSeed)
               ->Frame(drawn[k] ? photons : *src[k], static_cast<uint32_t>(f), false, stack[static_cast<size_t>(f)]);
         }
         --sim::ParallelDepth();
      };
      std::vector<std::thread> pool;
      for (unsigned t = 1; t < nThreads; ++t)
         pool.emplace_back(worker);
      worker();
      for (std::thread& t : pool)
         t.join();
      stackFramesGenerated_ = f1;
   }
   if (!err.empty() && ok)
      LogMessage("BrightField: " + err, false);
}

bool CInSiliScopeCamera::PrepareGpu(std::unique_ptr<sim::GpuSimulator>& gpu,
                                 const std::vector<const sim::PsfKernelCache*>& kernels, unsigned w, unsigned h,
                                 const sim::PixelOffsetMap& offsetMap,
                                 const sim::PixelGainMap& gainMap, const sim::PixelReadNoiseMap& readNoiseMap,
                                 const std::vector<float>* backgroundMap, const sim::SimulationParams& params)
{
   if (!St().useGpu.load())
   {
      SetGpuStatus("CPU (Renderer UseGpu is Off)");
      return false;
   }
   for (const sim::PsfKernelCache* cache : kernels)
   {
      if (!cache || !cache->valid)
      {
         SetGpuStatus("CPU (the Gaussian PSF renders on the CPU; the GPU path is for diffraction PSF models)");
         return false;
      }
      if (cache->interpMode == sim::PsfInterpMode::Fft)
      {
         SetGpuStatus("CPU (PsfInterp=Fft has no GPU path)");
         return false;
      }
   }
   if (kernels.empty() || kernels.size() > sim::GpuSimulator::kMaxKernels)
   {
      SetGpuStatus("CPU (the GPU splat takes 1 to " + std::to_string(sim::GpuSimulator::kMaxKernels) +
                   " blinking labels, here " + std::to_string(kernels.size()) + ")");
      return false;
   }
   std::string info;
   if (!gpu)
   {
      gpu = sim::GpuSimulator::Create(info);
      if (!gpu)
      {
         SetGpuStatus("CPU (" + info + ")");
         LogMessage("GPU unavailable, rendering on the CPU: " + info, false);
         return false;
      }
      SetGpuStatus("GPU: " + info);
      LogMessage("GPU simulation on " + info);
   }
   // Per-pixel background before the per-frame fade: the excitation's map
   // (FluorescenceSimplePlan::backgroundMap: a shaped beam, the free imager's
   // column), else the flat value.
   std::vector<float> bg;
   if (backgroundMap && backgroundMap->size() == static_cast<size_t>(w) * h)
      bg = *backgroundMap;
   std::string err;
   if (!gpu->SetKernels(kernels, err) ||
       !gpu->SetStatic(w, h, offsetMap.offset, gainMap.gainPhotonsPerAdu, readNoiseMap.readNoiseElectrons, bg,
                       params.backgroundPhotons, params.Camera(), err))
   {
      SetGpuStatus("CPU (GPU setup failed: " + err + ")");
      LogMessage("GPU setup failed, rendering on the CPU: " + err, false);
      gpu.reset();
      return false;
   }
   return true;
}

void CInSiliScopeCamera::InvalidateStack()
{
   InvalidateStackOnly();
   liveConfigVersion_.fetch_add(1, std::memory_order_relaxed);
}

void CInSiliScopeCamera::InvalidateStackOnly()
{
   stackReady_ = false;
   endOfStackReached_ = false;
   playbackIndex_ = 0;
}

void CInSiliScopeCamera::ApplyFrameSizeChange()
{
   MMThreadGuard g(imgPixelsLock_);
   roiX_ = 0;
   roiY_ = 0;
   roiXSize_ = FullWidth();
   roiYSize_ = FullHeight();
   img_.Resize(roiXSize_, roiYSize_, 2);
   InvalidateStack();
}

///////////////////////////////////////////////////////////////////////////////
// Precomputed-stack mode
///////////////////////////////////////////////////////////////////////////////

void CInSiliScopeCamera::StartStackGeneration()
{
   if (stackGenerating_.load())
      return;
   if (stackGenThread_.joinable())
      stackGenThread_.join();

   stackGenerating_ = true;
   stackFramesGenerated_ = 0;
   stackReady_ = false;
   endOfStackReached_ = false;

   unsigned fullW = FullWidth();
   unsigned fullH = FullHeight();
   sim::SimulationParams params = isc::SnapshotParams(St());
   long seed = St().seed.load();
   long length = stackLength_;
   // CellField: the stack is generated for ONE stage pose, snapshot here;
   // moving the XY stage afterwards does not change it (spec/PORT.md 8).
   sim::SampleSettings cellField = isc::BuildSampleSettings(St());
   double stageX = 0.0, stageY = 0.0;
   Stg().PositionXyAt(sim::SharedStageState::Clock::now(), stageX, stageY);
   double stageZ = Stg().zPositionUm.load();

   stackGenThread_ = std::thread(&CInSiliScopeCamera::StackGenerationWorker, this, length, fullW, fullH, params, seed,
                                  cellField, stageX, stageY, stageZ,
                                  isc::LightModeOf(St()));
}

sim::LightState CInSiliScopeCamera::LightStateOf(const sim::ScopeSpec& spec, bool lightOn, std::string& err)
{
   sim::LightState light;
   if (!sim::MakeLightState(spec, lightOn, light, err))
      light.lit = false;   // (its env stays: the sample's time runs on under it)
   return light;
}

void CInSiliScopeCamera::SyncHistoryWorld()
{
   const sim::SampleSettings world = isc::BuildSampleSettings(St());
   std::lock_guard<std::mutex> g(historyWorldMutex_);
   if (!historyHaveWorld_ || !world.SameWorld(historyWorld_))
   {
      if (historyHaveWorld_)
         LogMessage("Illumination history cleared (a new world: seed or cell parameters).");
      lightHistory_.Reset();
      ++driftWorldResets_;   // the sample's drift starts afresh too (producer)
      historyWorld_ = world;
      historyHaveWorld_ = true;
   }
}

namespace {
// The fixed-pattern noise maps from the seed alone, in the stack's order
// (offset, gain, read noise): the same camera has the same pattern, live and
// stack alike. Remade only when the size, seed or a camera-noise setting
// changes (key: the last inputs).
void CameraNoiseMaps(unsigned w, unsigned h, const sim::SimulationParams& params, long seed,
                     sim::PixelOffsetMap& offsetMap, sim::PixelGainMap& gainMap, sim::PixelReadNoiseMap& readNoiseMap,
                     std::vector<double>& key)
{
   const std::vector<double> k = { static_cast<double>(w), static_cast<double>(h), static_cast<double>(seed),
                                   params.offsetAdu, params.offsetStdAdu, params.gainPhotonsPerAdu,
                                   params.pixelGainStdFraction, params.readNoiseElectrons,
                                   params.pixelReadNoiseStdFraction };
   if (k == key)
      return;
   key = k;
   std::mt19937_64 rng(static_cast<uint64_t>(seed));
   offsetMap.Generate(w, h, params.offsetAdu, params.offsetStdAdu, rng);
   gainMap.Generate(w, h, params.gainPhotonsPerAdu, params.pixelGainStdFraction, rng);
   readNoiseMap.Generate(w, h, params.readNoiseElectrons, params.pixelReadNoiseStdFraction, rng);
}
} // namespace

void CInSiliScopeCamera::StackGenerationWorker(long stackLength, unsigned fullW, unsigned fullH,
                                             sim::SimulationParams params, long seed,
                                             sim::SampleSettings cellField,
                                             double stageXUm, double stageYUm, double stageZUm, int light)
{
   const bool bf = light == isc::LIGHT_TRANS, both = light == isc::LIGHT_BOTH;
   // The noise maps' stream (the CellField dyes come from the core, not from it).
   std::mt19937_64 localRng(static_cast<uint64_t>(seed));
   // Illumination: a fixed field for the whole stack (no rng).
   sim::StackShapingFields shaping = ShapingFields(fullW, fullH);
   sim::PixelOffsetMap localOffsetMap;
   localOffsetMap.Generate(fullW, fullH, params.offsetAdu, params.offsetStdAdu, localRng);
   sim::PixelGainMap localGainMap;
   localGainMap.Generate(fullW, fullH, params.gainPhotonsPerAdu, params.pixelGainStdFraction, localRng);
   sim::PixelReadNoiseMap localReadNoiseMap;
   localReadNoiseMap.Generate(fullW, fullH, params.readNoiseElectrons, params.pixelReadNoiseStdFraction, localRng);

   std::vector<std::vector<uint16_t>> newStack(static_cast<size_t>(std::max(stackLength, 0L)));
   const uint32_t noiseSeed = static_cast<uint32_t>(static_cast<uint64_t>(seed) ^ 0x9E3779B9ULL);
   const sim::CameraNoiseParams cam = params.Camera();
   const double decaySec = St().bgDecaySec.load();
   std::atomic<long> zClampedAll{0}, zRenderedAll{0};
   // An armed z sequence (hardware z stack): frame f is at position f mod n.
   const sim::SharedStageState::ZSequence stackSeq = Stg().GetZSequence();
   const bool stackUsesSeq = stackSeq.armed && !stackSeq.positions.empty();
   auto zOf = [&](long f) {
      // The ZStage read fresh per frame (as any live-adjustable parameter), or
      // the z sequence's position for this frame.
      return stackUsesSeq ? stackSeq.positions[static_cast<size_t>(f) % stackSeq.positions.size()]
                          : Stg().zPositionUm.load();
   };
   // The sample drift of every frame (zero at frame 0): one path per seed,
   // the cli's for the same settings (engine/motion/Drift.h).
   const std::vector<sim::DriftNm> stackDrift =
      sim::DriftTrajectory(seed, stackLength, params.frameDurationSec, params.drift);
   auto startTime = std::chrono::steady_clock::now();
   bool gpuOk = false;
   std::string where = "the CPU";
   // The stack's time in the sample's light history: in the dark unless its
   // fluorescence renders (then under its light): the lamp or no source
   // leaves the dyes as they are, but the sample's time runs (DNA-PAINT's
   // imagers bind) once light has reached it (LightHistory::Lit).
   sim::LightState stackTime;
   {
      std::string err;
      stackTime = LightStateOf(isc::BuildScopeSpec(St(), stageXUm, stageYUm, stageZUm, 0.0, 1), false, err);
   }
   if (light == isc::LIGHT_NONE)
   {
      // No light source open: dark frames (offset, read noise, dark current).
      const std::vector<float> dark(static_cast<size_t>(fullW) * fullH, 0.0f);
      for (long f = 0; f < stackLength; ++f)
      {
         sim::detector::MakeCameraOver(localOffsetMap, localGainMap, localReadNoiseMap, fullW, fullH, cam, noiseSeed)
            ->Frame(dark, static_cast<uint32_t>(f), true, newStack[static_cast<size_t>(f)]);
         stackFramesGenerated_ = f + 1;
      }
      where = "the CPU (dark: no light source open)";
   }
   else if (bf)
      RenderBrightfieldStack(newStack, stackLength, fullW, fullH, params, cellField, stageXUm, stageYUm,
                             localOffsetMap, localGainMap, localReadNoiseMap, noiseSeed, stackDrift);
   else
   {
      stackZSeqVersion_ = stackUsesSeq ? stackSeq.version : -1;
      const std::string zWarn = isc::CellFieldZRangeWarning(St());
      if (!zWarn.empty())
         LogMessage(zWarn, false);
      // Every structure's label in its mode through the light path: the
      // engine's fluorescence movie (engine/scope/Movie.h), with this
      // camera's drift, illumination field, background fade and z sequence.
      // Each dye's clock is the illumination its place has had (a place
      // never lit starts at 0); the stack then adds its own frames there.
      // The drift goes in the spec: the movie moves its blinks, per-dye and
      // mean-field populations along the same path (zStageUm below is the
      // undrifted stage).
      sim::ScopeSpec spec = isc::BuildScopeSpec(St(), stageXUm, stageYUm, stageZUm, 0.0, stackLength);
      isc::AddDriftToSpec(spec, params.drift);
      SyncHistoryWorld();
      // The stack's light: every frame's at its pose over the moved sample
      // (frame f: the FOV over the sample moved by d(f), the HILO pivot at
      // its focus), as one light (sim::MergeLightPoses). The stack starts at
      // the sample's time, its dyes at their clocks in the history's map under
      // that light.
      sim::LightState stackLight;
      {
         std::string lightErr;
         std::map<double, sim::ExcitationSpec> geoAt;   // per focus (the pose only moves the light)
         std::vector<sim::LightPose> poses;
         poses.reserve(static_cast<size_t>(std::max(stackLength, 0L)));
         sim::ScopeSpec fs = spec;
         sim::LightState base;
         for (long f = 0; f < stackLength; ++f)
         {
            const sim::DriftNm& d = stackDrift[static_cast<size_t>(f)];
            fs["x"] = stageXUm - d.x / 1000.0;
            fs["y"] = stageYUm - d.y / 1000.0;
            fs["z"] = zOf(f) - d.z / 1000.0;
            if (f == 0)
               base = LightStateOf(fs, true, lightErr);
            auto it = geoAt.find(fs["z"]);
            if (it == geoAt.end())
               it = geoAt.emplace(fs["z"], sim::ScopeExcitationSpec(fs)).first;
            poses.push_back(sim::LightPoseOf(fs, it->second));
         }
         if (lightErr.empty() && !sim::MergeLightPoses(base, poses, stackLight, lightErr))
            stackLight = base;
         if (!lightErr.empty())
            LogMessage("Light history: " + lightErr, false);
      }
      spec["start-sec"] = lightHistory_.T();
      // The background fades with the dose at the FOV centre (0 on a fresh sample).
      const double fadeT0 = lightHistory_.DoseAt(stageXUm, stageYUm);
      const double fadeRate = lightHistory_.DoseRate(stackLight, stageXUm, stageYUm);
      auto fadeAt = [&](long f) { return fadeT0 + f * params.frameDurationSec * fadeRate; };
      bool lit = false;
      // Both lights: the lamp's photons x its QE join each frame before the
      // noise (the BrightField stack's scene at each frame's focus; drifting:
      // its shifted image), so the frames render on the CPU.
      sim::SampleSource lampSource;
      sim::BrightfieldScene lampScene;
      sim::TransmittedDriftFrames lampDrift;
      std::map<double, std::vector<float>> lampImages;
      std::vector<float> lampImg;
      double lampDriftFocus = std::numeric_limits<double>::quiet_NaN();
      bool lampOk = false;
      const bool lampDrifting = both && params.drift.On();
      // (the lamp's photons at the sensor per pixel of the empty field, and the QE at its wavelength)
      const double lampFlux = std::max(0.0, St().brightField[isc::BF_PHOTONS_PER_PX_PER_SEC].load()) *
                              params.frameDurationSec;
      const double lampQe = isc::BrightFieldQe(St());
      auto lampFocus = [&](double z) {
         return isc::SampleQueryFor(St(), stageXUm, stageYUm, z, fullW, fullH, params, 0.0, 0.0, 0.0, 0.0, 0, 0.0,
                                       0.0).zCullCentreUm;
      };
      if (both)
      {
         std::string lampErr;
         const sim::SampleQuery q0 = isc::SampleQueryFor(St(), stageXUm, stageYUm, 0.0, fullW, fullH, params, 0.0,
                                                               0.0, 0.0, 0.0, 0, 0.0, 0.0);
         sim::BrightfieldSpec bs = isc::BuildBrightfieldSpec(St(), params, q0, fullW, fullH);
         if (lampDrifting)
            bs.marginUm = bs.Resolved().marginUm + (std::ceil(sim::DriftRange(stackDrift).MaxXyNm() / params.pixelSizeNm) +
                                                     1.0) * params.pixelSizeNm / 1000.0;
         lampOk = lampSource.Configure(cellField, lampErr) && lampScene.Update(lampSource, bs, 1, lampErr);
         if (!lampOk)
            LogMessage("BrightField (with the fluorescence): nothing rendered (" + lampErr + ")", false);
      }
      // Frame f's lamp photons x scale added to photons (1: at the sensor; lampQe: the electrons in the mean).
      auto addLamp = [&](long f, std::vector<float>& photons, double scale) {
         if (!lampOk)
            return;
         std::string lampErr;
         const double focus = lampFocus(zOf(f));
         const std::vector<float>* img = nullptr;
         if (lampDrifting)
         {
            if (focus != lampDriftFocus)
            {
               lampDrift.Begin(sim::DriftRange(stackDrift), std::vector<double>(1, focus));
               lampDriftFocus = focus;
            }
            if (lampDrift.Refresh(lampScene, 0, lampErr))
            {
               lampDrift.Image(lampScene, 0, stackDrift[static_cast<size_t>(f)], lampImg);
               img = &lampImg;
            }
         }
         else
         {
            auto it = lampImages.find(focus);
            if (it == lampImages.end() && lampScene.Image(focus, lampImg, lampErr))
               it = lampImages.emplace(focus, lampImg).first;
            img = it == lampImages.end() ? nullptr : &it->second;
         }
         if (img && img->size() == photons.size())
            for (size_t i = 0; i < photons.size(); ++i)
               photons[i] += static_cast<float>((*img)[i] * lampFlux * scale);
      };
      sim::FluorescenceMovie fm;
      std::string err;
      std::unique_ptr<sim::PlaneGpuD3D11> wfGpu;
      bool wfTried = false;
      // The mean-field scenes convolve on this thread's Direct3D 11 host.
      if (!fm.Begin(spec, false, err, St().useGpu.load() ? WideFieldGpu(wfGpu, wfTried) : nullptr, &lightHistory_,
                    &stackLight))
         LogMessage("Fluorescence: nothing rendered (" + err + ")", false);
      else
      {
         // The blink groups (one per blinking label): the GPU splats them and
         // adds the noise; the continuous populations and the lamp come from
         // the CPU as one extra photon image per frame.
         const sim::FluorescenceSimplePlan plan = fm.SimplePlan();
         std::unique_ptr<sim::GpuSimulator> gpu;
         sim::SimulationParams gp = params;
         size_t blinks = 0;
         if (plan.ok)
         {
            gp.backgroundPhotons = plan.backgroundPhotons;
            std::vector<const sim::PsfKernelCache*> kernels;
            for (const sim::FluorescenceSimpleGroup& sg : plan.groups)
            {
               kernels.push_back(sg.kernel);
               blinks += sg.events->size();
            }
            gpuOk = PrepareGpu(gpu, kernels, fullW, fullH, localOffsetMap, localGainMap, localReadNoiseMap,
                               plan.backgroundMap, gp);
         }
         else if (St().useGpu.load() && !fm.HasPopulations())
            SetGpuStatus("CPU (no blinking label for the GPU splat)");
         {
            std::ostringstream msg;
            msg << "Fluorescence: " << (plan.ok ? std::to_string(blinks) + " blinks" : std::string("stack"))
                << " for " << stackLength << " frames at stage (" << stageXUm << ", " << stageYUm
                << ") um, from the sample's time " << sim::ScopeSpecGet(spec, "start-sec") << " s (dose "
                << fadeT0 << " s at the FOV centre)";
            LogMessage(msg.str());
         }
         if (gpuOk)
         {
            std::vector<std::vector<std::vector<uint32_t>>> frameEvents;   // per group
            for (const sim::FluorescenceSimpleGroup& sg : plan.groups)
               frameEvents.push_back(sim::BucketEventsByFrame(*sg.events, stackLength));
            const long batch = static_cast<long>(gpu->MaxBatchFrames());
            std::vector<sim::BlinkEvent> evs;
            long zc = 0, zt = 0;
            // The batch's extra photons (populations, lamp), by frame - f0.
            const bool withExtra = plan.populations || both;
            // (extraImg: the electrons in the mean; extraSensor: the same light as photons at the sensor)
            std::vector<std::vector<float>> extraImg(withExtra ? static_cast<size_t>(batch) : 0);
            std::vector<std::vector<float>> extraSensor(extraImg.size());
            // Frames f0..f1-1 on the GPU (false: failed, the stack goes to the CPU).
            auto dispatch = [&](long f0, long f1) {
               std::vector<std::vector<sim::GpuSplatEmitter>> ems(static_cast<size_t>(f1 - f0));
               std::vector<uint32_t> frameIds;
               std::vector<double> bgScales;
               std::vector<std::vector<uint16_t>*> outs;
               std::vector<const std::vector<float>*> extraPtrs, sensorPtrs;
               for (long f = f0; f < f1; ++f)
               {
                  const sim::DriftNm& d = stackDrift[static_cast<size_t>(f)];
                  const double dx = d.x / params.pixelSizeNm, dy = d.y / params.pixelSizeNm;
                  sim::RenderExtras extras = shaping.Extras(fadeAt(f), decaySec);
                  for (size_t gi = 0; gi < plan.groups.size(); ++gi)
                  {
                     const sim::FluorescenceSimpleGroup& sg = plan.groups[gi];
                     evs.clear();
                     if (sg.splatFrame[static_cast<size_t>(f)])   // else binned or mean-field: in the extra image
                        for (uint32_t idx : frameEvents[gi][static_cast<size_t>(f)])
                           evs.push_back((*sg.events)[idx]);
                     sim::CollectGpuEmitters(evs, f, fullW, fullH, params.pixelSizeNm, sg.photonsPerBlink, dx, dy,
                                             *sg.kernel, zOf(f) - d.z / 1000.0, &extras,
                                             ems[static_cast<size_t>(f - f0)], &zc, &zt, static_cast<int>(gi),
                                             sg.minPhotons);
                  }
                  frameIds.push_back(static_cast<uint32_t>(f));
                  bgScales.push_back(extras.backgroundScale);
                  outs.push_back(&newStack[static_cast<size_t>(f)]);
                  if (withExtra)
                  {
                     extraPtrs.push_back(&extraImg[static_cast<size_t>(f - f0)]);
                     sensorPtrs.push_back(&extraSensor[static_cast<size_t>(f - f0)]);
                  }
               }
               // (each light's own quantum efficiency: the device makes the photons at the sensor and the QE per pixel)
               gpu->SetLightQe(plan.GroupQes(), plan.backgroundQe);
               if (!gpu->RenderFrames(ems, frameIds, bgScales, cam, noiseSeed, outs, err,
                                      withExtra ? &extraPtrs : nullptr, withExtra ? &sensorPtrs : nullptr))
               {
                  LogMessage("GPU frame render failed, rendering the stack on the CPU: " + err, false);
                  SetGpuStatus("CPU (GPU render failed: " + err + ")");
                  gpuOk = false;
                  stackFramesGenerated_ = 0;
                  zc = zt = 0;
                  return false;
               }
               stackFramesGenerated_ = f1;
               return true;
            };
            if (!plan.populations)
               for (long f0 = 0; f0 < stackLength; f0 += batch)
               {
                  const long f1 = std::min(stackLength, f0 + batch);
                  for (long f = f0; f < f1 && both; ++f)
                  {
                     std::vector<float>& x = extraImg[static_cast<size_t>(f - f0)];
                     std::vector<float>& xs = extraSensor[static_cast<size_t>(f - f0)];
                     x.assign(static_cast<size_t>(fullW) * fullH, 0.0f);
                     xs.assign(static_cast<size_t>(fullW) * fullH, 0.0f);
                     addLamp(f, x, lampQe);
                     addLamp(f, xs, 1.0);
                  }
                  if (!dispatch(f0, f1))
                     break;
               }
            else
            {
               // The populations frame by frame (in order: the per-dye ones
               // keep running images), a GPU dispatch per full batch.
               sim::FluorescenceFrameOptions opt;
               opt.zStageUm = zOf;   // the movie subtracts the spec's z drift
               opt.populationsOnly = true;
               long fBase = 0;
               opt.onPhotons = [&](long f, const std::vector<float>& sensor, const std::vector<float>& electrons) {
                  std::vector<float>& x = extraImg[static_cast<size_t>(f - fBase)];
                  std::vector<float>& xs = extraSensor[static_cast<size_t>(f - fBase)];
                  x = electrons;
                  xs = sensor;
                  if (both)
                  {
                     addLamp(f, x, lampQe);
                     addLamp(f, xs, 1.0);
                  }
                  if (f + 1 - fBase < batch && f + 1 < stackLength)
                     return true;
                  const bool ok = dispatch(fBase, f + 1);
                  fBase = f + 1;
                  return ok;
               };
               sim::ScopeMovieInfo info;
               if (!fm.Render([](long, const std::vector<uint16_t>&) { return true; }, info, err, nullptr, &opt))
               {
                  LogMessage("Fluorescence (GPU): " + err + "; rendering the stack on the CPU", false);
                  gpuOk = false;
                  stackFramesGenerated_ = 0;
                  zc = zt = 0;
               }
               else if (gpuOk && fBase < stackLength)
               {
                  gpuOk = false;   // stopped early
                  stackFramesGenerated_ = 0;
                  zc = zt = 0;
               }
            }
            zClampedAll += zc;
            zRenderedAll += zt;
            if (gpuOk)
            {
               where = "the GPU";
               lit = true;
            }
         }
         if (!gpuOk)
         {
            sim::FluorescenceFrameOptions opt;
            opt.zStageUm = zOf;   // the movie subtracts the spec's z drift
            if (decaySec > 0)
               opt.backgroundScale = [&](long f) {
                  return sim::BackgroundFadeScale(fadeAt(f), decaySec);
               };
            std::vector<float> sum, sumE;
            const std::unique_ptr<sim::detector::Camera> camera =
               sim::detector::MakeCameraOver(localOffsetMap, localGainMap, localReadNoiseMap, fullW, fullH, cam, noiseSeed);
            opt.onPhotons = [&](long f, const std::vector<float>& sensor, const std::vector<float>& electrons) {
               // (the photons at the sensor and the electrons in the mean; the lamp's beside them)
               sum = sensor;
               sumE = electrons;
               if (both)
               {
                  addLamp(f, sum, 1.0);
                  addLamp(f, sumE, lampQe);
               }
               camera->FrameInPlace(sum, &sumE, static_cast<uint32_t>(f), true, newStack[static_cast<size_t>(f)]);
               stackFramesGenerated_ = f + 1;
               return true;
            };
            sim::ScopeMovieInfo info;
            if (!fm.Render([](long, const std::vector<uint16_t>&) { return true; }, info, err, nullptr, &opt))
               LogMessage("Fluorescence: " + err, false);
            else
            {
               LogMessage(info.description);
               lit = true;
            }
         }
      }
      if (lit)
         stackTime = stackLight;
      for (std::vector<uint16_t>& fr : newStack)
         if (fr.size() != static_cast<size_t>(fullW) * fullH)
            fr.assign(static_cast<size_t>(fullW) * fullH, static_cast<uint16_t>(std::min(65535.0, std::max(0.0, params.offsetAdu))));
   }
   SyncHistoryWorld();
   if (stackTime.lit || lightHistory_.Lit())
      lightHistory_.Advance(stackLength * params.frameDurationSec, stackTime);
   {
      double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count();
      std::ostringstream msg;
      msg << "Rendered " << stackLength << " frames in " << std::fixed << std::setprecision(2) << secs << " s on " << where;
      LogMessage(msg.str());
   }
   long zClampedTotal = zClampedAll.load(), zRenderedTotal = zRenderedAll.load();
   if (zClampedTotal > 0)
   {
      std::ostringstream warn;
      warn << zClampedTotal << "/" << zRenderedTotal << " emitter renders had a total z (stage offset + "
           << "dye depth) beyond the PSF kernel's own z range and were clamped to its end plane -- "
           << "widen PsfZRangeUm or narrow SimType_CellFieldZRangeUm.";
      LogMessage(warn.str(), false);
   }

   {
      MMThreadGuard g(imgPixelsLock_);
      stack_.swap(newStack);
      stackFrameW_ = fullW;
      stackFrameH_ = fullH;
      playbackIndex_ = 0;
      endOfStackReached_ = false;
   }

   stackReady_ = true;
   stackGenerating_ = false;
}

///////////////////////////////////////////////////////////////////////////////
// Live mode
///////////////////////////////////////////////////////////////////////////////

void CInSiliScopeCamera::StartLiveProducer()
{
   if (liveProducerRun_.load())
      return;
   if (liveProducerThread_.joinable())
      liveProducerThread_.join();

   liveFrameCounter_ = 0;

   {
      MMThreadGuard g(frontFrameLock_);
      liveFrameW_ = FullWidth();
      liveFrameH_ = FullHeight();
      frontFrame_.assign(static_cast<size_t>(liveFrameW_) * liveFrameH_, 0);
      backFrame_.assign(static_cast<size_t>(liveFrameW_) * liveFrameH_, 0);
   }
   liveFrameSeq_ = 0;
   lastConsumedLiveFrameSeq_ = -1;
   liveTakenSeq_ = -1;
   frameIntervalHistoryCount_ = 0;
   frameIntervalHistoryPos_ = 0;
   actualFrameIntervalMs_ = 0.0;

   liveProducerRun_ = true;
   StartLiveAhead();
   liveProducerThread_ = std::thread(&CInSiliScopeCamera::LiveProducerLoop, this);
}

void CInSiliScopeCamera::StopLiveProducer()
{
   liveProducerRun_ = false;
   CancelLiveAhead();
   {
      std::lock_guard<std::mutex> g(liveAheadMutex_);
   }
   liveAheadCv_.notify_all();   // a producer waiting for a batch
   if (liveProducerThread_.joinable())
      liveProducerThread_.join();
   StopLiveAhead();
}

void CInSiliScopeCamera::LiveProducerLoop()
{
   std::vector<float> photonImg;
   sim::PixelOffsetMap offsetMap;
   sim::PixelGainMap gainMap;
   sim::PixelReadNoiseMap readNoiseMap;
   // The illumination field -- rebuilt on the same config-version trigger as
   // everything else here.
   sim::StackShapingFields shaping;
   // Sentinel: guarantees the very first tick below rebuilds the offset map
   // and the rest of the cached config.
   long appliedConfigVersion = -1;
   std::vector<double> noiseMapKey;
   long zClampedSinceRebuild = 0, zTotalSinceRebuild = 0;
   // Whether this config's light reaches the sample at all (any laser line
   // through the filters), and its dark light (no source open: the sample's
   // time runs on under its env, DNA-PAINT's imagers).
   bool configLightsSample = false;
   sim::LightState darkLight;
   // A snap woke the producer: the next frame is its (TimeWhileIdle Paused:
   // the sample's time runs for it).
   bool snapFrame = false;
   auto lastFrameStart = sim::SharedStageState::Clock::now();
   // BrightField with drift: the scene's anchor (the drift it was built at)
   // and the focus-grid spectra around its focus.
   sim::DriftNm bfAnchor;
   bool bfAnchored = false;
   sim::TransmittedDriftFrames bfDrift;
   double bfDriftFocus = std::numeric_limits<double>::quiet_NaN();
   // The simulated time the labels' schedules are read at, which advances by
   // one frame duration per produced frame -- across config changes too, so
   // changing a camera setting does not un-bleach the sample. It starts
   // 0 (the fluorescence dyes read their own clocks from the illumination
   // history; this one is BrightField's and the prefetch's).
   double cellFieldTimeSec = 0.0;
   // BrightField: the cell field (configured on the rebuild trigger below),
   // the scene of the current pose (rebuilt when the pose or a setting
   // changes; a focus change only re-images) and the transmitted intensity of
   // the current frame.
   sim::SampleSource cellField;
   bool cellFieldOk = false;
   bool bfActive = false, bfErrLogged = false, flErrLogged = false;
   // The light of a live frame (LightStateOf at the stage x, y and focus z),
   // made again when the settings or the focus change, moved with the pose
   // (sim::LightPoseOf: the excitation depends on the focus alone).
   sim::LightState liveLight;
   sim::ScopeSpec liveLightSpec;
   long liveLightVersion = -1;
   double liveLightPose[3] = { 0.0, 0.0, 0.0 };
   bool liveLightErrLogged = false;
   auto liveLightAt = [&](long version, double x, double y, double z) -> const sim::LightState& {
      if (version != liveLightVersion || z != liveLightPose[2])
      {
         const auto tLight = sim::TimingClock::now();
         liveLightSpec = isc::BuildScopeSpec(St(), x, y, z, 0.0, 1);
         std::string err;
         liveLight = LightStateOf(liveLightSpec, true, err);
         if (!err.empty() && !liveLightErrLogged)
            LogMessage("Light history: " + err, false);
         liveLightErrLogged = !err.empty();
         sim::TimingLog("live.history-light", sim::TimingSince(tLight));
         liveLightVersion = version;
      }
      else if ((x != liveLightPose[0] || y != liveLightPose[1]) && liveLight.poses.size() == 1)
      {
         liveLightSpec["x"] = x;
         liveLightSpec["y"] = y;
         liveLight.poses[0] = sim::LightPoseOf(liveLightSpec, liveLight.geo);
      }
      liveLightPose[0] = x;
      liveLightPose[1] = y;
      liveLightPose[2] = z;
      return liveLight;
   };
   long cellFieldVersion = -1;   // the config version the cell field was configured at
   sim::BrightfieldScene bfScene;   // with drift (TransmittedDriftFrames)
   std::vector<float> bfImage;
   // Without drift: the scene, its recent focus images and the prefetch of
   // the next foci (engine/scope/BrightfieldLive.h), along the last focus step
   // (0: none yet) or an armed z sequence's positions.
   sim::BrightfieldLive bfLive;
   bool bfLiveUsed = false, bfPrefetching = false;
   double bfLastFocus = std::numeric_limits<double>::quiet_NaN(), bfStep = 0.0;
   // Publishes a finished frame (front buffer, sequence counter, interval
   // statistics).
   // started: when the frame's state was read (a frame rendered ahead: its
   // batch's); slotStart: when this slot began (the render time statistic).
   auto publish = [this](std::vector<uint16_t>& frame, unsigned fw, unsigned fh, long epoch, long frameIndex,
                         long config, long light, LitFrame& lit, sim::SharedStageState::Clock::time_point started,
                         sim::SharedStageState::Clock::time_point slotStart) {
      const double renderMs =
         std::chrono::duration<double, std::milli>(sim::SharedStageState::Clock::now() - slotStart).count();
      const double prevRender = liveRenderMs_.load(std::memory_order_relaxed);
      liveRenderMs_.store(prevRender > 0.0 ? 0.8 * prevRender + 0.2 * renderMs : renderMs, std::memory_order_relaxed);
      {
         MMThreadGuard g(frontFrameLock_);
         frontFrame_.swap(frame);
         std::swap(liveFrameLit_, lit);
         liveFrameStart_ = started;
         liveFramePublished_ = sim::SharedStageState::Clock::now();
         liveFrameW_ = fw;
         liveFrameH_ = fh;
         liveFrameEpoch_ = epoch;
         liveFrameConfig_ = config;
         liveFrameLight_ = light;
         // Under the lock: a consumer reads the frame and its number together.
         liveFrameSeq_.fetch_add(1, std::memory_order_relaxed);
      }
      {
         std::lock_guard<std::mutex> lk(liveCvMutex_);
      }
      liveCv_.notify_all();
      MM::MMTime publishTime = GetCurrentMMTime();
      if (frameIndex > 0)
      {
         double intervalMs = (publishTime - lastFramePublishTime_).getMsec();
         frameIntervalHistoryMs_[frameIntervalHistoryPos_ % kFrameIntervalWindowSize] = intervalMs;
         ++frameIntervalHistoryPos_;
         if (frameIntervalHistoryCount_ < kFrameIntervalWindowSize)
            ++frameIntervalHistoryCount_;
         double sum = 0.0;
         for (int i = 0; i < frameIntervalHistoryCount_; ++i)
            sum += frameIntervalHistoryMs_[i];
         actualFrameIntervalMs_.store(sum / frameIntervalHistoryCount_, std::memory_order_relaxed);
      }
      lastFramePublishTime_ = publishTime;
   };
   sim::SampleQuery bfLastQuery;
   bool bfQueried = false;
   // The frame schedule: frame k+1 starts one exposure after frame k was due
   // to start (an absolute schedule, so wake-up latency does not add up); a
   // frame that took longer than the exposure starts the next at once. A snap
   // (liveWakeNow_) starts a frame at once.
   isc::PreciseWaiter waiter;
   sim::SharedStageState::Clock::time_point scheduled = sim::SharedStageState::Clock::now();
   // Render-ahead (LiveAhead.cpp): frames of the helper's batches queued for
   // the next slots, the state they were made for (any change drops them), the
   // job in flight (0: none) and when its state was read. A frame's noise has
   // its own counter (batches reserve theirs). ISC_RENDER_AHEAD=0 turns it off.
   struct AheadStamp
   {
      long config = -1, light = -1, epoch = -1;
      long long seqStart = -1;
      double x = 0, y = 0, z = 0, expMs = 0;
      unsigned w = 0, h = 0;
      bool operator==(const AheadStamp& o) const
      {
         return config == o.config && light == o.light && epoch == o.epoch && seqStart == o.seqStart && x == o.x &&
                y == o.y && z == o.z && expMs == o.expMs && w == o.w && h == o.h;
      }
   };
   struct AheadFrame
   {
      std::vector<uint16_t> adu;
      sim::SharedStageState::Clock::time_point started;
      long slot;   // the live frame counter it is for
      long long patternFrame;   // the frame program's index it was rendered with
   };
   std::deque<AheadFrame> aheadQueue;
   AheadStamp aheadStamp, lastStamp;
   bool haveLastStamp = false, aheadErrLogged = false;
   long aheadJobId = 0, aheadNextId = 0, aheadJobK = 0;
   sim::SharedStageState::Clock::time_point aheadJobStarted;
   // How long a batch takes and a frame on demand (EMAs; 0: not known yet).
   // Batches slower per frame than frames on demand stop (until the config
   // changes); batches slower than the exposure pace the slots.
   // A batch frame's cost (batch time / frames, smoothed) and one on demand.
   double aheadFrameMs = 0.0, onDemandMs = 0.0;
   // The next batch's size: 2 after any change of state, doubling per batch
   // up to the cap (a long first batch would hold up the frame after a change).
   long aheadRamp = 2;
   bool aheadOff = false;
   std::shared_ptr<const LiveStatics> aheadStatics;
   uint32_t noiseCounter = 0;
   const bool renderAhead = [] {
      const char* e = std::getenv("ISC_RENDER_AHEAD");
      return !(e && *e == '0');
   }();

   while (liveProducerRun_.load())
   {
      // A hardware z stack: the camera triggers the stage once per frame, so
      // a frame of this acquisition the consumer has not taken yet must not
      // be overwritten by the next position (it would be lost and every later
      // frame would sit one position off). A structured pattern's frame program the same (liveSeqWaitTake_).
      const auto tZWait = sim::TimingClock::now();
      bool zWaited = false;
      for (;;)
      {
         if (!liveProducerRun_.load() || !liveSeqCapture_.load() || !liveSeqWaitTake_.load() ||
             liveTakenSeq_.load() >= liveFrameSeq_.load())
            break;
         {
            MMThreadGuard g(frontFrameLock_);
            if (liveFrameEpoch_ < liveSeqEpoch_.load())
               break;   // a frame from before this acquisition: skipped anyway
         }
         zWaited = true;
         std::unique_lock<std::mutex> lk(liveCvMutex_);
         liveCv_.wait_for(lk, std::chrono::milliseconds(2),
                          [this] { return liveTakenSeq_.load() >= liveFrameSeq_.load() || !liveProducerRun_.load(); });
      }
      if (zWaited)
         sim::TimingLog("live.zseq-wait", sim::TimingSince(tZWait));
      // Everything this frame reads (settings, pose, focus, clocks) is read
      // after this instant (GenerateNextFrameIntoImg: liveFrameStart_).
      const long long seqStartTicks = liveSeqStartTicks_.load();
      const sim::SharedStageState::Clock::time_point frameStart = sim::SharedStageState::Clock::now();
      // Phase times of this frame (engine/base/Timing.h: ISC_TIMING, Test_ProfileCollect).
      auto tLap = sim::TimingClock::now();
      auto lap = [&tLap](const char* phase) {
         const auto now = sim::TimingClock::now();
         sim::TimingLog(phase, std::chrono::duration<double>(now - tLap).count());
         tLap = now;
      };
      sim::SimulationParams params = isc::SnapshotParams(St());
      unsigned w = FullWidth();
      unsigned h = FullHeight();

      // InvalidateStack() bumps liveConfigVersion_ from *every* property
      // handler that changes something affecting simulated frame content; a
      // bump refreshes the state cached across ticks: the static noise maps,
      // the illumination field and (BrightField) the cell field.
      long currentConfigVersion = liveConfigVersion_.load(std::memory_order_relaxed);
      if (currentConfigVersion != appliedConfigVersion || offsetMap.width != w || offsetMap.height != h)
      {
         CameraNoiseMaps(w, h, params, St().seed.load(), offsetMap, gainMap, readNoiseMap, noiseMapKey);
         shaping = ShapingFields(w, h);
         {
            const sim::ScopeSpec envSpec = isc::BuildScopeSpec(St(), 0.0, 0.0, 0.0, 0.0, 1);
            std::string err;
            darkLight = LightStateOf(envSpec, false, err);
            configLightsSample = sim::ScopeSampleIntensityKwCm2(envSpec) > 0;
         }
         if (zClampedSinceRebuild > 0)
         {
            std::ostringstream warn;
            warn << zClampedSinceRebuild << "/" << zTotalSinceRebuild << " emitter renders had a total z "
                 << "(stage offset + dye depth) beyond the PSF kernel's own z range and were clamped "
                 << "to its end plane since the last config change.";
            LogMessage(warn.str(), false);
         }
         zClampedSinceRebuild = 0;
         zTotalSinceRebuild = 0;
         flErrLogged = false;
         if (!isc::BrightFieldSelected(St()))
         {
            const std::string zWarn = isc::CellFieldZRangeWarning(St());
            if (!zWarn.empty())
               LogMessage(zWarn, false);
         }
         appliedConfigVersion = currentConfigVersion;
         std::shared_ptr<LiveStatics> st = std::make_shared<LiveStatics>();
         st->offsetMap = offsetMap;
         st->gainMap = gainMap;
         st->readNoiseMap = readNoiseMap;
         st->shaping = shaping;
         st->version = currentConfigVersion;
         aheadStatics = st;
         aheadFrameMs = 0.0;
         onDemandMs = 0.0;
         aheadOff = false;
      }
      double sx0 = 0.0, sy0 = 0.0;
      Stg().PositionXyAt(sim::SharedStageState::Clock::now(), sx0, sy0);
      // The light of this frame: the shutters of the light sources (a frame
      // rendered with other light is not taken, liveFrameLight_). BrightField
      // configures the cell field when it starts and after a setting changed.
      const long frameLight = St().lightVersion.load();
      const bool lightOn = isc::LightOn(St());
      const bool epiOn = St().epiOpen.load();
      bfActive = St().transOpen.load();   // the lamp: BrightField, alone or with the fluorescence
      if (!bfActive && bfPrefetching)
      {
         bfLive.StopPrefetch();   // the lamp is off: no focus images ahead (the scene and cache stay)
         bfPrefetching = false;
      }
      if (bfActive && cellFieldVersion != appliedConfigVersion)
      {
         std::string err;
         cellFieldOk = cellField.Configure(isc::BuildSampleSettings(St()), err);
         if (!cellFieldOk)
            LogMessage("CellField unavailable: " + err, false);
         bfErrLogged = false;
         cellFieldVersion = appliedConfigVersion;
      }

      // A setup too large for this PC's memory (sim::ScopeMemoryRefusal, checked again after any change): nothing is
      // rendered; a black frame at the exposure's pace keeps a running display going (a snap or a sequence start is
      // refused with the reason, and the reason is logged).
      if (!MemoryRefusal().empty())
      {
         std::vector<uint16_t> black(static_cast<size_t>(w) * h, 0);
         LitFrame none;
         publish(black, w, h, 0, liveFrameCounter_.load(std::memory_order_relaxed), currentConfigVersion, frameLight,
                 none, frameStart, frameStart);
         ++liveFrameCounter_;
         isc::PreciseWaiter().WaitUntil(
            frameStart + std::chrono::duration_cast<sim::SharedStageState::Clock::duration>(
                            std::chrono::duration<double, std::milli>(std::max(50.0, St().exposureMs.load()))),
            [this] { return !liveProducerRun_.load(); });
         scheduled = sim::SharedStageState::Clock::now();
         continue;
      }
      // Whether this frame is part of an acquisition (a sequence, or the
      // frame a snap woke) and whether the sample's time runs for it: always
      // (TimeWhileIdle Running), else only in an acquisition.
      const bool seqFrame = liveSeqCapture_.load() && frameStart.time_since_epoch().count() >= seqStartTicks;
      const bool acquiring = seqFrame || snapFrame;
      snapFrame = false;
      const bool timeRuns = acquiring || St().timeWhileIdle.load() == 0;
      // The sample drift (engine/motion/Drift.h): the session's walker, from 0 on
      // a fresh world. A frame shows where the sample is when it starts; the
      // sample then moves on by one step if its time runs: the exposure in an
      // acquisition (a sequence's frames then follow the stack's path for the
      // seed), the time since the last frame while idle (capped). Off: no
      // steps, the sample stays where it drifted to.
      const long driftResets = driftWorldResets_.load();
      if (driftResets != driftResetApplied_)
      {
         driftWalker_ = sim::DriftWalker(St().seed.load(), params.drift, 0);
         driftResetApplied_ = driftResets;
      }
      driftWalker_.SetSettings(params.drift);
      const sim::DriftNm liveDrift = driftWalker_.Position();
      // The drift's focus part on a 10 nm grid (fixed on purpose): a frame's focus that moves every frame refocused
      // every mean-field scene (and its bleach basis) every frame, ~0.3-0.6 s each (dSTORM's initial-ON dyes, or
      // HILO's never-lit ones that stay there); 10 nm of drift is far below the PSF's 100 nm planes. The stage's own z
      // stays exact.
      const double liveDriftZUm = std::floor(liveDrift.z / 10.0 + 0.5) * 0.01;
      // The sample's time step of this frame when its time runs (the drift's
      // and the light history's).
      const double timeStepSec =
         acquiring ? params.frameDurationSec
                   : std::min(10.0, std::max(params.frameDurationSec,
                                             std::chrono::duration<double>(frameStart - lastFrameStart).count()));
      if (params.drift.On() && timeRuns)
         driftWalker_.Step(timeStepSec);
      lastFrameStart = frameStart;
      // The FOV over the moved sample: the pose the spec, the light and the
      // clocks are read at.
      const double posX = sx0 - liveDrift.x / 1000.0, posY = sy0 - liveDrift.y / 1000.0;
      // The fluorescence frame takes the drift as its pose: the FOV over the
      // moved sample (stage - d), the focal plane dz lower in it.
      const double dx = 0.0, dy = 0.0;
      // InSiliScopeZStage's current position, read fresh every tick -- or,
      // during a sequence acquisition with an armed z sequence, the
      // sequence's next position (one per frame).
      long frameEpoch = 0;
      double zOffsetUm = Stg().NextFrameZ(&frameEpoch);
      const double sx = sx0, sy = sy0;
      // The background fades with the dose at the FOV centre.
      SyncHistoryWorld();
      const double fadeSec = lightHistory_.DoseAt(posX, posY);
      sim::RenderExtras extras = shaping.Extras(fadeSec, St().bgDecaySec.load());
      // Counter-based noise: keyed by the live frame counter, on a seed of
      // its own (live mode was never meant to reproduce precomputed frames).
      const uint32_t liveNoiseSeed = static_cast<uint32_t>(static_cast<uint64_t>(St().seed.load()) ^ 0x4C4E4F49ULL);
      const uint32_t noiseFrame = noiseCounter++;
      std::vector<uint16_t> nextFrame;
      sim::ScopeSpec spec;
      // The light of this frame's fluorescence (its movie's clock map).
      sim::LightState flLight;
      LitFrame lit;
      // The lamp's photons of this frame (x qe) into out. A new pose or setting
      // rebuilds the scene (seconds at high quality); a focus change re-images
      // it (one inverse FFT per source). Photons per pixel of the empty field
      // times the transmitted intensity (dark if the scene failed).
      auto lampInto = [&](std::vector<float>& out, double qe) {
         if (cellFieldOk && params.drift.On())
         {
            // With drift: the scene stays at an anchor pose (rebuilt when the
            // sample has moved 1 um from it) and each frame is its fine-grid
            // image shifted by the rest of the drift, the z drift interpolated
            // on a focus grid (TransmittedDriftFrames).
            if (bfLiveUsed)
            {
               bfLive.Reset();
               bfLiveUsed = false;
            }
            if (!bfAnchored || std::fabs(liveDrift.x - bfAnchor.x) > 1000.0 ||
                std::fabs(liveDrift.y - bfAnchor.y) > 1000.0)
            {
               bfAnchor = liveDrift;
               bfAnchored = true;
            }
            const sim::SampleQuery q =
               isc::SampleQueryFor(St(), sx - bfAnchor.x / 1000.0, sy - bfAnchor.y / 1000.0, zOffsetUm, w, h, params, 0.0, 0.0,
                                 0.0, 0.0, liveFrameCounter_, cellFieldTimeSec, params.frameDurationSec);
            std::string err;
            sim::BrightfieldSpec bs = isc::BuildBrightfieldSpec(St(), params, q, w, h);
            bs.marginUm = bs.Resolved().marginUm + 1.0 + params.pixelSizeNm / 1000.0;
            bool ok = bfScene.Update(cellField, bs, static_cast<uint64_t>(appliedConfigVersion), err);
            if (ok && q.zCullCentreUm != bfDriftFocus)
            {
               sim::DriftBounds zb;
               zb.zLo = -20000.0;
               zb.zHi = 20000.0;
               bfDrift.Begin(zb, std::vector<double>(1, q.zCullCentreUm));
               bfDriftFocus = q.zCullCentreUm;
            }
            ok = ok && bfDrift.Ensure(bfScene, 0, liveDrift.z, err);
            if (ok)
            {
               sim::DriftNm rest = liveDrift;
               rest.x -= bfAnchor.x;
               rest.y -= bfAnchor.y;
               bfDrift.Image(bfScene, 0, rest, bfImage);
            }
            else
            {
               bfImage.clear();
               if (!bfErrLogged)
                  LogMessage("BrightField: " + err, false);
               bfErrLogged = true;
            }
            bfLastQuery = q;
            bfQueried = true;
         }
         else if (cellFieldOk)
         {
            const sim::SampleQuery q = isc::SampleQueryFor(St(), sx, sy, zOffsetUm, w, h, params, dx, dy, dx, dy,
                                                            liveFrameCounter_, cellFieldTimeSec, params.frameDurationSec);
            std::string err;
            const sim::BrightfieldSpec bs = isc::BuildBrightfieldSpec(St(), params, q, w, h);
            if (bfScene.Valid())
               bfScene = sim::BrightfieldScene();   // the drift path's
            bfLiveUsed = true;
            const double focus = q.zCullCentreUm;
            const bool ok =
               bfLive.Image(cellField, bs, static_cast<uint64_t>(appliedConfigVersion), focus, bfImage, err);
            if (ok)
            {
               // The foci to have ready next: an armed z sequence's positions,
               // else continuing the last step, then back, then two steps.
               if (!(std::fabs(focus - bfLastFocus) <= 1e-6))
               {
                  if (bfLastFocus == bfLastFocus)
                     bfStep = focus - bfLastFocus;
                  bfLastFocus = focus;
               }
               std::vector<double> next;
               const sim::SharedStageState::ZSequence zs = Stg().GetZSequence();
               if (zs.armed && !zs.positions.empty())
               {
                  // Focus = stage z (+ the focus offset): the sequence in the same frame.
                  const double off = focus - zOffsetUm;
                  for (double p : zs.positions)
                     next.push_back(p + off);
               }
               const double s = bfStep != 0.0 ? bfStep : 0.5;
               for (double k : { 1.0, -1.0, 2.0, -2.0, 3.0 })
                  next.push_back(focus + k * s);
               if (bfStep == 0.0)
                  for (double k : { 2.0, -2.0 })
                     next.push_back(focus + k);
               bfLive.Prefetch(next);
               bfPrefetching = true;
            }
            if (!ok)
            {
               bfImage.clear();
               if (!bfErrLogged)
                  LogMessage("BrightField: " + err, false);
               bfErrLogged = true;
            }
            bfLastQuery = q;
            bfQueried = true;
         }
         const double flux = std::max(0.0, St().brightField[isc::BF_PHOTONS_PER_PX_PER_SEC].load()) *
                             params.frameDurationSec * qe;
         out.assign(static_cast<size_t>(w) * h, 0.0f);
         if (bfImage.size() == out.size())
            for (size_t i = 0; i < out.size(); ++i)
               out[i] = static_cast<float>(bfImage[i] * flux);
         lap("live.lamp");
      };
      lap("live.state");
      // Render-ahead: in a sequence acquisition whose state (settings, light,
      // pose, focus, exposure) is the previous slot's, this slot's frame comes
      // from the helper's queue; any change drops the queue and the job.
      const double exposureNowMs = GetExposure();
      const AheadStamp stamp{ currentConfigVersion, frameLight, frameEpoch, seqStartTicks, sx, sy, zOffsetUm,
                              exposureNowMs, w, h };
      const bool aheadEligible = renderAhead && !aheadOff && lightOn && epiOn && !bfActive && liveSeqCapture_.load() &&
                                 !liveSeqSkipStale_.load() && !params.drift.On() &&
                                 !liveWakeNow_.load() && aheadStatics;
      const bool stable = aheadEligible && haveLastStamp && stamp == lastStamp;
      lastStamp = stamp;
      haveLastStamp = true;
      if (!stable || !(aheadStamp == stamp))
      {
         aheadRamp = 2;
         if (!aheadQueue.empty() || aheadJobId)
         {
            aheadQueue.clear();
            CancelLiveAhead();
            aheadJobId = 0;
            sim::TimingLog("live.ahead-flush", 0.0);
         }
         aheadStamp = stamp;
      }
      bool fromQueue = false;
      sim::SharedStageState::Clock::time_point queuedStarted = frameStart;
      const long slotNow = liveFrameCounter_.load(std::memory_order_relaxed);
      if (stable)
      {
         if (aheadJobId)
         {
            // Nothing queued for this slot: wait for the batch (a frame on
            // demand would wait for it too: the batch's movie holds the movie
            // cache), unless the state changes meanwhile -- then drop it and
            // start this slot again with the new state.
            const auto now = sim::SharedStageState::Clock::now();
            const auto until = aheadQueue.empty() ? now + std::chrono::seconds(10) : now;
            bool changed = false;
            std::unique_ptr<LiveBatch> b = TakeLiveAhead(aheadJobId, &until, [&] {
               double x = 0.0, y = 0.0;
               Stg().PositionXyAt(sim::SharedStageState::Clock::now(), x, y);
               changed = liveConfigVersion_.load(std::memory_order_relaxed) != stamp.config ||
                         St().lightVersion.load() != stamp.light || liveSeqStartTicks_.load() != stamp.seqStart ||
                         Stg().zPositionUm.load() != stamp.z || x != stamp.x || y != stamp.y ||
                         GetExposure() != stamp.expMs || !liveSeqCapture_.load();
               return changed;
            });
            if (changed && !b)
            {
               aheadQueue.clear();
               CancelLiveAhead();
               aheadJobId = 0;
               haveLastStamp = false;
               sim::TimingLog("live.ahead-flush", 0.0);
               lap("live.ahead-wait");
               continue;
            }
            if (b)
            {
               if (b->ok)
               {
                  long slot = b->firstSlot;
                  long long pf = b->patternFrame0;
                  for (std::vector<uint16_t>& fr : b->frames)
                     aheadQueue.push_back({ std::move(fr), aheadJobStarted, slot++, pf++ });
                  zClampedSinceRebuild += b->zClamped;
                  zTotalSinceRebuild += b->zTotal;
                  const double perFrame = b->ms / std::max<size_t>(1, b->frames.size());
                  aheadFrameMs = aheadFrameMs > 0.0 ? 0.7 * aheadFrameMs + 0.3 * perFrame : perFrame;
                  aheadRamp = std::min(64L, 2 * std::max(aheadRamp, static_cast<long>(b->frames.size())));
                  // Slower per frame than rendering on demand: stop (else the
                  // batches pace the slots).
                  if (onDemandMs > 0.0 && aheadFrameMs > 1.15 * onDemandMs)
                  {
                     aheadOff = true;
                     LogMessage("Render-ahead off until a setting changes: a batch frame took " +
                                   std::to_string(aheadFrameMs) + " ms, one on demand " +
                                   std::to_string(onDemandMs) + " ms",
                                true);
                  }
               }
               else if (!aheadErrLogged)
               {
                  LogMessage("Render-ahead: " + b->err + " (rendering frames on demand)", false);
                  aheadErrLogged = true;
               }
               aheadJobId = 0;
            }
            else if (LiveAheadIdle())
               aheadJobId = 0;   // dropped (cancelled)
            lap("live.ahead-wait");
         }
         // Frames for slots already shown (rendered on demand meanwhile).
         while (!aheadQueue.empty() && aheadQueue.front().slot < slotNow)
         {
            aheadQueue.pop_front();
            sim::TimingLog("live.ahead-drop", 0.0);
         }
         if (!aheadQueue.empty() && aheadQueue.front().slot == slotNow)
         {
            nextFrame.swap(aheadQueue.front().adu);
            queuedStarted = aheadQueue.front().started;
            lit.patternFrame = aheadQueue.front().patternFrame;
            aheadQueue.pop_front();
            fromQueue = nextFrame.size() == static_cast<size_t>(w) * h;
            if (fromQueue)
            {
               lit.valid = true;
               lit.dtSec = params.frameDurationSec;
               lit.light = liveLightAt(currentConfigVersion, posX, posY, zOffsetUm - liveDriftZUm);
               sim::TimingLog("live.ahead-frame", 0.0);
            }
         }
      }
      if (fromQueue)
      {
         // A frame rendered ahead for this state: nothing to render.
      }
      else if (!lightOn)
      {
         // No light source open: a dark frame (offset, read noise, dark current).
         photonImg.assign(static_cast<size_t>(w) * h, 0.0f);
         sim::detector::MakeCameraOver(offsetMap, gainMap, readNoiseMap, w, h, params.Camera(), liveNoiseSeed)
            ->Frame(photonImg, noiseFrame, true, nextFrame);
         lap("live.noise");
      }
      else if (bfActive && !epiOn)
      {
         // BrightField alone: the lamp (the noise chain applies its QE).
         lampInto(photonImg, 1.0);
         sim::detector::MakeCameraOver(offsetMap, gainMap, readNoiseMap, w, h, params.Camera(), liveNoiseSeed)
            ->Frame(photonImg, noiseFrame, true, nextFrame);
         lap("live.noise");
      }
      else
      {
         // Fluorescence: this frame of the engine's movie at the current pose,
         // focus and time (one stage pose per frame; motion blur is ignored).
         // At the sample's time, under this frame's light (its dyes' clocks:
         // the history's map).
         spec = isc::BuildScopeSpec(St(), posX, posY, zOffsetUm - liveDriftZUm, lightHistory_.T(), 1);
         // The frame program's index: the next taken frame's (a sequence's frames count at publish, a snap's when it
         // is taken, idle frames not at all: an idle frame shows the state the next snap will have).
         spec["frame0"] = static_cast<double>(Stg().patternFrame.load());
         lit.patternFrame = Stg().patternFrame.load();
         flLight = liveLightAt(currentConfigVersion, posX, posY, zOffsetUm - liveDriftZUm);
         lap("live.spec+clock");
         std::vector<float> sensorImg;   // the frame's photons at the sensor (photonImg: its electrons in the mean)
         sim::FluorescenceMovie fm;
         fm.CarryRunningImages(true);
         fm.AnchorMeanField(params.drift.On());   // (a pose that moves every frame)
         std::string err;
         bool rendered = false;
         const auto tOnDemand = sim::TimingClock::now();
         // The shared GPU hosts (waiting for a batch of the render-ahead
         // helper, like the movie cache: a CPU frame here would switch the
         // shared mean-field scenes out of their GPU mode and back).
         std::unique_lock<std::mutex> gpuLock(liveGpu_.m, std::defer_lock);
         const bool useGpu = St().useGpu.load();
         if (useGpu)
            gpuLock.lock();
         const bool begun = fm.Begin(spec, false, err, useGpu ? WideFieldGpu(liveGpu_.wf, liveGpu_.wfTried) : nullptr,
                                     &lightHistory_, &flLight);
         lap("live.begin");
         if (!begun)
         {
            if (!flErrLogged)
               LogMessage("Fluorescence: " + err, false);
            flErrLogged = true;
         }
         else
         {
            const sim::FluorescenceSimplePlan plan = fm.SimplePlan();
            // The GPU splats the blinks and adds the noise; the continuous
            // populations and the lamp come from the CPU as one photon image.
            if (useGpu && aheadStatics && PrepareLiveGpu(plan, w, h, *aheadStatics, params))
            {
               const size_t n = static_cast<size_t>(w) * h;
               std::vector<float> extraImg, extraSensor;   // the electrons in the mean, the photons at the sensor
               bool extraOk = true;
               if (plan.populations)
               {
                  const auto tPops = sim::TimingClock::now();
                  sim::FluorescenceFrameOptions opt;
                  opt.populationsOnly = true;
                  opt.onPhotons = [&](long, const std::vector<float>& sensor, const std::vector<float>& electrons) {
                     extraImg = electrons;
                     extraSensor = sensor;
                     return true;
                  };
                  sim::ScopeMovieInfo info;
                  extraOk = fm.Render([](long, const std::vector<uint16_t>&) { return true; }, info, err, nullptr,
                                      &opt) && extraImg.size() == n;
                  sim::TimingLog("gpu.populations", sim::TimingSince(tPops));
               }
               if (extraOk && bfActive)
               {
                  // Both lights: the lamp's photons at the sensor, and x the QE at its wavelength.
                  std::vector<float> lampPhotons;
                  lampInto(lampPhotons, 1.0);
                  const float lampQe = static_cast<float>(isc::BrightFieldQe(St()));
                  if (extraImg.size() != n || extraSensor.size() != n)
                  {
                     extraImg.assign(n, 0.0f);
                     extraSensor.assign(n, 0.0f);
                  }
                  for (size_t i = 0; i < n && i < lampPhotons.size(); ++i)
                  {
                     extraSensor[i] += lampPhotons[i];
                     extraImg[i] += lampPhotons[i] * lampQe;
                  }
               }
               std::vector<sim::GpuSplatEmitter> ems;
               const auto tGpu = sim::TimingClock::now();
               // At the spec's focus: the stage z less the z drift (as the CPU path).
               // Binned or mean-field blinks are in extraImg.
               for (size_t gi = 0; gi < plan.groups.size(); ++gi)
               {
                  const sim::FluorescenceSimpleGroup& sg = plan.groups[gi];
                  if (!sg.splatFrame.empty() && sg.splatFrame[0])
                     sim::CollectGpuEmitters(*sg.events, 0, w, h, params.pixelSizeNm, sg.photonsPerBlink, dx, dy,
                                             *sg.kernel, sim::ScopeSpecGet(spec, "z"), &extras, ems,
                                             &zClampedSinceRebuild, &zTotalSinceRebuild, static_cast<int>(gi),
                                             sg.minPhotons);
               }
               sim::TimingLog("gpu.collect", sim::TimingSince(tGpu));
               const auto tGpuRender = sim::TimingClock::now();
               if (extraOk)
               {
                  liveGpu_.splat->SetLightQe(plan.GroupQes(), plan.backgroundQe);
                  rendered = liveGpu_.splat->RenderFrame(ems, params.Camera(), extras.backgroundScale, liveNoiseSeed,
                                                         noiseFrame, nextFrame, err,
                                                         extraImg.size() == n ? &extraImg : nullptr,
                                                         extraSensor.size() == n ? &extraSensor : nullptr);
               }
               sim::TimingLog("gpu.splat+noise", sim::TimingSince(tGpuRender));
               if (!rendered && extraOk)
               {
                  LogMessage("GPU frame render failed, continuing on the CPU: " + err, false);
                  SetGpuStatus("CPU (GPU render failed: " + err + ")");
                  liveGpu_.failedAt = currentConfigVersion;
               }
            }
            else if (!plan.ok && useGpu && liveGpu_.failedAt != currentConfigVersion && !fm.HasPopulations())
               SetGpuStatus("CPU (no blinking label for the GPU splat)");
            if (!rendered)
            {
               sim::FluorescenceFrameOptions opt;
               const double bgScale = extras.backgroundScale;
               if (bgScale != 1.0)
                  opt.backgroundScale = [bgScale](long) { return bgScale; };
               opt.onPhotons = [&](long, const std::vector<float>& sensor, const std::vector<float>& electrons) {
                  photonImg = electrons;
                  sensorImg = sensor;
                  return true;
               };
               sim::ScopeMovieInfo info;
               if (fm.Render([](long, const std::vector<uint16_t>&) { return true; }, info, err, nullptr, &opt))
                  rendered = true;
               else if (!flErrLogged)
               {
                  LogMessage("Fluorescence: " + err, false);
                  flErrLogged = true;
               }
            }
         }
         if (gpuLock.owns_lock())
            gpuLock.unlock();
         lap("live.render");
         if (!rendered || nextFrame.size() != static_cast<size_t>(w) * h)
         {
            if (!rendered || photonImg.size() != static_cast<size_t>(w) * h)
               photonImg.assign(static_cast<size_t>(w) * h, 0.0f);
            if (!rendered || sensorImg.size() != photonImg.size())
               sensorImg = photonImg;
            if (bfActive)
            {
               // Both lights: the lamp's photons at the sensor, and x the QE at its wavelength as electrons.
               std::vector<float> lampPhotons;
               lampInto(lampPhotons, 1.0);
               const float lampQe = static_cast<float>(isc::BrightFieldQe(St()));
               for (size_t i = 0; i < photonImg.size() && i < lampPhotons.size(); ++i)
               {
                  sensorImg[i] += lampPhotons[i];
                  photonImg[i] += lampPhotons[i] * lampQe;
               }
            }
            // (the photons at the sensor with the frame's quantum efficiency per pixel: both images are used up)
            sim::detector::MakeCameraOver(offsetMap, gainMap, readNoiseMap, w, h, params.Camera(), liveNoiseSeed)
               ->FrameInPlace(sensorImg, &photonImg, noiseFrame, true, nextFrame);
         }
         lap("live.noise");
         if (rendered)
         {
            const double ms = sim::TimingSince(tOnDemand) * 1000.0;   // with the noise, as a batch
            onDemandMs = onDemandMs > 0.0 ? 0.7 * onDemandMs + 0.3 * ms : ms;
         }
         // This frame lights the FOV and its margin for one exposure (counted
         // when it is taken).
         if (rendered)
         {
            lit.valid = true;
            lit.dtSec = params.frameDurationSec;
            lit.light = flLight;
         }
      }
      cellFieldTimeSec += params.frameDurationSec;
      lit.driftNm[0] = liveDrift.x;
      lit.driftNm[1] = liveDrift.y;
      lit.driftNm[2] = liveDrift.z;
      // The frame's light goes into the history now (the next frame sees it)
      // when it lights the sample: light reaches it, and the frame is an
      // acquisition's or the lasers' shutter was opened on purpose while the
      // sample's time runs idle. A snap's frame not counted here is counted
      // when the snap takes it. Otherwise, while the sample's time runs, it
      // runs on in the dark (once light has reached the sample: before, every
      // dye is fresh, LightHistory::Lit).
      if (lit.valid && !configLightsSample)
         lit.valid = false;
      // The acquisition's frame as of now: a sequence may have stopped and another started while this frame
      // rendered (its flag above was read at its start); it is then stale for the new one (the consumer skips it)
      // and must not step the new one's frame program or light (2026-10-31: a SIM sequence began at index 1).
      const bool seqFrameNow = seqFrame && liveSeqCapture_.load() &&
                               frameStart.time_since_epoch().count() >= liveSeqStartTicks_.load();
      {
         std::lock_guard<std::mutex> tg(liveTakeMutex_);
         if (lit.valid && (seqFrameNow || (timeRuns && St().epiExplicit.load())))
         {
            lightHistory_.Advance(lit.dtSec, lit.light);
            lit.counted = true;
         }
         if (seqFrameNow)
         {
            // The frame program steps with every frame an acquisition takes (dark ones too).
            Stg().patternFrame.fetch_add(1);
            lit.patternCounted = true;
         }
         else if (timeRuns && !(lit.valid && acquiring) && lightHistory_.Lit())
            lightHistory_.Advance(timeStepSec, darkLight);
      }
      publish(nextFrame, w, h, frameEpoch, liveFrameCounter_.load(std::memory_order_relaxed), currentConfigVersion, frameLight,
              lit, queuedStarted, frameStart);
      lap("live.publish");
      sim::TimingLog("live.frame", std::chrono::duration<double>(sim::SharedStageState::Clock::now() - frameStart).count());
      ++liveFrameCounter_;
      // The next batch (aheadK below), handed to the helper
      // when it is idle and fewer than that are queued, for the slots after
      // the queued frames. It starts at the sample's time plus the frames
      // before its first slot not yet counted (the queue), under their light:
      // exactly what publishing them will add.
      static const long aheadKFixed = [] {
         const char* e = std::getenv("ISC_AHEAD_K");   // investigation knob: a fixed batch size
         return e ? std::max(0L, std::min(64L, std::atol(e))) : 0L;
      }();
      // About 300 ms of frames, 2-16 (docs/dev/PERF_PASS.md: a batch's setup and
      // events query, 10-35 ms, spread over more frames; past 16 the splat
      // itself is the cost), from 2 after a change.
      const long aheadKMax = std::max(2L, std::min(16L, std::lround(300.0 / std::max(1.0, exposureNowMs))));
      const long aheadK = aheadKFixed > 0 ? aheadKFixed : std::min(aheadKMax, aheadRamp);
      if (stable && !aheadJobId && aheadQueue.size() < static_cast<size_t>(aheadK) && LiveAheadIdle())
      {
         std::unique_ptr<LiveBatchJob> job(new LiveBatchJob());
         job->id = ++aheadNextId;
         job->spec = isc::BuildScopeSpec(St(), sx, sy, zOffsetUm, 0.0, aheadK);
         job->params = params;
         job->w = w;
         job->h = h;
         job->zOffsetUm = zOffsetUm;
         job->statics = aheadStatics;
         job->decaySec = St().bgDecaySec.load();
         job->noiseSeed = liveNoiseSeed;
         job->noiseBase = noiseCounter;
         noiseCounter += static_cast<uint32_t>(aheadK);
         job->useGpu = St().useGpu.load();
         SyncHistoryWorld();
         const long nextSlot = liveFrameCounter_.load(std::memory_order_relaxed);
         job->firstSlot = aheadQueue.empty() ? nextSlot : aheadQueue.back().slot + 1;
         const long ahead = std::max(0L, job->firstSlot - nextSlot);
         // The queued frames before its first slot light the sample when they
         // are published (a sequence acquisition's frames), with the beam's
         // light (no drift with render-ahead); its movie reads the history's
         // map under that light.
         job->light = liveLightAt(currentConfigVersion, sx, sy, zOffsetUm);
         double t0 = 0.0, fade0 = 0.0;
         {
            std::lock_guard<std::mutex> tg(liveTakeMutex_);
            t0 = lightHistory_.T();
            fade0 = lightHistory_.DoseAt(sx, sy);
         }
         job->spec["start-sec"] = t0 + ahead * params.frameDurationSec;
         job->patternFrame0 = Stg().patternFrame.load() + ahead;
         job->spec["frame0"] = static_cast<double>(job->patternFrame0);
         // Frame f's background fade: the dose at the FOV centre then.
         const double fadeRate = lightHistory_.DoseRate(job->light, sx, sy);
         for (long f = 0; f < aheadK; ++f)
            job->fadeSec.push_back(fade0 + (ahead + f) * params.frameDurationSec * fadeRate);
         aheadJobId = job->id;
         aheadJobK = aheadK;
         aheadJobStarted = sim::SharedStageState::Clock::now();
         SubmitLiveAhead(std::move(job));
         lap("live.ahead-submit");
      }

      double exposureMs = GetExposure();
      // Batches slower than the exposure: their frames spread evenly over
      // the time a batch takes (not a burst after each).
      if (stable && aheadFrameMs > 0.0 && (aheadJobId || !aheadQueue.empty()))
         exposureMs = std::max(exposureMs, aheadFrameMs);
      scheduled += std::chrono::duration_cast<sim::SharedStageState::Clock::duration>(
         std::chrono::duration<double, std::milli>(exposureMs));
      const auto nowAfter = sim::SharedStageState::Clock::now();
      if (scheduled < nowAfter)
         scheduled = nowAfter;   // rendering took longer than the exposure: no catch-up burst
      double sleepMs = std::chrono::duration<double, std::milli>(scheduled - nowAfter).count();
      // Spend the wait pre-loading the dyes a stage move would need next (the
      // whole z column and an xy margin around the FOV), so focusing and
      // nearby moves do not stall a frame on generating them.
      if (sleepMs > kCellFieldPrefetchSlackMs && !liveWakeNow_.load() && !aheadJobId && aheadQueue.empty())
      {
         const auto tPrefetch = sim::SharedStageState::Clock::now();
         // Not with the lamp on: BrightField reads only the cells' geometry
         // (its scene is rebuilt on a pose change), and the dye prefetch of a
         // whole z column overran its budget by half a second (one work item
         // is checked against the budget only when it ends), stalling frames.
         if (!bfActive && !spec.empty())
         {
            sim::PrefetchScope(spec, kCellFieldPrefetchMarginUm, sleepMs - kCellFieldPrefetchSlackMs, &lightHistory_,
                               &flLight);
         }
         const double took =
            std::chrono::duration<double, std::milli>(sim::SharedStageState::Clock::now() - tPrefetch).count();
         sim::TimingLog("live.prefetch", took / 1000.0);
         if (took > livePrefetchMaxMs_.load())
         {
            livePrefetchMaxMs_ = took;
            livePrefetchBudgetMs_ = sleepMs - kCellFieldPrefetchSlackMs;
         }
      }
      const auto tWait = sim::TimingClock::now();
      waiter.WaitUntil(scheduled, [this] { return !liveProducerRun_.load() || liveWakeNow_.load(); });
      sim::TimingLog("live.idle", sim::TimingSince(tWait));
      if (liveWakeNow_.exchange(false))
      {
         scheduled = sim::SharedStageState::Clock::now();   // a snap: its frame starts now
         snapFrame = true;
      }
   }
}

///////////////////////////////////////////////////////////////////////////////
// Frame delivery (shared by SnapImage / RunSequenceOnThread)
///////////////////////////////////////////////////////////////////////////////

void CInSiliScopeCamera::CropFullFrameIntoImg(const std::vector<uint16_t>& fullFrame, unsigned fullW, unsigned fullH)
{
   if (fullFrame.size() != static_cast<size_t>(fullW) * fullH)
      return;

   MMThreadGuard g(imgPixelsLock_);
   unsigned x = std::min(roiX_, fullW);
   unsigned y = std::min(roiY_, fullH);
   unsigned w = std::min(roiXSize_, fullW - x);
   unsigned h = std::min(roiYSize_, fullH - y);
   if (img_.Width() != w || img_.Height() != h || img_.Depth() != 2)
      img_.Resize(w, h, 2);

   unsigned char* dst = img_.GetPixelsRW();
   for (unsigned row = 0; row < h; ++row)
   {
      const uint16_t* srcRow = fullFrame.data() + static_cast<size_t>(y + row) * fullW + x;
      std::memcpy(dst + static_cast<size_t>(row) * w * 2, srcRow, static_cast<size_t>(w) * 2);
   }
}

bool CInSiliScopeCamera::GenerateNextFrameIntoImg(bool interruptible)
{
   if (acqMode_ == SMLM_MODE_LIVE)
   {
      // Wait for LiveProducerLoop to actually swap in a frame we haven't
      // consumed yet, rather than immediately copying frontFrame_: without
      // this, a consumer pulling faster than the producer's exposure-paced
      // tick (e.g. right after StartSequenceAcquisition, or a short
      // interval) would re-copy the still-current frontFrame_ and deliver
      // an exact duplicate. Waiting instead turns that into a timing
      // stutter -- the correct behavior, since the "duplicate" frame simply
      // hadn't been simulated yet.
      std::vector<uint16_t> frameCopy;
      unsigned w, h;
      long seq;
      LitFrame lit;
      // Only frames rendered with the settings of this moment: one already in
      // flight when a property changed would show the old settings. A snap
      // takes a frame started after it was called (one in flight would show
      // the stage pose before a move, and its illumination clocks would miss
      // the previous snap's light); a sequence acquisition, frames started
      // after it began.
      const long configNow = liveConfigVersion_.load(std::memory_order_relaxed);
      const long lightNow = St().lightVersion.load();
      const sim::SharedStageState::Clock::time_point takeAfter =
         interruptible ? sim::SharedStageState::Clock::time_point(
                            sim::SharedStageState::Clock::duration(liveSeqStartTicks_.load()))
                       : sim::SharedStageState::Clock::now();
      // A snap: a producer waiting for its next tick starts this frame now.
      if (!interruptible)
         liveWakeNow_ = true;
      const auto tTake = sim::TimingClock::now();
      sim::SharedStageState::Clock::time_point published;
      for (;;)
      {
         {
            MMThreadGuard g(frontFrameLock_);
            seq = liveFrameSeq_.load(std::memory_order_relaxed);
            // A z-sequence acquisition takes only frames rendered after it
            // started (their focus is the sequence's).
            // A sequence (interruptible) takes only frames rendered after its
            // drift restart.
            const bool stale = (interruptible && liveSeqSkipStale_.load() && liveFrameEpoch_ < liveSeqEpoch_.load()) ||
                               liveFrameConfig_ < configNow || liveFrameLight_ < lightNow ||
                               liveFrameStart_ < takeAfter;
            if (stale && seq != lastConsumedLiveFrameSeq_)
            {
               lastConsumedLiveFrameSeq_ = seq;
               {
                  std::lock_guard<std::mutex> tg(liveTakeMutex_);
                  liveTakenSeq_ = seq;
               }
               liveCv_.notify_all();
            }
            else if (seq != lastConsumedLiveFrameSeq_)
            {
               frameCopy = frontFrame_;
               w = liveFrameW_;
               h = liveFrameH_;
               lit = liveFrameLit_;
               published = liveFramePublished_;
               break;
            }
         }
         if (!liveProducerRun_.load())
            return false;
         if (interruptible && thd_ && thd_->IsStopped())
            return false;
         // Woken by the next publish (the timeout only re-checks the stop flags).
         std::unique_lock<std::mutex> lk(liveCvMutex_);
         liveCv_.wait_for(lk, std::chrono::milliseconds(5),
                          [&] { return liveFrameSeq_.load() != seq || !liveProducerRun_.load(); });
      }
      lastConsumedLiveFrameSeq_ = seq;
      const auto tTaken = sim::TimingClock::now();
      {
         // The frame was taken: a snap's light goes into the light history
         // now unless its publish counted it.
         std::lock_guard<std::mutex> tg(liveTakeMutex_);
         if (lit.valid && !lit.counted)
            lightHistory_.Advance(lit.dtSec, lit.light);
         if (!lit.patternCounted)
            Stg().patternFrame.fetch_add(1);   // (a snap: the frame program steps as it is taken)
         liveTakenSeq_ = seq;
      }
      for (int k = 0; k < 3; ++k)
         takenDriftNm_[k] = lit.driftNm[k];
      takenPatternFrame_ = lit.patternFrame;
      liveCv_.notify_all();   // a hardware z stack's producer waits for this
      sim::TimingLog(interruptible ? "mm.wait-frame (sequence)" : "mm.wait-frame (snap)",
                     std::chrono::duration<double>(tTaken - tTake).count());
      sim::TimingLog("mm.frame-age", std::chrono::duration<double>(tTaken - published).count());
      CropFullFrameIntoImg(frameCopy, w, h);
      sim::TimingLog("mm.copy+history", sim::TimingSince(tTaken));
      return true;
   }

   // Precomputed mode: auto-trigger generation on first use so a user who
   // never touches GenerateStack still gets working frames. This wait can
   // take seconds for a large stack; when called from the sequence thread
   // (interruptible), bail out early if a stop was requested in the
   // meantime so StopSequenceAcquisition() isn't blocked for the whole
   // duration of generation -- generation itself keeps running in the
   // background and will be picked up by the next Snap/sequence start.
   if (!stackReady_.load())
   {
      StartStackGeneration();
      while (!stackReady_.load())
      {
         if (interruptible && thd_ && thd_->IsStopped())
            return false;
         CDeviceUtils::SleepMs(5);
      }
   }

   std::vector<uint16_t> frame;
   unsigned fullW, fullH;
   {
      MMThreadGuard g(imgPixelsLock_);
      if (stack_.empty())
         return false;
      if (playbackIndex_ >= static_cast<long>(stack_.size()))
         playbackIndex_ = stackLoop_ ? 0 : static_cast<long>(stack_.size()) - 1;

      long idx = playbackIndex_;
      frame = stack_[static_cast<size_t>(idx)];
      fullW = stackFrameW_;
      fullH = stackFrameH_;
      if (idx == static_cast<long>(stack_.size()) - 1 && !stackLoop_)
         endOfStackReached_ = true;
      playbackIndex_++;
   }
   CropFullFrameIntoImg(frame, fullW, fullH);
   return true;
}

///////////////////////////////////////////////////////////////////////////////
// Property handlers
///////////////////////////////////////////////////////////////////////////////

int CInSiliScopeCamera::OnBinning(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
   {
      pProp->Set(binSize_);
   }
   else if (eAct == MM::AfterSet)
   {
      if (IsCapturing())
         return DEVICE_CAMERA_BUSY_ACQUIRING;

      long b;
      pProp->Get(b);
      if (b <= 0)
         return DEVICE_ERR;
      binSize_ = b;
      St().binning = b;
      ApplyFrameSizeChange();
   }
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnGenerateStack(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
   {
      pProp->Set(0L);
   }
   else if (eAct == MM::AfterSet)
   {
      long v;
      pProp->Get(v);
      if (v != 0)
      {
         StartStackGeneration();
         pProp->Set(0L);
      }
   }
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnStackStatus(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
   {
      if (stackGenerating_.load())
      {
         std::ostringstream os;
         os << "Generating " << stackFramesGenerated_.load() << "/" << stackLength_;
         pProp->Set(os.str().c_str());
      }
      else if (stackReady_.load())
      {
         std::ostringstream os;
         os << "Ready (" << stack_.size() << " frames)";
         pProp->Set(os.str().c_str());
      }
      else
      {
         pProp->Set("Idle");
      }
   }
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnStackLength(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
      pProp->Set(stackLength_);
   else if (eAct == MM::AfterSet)
   {
      long v = 0;
      pProp->Get(v);
      v = std::max(1L, std::min(100000L, v));
      if (v != stackLength_)
      {
         stackLength_ = v;
         InvalidateStack();
      }
   }
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnEndOfStackReached(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
      pProp->Set(endOfStackReached_ ? "Yes" : "No");
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnActualFrameIntervalMs(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
      pProp->Set(actualFrameIntervalMs_.load(std::memory_order_relaxed));
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnProfileCollect(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
      pProp->Set(sim::TimingCollect().load() ? "On" : "Off");
   else if (eAct == MM::AfterSet)
   {
      std::string v;
      pProp->Get(v);
      sim::TimingCollect() = v == "On";
      sim::TimingProfileTake();   // start afresh
   }
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnProfileWriteTo(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::AfterSet)
   {
      std::string path;
      pProp->Get(path);
      if (path.empty())
         return DEVICE_OK;
      std::ofstream f(path, std::ios::binary);
      if (!f)
         return DEVICE_INVALID_PROPERTY_VALUE;
      f << sim::TimingProfileTake() << "\n";
   }
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnLivePrefetchMs(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
   {
      std::ostringstream o;
      o << std::fixed << std::setprecision(1) << livePrefetchMaxMs_.exchange(0.0) << "/"
        << livePrefetchBudgetMs_.exchange(0.0);
      pProp->Set(o.str().c_str());
   }
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnDriftNm(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
   {
      std::ostringstream o;
      o << std::setprecision(10) << takenDriftNm_[0].load() << " " << takenDriftNm_[1].load() << " "
        << takenDriftNm_[2].load();
      pProp->Set(o.str().c_str());
   }
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnLiveRenderMs(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::BeforeGet)
      pProp->Set(liveRenderMs_.load(std::memory_order_relaxed));
   return DEVICE_OK;
}

int CInSiliScopeCamera::OnExposureProperty(MM::PropertyBase* pProp, MM::ActionType eAct)
{
   if (eAct == MM::AfterSet)
   {
      // Every rate is converted to a frame with the exposure (SnapshotParams),
      // so the precomputed stack must regenerate. The live loop reads it fresh
      // every tick and none of its cached state depends on it, so this skips
      // the live rebuild (it would recompute the PSF kernel for nothing).
      double v = 0;
      pProp->Get(v);
      St().exposureMs = v;
      InvalidateStackOnly();
   }
   return DEVICE_OK;
}

void CInSiliScopeCamera::SettingsChanged(isc::Invalidate what)
{
   if (what == isc::Invalidate::All)
      InvalidateStack();
   else if (what == isc::Invalidate::Stack)
      InvalidateStackOnly();
   else if (what == isc::Invalidate::Live)
      liveConfigVersion_.fetch_add(1, std::memory_order_relaxed);
}

void CInSiliScopeCamera::StartPsfPreload()
{
   if (psfPreloadThread_.joinable())
      psfPreloadThread_.join();
   if (static_cast<sim::PsfModelKind>(St().psfModel.load()) == sim::PsfModelKind::Gaussian)
      return;
   // The kernels of the current settings' dye states (the engine's prepare
   // movie: world, FOV blocks and kernels, no frames) on a background thread.
   double sx = 0.0, sy = 0.0;
   Stg().PositionXyAt(sim::SharedStageState::Clock::now(), sx, sy);
   sim::ScopeSpec spec = isc::BuildScopeSpec(St(), sx, sy, Stg().zPositionUm.load(), 60.0, 1);
   spec["prepare"] = 1;
   psfPreloadThread_ = std::thread([this, spec]() {
      const sim::TimingScope timing("init.preload (background)");
      LogMessage("PSF: preloading the kernels of the current settings in the background.");
      sim::ScopeMovieInfo info;
      std::string err;
      if (!sim::RenderScopeMovie(spec, [](long, const std::vector<uint16_t>&) { return true; }, info, err))
         LogMessage("PSF preload failed (the first frame computes the kernel instead): " + err, false);
   });
}

