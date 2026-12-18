// SPDX-License-Identifier: BSD-3-Clause
// What image formation hands the detector for a batch of frames: the expected photons at the sensor, in host memory or on a device.
// (2026-12-17, the engine as libraries, phase 6: an Imager makes it (EndBatch), a Camera takes it (Batch); with a GPU
// imager and a GPU camera of the same device the expected image never comes back to the host between them.)
#pragma once

#include <string>
#include <vector>

namespace sim {
namespace imaging {

// A batch's expected images where they are on a device (a GPU buffer): the stages of that device read them there,
// anyone else asks for them in host memory.
class DeviceImages
{
public:
   virtual ~DeviceImages() = default;
   // The batch into its host images after all (the device failed, or the reader is not of the device): true when
   // they hold the whole expected photons from here on.
   virtual bool ToHost(std::string& err) = 0;
};

struct ExpectedBatch
{
   // images 0 .. frames - 1, width * height photons each. device unset: the frames' expected photons. Set: the light
   // the device did not make (it has it, added to its own, as its frames' expected photons).
   std::vector<std::vector<float>>* host = nullptr;
   long frames = 0;
   // Host images only: the expected electrons beside the expected photons at the sensor (each light term's photons x
   // its quantum efficiency); null: one quantum efficiency for the frame (the camera's).
   std::vector<std::vector<float>>* electrons = nullptr;
   DeviceImages* device = nullptr;
};

} // namespace imaging
} // namespace sim
