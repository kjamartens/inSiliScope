// SPDX-License-Identifier: BSD-3-Clause
// One emitter of one frame as a GPU splat reads it (the record the D3D11 and WGSL splat shaders share).
// (Was in GpuSimD3D11.h; a header of its own since 2026-12-08, so the CPU code that fills the records needs no GPU header.)
#pragma once

#include <cstdint>

namespace sim {

// One emitter of one frame, as the GPU reads it: SplatSetup() output plus
// its total photons for the frame (overlap, brightness and illumination
// already folded in), its z plane and kernel. 64 bytes, matching the HLSL
// struct.
struct GpuSplatEmitter
{
   int32_t x0, y0, bx, by;
   int32_t plane;   // the z plane | the kernel's index (SetKernels) << 16
   int32_t nTaps;
   float photons;
   int32_t cutRadius2;   // the halo cut's largest dx^2 + dy^2 at this plane (PsfHaloSpans::radius2); no cut: INT32_MAX
   float wx[4];
   float wy[4];
};

} // namespace sim
