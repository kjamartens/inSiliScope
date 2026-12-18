/* SPDX-License-Identifier: BSD-3-Clause */
/* Image formation's C ABI (the engine as libraries, phase 8): the microscope's point spread function as a z stack,
 * for use without the rest of the engine (the shared library insiliscope_imaging; from Python: ctypes).
 *
 * The model is the engine's default, GibsonLanniZernike: a scalar Gibson-Lanni pupil with Zernike aberrations and an
 * optional double-helix mask (no apodization or polarization). The style of insiliscope.h: an opaque handle, settings
 * by name and number, caller buffers, -1 on an error (the text: isc_imaging_psf_error), no exceptions across.
 *
 * Settings (isc_imaging_psf_set; the engine's defaults in brackets):
 *   wavelength-nm [660]       na [1.4]            n-immersion [1.518]     n-sample [1.518]
 *   pixel-nm [100]            the camera pixel in the sample
 *   oversampling [6]          kernel samples per camera pixel, per axis (1-16)
 *   max-sample-nm [15]        the samples are made no finer than needed to stay at most this far apart (0: no cap)
 *   half-width-nm [7000]      the kernel's half-width, a minimum (grown to 3 Rayleigh radii); 100-20000
 *   z-range-um [7]            the stack's span              z-step-um [0.1]   the planes' spacing
 *   working-distance-um [150] sample-depth-nm [0]           (Gibson-Lanni: the emitter's depth below the coverslip)
 *   pupil-samples [0]         pupil samples per axis (0: as many as the window needs)
 *   zernike-preset [9]        0 None, 1-3 astigmatism weak / moderate / strong, 4-5 coma, 6-7 spherical, 8 trefoil,
 *                             9 MixedRealisticObjective, 10 SaddlePoint, 11-12 ExtendedRange(Strong); sets all 28
 *   zernike.<j>               one coefficient in waves, OSA / ANSI index j = 0..27 (5 vertical astigmatism,
 *                             12 primary spherical)
 *   mask [0]                  0 None, 1 DoubleHelix     mask-modes [5] (2-8)     mask-waist [1] pupil radii
 * With the defaults a stack is 71 planes of 841 x 841 samples (200 MB, about a second).
 */
#ifndef INSILISCOPE_IMAGING_H
#define INSILISCOPE_IMAGING_H

#include <stdint.h>

#ifndef ISC_API
#if defined(__EMSCRIPTEN__)
#include <emscripten/emscripten.h>
#define ISC_API EMSCRIPTEN_KEEPALIVE
#elif defined(ISC_SHARED_BUILD) && defined(_WIN32)
#define ISC_API __declspec(dllexport)
#elif defined(ISC_SHARED_BUILD)
#define ISC_API __attribute__((visibility("default")))
#else
#define ISC_API
#endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

#define ISC_IMAGING_ABI_VERSION 1
ISC_API int32_t isc_imaging_abi_version(void);

typedef struct IscPsf IscPsf;
ISC_API IscPsf* isc_imaging_psf_new(void);
ISC_API void isc_imaging_psf_free(IscPsf* p);
/* 0, or -1 for a name it does not know or a value out of range (isc_imaging_psf_error says which). */
ISC_API int32_t isc_imaging_psf_set(IscPsf* p, const char* name, double value);
ISC_API const char* isc_imaging_psf_error(const IscPsf* p);

/* Computes the stack of the settings as they are (kept in the handle until a setting changes) and describes it:
 * out[0] planes, [1] samples per side of a plane (odd: the emitter is at the middle sample), [2] samples per camera
 * pixel, [3] the sample spacing in nm, [4] the plane spacing in nm, [5] the index of the in-focus plane, (planes - 1)
 * / 2: plane k is the image at a defocus of (k - focus) x the plane spacing (the emitter's height less the focal
 * plane's).
 * Returns the numbers written (6), or -1. */
#define ISC_IMAGING_PSF_INFO 6
ISC_API int32_t isc_imaging_psf_compute(IscPsf* p, double* out, int32_t cap);

/* Copies n planes from plane z0 into out (n x side x side floats, rows of x; cap in floats). Each plane sums to 1:
 * a photon's probability per sample. Plane k holds the defocus (k - focus) x the plane spacing. Returns the floats
 * written, or -1 (not computed, planes out of range, cap too small). */
ISC_API int64_t isc_imaging_psf_planes(IscPsf* p, int32_t z0, int32_t n, float* out, int64_t cap);

#ifdef __cplusplus
}
#endif
#endif
