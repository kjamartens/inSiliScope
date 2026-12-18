/* SPDX-License-Identifier: BSD-3-Clause */
/* The detector's C ABI (the engine as libraries, phase 8): a camera that turns the photons at its sensor into a
 * frame in ADU, for use without the rest of the engine (the shared library insiliscope_detector; from Python:
 * ctypes).
 *
 * The chain (spec/ALGORITHM.md "Photons at the sensor, then the detector"): the photons' shot noise (Poisson), each
 * photon an electron with the quantum efficiency (binomial), the dark counts (Poisson; an EMCCD's clock-induced
 * charge and its gain register too), read noise, gain, the per-pixel offset, rounded to 16 bits. The per-pixel maps
 * (offset, gain, read noise) are a function of the seed and the settings; the draws of a frame of the seed, the frame
 * number and the pixel: the same call gives the same frame.
 *
 * The style of insiliscope.h: an opaque handle, settings by name and number, caller buffers, -1 on an error (the
 * text: isc_detector_camera_error). Settings (isc_detector_camera_set; the engine's defaults in brackets):
 *   qe [0.85]              quantum efficiency (where no electron image is given)
 *   dark-per-sec [1.03]    dark current, electrons per pixel per second       exposure-ms [50]
 *   gain [0.25]            electrons per ADU         offset [100]  ADU        offset-std [0.5]  ADU, per pixel
 *   read-noise [1.2]       electrons rms
 *   gain-std-pct [0.5]     per-pixel gain spread, %  read-noise-std-pct [20]  per-pixel read-noise spread, %
 *                          (sCMOS; an EMCCD takes neither)
 *   emccd [0]              1: the electron-multiplying path      em-gain [300]      cic [0.002] electrons per frame
 *   bit-depth [16]         (EMCCD)                   seed [42]
 */
#ifndef INSILISCOPE_DETECTOR_H
#define INSILISCOPE_DETECTOR_H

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

#define ISC_DETECTOR_ABI_VERSION 1
ISC_API int32_t isc_detector_abi_version(void);

typedef struct IscCamera IscCamera;
ISC_API IscCamera* isc_detector_camera_new(void);
ISC_API void isc_detector_camera_free(IscCamera* c);
/* 0, or -1 for a name it does not know or a value out of range (isc_detector_camera_error says which). */
ISC_API int32_t isc_detector_camera_set(IscCamera* c, const char* name, double value);
ISC_API const char* isc_detector_camera_error(const IscCamera* c);

/* A frame from the EXPECTED photons at the sensor (w x h floats, rows of x): both stages, the shot noise and the
 * detector. electrons, when not NULL: the expected electrons per pixel (the photons x each light source's own quantum
 * efficiency), so the detector draws with their ratio per pixel; NULL: the camera's qe everywhere. frame: the frame's
 * number (another number, other draws). out: w x h ADU (cap in pixels). Returns w x h, or -1. */
ISC_API int32_t isc_detector_camera_frame(IscCamera* c, const float* photons, const float* electrons, int32_t w,
                                          int32_t h, uint32_t frame, uint16_t* out, int32_t cap);

/* The detector alone, from the WHOLE photons that arrived (their shot noise already in them; w x h floats). qe, when
 * not NULL: the quantum efficiency per pixel (0..1); NULL: the camera's qe. Returns w x h, or -1. */
ISC_API int32_t isc_detector_camera_detect(IscCamera* c, const float* photons, const float* qe, int32_t w, int32_t h,
                                           uint32_t frame, uint16_t* out, int32_t cap);

/* The camera's per-pixel maps for a w x h sensor: which 0 the offset (ADU), 1 the gain (electrons per ADU), 2 the
 * read noise (electrons rms). out: w x h floats. Returns w x h, or -1. */
ISC_API int32_t isc_detector_camera_map(IscCamera* c, int32_t which, int32_t w, int32_t h, float* out, int32_t cap);

#ifdef __cplusplus
}
#endif
#endif
