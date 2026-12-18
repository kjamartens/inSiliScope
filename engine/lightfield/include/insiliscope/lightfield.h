/* SPDX-License-Identifier: BSD-3-Clause */
/* The light field's C ABI (the engine as libraries, phase 8): the excitation in the sample as a function of place --
 * a beam through the back focal plane (epi, HILO, TIRF) or a structured-illumination pattern of several beams -- for
 * use without the rest of the engine (the shared library insiliscope_lightfield; from Python: ctypes).
 *
 * The style of insiliscope.h: an opaque handle, settings by name and number, caller buffers, -1 on an error (the text:
 * isc_lightfield_error), no exceptions or C++ types across. Units: um, z above the coverslip, nm for wavelengths.
 * The excitation is a factor: 1 = the laser's irradiance setting, at the beam's centre on the focal plane in epi.
 *
 * Settings (isc_lightfield_set; the engine's defaults in brackets):
 *   profile          0 Flat, 1 Gaussian, 2 FlatTop [1]        fwhm-um      the beam's FWHM at the sample [12.8]
 *   bfp              the beam's place in the back focal plane, in units of the critical angle's: 0 epi, < 1 HILO,
 *                    > 1 TIRF [0]; a pattern's beams sit at this radius
 *   na [1.4]         n-immersion [1.518]   n-medium [1.337]   pivot-um     the focal plane's height [0]
 *   wavelength-nm    the laser line [640]
 *   pattern          0 Off, 1 SIM2D, 2 SIM3D, 3 LatticeSIM2D, 4 LatticeSIM3D [0]
 *   polarization     0 S, 1 P, 2 Circular, 3 LinearX, 4 Unpolarized [0]     centre-amp   the centre beam's amplitude [1]
 *   frame            the frame of the pattern's program (its angle and phase) [0]
 *   anchor-focus     1: the beams are in phase on the focal plane, 0: on the coverslip [1]
 *   f-objective-um   the objective's focal length [2000]
 */
#ifndef INSILISCOPE_LIGHTFIELD_H
#define INSILISCOPE_LIGHTFIELD_H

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

#define ISC_LIGHTFIELD_ABI_VERSION 1
ISC_API int32_t isc_lightfield_abi_version(void);

typedef struct IscLightfield IscLightfield;
ISC_API IscLightfield* isc_lightfield_new(void);
ISC_API void isc_lightfield_free(IscLightfield* l);
/* 0, or -1 for a name it does not know or a value out of range (isc_lightfield_error says which). */
ISC_API int32_t isc_lightfield_set(IscLightfield* l, const char* name, double value);
/* The last error's text (empty: none); the handle's own, valid until its next call. */
ISC_API const char* isc_lightfield_error(const IscLightfield* l);

/* What the settings make: out[0] the regime (0 epi, 1 HILO, 2 TIRF, 3 clipped by the objective), [1] the beam's u,
 * [2] the largest u the objective passes (NA / n-medium), [3] the factor at the axis on the focal plane, [4] the
 * evanescent decay depth in um (0 outside TIRF), [5] the pattern's period in frames (1: none), [6] the pattern's
 * largest lateral fringe period in um (0: none). Returns the numbers written (7), or -1 (cap < 7). */
#define ISC_LIGHTFIELD_INFO 7
ISC_API int32_t isc_lightfield_info(IscLightfield* l, double* out, int32_t cap);

/* The excitation at n points (xyz: n x 3 doubles) into out (n doubles). mean != 0: a pattern's mean over its
 * program's frames (what the kinetics see) instead of the frame's. Returns n, or -1. */
ISC_API int32_t isc_lightfield_at(IscLightfield* l, const double* xyz, int32_t n, int32_t mean, double* out);

/* A section on a grid of nu x nv points (out: nv rows of nu floats; cap >= nu * nv):
 *   plane 0 (x-y): u = x from u0 to u1, v = y from v0 to v1, at the height `at`;
 *   plane 1 (x-z): u = x, v = z, at y = `at`.
 * The first and last points lie on u0 / u1 and v0 / v1. Returns nu * nv, or -1. */
ISC_API int32_t isc_lightfield_section(IscLightfield* l, int32_t plane, double u0, double u1, int32_t nu, double v0,
                                       double v1, int32_t nv, double at, int32_t mean, float* out, int32_t cap);

#ifdef __cplusplus
}
#endif
#endif
