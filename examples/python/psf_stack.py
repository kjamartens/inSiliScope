"""A point spread function as a z stack, from the image-formation library alone (insiliscope_imaging, ctypes).

    python psf_stack.py <path to the insiliscope_imaging shared library>

An unaberrated objective's stack (its width at focus, its symmetry), then one with astigmatism (the spot is long
along one axis below the focus and along the other above it).
"""
import ctypes as C
import re
import sys
import time

import numpy as np


def load(path):
    lib = C.CDLL(path)
    lib.isc_imaging_psf_new.restype = C.c_void_p
    lib.isc_imaging_psf_free.argtypes = [C.c_void_p]
    lib.isc_imaging_psf_set.argtypes = [C.c_void_p, C.c_char_p, C.c_double]
    lib.isc_imaging_psf_error.argtypes = [C.c_void_p]
    lib.isc_imaging_psf_error.restype = C.c_char_p
    lib.isc_imaging_psf_compute.argtypes = [C.c_void_p, C.POINTER(C.c_double), C.c_int32]
    lib.isc_imaging_psf_planes.argtypes = [C.c_void_p, C.c_int32, C.c_int32, C.POINTER(C.c_float), C.c_int64]
    lib.isc_imaging_psf_planes.restype = C.c_int64
    return lib


def psf_stack(lib, **settings):
    """The stack (planes, y, x) as float32 and its description; settings by keyword (zernike_5=0.1 for zernike.5)."""
    h = lib.isc_imaging_psf_new()
    try:
        for name, value in settings.items():
            key = re.sub(r"^zernike_(\d+)$", r"zernike.\1", name).replace("_", "-")
            if lib.isc_imaging_psf_set(h, key.encode(), float(value)) != 0:
                raise ValueError(lib.isc_imaging_psf_error(h).decode())
        out = (C.c_double * 6)()
        if lib.isc_imaging_psf_compute(h, out, 6) != 6:
            raise RuntimeError(lib.isc_imaging_psf_error(h).decode())
        info = dict(zip(("planes", "side", "oversampling", "sample_nm", "z_step_nm", "focus"), out))
        nz, side = int(info["planes"]), int(info["side"])
        stack = np.empty((nz, side, side), dtype=np.float32)
        n = lib.isc_imaging_psf_planes(h, 0, nz, stack.ctypes.data_as(C.POINTER(C.c_float)), stack.size)
        assert n == stack.size, lib.isc_imaging_psf_error(h).decode()
        return stack, info
    finally:
        lib.isc_imaging_psf_free(h)


def widths(plane):
    """The rms widths along x and y, in samples."""
    p = plane.astype(np.float64)
    p /= p.sum()
    y, x = np.indices(p.shape)
    cx, cy = (p * x).sum(), (p * y).sum()
    return np.sqrt((p * (x - cx) ** 2).sum()), np.sqrt((p * (y - cy) ** 2).sum())


def main(path):
    lib = load(path)
    assert lib.isc_imaging_abi_version() == 1
    small = dict(wavelength_nm=660, na=1.4, pixel_nm=100, oversampling=4, max_sample_nm=0, half_width_nm=1500,
                 z_range_um=2, z_step_um=0.1)

    t = time.time()
    stack, info = psf_stack(lib, zernike_preset=0, **small)
    print("unaberrated:", stack.shape, info, "%.2f s" % (time.time() - t))
    nz, side = stack.shape[0], stack.shape[1]
    focus = int(info["focus"])
    assert nz == 21 and side % 2 == 1 and info["sample_nm"] == 25 and focus == 10
    # Each plane is a photon's probability per sample.
    assert np.allclose(stack.reshape(nz, -1).sum(axis=1), 1, atol=1e-4)
    # The sharpest plane is the focus, its peak at the middle sample, and the stack is symmetric about it.
    peaks = stack.reshape(nz, -1).max(axis=1)
    assert peaks.argmax() == focus
    mid = side // 2
    assert np.unravel_index(stack[focus].argmax(), stack[focus].shape) == (mid, mid)
    assert np.allclose(stack[focus], stack[focus][:, ::-1], atol=1e-6 * peaks[focus])
    assert np.allclose(stack[focus - 5], stack[focus + 5], atol=2e-3 * peaks[focus])
    # The full width at half maximum at focus: about 0.51 lambda / NA (240 nm).
    row = stack[focus][mid].astype(np.float64)
    above = np.where(row >= row.max() / 2)[0]
    left = above[0] - (row[above[0]] - row.max() / 2) / (row[above[0]] - row[above[0] - 1])
    right = above[-1] + (row[above[-1]] - row.max() / 2) / (row[above[-1]] - row[above[-1] + 1])
    fwhm = (right - left) * info["sample_nm"]
    print("    FWHM at focus %.0f nm (0.51 lambda / NA = %.0f nm)" % (fwhm, 0.51 * 660 / 1.4))
    assert abs(fwhm - 0.51 * 660 / 1.4) < 0.12 * 0.51 * 660 / 1.4

    # Astigmatism (vertical, OSA index 5): long along one axis below the focus, along the other above it.
    astig, info = psf_stack(lib, zernike_preset=0, zernike_5=0.15, **small)
    wx0, wy0 = widths(astig[focus - 4])
    wx1, wy1 = widths(astig[focus + 4])
    print("astigmatism: x / y rms width %.2f / %.2f samples 400 nm below, %.2f / %.2f above" % (wx0, wy0, wx1, wy1))
    assert (wx0 - wy0) * (wx1 - wy1) < 0 and abs(wx0 - wy0) > 0.02 * wx0

    # A value out of range is refused with a reason.
    h = lib.isc_imaging_psf_new()
    assert lib.isc_imaging_psf_set(h, b"na", 5.0) == -1 and b"na" in lib.isc_imaging_psf_error(h)
    lib.isc_imaging_psf_free(h)
    print("psf_stack: all ok")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
