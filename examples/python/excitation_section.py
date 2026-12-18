"""The excitation in the sample, from the light-field library alone (insiliscope_lightfield, ctypes).

    python excitation_section.py <path to the insiliscope_lightfield shared library>

Three lights: an epi beam, a TIRF beam (its evanescent decay) and a 2D SIM pattern (its fringes).
"""
import ctypes as C
import sys

import numpy as np


def load(path):
    lib = C.CDLL(path)
    lib.isc_lightfield_new.restype = C.c_void_p
    lib.isc_lightfield_free.argtypes = [C.c_void_p]
    lib.isc_lightfield_set.argtypes = [C.c_void_p, C.c_char_p, C.c_double]
    lib.isc_lightfield_error.argtypes = [C.c_void_p]
    lib.isc_lightfield_error.restype = C.c_char_p
    lib.isc_lightfield_info.argtypes = [C.c_void_p, C.POINTER(C.c_double), C.c_int32]
    lib.isc_lightfield_at.argtypes = [C.c_void_p, C.POINTER(C.c_double), C.c_int32, C.c_int32, C.POINTER(C.c_double)]
    lib.isc_lightfield_section.argtypes = [C.c_void_p, C.c_int32] + [C.c_double, C.c_double, C.c_int32] * 2 + [
        C.c_double, C.c_int32, C.POINTER(C.c_float), C.c_int32]
    return lib


class Light:
    """A light field; settings by keyword (underscores for dashes): Light(lib, bfp=1.05, wavelength_nm=640)."""

    def __init__(self, lib, **settings):
        self.lib, self.h = lib, lib.isc_lightfield_new()
        for name, value in settings.items():
            if lib.isc_lightfield_set(self.h, name.replace("_", "-").encode(), float(value)) != 0:
                raise ValueError(lib.isc_lightfield_error(self.h).decode())

    def __del__(self):
        self.lib.isc_lightfield_free(self.h)

    def info(self):
        out = (C.c_double * 7)()
        assert self.lib.isc_lightfield_info(self.h, out, 7) == 7
        return dict(zip(("regime", "u", "u_max", "factor", "decay_um", "period_frames", "fringe_um"), out))

    def at(self, xyz, mean=False):
        xyz = np.ascontiguousarray(xyz, dtype=np.float64).reshape(-1, 3)
        out = np.empty(len(xyz))
        n = self.lib.isc_lightfield_at(self.h, xyz.ctypes.data_as(C.POINTER(C.c_double)), len(xyz), int(mean),
                                       out.ctypes.data_as(C.POINTER(C.c_double)))
        assert n == len(xyz), self.lib.isc_lightfield_error(self.h).decode()
        return out

    def section(self, plane, u, v, at, mean=False):
        """plane 'xy' (at = z) or 'xz' (at = y); u, v = (first, last, points). Rows are v, columns u."""
        img = np.empty((v[2], u[2]), dtype=np.float32)
        n = self.lib.isc_lightfield_section(self.h, 0 if plane == "xy" else 1, u[0], u[1], u[2], v[0], v[1], v[2], at,
                                            int(mean), img.ctypes.data_as(C.POINTER(C.c_float)), img.size)
        assert n == img.size, self.lib.isc_lightfield_error(self.h).decode()
        return img


def main(path):
    lib = load(path)
    assert lib.isc_lightfield_abi_version() == 1

    # Epi: a Gaussian beam of 20 um FWHM, 1 at its centre, half at 10 um from it, the same at every height.
    epi = Light(lib, fwhm_um=20)
    i = epi.info()
    print("epi  ", i)
    assert i["regime"] == 0
    a = epi.at([[0, 0, 0.5], [10, 0, 0.5], [0, 0, 5.0]])
    assert abs(a[0] - 1) < 1e-9 and abs(a[1] - 0.5) < 1e-4 and abs(a[2] - 1) < 1e-9, a

    # TIRF: past the critical angle the light decays from the coverslip with the depth the library reports.
    tirf = Light(lib, fwhm_um=20, bfp=1.03, wavelength_nm=640)
    i = tirf.info()
    print("TIRF ", i)
    assert i["regime"] == 2 and 0.05 < i["decay_um"] < 0.5
    z = np.linspace(0, 0.5, 6)
    col = tirf.at(np.stack([np.zeros(6), np.zeros(6), z], axis=1))
    assert np.allclose(col / col[0], np.exp(-z / i["decay_um"]), rtol=1e-9), col
    xz = tirf.section("xz", (-15, 15, 61), (0, 1, 41), at=0)
    assert xz.shape == (41, 61) and xz[0, 30] == xz.max() and xz[-1].max() < 0.02 * xz.max()

    # SIM: two beams make fringes of the reported period; the mean over the nine frames has none.
    sim = Light(lib, fwhm_um=40, pattern=1, bfp=0.9, wavelength_nm=488)
    i = sim.info()
    print("SIM2D", i)
    assert i["period_frames"] == 9 and 0.1 < i["fringe_um"] < 0.4
    n, span = 512, 4.0
    xy = sim.section("xy", (-span / 2, span / 2, n), (-span / 2, span / 2, n), at=0)
    spec = np.abs(np.fft.rfft2(xy - xy.mean()))
    ky, kx = np.unravel_index(spec.argmax(), spec.shape)
    ky = ky - n if ky > n // 2 else ky
    step = span / (n - 1)
    period = n * step / np.hypot(kx, ky)
    print("      fringe period measured %.4f um, reported %.4f um" % (period, i["fringe_um"]))
    assert abs(period - i["fringe_um"]) < 0.03 * i["fringe_um"]
    assert xy.min() < 0.1 * xy.max()                       # deep fringes (S polarization)
    mean = sim.section("xy", (-1, 1, 64), (-1, 1, 64), at=0, mean=True)
    assert mean.std() < 0.01 * mean.mean()

    # An unknown setting is refused with a reason.
    assert lib.isc_lightfield_set(sim.h, b"no-such", 1.0) == -1
    assert b"no such setting" in lib.isc_lightfield_error(sim.h)
    print("excitation_section: all ok")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
