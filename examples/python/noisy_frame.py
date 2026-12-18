"""A camera frame from a photon image, from the detector library alone (insiliscope_detector, ctypes).

    python noisy_frame.py <path to the insiliscope_detector shared library>

A flat field's photon transfer on an sCMOS (mean and variance as the camera's numbers say), the same frame twice,
the detector alone on photons that already arrived, and an EMCCD's excess noise.
"""
import ctypes as C
import sys

import numpy as np

F32, U16 = C.POINTER(C.c_float), C.POINTER(C.c_uint16)


def load(path):
    lib = C.CDLL(path)
    lib.isc_detector_camera_new.restype = C.c_void_p
    lib.isc_detector_camera_free.argtypes = [C.c_void_p]
    lib.isc_detector_camera_set.argtypes = [C.c_void_p, C.c_char_p, C.c_double]
    lib.isc_detector_camera_error.argtypes = [C.c_void_p]
    lib.isc_detector_camera_error.restype = C.c_char_p
    frame = [C.c_void_p, F32, F32, C.c_int32, C.c_int32, C.c_uint32, U16, C.c_int32]
    lib.isc_detector_camera_frame.argtypes = frame
    lib.isc_detector_camera_detect.argtypes = frame
    lib.isc_detector_camera_map.argtypes = [C.c_void_p, C.c_int32, C.c_int32, C.c_int32, F32, C.c_int32]
    return lib


class Camera:
    """A camera; settings by keyword (underscores for dashes): Camera(lib, qe=0.9, read_noise=1.6)."""

    def __init__(self, lib, **settings):
        self.lib, self.h = lib, lib.isc_detector_camera_new()
        for name, value in settings.items():
            if lib.isc_detector_camera_set(self.h, name.replace("_", "-").encode(), float(value)) != 0:
                raise ValueError(lib.isc_detector_camera_error(self.h).decode())

    def __del__(self):
        self.lib.isc_detector_camera_free(self.h)

    def _run(self, fn, photons, second, frame):
        photons = np.ascontiguousarray(photons, dtype=np.float32)
        h, w = photons.shape
        second = None if second is None else np.ascontiguousarray(second, dtype=np.float32)
        out = np.empty((h, w), dtype=np.uint16)
        n = fn(self.h, photons.ctypes.data_as(F32), None if second is None else second.ctypes.data_as(F32), w, h,
               frame, out.ctypes.data_as(U16), out.size)
        assert n == out.size, self.lib.isc_detector_camera_error(self.h).decode()
        return out

    def frame(self, expected_photons, frame=0, expected_electrons=None):
        """Shot noise and the detector: a frame in ADU from the expected photons at the sensor."""
        return self._run(self.lib.isc_detector_camera_frame, expected_photons, expected_electrons, frame)

    def detect(self, photons, frame=0, qe=None):
        """The detector alone: a frame in ADU from whole photons that arrived."""
        return self._run(self.lib.isc_detector_camera_detect, photons, qe, frame)

    def map(self, which, shape):
        out = np.empty(shape, dtype=np.float32)
        n = self.lib.isc_detector_camera_map(self.h, ("offset", "gain", "read-noise").index(which), shape[1], shape[0],
                                             out.ctypes.data_as(F32), out.size)
        assert n == out.size, self.lib.isc_detector_camera_error(self.h).decode()
        return out


def main(path):
    lib = load(path)
    assert lib.isc_detector_abi_version() == 1
    shape = (256, 256)
    photons = 200.0
    flat = np.full(shape, photons, dtype=np.float32)

    # An sCMOS with every pixel alike: the mean and variance of a flat field follow from its numbers.
    qe, gain, offset, read, dark = 0.8, 0.5, 100.0, 1.5, 4.0          # dark: 4 e- per 1 s frame
    cam = Camera(lib, qe=qe, gain=gain, offset=offset, offset_std=0, read_noise=read, gain_std_pct=0,
                 read_noise_std_pct=0, dark_per_sec=dark, exposure_ms=1000)
    frames = np.stack([cam.frame(flat, frame=f) for f in range(8)]).astype(np.float64)
    electrons = photons * qe + dark
    mean, var = offset + electrons / gain, (electrons + read ** 2) / gain ** 2 + 1 / 12
    print("sCMOS: mean %.2f ADU (expected %.2f), variance %.1f (expected %.1f)" % (frames.mean(), mean, frames.var(), var))
    assert abs(frames.mean() - mean) < 0.1 and abs(frames.var() - var) < 0.02 * var
    # The same frame number gives the same frame; another one other draws.
    assert np.array_equal(cam.frame(flat, frame=3), frames[3].astype(np.uint16))
    assert not np.array_equal(frames[0], frames[1])

    # A light of its own quantum efficiency: the expected electrons beside the photons.
    half = Camera(lib, qe=qe, gain=gain, offset=offset, offset_std=0, read_noise=read, gain_std_pct=0,
                  read_noise_std_pct=0, dark_per_sec=0)
    own = half.frame(flat, expected_electrons=flat * 0.4).astype(np.float64)
    assert abs(own.mean() - (offset + photons * 0.4 / gain)) < 0.3

    # The detector alone: photons that arrived, none lost at qe 1 and no noise sources: exactly offset + n / gain.
    ideal = Camera(lib, qe=1, gain=gain, offset=offset, offset_std=0, read_noise=0, gain_std_pct=0,
                   read_noise_std_pct=0, dark_per_sec=0)
    arrived = np.random.default_rng(1).poisson(50, shape).astype(np.float32)
    assert np.array_equal(ideal.detect(arrived), (offset + arrived / gain).astype(np.uint16))
    # ... and with a quantum efficiency per pixel: half the sensor sees half the photons.
    q = np.ones(shape, dtype=np.float32)
    q[:, 128:] = 0.5
    split = ideal.detect(np.full(shape, 400, dtype=np.float32), qe=q).astype(np.float64) - offset
    assert abs(split[:, :128].mean() * gain - 400) < 1e-9 and abs(split[:, 128:].mean() * gain - 200) < 1

    # The per-pixel maps of the default camera: a spread about the nominal values, the same every time.
    default = Camera(lib)
    g = default.map("gain", shape)
    print("default camera: gain %.4f +- %.4f e-/ADU, read noise %.2f +- %.2f e-" % (
        g.mean(), g.std(), default.map("read-noise", shape).mean(), default.map("read-noise", shape).std()))
    assert abs(g.mean() - 0.25) < 1e-3 and 0.0008 < g.std() < 0.002
    assert np.array_equal(g, Camera(lib).map("gain", shape))

    # An EMCCD: the gain register doubles the variance of the electrons (the excess noise factor sqrt 2).
    em = Camera(lib, emccd=1, qe=0.9, gain=1, offset=100, offset_std=0, read_noise=0, em_gain=300, cic=0,
                dark_per_sec=0)
    e = np.stack([em.frame(np.full(shape, 20, dtype=np.float32), frame=f) for f in range(8)]).astype(np.float64) - 100
    print("EMCCD: mean %.2f e- (expected %.2f), variance / mean %.2f (expected 2)" % (e.mean(), 18.0, e.var() / e.mean()))
    assert abs(e.mean() - 18) < 0.1 and abs(e.var() / e.mean() - 2) < 0.05

    assert lib.isc_detector_camera_set(cam.h, b"qe", 1.5) == -1 and b"qe" in lib.isc_detector_camera_error(cam.h)
    print("noisy_frame: all ok")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
