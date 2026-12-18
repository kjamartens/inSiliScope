"""Where the dyes are, from the world model alone (insiliscope_world, ctypes): DNA-origami nanorulers.

    python dye_sites.py <path to the insiliscope_world shared library>

A world is a pure function of its seed and parameters: the same window gives the same dyes whenever it is asked,
and a part of a window the same dyes as the whole. The rulers' three spots are 80 nm apart.
"""
import ctypes as C
import sys

import numpy as np

D = C.POINTER(C.c_double)
SITE_STRIDE, STRUCT_DOCKING = 5, 3          # ISC_SITE_STRIDE, ISC_STRUCT_ORIGAMI_SITES
SPECIMEN_NANORULERS = 1


def load(path):
    lib = C.CDLL(path)
    lib.isc_world_version.restype = C.c_char_p
    lib.isc_params_new.restype = C.c_void_p
    lib.isc_params_free.argtypes = [C.c_void_p]
    lib.isc_params_set.argtypes = [C.c_void_p, C.c_char_p, C.c_double]
    lib.isc_world_new.restype = C.c_void_p
    lib.isc_world_new.argtypes = [C.c_uint32, C.c_void_p]
    lib.isc_world_free.argtypes = [C.c_void_p]
    lib.isc_world_set_label.argtypes = [C.c_void_p, C.c_int32, D, C.c_int32]
    lib.isc_sites_in_window.argtypes = [C.c_void_p] + [C.c_double] * 6 + [D, C.c_int32]
    return lib


def world(lib, seed, **params):
    p = lib.isc_params_new()
    for name, value in params.items():
        assert lib.isc_params_set(p, name.encode(), float(value)) == 0, name
    w = lib.isc_world_new(seed, p)                 # the parameters are copied
    lib.isc_params_free(p)
    return w


def sites(lib, w, x0, y0, x1, y1):
    """The dyes in the window: rows of x, y, z (um), id, structure. Two calls: the count, then the rows."""
    n = lib.isc_sites_in_window(w, x0, y0, x1, y1, -np.inf, np.inf, None, 0)
    rows = np.empty((n, SITE_STRIDE))
    assert lib.isc_sites_in_window(w, x0, y0, x1, y1, -np.inf, np.inf, rows.ctypes.data_as(D), n) == n
    return rows


def main(path):
    lib = load(path)
    print("world ABI %d, world version %s" % (lib.isc_abi_version(), lib.isc_world_version().decode()))
    w = world(lib, 42, specimen=SPECIMEN_NANORULERS)
    s = sites(lib, w, 0, 0, 8, 8)
    print("%d dyes in 8 x 8 um, at z = %.1f nm" % (len(s), 1000 * s[:, 2].mean()))
    assert len(s) > 300 and np.all(s[:, 4] == STRUCT_DOCKING)
    assert np.all((s[:, 0] >= 0) & (s[:, 0] < 8) & (s[:, 1] >= 0) & (s[:, 1] < 8))
    assert len(np.unique(s[:, 3])) == len(s)                       # every dye its own id

    # Asked again, and from a second world of the same seed: the same dyes, bit for bit.
    assert np.array_equal(s, sites(lib, w, 0, 0, 8, 8))
    w2 = world(lib, 42, specimen=SPECIMEN_NANORULERS)
    assert np.array_equal(s, sites(lib, w2, 0, 0, 8, 8))
    # A part of the window: the whole's dyes that lie in it.
    part = sites(lib, w2, 2, 3, 5, 6)
    inside = s[(s[:, 0] >= 2) & (s[:, 0] < 5) & (s[:, 1] >= 3) & (s[:, 1] < 6)]
    assert sorted(part[:, 3]) == sorted(inside[:, 3])
    # Another seed is another sample.
    w3 = world(lib, 43, specimen=SPECIMEN_NANORULERS)
    assert not np.array_equal(s[:10], sites(lib, w3, 0, 0, 8, 8)[:10])

    # A ruler's spots are 80 nm apart: the distances between dyes cluster at 0 (one spot), 80 and 160 nm.
    d = np.hypot(s[:, None, 0] - s[None, :, 0], s[:, None, 1] - s[None, :, 1]) * 1000
    near = d[(d > 50) & (d < 110)]
    far = d[(d > 130) & (d < 190)]
    print("spot spacing: median %.1f nm (next %.1f nm)" % (np.median(near), np.median(far)))
    assert abs(np.median(near) - 80) < 3 and abs(np.median(far) - 160) < 5

    # The label: by default 70 % of the docking strands carry a dye; label every one and there are more.
    every = (C.c_double * 1)(1.0)                                  # ISC_LABEL_DENSITY
    assert lib.isc_world_set_label(w, STRUCT_DOCKING, every, 1) == 0
    full = sites(lib, w, 0, 0, 8, 8)
    print("labelled 70 %%: %d dyes, 100 %%: %d" % (len(s), len(full)))
    assert abs(len(s) / len(full) - 0.7) < 0.06

    for x in (w, w2, w3):
        lib.isc_world_free(x)
    print("dye_sites: all ok")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
