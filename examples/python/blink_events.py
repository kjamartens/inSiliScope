"""When the dyes blink, from the world model alone (insiliscope_world, ctypes): blinks from a dose of light.

    python blink_events.py <path to the insiliscope_world shared library>

A dSTORM dye's kinetics run on its dose: the seconds of a reference light it has received. The host tells the world
how the dose depends on place and time (the clock map); the world answers with each dye's blinks in the sample's
time. Half the light: the same blinks, stretched to twice the time. Light on half the field: only those dyes blink.
"""
import ctypes as C
import sys

import numpy as np

D = C.POINTER(C.c_double)
EVENT_STRIDE, STRUCT_COUNT, STRUCT_DOCKING = 10, 5, 3        # ISC_EVENT_STRIDE, ISC_STRUCT_COUNT, _ORIGAMI_SITES
MODE_DSTORM, CLOCK_GLOBAL, CLOCK_DOSE, CLOCK_MAP_FORMAT = 0, 0, 1, 2
# A dSTORM label's kinetics (ISC_KIN_*): activation per dark dye per second, ON s, dark s, bleach probability per
# blink, per-blink brightness CV, initial ON s. Example numbers.
KINETICS = [0.05, 0.02, 5.0, 0.2, 0.5, 0.0]


def load(path):
    lib = C.CDLL(path)
    lib.isc_params_new.restype = C.c_void_p
    lib.isc_params_free.argtypes = [C.c_void_p]
    lib.isc_params_set.argtypes = [C.c_void_p, C.c_char_p, C.c_double]
    lib.isc_world_new.restype = C.c_void_p
    lib.isc_world_new.argtypes = [C.c_uint32, C.c_void_p]
    lib.isc_world_free.argtypes = [C.c_void_p]
    lib.isc_world_set_label.argtypes = [C.c_void_p, C.c_int32, D, C.c_int32]
    lib.isc_world_set_clock_map.argtypes = [C.c_void_p, D, C.c_int32]
    events = [C.c_void_p] + [C.c_double] * 8 + [D, C.c_int32]
    lib.isc_events_in_window.argtypes = events
    lib.isc_events_in_map.argtypes = events
    return lib


def events(fn, w, window, t0, t1):
    """Blinks overlapping [t0, t1): rows of x, y, z, tOn, tOff, brightness, id, structure, state, aux."""
    x0, y0, x1, y1 = window
    n = fn(w, x0, y0, x1, y1, -np.inf, np.inf, t0, t1, None, 0)
    rows = np.empty((n, EVENT_STRIDE))
    assert fn(w, x0, y0, x1, y1, -np.inf, np.inf, t0, t1, rows.ctypes.data_as(D), n) == n
    return rows


def by_dye(rows):
    """Sorted by dye id, then time on."""
    return rows[np.lexsort((rows[:, 3], rows[:, 6]))]


def clock_map(rate_const, rate_grid=None):
    """The clock map's buffer (insiliscope.h, ABI 14): every structure's clock, the docking strands' on their dose,
    dose = rate x time, rate = rate_const + (the grid's value at the dye, 0 outside it)."""
    v = [CLOCK_MAP_FORMAT, 1 if rate_grid else 0, 0]                 # format, grids, depth tables
    if rate_grid:
        x0, y0, h, values = rate_grid
        ny, nx = values.shape
        v += [x0, y0, h, nx, ny] + list(values.ravel())             # node (i, j) at (x0 + i h, y0 + j h)
    for s in range(STRUCT_COUNT):
        dose = s == STRUCT_DOCKING
        v += [CLOCK_DOSE if dose else CLOCK_GLOBAL, 1, 0.0] + KINETICS  # mode, one epoch from 0 with its kinetics
        v += [0]                                                     # no epoch bounds
        v += [0, 0.0]                                                # the dose so far: no terms, constant 0
        if dose and rate_grid:
            v += [1, 0, -1, 0, 0, 0, 0, 0, 1.0]                      # one term: grid 0, no depth, no shift, scale 1
        else:
            v += [0]
        v += [rate_const if dose else 1.0, 0.0]                      # the rate's constant, tOpen
        v += [0, 0, 0]                                               # no activation steps, no bleach fields
    return (C.c_double * len(v))(*v), len(v)


def main(path):
    lib = load(path)
    p = lib.isc_params_new()
    assert lib.isc_params_set(p, b"specimen", 1.0) == 0              # nanorulers
    w = lib.isc_world_new(42, p)
    lib.isc_params_free(p)
    label = (C.c_double * 9)(0.7, 1.0, MODE_DSTORM, *KINETICS)       # ISC_LABEL_DENSITY .. _INITIAL_ON_SEC
    assert lib.isc_world_set_label(w, STRUCT_DOCKING, label, 9) == 0
    field = (0, 0, 8, 8)

    # Without a map every dye's clock is the time: the reference, 60 s of full light.
    ref = events(lib.isc_events_in_window, w, field, 0, 60)
    print("%d blinks of %d dyes in 60 s" % (len(ref), len(np.unique(ref[:, 6]))))
    assert len(ref) > 200 and np.all(ref[:, 7] == STRUCT_DOCKING)

    # A uniform map at rate 1 says the same thing: the same rows, in the same order.
    buf, n = clock_map(1.0)
    assert lib.isc_world_set_clock_map(w, buf, n) == 0
    assert np.array_equal(events(lib.isc_events_in_map, w, field, 0, 60), ref)

    # Half the light: a dye needs twice the time for the same dose, so the same blinks at twice the times.
    buf, n = clock_map(0.5)
    assert lib.isc_world_set_clock_map(w, buf, n) == 0
    slow = by_dye(events(lib.isc_events_in_map, w, field, 0, 120))
    fast = by_dye(ref)
    assert len(slow) == len(fast) and np.array_equal(slow[:, 6], fast[:, 6])
    assert np.allclose(slow[:, 3], 2 * fast[:, 3]) and np.allclose(slow[:, 4], 2 * fast[:, 4])
    assert np.array_equal(slow[:, 5], fast[:, 5])                    # the same brightness
    print("half the light: the same %d blinks at twice the times" % len(slow))

    # Light on the left only: a grid of the rate, a node every 0.5 um from -0.5 to 8.5 um, 1 up to x = 3.5 um and
    # 0 from 4 um on (bilinear between the nodes). The dyes in full light blink as in the reference, the dyes in the
    # dark are frozen, and those on the edge between run slower.
    nodes = np.arange(-0.5, 8.75, 0.5)
    rate = np.tile((nodes <= 3.5).astype(float), (len(nodes), 1))    # rows of y, columns of x
    buf, n = clock_map(0.0, (-0.5, -0.5, 0.5, rate))
    assert lib.isc_world_set_clock_map(w, buf, n) == 0
    lit = events(lib.isc_events_in_map, w, field, 0, 60)
    print("light on the left: %d blinks, the last at x = %.2f um" % (len(lit), lit[:, 0].max()))
    assert len(lit) > 50 and lit[:, 0].max() < 4
    full, same = by_dye(lit[lit[:, 0] < 3.5]), by_dye(ref[ref[:, 0] < 3.5])
    assert np.array_equal(full[:, 6], same[:, 6]) and np.allclose(full[:, 3], same[:, 3])

    assert lib.isc_world_set_clock_map(w, None, 0) == 0              # the map removed
    lib.isc_world_free(w)
    print("blink_events: all ok")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
