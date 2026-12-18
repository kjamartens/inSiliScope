"""Test specimen page (docs/samples/test-target.md): its patterns in BrightField and in fluorescence."""
import os
import subprocess

import numpy as np

from .common import figure, img, register, stack, table

# The patterns' places (world um; engine/structure/testtarget.cpp Build, isc_testtarget_place), as test_target_check --places
# prints them; that binary, when built beside the cli, is asked first. The figure's fields sit on the items.
PLACES = {"usaf7": (0.0, 0.0), "gratings": (-7923.438, -2485.464), "gradation": (-7923.438, -495.464),
          "rings": (-7923.438, 499.536), "nanostar": (-7923.438, 4479.536)}
# (title, place, offset x, y um, focus z um, field px at 100 nm)
PANELS = [
    ("USAF 1951 group 7", "usaf7", 0, 0, 0.05, 256),
    ("Gratings, 400 / 600 / 1000 nm pitch", "gratings", 112, 2.5, 0.05, 256),
    ("Intensity steps", "gradation", 0, 0, 0.05, 384),
    ("Ring matrix, lowest layer", "rings", 0, 0, 1.0, 256),
    ("Nano sector star", "nanostar", 0, 0, 0.05, 160),
]


def places(cli_exe):
    exe = os.path.join(os.path.dirname(cli_exe), "test_target_check" + (".exe" if cli_exe.endswith(".exe") else ""))
    out = dict(PLACES)
    if os.path.exists(exe):
        r = subprocess.run([exe, "--places"], capture_output=True, text=True)
        for line in r.stdout.splitlines():
            f = line.split()
            if len(f) == 3:
                out[f[0]] = (float(f[1]), float(f[2]))
    return out


@register("tt-layout", "test-target")
def tt_layout(ctx):
    at = places(ctx.cli_exe)
    bf_row, fl_row = ["BrightField"], ["Fluorescence"]
    for title, place, dx, dy, z, size in PANELS:
        x, y = at[place]
        base = {"specimen": "TestTarget", "size": size, "frames": 1, "x": x + dx, "y": y + dy, "z": z}
        bf = ctx.cli(dict(base, modality="BrightField"), tag=place + "-bf", photons_out=True)
        a = stack(bf["photons_out"])[0].astype(np.float64)
        bf_row.append(img(ctx.tile(place + "-bf", a, cmap="gray", vmin=0, vmax=np.percentile(a, 99.5)), title))
        # 561 nm at 0.5 kW/cm^2, a flat beam: the chrome's own light (its photons before the camera)
        fl = ctx.cli(dict(base, **{"light-preset": "Slide-561", "laser-561": 0.5, "illum-profile": "Flat"}),
                     tag=place + "-fl", photons_out=True)
        a = stack(fl["photons_out"])[0].astype(np.float64)
        fl_row.append(img(ctx.tile(place + "-fl", a, cmap="magma", vmin=0, vmax=np.percentile(a, 99.8)), title))
    body = table([""] + [p[0] for p in PANELS], [bf_row, fl_row])
    return figure(body,
                  "The test specimen (positive) at five of its patterns, 100 nm pixels, one frame each: above in "
                  "BrightField (the chrome opaque, OD 3, on clear glass), below in fluorescence under the Slide-561 "
                  "preset's filters with its 561 nm line at 0.5 kW/cm² (a flat beam), the photons before the camera, "
                  "each image on its own scale. USAF group 7's bars are 2.2-1.1 µm wide. The gratings' 5 nm lines, 10 "
                  "horizontal above 10 vertical per pitch, are resolved at these pitches (the fluorescence limit is "
                  "λ / 2 NA ≈ 210 nm at the orange dye's ~585 nm emission and NA 1.4). The intensity steps' two "
                  "columns run in opposite "
                  "directions. The rings lie "
                  "1 µm above the glass, the focus on them. The nano sector star's bars merge towards its centre.")
