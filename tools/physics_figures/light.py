"""Dyes and light path page: spectra through the light path, the four label modes, the shutters, the DNA-PAINT
imager background, and mean field vs per-dye rendering of continuous populations."""
import numpy as np
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Patch

from .common import (BUILD_INFO, COLORS, SPOT, figure, img, load, register, robust_range, secs, sig, stack, table)

MODES = ["dSTORM", "PALM", "DNA-PAINT", "WideField"]


def typical(mode):
    """The microtubules' typical label in a mode (data/dyes/library.json typicalLabels) with the mode's light preset."""
    return {"mt-mode": mode, "mt-dye": -1, "light-preset": "auto"}


def wavelengths(setup):
    lo, step, n = setup["light_path"]["grid_nm"]
    return lo + step * np.arange(int(n))


def label_name(lab):
    return "%s %s" % (lab["dye_name"], lab["mode"])


def gray(ctx, name, a):
    lo, hi = robust_range(a, 0.5, 99.9)
    return ctx.tile(name, a, cmap="gray", vmin=lo, vmax=max(hi, lo + 1))


@register("light-spectra", "dyes-and-light-path")
def light_spectra(ctx):
    setups = [load(ctx.cli(typical(m), tag=m, setup_json=True)["setup_json"]) for m in MODES]
    MAIN, PRE, LASER = COLORS[3], COLORS[2], COLORS[5]

    def draw(fig, st):
        axs = fig.subplots(2, 2, sharex=True).ravel()
        for ax, s in zip(axs, setups):
            lab, lp = s["labels"][0], s["light_path"]
            wl = wavelengths(s)
            ax.plot(wl, lp["dichroic_T"], color=st["muted"], lw=0.8)
            ax.fill_between(wl, 0, lp["emission_T"], color=st["muted"], alpha=0.15, lw=0)
            ax.plot(wl, lp["qe"], color=st["muted"], lw=0.8, ls=":")
            states = [("main", lab["main"])] + ([("pre", lab["pre"])] if lab["pre"].get("emits") else [])
            for name, state in states:
                c = MAIN if name == "main" else PRE
                ax.plot(wl, state["ex"], color=c, lw=0.9, ls="--")
                ax.plot(wl, state["em"], color=c, lw=1.0)
                ax.fill_between(wl, 0, state["detected"], color=c, alpha=0.45, lw=0)
            for L in lp["lasers"]:
                if L["at_sample_kw_per_cm2"] > 0:
                    ax.axvline(L["nm"], color=LASER, lw=1.4)
                    ax.text(L["nm"] + 5, 1.06, "%g" % L["nm"], color=LASER, fontsize=6.5, ha="left", va="center")
            m = lab["main"]
            txt = "F = %.2f at %.0f nm, %s photons/s while on" % (m["detected_fraction"], m["lambda_nm"],
                                                                 sig(m["detected_per_s"], 2, tex=True))
            if lab["pre"].get("emits"):
                txt += "\nGreen pre state: F = %.2f" % lab["pre"]["detected_fraction"]
            ax.set_title("%s\n%s" % (label_name(lab), txt), fontsize=7.5)
            ax.set_xlim(380, 820)
            ax.set_ylim(0, 1.12)
        for ax in axs[2:]:
            ax.set_xlabel("Wavelength (nm)")
        for ax in axs[::2]:
            ax.set_ylabel("Relative / transmission")
        h = [Line2D([], [], color=MAIN, ls="--", lw=0.9), Line2D([], [], color=MAIN, lw=1.0),
             Patch(color=MAIN, alpha=0.45, lw=0),
             (Line2D([], [], color=PRE, ls="--", lw=0.9), Line2D([], [], color=PRE, lw=1.0)),
             Line2D([], [], color=LASER, lw=1.4), Line2D([], [], color=st["muted"], lw=0.8),
             Patch(color=st["muted"], alpha=0.25, lw=0), Line2D([], [], color=st["muted"], lw=0.8, ls=":")]
        l = ["Excitation", "Emission", "Detected emission", "Pre state: excitation, emission (PALM)", "Laser line (nm)",
             "Dichroic transmission", "Emission filter transmission", "Camera QE"]
        fig.legend(h, l, loc="outside lower center", ncol=4, fontsize=6.5,
                   handler_map={tuple: HandlerTuple(ndivide=None, pad=0.6)})

    body = ctx.plot("", draw, h=5.1, alt="Dye spectra through the light path")
    return figure(body,
                  "The typical microtubule label of each mode with its light preset, as a movie resolves it (the "
                  "cli's setup output). The detected part of the emission passes the dichroic, the emission filter "
                  "and the camera's QE; F is its fraction. mEos3.2's green pre state (before photoconversion) is "
                  "mostly blocked by the PALM filter. Photons per second: a dye while it emits, after the "
                  "objective's collection efficiency.")


def movie(ctx, opts, tag, frames=50, size=96, photons=True):
    r = ctx.cli(dict(SPOT, size=size, frames=frames, **opts), tag=tag, out=True, photons_out=photons, setup_json=True)
    return stack(r["out"]), stack(r["photons_out"]) if photons else None, load(r["setup_json"]), r


@register("light-modes", "dyes-and-light-path")
def light_modes(ctx):
    cols, frames = [], []
    for m in MODES:
        adu, _, setup, _ = movie(ctx, typical(m), m, frames=1, photons=False)
        lab = setup["labels"][0]
        frames.append(gray(ctx, m + "-frame", adu[0]))
        cols.append("%s<br>%s, %g %%" % (m, lab["dye_name"], lab["labelled_pct"]))
    return table(cols, [[img(p) for p in frames]], label_col=False) + \
        "\nOne camera frame of the same 9.6 µm field (96 px of 100 nm, 50 ms, t = 60 s) with each mode's typical " \
        "label, labelled share and light preset, each with its own contrast. The blinking modes show a few emitters " \
        "per frame and the structure only over many frames; WideField shows it in every frame.\n"


@register("light-shutters", "dyes-and-light-path")
def light_shutters(ctx):
    cases = [("lasers", 1, 0), ("lamp", 0, 1), ("both", 1, 1), ("none", 0, 0)]
    tiles, med = [], []
    for name, epi, trans in cases:
        r = ctx.cli(dict(SPOT, size=96, frames=1, **{"light-epi": epi, "light-trans": trans,
                                                    "bf-photons-per-px-per-sec": 5000}), tag=name, out=True)
        a = stack(r["out"])[0]
        tiles.append(gray(ctx, name, a))
        med.append("%.0f" % np.median(a))
    return table(["", "Lasers (epi)", "Lamp (transmitted)", "Both", "None"],
                 [["Frame"] + [img(t) for t in tiles], ["Median (ADU)"] + med]) + \
        "\nThe two shutters (cli `light-epi`, `light-trans`; Micro-Manager's `Lasers` and `TransmittedLamp`) with " \
        "the default label (ATTO 655 DNA-PAINT) and the lamp turned down to 5000 photons/px/s so both lights show. " \
        "Both open: the fluorescence photons plus the lamp's, through one noise chain. None: offset, read noise " \
        "and dark current only. Each image has its own contrast.\n"


@register("light-imager", "dyes-and-light-path")
def light_imager(ctx):
    concs = [0.3, 1, 3, 10]
    tiles, model, measured = [], [], []
    for c in concs:
        adu, ph, setup, _ = movie(ctx, {"mt-imager-nm": c, "illum-profile": "Flat", "illum-bfp": 0,
                                        "chamber-height-um": 5}, "c%g" % c, frames=5)
        lab = setup["labels"][0]
        model.append(lab["imager_background_per_px_per_s"] * setup["frame"]["exposure_s"])
        measured.append(float(np.median(ph)))
        tiles.append(gray(ctx, "c%g" % c, adu[0]))
    return table(["Imager"] + ["%g nM" % c for c in concs],
                 [["Frame"] + [img(t) for t in tiles],
                  ["Background, model (photons/px/frame)"] + [sig(v, 3) for v in model],
                  ["Median, rendered (photons/px/frame)"] + [sig(v, 3) for v in measured]]) + \
        "\nThe DNA-PAINT imager concentration sets the binding rate (k<sub>on</sub>c: more blinks) and the free " \
        "imager's flat background c N<sub>A</sub> H A<sub>px</sub> k<sub>em</sub>&eta;F (model row, from the cli's " \
        "setup output), here under a laterally infinite flat epi beam and a 5 um chamber (H), where the column is " \
        "the chamber's height; under a shaped beam the collected column is about the beam's radius (above). The " \
        "rendered row is the median of the photon images before the camera, which also holds the blinks' halos. " \
        "Frames: one camera frame (ADU, each its own contrast). Default 1 nM; frames 50 ms.\n"


@register("light-meanfield", "dyes-and-light-path", timed=True)
def light_meanfield(ctx):
    frames = 20
    base = dict(SPOT, size=64, frames=frames, **typical("WideField"), **{"mt-label-pct": 10})
    runs = {}
    for name, opts in (("mean field", {"mean-field-density-per-um2": 0}),
                       ("per dye", {"mean-field-density-per-um2": 1e12, "mean-field-max-emitters": 1e12})):
        r = ctx.cli(dict(base, **opts), tag=name.replace(" ", ""), photons_out=True, fresh=True)
        runs[name] = (stack(r["photons_out"])[0], r.time("photons_out"))
    mf, pd = runs["mean field"][0], runs["per dye"][0]
    d = mf - pd
    scale = float(np.abs(d).max())
    vmax = robust_range(pd, hi=99.9)[1]
    t_mf, t_pd = runs["mean field"][1], runs["per dye"][1]

    def per_frame(t):
        return secs((t[1] - t[0]) / frames)

    return table(["", "Per dye", "Mean field", "Mean field - per dye"],
                 [["Photons", img(ctx.tile("perdye", pd, vmin=0, vmax=vmax)),
                   img(ctx.tile("meanfield", mf, vmin=0, vmax=vmax)), img(ctx.diff_tile("diff", d, scale))],
                  ["How", "Each dye's window splatted", "Dye density on z planes &times; PSF",
                   "&plusmn;%s photons = %s %% of the mean" % (sig(scale, 2), sig(100 * scale / pd.mean(), 2))],
                  ["Total photons", sig(pd.sum(), 4), sig(mf.sum(), 4), "%+.2f %%" % (100 * (mf.sum() / pd.sum() - 1))],
                  ["rms difference per pixel", "", "", "%s %% of the mean" % sig(100 * np.sqrt(np.mean(d ** 2)) / pd.mean(), 2)],
                  ["Setup / frame", "%s / %s" % (secs(t_pd[0]), per_frame(t_pd)),
                   "%s / %s" % (secs(t_mf[0]), per_frame(t_mf)), ""]]) + \
        "\nA continuous population (mEGFP WideField, 10 %% of the sites labelled, 64 px, 50 ms frames; the images " \
        "are the first frame) rendered both ways, forced by the switch's thresholds; by default the renderer picks " \
        "mean field above 20 emitting dyes per µm<sup>2</sup> of the 500 nm focal slab " \
        "(`mean-field-density-per-um2`). Times on the build machine (%d threads): the setup in a fresh process, " \
        "the frame time averaged over %d frames.\n" % (BUILD_INFO.get("cores", 0), frames)


@register("light-blink-regimes", "dyes-and-light-path", timed=True)
def light_blink_regimes(ctx):
    frames, size = 20, 64
    base = dict(SPOT, size=size, frames=frames, **typical("DNA-PAINT"))
    regimes = (("Splat (SMLM)", {"blink-binned-density-per-um2": 1e9}),
               ("Binned (approximate SMLM)", {"blink-binned-max-emitters": 0}),
               ("Mean field", {"blink-mean-field-max-emitters": 0}))
    rows, slab_um = [], 0.5
    for nm, level in ((1, "Low"), (10, "Medium"), (100, "High")):
        dens = dict(base, **{"mt-imager-nm": nm})
        got = []
        for name, opts in regimes:
            r = ctx.cli(dict(dens, **opts), tag="%gnM-%s" % (nm, name.split()[0].lower()), out=True, photons_out=True,
                        setup_json=True)
            st = r.time("out")
            got.append((stack(r["out"]).astype(np.float64), stack(r["photons_out"]), (st[1] - st[0]) / frames))
        fr = load(r["setup_json"])["frame"]
        t0, t1 = fr["start_s"], fr["start_s"] + frames * fr["exposure_s"]
        # The ON emitters per frame (overlap-weighted, what the splat draws) in the field of view: over all depths (the
        # binned rule's density) and within the focal slab (the mean-field rule's, there as an expectation).
        d = load(ctx.cli(dict(dens, **{"dyes-t": [t0, t1]}), tag="%gnM-dyes" % nm, dyes_json=True)["dyes_json"])
        e = np.asarray(d["events"], dtype=np.float64).reshape(-1, 10)
        x0, y0, x1, y1 = d["rect"]
        ov = np.clip(np.minimum(e[:, 4], t1) - np.maximum(e[:, 3], t0), 0, None) / fr["exposure_s"]
        area = (x1 - x0) * (y1 - y0)
        on_fov = ov.sum() / frames / area
        on_slab = ov[np.abs(e[:, 2] - fr["focus_um"]) < slab_um / 2].sum() / frames / area
        dflt = stack(ctx.cli(dens, tag="%gnM-default" % nm, photons_out=True)["photons_out"])
        picked = next((name for (name, _), g in zip(regimes, got) if np.array_equal(dflt, g[1])), "?")
        lo, hi = robust_range(np.concatenate([g[0] for g in got]), 0.5, 99.9)
        p0 = got[0][1]
        cells, stats = [], []
        for (name, _), (adu, ph, t) in zip(regimes, got):
            cells.append(img(ctx.gif("%gnM-%s" % (nm, name.split()[0].lower()), adu, vmin=lo, vmax=hi, min_px=192)))
            fluct = float(ph.std(axis=0).mean() / max(ph.mean(), 1e-12))
            stats.append("%s / frame<br>photons %+.1f %%<br>frame-to-frame std %s %% of the mean" % (
                secs(t), 100 * (ph.sum() / p0.sum() - 1), sig(100 * fluct, 2)))
        diff = got[1][1][0] - p0[0]
        scale = float(np.abs(diff).max())
        cells.append(img(ctx.diff_tile("%gnM-diff" % nm, diff, scale, min_px=192)))
        stats.append("&plusmn;%s photons = %s %% of the splat frame's peak<br>rms %s %% of its mean" % (
            sig(scale, 2), sig(100 * scale / float(p0[0].max()), 2),
            sig(100 * float(np.sqrt(np.mean(diff ** 2))) / float(p0[0].mean()), 2)))
        rows.append(["<b>%s</b>: %g nM imager<br>%s ON / &micro;m<sup>2</sup> (all z)<br>%s ON / &micro;m<sup>2</sup> "
                     "in the focal slab<br>default: %s" % (level, nm, sig(on_fov, 2), sig(on_slab, 2),
                                                           picked.split(" (")[0].lower())] + cells)
        rows.append([""] + stats)
    return table(["", "Splat (SMLM)", "Binned (approximate SMLM)", "Mean field", "Binned &minus; splat (frame 0)"],
                 rows) + \
        "\nDNA-PAINT (ATTO 655 imager, %d px, %d frames of 50 ms) at three imager concentrations, each rendered in the " \
        "three blink regimes, forced by their thresholds (one movie per cell, camera ADU on one scale per row). " \
        "Splat and binned draw the same blinks; binned snaps each to a cell of half a pixel (&plusmn;25 nm), and the " \
        "last column is what that moves: the photon images (before the camera's noise) of frame 0, binned minus " \
        "splat, red where binned has more light, blue where less, on &plusmn; the largest difference. Mean field draws " \
        "no blinks, only each dye's expected ON time, so its frames hold still apart from shot noise.\n\n" \
        "*ON / &micro;m<sup>2</sup>*: the ON emitters per frame (each blink weighted by the part of the frame it is " \
        "ON) per &micro;m<sup>2</sup> of the field of view, over all depths and within the %d nm focal slab " \
        "(`mean-field-slab-nm`), averaged over the movie. *default* is the regime the renderer picks by itself: " \
        "binned while more than 12.5 are ON per &micro;m<sup>2</sup> of the field of view (`blink-binned-density-per-um2`; " \
        "the rule counts the blinks the movie queries, which reach a little beyond the field of view), splat below. " \
        "Mean field is never picked by default: it takes over only when you set `blink-mean-field-density-per-um2` " \
        "below the expected ON density in the focal slab (or `blink-mean-field-max-emitters` below the expected ON " \
        "count over all depths); both are 1e9 by default, because mean field loses the blinking. Photons: the " \
        "movie's total against the splat's; frame-to-frame std: of the photon images, per pixel, averaged (0 for " \
        "mean field, whose expected image stays put). Times on the build machine (%d threads), per frame.\n" % (
            size, frames, round(1000 * slab_um), BUILD_INFO.get("cores", 0))


def excitation_of(ctx, u, size=256):
    """The cli's excitation block (setup output) at BFP position u: regime, field factor, depth, the x-z section."""
    r = ctx.cli(dict(SPOT, size=size, frames=1, **{"illum-bfp": u}), tag="bfp%g" % u, setup_json=True)
    return load(r["setup_json"])["excitation"]


@register("light-geometry", "dyes-and-light-path")
def light_geometry(ctx):
    shown = [0, 0.95, 1.03]
    secs_ = [excitation_of(ctx, u) for u in shown]
    lines = [0, 0.9, 0.99, 1.01, 1.03, 1.045]
    axes_ = [excitation_of(ctx, u) for u in lines]

    def draw(fig, st):
        gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 0.9])
        vmax = max(max(e["section"]) for e in secs_)
        for i, e in enumerate(secs_):
            ax = fig.add_subplot(gs[0, i])
            xs, zs = np.array(e["section_x_um"]), np.array(e["section_z_um"])
            a = np.array(e["section"]).reshape(len(zs), len(xs))
            im = ax.imshow(a, origin="lower", aspect="auto", cmap="magma", vmin=0, vmax=vmax,
                           extent=[xs[0], xs[-1], zs[0], zs[-1]])
            ax.axhline(e["pivot_um"], color=st["muted"], lw=0.6, ls=":")
            depth = "" if e["depth_nm"] < 0 else (", %s thick" % ("%.1f µm" % (e["depth_nm"] / 1000))
                                                  if e["regime"] == "HILO" else ", d = %.0f nm" % e["depth_nm"])
            ax.set_title("%s (u = %g)%s" % (e["regime"], e["u"], depth), fontsize=8)
            ax.set_xlabel("x (µm)")
            if i == 0:
                ax.set_ylabel("Height above the coverslip (µm)")
        fig.colorbar(im, ax=fig.axes[:3], shrink=0.9, label="Excitation factor")
        ax = fig.add_subplot(gs[1, :])
        for e in axes_:
            ax.plot(e["axis_z_um"], e["axis"], lw=1.1, label="u = %g (%s)" % (e["u"], e["regime"]))
        ax.set_xlabel("Height above the coverslip on the axis (µm)")
        ax.set_ylabel("Excitation factor")
        ax.set_xlim(0, 2)
        ax.legend(ncol=3, fontsize=7)

    body = ctx.plot("", draw, h=5.4, alt="The excitation factor in epi, HILO and TIRF")
    return figure(body,
                  "The excitation factor a movie applies (laser power x this; the cli's setup output, %g nm, the "
                  "default Gaussian beam over a 25.6 µm field, focus 0.5 µm: dotted). Top: a section through the axis "
                  "along the incidence plane, one colour scale: epi lights every height alike, HILO an inclined sheet "
                  "through the focus (dyes above and below it unlit), TIRF only a layer of about d over the coverslip, "
                  "with the interface's field enhancement. Bottom: the factor on the axis against height for BFP "
                  "positions around the critical angle (u = 1): the sheet's factor rises towards it, TIRF's depth "
                  "falls past it; beyond the pupil edge (%.3f) no light reaches the sample.\n"
                  % (secs_[0]["lambda_nm"], secs_[0]["u_max"]))


@register("light-geometry-images", "dyes-and-light-path")
def light_geometry_images(ctx):
    cases = [("Epi", 0), ("HILO", 0.95), ("TIRF", 1.03)]
    samples = [("Nanorulers", {"specimen": 1}), ("Cell field", {})]
    body_rows = []
    for name, opts in samples:
        tiles, med = [], []
        for reg, u in cases:
            adu, ph, setup, _ = movie(ctx, dict(opts, **{"illum-bfp": u}), "%s-%s" % (name.split()[0], reg), frames=1)
            tiles.append(gray(ctx, "%s-%s" % (name.split()[0], reg), adu[0]))
            med.append(sig(float(np.median(ph[0])), 3))
        body_rows.append([name] + [img(t) for t in tiles])
        body_rows.append(["Median (photons/px)"] + med)
    return table(["", "Epi (0)", "HILO (0.95)", "TIRF (1.03)"], body_rows) + \
        "\nOne frame (50 ms, 9.6 µm field, t = 60 s, each its own contrast) of the DNA-origami nanorulers (strands " \
        "13.5 nm over the coverslip, focus on them) and of the default cell field (focus 0.5 µm), both in DNA-PAINT, " \
        "at three BFP positions. The median is the photon image before the camera, mostly the free imager: TIRF lights " \
        "only the layer over the coverslip, so the nanorulers' background drops about ninefold. HILO's sheet is " \
        "the beam's width over tan θ<sub>s</sub> cos θ<sub>i</sub> thick, here (a 9.6 µm beam) about 6 µm: about " \
        "the column epi collects from a beam this narrow, so it changes little; its gain is against a wide epi " \
        "beam. In the cell field TIRF leaves the microtubules above the evanescent layer dark.\n"


# ---- structured illumination (spec/ALGORITHM.md "Structured illumination") ----
WF_SIM = {"mt-mode": "WideField", "mt-dye": -1, "light-preset": "auto", "illum-bfp": 0.5}


def sim_setup(ctx, opts, tag, size=128):
    """The cli's excitation block (beams, pattern, pattern_xy, the x-z section) at a pattern setting."""
    r = ctx.cli(dict(SPOT, size=size, frames=1, **dict(WF_SIM, **opts)), tag=tag, setup_json=True)
    return load(r["setup_json"])["excitation"]


def draw_bfp(ax, e, st):
    """The pupil from above: the critical circle (dashed), the pupil edge, each beam's spot with its polarization."""
    p = e["pattern"]
    f_n = p["f_obj_um"] * e.get("n_medium", 1.337)
    ax.add_patch(plt.Circle((0, 0), 1.0, fill=False, ls=":", lw=0.8, color=st["muted"]))
    ax.add_patch(plt.Circle((0, 0), e["u_max"], fill=False, lw=0.9, color=st["fg"]))
    for b in e["beams"]:
        r = max(0.02, b["spot_um"] / f_n)
        ev = b["regime"] in ("TIRF", "Clipped")
        col = COLORS[1] if ev else COLORS[3]
        ax.add_patch(plt.Circle((b["ux"], b["uy"]), r, fill=True, alpha=0.5, color=col))
        if abs(abs(b["ellip_turns"]) - 0.25) < 0.05:
            ax.add_patch(Arc((b["ux"], b["uy"]), 2 * (r + 0.06), 2 * (r + 0.06), theta1=-80, theta2=200, lw=0.9, color=col))
        else:
            phi = np.arctan2(b["uy"], b["ux"])
            d = phi + np.pi / 2 - np.deg2rad(45 if b["pol_deg"] < -180 else b["pol_deg"])
            L = r + 0.08
            ax.plot([b["ux"] - L * np.cos(d), b["ux"] + L * np.cos(d)], [b["uy"] - L * np.sin(d), b["uy"] + L * np.sin(d)], lw=1.1, color=col)
    ax.set_xlim(-1.15, 1.15)
    ax.set_ylim(-1.15, 1.15)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])


@register("sim-patterns", "dyes-and-light-path")
def sim_patterns(ctx):
    types = ["SIM2D", "SIM3D", "LatticeSIM2D", "LatticeSIM3D"]
    ex = [sim_setup(ctx, {"sim-type": t}, t) for t in types]

    def draw(fig, st):
        gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.0, 0.75])
        for i, (t, e) in enumerate(zip(types, ex)):
            ax = fig.add_subplot(gs[0, i])
            draw_bfp(ax, e, st)
            p = e["pattern"]
            ax.set_title("%s: %d beams, %d frames" % (t, len(e["beams"]), p["period"]), fontsize=8)
            ax = fig.add_subplot(gs[1, i])
            ps = np.array(e["pattern_xy_um"])
            a = np.array(e["pattern_xy"]).reshape(len(ps), len(ps))
            ax.imshow(a, origin="lower", cmap="magma", vmin=0, extent=[ps[0], ps[-1], ps[0], ps[-1]])
            ax.set_xlim(-3, 3)
            ax.set_ylim(-3, 3)
            ax.set_xlabel("x (µm)", fontsize=7)
            if i == 0:
                ax.set_ylabel("y (µm), focal plane", fontsize=7)
            ax.tick_params(labelsize=6)
            ax = fig.add_subplot(gs[2, i])
            xs, zs = np.array(e["section_x_um"]), np.array(e["section_z_um"])
            s = np.array(e["section"]).reshape(len(zs), len(xs))
            ax.imshow(s, origin="lower", aspect="auto", cmap="magma", vmin=0, extent=[xs[0], xs[-1], zs[0], zs[-1]])
            ax.set_xlim(-3, 3)
            ax.set_ylim(0, 3)
            ax.set_xlabel("x (µm)", fontsize=7)
            if i == 0:
                ax.set_ylabel("z (µm), x-z section", fontsize=7)
            ax.tick_params(labelsize=6)

    body = ctx.plot("", draw, h=6.6, alt="The SIM types: the beams in the pupil, the pattern on the focal plane and in an x-z section")
    e0 = ex[0]
    per = e0["pattern"].get("period_nm", {})
    per_nm = list(per.values())[0] if isinstance(per, dict) and per else per
    if isinstance(per_nm, (list, tuple)):
        per_nm = per_nm[0] if per_nm else None
    return figure(body,
                  "The four pattern types at frame 0, the beams at 0.5 in the pupil (below the types' defaults, so the "
                  "fringes are resolved here; %s nm, the widefield microtubules' line). Top: the pupil from above, the "
                  "critical circle dotted, each beam's spot (the default beam's %.0f µm radius) with its polarization "
                  "(S: a bar across its plane of incidence; the lattice's diagonal centre beam a bar at 45 degrees). "
                  "Middle: the excitation on the focal plane over the centre 6 µm (period %s nm for a pair at 0.5). "
                  "Bottom: an x-z section through the axis: 2D SIM's stripes reach every height alike, the centre beam "
                  "of 3D SIM and the 3D lattice adds an axial modulation.\n"
                  % (e0["lambda_nm"] if "lambda_nm" in e0 else e0["pattern"]["lambda_ref_nm"],
                     e0["pattern"]["spot_radius_um"], sig(float(per_nm), 3) if per_nm else "?"))


@register("sim-cycle", "dyes-and-light-path")
def sim_cycle(ctx):
    sim, ph, setup, _ = movie(ctx, dict(WF_SIM, **{"sim-type": "SIM2D"}), "sim2d", frames=9)
    off, ph_off, _, _ = movie(ctx, dict(WF_SIM), "off", frames=9)
    s9 = np.sum(ph, axis=0)
    o9 = 2.0 * np.sum(ph_off, axis=0)   # the pair carries two beams at the laser power: twice one beam's mean light
    vmax = float(np.percentile(ph, 99.8))
    tiles = [ctx.tile("f%d" % k, ph[k], vmin=0, vmax=vmax) for k in (0, 1, 2, 3)]
    vs = float(np.percentile(o9, 99.8))
    tiles += [ctx.tile("sum9", s9, vmin=0, vmax=vs), ctx.tile("off9", o9, vmin=0, vmax=vs)]
    lit = o9 > 0.1 * o9.max()
    ratio = float(np.median(s9[lit] / o9[lit]))
    spread = float(np.std(s9[lit] / o9[lit]))
    body = table(["frame 0 (angle 0, phase 0)", "frame 1 (phase 1)", "frame 2 (phase 2)", "frame 3 (angle 1)",
                  "the 9 frames summed", "2 x 9 x one beam"], [[img(t) for t in tiles]], label_col=False)
    return body + (
        "\nThe photon images (before the camera) of a 2D SIM cycle on the widefield microtubules (mEGFP, 488 nm, "
        "the beams at 0.5): the fringe moves by a third of its period per frame and turns by 60° every three frames. "
        "Summed over the cycle the fringes cancel: the sum equals twice nine frames under the single beam at the "
        "same power (the pair carries two beams), per pixel %.3f ± %.3f over the lit field -- the cycle mean the "
        "dyes' kinetics run on.\n" % (ratio, spread))


@register("sim-spot", "dyes-and-light-path")
def sim_spot(ctx):
    e0 = sim_setup(ctx, {"illum-bfp": 0.0}, "spot0")
    narrow = sim_setup(ctx, {"illum-bfp": 0.0, "sim-beams": "0 0 100 0 0 1 0 0 0 0 0"}, "spot100")
    tilted = sim_setup(ctx, {"illum-bfp": 0.0, "sim-beams": "0 0 0 0.1 0 1 0 0 0 0 0"}, "tilt")
    p = e0["pattern"]
    f_um, lam = p["f_obj_um"], p["lambda_ref_nm"]
    w_default = p["spot_radius_um"]

    def draw(fig, st):
        gs = fig.add_gridspec(1, 3, width_ratios=[1.3, 1, 1])
        ax = fig.add_subplot(gs[0, 0])
        wb = np.linspace(5, 400, 200)
        for nm, c in ((488, COLORS[1]), (561, COLORS[2]), (640, COLORS[3])):
            ax.plot(wb, nm * 1e-3 * f_um / (np.pi * wb), lw=1.1, color=c, label="%d nm" % nm)
        ax.axvline(w_default, color=st["muted"], lw=0.7, ls=":")
        ax.set_xlabel("spot 1/e² radius in the pupil (µm)")
        ax.set_ylabel("beam 1/e² radius in the sample (µm)")
        ax.set_yscale("log")
        ax.set_xscale("log")
        ax.legend(fontsize=7)
        ax.set_title("w_s = λ f / (π w_b), f = %.0f mm" % (f_um / 1000), fontsize=8)
        for i, (e, t) in enumerate(((narrow, "a 100 µm spot"), (tilted, "the default spot, tilt 0.1°"))):
            ax = fig.add_subplot(gs[0, 1 + i])
            ps = np.array(e["pattern_xy_um"])
            a = np.array(e["pattern_xy"]).reshape(len(ps), len(ps))
            ax.imshow(a, origin="lower", cmap="magma", vmin=0, extent=[ps[0], ps[-1], ps[0], ps[-1]])
            ax.set_title(t, fontsize=8)
            ax.set_xlabel("x (µm)", fontsize=7)
            ax.tick_params(labelsize=6)

    body = ctx.plot("", draw, h=3.2, alt="The spot size and tilt in the pupil against the envelope in the sample")
    return figure(body,
                  "Left: a Gaussian spot of 1/e² radius w<sub>b</sub> in the pupil is a Gaussian beam of 1/e² radius "
                  "λ f / (π w<sub>b</sub>) in the sample (f = %.0f mm, the tube length over the magnification); "
                  "the dotted line is the default beam (a FWHM of the whole 12.8 µm field: a %.0f µm spot at %g nm). "
                  "Middle: the beam matrix row `0 0 100 0 0 1 0 0 0 0 0` -- a 100 µm spot -- lights only a %.1f µm "
                  "beam in the centre of the field. Right: the default spot entering the pupil 0.1° off axis "
                  "(`tiltX 0.1`) lands its envelope f tan(0.1°) = %.1f µm off centre.\n"
                  % (f_um / 1000, w_default, lam, lam * 1e-3 * f_um / (np.pi * 100), f_um * np.tan(np.deg2rad(0.1))))


# ---- CSLM (spec/ALGORITHM.md "Confocal laser scanning (CSLM) excitation") ----
# 96 lines of 100 nm over the 9.6 um field, no flyback: 96^2 dwells = 50 ms (whole scans) or 75 ms (2/3 of one per frame)
CSLM = {"sim-type": "CSLM", "cslm-flyback-us": 0, "mt-mode": "WideField", "mt-dye": -1, "light-preset": "auto"}
CSLM_WHOLE_US, CSLM_BAND_US = 50000 / 96 ** 2, 75000 / 96 ** 2


@register("cslm-spot", "dyes-and-light-path")
def cslm_spot(ctx):
    e = sim_setup(ctx, dict(CSLM, **{"cslm-dwell-us": CSLM_WHOLE_US}), "cslm-setup", size=96)
    sc = e["scan"]
    whole, _, _, _ = movie(ctx, dict(CSLM, **{"cslm-dwell-us": CSLM_WHOLE_US}), "cslm-whole", frames=1, photons=False)
    band, _, setup_b, _ = movie(ctx, dict(CSLM, **{"cslm-dwell-us": CSLM_BAND_US}), "cslm-band", frames=3, photons=False)
    sc_b = setup_b["excitation"]["scan"]

    def draw(fig, st):
        gs = fig.add_gridspec(1, 5, width_ratios=[1.25, 1, 1, 1, 1])
        ax = fig.add_subplot(gs[0, 0])
        xs, zs = np.array(e["section_x_um"]), np.array(e["section_z_um"])
        s = np.array(e["section"]).reshape(len(zs), len(xs))
        ax.imshow(s, origin="lower", aspect="auto", cmap="magma", vmin=0, extent=[xs[0], xs[-1], zs[0], zs[-1]])
        ax.set_xlabel("x (µm)", fontsize=7)
        ax.set_ylabel("z (µm), the scan's mean", fontsize=7)
        ax.tick_params(labelsize=6)
        lo, hi = robust_range(np.concatenate([whole[0].ravel(), band.ravel()]))
        for i, (a, t) in enumerate([(whole[0], "50 ms scan: whole"), (band[0], "75 ms scan: frame 0"),
                                    (band[1], "frame 1"), (band[2], "frame 2")]):
            ax = fig.add_subplot(gs[0, 1 + i])
            ax.imshow(a, cmap="gray", vmin=lo, vmax=hi, origin="upper")
            ax.set_title(t, fontsize=8)
            ax.set_xticks([])
            ax.set_yticks([])

    body = ctx.plot("", draw, h=2.6, alt="CSLM: the scan's mean light in an x-z section and camera frames of a whole and a part scan")
    return figure(body,
                  "CSLM over the 9.6 µm field (96 lines of 100 nm, no flyback; widefield microtubules at %s nm, the "
                  "spot NA %.2f: FWHM %.0f nm across, %.0f nm along the axis, its peak %s × the laser setting). Left: "
                  "the scan's mean light in an x-z section, the focus at 0.5 µm; the defocused cone of a high-NA spot spreads "
                  "it well beyond the field. Then 50 ms camera frames: a dwell of %.3f µs makes one whole scan per "
                  "frame, so every frame is alike; %.3f µs (a 75 ms scan) sweeps two thirds of the field in each frame, "
                  "so the band moves on from frame to frame (%.3g scans per frame; one shared contrast).\n"
                  % (sc["line_nm"], sc["na_ex"], sc["fwhm_lateral_nm"], sc["fwhm_axial_nm"],
                     sig(sc["peak_per_setting"], 3), CSLM_WHOLE_US, CSLM_BAND_US, sc_b["scans_per_frame"]))


PINHOLE_AU = [0.5, 1, 2]
PINHOLE_Z = [0.05, 0.5, 1, 1.5, 2, 3, 4, 6]


@register("cslm-pinhole", "dyes-and-light-path")
def cslm_pinhole(ctx):
    # The axial response: a 0.1 um slide layer on the coverslip, the focus moved up from it, whole scans; the centre's
    # mean photons per pixel, each pinhole's curve over the open camera's at the layer.
    slide = dict(CSLM, **{"specimen": "Slide", "slide-thickness-um": 0.1, "light-preset": "Slide-561",
                          "cslm-dwell-us": CSLM_WHOLE_US})
    curves = {}
    for au in [0] + PINHOLE_AU:
        vals = []
        for z in PINHOLE_Z:
            _, ph, _, _ = movie(ctx, dict(slide, **{"cslm-pinhole-au": au, "z": z}), "pin-%g-%g" % (au, z), frames=1)
            vals.append(float(ph[0][24:72, 24:72].mean()))
        curves[au] = np.array(vals)
    ref = curves[0][0]
    # Widefield microtubules (whole scans): the open camera and 1 AU, each with its own contrast.
    wf = dict(CSLM, **{"cslm-dwell-us": CSLM_WHOLE_US})
    opened, _, _, _ = movie(ctx, dict(wf, **{"cslm-pinhole-au": 0}), "pin-wf-open", frames=1, photons=False)
    pin1, _, setup1, _ = movie(ctx, dict(wf, **{"cslm-pinhole-au": 1}), "pin-wf-1", frames=1, photons=False)
    lab = [l for l in setup1["labels"] if l.get("pinhole_um", 0) > 0]

    def draw(fig, st):
        gs = fig.add_gridspec(1, 3, width_ratios=[1.4, 1, 1])
        ax = fig.add_subplot(gs[0, 0])
        for i, au in enumerate([0] + PINHOLE_AU):
            ax.plot(PINHOLE_Z, curves[au] / ref, marker="o", ms=3, lw=1.2, color=COLORS[i],
                    label="open" if au == 0 else "%g AU" % au)
        ax.set_yscale("log")
        ax.set_xlabel("focus above the layer (µm)")
        ax.set_ylabel("signal / open in focus")
        ax.grid(True, which="both")
        ax.legend(loc="lower left")
        for j, (a, t) in enumerate([(opened[0], "open"), (pin1[0], "1 AU")]):
            ax = fig.add_subplot(gs[0, 1 + j])
            lo, hi = robust_range(a)
            ax.imshow(a, cmap="gray", vmin=lo, vmax=hi, origin="upper")
            ax.set_title(t, fontsize=8)
            ax.set_xticks([])
            ax.set_yticks([])

    body = ctx.plot("", draw, h=2.6, alt="CSLM pinhole: a thin layer's signal against defocus for pinholes of 0.5, 1 "
                    "and 2 AU and none, and widefield microtubules without and with a 1 AU pinhole")
    return figure(body,
                  "The CSLM pinhole (whole scans over the 9.6 µm field). Left: a 0.1 µm fluorescent layer on the "
                  "coverslip, the focus moved up from it; the mean signal in the field's centre over the open camera's "
                  "in focus. Open, the scan delivers the same light to every height (it falls only once the defocused "
                  "cone spreads past the field); through a pinhole it falls as 1 / z², sooner the smaller the pinhole "
                  "(in focus 1 AU keeps %.0f %%). Right: the widefield microtubules without a pinhole and with 1 AU "
                  "(%s across), each with its own contrast: the out-of-focus haze is gone.\n"
                  % (100 * curves[1][0] / ref, ", ".join("%.2f µm at %.0f nm" % (2 * l["pinhole_um"], l["detected_nm"])
                                                       for l in lab)))


# ---- BFP light maps (spec/ALGORITHM.md "BFP light maps") ----
def bfp_examples():
    """The examples of web/live/bfp_examples.js (the viewer's Examples list): JSON after "ISC_BFP_EXAMPLES ="."""
    import json
    import os
    p = os.path.join(os.path.dirname(__file__), "..", "..", "web", "live", "bfp_examples.js")
    text = open(p, encoding="utf-8").read()
    k = text.index("self.ISC_BFP_EXAMPLES")
    return json.loads(text[text.index("=", k) + 1:].strip().rstrip(";"))


def bfp_one_line(text):
    """The equations on one line (the served cli reads a command per line): comments dropped, statements by '; '."""
    out = []
    for line in text.split("\n"):
        line = line.split("#", 1)[0].strip()
        if line:
            out.append(line)
    return "; ".join(out)


BFP_FOCUS_UM = 3.0   # the focal plane in the figure: light above and below it shows in the x-z sections


def bfp_example_setup(ctx, e):
    # its map images (web/bfp_maps/*.png): the cli reads TIFF, so each is written as a TIFF of the same pixels under
    # its own name into the served cli's working folder (img("name") reads by name; the reader goes by the content)
    import os
    from PIL import Image
    for f in e.get("files", []):
        src = os.path.join(os.path.dirname(__file__), "..", "..", "web", "bfp_maps", f)
        Image.open(src).convert("L").save(ctx.path(f), format="TIFF")
    opts = {"sim-type": e.get("type", 8), "z": bfp_focus(e)}
    if "bfp" in e:
        opts["illum-bfp"] = e["bfp"]
    if "text" in e:
        opts.update({"bfp-maps": bfp_one_line(e["text"]), "bfp-slots": e.get("slots", 0),
                     "bfp-cycle-frames": e.get("cycleFrames", 0)})
    return sim_setup(ctx, opts, "bfp-" + e["id"])


BFP_TIRF_FOCUS_UM = 0.1   # the evanescent examples' focus (their light is a ~0.1 um layer on the coverslip)


def bfp_focus(d):
    return BFP_TIRF_FOCUS_UM if d["id"] in ("ring", "img-annulus") else BFP_FOCUS_UM


def bfp_grow(a, px=2):
    """A spot of a pixel or two made visible: the largest value within px pixels (drawing only)."""
    out = a.copy()
    for dy in range(-px, px + 1):
        for dx in range(-px, px + 1):
            out = np.maximum(out, np.roll(np.roll(a, dy, axis=0), dx, axis=1))
    return out


def bfp_example_figure(ctx, exs, alt):
    ex = [bfp_example_setup(ctx, e) for e in exs]
    per_row = 2
    rows = (len(exs) + per_row - 1) // per_row

    def draw(fig, st):
        gs = fig.add_gridspec(rows, 3 * per_row, width_ratios=[1, 1, 1.3] * per_row, hspace=0.32, wspace=0.12,
                              left=0.02, right=0.99, top=0.95, bottom=0.04)
        for k, (d, e) in enumerate(zip(exs, ex)):
            r, c0 = k // per_row, 3 * (k % per_row)
            zf = bfp_focus(d)
            tirf = zf < 1
            # the pupil from above: the maps' intensity over frame 0's exposure, the critical circle dotted, the edge
            ax = fig.add_subplot(gs[r, c0])
            if "bfp_map" in e:
                n, span = int(e["bfp_map_n"]), e["bfp_map_span"]
                a = np.array(e["bfp_map"]).reshape(n, n)
                ax.imshow(bfp_grow(a), origin="lower", cmap="magma", vmin=0, extent=[-span, span, -span, span])
                ax.add_patch(plt.Circle((0, 0), 1.0, fill=False, ls=":", lw=0.6, color=st["muted"]))
                ax.add_patch(plt.Circle((0, 0), e["bfp_map_u_max"], fill=False, lw=0.6, color=st["muted"]))
                ax.set_xlim(-span, span)
                ax.set_ylim(-span, span)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.text(0, 1.04, d["name"].replace(" (the LightSheet pattern)", "").replace(" (the RingTIRF pattern)", "")
                    .replace("Image: ", ""), transform=ax.transAxes, fontsize=7, ha="left", va="bottom", color=st["fg"])
            # the focal plane from below
            ax = fig.add_subplot(gs[r, c0 + 1])
            ps = np.array(e["pattern_xy_um"])
            a = np.array(e["pattern_xy"]).reshape(len(ps), len(ps))
            ax.imshow(a, origin="lower", cmap="magma", vmin=0, extent=[ps[0], ps[-1], ps[0], ps[-1]])
            ax.set_xlim(-6, 6)
            ax.set_ylim(-6, 6)
            ax.set_xticks([-5, 0, 5])
            ax.set_yticks([-5, 0, 5])
            ax.tick_params(labelsize=5, length=2, pad=1)
            ax.text(0.97, 0.03, "z %g" % zf, transform=ax.transAxes, fontsize=5, ha="right", va="bottom", color="w")
            # the x-z section through the axis, the focal plane dashed (the evanescent ones: the first micrometre)
            ax = fig.add_subplot(gs[r, c0 + 2])
            xs, zs = np.array(e["section_x_um"]), np.array(e["section_z_um"])
            s = np.array(e["section"]).reshape(len(zs), len(xs))
            ax.imshow(s, origin="lower", aspect="auto", cmap="magma", vmin=0, extent=[xs[0], xs[-1], zs[0], zs[-1]],
                      interpolation="bilinear" if tirf else "antialiased")
            ax.axhline(zf, ls="--", lw=0.6, color=st["muted"])
            ax.set_xlim(-6, 6)
            ax.set_ylim(0, 1 if tirf else 8)
            ax.set_xticks([-5, 0, 5])
            ax.tick_params(labelsize=5, length=2, pad=1)

    body = ctx.plot("", draw, h=1.12 * rows + 0.3, alt=alt)

    def eq(d):
        if "type" in d:
            return "the %s pattern's own equations (`Lasers.Pattern`)" % ("LightSheet" if d["type"] == 6 else "RingTIRF")
        code = "<br>".join("<code>%s</code>" % l.replace("<", "&lt;") for l in d["text"].split("\n") if not l.startswith("#"))
        t = []
        if d.get("slots"):
            t.append("%d slots" % d["slots"])
        if d.get("cycleFrames"):
            t.append("a cycle of %d frames" % d["cycleFrames"])
        return code + ("<br>(" + ", ".join(t) + ")" if t else "")

    def made(e):
        m = e.get("maps") or {}
        return "%.2f s, %.0f MB" % (m.get("compute_sec", 0), m.get("bytes", 0) / 1048576.0) if m else ""

    eqs = table(["Example", "What it shows", "Equations", "Made in"],
                [[d["name"], d["about"], eq(d), made(e)] for d, e in zip(exs, ex)])
    return body, eqs, ex


CAPTION_VIEWS = ("each in three views: the pupil from above (the maps' intensity over the exposure, its time slots "
                 "summed, a spot of a pixel or two drawn wider; dotted: the critical circle u = 1, solid: the pupil's "
                 "edge), the excitation on the focal plane (%g µm above the coverslip, %g µm for the evanescent ones) and "
                 "an x-z section through the axis (dashed: the focal plane; the evanescent ones over the first "
                 "micrometre), each scaled to its own peak, at 488 nm (the widefield microtubules' line). The time to "
                 "make each light (insiliscope_cli, cold) and its memory are in the table. Axes in µm."
                 % (BFP_FOCUS_UM, BFP_TIRF_FOCUS_UM))


@register("bfp-maps", "dyes-and-light-path")
def bfp_maps(ctx):
    exs = [e for e in bfp_examples() if not e.get("files")]
    body, eqs, _ = bfp_example_figure(ctx, exs, "Examples of BFP light maps written as equations: the pupil, the focal "
                                                "plane and an x-z section of each")
    return figure(body,
                  "The equation examples of the viewer's BFP maps Examples list (`web/live/bfp_examples.js`), " +
                  CAPTION_VIEWS + " A spot at the centre goes straight up and one at u = 0.9 crosses the focal plane "
                  "inclined; the light sheet is that beam made thin across and wide along y; the ring past the critical "
                  "angle stays at the coverslip; a thin annulus makes a long narrow core (Bessel beam); a wider annulus "
                  "focuses to a spot when radially (p) polarized and to a donut when azimuthally (s) polarized; a focused "
                  "spot swept within the exposure draws a line; two spots make fringes (frame 0 of 3).\n") + "\n" + eqs


@register("bfp-map-images", "dyes-and-light-path")
def bfp_map_images(ctx):
    exs = [e for e in bfp_examples() if e.get("files")]
    body, eqs, _ = bfp_example_figure(ctx, exs, "Examples of BFP light maps from images: the pupil, the focal plane and "
                                                "an x-z section of each")
    return figure(body,
                  "The image examples (`web/bfp_maps/*.png`, made by `tools/gen_bfp_map_images.py`; a PNG's square is the "
                  "pupil, u from -umax to umax, the top row at +uy), " + CAPTION_VIEWS + " Six coherent spots on a "
                  "hexagon interfere to a hexagonal lattice and four on the axes to a square one, both reaching every "
                  "height alike; three beams (3D SIM's) add fringes along z; a line across the pupil focuses to a line; "
                  "an annulus past the critical angle lit all round at once gives TIRF from every direction; half the "
                  "pupil lit incoherently gives oblique light from one side.\n") + "\n" + eqs
