# Copyright (c) 2026 inSiliScope authors. BSD-3-Clause.
"""Golden scenes: small fixed renders of every predefined setting, kept equal (within --tol, default 0.1 %) while
the engine is sped up.

Each case is one cli movie (or one LiveScope run through live_bench) of 32 x 32 px x 20 frames at a fixed place and
seed. A movie case keeps two arrays: the photon image before the camera (--photons-out, float32: smooth, so a 0.1 %
tolerance means something) and the camera's frames (uint16, the noise chain included); a live case keeps the frames;
a drift case also keeps the true drift per frame. The case list is frozen in cases.json (made once from the viewer's
presets, web/live/mm_config.js, by --make-cases: a later preset change does not move these cases).

  python tests/golden_scenes/run.py                      compare every case with ref/ (exit 1 on a failure)
  python tests/golden_scenes/run.py --freeze             (re)write ref/ from this build (a deliberate change only)
  python tests/golden_scenes/run.py --only cslm,drift    cases whose name contains any of these
  python tests/golden_scenes/run.py --cold               every case in a fresh process (no warm caches)
  python tests/golden_scenes/run.py --make-cases         rewrite cases.json from the presets (moves every case)

Needs numpy and tifffile. The cli and live_bench from build/msvc (Release), or --bin <dir>.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import tifffile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CASES = HERE / "cases.json"
REF = HERE / "ref"
TIMES = HERE / "times.json"   # each case's last time, s (to balance the workers)
EXE = ".exe" if os.name == "nt" else ""

# ---- the case list (--make-cases) ----

SIZE, FRAMES, SEED = 32, 20, 42
# Where each specimen is looked at (world um; the cell field's spot: a cell's microtubules and its nucleus edge, so
# both targets are in view).
SPOTS = {"CellField": (6.4, -6.4), "Nanorulers": (0.0, 0.0), "Beads": (0.0, 0.0), "Slide": (0.0, 0.0)}
SPECIMEN_IDS = {"CellField": 0, "Nanorulers": 1, "Beads": 2, "Slide": 3}
SENSOR_NM, OBJ_MAG = 6500.0, 100.0   # Kinetix22, the startup objective: pixel = sensor / (objective x emission mag)
# Channel presets that light nothing on the nanorulers (their WideField / PALM labels and 488 nm do not reach the
# docking strands: 0 photons), left out of the matrix.
DARK_ON_RULERS = ("wf", "sim", "cslm", "palm")
SHORT = {"AF647 dSTORM": "dstorm", "ATTO655 DNA-PAINT": "paint", "BrightField": "bf", "CSLM": "cslm", "SIM": "sim",
         "mEGFP WideField": "wf", "mEGFP WideField + BrightField": "wfbf", "mEos3.2 PALM": "palm"}


def load_presets():
    js = ("global.self={};require(%s);process.stdout.write(JSON.stringify(self.ISC_MM_CONFIG.Expert))"
          % json.dumps(str(ROOT / "web/live/mm_config.js")))
    return json.loads(subprocess.check_output(["node", "-e", js], text=True))


def preset(cfg, group, name):
    g = next(g for g in cfg["groups"] if g["name"] == group)
    return next(p for p in g["presets"] if p["name"] == name)


def apply(spec, p):
    for k, v in p.get("set", {}).items():
        if v is None:
            spec.pop(k, None)
        else:
            spec[k] = v
    light = p.get("light")
    if light:
        spec["light-epi"] = 1 if light in ("epi", "both") else 0
        spec["light-trans"] = 1 if light in ("trans", "both") else 0
    if p.get("exposureMs"):
        spec["exposure-ms"] = p["exposureMs"]
    em = (p.get("optics") or {}).get("emissionMag")
    if em:
        spec["pixel-nm"] = round(SENSOR_NM / (OBJ_MAG * em), 4)


def base(cfg, specimen):
    """The startup state (Illumination HILO, Quality Realistic, Drift Off) with the specimen mounted."""
    x, y = SPOTS[specimen]
    spec = {"size": SIZE, "frames": FRAMES, "seed": SEED, "x": x, "y": y, "fresh-basis": 1}
    for g, n in (("Quality", "Realistic"), ("Illumination", "HILO"), ("Drift", "Off"), ("Specimen", specimen)):
        apply(spec, preset(cfg, g, n))
    spec["specimen"] = SPECIMEN_IDS[specimen]
    return spec


def make_cases():
    cfg = load_presets()
    channels = [p["name"] for p in next(g for g in cfg["groups"] if g["name"] == "Channel")["presets"]]
    cases = []

    def add(name, spec, kind="movie", group="matrix", **extra):
        if spec.get("sim-type") == 9:
            # CSLM: the scan field = the camera's field. The preset's 25 um suits the viewer's 256 px field; over a
            # 32 px window it scans ~60x the area for nothing (a live focus scrub took 195 s instead of 11).
            spec["cslm-fov-um"] = 0
        cases.append({"name": name, "kind": kind, "group": group, "spec": spec, **extra})

    # The matrix: every specimen x every imaging mode (the Channel presets), from the start and after 10 s of light.
    for specimen in SPECIMEN_IDS:
        for ch in channels:
            for t in (0, 10):
                spec = base(cfg, specimen)
                apply(spec, preset(cfg, "Channel", ch))
                spec["start-sec"] = t
                if specimen == "Nanorulers" and SHORT[ch] in DARK_ON_RULERS:
                    continue
                add(f"{specimen.lower()}.{SHORT[ch]}.t{t}", spec)

    def cell(ch, **over):
        spec = base(cfg, "CellField")
        apply(spec, preset(cfg, "Channel", ch))
        spec["start-sec"] = 10
        spec.update(over)
        return spec

    # Variants the matrix does not reach (all on the cell field after 10 s).
    paint, wf = "ATTO655 DNA-PAINT", "mEGFP WideField"
    add("var.paint.epi", cell(paint, **{"illum-bfp": 0}), group="variant")
    add("var.paint.tirf", cell(paint, **{"illum-bfp": 1.03}), group="variant")
    add("var.wf.tirf", cell(wf, **{"illum-bfp": 1.03}), group="variant")
    for q in ("Fast", "Exhaustive"):
        for ch in (paint, wf):
            s = cell(ch)
            apply(s, preset(cfg, "Quality", q))
            add(f"var.{SHORT[ch]}.quality-{q.lower()}", s, group="variant")
    s = cell(paint)
    apply(s, preset(cfg, "Camera", "iXonUltra897"))
    add("var.paint.emccd", s, group="variant")
    add("var.paint.gaussian-psf", cell(paint, **{"psf-model": 0}), group="variant")
    add("var.paint.astig", cell(paint, **{"psf-zernike-preset": "AstigmatismStrong"}), group="variant")
    add("var.paint.na149", cell(paint, **{"na": 1.49}), group="variant")
    add("var.dstorm.fiducials", cell("AF647 dSTORM", **{"fid-density": 0.3}), group="variant")
    add("var.wf.lamina", cell(wf, **{"lamin-dye": -1, "lamin-mode": 3}), group="variant")
    for t, short in ((2, "sim3d"), (3, "latticesim2d"), (4, "latticesim3d"), (6, "lightsheet"), (7, "ringtirf")):
        add(f"var.wf.{short}", cell("SIM", **{"sim-type": t}), group="variant")
    add("var.cslm.no-pinhole", cell("CSLM", **{"cslm-pinhole-au": 0}), group="variant")
    add("var.cslm.rescan2", cell("CSLM", **{"cslm-rescan": 2}), group="variant")

    # Live (LiveScope, the viewer's and the adapter's live path): a focus scrub and a stage move.
    for ch, short in ((paint, "paint"), (wf, "wf"), ("SIM", "sim"), ("CSLM", "cslm"), ("BrightField", "bf")):
        add(f"live.{short}.focus", cell(ch, **{"start-sec": 0}), kind="live", group="live", live=["--zstep", "0.1"])
        add(f"live.{short}.move", cell(ch, **{"start-sec": 0}), kind="live", group="live",
            live=["--xstep", "0.2", "--xevery", "4", "--xfrom", "4"])

    # Drift: seeded and reproducible. The trajectory itself (two seeds, every preset) and images under it.
    for d in ("Low", "Medium", "High", "Extreme"):
        for seed in (42, 7):
            # (20 frames over 5 s; the world of seed 42 for both seeds: the seed draws the cell field too)
            s = cell(paint, seed=seed, **{"exposure-ms": 250, "world-seed": 42 ^ 0x43454C4C})
            apply(s, preset(cfg, "Drift", d))
            add(f"drift.{d.lower()}.seed{seed}", s, group="drift")
    for ch, d in ((wf, "High"), ("BrightField", "Medium"), ("SIM", "High"), ("AF647 dSTORM", "Extreme")):
        s = cell(ch)
        apply(s, preset(cfg, "Drift", d))
        add(f"drift.{SHORT[ch]}.{d.lower()}", s, group="drift")
    s = cell(paint, **{"drift-xy-angle-deg": 30, "drift-z-direction": 1, "drift-speed-wander-pct": 20,
                       "drift-wander-time-sec": 1})
    apply(s, preset(cfg, "Drift", "High"))
    add("drift.paint.wander", s, group="drift")
    CASES.write_text(json.dumps({"_note": "made by run.py --make-cases from web/live/mm_config.js (Expert); frozen",
                                 "cases": cases}, indent=1) + "\n", encoding="utf-8")
    print(f"{CASES}: {len(cases)} cases")


# ---- running ----

def spec_args(spec):
    return [a for k, v in spec.items() for a in (f"--{k}", str(v))]


class Served:
    """insiliscope_cli --serve: one tab-separated command per line, answered by '@@isc-done <code>'."""

    def __init__(self, cli, env):
        self.p = subprocess.Popen([cli, "--serve"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace",
                                  bufsize=1, env=env)

    def run(self, args):
        self.p.stdin.write("\t".join(args) + "\n")
        self.p.stdin.flush()
        lines = []
        while True:
            line = self.p.stdout.readline()
            if not line:
                raise RuntimeError("insiliscope_cli --serve ended: " + " | ".join(lines[-8:]))
            m = re.match(r"@@isc-done (-?\d+)", line)
            if m:
                return int(m.group(1)), lines
            if not line.startswith("@@"):
                lines.append(line.rstrip())

    def close(self):
        try:
            self.p.stdin.close()
            self.p.wait(timeout=30)
        except Exception:
            self.p.kill()


def timing_lines(lines):
    """-> [[phase, seconds, extra]] of the engine's ISC_TIMING lines"""
    out = []
    for l in lines:
        m = re.match(r"ISC_TIMING (\S.*?)\s+(-?[\d.]+) s(?:\s+(.*))?$", l.strip())
        if m:
            out.append([m.group(1), float(m.group(2)), m.group(3) or ""])
    return out


def profile(cases, bins, path):
    """Where the time goes: every case alone on all cores with ISC_TIMING=1, the camera's frames only (no photon
    pass). A movie twice in one served cli: cold (the world, the PSF kernel, every cache made) and warm (the same
    movie again). A live case once, with its ms per frame. Not a test: writes the phases as JSON."""
    env = dict(os.environ, ISC_TIMING="1")
    env.pop("ISC_THREADS", None)
    tmp = tempfile.mkdtemp(prefix="isc_prof_")
    res = {}
    for c in cases:
        t0 = time.perf_counter()
        if c["kind"] == "live":
            spec = c["spec"]
            args = [str(bins["live"]), "--frames", str(spec["frames"])] + c.get("live", []) +                    [f"{k}={v}" for k, v in spec.items() if k != "frames"]
            r = subprocess.run(args, capture_output=True, text=True, env=env)
            ms = [float(m.group(1)) for m in re.finditer(r"frame +\d+ +([\d.]+) ms", r.stdout)]
            res[c["name"]] = {"kind": "live", "wall": time.perf_counter() - t0, "frame_ms": ms,
                              "phases": timing_lines(r.stderr.splitlines())}
        else:
            sv = Served(str(bins["cli"]), env)
            runs = []
            for k in range(2):
                t1 = time.perf_counter()
                code, lines = sv.run(["--out", str(Path(tmp) / "m.tif")] + spec_args(c["spec"]))
                runs.append({"wall": time.perf_counter() - t1, "phases": timing_lines(lines), "code": code})
            sv.close()
            res[c["name"]] = {"kind": "movie", "cold": runs[0], "warm": runs[1]}
        print(f"  {c['name']:<34} {time.perf_counter() - t0:6.2f} s", flush=True)
    shutil.rmtree(tmp, ignore_errors=True)
    Path(path).write_text(json.dumps(res), encoding="utf-8")
    print(f"{path}: {len(res)} cases")


DRIFT_HIGH = {"drift-xy-nm-per-sqrt-sec": 5, "drift-xy-speed-nm-per-sec": 25, "drift-z-nm-per-sqrt-sec": 5,
              "drift-z-speed-nm-per-sec": 25}


def bench_cases(cases):
    """Timing-only cases at realistic fields (not goldens): the 32 px window is all setup and its beam is narrow."""
    by = {c["name"]: c for c in cases}
    out = []

    def add(name, src, **over):
        c = by[src]
        out.append(dict(c, name=name, spec=dict(c["spec"], **over)))

    for mode, sizes in (("paint", (128, 256)), ("wf", (128, 256, 512)), ("dstorm", (128,)), ("palm", (128,)),
                        ("sim", (128, 256)), ("cslm", (128,)), ("bf", (128,))):
        for s in sizes:
            add(f"{mode}.{s}", f"cellfield.{mode}.t10", size=s)
    add("sim3d.128", "var.wf.sim3d", size=128)
    add("latticesim3d.128", "var.wf.latticesim3d", size=128)
    for mode in ("wf", "sim", "dstorm", "palm", "cslm"):
        add(f"{mode}.128.drift", f"cellfield.{mode}.t10", size=128, **DRIFT_HIGH)
    for mode in ("paint", "wf", "sim", "cslm"):
        add(f"live.{mode}.focus.128", f"live.{mode}.focus", size=128)
    add("live.sim.move.128", "live.sim.move", size=128)
    add("live.wf.move.128", "live.wf.move", size=128)
    return out


def frame_ms(run, frames):
    s = sum(p[1] for p in run["phases"] if p[0].startswith("fl.frame.") or p[0] in ("bf.image", "bf.frame.noise"))
    return 1000.0 * s / max(1, frames)


def bench(cases, bins, path, base):
    bc = bench_cases(cases)
    profile(bc, bins, path)
    res = json.loads(Path(path).read_text(encoding="utf-8"))
    old = json.loads(Path(base).read_text(encoding="utf-8")) if base else {}

    def cell(v, o, unit):
        return f"{v:8.2f}{unit}" + (f" ({o / v:4.1f}x)" if o and v > 0 else "")

    print(f"\n{'case':<24} {'cold':>18} {'warm':>18} {'warm frame':>20}")
    for c in bc:
        r, o = res[c["name"]], old.get(c["name"])
        n = c["spec"]["frames"]
        if r["kind"] == "live":
            ms, oms = sorted(r["frame_ms"][1:]), sorted(o["frame_ms"][1:]) if o else None
            print(f"{c['name']:<24} {cell(r['frame_ms'][0] / 1000, o and o['frame_ms'][0] / 1000, ' s'):>18} "
                  f"{'':>18} {cell(ms[len(ms) // 2], oms and oms[len(oms) // 2], ' ms'):>20}  (first frame; median)")
        else:
            print(f"{c['name']:<24} {cell(r['cold']['wall'], o and o['cold']['wall'], ' s'):>18} "
                  f"{cell(r['warm']['wall'], o and o['warm']['wall'], ' s'):>18} "
                  f"{cell(frame_ms(r['warm'], n), o and frame_ms(o['warm'], n), ' ms'):>20}")


def read_drift(path):
    if not path.exists():
        return None
    return np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)[:, 1:]


def run_case(case, tmp, bins, served=None, env=None):
    """-> dict of arrays (photons, adu, drift)"""
    d = Path(tmp) / case["name"]
    d.mkdir(parents=True, exist_ok=True)
    out = {}
    if case["kind"] == "live":
        raw = d / "live.raw"
        spec = case["spec"]
        args = [str(bins["live"]), "--frames", str(spec["frames"]), "--dump", str(raw)] + case.get("live", []) + \
               [f"{k}={v}" for k, v in spec.items() if k not in ("frames",)]
        r = subprocess.run(args, capture_output=True, text=True, env=env)
        if r.returncode:
            raise RuntimeError(f"live_bench exit {r.returncode}: {r.stderr.strip()[-400:]}")
        a = np.fromfile(raw, dtype=np.uint16)
        n = spec["size"] * spec["size"]
        out["adu"] = a.reshape(-1, spec["size"], spec["size"])
        assert a.size == n * spec["frames"], a.size
    else:
        tif, ph = d / "movie.tif", d / "photons.tif"
        args = ["--out", str(tif), "--photons-out", str(ph)] + spec_args(case["spec"])
        if served is None:
            r = subprocess.run([str(bins["cli"])] + args, capture_output=True, text=True, env=env)
            code, lines = r.returncode, (r.stdout + r.stderr).splitlines()
        else:
            code, lines = served.run(args)
        if code:
            raise RuntimeError(f"cli exit {code}: " + " | ".join(lines[-6:]))
        out["photons"] = tifffile.imread(ph).astype(np.float32).reshape(-1, *tifffile.imread(ph).shape[-2:])
        out["adu"] = tifffile.imread(tif).reshape(out["photons"].shape)
        dr = read_drift(d / "movie.drift.csv")
        if dr is not None:
            out["drift"] = dr
    shutil.rmtree(d, ignore_errors=True)
    return out


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()[:16]


def rel_l2(a, b):
    a, b = a.astype(np.float64), b.astype(np.float64)
    n = np.sqrt((b * b).sum())
    return float(np.sqrt(((a - b) ** 2).sum()) / n) if n > 0 else float(np.abs(a - b).max())


def rel_adu(a, b):
    """sum |a - b| over the signal above the frames' floor (the 1st percentile: the offset), so the camera offset
    does not dilute it."""
    a, b = a.astype(np.float64), b.astype(np.float64)
    sig = np.clip(b - np.percentile(b, 1), 0, None).sum()
    return float(np.abs(a - b).sum() / max(sig, b.size))


def trim(a):
    """float32 with its lowest 8 mantissa bits dropped (<= 1.5e-5 relative: far below the tolerance; ~25 % smaller
    files). The exact bits are kept as a hash."""
    return (a.view(np.uint32) & np.uint32(0xFFFFFF00)).view(np.float32)


def stored(got):
    """-> what ref/<case>.npz keeps"""
    s = dict(got)
    if "photons" in s:
        s["photons"] = trim(got["photons"])
    for k in ("photons", "adu"):
        if k in got:
            s["sha_" + k] = np.array(sha(got[k]))
    return s


def compare(got, ref, tol):
    """-> (ok, exact, text)"""
    parts, ok, exact = [], True, True
    for k in ("photons", "adu", "drift"):
        if k not in ref and k not in got:
            continue
        if k not in got or k not in ref or got[k].shape != ref[k].shape:
            return False, False, f"{k}: shape {got.get(k, np.zeros(0)).shape} vs {ref.get(k, np.zeros(0)).shape}"
        same = str(ref["sha_" + k]) == sha(got[k]) if "sha_" + k in ref else np.array_equal(got[k], ref[k])
        exact &= same
        if k == "drift":
            e = float(np.abs(got[k] - ref[k]).max())
            good = e <= 1e-3
            parts.append(f"drift {'=' if same else f'{e:.2g} nm'}")
        else:
            e = rel_l2(got[k], ref[k]) if k == "photons" else rel_adu(got[k], ref[k])
            good = e <= tol
            parts.append(f"{k} {'=' if same else f'{e:.2e}'}")
        ok &= good
    return ok, exact, ", ".join(parts)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--make-cases", action="store_true")
    ap.add_argument("--freeze", action="store_true")
    ap.add_argument("--only", default="")
    ap.add_argument("--cold", action="store_true")
    ap.add_argument("--jobs", type=int, default=4, help="served cli processes side by side (default 4)")
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--bench", metavar="FILE", help="time the larger-field cases (128-512 px, not goldens) into FILE")
    ap.add_argument("--bench-base", metavar="FILE", help="an earlier --bench FILE: the table shows old / new")
    ap.add_argument("--profile", metavar="FILE", help="time every case's phases (ISC_TIMING) into FILE; no compare")
    ap.add_argument("--bin", default=str(ROOT / "build/msvc/cli/Release"))
    a = ap.parse_args()
    if a.make_cases:
        make_cases()
        return 0
    bins = {"cli": Path(a.bin) / f"insiliscope_cli{EXE}", "live": Path(a.bin) / f"live_bench{EXE}"}
    cases = json.loads(CASES.read_text(encoding="utf-8"))["cases"]
    if a.only:
        keys = a.only.split(",")
        cases = [c for c in cases if any(k in c["name"] for k in keys)]
    if a.bench:
        bench(cases, bins, a.bench, a.bench_base)
        return 0
    if a.profile:
        profile(cases, bins, a.profile)
        return 0
    REF.mkdir(exist_ok=True)
    env = dict(os.environ)
    env.setdefault("ISC_THREADS", str(max(1, (os.cpu_count() or 4) // a.jobs)))
    t_all = time.perf_counter()
    tmp = tempfile.mkdtemp(prefix="isc_golden_")
    results = {}
    lock = threading.Lock()

    # One worker per job, each with its own served cli (warm caches across its cases); the cases dealt longest first
    # to the least loaded worker, by the times of the last run (times.json).
    try:
        last = json.loads(TIMES.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        last = {}
    queues, load = [[] for _ in range(a.jobs)], [0.0] * a.jobs
    for c in sorted(cases, key=lambda c: -last.get(c["name"], 5.0)):
        k = load.index(min(load))
        queues[k].append(c)
        load[k] += last.get(c["name"], 5.0)

    def worker(q):
        served = None
        try:
            for c in q:
                t0 = time.perf_counter()
                try:
                    if c["kind"] == "movie" and not a.cold and served is None:
                        served = Served(str(bins["cli"]), env)
                    got = run_case(c, tmp, bins, None if a.cold else served, env)
                    err = None
                except Exception as e:   # (a failed case is a result, the others go on)
                    got, err = None, str(e)
                    if served is not None:
                        served.close()
                        served = None
                dt = time.perf_counter() - t0
                with lock:
                    results[c["name"]] = (got, err, dt)
                    print(f"  {c['name']:<34} {dt:6.2f} s" + (f"  ERROR {err}" if err else ""), flush=True)
        finally:
            if served is not None:
                served.close()

    print(f"{len(cases)} cases, {a.jobs} jobs, ISC_THREADS={env['ISC_THREADS']}")
    with ThreadPoolExecutor(a.jobs) as ex:
        list(ex.map(worker, queues))
    shutil.rmtree(tmp, ignore_errors=True)
    wall = time.perf_counter() - t_all
    last.update({n: round(r[2], 2) for n, r in results.items() if not r[1]})
    TIMES.write_text(json.dumps(dict(sorted(last.items())), indent=1) + "\n", encoding="utf-8")

    fails, inexact, missing = [], 0, 0
    print()
    for c in cases:
        got, err, dt = results[c["name"]]
        path = REF / f"{c['name']}.npz"
        if err:
            fails.append(c["name"])
            print(f"FAIL {c['name']}: {err}")
            continue
        if a.freeze:
            np.savez_compressed(path, **stored(got))
            continue
        if not path.exists():
            missing += 1
            print(f"NEW  {c['name']} (no reference: --freeze)")
            continue
        with np.load(path) as z:
            ref = {k: z[k] for k in z.files}
        ok, exact, text = compare(got, ref, a.tol)
        inexact += ok and not exact
        if not ok:
            fails.append(c["name"])
        if not ok or not exact:
            print(f"{'FAIL' if not ok else 'near'} {c['name']:<34} {text}")
    # Drift: the seed sets the path (two seeds, two paths), the rest of the case does not.
    for c in cases:
        m = re.match(r"(drift\.\w+)\.seed42$", c["name"])
        other = results.get(m.group(1) + ".seed7") if m else None
        here = results[c["name"]][0]
        if other and other[0] and here and "drift" in here and "drift" in other[0]:
            if np.array_equal(here["drift"], other[0]["drift"]):
                fails.append(c["name"])
                print(f"FAIL {c['name']}: seeds 42 and 7 give the same drift")
    cpu = sum(r[2] for r in results.values())
    npass = len(cases) - len(fails) - missing
    print(f"\n{len(cases)} cases in {wall:.1f} s wall ({cpu:.1f} s summed over cases); "
          + ("references written to " + str(REF) if a.freeze else
             f"{npass} pass ({npass - inexact} bit for bit, {inexact} within {a.tol:g}: the 'near' lines), "
             f"{len(fails)} fail, {missing} without a reference"))
    return 1 if fails or missing else 0


if __name__ == "__main__":
    sys.exit(main())
