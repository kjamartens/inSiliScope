#!/usr/bin/env node
// Builds the webSMLM block (M4): dist/cellfield_block.js, a drop-in replacement for webSMLM's
// `const CellField=(function(){...})();` IIFE, generated from the insiliscope_block target (the core's
// C ABI and the engine's sample drift, WASM inlined, instantiated synchronously) plus the thin JS wrapper below. Same entry point
// and return shape as the IIFE it replaces: CellField.buildWindow(w, h, opts).
//
//   node tools/make_cellfield_block.mjs                    # (re)write dist/cellfield_block.js
//   node tools/make_cellfield_block.mjs --check <file>     # exit 1 unless <file>'s module is this build's
//   node tools/make_cellfield_block.mjs --out <file>
//
// Build first: source ~/emsdk/emsdk_env.sh && cmake --preset wasm && cmake --build --preset wasm
// The header records the source commit (GITHUB_SHA in CI, else git HEAD, "+dirty" if the tree has
// changes), the Emscripten version, the ABI and sha256 of the module text; --check compares only
// the module, so a block built from the same sources at another commit still passes.
import crypto from 'node:crypto';
import { execSync } from 'node:child_process';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const SRC = path.join(ROOT, 'build/wasm/cli/insiliscope_block.js');
const args = process.argv.slice(2);
const argVal = k => { const i = args.indexOf(k); return i >= 0 ? args[i + 1] : null; };
const OUT = path.resolve(argVal('--out') || path.join(ROOT, 'dist/cellfield_block.js'));
const BEGIN = '// ==== BEGIN insiliscope CellField block ====';
const END = '// ==== END insiliscope CellField block ====';

const mod = fs.readFileSync(SRC, 'utf8');
if (/[^\x09\x0a\x0d\x20-\x7e]/.test(mod)) throw new Error('module is not plain ASCII (SINGLE_FILE_BINARY_ENCODE=0?)');
const sha = crypto.createHash('sha256').update(mod).digest('hex');

const checkFile = argVal('--check');
if (checkFile) {
  const text = fs.readFileSync(checkFile, 'utf8');
  const got = (/^\/\/ sha256\(module\): ([0-9a-f]{64})$/m.exec(text) || [])[1];
  const lit = (/^\)\((".*")\);$/m.exec(text) || [])[1];
  const actual = lit ? crypto.createHash('sha256').update(JSON.parse(lit)).digest('hex') : null;
  if (got !== actual) { console.error(`${checkFile}: header checksum does not match its module`); process.exit(1); }
  if (actual !== sha) { console.error(`${checkFile}: module ${String(actual).slice(0, 12)} != this build ${sha.slice(0, 12)}`); process.exit(1); }
  console.log(`${checkFile} matches this build (sha256 ${sha.slice(0, 12)})`);
  process.exit(0);
}

const sh = c => { try { return execSync(c, { cwd: ROOT, stdio: ['ignore', 'pipe', 'ignore'] }).toString().trim(); } catch { return ''; } };
const repo = process.env.GITHUB_REPOSITORY ? `${process.env.GITHUB_SERVER_URL || 'https://github.com'}/${process.env.GITHUB_REPOSITORY}`
                                           : 'https://github.com/kjamartens/insiliscope';
const commit = process.env.GITHUB_SHA || ((sh('git rev-parse HEAD') || 'unknown') +
  (sh('git status --porcelain -- core cli tools CMakeLists.txt CMakePresets.json') ? '+dirty' : ''));
const header = fs.readFileSync(path.join(ROOT, 'engine/world_abi/include/insiliscope/insiliscope.h'), 'utf8');
const abi = /#define ISC_ABI_VERSION (\d+)/.exec(header)[1];
const structs = /#define ISC_STRUCT_COUNT (\d+)/.exec(header)[1];   // read, not repeated here: it stood at 4 after ABI 22 made it 5
const cache = fs.readFileSync(path.join(ROOT, 'build/wasm/CMakeCache.txt'), 'utf8');
const tc = (/CMAKE_TOOLCHAIN_FILE:\w+=(.+)/.exec(cache) || [])[1];
const verFile = tc && path.resolve(path.dirname(tc.trim()), '../../../emscripten-version.txt');
const emver = verFile && fs.existsSync(verFile) ? fs.readFileSync(verFile, 'utf8').trim().replace(/"/g, '') : 'unknown';

// The wrapper. Kept ES2017 and self-contained: CellField.workerSource() re-evaluates this very
// function (with the module text) inside a Web Worker.
function cellFieldFactory(SRC) {
  'use strict';
  const ABI = __ABI__;
  // webSMLM's CF_PARAMS (cell_field_sim defaults as tuned there, build 2026-09-24f; the shaped nucleus and
  // microtubule start/end sampling of 2026-10-05 at the core's defaults), passed
  // explicitly so a change of the core's own defaults cannot move webSMLM's field. Every lattice
  // site carries a dye (the microtubules' label at density 1, fluorescent fraction 1; core ABI 10), as
  // in the JS it replaces: webSMLM applies its own labelling efficiency to the returned sites. No nuclear pores
  // (npcDensity 0; insiliscope's cell field has 8 per um^2 of envelope since issue 15): webSMLM's field stays the
  // microtubules; opts.params { npcDensity: 8, ... } adds them (sites with structure 1). No nuclear lamina either
  // (laminDensity 0, the core's default; ABI 16): opts.params { laminDensity: 50 } adds it (structure 2).
  const DEFAULTS = {
    chunkSize: 26, jitter: 1, density: 0.7,
    cellDiamMin: 20, cellDiamMax: 30, cellElongMin: 0.8, cellElongMax: 1, cellBlob: 0.6, cellRough: 0.05, cellFractalDim: 1.2,
    nucLongMin: 8, nucLongMax: 12, nucRatioMin: 0.6, nucRatioMax: 1, nucHeightMin: 0.2, nucHeightMax: 0.3,
    nucOffsetFrac: 0.1, nucMargin: 0.5, nucBaseMin: 0.4, nucBaseMax: 0.9,
    nucIrregMin: 0.03, nucIrregMax: 0.2, nucBendMin: 0, nucBendMax: 0.3, nucSmooth: 2.5, nucThickIrreg: 0.1,
    nucAsym: 0.5, nucWidestMin: 0.2, nucWidestMax: 0.4,
    cytoRimHeightMin: 0.2, cytoRimHeightMax: 0.5, cytoEdgeRiseMin: 0.1, cytoEdgeRiseMax: 0.5,
    cytoMidHeightMin: 2, cytoMidHeightMax: 3.5, cytoMidDistanceMin: 0.1, cytoMidDistanceMax: 0.3,
    cytoMaxSlope: 2, cytoDomeSlope: 4, cytoRelaxUm: 1, cytoRings: 60, cytoTheta: 256,
    enablePacking: 1, allowPackRotation: 1, packFrac: 1.0, relaxIters: 80, relaxDamping: 0.55,
    mtDensity: 0.9, mtStartDecayPct: 1.6, mtFootprintStartPct: 85, mtEndDecayPct: 20, mtDirKappa: 1.5, mtWobbleTurn: 0.8, mtWobbleFactor: 1.05,
    mtStepLen: 0.05, mtSmoothLen: 1.5, mtMinTurnRadius: 0.15, mtMinSeparation: 0.05, mtMaxZSlope: 5,
    npcDensity: 0, npcMinDistNm: 180, npcRadiusNm: 53.5, npcRingSepNm: 50, npcCornerSpreadNm: 12,
    laminDensity: 0, laminNpcExclNm: 40,
  };
  // The labelled site fraction (before ABI 10 the params labelEfficiency + labelNonBleaching; still accepted
  // in opts.params and mapped onto the label's density).
  const LABEL_KEYS = ['labelEfficiency', 'labelNonBleaching'];
  const PAD_UM = (12.5 + 12 + 5) / 1000;   // MT radius + binder + max linker: dye reach from the centreline
  // The specimens (insiliscope's data/specimens.json, the core param 'specimen', ABI 12): 0 the cell field, 1 the
  // DNA-origami nanorulers (their params origami*: engine/structure/params.h); STRUCTURES = ISC_STRUCT_COUNT (ABI 16: 0 the
  // microtubules, 1 the nuclear pores, 2 the nuclear lamina, 3 the docking strands).
  const SPECIMENS = ['CellField', 'Nanorulers'], STRUCTURES = __STRUCTS__, ORIGAMI_STRIDE = 10;
  let M = null, world = 0, worldKey = '';

  function mod() {
    if (M) return M;
    M = new Function('var Module={};\n' + SRC + '\n;return Module;')();
    if (!M._isc_abi_version || M._isc_abi_version() !== ABI) throw new Error('CellField: WASM module ABI mismatch');
    return M;
  }
  function cstr(s) {
    const n = M.lengthBytesUTF8(s) + 1, p = M._malloc(n);
    M.stringToUTF8(s, p, n);
    return p;
  }
  function getWorld(seed, p) {
    const key = seed + JSON.stringify(p);
    if (world && key === worldKey) return world;
    if (world) M._isc_world_free(world);
    const hp = M._isc_params_new();
    for (const k of Object.keys(p)) {
      if (LABEL_KEYS.indexOf(k) >= 0) continue;
      const s = cstr(k);
      const r = M._isc_params_set(hp, s, +p[k]);
      M._free(s);
      if (r !== 0) { M._isc_params_free(hp); world = 0; throw new Error('CellField: unknown parameter ' + k); }
    }
    world = M._isc_world_new(seed >>> 0, hp);
    M._isc_params_free(hp);
    const given = LABEL_KEYS.some(k => k in p);
    const density = given ? Math.min(1, Math.max(0, (+p.labelEfficiency || 0) + (+p.labelNonBleaching || 0))) : 1;
    const lp = M._malloc(16);
    M.HEAPF64[lp >> 3] = density;
    M.HEAPF64[(lp >> 3) + 1] = 1;
    // every structure (ISC_STRUCT_*: the microtubules, the nuclear pores and lamina, the docking strands; a world
    // yields its own only), each with its built-in label linkage (the rest of the label NaN / default)
    let r = 0;
    for (let s = 0; s < STRUCTURES && r === 0; s++) r = M._isc_world_set_label(world, s, lp, 2);   // ISC_LABEL_DENSITY, ISC_LABEL_FLUORESCENT_FRACTION
    M._free(lp);
    if (r !== 0) { M._isc_world_free(world); world = 0; throw new Error('CellField: bad label'); }
    worldKey = key;
    return world;
  }
  // Calls fn(ptr, cap) with a double buffer, growing it until the result fits; returns [n, copy].
  function query(stride, fn) {
    let cap = 4096;
    for (;;) {
      const ptr = M._malloc(cap * stride * 8);
      const n = fn(ptr, cap);
      if (n <= cap) {
        const out = n > 0 ? M.HEAPF64.slice(ptr / 8, ptr / 8 + n * stride) : new Float64Array(0);
        M._free(ptr);
        if (n < 0) throw new Error('CellField: bad window');
        return [n, out];
      }
      M._free(ptr);
      cap = n;
    }
  }
  function countMts(w, cells, win) {
    let nMt = 0, capPts = 1 << 16, capMts = 1024;
    for (let c = 0; c < cells.length; c += 14) {
      const cx = cells[c], cy = cells[c + 1], x = cells[c + 2], y = cells[c + 3], rot = cells[c + 4];
      let nm, tot, xyz, lens;
      for (;;) {
        const pXyz = M._malloc(capPts * 24), pLens = M._malloc(capMts * 4), pTot = M._malloc(4);
        nm = M._isc_cell_microtubules(w, cx, cy, pXyz, capPts, pLens, capMts, pTot);
        tot = M.HEAP32[pTot >> 2];
        if (nm >= 0 && nm <= capMts && tot <= capPts) {
          xyz = M.HEAPF64.slice(pXyz / 8, pXyz / 8 + tot * 3);
          lens = M.HEAP32.slice(pLens >> 2, (pLens >> 2) + nm);
        }
        M._free(pXyz); M._free(pLens); M._free(pTot);
        if (nm < 0) break;
        if (xyz) break;
        capPts = Math.max(capPts, tot); capMts = Math.max(capMts, nm);
      }
      if (!xyz) continue;
      const cr = Math.cos(rot), sr = Math.sin(rot);
      let k = 0;
      for (let i = 0; i < nm; i++) {
        let hit = false, px = 0, py = 0, pz = 0;
        for (let j = 0; j < lens[i]; j++, k++) {
          const lx = xyz[3 * k], ly = xyz[3 * k + 1], z = xyz[3 * k + 2];
          const X = x + lx * cr - ly * sr, Y = y + lx * sr + ly * cr;
          if (j > 0 && !hit)
            hit = Math.max(px, X) + PAD_UM >= win.x0 && Math.min(px, X) - PAD_UM <= win.x1 &&
                  Math.max(py, Y) + PAD_UM >= win.y0 && Math.min(py, Y) - PAD_UM <= win.y1 &&
                  Math.max(pz, z) + PAD_UM >= win.zLo && Math.min(pz, z) - PAD_UM <= win.zHi;
          px = X; py = Y; pz = z;
        }
        if (hit) nMt++;
      }
    }
    return nMt;
  }

  // Same contract as the JS IIFE it replaces. w,h = structure canvas (px); the window is w x h px
  // (pxnm each) centred on world (xUm, yUm) um. Returns { sites: [[x px, y px, z nm, structure], ...], nCells,
  // nMt, removed, packed }: z measured from focusUm above the coverslip, sites within +-slabNm of it.
  // nCells = cells whose footprint reaches within 0.5 um of the window; nMt = microtubules whose
  // centreline comes within dye reach of the window (slab included); removed = null (cells are
  // packed on fixed 8x8-chunk blocks, independent of the window, so a pan never re-packs; the
  // per-window prune count no longer exists); packed = packing on. structure (the 4th entry; the IIFE had 3): 0 a
  // microtubule's dye, 1 a nuclear pore's (only with opts.params.npcDensity > 0), 2 a nuclear lamina point's (only with
  // opts.params.laminDensity > 0), 3 a nanoruler's docking strand (2 before ABI 16).
  // Optional opts.params: overrides of DEFAULTS (core parameter names).
  // Optional opts.specimen: 'CellField' (default) or 'Nanorulers' (or 0 / 1): DNA-origami rods lying on the
  // coverslip, three spots of docking strands 80 nm apart (origamiSpacingNm), or 2D origami (origamiDesign 1, the TU
  // Delft logo); their params (origamiDensity, origamiLpNm, origamiStrandsPerSpot, ...) in opts.params. A nanoruler window has nCells = nMt = 0 and nRulers = the molecules
  // whose dyes can reach it; its sites are the docking strands' dyes (z ~ 13.5 nm above the coverslip).
  function buildWindow(w, h, o) {
    mod();
    const seed = o.seed | 0, pxUm = o.pxnm / 1000;
    const sp = typeof o.specimen === 'string' ? SPECIMENS.indexOf(o.specimen) : (o.specimen | 0);
    if (!(sp >= 0 && sp < SPECIMENS.length)) throw new Error('CellField: unknown specimen ' + o.specimen);
    const p = Object.assign({}, DEFAULTS, o.params || {}, { specimen: sp });
    if (o.mtDensity !== undefined) p.mtDensity = o.mtDensity;
    if (o.cellDensity !== undefined) p.density = o.cellDensity;
    const wd = getWorld(seed, p);
    const halfW = w * pxUm / 2, halfH = h * pxUm / 2, slabUm = o.slabNm / 1000;
    const win = { x0: o.xUm - halfW, x1: o.xUm + halfW, y0: o.yUm - halfH, y1: o.yUm + halfH,
                  zLo: o.focusUm - slabUm, zHi: o.focusUm + slabUm };
    // x, y, z, id, structure per dye (ABI 10)
    const [n, buf] = query(5, (ptr, cap) =>
      M._isc_sites_in_window(wd, win.x0, win.y0, win.x1, win.y1, win.zLo, win.zHi, ptr, cap));
    const sites = new Array(n);
    for (let i = 0; i < n; i++) {
      const X = buf[5 * i], Y = buf[5 * i + 1], Z = buf[5 * i + 2];
      sites[i] = [w / 2 + (X - o.xUm) / pxUm, h / 2 + (Y - o.yUm) / pxUm, (Z - o.focusUm) * 1000, buf[5 * i + 4]];
    }
    if (sp === 1) {
      const [nRulers] = query(ORIGAMI_STRIDE, (ptr, cap) => M._isc_origami_in_window(wd, win.x0, win.y0, win.x1, win.y1, ptr, cap));
      return { sites, nCells: 0, nMt: 0, nRulers, removed: null, packed: false };
    }
    const [nCells, cells] = query(14, (ptr, cap) =>
      M._isc_cells_in_window(wd, win.x0 - 0.5, win.y0 - 0.5, win.x1 + 0.5, win.y1 + 0.5, ptr, cap));
    return { sites, nCells, nMt: countMts(wd, cells, win), removed: null, packed: !!p.enablePacking };
  }
  // The sample drift (insiliscope's engine/motion/Drift.h DriftTrajectory, isc_drift_trajectory): per frame
  // f = 0 .. frames-1, the sample's displacement {x, y, z} in nm, 0 at frame 0. A random walk (every frame a normal
  // step per axis of variance sigma^2 x frameSec, sigma = RMS nm after 1 s: xyNmPerSqrtSec for x and y each,
  // zNmPerSqrtSec) plus, in opts, a directed part: xySpeedNmPerSec, zSpeedNmPerSec, xyAngleDeg (-1 = random per
  // seed), zDirection (1 up, -1 down, 0 random per seed), angleWanderDeg and zAngleWanderDeg (each direction swings
  // within +/- this, deg; defaults 180 and 90), speedWanderPct, wanderTimeSec (the slow wander's correlation time).
  // The same path as an insiliscope movie of that seed (its `seed` option) with the same settings.
  // (DriftSettings' fields in its order, with its defaults)
  const DRIFT_KEYS = [['xyNmPerSqrtSec', 0], ['zNmPerSqrtSec', 0], ['xySpeedNmPerSec', 0], ['zSpeedNmPerSec', 0], ['xyAngleDeg', -1],
    ['zDirection', 0], ['angleWanderDeg', 180], ['zAngleWanderDeg', 90], ['speedWanderPct', 0], ['wanderTimeSec', 60]];
  function driftTrajectory(seed, frames, frameSec, xyNmPerSqrtSec, zNmPerSqrtSec, opts) {
    mod();
    const s = Object.assign({}, opts || {}, { xyNmPerSqrtSec: +xyNmPerSqrtSec || 0, zNmPerSqrtSec: +zNmPerSqrtSec || 0 });
    const n = Math.max(0, frames | 0), ps = M._malloc(DRIFT_KEYS.length * 8), po = M._malloc(Math.max(1, n) * 24);
    DRIFT_KEYS.forEach(([k, d], i) => { M.HEAPF64[(ps >> 3) + i] = s[k] === undefined ? d : +s[k]; });
    const r = M._isc_drift_trajectory(+seed || 0, n, +frameSec, ps, po);
    const v = M.HEAPF64.slice(po >> 3, (po >> 3) + 3 * n);
    M._free(ps); M._free(po);
    if (r < 0) throw new Error('CellField: bad drift arguments');
    const t = new Array(n);
    for (let f = 0; f < n; f++) t[f] = { x: v[3 * f], y: v[3 * f + 1], z: v[3 * f + 2] };
    return t;
  }
  // Frees the cached world (it is rebuilt on the next call).
  function dispose() { if (world) M._isc_world_free(world); world = 0; worldKey = ''; }
  // JS source text that evaluates to an independent CellField (for a Web Worker).
  function workerSource() { return '(' + cellFieldFactory.toString() + ')(' + JSON.stringify(SRC) + ')'; }

  return { buildWindow, driftTrajectory, dispose, workerSource, defaults: Object.assign({}, DEFAULTS), abiVersion: ABI };
}

const factory = cellFieldFactory.toString().replace('__ABI__', abi).replace('__STRUCTS__', structs);
const text = `${BEGIN}
// GENERATED by tools/make_cellfield_block.mjs in ${repo} -- do not edit; regenerate instead.
// source: ${repo}/tree/${commit}
// commit: ${commit}
// emscripten: ${emver}; core C ABI ${abi}
// sha256(module): ${sha}
// licence: BSD-3-Clause, ${repo}/blob/${commit}/LICENSE
// rebuild: cmake --preset wasm && cmake --build --preset wasm && node tools/make_cellfield_block.mjs
// Replaces webSMLM's CellField IIFE: the insiliscope core and drift (C++ -> WASM, the module text in the
// last line, WASM inlined) + a thin wrapper. CellField.buildWindow(w, h, opts) as before
// (see the comment on buildWindow); the module is instantiated synchronously on first use.
// CellField.driftTrajectory(seed, frames, frameSec, xyNmPerSqrtSec, zNmPerSqrtSec, opts): the
// sample drift of insiliscope's MM adapter, cli and viewer (random walk + directed part in opts; same path per seed).
// CellField.workerSource() gives source text that evaluates to a CellField inside a Web Worker.
// Needs a browser main thread or worker (in Node, fake one: globalThis.WorkerGlobalScope,
// self, location). The sha256 above covers the JSON-decoded module string.
const CellField=(${factory}
)(${JSON.stringify(mod)});
${END}
`;
fs.mkdirSync(path.dirname(OUT), { recursive: true });
fs.writeFileSync(OUT, text);
console.log(`wrote ${path.relative(ROOT, OUT)}: ${(text.length / 1024).toFixed(1)} KB, ABI ${abi}, emscripten ${emver}, commit ${commit.slice(0, 12)}, sha256 ${sha.slice(0, 12)}`);
