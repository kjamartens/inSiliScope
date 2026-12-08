#!/usr/bin/env node
// SPDX-License-Identifier: BSD-3-Clause
// The ground truth at Save (docs/ground-truth.md) under Node, on the viewer's WASM module (web/insiliscope_module.js):
//   - isc_scope_gt on a fresh Record's file (dSTORM on the nanorulers, with beads): the files packed as the viewer
//     unpacks them (frames.csv, localizations.csv, README.txt), a row per frame, beads as kind fiducial, the rows
//     at a higher threshold of core photons the lower one's with that many;
//   - a Record's file with a light history (recordFrom): the replay, then the recorded runs;
//   - a WideField file: dyes.csv and the density volume (an ImageJ float32 stack: its description's spacing and
//     unit), dyes.csv left out on request (the volume stays); the viewer's way (Module.onGtFile: each file out of the
//     heap as it is made) gives the same files, in order;
//   - in two steps (isc_scope_gt_run from a lower threshold / with the dye list, then isc_scope_gt_files): the same;
//   - frames the lamp alone draws (and dark ones) get their rows, the frames after numbered on; a BrightField Record;
//   - with the cli (build/msvc/cli/Release/insiliscope_cli.exe, or ISC_CLI): insiliscope_cli --settings f --gt-out d
//     writes the same files, byte for byte (skipped without a cli) -- the module drops the frames (no camera noise,
//     no lamp: GroundTruth::framesUnused), the cli renders them.
//   node tests/web/gt_unit.mjs
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import zlib from 'node:zlib';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { loadWasmScope } from '../parity/wasm_scope.mjs';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..');
const t0 = performance.now();
let fail = 0;
const check = (ok, what) => { if (!ok) fail++; console.log(`${ok ? 'ok  ' : 'FAIL'}  ${what}`); };
const { M } = await loadWasmScope(fs.readFileSync(path.join(ROOT, 'web/insiliscope_module.js'), 'utf8'));
const str = s => { const n = M.lengthBytesUTF8(s) + 1, p = M._malloc(n); M.stringToUTF8(s, p, n); return p; };

// isc_scope_gt's packed files without Module.onGtFile (the viewer sets it: each file out of the heap as it is made):
// name \n size \n bytes, repeated.
function unpack(bytes) {
  const files = new Map();
  let i = 0;
  const line = () => { const j = bytes.indexOf(10, i); const s = new TextDecoder().decode(bytes.subarray(i, j)); i = j + 1; return s; };
  while (i < bytes.length) {
    const name = line(), size = +line();
    files.set(name, bytes.slice(i, i + size));
    i += size;
  }
  return files;
}
function gt(text, { min = 300, vol = [10, 10], dyeCsv = 1 } = {}) {
  const s = str(text);
  const n = M._isc_scope_gt(s, min, vol[0], vol[1], dyeCsv);
  M._free(s);
  if (n < 0) throw new Error(M.UTF8ToString(M._isc_scope_gt_error()));
  const p = M._isc_scope_gt_data(), out = unpack(M.HEAPU8.slice(p, p + n));
  M._isc_scope_gt_free();
  return out;
}
const file = parts => JSON.stringify({ format: 'insiliscope-settings', version: 1, made: { app: 'viewer' }, parts });
const text = b => new TextDecoder().decode(b);
const rows = b => text(b).trim().split('\n');

// ---- a fresh Record: dSTORM nanorulers, beads ----
const fresh = file({
  sample: { values: { specimen: 'Nanorulers', 'ruler-mode': 'dSTORM', 'world-seed': 7, seed: 7, 'fid-density': 0.5 } },
  settings: { values: { 'psf-model': 0, 'blink-min-photons': 0 } },
  measurement: { values: { size: 32, frames: 6, 'exposure-ms': 50, 'start-sec': 5 }, record: { mode: 'fresh', frames: 6 } },
});
let tf = performance.now();
const a = gt(fresh, { min: 5 });
const msFresh = performance.now() - tf;
const a300 = gt(fresh);
const loc = a.get('localizations.csv'), loc300 = a300.get('localizations.csv');
const fr = a.get('frames.csv');
const head = loc ? rows(loc)[0].split(',') : [];
const col = k => head.indexOf(k);
const body = loc ? rows(loc).slice(1).map(r => r.split(',')) : [];
check(fr && rows(fr).length === 7 && loc && loc300 && a.has('README.txt') && ![...a.keys()].some(k => k.startsWith('localizations_min')),
  `a fresh Record: frames.csv (6 rows), localizations.csv, README.txt (${[...a.keys()].join(', ')}; ${msFresh.toFixed(0)} ms)`);
{
  const core = col('core_photons'), hi = rows(loc300);
  const want = [rows(loc)[0], ...rows(loc).slice(1).filter(r => +r.split(',')[core] >= 300)];
  check(core > 0 && body.length > 0 && body.every(r => +r[core] >= 5 && +r[core] <= +r[col('intensity [photon]')] + 1e-3) &&
    hi.length > 1 && hi.length < body.length + 1 && hi.join('\n') === want.join('\n'),
    `the threshold on core photons: >= 5 (${body.length} rows, each no more than its photons on the camera); at 300 the same rows with >= 300 (${hi.length - 1})`);
}
check(body.some(r => r[col('kind')] === 'fiducial') && body.some(r => r[col('kind')] === 'emitter'),
  'beads in the localization tables as kind fiducial, beside the blinks');
check(body.filter(r => r[col('kind')] === 'emitter').every(r => r[col('site_x_world_um')] !== ''),
  'every blink row has its binding site');

// ---- a Record's file with a light history ----
const hist = file({
  sample: { values: { specimen: 'Nanorulers', 'ruler-mode': 'dSTORM', 'world-seed': 7, seed: 7 } },
  settings: { values: { 'psf-model': 0 } },
  measurement: {
    values: { size: 32, frames: 5, 'exposure-ms': 50 }, record: { mode: 'live', frames: 5 },
    history: { recordFrom: 1, records: [{ n: 4, lit: true, set: { size: 32, 'psf-model': 0, 'exposure-ms': 50 } },
      { n: 3, lit: true, set: {} }, { n: 2, lit: true, set: { 'laser-640': 3 } }] },
  },
});
const b = gt(hist);
const bf = rows(b.get('frames.csv'));
check(bf.length === 6 && Math.abs(+bf[1].split(',')[1] - 0.2) < 1e-9,
  `a Record after a light history (recordFrom 1): its 5 recorded frames, the first at t = 0.2 s (${bf[1].split(',')[1]})`);

// ---- WideField: the dye list and the volume ----
const wf = file({
  sample: { values: { specimen: 'Nanorulers', 'ruler-mode': 'WideField', 'world-seed': 7, seed: 7 } },
  settings: { values: { 'psf-model': 0 } },
  measurement: { values: { size: 24, frames: 3, 'exposure-ms': 50 }, record: { mode: 'fresh', frames: 3 } },
});
const c = gt(wf, { vol: [100, 50] });
const vol = [...c.keys()].find(k => k.startsWith('gt_volume_'));
const desc = vol ? text(c.get(vol).subarray(0, 600)) : '';
const dyes = c.has('dyes.csv') ? rows(c.get('dyes.csv')).slice(1) : [];
check(dyes.length > 0 && vol && /spacing=0\.05\n/.test(desc) && /unit=micron/.test(desc) && /insiliscope\.origin-um=/.test(desc),
  `WideField: dyes.csv (${dyes.length} dyes) and ${vol} (spacing 0.05 um, unit micron, the origin)`);
const c2 = gt(wf, { vol: [100, 50], dyeCsv: 0 });
check(!c2.has('dyes.csv') && c2.has(vol), 'dyes.csv left out on request, the volume kept');
{
  const got = [];
  M.onGtFile = (name, bytes) => got.push([name, bytes]);
  const s = str(wf), n = M._isc_scope_gt(s, 300, 100, 50, 1);
  M._free(s);
  M.onGtFile = null;
  const same = got.length === c.size && got.every(([k, b], i) => k === [...c.keys()][i] && b.length === c.get(k).length && b.every((x, j) => x === c.get(k)[j]));
  check(n === got.reduce((t, f) => t + f[1].length, 0) && same, `Module.onGtFile (the viewer's): the same ${got.length} files, one at a time`);
}

// ---- in two steps (the Save box starts the run while it is open): rows from a lower threshold, the dye list's
// sites found for a files call without it: the same files ----
function gtSplit(text, runMin, runDyes, { min = 300, vol = [10, 10], dyeCsv = 1, keepFirst = false } = {}) {
  const s = str(text), rc = M._isc_scope_gt_run(s, runMin, runDyes);
  M._free(s);
  if (rc < 0) throw new Error(M.UTF8ToString(M._isc_scope_gt_error()));
  if (keepFirst) {   // files for other options first, the run kept (the viewer's files made as the run ends)
    if (M._isc_scope_gt_files(1e9, 50, 50, 1 - dyeCsv, 1) < 0) throw new Error(M.UTF8ToString(M._isc_scope_gt_error()));
    M._isc_scope_gt_free();
  }
  const n = M._isc_scope_gt_files(min, vol[0], vol[1], dyeCsv, 0);
  if (n < 0) throw new Error(M.UTF8ToString(M._isc_scope_gt_error()));
  const p = M._isc_scope_gt_data(), out = unpack(M.HEAPU8.slice(p, p + n));
  M._isc_scope_gt_free();
  return out;
}
const sameFiles = (x, y) => x.size === y.size && [...x].every(([k, v], i) => k === [...y.keys()][i] && v.length === y.get(k).length && v.every((q, j) => q === y.get(k)[j]));
check(sameFiles(gtSplit(fresh, 0, 1, { min: 5 }), a) && sameFiles(gtSplit(fresh, 5, 1), a300) && sameFiles(gtSplit(hist, 2, 1), b),
  'isc_scope_gt_run from a lower threshold (0, 5, 2), then isc_scope_gt_files at 5 or 300: the same files (fresh, history)');
check(sameFiles(gtSplit(wf, 5, 1, { vol: [100, 50], dyeCsv: 0 }), c2) && sameFiles(gtSplit(wf, 5, 1, { vol: [100, 50] }), c),
  'a run with the dye list serves files without it (and with it): the same files');
check(sameFiles(gtSplit(fresh, 0, 1, { min: 5, keepFirst: true }), a) && sameFiles(gtSplit(wf, 5, 1, { vol: [100, 50], keepFirst: true }), c),
  'files for other options first (the run kept), then these: the same files');
{
  const n = M._isc_scope_gt_files(300, 10, 10, 1, 0);
  check(n < 0 && /no ground truth rendered/.test(M.UTF8ToString(M._isc_scope_gt_error())), 'isc_scope_gt_files with no run: an error');
}

// ---- frames with no fluorescence movie (the lamp alone, no light) and the lamp beside the fluorescence: a row each,
// the frames after numbered on (the module drops the frames: no noise, no lamp; the cli renders them) ----
const lamp = file({
  sample: { values: { specimen: 'Nanorulers', 'ruler-mode': 'dSTORM', 'world-seed': 7, seed: 7, 'fid-density': 0.5 } },
  settings: { values: { 'psf-model': 0, 'bf-quality': 1 } },
  measurement: {
    values: { size: 24, frames: 6, 'exposure-ms': 50 }, record: { mode: 'live', frames: 6 },
    history: { recordFrom: 0, records: [{ n: 2, lit: true, set: { size: 24, 'psf-model': 0, 'bf-quality': 1, 'exposure-ms': 50, 'light-epi': 0, 'light-trans': 1 } },
      { n: 2, lit: true, set: { 'light-epi': 1, 'light-trans': 0 } }, { n: 2, lit: true, set: { 'light-trans': 1 } }] },
  },
});
const d = gt(lamp, { min: 0 });
const dRows = rows(d.get('frames.csv')).slice(1).map(r => +r.split(',')[0]);
const dLoc = d.has('localizations.csv') ? rows(d.get('localizations.csv')).slice(1).map(r => +r.split(',')[0]) : [];
check(dRows.join() === '0,1,2,3,4,5' && dLoc.length > 0 && dLoc.every(f => f >= 2),
  `lamp alone, fluorescence, both: frames.csv rows ${dRows.join(',')}, the beads and blinks at frames ${[...new Set(dLoc)].join(',')}`);
const bfOnly = file({
  sample: { values: { specimen: 'Nanorulers', 'world-seed': 7, seed: 7 } },
  settings: { values: { 'bf-quality': 1, modality: 1 } },
  measurement: { values: { size: 24, frames: 3, 'exposure-ms': 50 }, record: { mode: 'fresh', frames: 3 } },
});
const e = gt(bfOnly);
check(rows(e.get('frames.csv')).length === 4, `a BrightField Record: frames.csv, a row per frame (${rows(e.get('frames.csv')).length - 1})`);

// ---- the photon arrivals (engine/outputs/PhotonArrivals.h; isc_scope_gt_photons before the run and the files) ----
const photons = t => { const s = str(t), rc = M._isc_scope_gt_photons(s); M._free(s); return rc; };
check(photons('format=hdf5') < 0 && /format/.test(M.UTF8ToString(M._isc_scope_gt_error())) && photons('') === 0,
  'isc_scope_gt_photons: an unknown format refused, an empty text off');
const PH_ALL = 'on=1 subpixel=1 columns=source,id,wavelength', PH_CSV = 'on=1 format=csv sources=dyes,beads';
photons(PH_ALL);
const pa = gt(fresh, { min: 5 });
// an .npy of every column: 29-byte rows after its header
const npy = b => {
  const hl = b[8] | (b[9] << 8), head = text(b.subarray(10, 10 + hl)), v = new DataView(b.buffer, b.byteOffset + 10 + hl);
  const n = (b.length - 10 - hl) / 29, out = [];
  for (let i = 0; i < n; i++) out.push({ t: v.getFloat64(29 * i, true), x: v.getUint16(29 * i + 8, true), y: v.getUint16(29 * i + 10, true),
    source: v.getUint8(29 * i + 20), id: v.getUint32(29 * i + 21, true), nm: v.getFloat32(29 * i + 25, true) });
  return { head, rows: out };
};
{
  const P = pa.has('photons.npy') ? npy(pa.get('photons.npy')) : { head: '', rows: [] };
  const fr = rows(pa.get('frames.csv')).slice(1).map(r => r.split(',').map(Number));
  const t0f = fr[0][1], t1f = fr[fr.length - 1][1] + fr[fr.length - 1][2];
  const inside = P.rows.every((r, i) => r.t >= t0f && r.t < t1f && r.x < 32 && r.y < 32 && (!i || r.t >= P.rows[i - 1].t));
  const locIds = new Set(rows(pa.get('localizations.csv')).slice(1).map(r => +r.split(',')[3]));
  const dyeRows = P.rows.filter(r => r.source === 0);
  check(P.rows.length > 1000 && Number.isInteger(P.rows.length) && /\('t', '<f8'\)/.test(P.head) && inside,
    `photons.npy beside the tables: ${P.rows.length} photons inside the movie's frames and field, in time order`);
  check(dyeRows.length > 100 && dyeRows.some(r => locIds.has(r.id)) && dyeRows.every(r => r.id !== 0) && /single photon arrivals/.test(text(pa.get('README.txt'))),
    `its dye photons carry their dye's id, the localizations' among them (${dyeRows.length} dye photons); the README describes it`);
  const others = [...a.keys()].filter(k => k !== 'README.txt');
  check(others.every(k => pa.has(k) && pa.get(k).length === a.get(k).length && pa.get(k).every((v, i) => v === a.get(k)[i])),
    'the other files as without the photons');
}
photons(PH_CSV);
const pb = gt(hist);
{
  const lines = pb.has('photons.csv') ? rows(pb.get('photons.csv')) : [];
  const fr = rows(pb.get('frames.csv')).slice(1).map(r => r.split(',').map(Number));
  const ts = lines.slice(1).map(l => +l.split(',')[0]);
  check(lines[0] === 't_s,x_px,y_px' && ts.length > 100 && ts.every((t, i) => t >= fr[0][1] && t < fr[4][1] + fr[4][2] && (!i || t >= ts[i - 1])),
    `a Record after a light history, its runs one after another: photons.csv, ${ts.length} photons in its 5 frames`);
}
{
  // a kept run serves the files without the photons, in another format, not other photons
  photons(PH_ALL);
  const s = str(fresh), rc = M._isc_scope_gt_run(s, 5, 1);
  M._free(s);
  const files = (keep) => { const n = M._isc_scope_gt_files(5, 10, 10, 1, keep); if (n < 0) return null; const p = M._isc_scope_gt_data(), o = unpack(M.HEAPU8.slice(p, p + n)); M._isc_scope_gt_free(); return o; };
  photons('');
  const none = files(1);
  photons(PH_ALL + ' format=npz');
  const z = files(1);
  photons('on=1 sources=dyes');
  const other = files(1);
  const err = M.UTF8ToString(M._isc_scope_gt_error());
  photons(PH_ALL);
  const again = files(0);
  check(rc === 0 && none && ![...none.keys()].some(k => k.startsWith('photons')) && z && z.has('photons.npz') && z.get('photons.npz')[0] === 0x50 &&
    other === null && /photon list/.test(err) && again && again.get('photons.npy').length === pa.get('photons.npy').length &&
    again.get('photons.npy').every((v, i) => v === pa.get('photons.npy')[i]),
    'a kept run: the files without the photons, as .npz, the same .npy again; other photons refused');
}
{
  // the viewer's way: the list comes in parts under one name
  const got = [];
  M.onGtFile = (name, bytes) => got.push([name, bytes.length]);
  photons(PH_ALL);
  const s = str(fresh), n = M._isc_scope_gt(s, 5, 10, 10, 1);
  M._free(s);
  M.onGtFile = null;
  const parts = got.filter(g => g[0] === 'photons.npy');
  check(n > 0 && parts.length >= 1 && parts.reduce((t, g) => t + g[1], 0) === pa.get('photons.npy').length,
    `Module.onGtFile: photons.npy in ${parts.length} part(s), the same bytes in all`);
}
{
  // counted per 1 ms bin and pixel: photon_bins.tif, an image stack (deflated classic TIFF, an IFD per bin) instead of the
  // list; its counts sum to the list's photons
  photons(PH_ALL + ' bin-ms=1');
  const pc = gt(fresh, { min: 5 });
  const b = pc.get('photon_bins.tif');
  let sum = 0, nPages = 0, bits = 0, desc = '';
  if (b) {
    const dv = new DataView(b.buffer, b.byteOffset, b.length);
    let ifd = dv.getUint32(4, true), w = 0, h = 0, bps = 0;
    const planes = [];
    while (ifd) {
      const n = dv.getUint16(ifd, true);
      let off = 0, cnt = 0, d = 0;
      for (let i = 0; i < n; i++) {
        const e = ifd + 2 + 12 * i, tag = dv.getUint16(e, true), v = dv.getUint32(e + 8, true);
        if (tag === 256) w = v & 0xFFFF | (dv.getUint16(e + 2, true) === 4 ? v & 0xFFFF0000 : 0);
        if (tag === 257) h = v & 0xFFFF | (dv.getUint16(e + 2, true) === 4 ? v & 0xFFFF0000 : 0);
        if (tag === 258) bps = v & 0xFFFF;
        if (tag === 273) off = v;
        if (tag === 279) cnt = v;
        if (tag === 270) d = v;
      }
      if (d && !desc) { let e = d; while (b[e]) e++; desc = Buffer.from(b.subarray(d, e)).toString(); }
      planes.push(zlib.inflateSync(b.subarray(off, off + cnt)));
      ifd = dv.getUint32(ifd + 2 + 12 * n, true);
    }
    nPages = planes.length;
    bits = bps;
    for (const p of planes) {
      if (p.length !== w * h * (bps / 8)) { sum = -1; break; }
      for (let i = 0; i < p.length; i += bps / 8) sum += bps === 8 ? p[i] : p[i] | (p[i + 1] << 8);
    }
  }
  const listN = npy(pa.get('photons.npy')).rows.length;
  check(!!b && !pc.has('photons.npy') && nPages > 100 && bits === 8 && sum === listN && /\ninsiliscope\.bin-ms=1\n/.test(desc) && /\nfinterval=0\.001\n/.test(desc),
    `bin-ms=1: photon_bins.tif, ${nPages} images (${bits}-bit) counting ${sum} photons (the list's ${listN}), the bin size in the description`);
  // the limit is on cells when binned: max=50000 is under the list's photons (86476) and over the 18183 cells
  photons(PH_ALL + ' bin-ms=1 max=50000');
  const pd = gt(fresh, { min: 5 });
  photons(PH_ALL + ' max=50000');
  const pl = gt(fresh, { min: 5 });
  photons(PH_ALL + ' bin-ms=1 max=1000');
  const pr = gt(fresh, { min: 5 });
  check(pd.has('photon_bins.tif') && !pl.has('photons.npy') && /NOT WRITTEN/.test(text(pl.get('README.txt'))) &&
    !pr.has('photon_bins.tif') && /more than 1000 cells/.test(text(pr.get('README.txt'))),
    'max counts cells when binned: 50000 writes the stack (the list is refused), 1000 refuses it, the README says cells');
}
photons('');

// ---- the cli writes the same files ----
const cli = process.env.ISC_CLI || path.join(ROOT, 'build/msvc/cli/Release/insiliscope_cli.exe');
if (!fs.existsSync(cli)) console.log(`skip  the cli's --gt-out (no ${cli})`);
else {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'isc-gt-'));
  for (const [name, t, files] of [['fresh', fresh, a], ['history', hist, b], ['widefield', wf, null], ['lamp', lamp, d], ['brightfield', bfOnly, e],
    ['photons', fresh, pa], ['photons-history', hist, pb]]) {
    const d = path.join(dir, name);
    fs.mkdirSync(d);
    fs.writeFileSync(path.join(d, 'f.isc.json'), t);
    const vol = name === 'widefield' ? ['--gt-volume', '100,50'] : name === 'lamp' ? ['--gt-min', '0'] : name === 'fresh' ? ['--gt-min', '5']
      : name === 'photons' ? ['--gt-min', '5', '--gt-photons', PH_ALL.replace('on=1 ', '')]
      : name === 'photons-history' ? ['--gt-photons', PH_CSV.replace('on=1 ', '')] : [];
    execFileSync(cli, ['--settings', path.join(d, 'f.isc.json'), '--out', path.join(d, 'm.tif'), '--gt-out', d, ...vol], { stdio: 'pipe' });
    const want = files || c;
    const same = [...want].every(([n, bytes]) => {
      const got = fs.readFileSync(path.join(d, n));
      return got.length === bytes.length && got.every((v, i) => v === bytes[i]);
    });
    check(same, `${name}: insiliscope_cli --settings --gt-out writes the module's ${want.size} files, byte for byte`);
  }
  fs.rmSync(dir, { recursive: true, force: true });
}

console.log(`gt unit: ${fail ? fail + ' FAILED' : 'all ok'}, ${((performance.now() - t0) / 1000).toFixed(2)} s`);
process.exit(fail ? 1 : 0);
