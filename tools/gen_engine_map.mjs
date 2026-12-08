// gen_engine_map -- the map of the C++ code (which folder holds what, which folder uses which), generated from the
// tree itself, and the check that the folders depend on each other only in the allowed order.
//
//   node tools/gen_engine_map.mjs            writes docs/code-map.md (and engine/README.md once engine/ exists)
//   node tools/gen_engine_map.mjs --check    fails when a written map differs from what the tree gives, or when an
//                                            #include goes against the allowed order (CI runs this)
//
// Nothing here is hand-maintained but the list of units and their order below. A unit is a folder (or a few) that
// builds as one library. Per file the map shows its purpose: the first sentence of the file's leading comment.
// Line counts and include counts are left out on purpose: the map then changes only when a file is added, moved or
// renamed, a purpose line is edited, or a unit starts or stops using another one.
//
// It also compares the three hand-written build lists (CMake, the MSBuild project, its filters) with the tree and
// prints what differs (reported only until the lists are rewritten: docs/dev/ENGINE_LIBRARIES.md, phase 2).
//
// LICENSE: BSD-3-Clause (see LICENSE at the repository root)
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const CHECK = process.argv.includes('--check');
const SOURCE = /\.(cpp|h|inl|inc|wgsl|java)$/;
const SKIP_DIRS = new Set(['out', 'build', 'config', 'x64']);

// ---- the units ------------------------------------------------------------------------------------------------
// `uses`: the units this one may include from. The libraries under engine/ are found by their folder; ENGINE_ORDER
// gives their place in the chain (a library may use every library before it; `beside` adds the exceptions).
const ENGINE_ORDER = ['base', 'catalog', 'motion', 'lightfield', 'structure', 'photophysics', 'world_abi', 'photons',
  'fieldprop', 'imaging', 'detector', 'gpu', 'outputs', 'scope'];
const ENGINE_TITLE = {
  base: 'Base', catalog: 'Catalog (shared data)', motion: 'Sample motion', lightfield: '1 Light field',
  structure: '2 Structure', photophysics: '3 Photophysics', world_abi: 'World C ABI', photons: '4a Photon generation',
  fieldprop: '4b Field propagation', imaging: '5 Image formation', detector: '6 Detector', gpu: 'GPU backend',
  outputs: 'Side outputs', scope: 'Orchestrator',
};
// Not a plain chain: the two starts of the pipeline do not use each other, and the GPU backend sits beside the
// libraries it implements.
const ENGINE_NOT = { structure: ['lightfield'], fieldprop: ['photons'], motion: ['catalog'], detector: [] };

const LEGACY = [
  { id: 'core', title: 'core/ (world model)', dirs: ['core/src', 'core/include'], uses: [] },
  { id: 'simulation', title: 'Simulation/ (render engine)', dirs: ['adapter/inSiliScope/Simulation'], uses: ['core', 'engine'] },
  { id: 'adapter', title: 'adapter (Micro-Manager devices)', dirs: ['adapter/inSiliScope'], flat: ['Devices', 'Registry'],
    uses: ['core', 'simulation', 'engine'] },
  { id: 'cli', title: 'cli/ (program, module entry points, checks)', dirs: ['cli'], uses: ['core', 'simulation', 'engine'] },
];

function walk(dir, recurse) {
  const abs = path.join(ROOT, dir);
  if (!fs.existsSync(abs)) return [];
  const out = [];
  for (const e of fs.readdirSync(abs, { withFileTypes: true })) {
    const rel = `${dir}/${e.name}`;
    if (e.isDirectory()) {
      if (recurse(e.name) && !SKIP_DIRS.has(e.name)) out.push(...walk(rel, () => true));
    } else if (SOURCE.test(e.name)) out.push(rel);
  }
  return out;
}

function units() {
  const list = [];
  const engineDir = path.join(ROOT, 'engine');
  const found = fs.existsSync(engineDir)
    ? fs.readdirSync(engineDir, { withFileTypes: true }).filter((e) => e.isDirectory()).map((e) => e.name) : [];
  for (const name of found) {
    if (!ENGINE_ORDER.includes(name)) fail(`engine/${name}: not a library this script knows (add it to ENGINE_ORDER)`);
  }
  for (const name of ENGINE_ORDER.filter((n) => found.includes(n))) {
    const before = ENGINE_ORDER.slice(0, ENGINE_ORDER.indexOf(name)).filter((b) => !(ENGINE_NOT[name] || []).includes(b));
    list.push({ id: name, title: ENGINE_TITLE[name], engine: true, files: walk(`engine/${name}`, () => true),
      uses: name === 'gpu' ? [...before, 'detector'] : before });
  }
  for (const u of LEGACY) {
    const files = u.dirs.flatMap((d) => walk(d, (sub) => (u.flat ? u.flat.includes(sub) : true)));
    const uses = u.uses.flatMap((x) => (x === 'engine' ? ENGINE_ORDER : [x]));
    if (files.length) list.push({ ...u, uses, files });
  }
  // A file belongs to the first unit that lists it (Simulation/ is inside the adapter's folder).
  const seen = new Set();
  for (const u of list) { u.files = u.files.filter((f) => !seen.has(f) && seen.add(f)).sort(); }
  return list.filter((u) => u.files.length);
}

const problems = [];
function fail(msg) { problems.push(msg); }

// ---- purposes -------------------------------------------------------------------------------------------------
function firstSentence(text) {
  const t = text.replace(/\s+/g, ' ').replace(/ ?\(\d{4}-\d{2}-\d{2}\)/g, '').replace(/\(\d{4}-\d{2}-\d{2}[,;] /g, '(').trim();
  const m = t.match(/^(.*?[^.]\.)(\s|$)/);
  let s = (m && m[1].length >= 20 ? m[1] : t).replace(/[.:;]$/, '').trim();
  if (s.length > 170) s = `${s.slice(0, 167).replace(/\s+\S*$/, '')}...`;
  return s;
}

function purposeOf(file) {
  const lines = fs.readFileSync(path.join(ROOT, file), 'utf8').split(/\r?\n/).slice(0, 60);
  const comment = [];
  for (const raw of lines) {
    const l = raw.trim();
    if (l.startsWith('//') || l.startsWith('*') || l.startsWith('/*')) comment.push(l.replace(/^(\/\/+|\/\*+|\*+\/?)\s?/, ''));
    else if (l === '' && !comment.length) continue;
    else break;
  }
  const at = comment.findIndex((c) => /^DESCRIPTION:/.test(c));
  if (at >= 0) {
    const body = [comment[at].replace(/^DESCRIPTION:\s*/, '')];
    for (let i = at + 1; i < comment.length && comment[i].trim() !== '' && !/^[A-Z ]+:\s/.test(comment[i]); i++) body.push(comment[i]);
    return firstSentence(body.join(' '));
  }
  const body = [];
  for (const c of comment) {
    if (/^[-=/* ]*$/.test(c)) { if (body.length) break; continue; }
    if (/^(FILE|PROJECT|SUBSYSTEM|LICENSE|AUTHOR|COPYRIGHT|SPDX-)/i.test(c)) { if (body.length) break; continue; }
    body.push(c);
  }
  if (!body.length) return '';
  return firstSentence(body.join(' ').replace(/^[\w./]+\s+--\s+/, ''));
}

// ---- includes -------------------------------------------------------------------------------------------------
function analyse(list) {
  const unitOf = new Map();
  const byBase = new Map();
  for (const u of list) for (const f of u.files) {
    unitOf.set(f, u.id);
    const b = path.posix.basename(f);
    if (!byBase.has(b)) byBase.set(b, []);
    byBase.get(b).push(f);
  }
  const edges = new Map();
  for (const u of list) for (const f of u.files) {
    if (!/\.(cpp|h|inl)$/.test(f)) continue;
    const text = fs.readFileSync(path.join(ROOT, f), 'utf8').split(/\r?\n/);
    text.forEach((line, i) => {
      const m = line.match(/^\s*#\s*include\s+"([^"]+)"/);
      if (!m) return;
      const inc = m[1];
      let target = path.posix.normalize(`${path.posix.dirname(f)}/${inc}`);
      if (!unitOf.has(target)) target = unitOf.has(`engine/${inc}`) ? `engine/${inc}` : null;
      if (!target) {
        const same = (byBase.get(path.posix.basename(inc)) || []).filter((c) => c.endsWith(`/${inc}`) || c === inc);
        target = same.find((c) => unitOf.get(c) === u.id) || (same.length === 1 ? same[0] : null);
        if (!target && same.length > 1) fail(`${f}:${i + 1}: #include "${inc}" names more than one file (${same.join(', ')})`);
      }
      if (!target) return; // a system or third-party header
      const to = unitOf.get(target);
      if (to === u.id) return;
      edges.set(`${u.id}>${to}`, true);
      if (!u.uses.includes(to)) fail(`${f}:${i + 1}: ${u.id} may not use ${to} (#include "${inc}")`);
    });
  }
  return [...edges.keys()].map((k) => k.split('>'));
}

// ---- the map --------------------------------------------------------------------------------------------------
function render(list, edges, title, linkBase) {
  const out = [];
  out.push(`# ${title}`, '');
  out.push('<!-- Generated by tools/gen_engine_map.mjs from the source tree. Do not edit: run the script. -->', '');
  out.push('Which folder holds what, and which folder uses which. An arrow A --> B means: a file of A includes a',
    'header of B. The plan this follows: `docs/dev/ENGINE_LIBRARIES.md` in the repository.', '');
  out.push('```mermaid', 'flowchart TD');
  for (const u of list) out.push(`  ${u.id}["${u.title}<br/>${u.files.length} files"]`);
  const order = new Map(list.map((u, i) => [u.id, i]));
  for (const [a, b] of edges.sort((x, y) => order.get(x[0]) - order.get(y[0]) || order.get(x[1]) - order.get(y[1]))) {
    out.push(`  ${a} --> ${b}`);
  }
  out.push('```', '');
  for (const u of list) {
    const folders = [...new Set(u.files.map((f) => path.posix.dirname(f)))];
    out.push(`## ${u.title}`, '');
    out.push(`Folder: ${folders.map((d) => `\`${d}/\``).join(', ')}. May use: ${u.uses.filter((x) => order.has(x)).map((x) => `\`${x}\``).join(', ') || 'nothing'}.`, '');
    out.push('| File | What it is |', '|---|---|');
    const stems = new Map();
    for (const f of u.files) {
      const ext = path.posix.extname(f);
      const stem = f.slice(0, -ext.length);
      if (!stems.has(stem)) stems.set(stem, []);
      stems.get(stem).push(f);
    }
    for (const [stem, files] of stems) {
      const exts = files.map((f) => path.posix.extname(f));
      const first = files.find((f) => f.endsWith('.h')) || files[0];
      let why = '';
      for (const f of [first, ...files]) { why = purposeOf(f); if (why) break; }
      if (!why) noPurpose.push(files[0]);
      const name = path.posix.relative(folders.length === 1 ? folders[0] : commonDir(folders), stem);
      out.push(`| [\`${name}\`](${linkBase}${first}) ${exts.join(' ')} | ${why.replace(/\|/g, '\\|') || '*no purpose line yet*'} |`);
    }
    out.push('');
  }
  return `${out.join('\n')}`;
}

function commonDir(dirs) {
  const parts = dirs.map((d) => d.split('/'));
  const n = Math.min(...parts.map((p) => p.length));
  let i = 0;
  while (i < n && parts.every((p) => p[i] === parts[0][i])) i++;
  return parts[0].slice(0, i).join('/');
}

// ---- the build lists ------------------------------------------------------------------------------------------
// What each list may leave out on purpose.
const LIST_EXCEPT = {
  cmake: [/BrightfieldLive\.cpp$/, /WidefieldGpuD3D11\.cpp$/, /wasm_entry\.cpp$/, /jsmath_(std|fdlibm)\.cpp$/],
  msbuild: [/wasm_entry\.cpp$/, /jsmath_std\.cpp$/],
};

function buildLists(list) {
  const notes = [];
  const read = (f) => (fs.existsSync(path.join(ROOT, f)) ? fs.readFileSync(path.join(ROOT, f), 'utf8') : '');
  const tree = list.filter((u) => u.id !== 'cli' && u.id !== 'adapter').flatMap((u) => u.files).filter((f) => !/\.(java|wgsl)$/.test(f));
  const cmake = new Set();
  for (const m of read('cli/CMakeLists.txt').matchAll(/\$\{ISC_SIM\}\/([\w./]+\.cpp)/g)) cmake.add(`adapter/inSiliScope/Simulation/${m[1]}`);
  for (const m of read('core/CMakeLists.txt').matchAll(/\bsrc\/([\w./]+\.cpp)/g)) cmake.add(`core/src/${m[1]}`);
  for (const dir of fs.existsSync(path.join(ROOT, 'engine')) ? fs.readdirSync(path.join(ROOT, 'engine')) : []) {
    for (const m of read(`engine/${dir}/CMakeLists.txt`).matchAll(/^\s*([\w./]+\.cpp)\s*$/gm)) cmake.add(`engine/${dir}/${m[1]}`);
  }
  const items = (file) => {
    const set = new Set();
    for (const m of read(file).matchAll(/<Cl(?:Compile|Include) Include="([^"]+)"/g)) {
      set.add(path.posix.normalize(`adapter/inSiliScope/${m[1].replace(/\\/g, '/')}`));
    }
    return set;
  };
  const vcx = items('adapter/inSiliScope/inSiliScope.vcxproj');
  const filters = items('adapter/inSiliScope/inSiliScope.vcxproj.filters');
  const missing = (set, files, except) => files.filter((f) => !set.has(f) && !except.some((r) => r.test(f)));
  const cpp = tree.filter((f) => f.endsWith('.cpp'));
  const a = missing(cmake, cpp, LIST_EXCEPT.cmake);
  const b = missing(vcx, tree, LIST_EXCEPT.msbuild);
  const c = [...vcx].filter((f) => !filters.has(f) && (tree.includes(f)));
  if (a.length) notes.push(`not in a CMake source list: ${a.join(', ')}`);
  if (b.length) notes.push(`not in inSiliScope.vcxproj: ${b.join(', ')}`);
  if (c.length) notes.push(`in the vcxproj but not in its filters: ${c.join(', ')}`);
  return notes;
}

// ---- run ------------------------------------------------------------------------------------------------------
const noPurpose = [];
const list = units();
const edges = analyse(list);
const outputs = [['docs/code-map.md', render(list, edges, 'Code map', 'https://github.com/kjamartens/inSiliScope/blob/main/')]];
if (list.some((u) => u.engine)) {
  noPurpose.length = 0;
  outputs.push(['engine/README.md', render(list, edges, 'The engine libraries', '../')]);
}

let stale = 0;
for (const [file, text] of outputs) {
  const abs = path.join(ROOT, file);
  const have = fs.existsSync(abs) ? fs.readFileSync(abs, 'utf8').replace(/\r\n/g, '\n') : null;
  if (have === `${text}\n`) continue;
  if (CHECK) { stale++; console.error(`${file} is out of date: run node tools/gen_engine_map.mjs`); }
  else { fs.writeFileSync(abs, `${text}\n`); console.log(`wrote ${file}`); }
}
for (const n of buildLists(list)) console.log(`build lists (reported only): ${n}`);
if (noPurpose.length) console.log(`no purpose line (${noPurpose.length}): ${noPurpose.join(', ')}`);
for (const p of problems) console.error(`error: ${p}`);
console.log(`${list.length} units, ${list.reduce((n, u) => n + u.files.length, 0)} files, ${edges.length} dependencies`
  + `${problems.length ? `, ${problems.length} errors` : ''}`);
process.exit(problems.length || stale ? 1 : 0);
