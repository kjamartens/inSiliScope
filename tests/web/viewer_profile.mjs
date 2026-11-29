// Where the live view's time goes in a real browser (2026-11-29): per browser (Chromium, Firefox), with the threaded
// module (the page cross-origin isolated by this server's headers) and the single-thread one (?threads=0), per
// imaging mode: the first frame after Live, steady frames, a focus scrub (the focus wheel's up button) and stage
// steps -- the worker's ms per frame (liveState.ms) and the performance box's rows. Not a check: a measurement.
//
//   node tests/web/viewer_profile.mjs [--browsers=chromium,firefox] [--modes=paint,wf,sim,cslm,bf] [--threads=1,0]
//                                     [--out=file.json] [--secs=12]
// ~1 min per browser x threads x mode at the default; prints a table, writes the JSON.
import http from 'node:http';
import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..');
const require = createRequire(path.join(ROOT, 'web/tools/package.json'));
const arg = (k, d) => { const a = process.argv.find(s => s.startsWith('--' + k + '=')); return a ? a.split('=')[1] : d; };
const MODES = { paint: 'ATTO655 DNA-PAINT', wf: 'mEGFP WideField', sim: 'SIM', cslm: 'CSLM', bf: 'BrightField', dstorm: 'AF647 dSTORM' };
const browsers = arg('browsers', 'chromium,firefox').split(','), modes = arg('modes', 'paint,wf,sim,cslm,bf').split(',');
const threads = arg('threads', '1,0').split(','), secs = +arg('secs', 12), outFile = arg('out', '');

const pw = require('playwright');
const server = http.createServer((req, res) => {
  const f = path.join(ROOT, 'web', decodeURIComponent(req.url.split('?')[0]).replace(/^\/+/, '') || 'index.html');
  if (!f.startsWith(path.join(ROOT, 'web')) || !fs.existsSync(f) || fs.statSync(f).isDirectory()) { res.statusCode = 404; res.end(); return; }
  res.setHeader('content-type', f.endsWith('.js') || f.endsWith('.mjs') ? 'text/javascript' : f.endsWith('.css') ? 'text/css'
    : f.endsWith('.json') ? 'application/json' : f.endsWith('.png') ? 'image/png' : 'text/html');
  // (cross-origin isolated: SharedArrayBuffer, so the threaded module loads without the service worker's reload)
  res.setHeader('Cross-Origin-Opener-Policy', 'same-origin');
  res.setHeader('Cross-Origin-Embedder-Policy', 'require-corp');
  res.setHeader('Cross-Origin-Resource-Policy', 'same-origin');
  res.end(fs.readFileSync(f));
}).listen(0);
const port = server.address().port;
const med = a => { const s = [...a].sort((x, y) => x - y); return s.length ? s[Math.floor(s.length / 2)] : NaN; };
const results = [];

async function one(bname, thr, mode) {
  const browser = await pw[bname].launch(bname === 'chromium' ? { args: ['--enable-gpu', '--ignore-gpu-blocklist'] } : {});
  const row = { browser: bname, threads: thr, mode };
  try {
    const page = await browser.newPage({ viewport: { width: 1400, height: 900 } });
    const errors = [];
    page.on('pageerror', e => errors.push(e.message));
    await page.goto(`http://localhost:${port}/index.html?live=0${thr === '0' ? '&threads=0' : ''}`);
    await page.waitForFunction(() => window.liveState && typeof genWorkers !== 'undefined' && genWorkers.ok, null, { timeout: 180000 });
    row.isolated = await page.evaluate(() => !!self.crossOriginIsolated);
    row.mt = await page.evaluate(() => !!(self.iscCoi && self.iscCoi.threads));
    row.cores = await page.evaluate(() => navigator.hardwareConcurrency);
    await page.evaluate(name => {
      document.querySelector('#levelSeg button[data-level=expert]').click();
      const sel = [...document.querySelectorAll('select')].find(s => s.dataset.pick === 'mode');
      if (sel && sel.value !== name) { sel.value = name; sel.dispatchEvent(new Event('change', { bubbles: true })); }
      // n frames' ms as they come (at most ms milliseconds), act(k) after each one
      window.__frames = async (n, ms, act) => {
        const out = [], t0 = performance.now();
        let f = liveState.frames;
        while (out.length < n && performance.now() - t0 < ms) {
          await new Promise(r => setTimeout(r, 4));
          if (liveState.frames > f) { f = liveState.frames; out.push(liveState.ms); if (act) act(out.length); }
        }
        return out;
      };
      window.__perf = () => {
        const s = [...document.querySelectorAll('#lv_perfOut span')].map(e => e.textContent);
        const o = {};
        for (let i = 0; i + 1 < s.length; i += 2) o[s[i]] = s[i + 1];
        return o;
      };
    }, MODES[mode]);
    await page.waitForTimeout(500);
    const t0 = Date.now();
    await page.evaluate(() => document.getElementById('lv_live').click());
    await page.waitForFunction(() => liveState.frames >= 1 || liveState.err, null, { timeout: 240000 });
    row.firstFrameSec = (Date.now() - t0) / 1000;
    row.err = await page.evaluate(() => liveState.err || '');
    const ms = secs * 1000;
    // steady frames (the first ones still settle: the second half counts)
    const steady = await page.evaluate(([n, t]) => __frames(n, t), [60, ms]);
    row.steady = med(steady.slice(Math.floor(steady.length / 2)));
    row.steadyN = steady.length;
    row.fps = await page.evaluate(() => liveState.fps);
    row.perfSteady = await page.evaluate(() => __perf());
    // a focus scrub: one step up after every frame, 8 up then 8 down
    const focus = await page.evaluate(([n, t]) => __frames(n, t, k => {
      document.querySelector(`#mFocus button[data-dir="${k <= 8 ? 1 : -1}"]`).click();
    }), [16, ms]);
    row.focus = med(focus.slice(1));
    row.focusMax = focus.length > 1 ? Math.max(...focus.slice(1)) : NaN;
    row.focusN = focus.length;
    row.perfFocus = await page.evaluate(() => __perf());
    // stage steps: 0.5 um in x after every other frame
    const move = await page.evaluate(([n, t]) => __frames(n, t, k => {
      if (k % 2 === 0) { view.cx += 0.5; requestDraw(); }
    }), [16, ms]);
    row.move = med(move.slice(1));
    row.moveMax = move.length > 1 ? Math.max(...move.slice(1)) : NaN;
    row.moveN = move.length;
    row.perfMove = await page.evaluate(() => __perf());
    row.size = await page.evaluate(() => `${liveState.w}x${liveState.h}`);
    if (errors.length) row.pageErrors = errors.slice(0, 3);
  } catch (e) {
    row.fail = e.message.split('\n')[0];
  } finally {
    await browser.close().catch(() => {});
  }
  results.push(row);
  const f = v => Number.isFinite(v) ? v.toFixed(0).padStart(6) : '     -';
  console.log(`${bname.padEnd(9)} ${row.mt ? 'threads' : 'single '} ${mode.padEnd(6)} first ${Number.isFinite(row.firstFrameSec) ? row.firstFrameSec.toFixed(1).padStart(5) : '    -'} s  steady ${f(row.steady)} ms (${row.steadyN || 0})  focus ${f(row.focus)} ms max ${f(row.focusMax)} (${row.focusN || 0})  move ${f(row.move)} ms max ${f(row.moveMax)} (${row.moveN || 0})${row.fail ? '  FAIL ' + row.fail : ''}${row.err ? '  ERR ' + row.err : ''}`);
}

for (const b of browsers)
  for (const t of threads)
    for (const m of modes)
      await one(b, t, m);
server.close();
if (outFile) fs.writeFileSync(outFile, JSON.stringify(results, null, 1));
process.exit(0);
