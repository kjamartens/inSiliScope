#!/usr/bin/env node
// SPDX-License-Identifier: BSD-3-Clause
// The world view's drawing cost (2026-11-29), not a pass / fail check: N frames drawn one after another while the
// view pans, each forced through to the canvases (a 1 px read of the side view's 2D canvas and of the WebGL canvas:
// the browser rasterizes a 2D canvas's paths after the script returns, so script time alone hides it), in ms per
// frame: everything on, the side (x-z) view off, and each of the side view's layers off; then zoomed in on a cell.
//   node tests/web/viewer_draw_bench.mjs [--frames=40] [--w=1600 --h=900] [--channel=chrome]
import { runViewer } from './browser.mjs';

const arg = (k, d) => { const a = process.argv.find(x => x.startsWith('--' + k + '=')); return a ? a.split('=')[1] : d; };
const N = +arg('frames', 40), W = +arg('w', 1600), H = +arg('h', 900);

await runViewer('viewer draw bench', {
  watchdogSec: 280, viewport: { width: W, height: H }, query: '?live=0&defaults=now',
}, async ({ page }) => {
  await page.waitForFunction(() => window.liveState && genWorkers.ok, null, { timeout: 120000 });
  await page.waitForTimeout(2500);
  const bench = (mode = 'pan') => page.evaluate(async ({ n, mode }) => {
    // (the side view read through a 1 px canvas of its own: reading the side view's canvas itself makes the browser
    // move it off the GPU after a few frames, which the page never does)
    const probe = document.createElement('canvas'); probe.width = probe.height = 1;
    const pctx = probe.getContext('2d', { willReadFrequently: true }), cvx = document.getElementById('cvXZ');
    const xz = { getImageData: () => { pctx.drawImage(cvx, 0, 0); return pctx.getImageData(0, 0, 1, 1); } }, glc = document.getElementById('cvGl');
    const gl = glc.getContext('webgl2') || glc.getContext('webgl'), px = new Uint8Array(4);
    const flush = () => { xz.getImageData(0, 0, 1, 1); if (gl) gl.readPixels(0, 0, 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, px); };
    // pan: along x; pan-y: along y (cells cross the edge of the view's depth), moving; zoom: 1.5 % a frame, as a wheel
    // gesture's frames (the view "moving": interactingUntil, as its handlers set it); zoom-rest: the same, each
    // frame drawn as at rest
    const cx0 = view.cx, cy0 = view.cy, s0 = view.scale;
    const one = () => {
      if (mode === 'pan') view.cx += 0.03; else if (mode === 'pan-y') view.cy += 0.03; else view.scale *= 1.015;
      if (mode === 'zoom' || mode === 'pan-y') interactingUntil = performance.now() + 250;
      draw(); flush();
    };
    for (let i = 0; i < 4; i++) one();
    const ts = [], B = self.iscXzBitmapStats || {};
    B.hit = B.miss = B.direct = 0;
    for (let i = 0; i < n; i++) { const t = performance.now(); one(); ts.push(performance.now() - t); }
    view.cx = cx0; view.cy = cy0; view.scale = s0; interactingUntil = 0; draw(); flush();
    await new Promise(r => setTimeout(r, 50));
    ts.sort((a, b) => a - b);
    return { med: +ts[ts.length >> 1].toFixed(1), mean: +(ts.reduce((a, b) => a + b, 0) / ts.length).toFixed(1), max: +ts[ts.length - 1].toFixed(0),
      bm: B.hit !== undefined ? `side-view bitmaps: ${B.hit} taken, ${B.miss} made, ${B.direct} stroked` + (B.miss ? ' (' + String(B.why).slice(0, 200) + ')' : '') : '' };
  }, { n: N, mode });
  const set = (id, on) => page.evaluate(({ id, on }) => { const e = els[id]; if (e && e.checked !== on) { e.checked = on; e.dispatchEvent(new Event('input', { bubbles: true })); e.dispatchEvent(new Event('change', { bubbles: true })); } }, { id, on });
  const row = async (name, off, mode) => {
    for (const id of off) await set(id, false);
    await page.waitForTimeout(400);
    const r = await bench(mode);
    for (const id of off) await set(id, true);
    await page.waitForTimeout(200);
    console.log(`  ${name.padEnd(28)} median ${String(r.med).padStart(6)} ms  mean ${String(r.mean).padStart(6)}  max ${r.max}  ${r.bm}`);
    return r;
  };
  const pass = async title => {
    console.log(`${title} (${await page.evaluate(() => { const h = document.getElementById('hud').dataset; return `${h.onScreen} cells on screen, ${h.detailed} detailed, ${(view.scale).toFixed(1)} px/um`; })}):`);
    await row('everything on', []);
    await row('side view off', ['showXZ']);
    await row('no pores', ['showNpcs']);
    await row('no microtubules', ['showMt']);
    await row('no nucleus', ['showNucleus']);
    await row('no cell body', ['showCyto']);
    await row('everything on (again)', []);
    await row('pan along y', [], 'pan-y');
    await row('zoom, moving', [], 'zoom');
    await row('zoom, each frame at rest', [], 'zoom-rest');
  };
  await pass('default view');
  await page.evaluate(() => { view.scale *= 4; requestDraw(); });
  await page.waitForTimeout(3000);
  await pass('zoomed in 4x');
  await page.evaluate(() => { view.scale *= 4; requestDraw(); });
  await page.waitForTimeout(3000);
  await pass('zoomed in 16x');
});
