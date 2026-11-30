#!/usr/bin/env node
// SPDX-License-Identifier: BSD-3-Clause
// The viewer's live frames on WebGPU (2026-11-29), each case on a fresh page with the GPU and with ?gpu=0:
// - the blink splat + camera noise (LiveScope's HostNoise on the Records' SplatGpuHost; with ?gpu=live -- by default
//   live frames are the CPU's, bit for bit): the default
//   scene (DNA-PAINT) live; with the GPU the frame's render path names it ("splat, GPU"), without it not; the mean
//   frame levels agree within 2 %;
// - the mean-field scenes' convolutions (the module's WidefieldGpuHost, isc_gpu_wf_live; opt-in with ?wfgpu=live:
//   on an integrated GPU it was slower than the threaded CPU): WideField labels, three focus steps of 0.2 um, the
//   module says its host passed the self-check, and the frames' mean level after the steps agrees within 1 %.
// The times are printed, not checked.
//   node tests/web/viewer_gpu_live.mjs [--channel=chrome]   (exit 77: no hardware WebGPU adapter, nothing checked)
import { runViewer } from './browser.mjs';

const FRAMES = 12;

await runViewer('viewer live GPU', {
  watchdogSec: 280, viewport: { width: 1200, height: 800 },
  args: ['--enable-unsafe-webgpu', '--disable-dawn-features=use_dxc', ...(process.platform === 'linux' ? ['--enable-features=Vulkan'] : [])],
}, async ({ page, check, port }) => {
  const adapter = await page.evaluate(async () => {
    const a = navigator.gpu && await navigator.gpu.requestAdapter({ powerPreference: 'high-performance' }).catch(() => null);
    if (!a) return null;
    const fb = a.isFallbackAdapter || (a.info && a.info.isFallbackAdapter);
    const d = fb ? null : await a.requestDevice().catch(() => null);
    if (d) d.destroy();
    return d ? `${a.info.vendor} ${a.info.architecture} ${a.info.description}`.trim() : null;
  });
  if (!adapter) { console.log('SKIP  no hardware WebGPU adapter in this browser: nothing checked'); return 'skip'; }
  const logs = [];
  page.on('console', m => logs.push(m.text()));
  // a fresh page (the default scene: no stored settings)
  const open = async query => {
    await page.evaluate(() => { try { localStorage.clear(); } catch (e) { /* none */ } });
    await page.goto(`http://localhost:${port}/index.html?live=0&defaults=2026-10${query}`);
    await page.waitForFunction(() => window.liveState && genWorkers.ok, null, { timeout: 120000 });
  };
  const level = () => page.evaluate(() => { const px = liveState.frame; let s = 0; if (px) for (let i = 0; i < px.length; i++) s += px[i]; return px && px.length ? s / px.length : 0; });
  const med = a => a.slice().sort((x, y) => x - y)[a.length >> 1];
  // the default scene live: the next 10 frames' times, the last one's level and paths
  const live = async query => {
    await open(query);
    await page.evaluate(() => document.getElementById('lv_live').click());
    await page.waitForFunction(n => liveState.frames >= n, FRAMES, { timeout: 150000 });
    // (live starts on the CPU and moves to the GPU once its pipelines are compiled: wait for it)
    if (/gpu=live/.test(query)) await page.waitForFunction(() => /GPU/.test(JSON.stringify(liveState.paths || '')), null, { timeout: 60000 }).catch(() => {});
    const r = await page.evaluate(async () => {
      const L = liveState, ms = [], f0 = L.frames;
      while (L.frames < f0 + 10) { const f = L.frames; await new Promise(r => setTimeout(r, 5)); if (L.frames !== f) ms.push(L.ms); }
      return { ms, paths: JSON.stringify(L.paths || null), err: L.err || '' };
    });
    r.mean = await level();
    return r;
  };
  // WideField labels from the start (1 ms: below saturation), live, then three focus steps: each step's first three
  // frames' times (the frame at the new focus, the one that makes the bleach basis, a steady one)
  const wide = async query => {
    await open(query);
    await page.evaluate(() => {
      for (const [id, v] of [['mv_mt-mode', '3'], ['mv_npc-mode', '3'], ['mv_exposure-ms', '1']]) {
        const e = document.getElementById(id);
        if (e) { e.value = v; e.dispatchEvent(new Event(e.tagName === 'SELECT' ? 'change' : 'input', { bubbles: true })); }
      }
      document.getElementById('lv_live').click();
    });
    await page.waitForFunction(() => liveState.frames >= 8, null, { timeout: 150000 });
    if (/wfgpu=live/.test(query)) await page.waitForFunction(() => liveState.wfGpu === 2, null, { timeout: 60000 }).catch(() => {});
    // a fresh sample from here on in both runs (the wait above lit the sample for a time of its own)
    await page.evaluate(async () => { const f = liveState.frames; document.getElementById('lv_fresh').click(); while (liveState.frames < f + 8) await new Promise(r => setTimeout(r, 20)); });
    const r = await page.evaluate(async () => {
      const L = liveState, z = document.getElementById('mv_z'), z0 = +z.value, ms = [];
      for (let k = 1; k <= 3; k++) {
        z.value = (z0 + 0.2 * k).toFixed(2);
        z.dispatchEvent(new Event('input', { bubbles: true })); z.dispatchEvent(new Event('change', { bubbles: true }));
        const want = ' z=' + (+z.value) + ' ';
        let seen = 0, f = L.frames, sum = 0;
        const t0 = performance.now();
        while (seen < 3 && performance.now() - t0 < 30000) {
          await new Promise(r => setTimeout(r, 4));
          if (L.frames !== f) { f = L.frames; if ((' ' + L.spec + ' ').includes(want)) { seen++; sum += L.ms; } }
        }
        ms.push(sum);
      }
      return { ms, frames: L.frames, wfGpu: L.wfGpu, paths: JSON.stringify(L.paths || null), err: L.err || '' };
    });
    r.mean = await level();
    return r;
  };

  const g = await live('&gpu=live'), c = await live('&gpu=0'), d = await live('');
  check(!d.err && /\(splat\)/.test(d.paths) && !/GPU/.test(d.paths), `by default a threaded page's live is on the CPU (${d.paths})`);
  const st = await live('&threads=0&gpu=live'), sd = await page.evaluate(() => gpuFlags().liveGpu);
  check(!st.err && sd === true && /splat, GPU/.test(st.paths), `a single-thread page asks for the GPU by default (gpuFlags().liveGpu ${sd}) and splats there (${st.paths})`);
  check(!g.err && !c.err && g.ms.length >= 5 && c.ms.length >= 5, `DNA-PAINT live runs with and without the GPU${g.err || c.err ? ': ' + g.err + ' ' + c.err : ''}`);
  check(/splat, GPU/.test(g.paths), `with the GPU the blinks are splatted there (${g.paths})`);
  check(/\(splat\)/.test(c.paths) && !/GPU/.test(c.paths), `with ?gpu=0 on the CPU (${c.paths})`);
  check(g.mean > 0 && Math.abs(g.mean - c.mean) <= 0.02 * c.mean, `the frames' mean level: GPU ${g.mean.toFixed(2)}, CPU ${c.mean.toFixed(2)} ADU`);
  console.log(`info  DNA-PAINT, ms per live frame (median of ${g.ms.length} / ${c.ms.length}): GPU ${med(g.ms).toFixed(1)}, CPU ${med(c.ms).toFixed(1)}`);

  logs.length = 0;
  const gw = await wide('&gpu=live&wfgpu=live'), failed = logs.filter(t => /live mean-field scenes on the CPU/.test(t));
  const cw = await wide('&gpu=0');
  check(!gw.err && !cw.err && /mean-field/.test(gw.paths) && /mean-field/.test(cw.paths) && cw.mean < 60000,
    `WideField live runs with ?wfgpu=live and with ?gpu=0, the dyes mean-field (${gw.paths})`);
  check(gw.wfGpu === 2 && !cw.wfGpu && !failed.length, `the module's WideField GPU host passed its self-check and is in use (state ${gw.wfGpu}; ?gpu=0: ${cw.wfGpu})${failed.length ? ': ' + failed[0] : ''}`);
  check(gw.mean > 0 && Math.abs(gw.mean - cw.mean) <= 0.01 * cw.mean, `WideField after three focus steps: the frames' mean level GPU ${gw.mean.toFixed(1)}, CPU ${cw.mean.toFixed(1)} ADU`);
  console.log(`info  WideField, ms for the three frames after each focus step: GPU ${gw.ms.map(v => v.toFixed(0)).join(' ')}; CPU ${cw.ms.map(v => v.toFixed(0)).join(' ')}`);
  console.log(`adapter: ${adapter}`);
});
