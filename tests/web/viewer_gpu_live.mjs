#!/usr/bin/env node
// SPDX-License-Identifier: BSD-3-Clause
// The viewer's live frames with the blink splat + camera noise on WebGPU (2026-11-29; LiveScope's HostNoise, the
// Records' SplatGpuHost): the default scene (DNA-PAINT) live, once with the GPU and once with ?gpu=0. With the GPU
// the frame's render path names it ("splat, GPU"), without it not; the two runs' mean frame levels agree within 2 %
// (the same sample; another count only where a Poisson draw sits on a boundary); the times are printed, not checked.
//   node tests/web/viewer_gpu_live.mjs [--channel=chrome]   (exit 77: no hardware WebGPU adapter, nothing checked)
import { runViewer } from './browser.mjs';

const FRAMES = 12;

await runViewer('viewer live GPU splat', {
  watchdogSec: 270, viewport: { width: 1200, height: 800 },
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
  const live = async () => {
    await page.waitForFunction(() => window.liveState && genWorkers.ok, null, { timeout: 120000 });
    await page.evaluate(() => document.getElementById('lv_live').click());
    await page.waitForFunction(n => liveState.frames >= n, FRAMES, { timeout: 150000 });
    return page.evaluate(async () => {
      // the next 10 frames: their times, the last one's level and paths
      const L = liveState, ms = [], f0 = L.frames;
      while (L.frames < f0 + 10) { const f = L.frames; await new Promise(r => setTimeout(r, 5)); if (L.frames !== f) ms.push(L.ms); }
      const px = L.frame;
      let sum = 0;
      if (px) for (let i = 0; i < px.length; i++) sum += px[i];
      return { ms, mean: px && px.length ? sum / px.length : 0, paths: JSON.stringify(L.paths || null), err: L.err || '' };
    });
  };
  const med = a => a.slice().sort((x, y) => x - y)[a.length >> 1];
  const g = await live();
  check(!g.err && g.ms.length >= 5, `live with the GPU runs (${g.ms.length} frames timed${g.err ? ', ' + g.err : ''})`);
  check(/splat, GPU/.test(g.paths), `with the GPU the blinks are splatted there (${g.paths})`);
  await page.goto(`http://localhost:${port}/index.html?live=0&gpu=0&defaults=2026-10`);
  const c = await live();
  check(!c.err && /\(splat\)/.test(c.paths) && !/GPU/.test(c.paths), `with ?gpu=0 on the CPU (${c.paths})`);
  check(g.mean > 0 && Math.abs(g.mean - c.mean) <= 0.02 * c.mean, `the frames' mean level: GPU ${g.mean.toFixed(2)}, CPU ${c.mean.toFixed(2)} ADU`);
  console.log(`info  ms per live frame (median of ${g.ms.length} / ${c.ms.length}): GPU ${med(g.ms).toFixed(1)}, CPU ${med(c.ms).toFixed(1)}; adapter ${adapter}`);
});
