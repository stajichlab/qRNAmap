#!/usr/bin/env node
/**
 * Timing of the page's two differential-expression methods in headless Playwright browsers (phase 6 of
 * docs/superpowers/specs/2026-11-27-deseq2-rust-design.md): the DESeq2 method (the Rust port in qrnamap-wasm, run in
 * site/analyze/de-worker.js as the page runs it) and the quick screen (site/analyze/de-stats.js, on the main thread).
 * A browser measurement, so it runs on a laptop; it serves the built site (scripts/build-site.sh) locally.
 *
 * Data: simulated negative binomial counts (seeded), two groups of m/2 samples, gene means log-uniform from 1 to 5,000,
 * dispersion 0.05 + 1/mean, 10% of genes with a fold change of 2 (up or down), size factors from 0.7 to 1.4. With 24
 * or 48 samples each group has 12 or 24, so DESeq2's outlier replacement path is in play, as on real sheets that size.
 *
 * Usage (from the repository root):
 *   node validation/browser-page/measure/deseq_timing.mjs --engines chromium,firefox,webkit [--genes 6000,12000]
 *        [--samples 6,24,48] [--reps 2] [--dist dist-site] [--out validation/browser-page/measure/results/deseq_timing.tsv]
 * Output TSV: engine, genes, samples, method, rep, ms (the method's own time: the worker's fit, or the screen call),
 * wall_ms (from the page's request to rows in hand, with the worker message and JSON), called (padj < 0.05), outcome.
 */
import { readFileSync, existsSync, statSync, mkdirSync, writeFileSync } from 'node:fs';
import { createServer } from 'node:http';
import { resolve, join, extname, dirname } from 'node:path';
import { chromium, firefox, webkit } from '../tests/node_modules/playwright/index.mjs';

const args = Object.fromEntries(
  process.argv.slice(2).reduce((acc, a, i, all) => (a.startsWith('--') ? [...acc, [a.slice(2), all[i + 1]]] : acc), []),
);
const engines = (args.engines || 'chromium').split(',');
const geneCounts = (args.genes || '6000,12000').split(',').map(Number);
const sampleCounts = (args.samples || '6,24,48').split(',').map(Number);
const reps = Number(args.reps || 2);
const root = resolve(args.dist || 'dist-site');
const out = resolve(args.out || 'validation/browser-page/measure/results/deseq_timing.tsv');
if (!existsSync(join(root, 'analyze/de-worker.js'))) throw new Error(`no built site at ${root}: run scripts/build-site.sh`);

// ------------------------------------------------------------------ simulated counts
function mulberry32(seed) {
  return () => {
    seed |= 0;
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
function normal(rand) {
  const u = Math.max(rand(), 1e-12);
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * rand());
}
/** Gamma(shape, 1) by Marsaglia and Tsang. */
function gamma(rand, shape) {
  if (shape < 1) return gamma(rand, shape + 1) * Math.pow(rand(), 1 / shape);
  const d = shape - 1 / 3;
  const c = 1 / Math.sqrt(9 * d);
  for (;;) {
    let x, v;
    do {
      x = normal(rand);
      v = 1 + c * x;
    } while (v <= 0);
    v = v * v * v;
    const u = rand();
    if (u < 1 - 0.0331 * x ** 4 || Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v;
  }
}
function poisson(rand, lambda) {
  if (lambda > 60) return Math.max(0, Math.round(lambda + Math.sqrt(lambda) * normal(rand)));
  const l = Math.exp(-lambda);
  let k = 0;
  let p = 1;
  do {
    k++;
    p *= rand();
  } while (p > l);
  return k - 1;
}
function simulate(nGenes, nSamples, seed) {
  const rand = mulberry32(seed);
  const names = Array.from({ length: nSamples }, (_, j) => `${j < nSamples / 2 ? 'ctl' : 'trt'}${j + 1}`);
  const sf = names.map(() => 0.7 + 0.7 * rand());
  const lines = [['gene', ...names].join('\t')];
  for (let i = 0; i < nGenes; i++) {
    const mean = Math.exp(Math.log(5000) * rand());
    const disp = 0.05 + 1 / mean;
    const fc = rand() < 0.1 ? (rand() < 0.5 ? 2 : 0.5) : 1;
    const row = [`g${String(i + 1).padStart(5, '0')}`];
    for (let j = 0; j < nSamples; j++) {
      const mu = mean * sf[j] * (j >= nSamples / 2 ? fc : 1);
      row.push(poisson(rand, mu * gamma(rand, 1 / disp) * disp));
    }
    lines.push(row.join('\t'));
  }
  const sheet = ['sample\tfastq1\tcondition', ...names.map((n) => `${n}\t${n}.fq.gz\t${n.slice(0, 3)}`)].join('\n') + '\n';
  const samples = names.map((n) => ({ name: n, covariates: { condition: n.slice(0, 3) } }));
  return { counts: lines.join('\n') + '\n', sheet, samples };
}

// ------------------------------------------------------------------ static server
const TYPES = { '.html': 'text/html', '.js': 'text/javascript', '.mjs': 'text/javascript', '.wasm': 'application/wasm', '.json': 'application/json' };
const server = createServer((req, res) => {
  const path = decodeURIComponent(new URL(req.url, 'http://x').pathname);
  let file = resolve(join(root, path));
  if (!file.startsWith(root)) return res.writeHead(403).end();
  if (existsSync(file) && statSync(file).isDirectory()) file = join(file, 'index.html');
  if (!existsSync(file)) return res.writeHead(404).end();
  res.writeHead(200, { 'content-type': TYPES[extname(file)] ?? 'application/octet-stream', 'cache-control': 'no-store' }).end(readFileSync(file));
});
await new Promise((r) => server.listen(0, '127.0.0.1', r));
const base = `http://127.0.0.1:${server.address().port}`;

// ------------------------------------------------------------------ runs
const rows = [['engine', 'genes', 'samples', 'method', 'rep', 'ms', 'wall_ms', 'called', 'outcome']];
for (const engine of engines) {
  const browser = await { chromium, firefox, webkit }[engine].launch();
  for (const nGenes of geneCounts) {
    for (const nSamples of sampleCounts) {
      const data = simulate(nGenes, nSamples, nGenes * 100 + nSamples);
      for (let rep = 1; rep <= reps; rep++) {
        // A fresh page per run, so one run's memory does not carry into the next.
        const page = await browser.newPage();
        await page.goto(`${base}/theme.js`); // any page of the site: the worker and modules load from the same origin
        const r = await page.evaluate(async ({ data }) => {
          const res = {};
          // DESeq2 method: the page's worker; its first message also loads the WebAssembly (not in `ms`).
          const worker = new Worker('/analyze/de-worker.js', { type: 'module' });
          const ask = (msg) => new Promise((ok) => {
            worker.onmessage = (e) => ok(e.data);
            worker.postMessage(msg);
          });
          await ask({ id: 0, counts_tsv: 'gene\tx\n', samples_tsv: '', design: '', contrast: '' });
          const t0 = performance.now();
          const reply = await ask({ id: 1, counts_tsv: data.counts, samples_tsv: data.sheet, design: '~ condition', contrast: 'condition,trt,ctl' });
          const wall = performance.now() - t0;
          res.rust = reply.result.ok
            ? { ms: reply.ms, wall, called: reply.result.rows.filter((x) => x.padj !== null && x.padj < 0.05).length, outcome: 'ok' }
            : { ms: reply.ms, wall, called: '', outcome: `${reply.result.kind}: ${reply.result.error}`.slice(0, 120) };
          worker.terminate();
          // Quick screen, as results.js calls it.
          const { computeDifferentialExpression } = await import('/analyze/de-stats.js');
          const s0 = performance.now();
          const screen = computeDifferentialExpression(data.counts, data.samples, { factor: 'condition', level: 'trt', reference: 'ctl' });
          const sms = performance.now() - s0;
          res.screen = { ms: sms, wall: sms, called: screen.filter((x) => x.padj < 0.05).length, outcome: 'ok' };
          return res;
        }, { data });
        for (const [method, v] of [['deseq2_rust', r.rust], ['quick_screen', r.screen]]) {
          rows.push([engine, nGenes, nSamples, method, rep, v.ms.toFixed(0), v.wall.toFixed(0), v.called, v.outcome]);
          console.log(rows.at(-1).join('\t'));
        }
        await page.close();
      }
    }
  }
  await browser.close();
}
server.close();
mkdirSync(dirname(out), { recursive: true });
writeFileSync(out, rows.map((r) => r.join('\t')).join('\n') + '\n');
console.log(`wrote ${out}`);
