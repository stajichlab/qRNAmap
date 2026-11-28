// The Rust port of DESeq2 compiled to WebAssembly (pkg-node, the same wasm32 code as the page's pkg-web) against
// DESeq2's own results on every fixture of qrnamap-core (crates/qrnamap-core/tests/data/deseq/): the stage-by-stage
// checks run natively in `cargo test`; this one checks that the wasm32 build gives the same results (platform `exp`,
// `ln` and floating-point differences would show here).
//   bash scripts/build-wasm-pkg.sh nodejs pkg-node && node --test crates/qrnamap-wasm/tests/deseq.test.mjs
import test from 'node:test';
import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { readFileSync, readdirSync, statSync } from 'node:fs';
import { join } from 'node:path';

const require = createRequire(import.meta.url);
const wasm = require(join(process.cwd(), 'pkg-node', 'qrnamap_wasm.js'));
const FIX = join(process.cwd(), 'crates/qrnamap-core/tests/data/deseq');
const NUMERIC = { yeast_numeric_3v3: ['score'] };

const tsv = (path) => readFileSync(path, 'utf8').split('\n').filter((l) => l.length).map((l) => l.split('\t'));
const kv = (path) => Object.fromEntries(tsv(path).map((r) => [r[0], r[1]]));

/** The page's sample sheet from a fixture's coldata. */
function sheet(dir, numeric = []) {
  const rows = tsv(join(dir, 'coldata.tsv'));
  const head = rows[0].slice(1).map((c) => (numeric.includes(c) ? `${c}:numeric` : c));
  return [['sample', 'fastq1', ...head].join('\t'), ...rows.slice(1).map((r) => [r[0], `${r[0]}.fq.gz`, ...r.slice(1)].join('\t'))].join('\n') + '\n';
}


for (const name of readdirSync(FIX).filter((n) => statSync(join(FIX, n)).isDirectory()).sort()) {
  test(`wasm32 deseq on ${name}`, () => {
    const dir = join(FIX, name);
    const spec = kv(join(dir, 'spec.tsv'));
    const out = JSON.parse(wasm.deseq(JSON.stringify({
      counts_tsv: readFileSync(join(dir, 'counts.tsv'), 'utf8'),
      samples_tsv: sheet(dir, NUMERIC[name]),
      design: spec.design,
      contrast: spec.contrast,
    })));
    if (name === 'sim_trend_fails') {
      assert.equal(out.ok, false);
      assert.equal(out.kind, 'unsupported');
      return;
    }
    assert.equal(out.ok, true, out.error);
    const genes = tsv(join(dir, 'genes.tsv'));
    const col = (c) => genes[0].indexOf(c);
    const num = (v) => (v === 'NA' ? NaN : Number(v));
    // The design's tolerances (docs/superpowers/specs/2026-11-27-deseq2-rust-design.md): LFC |Δ| < 1e-3 · max(1, lfcSE),
    // lfcSE relative 1e-4, −log10 p within 1e-4 · max(1, −log10 p) (p > 1e-300; near p = 1 a relative −log10 p is
    // ill-conditioned), the same NA pattern and the same padj < 0.05 calls.
    // wasm32's libm `exp`/`ln` differ from the native ones in the last bit, which can move a dispersion line search by a
    // step near its optimum (lfcSE ~1e-6 apart); the printed worst values show how close each fixture is. Optim rows are
    // the port's documented divergence and are only held to the NA pattern.
    const optim = col('optimRow');
    let called = 0;
    const worst = { lfc: 0, se: 0, p: 0, baseMean: 0 };
    genes.slice(1).forEach((g, i) => {
      const row = out.rows[i];
      assert.equal(row.gene, g[0]);
      called += row.padj !== null && row.padj < 0.05;
      for (const [k, c] of [['pvalue', 'res_pvalue'], ['padj', 'res_padj'], ['log2FoldChange', 'res_log2FoldChange']]) {
        assert.equal(row[k] === null, Number.isNaN(num(g[col(c)])), `${name} ${g[0]} ${k} NA pattern: R ${g[col(c)]}, wasm ${row[k]}`);
      }
      const bm = num(g[col('res_baseMean')]);
      worst.baseMean = Math.max(worst.baseMean, Math.abs(row.baseMean - bm) / Math.max(bm, 1e-300));
      if (g[optim] === 'TRUE' || row.log2FoldChange === null) return;
      const se = num(g[col('res_lfcSE')]);
      const dl = Math.abs(row.log2FoldChange - num(g[col('res_log2FoldChange')])) / Math.max(1, se);
      const ds = se === 0 ? Math.abs(row.lfcSE) : Math.abs(row.lfcSE - se) / se;
      const p = num(g[col('res_pvalue')]);
      const dp = row.pvalue !== null && p > 1e-300 && p < 1 ? Math.abs(Math.log10(row.pvalue) - Math.log10(p)) / Math.max(1, -Math.log10(p)) : 0;
      worst.lfc = Math.max(worst.lfc, dl);
      worst.se = Math.max(worst.se, ds);
      worst.p = Math.max(worst.p, dp);
      assert.ok(dl < 1e-3 && ds < 1e-4 && dp < 1e-4, `${name} ${g[0]}: LFC ${dl}, lfcSE ${ds}, -log10 p ${dp} (relative to R)`);
    });
    assert.ok(worst.baseMean < 1e-12, `${name}: baseMean ${worst.baseMean}`);
    console.log(`${name}: worst |ΔLFC|/max(1,SE) ${worst.lfc.toExponential(1)}, lfcSE ${worst.se.toExponential(1)}, -log10 p ${worst.p.toExponential(1)}`);
    assert.equal(String(called), kv(join(dir, 'run.tsv'))['n_padj_0.05'], `${name}: padj < 0.05 calls`);
  });
}
