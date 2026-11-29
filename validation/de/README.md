# DE checks against DESeq2

The page's differential expression (`site/analyze/de-stats.js`) is a quick screen, not DESeq2. These scripts compare
it, and later a Rust port, with R DESeq2 (version pinned in `pixi.toml`) on the same count matrix. R comes from the pixi environment `de` (Linux and macOS arm64).

- `deseq2_reference.R COUNTS COLDATA DESIGN FACTOR LEVEL REF OUT_PREFIX`: DESeq2 defaults; writes `OUT_PREFIX.results.tsv`
  and `OUT_PREFIX.sizefactors.tsv`.
- `page_de.mjs COUNTS COLDATA FACTOR LEVEL REF OUT.tsv`: the page's test on the same input, same columns.
- `compare_de.py REFERENCE.tsv OTHER.tsv`: calls at padj < 0.05 in both or one, and correlations of the log2 fold
  change and -log10 p.
- `run_compare.sh COUNTS COLDATA FACTOR LEVEL REF OUTDIR [DESIGN...]`: all three, one DESeq2 run per design.

COLDATA is a TSV with a `sample` column (the count matrix's column names) and one column per covariate.

## Reference data for the Rust port (phase 1)

- `make_deseq2_fixtures.sh WORK_DIR` (HPCC, in a job): fetches the data, builds the inputs (`build_deseq2_fixtures.R`),
  runs DESeq2 on the full data, adds the genes those runs flagged to the fixtures (`add_flagged_genes.R`), runs DESeq2 on
  every fixture with all intermediates saved (`deseq2_dump.R`), makes the m − p ≤ 3 prior table
  (`deseq2_prior_table.R`) and checks it against DESeq2 (`check_prior_table.R`). Writes
  `crates/qrnamap-core/tests/data/deseq/` (format and data sources in its README) and
  `crates/qrnamap-core/src/deseq/prior_hist.tsv`.
- `test_deseq2_dump.sh`: fixture test of the dumper, the prior table and its check on simulated counts (needs R).
- `data/afum_azole_gmm.*`: the *A. fumigatus* counts from the page (2026-11-26), the only input not downloadable.

- `rust_engine_full.sh FULL_INPUTS FULL_DUMPS WORK_DIR` (HPCC, in a job, from the repository root): phase 7. On each full
  dataset, the stage-by-stage checks of `crates/qrnamap-core/tests/deseq_results.rs` against DESeq2's dump
  (`QRNAMAP_DESEQ_FIXTURES`), then `qrnamap de` with both engines (timed) and `compare_engines.py` on the two
  `results.csv` files.
- `lkh1_full.sh GENOME.fna.gz GENES.gff.gz WORK_DIR` (HPCC, in a job): the *C. neoformans* H99 *lkh1* dataset
  (GSE233612, basal, 3 vs 3) in full: reads from ENA into `$SCRATCH`, counts with `qrnamap run --mode quant`, DESeq2's
  dump, then `rust_engine_full.sh`.
- `compare_engines.py NAME R.results.csv RUST.results.csv [OPTIM_ROWS]`: the design's tolerances on two `results.csv`
  files; tested in `test_scripts.sh`.

- `deseq2_numeric_reference.R FIXTURE_DIR OUT_DIR` (HPCC): R's values on fixed inputs for the port's numeric building
  blocks (special functions, quantile type 7, BH, lowess, loess with its k-d tree), in
  `crates/qrnamap-core/tests/data/deseq_numeric/`.

## Results

### 2026-11-29: phase 7, *C. neoformans* H99 *lkh1* in full
HPCC job 32562744 (`lkh1_full.sh`, 2 h 28 min, mostly the download and kallisto): the six basal runs in full (15 to 18
million pairs each; 59% to 63% pseudoaligned to RefSeq H99, as with the page's preview reads), 8,338 genes, `~ genotype`,
*lkh1* deletion against wild type. Tables and the counts in `results/2026-11-29_phase7_lkh1/`.
- `qrnamap de` with both engines: 402 padj < 0.05 calls in each, none discordant, the same NA pattern; worst
  |ΔLFC|/SE 1e-10, lfcSE 2e-6, −log10 p 2e-6. Rust engine 1.4 s and 18 MB, R engine 30 s and 0.9 GB.
- Stage by stage against DESeq2's dump: trend, prior variance (trigamma) and the Cook's cutoff within the tolerances;
  3 of 8,182 genes (0.037%, within the design's 0.1%) have a dispersion more than 1e-6 apart, the worst 3.5e-6
  (fitDisp's stopping rule, as on the other runs); 1 optim row (|Δ|/SE 5e-6, the port's objective better); 1
  Cook's-flagged gene, the same as DESeq2's.

### 2026-11-28: phase 7, `qrnamap de --engine rust` on the six full datasets
HPCC job 32558006 (`rust_engine_full.sh` on the phase 1 inputs and DESeq2 1.50.2 dumps); tables in
`results/2026-11-28_phase7_full/`. The two engines through the command line, `results.csv` against `results.csv`:

| run | genes | padj < 0.05 R / Rust | discordant | worst \|ΔLFC\|/SE | worst lfcSE | worst −log10 p | R engine | Rust engine |
|---|---|---|---|---|---|---|---|---|
| *A. fumigatus* `~ condition` (7) | 10,086 | 1,261 / 1,261 | 0 | 2e-10 | 3e-6 | 5e-6 | 37 s, 0.9 GB | 0.7 s, 21 MB |
| *A. fumigatus* `~ strain + condition` (7) | 10,086 | 1,390 / 1,390 | 0 | 1e-7 | **1.3e-4** | **1.6e-4** | 15 s, 0.9 GB | 1.5 s, 22 MB |
| pasilla `~ condition` (7) | 14,599 | 845 / 845 | 0 | 2e-9 | 2e-6 | 3e-6 | 17 s, 0.9 GB | 0.9 s, 28 MB |
| pasilla `~ type + condition` (7) | 14,599 | 1,068 / 1,068 | 0 | 4e-9 | 1e-6 | 1e-6 | 16 s, 0.9 GB | 1.1 s, 28 MB |
| yeast 3 vs 3 | 7,126 | 1,844 / 1,844 | 0 | 3e-9 | 1e-6 | 2e-6 | 16 s, 0.9 GB | 0.5 s, 16 MB |
| yeast 42 vs 44 | 7,126 | 5,127 / 5,127 | 0 | 2e-9 | 1e-6 | 3e-6 | 29 s, 0.8 GB | 3.6 s, 86 MB |

(Times: wall clock of the whole command on one HPCC core, R's including its start-up, DESeq2's loading and the VST the
Rust engine does not make; memory is peak RSS.)
- Every padj < 0.05 call and the NA pattern of log2FoldChange, pvalue and padj are identical on all six. Optim rows (6,
  2 and 5) are held to the NA pattern only, as in phase 4.
- Dispersions (`dispersions.tsv`): on five runs 2 to 13 genes (0.03% to 0.105%) have a gene-wise, MAP or final
  dispersion more than 1e-6 apart, the worst 7e-6. They are fitDisp's stopping rule (it stops when the log posterior
  gains less than 1e-6, so the last digits of the optimum depend on the path). Two runs are just over the design's 0.1%:
  pasilla with type 0.105% (13 of 12,359), yeast 42 vs 44 0.102% (7 of 6,885). No dispersion outlier flag differs.
- *A. fumigatus* `~ strain + condition` is the one run outside the tolerances, through one gene. For AFUA_6G03690
  DESeq2's line search stopped after one iteration, which DESeq2 treats as not converged, so the gene went to the grid
  search (dispGeneEst 0.015234…, bit-identical to the port's own grid estimate for that gene). The port's line search
  took two iterations and converged (0.014818…, a log posterior higher by 8e-4), so no grid. That gene is in the
  trend fit, so the trend moves by 4e-5 relative, and with it every gene's fitted and final dispersion (99.4% of genes
  outside 1e-6, the worst 2.6e-4). Downstream, LFCs are within 1.3e-7·SE, but two genes are just outside lfcSE 1e-4
  (AFUA_3G09740 1.03e-4, −log10 p 1.6e-4; AFUA_5G12250 1.28e-4); no call changes. The difference is a
  convergence-threshold decision at the first step (the iteration-count class of phase 3, where it changed no decision);
  making the port take DESeq2's branch would need DESeq2's floating-point order in the log posterior, not a looser
  tolerance.
- The stage report per run (`stages_summary.txt`) is the same check as `cargo test --test deseq_results` with
  `QRNAMAP_DESEQ_FIXTURES`; it exits non-zero on the full data because of the genes above.

### 2026-11-28: phase 5, outlier replacement and refit
`cargo test -p qrnamap-core --test deseq_results -- --nocapture`. With a model-matrix cell of 7 or more samples, the port
replaces outlier counts and refits as DESeq2 does (`replaceOutliers`, `refitWithoutOutliers`).
- `yeast_7v7_outliers`: the same 5 genes replaced, and all 135 padj < 0.05 calls identical. Every sample is replaceable,
  so maxCooks is NA.
- New fixture `yeast_8v3_replace`, simulated for the cases 7 vs 7 cannot reach (only the 8 WT are replaceable):
  - 4 WT outliers replaced and refit;
  - a snf2 outlier flagged in a group too small to replace, so the gene is refit with unchanged counts and maxCooks
    still counts the snf2 samples (p-value NA);
  - a lone WT count that becomes all zero after replacement (LFC 0, p 1, padj NA).
  - Result: 6 replaced as in R, 124 padj < 0.05 calls identical, everything within 4e-12.
- One known divergence carried over: the all-zero-after-replacement gene's first fit went to the `optim` fallback, so
  its maxCooks (from the first fit) differs from R by 3e-4 relative. It is listed and changes nothing; the gene's
  maxCooks is about 5e-6, against a cutoff of 8.
- The trend failure (`sim_trend_fails`) is now the only fixture the port refuses.

### 2026-11-28: phase 4, full results against DESeq2 1.50.2 on the 16 fixtures
`cargo test -p qrnamap-core --test deseq_results -- --nocapture` (prints a per-fixture table).
- 14 fixtures give results: every padj < 0.05 call agrees with DESeq2 (no discordant gene). The NA patterns of pvalue
  and padj, the Cook's-flagged genes (18 in *A. fumigatus*, 1 in pasilla, through the two-group exception), the
  rejections at all 50 filter levels and the chosen θ are identical.
- Trend coefficients, varLogDispEsts, dispPriorVar (6 fixtures by the m − p <= 3 histogram path, 8 by trigamma),
  dispFit, dispMAP and final dispersions: within 5e-7 relative, below 1e-11 on 12 fixtures.
- β, log2 fold change and stat within 1e-6 · max(1, SE); p-values within 4e-7 on the −log10 scale.
- The two fixtures the port must refuse stop with their messages: the failed parametric trend (`sim_trend_fails`) and
  the 7 vs 7 design where DESeq2 replaces outliers (phase 5).
- The 14 rows DESeq2 refits with `optim` (*A. fumigatus* 7 and 2, pasilla 5) are fit by the port's bounded
  quasi-Newton fallback. They differ from DESeq2 by up to 5e-3 · max(1, SE) (a documented divergence, not counted).
  On DESeq2's own objective the port's estimate is equal or better on every one of them (by up to 5e-9). R's L-BFGS-B
  with its finite-difference gradient stops a little short on these nearly flat likelihoods, so the gap is R's. None of
  these rows changes a call.
- The fixtures' `filter.tsv` has NA in its lowess column (the dumper read the wrong metadata key, now fixed). The
  filter curve itself was checked against R in phase 2 on the same rejection counts.

### 2026-11-28: phase 3 stages against DESeq2 1.50.2 on the 16 fixtures
`cargo test -p qrnamap-core --test deseq_stages --test deseq_checks` (prints a per-fixture table).
- Size factors within 1e-9 relative (in practice ~1e-15). The model-matrix columns, DESeq2's coefficient names and the factor
  levels are identical on every fixture, including the interaction and numeric-covariate designs. baseMean and baseVar match
  too.
- IRLS, given DESeq2's final dispersions:
  - β and SE (log2) within 3e-14, hat values within 3e-15;
  - deviance (−2 log likelihood) within 1e-9, iteration counts identical on every gene (4,700 genes);
  - every row DESeq2 sent to `optim` (7 + 2 + 5) is one the port flags as not converged, and no other row is flagged.
- Gene-wise dispersions on every non-zero gene within 6e-8 relative (*A. fumigatus* with strain; the worst in every other
  fixture is below 1e-10).
- Line-search iteration counts differ on 10 genes above the floor, by one or two steps, without changing any convergence
  decision.
- Iteration counts also differ on about 330 genes at the 1e-8 floor. There the gradient is rounding noise in both
  implementations (it multiplies differences of digamma near 1e8 by 1e16), and the count changes nothing.
- Left out: the 5 replaced genes of the 7 vs 7 fixture (phase 5). No fixture had a gene whose μ-fit for the gene-wise step
  needed `optim`, so that path (flagged, phase 4) is not exercised yet.
- R checks: model-matrix column names and ordering for the hand-made interaction cases, byte-order levels and `make.names`
  were confirmed with R 4.5.3 on the HPCC.

### 2026-11-28: phase 2 building blocks against R 4.5.3
`cargo test -p qrnamap-core --test deseq_numeric --test deseq_loess`. Largest relative differences: `lgamma` and the
upper normal tail 0 (bit-identical on the inputs), `dnbinom_mu` (log) 2e-16, `digamma` 2e-14, `trigamma` 1e-14, `qf`
1e-13; quantile type 7 and BH within 1e-15; `lowess` within 1e-12 (including the 16 fixtures' filtering curves);
`loess` (span 0.2) matches R's k-d tree exactly (box, splits, vertex and cell counts) and its vertex values, slopes and
predictions within 2e-14, with the same argmin on the six KL curves of the m − p ≤ 3 prior. One intended difference:
ψ'(1e-300) overflows to +Inf where R gives NaN.

### 2026-11-27: phase 1 reference runs (DESeq2 1.50.2, R 4.5.3, HPCC job 32520679)
Per-run cases in `deseq2_fixtures_summary.tsv` (16 fixtures, 6 full-data runs: yeast Schurch 3 vs 3 and all 42 vs 44
good replicates, pasilla, *A. fumigatus* with and without strain).
- The prior table reproduces DESeq2's `dispPriorVar` exactly on all six fixtures with m − p ≤ 3 (four at the 0.25 floor,
  0.36036… and 0.26426… above it).
- The parametric dispersion trend fitted on all 21 real-data runs; only the simulation built to fail it switched to the
  local fit.
- Cases covered by the fixtures: GLM optim fallback rows (*A. fumigatus* 7 and 2, pasilla 5), Cook's-flagged genes (18
  and 1), Cook's replacement (5 planted outliers in 7 vs 7), no filtering (null WT vs WT, 1 vs 2, 1 vs 3), dispersion
  grid genes in every fixture and dispersion outliers in most, all-zero genes, genes zero in one or both contrasted levels.
- Full-data *A. fumigatus* runs give the same calls as on 2026-11-26 (1,261 for `~ condition`, 1,390 with strain).


### 2026-11-26: *A. fumigatus*, full-depth streamed counts, 7 samples
Samples: AF293 Azole ×2, AF293 GMM ×3, CEA10 Azole ×2 (no CEA10 GMM). Azole vs GMM; DESeq2 1.50.2 (pixi `de`, osx-arm64).
The page's old test (linear-scale SE) reproduces the downloaded page output (|stat| differences ≤ 5e-5) and calls 0 genes.

| method | padj < 0.05 | agreement with DESeq2 `~ condition` (7,543 genes with a DESeq2 padj) |
|---|---|---|
| page, old test | 0 | none |
| page, `de-stats.js` (moderated t on log2) | 164 | 113 shared, 1 page-only, 1,148 DESeq2-only; LFC Spearman 0.98, -log10 p Spearman 0.92 |
| DESeq2 `~ condition` | 1,261 | |
| DESeq2 `~ strain + condition` | 1,390 | the page's test agrees less with this one (LFC Spearman 0.73) |

The page's test ranks genes like DESeq2 and makes almost no calls DESeq2 does not, but it is far less powerful (about
one call in eight), and it cannot model strain. It is a screen; the DESeq2 port is the fix.
