# Raw audit — `crates/qrnamap-core` (DESeq2 port)

*Verbatim report from the subagent that audited this crate. For the consolidated, deduplicated and
re-verified version see `../REVIEW.md`; for the verification evidence see `../VERIFICATION.md`.*

**Scope:** all 31 files under `crates/qrnamap-core/src/` (`deseq/`: run, pipeline, dispersion, glm,
linalg, loess, optim, smooth, special, cooks, filter, model_matrix, size_factors, prior_table,
checks, mod; top level: config, counts, de, design, fastq_names, genes, matrix, qc, saf, sheet,
splice, strand, toolcall, transcripts).

**Method:** every source file was read line by line. DESeq2 parity claims were checked against the
actual DESeq2 sources (`R/core.R`, `R/results.R`, `R/fit.R`, `src/cpp.cpp` for release 1.50.2 and
devel 1.55.x), not from memory. Numeric claims were confirmed empirically with throwaway probes
outside the repo (finite-difference gradient check, an `optim`-start comparison against the
`pasilla_type_condition` fixture, a shift-overflow probe). **No repository file was modified**
(`git status` shows only the pre-existing `assets/.DS_Store`).

**Baseline:** `cargo test -p qrnamap-core` → 20 suites, **0 failed** (5/32/17/4/2/1/5/1/3/12/13/11/2/5/15/29/1/7/41/25 tests).

**WASM compatibility:** clean. `qrnamap-core` has **zero** uses of `std::fs`, `std::net`, `std::env`,
`std::thread`, `std::time`, `std::process`, `Instant::now`, `println!`/`eprintln!`. The only embed is
`include_str!("prior_hist.tsv")` (`deseq/prior_table.rs:12`). `Cargo.toml` has a single path
dependency (`qseq-io`), which is itself I/O-free. No findings in this area.

## Severity counts

| Severity | Count |
|---|---|
| CRITICAL | 0 |
| HIGH | 0 |
| MEDIUM | 2 |
| LOW | 2 |
| **Total** | **4** |

---

## MEDIUM

### M1 — The `optim` fallback starts from the wrong point **and** the wrong scale

**File:** `crates/qrnamap-core/src/deseq/glm.rs:186-219` and `:221-244`

```rust
// glm.rs:193-196  (fit_nbinom_glms)
let y = &counts.data[i * m..(i + 1) * m];
let ly: Vec<f64> = (0..m).map(|j| (y[j] / sf[j] + 0.1).ln()).collect();
let beta0 = qr.solve(&ly);
let f = fit_beta(y, x, sf, alpha[i], &beta0, &lambda, BETA_TOL, MAXIT, MINMU);

// glm.rs:212-216
if row.needs_optim {
    optim_row(row, y, x, sf, alpha[i], &beta0, stable)
} else {
    row
}

// glm.rs:221-229
/// DESeq2's `fitNbinomGLMsOptim` for one row: maximize the NB log likelihood plus a normal prior (sd √(1/λ), λ = 1e-6
/// on the log2 scale) over the log2 coefficients within ±30, from the IRLS estimate if it is usable, else from the
/// initial least-squares β (taken as log2, as DESeq2 does).
fn optim_row(mut row: GlmRow, y: &[f64], x: &Mat, nf: &[f64], alpha: f64, beta0: &[f64], stable: bool) -> GlmRow {
    let (m, p) = (x.rows, x.cols);
    let ln2 = std::f64::consts::LN_2;
    let large = 30.0;
    let start: Vec<f64> =
        if stable && row.beta_log2.iter().all(|b| b.abs() < large) { row.beta_log2.clone() } else { beta0.to_vec() };
```

**What DESeq2 actually does** (`R/fit.R:350-357`, `fitNbinomGLMsOptim`):

```r
betaRow <- if (rowStable[row] & all(abs(betaMatrix[row,]) < large)) {
  betaMatrix[row,]
} else {
  # beta_mat holds the natural log scale initial values,
  # convert to log2 scale used by objectiveFn
  log2(exp(1)) * beta_mat[row,]
}
```

Two independent divergences in the fallback branch:

1. **Wrong point.** DESeq2 starts from `beta_mat[row,]` — the *IRLS* result of the row that just
   failed. The Rust starts from `beta0`, the *least-squares* start (`qr.solve` of `ln(y/sf + 0.1)`),
   i.e. a different estimator entirely.
2. **Wrong scale.** DESeq2 multiplies by `log2(e) = 1.4427` so the start lives on the log2 scale the
   objective expects (`optim_objective` computes `μ = sf·2^(X·b)`). The Rust feeds a *natural-log*
   value straight into a log2-scale objective, so the implied starting mean is `sf·2^(X·β_ls)`
   instead of `sf·e^(X·β_ls)`. For a gene with ~100 normalised counts this starts the optimiser at
   μ ≈ 24 rather than μ ≈ 100.

The doc comment ("else from the initial least-squares β (taken as log2, as DESeq2 does)") is wrong on
both counts: DESeq2 does not use the least-squares start, and the Rust value is not taken as log2.

**Why it matters.** The NB log-posterior with the ridge is strictly concave, so a *converged*
minimiser lands on the same β whatever the start — which is why this does not corrupt results today.
Measured on the `pasilla_type_condition` fixture (the only fixture with `optim` rows,
`n_optim_rows = 5`):

| gene | Rust start | DESeq2 start | \|Δβ\|/SE vs DESeq2 |
|---|---|---|---|
| FBgn0003938 | −1.492810 | −0.328501 | 1.5e-6 |
| FBgn0026438 | −1.381612 | −0.500909 | 2.8e-5 |
| FBgn0051002 | −1.374594 | −0.460528 | 3.3e-7 |
| FBgn0051248 | −0.447202 | 0.098912 | 7.8e-8 |
| FBgn0053469 | −0.547037 | −0.014265 | 8.7e-7 |

and on a synthetic separated group (3×100 vs 3×0 counts), both starts converge to the same optimum
(objective gap ≈ 1e-15). So the *numbers* are fine. The consequences are:

* The fallback start is the one place where the port knowingly diverges from DESeq2 ("the port's
  fallback is not R's L-BFGS-B"). It is currently diverging for **two** reasons (different optimiser
  *and* different start), and this one is free to remove.
* `minimize_box` returns `conv = false` when the Armijo line search fails to find an acceptable step
  in 60 halvings (`optim.rs:41-43`), and `optim_row` only sets `row.converged = true` when `conv` is
  true (`glm.rs:233-235`). A start 30 % off in log2 units is materially closer to the Armijo failure
  region than DESeq2's start, and the rows that reach `optim` are by construction the pathological
  ones (separated groups, |β| > 30, non-positive variance).
* DESeq2's start for the diverged case is the IRLS value *projected into ±30 by `optim` itself* — a
  point the Rust never even tries.

**Fix.** Pass the IRLS result (natural log) into `optim_row` and convert it exactly as DESeq2 does:

```rust
// glm.rs: in fit_nbinom_glms, keep the IRLS beta on the natural-log scale
let beta_irls: Vec<f64> = f.beta.clone();          // natural log, as fit_beta returns it
...
if row.needs_optim {
    optim_row(row, y, x, sf, alpha[i], &beta_irls, stable)
}

// glm.rs: in optim_row
let start: Vec<f64> = if stable && row.beta_log2.iter().all(|b| b.abs() < large) {
    row.beta_log2.clone()
} else {
    // DESeq2: log2(exp(1)) * beta_mat[row,] — the IRLS result converted to the log2 scale
    beta_irls.iter().map(|b| b * std::f64::consts::LOG2_E).collect()
};
```

and correct the doc comment to "…else from the IRLS β converted to log2 (`log2(e)·β`), as DESeq2
does". If the least-squares start is wanted as an additional second-chance start, convert it the same
way (`beta0.iter().map(|b| b * LOG2_E)`).

---

### M2 — `expand_terms` overflows its `u32` mask and enumerates 2^k subsets

**File:** `crates/qrnamap-core/src/deseq/model_matrix.rs:201-230` (line 218)

```rust
fn expand_terms(design: &Design, order: &[&str]) -> Vec<Vec<usize>> {
    ...
    let mut groups: Vec<Vec<Vec<usize>>> = vec![vec![vec![idx(&names[0])]]];
    for (k, op) in ops.iter().enumerate() {
        let v = idx(&names[k + 1]);
        match op {
            '+' => groups.push(vec![vec![v]]),
            '*' => groups.last_mut().unwrap().push(vec![v]),
            _ => groups.last_mut().unwrap().last_mut().unwrap().push(v),
        }
    }
    let mut terms: Vec<Vec<usize>> = Vec::new();
    for chunks in groups {
        for mask in 1u32..(1u32 << chunks.len()) {          // <-- line 218
            let mut t: Vec<usize> =
                chunks.iter().enumerate().filter(|(i, _)| mask & (1 << i) != 0).flat_map(|(_, c)| c.iter().copied()).collect();
            t.sort_unstable();
            t.dedup();
            if !terms.contains(&t) {
                terms.push(t);
            }
        }
    }
```

`chunks.len()` is the number of `*`-separated factors in one `+`-group. The mask is a `u32`, so:

* **32 chunks** (33 variables joined by `*`):
  * **debug builds** → panic. Verified end-to-end through the public API:
    ```
    thread 'main' panicked at crates/qrnamap-core/src/deseq/model_matrix.rs:218:27:
    attempt to shift left with overflow
    ```
  * **release builds** → the shift is masked to `1u32 << 0` = 1, so the range `1..1` is **empty** and
    the whole `*` group contributes **zero terms**. Verified: a 32-factor design returns a model
    matrix with 1 column, `(Intercept)` only — the entire design silently disappears.
* **20–31 chunks**: the loop runs 2^k − 1 times and each iteration does an O(|terms|)
  `terms.contains(&t)` linear scan over a growing `Vec<Vec<usize>>`. At k = 20 that is ~10^12
  comparisons and ~1M heap-allocated vectors; at k = 24 it is ~10^14 — the tool hangs or OOMs. (In
  the browser build this wedges the worker thread indefinitely.)

The design formula is user input: it comes from the sample sheet's `design` column in the CLI and
from the page's design field, so this is reachable from ordinary (if careless) use, not only from a
hand-crafted file.

**Why it matters.** It is a panic in one build profile and a silently truncated model in the other.
The silent-truncation case is the worse of the two: the model matrix loses every term of the group,
and the failure only surfaces much later as a confusing "was expecting a coefficient for …" error
(or, if the contrast coefficient happens to survive, as a DE run on the wrong model).

**Fix.** Bound the expansion and use a mask wide enough for the check; report an error instead of
panicking.

```rust
let k = chunks.len();
if k >= 32 || (1u64 << k) > 4096 {
    return Err(DeseqError::Input(format!(
        "the design joins {k} factors with '*', which expands to too many model matrix columns; \
         split the design or use '+' for additive terms"
    )));
}
for mask in 1u64..(1u64 << k) {
    let mut t: Vec<usize> = chunks.iter().enumerate()
        .filter(|(i, _)| mask & (1u64 << i) != 0)
        .flat_map(|(_, c)| c.iter().copied()).collect();
    ...
}
```

`expand_terms` must then return `Result<Vec<Vec<usize>>, DeseqError>` (it is currently a private
helper, so this is a local change). A column-count cap is worth adding in `model_matrix` as well:
`p` is the width of every `p × p` Cholesky and of the IRLS `QR`, so a design that expands to
thousands of columns is unusable long before it is fatal.

---

## LOW

### L1 — Public API panics on bad input instead of returning errors

**Files:** `crates/qrnamap-core/src/deseq/linalg.rs:25, 48, 65, 98, 145, 190`;
`crates/qrnamap-core/src/deseq/filter.rs:7, 14`; `crates/qrnamap-core/src/deseq/smooth.rs:13`

```rust
// linalg.rs:25
assert!(rows.iter().all(|row| row.len() == c), "Mat::from_rows: ragged rows");
// linalg.rs:48
assert_eq!(self.cols, other.rows, "Mat::matmul: shapes");
// linalg.rs:65
assert_eq!(self.cols, v.len(), "Mat::matvec: shapes");
// linalg.rs:98
assert!(n >= p, "Qr::new: more columns than rows");
// linalg.rs:145
assert_eq!(b.len(), n, "Qr::qt_mul: length");
// linalg.rs:190
assert_eq!(n, a.cols, "cholesky: not square");

// filter.rs:6-14
pub fn quantile7(x: &[f64], probs: &[f64]) -> Vec<f64> {
    assert!(!x.is_empty(), "quantile7: empty x");
    ...
        assert!((0.0..=1.0).contains(&p), "quantile7: probability {p} outside [0, 1]");

// smooth.rs:13
assert_eq!(x.len(), y.len(), "lowess: x and y differ in length");
```

These are all `pub` items in `pub mod`s. Inside the crate they are guarded — `check_model_matrix`
rejects a rank-deficient model matrix before `Qr::new` is reached (`model_matrix.rs:190` →
`checks.rs:59-84`), `m == p` is rejected there too, and `independent_filtering` always passes a
non-empty `base_mean` and probabilities in [0, 1] — but a library user calling `Qr::new` with a wide
matrix, `Mat::from_rows` with ragged rows, `cholesky` with a non-square matrix, or `quantile7` with
an empty slice gets a panic, not an error.

**Why it matters.** The rest of the crate is disciplined about this: bad input becomes
`DeseqError::Input` / `MatrixError` / `CountError` / `SheetError`. These are the outliers. In the
WASM build a panic aborts the worker instead of surfacing an error to the page, and in the CLI it
produces a backtrace rather than a message.

**Fix.** Either return `Result` (the `DeseqError` variant already exists and is the natural home for
the `deseq` modules), or, where a `Result` would be disruptive, document the precondition with a
`# Panics` section on the doc comment. The minimum bar is that the `# Panics` behaviour is written
down rather than being an accident of an `assert!`.

### L2 — `.expect()` and unchecked indexing on the embedded prior table

**File:** `crates/qrnamap-core/src/deseq/prior_table.rs:12, 22-36`

```rust
const TABLE: &str = include_str!("prior_hist.tsv");

fn table() -> Vec<Row> {
    TABLE
        .lines()
        .skip(1)
        .filter(|l| !l.is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let mut counts = [0.0; 40];
            for (k, c) in counts.iter_mut().enumerate() {
                *c = f[4 + k].parse().expect("prior_hist.tsv: count");
            }
            Row { df: f[0].parse().expect("df"), x: f[2].parse().expect("x"), n: f[3].parse().expect("n"), counts }
        })
        .collect()
}
```

The table is embedded at compile time, so the parse cannot fail at build time — a hand edit or a bad
regeneration of `prior_hist.tsv` (it is produced by `validation/de/deseq2_prior_table.R`) panics at
**run time**, inside `disp_prior_var`, on the first DE run that takes the `m − p ≤ 3` path. `f[4 + k]`
also indexes unchecked: a row with fewer than 44 fields panics with an index-out-of-bounds rather
than a diagnosable error.

**Why it matters.** The same table is the parity reference for the m − p ≤ 3 dispersion prior, so it
is exactly the file most likely to be regenerated during a validation run; a regeneration that writes
one fewer column turns into a panic in the field rather than a build failure.

**Fix.** Parse the table once into a `OnceLock<Result<Vec<Row>, String>>` and surface a
`DeseqError::Input` (or a compile-time check, e.g. `include_str!` plus a `build.rs`/`const`
assertion) instead of `.expect()`. At minimum, check `f.len() == 44` before indexing.

---

## Checked and found correct (not reported as findings)

For the record, these were checked against the DESeq2 1.50.2 sources and are **not** bugs:

- **`deseq/glm.rs::fit_beta`** — IRLS matches DESeq2's C++ `fitBeta` QR branch step for step:
  `w = μ/(1+αμ)`, `z = log(μ/nf) + (y−μ)/μ`, the augmented `[√W·X; √Λ]` system, `|β| > 30 → iter =
  maxit`, NaN convergence test, `conv` only from `t > 0`, the covariance `Σ = R⁻¹X'WXR⁻¹` and the hat
  diagonals at the final floored μ.
- **`deseq/glm.rs::optim_objective`** — value and analytic gradient both verified against central
  finite differences (agreement to 1e-10 relative) and against DESeq2's `objectiveFn`:
  `−(Σ log dnbinom + Σ dnorm(b, 0, √(1/λ), log=TRUE))`, the ridge constant `½·log(2π/λ)`, the `10^300`
  fallback for a non-finite value, and the gradient `(μ−y)/(1+αμ)·ln2·x`. DESeq2's own `optim` uses a
  finite-difference gradient, so the Rust gradient is its own — and it is right.
- **`deseq/glm.rs::optim_row`** — the post-`optim` standard error, the stored μ (unfloored) and the
  log-likelihood (floored μ) all match `fitNbinomGLMsOptim` exactly, including `ridge = λ/log(2)²`.
- **`deseq/dispersion.rs`** — `roughDisp`/`momentsDisp` initialisation and clamping, the `fitDisp`
  Armijo line search with `kappa_0`, the `|β|`/NaN abandonment rules, `noIncrease → alpha_init`,
  `dispGeneEstConv = iter < maxit & iter != 1`, the `fitDispGrid` fallback,
  `parametricDispersionFit` (including the 10-iteration limit and R's `glm.fit` Gamma/identity IRLS
  with `w = 1/μ`), `varLogDispEsts` (DESeq2 uses `>= 100·minDisp`, matching), `mad` with the 1.4826
  constant, `estimateDispersionsMAP` (`dispInit`, the prior, the grid fallback, `dispOutlier`, the
  `[minDisp, max(10,m)]` clamp).
- **`deseq/prior_table.rs`** — the m − p ≤ 3 simulation path matches DESeq2 exactly, including
  `brks <- -20:20/2` (which is `(-20:20)/2` in R, so the residual filter really is `(−10, 10)`),
  `hist()`'s right-closed bins with the 1e-7×width fuzz, the KL divergence with the `small` offset,
  `loess(span = 0.2)`, the 1000-point grid and `pmax(argmin, 0.25)`.
- **`deseq/pipeline.rs`** — the DESeq2 flow end to end: `dispGeneEst > 100·minDisp` (strict) vs
  `>= 100·minDisp` (non-strict) in the two different places DESeq2 uses them, the `dispPriorVar = 0.25`
  early-return path, `contrastAllZeroCharacter` vs `contrastAllZeroNumeric` (including the
  `all(contrast >= 0) | all(contrast <= 0)` short-circuit and the `X·|c|` sample selection), the
  two-group Cook's heuristic (`which.max` over **all** samples in 1.50.2 — the Rust matches; only
  devel 1.55 restricts it to `cooksEligible`), `nowZero` handling, the Cook's cutoff `qf(0.99, p,
  m−p)`, `nOrMoreInCell`, and the outlier replacement + refit.
- **`deseq/filter.rs`** — `quantile(type = 7)`, `p.adjust("BH")` and `independent_filtering` match
  R/DESeq2 (including the `max_rej <= 10` short-circuit and the 0.9/0.8 fallback chain). The
  `resid.len()` division at line 113 cannot divide by zero: that branch is only reached when
  `max_rej > 10`, which guarantees a non-empty `resid`.
- **`deseq/linalg.rs`** — Householder QR, `cholesky`, `inverse_spd`; **`deseq/smooth.rs`** —
  `lowest`/`clowess` vs R's `lowess.c`; **`deseq/special.rs`** — `lgamma`, `digamma`, `trigamma`,
  `pnorm_upper`, `dnbinom_mu_log`, `qf` (all within 1e-13 relative of R 4.5.3 per
  `tests/deseq_numeric.rs`).
- **`deseq/model_matrix.rs`** — R's term expansion, `:` before `*`, treatment contrasts, C-locale level
  order with the reference first, `make.names`, the `factor_level_vs_ref` renaming, and the
  hierarchical-design check. All `unwrap`s/`unreachable!()`s in this file are guarded by construction
  (verified: `levels` holds exactly the factor variables in `order`; `idx` looks up names that come
  from `design.terms()`; `groups` always has ≥ 1 element).
- **`qc.rs`** — `log_cpm`, the Pearson correlation, and `jacobi_eigen` (the
  `t = sign(θ)/(|θ|+√(θ²+1))` root, rotation = MᵀAM, sign fix, `max_by` over ≥ 3 samples).
- **`counts.rs`** — kallisto `est_counts` and salmon `NumReads` (not TPM) summed per gene and rounded
  once per gene; featureCounts takes the **last** column as the count and rejects a repeated `Geneid`;
  `Unassigned_Ambiguity` handling in `strand.rs`.
- **`design.rs`/`sheet.rs`/`de.rs`** — the formula grammar, `to_r()` rebuilding from validated names
  only (injection-safe), the R-reserved-name rejection, the `r_string` escaping of the generated R
  script.
- **`splice.rs`/`saf.rs`/`transcripts.rs`** — 1-based inclusive intervals throughout; the SAF rows and
  the HISAT2 splice sites (`left = prev_end − 1`, `right = next_start − 1`, both 0-based as HISAT2
  wants) and the `≤ 5`-bp junction rule of `hisat2_extract_splice_sites.py` are correct.
- **`toolcall.rs`** — argv-only construction, no shell strings; the comma-in-path check before HISAT2's
  comma-joined lane lists.

## Documented gaps (not bugs, but worth knowing)

- The port **errors** where DESeq2 silently falls back to a local dispersion fit
  (`pipeline.rs:128-133` → `DeseqError::Unsupported`). Datasets whose parametric trend fails are
  therefore not analysable by the Rust engine at all. This is a deliberate, documented decision
  (`deseq/mod.rs`, the design spec) and is covered by a fixture, but it is a real functional
  difference from the R engine.
- The `optim` fallback is a projected-BFGS minimiser, not R's `lbfgsb.c`. That divergence is inherent;
  M1 above shows it currently carries a second, avoidable one.

---

## Reviewer's verification of the two MEDIUM findings

Both MEDIUM findings were independently re-checked by the reviewer of this audit. **Both reproduce.**

### M1 confirmed against the DESeq2 source

Fetched `https://raw.githubusercontent.com/thelovelab/DESeq2/devel/R/fitNbinomGLMs.R` (the function
now lives in its own file, not `R/fit.R`). The `fitNbinomGLMsOptim` body is:

```r
large <- 30
for (row in rowsForOptim) {
  betaRow <- if (rowStable[row] & all(abs(betaMatrix[row,]) < large)) {
    betaMatrix[row,]
  } else {
    # beta_mat holds the natural log scale initial values,
    # convert to log2 scale used by objectiveFn
    log2(exp(1)) * beta_mat[row,]
  }
  ...
  objectiveFn <- function(p) {
    mu_row <- as.numeric(nf * 2^(x %*% p))
    ...
  }
  o <- optim(betaRow, objectiveFn, method="L-BFGS-B",lower=-large, upper=large)
```

and `betaMatrix <- log2(exp(1))*betaRes$beta_mat` in the caller — so `beta_mat` is the natural-log
IRLS result and `betaMatrix` is the same thing on the log2 scale. DESeq2's fallback start is
therefore **the IRLS estimate converted to log2**, which is exactly what the Rust does *not* do:
`glm.rs:214` passes `&beta0` (the least-squares start) and `glm.rs:230` uses it unconverted inside a
log2-scale objective. The doc comment at `glm.rs:221-223` is wrong on both counts. The `stable`
branch of the Rust (`row.beta_log2`) is correct.

Severity kept at MEDIUM: the objective is strictly concave, so a converged minimiser is
start-independent — the subagent measured \|Δβ\|/SE ≤ 2.8e-5 against R on the only fixture with
`optim` rows. The risk is convergence, not the answer.

### M2 confirmed and reproduced

`crates/qrnamap-core/src/deseq/model_matrix.rs:218` reads `for mask in 1u32..(1u32 << chunks.len())`.
Reproduced through the public API (`qrnamap_core::deseq::model_matrix::model_matrix`) with a probe
crate outside the repo, 6 samples, 32 numeric covariates joined by `*`:

```
debug build:
  thread 'main' panicked at crates/qrnamap-core/src/deseq/model_matrix.rs:218:27:
  attempt to shift left with overflow

release build:
  n= 32  OK  columns=1  first=Some("(Intercept)")
```

So the release build — which is what the CLI releases and the WASM package ship — returns **success**
with an intercept-only model matrix. The design is silently discarded.

Two corrections to the raw report, both of which *narrow* the reachability:

* `chunks.len()` counts the `*`-separated chunks of one `+`-group, **not** the variables. A
  `:`-joined group is a single chunk, so `v1:v2:...:v33` does **not** trigger the overflow — it
  produces one chunk of length 33, `1u32 << 1`, and is rejected later by the non-hierarchical-design
  check (`model_matrix.rs:118-131`). Only `*` chains reach k ≥ 32.
* The hierarchical-design check runs *after* `expand_terms` (`model_matrix.rs:118` vs `:201`), so it
  does not protect the overflow path.

The 2^k blow-up for k = 20…31 was also measured: with 20 `*`-joined covariates the release build was
still running after 10 minutes (see `../VERIFICATION.md`).

Given the release-build behaviour is a *successful* return with a silently wrong model, this is the
one finding in the core crate that could produce a plausible-but-wrong DE result. It still needs an
absurd design (32 `*`-joined covariates) to reach, so it is filed MEDIUM rather than HIGH — but the
fix is a bounds check and a `u64` mask, which is a ten-line change.
