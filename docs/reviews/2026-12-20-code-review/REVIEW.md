# Code review — qRNAmap

**Scope:** `crates/{qseq-io, genome-catalog, genome-fetch, qrnamap-core, qrnamap-cli, qrnamap-wasm}`,
`apps/desktop`, `site/`, `.github/workflows/`, `scripts/`. ~35k lines of Rust, ~6.5k lines of JS.

**Commit reviewed:** `fd862cb` ("release: v0.2.0 (beta)"), working tree clean except a pre-existing
untracked `assets/.DS_Store`.

**Verdict:** this is unusually well-engineered for a project of its size — zero `unsafe`, no
shell-string tool invocation, a DESeq2 port validated stage by stage against R, checksum-pinned
vendored binaries, and honest ledgers recording deferred defects. The findings below are mostly
about **process and coverage gaps**, not broken code, with five exceptions that can produce a wrong
or missing result (findings 1, 3, 4, 6 and 9).

**How to read this:** every item carries a verification tag — `[R]` reproduced end to end, `[C]`
confirmed by reading the cited code, `[T]` taken from a subagent audit. `VERIFICATION.md` has the
evidence. Two subagent findings were checked and **refuted**; they are listed there, not here.

**Totals:** 37 findings — 4 HIGH, 15 MEDIUM, 18 LOW, 0 CRITICAL.

---

## Summary

| # | Severity | Finding | Where | Verified |
|---|----------|---------|-------|----------|
| 1 | HIGH | `qrnamap run --step all` destroys the previous run's results and rebuilds the index | `qrnamap-cli/src/run.rs:812-822` | [R] |
| 2 | HIGH | The browser test suite never runs automatically | `.github/workflows/page-smoke.yml:9-24` | [R] |
| 3 | HIGH | Path traversal / arbitrary file read in `qrnamap ui` | `qrnamap-cli/src/serve.rs:27-51` | [R] |
| 4 | HIGH | Path traversal in the desktop quant command (`req.name`) | `apps/desktop/src/lib.rs:790-796` | [C] |
| 5 | MEDIUM | The WASM↔native parity check is in neither CI nor runnable as written | `qrnamap-wasm/tests/parity.test.mjs` | [R] |
| 6 | MEDIUM | Align mode never validates the FASTQ files | `qrnamap-cli/src/pipeline.rs:1729` | [C] |
| 7 | MEDIUM | The `.prepared` marker does not cover the sample sheet | `qrnamap-cli/src/run.rs:584-596` | [C] |
| 8 | MEDIUM | `qrnamap run` cannot use the Rust DESeq2 port | `qrnamap-cli/src/run.rs:771-789` | [C] |
| 9 | MEDIUM | `expand_terms` overflows a `u32` mask — panic in debug, **silently wrong model** in release | `qrnamap-core/src/deseq/model_matrix.rs:218` | [R] |
| 10 | MEDIUM | The `optim` fallback starts from the wrong point *and* the wrong scale vs DESeq2 | `qrnamap-core/src/deseq/glm.rs:212-230` | [R] |
| 11 | MEDIUM | GFF3 continuation lines become phantom genes | `qseq-io/src/gff.rs:343-413` | [C] |
| 12 | MEDIUM | FASTA keeps inner whitespace as a base — every later coordinate shifts | `qseq-io/src/fasta.rs:7-19` | [C] |
| 13 | MEDIUM | `genome-fetch` has no download size cap and treats size equality as integrity | `genome-fetch/src/lib.rs:134-183` | [C] |
| 14 | MEDIUM | The pre-built index artifacts are not checksum-verified | `site/analyze/genome.js:340-352` | [C] |
| 15 | MEDIUM | Latent DOM-XSS sinks; the restore path bypasses the validation that protects them | `site/analyze/results.js:288, 313, 682, 1311-1328` | [C] |
| 16 | MEDIUM | A failing `assemble_matrix` is uncaught — the results step renders nothing | `site/analyze/results.js:1224` | [C] |
| 17 | MEDIUM | The desktop scratch directory is shared, world-readable and uses fixed file names | `apps/desktop/src/lib.rs:429-433` | [C] |
| 18 | MEDIUM | No CSP, no capability file, and the global Tauri API in the desktop app | `apps/desktop/tauri.conf.json:17-23` | [C] |
| 19 | MEDIUM | FASTA sequence before the first header is dropped silently | `qseq-io/src/fasta.rs:7-19` | [C] |
| 20 | LOW | The FASTQ parser accepts a mismatched quality length and a non-`+` separator | `qseq-io/src/fastq.rs:53-73` | [C] |
| 21 | LOW | `qrnamap de` requires a `fastq1` column it never uses | `qrnamap-core/src/sheet.rs:234` | [C] |
| 22 | LOW | The `.prepared` marker trusts size + mtime, not content | `qrnamap-cli/src/run.rs:320-345` | [C] |
| 23 | LOW | No sample-level parallelism in the CLI | `qrnamap-cli/src/main.rs:785-790` | [C] |
| 24 | LOW | No subprocess timeout or cancellation for external tools | `qrnamap-cli/src/exec.rs:162` | [C] |
| 25 | LOW | The WASM crate uses two failure protocols; the throwing one throws a bare string | `qrnamap-wasm/src/lib.rs:641-692` | [C] |
| 26 | LOW | The SharedArrayBuffer streaming path is unreachable in every shipped configuration | `site/analyze/worker.js:241` | [C] |
| 27 | LOW | `build-site.sh` never rebuilds `pkg-web`, so a stale WASM package can ship | `scripts/build-site.sh:7` | [C] |
| 28 | LOW | `execute.mjs` is loaded without the cache-busting stamp | `site/vendor/kallisto/runtime/worker.mjs:1` | [C] |
| 29 | LOW | The landing page's privacy text does not mention what is stored locally | `site/index.html:36` | [C] |
| 30 | LOW | `open_url` launches any http(s) URL, including loopback | `apps/desktop/src/lib.rs:490-497` | [T] |
| 31 | LOW | The catalog refresh PR is opened with `GITHUB_TOKEN`, so CI never runs on it | `.github/workflows/catalog-refresh.yml:6-8` | [T] |
| 32 | LOW | No Rust test enforces the catalog invariants; the generator that does is not in CI | `genome-catalog/tests/catalog.rs` | [T] |
| 33 | LOW | CI enforces neither `cargo fmt --check` nor `cargo clippy` | `.github/workflows/ci.yml` | [C] |
| 34 | LOW | `cargo install tauri-cli --version '^2'` resolves a moving version | `.github/workflows/release.yml:131` | [C] |
| 35 | LOW | No `cargo audit` step in CI | `.github/workflows/ci.yml` | [C] |
| 36 | LOW | Public `qrnamap-core` numerics API panics on bad input instead of returning an error | `qrnamap-core/src/deseq/linalg.rs:25-190` | [C] |
| 37 | LOW | The embedded prior table is parsed with `.expect()` and unchecked indexing | `qrnamap-core/src/deseq/prior_table.rs:12-36` | [C] |

---

## HIGH

### 1. `qrnamap run --step all` destroys the previous run's results and rebuilds the index `[R]`

`crates/qrnamap-cli/src/run.rs:812-822` → `run.rs:716` → `run.rs:679-690`

```rust
// run.rs:812
Step::All => {
    let (sheet, ctx) = prepare(args, &out, &scratch, warn)?;   // always re-prepares
    ...
}

// run.rs:679
fn remove_old_run_outputs(out: &Path, sheet: &SampleSheet) -> Result<(), RunError> {
    remove_if_present(&out.join(PREPARED_MARKER))?;
    ...
    for s in &sheet.samples { remove_old_outputs(out, &s.name)?; }   // <- every sample's counts
    remove_if_present(&out.join("counts.tsv.zst"))?;
    ...
}
```

`Step::All` never calls `check_prepared`, so the `.prepared` marker is ignored. Every `--step all`
run deletes the marker, the gene table, the mapping summary, **every sample's count files**, the
matrix and the DE files, then rebuilds the transcripts and the index — even when the directory is
already validly prepared.

Reproduced (see `VERIFICATION.md`): after a successful run, `--step all` rebuilds the kallisto
index; and re-running after a *common* user error (wrong strandedness) leaves the run directory
with **no counts at all** — the previous successful result was deleted, and the index was rebuilt
before the run failed.

The pre-flight checks do protect the counts in some cases: a missing FASTQ (`check_samples`) and a
truncated FASTQ (the FASTQ content check) are both caught before `prepare()` runs. The failure has
to come from the tool itself — wrong strandedness, OOM, a missing binary, a full disk — to destroy
them, and wrong strandedness is one of the most common user errors.

`--step prepare` / `--step final` exist precisely so the expensive step happens once and the
samples are countable in parallel (`--task-id`, `--samples-per-task`). `--step all` silently
defeats that split: after a SLURM array finishes, `run --step all` deletes the counts the array
just produced and redoes everything serially.

**Fix.** In the `Step::All` arm, call `check_prepared(&out, args.mode, run_quantifier(args), &inputs)`
first; on success, reuse the existing index through `prepared_quant` / `prepared_align` and skip
`prepare()` entirely — the per-sample `remove_old_outputs` inside `quant_sample` / `align_sample`
already handles the samples being re-run. On failure, fall through to `prepare()`. A `--force`
flag should be the way to ask for the old behaviour.

This was **not** in the project's ledgers: `docs/superpowers/execution/` records the marker work
(R27) but nothing about `--step all` ignoring the marker.

### 2. The browser test suite never runs automatically `[R]`

`.github/workflows/page-smoke.yml:9-24` triggers on `push: branches: [page-v1]`. **That branch no
longer exists on the remote** (`git ls-remote --heads origin | grep -c page-v1` → 0), and the same
is true of `page.yml`, `page-quant-memory.yml` and `page-genome-memory.yml`.

The GitHub Actions history confirms it:

```
last push-triggered "Site smoke" run : 2026-11-24
every run since                      : workflow_dispatch (19 manual runs)
last push to origin/main             : 2026-11-29
```

So the whole browser half of the project — the Playwright smoke test in Chromium + Firefox, the
`genome/samples/results/testsets/sheet/sra/de-local/native-index` step tests, the link checker, the
page unit tests and the "page downloads through `qrnamap de` with DESeq2" test — is **manual-only**.
Meanwhile `pages.yml:6-15` deploys the site to `qrnamap.fungalgenomes.org` from `main`, and
`ci.yml` (the only workflow with a `pull_request:` trigger) runs only the Rust workspace tests, the
wasm32 DESeq2 fixture test, the vendor checksum check and the R dumper test.

Everything merged to `main` since 2026-11-24 — the whole `deseq2-phase7-*` series, the page's DESeq2
method, the parallel-quant feature, the v0.2.0 release — reached the public site with **no browser
test ever executed**.

**Fix.** One line each: in `page-smoke.yml`, replace `branches: [page-v1]` with `branches: [main]`
and add a `pull_request:` trigger with the same `paths:` filter. The suite already exists and
passes; it just needs to be wired to the branch that ships.

### 3. Path traversal / arbitrary file read in `qrnamap ui` `[R]`

`crates/qrnamap-cli/src/serve.rs:42-51` and `:27-29`

```rust
fn local_file(path: &str) -> Option<Vec<u8>> {
    std::fs::read(Path::new("dist-site").join(path)).ok()
}

fn target_path(url: &str) -> String {
    let trimmed = url.trim_start_matches('/');
    if trimmed.is_empty() { "index.html".to_string() }
    else if trimmed.ends_with('/') { format!("{trimmed}index.html") }
    else { trimmed.to_string() }
}
```

`target_path` strips the leading `/` but never rejects `..`; `local_file` joins the request path
onto `dist-site/` and reads it, and `Path::join` does not normalise `..`. `DistAssets::get` (the
embedded-asset lookup) returns `None` for such a path, so the request always falls through to the
disk read.

Reproduced against the built binary:

```
$ curl --path-as-is 'http://127.0.0.1:18099/../secret.txt'
TOP-SECRET-CONTENT
```

The CLI audit independently reached `/../../../../../../../../etc/passwd`. Any file the invoking
user can read is reachable. The server binds `127.0.0.1` by default, but `--host` is a documented
flag and there is no `Host`-header check, so a page in the same browser (or a DNS-rebinding page)
can reach it too.

**Fix.** In `target_path()`, reject any path whose components contain `..`, or canonicalise the
candidate and require it to stay under the asset root. The embedded-asset path is already safe —
only the disk fallback needs the guard. Return 400 for a rejected path and add a regression test.

### 4. Path traversal in the desktop quant command `[C]`

`apps/desktop/src/lib.rs:790-796`

```rust
let out_dir = match req.out_dir {
    Some(ref d) => resolve_path_str(d, None).join(&req.name),
    None => std::env::temp_dir().join("qrnamap_quant").join(&req.name),
};
fs::create_dir_all(&out_dir)…
```

`req.name` is not validated in Rust. `Path::join` replaces the base entirely when the argument is
absolute, and `..` walks out of it:

* `name = "/Users/victim/.config/app"` → `out_dir` becomes `/Users/victim/.config/app`;
* `name = "../../../../tmp/x"` → `out_dir` escapes the directory the user picked.

The directory is then created and used as kallisto's working directory, where kallisto writes
`abundance.tsv` and `run_info.json` (`:872-873`). `req.out_dir` is unvalidated too.

The only name validation in the project is `is_sample_name` in
`crates/qrnamap-core/src/sheet.rs:119-123` (`[A-Za-z][A-Za-z0-9_.-]*`), and it is applied to sheet
rows — not to the IPC payload. A direct `invoke('run_native_quant', { req: { name: '/abs/path', … } })`
bypasses it entirely.

**Fix.** Validate the name in Rust at the trust boundary, reusing `qrnamap_core`'s rule rather than
re-implementing it, and assert that the joined path canonicalises to somewhere under the base.
Reject `req.out_dir` values that are not inside a directory the user chose.

---

## MEDIUM

### 5. The WASM↔native parity check is in neither CI nor runnable as written `[R]`

`pixi.toml:52` defines `test-wasm` → `scripts/test-wasm.sh` →
`crates/qrnamap-wasm/tests/parity.test.mjs`, the check that the browser build and the CLI emit
byte-identical files. It is the project's central claim, and `.github/workflows/ci.yml:7-28` does
not run it.

Worse, it cannot run on GitHub Actions as written: `parity.test.mjs:20-25` defaults its fixtures to
`/bigdata/stajichlab/jstajich/projects/qRNAmap_data/spike0/fixtures` (an HPCC path) and **throws**
rather than skips when `QRNAMAP_REQUIRE_TOOLS=1`, which `ci.yml:11` sets.

I confirmed the check is hermetic-able: I built `pkg-node` and compared the WASM
`build_transcriptome` against `qrnamap transcripts` on an ~800-byte synthetic genome+GFF3 fixture —
`fasta`, `tx2gene`, `genes_tsv` and `gene_info_tsv` all matched byte for byte.

**Fix.** Commit that ~1 KB fixture under `crates/qrnamap-wasm/tests/data/` and point the test at
it, so `pixi run test-wasm` becomes a hermetic CI step. (The DESeq2 side already is —
`crates/qrnamap-wasm/tests/deseq.test.mjs` uses committed fixtures and runs in CI.)

### 6. Align mode never validates the FASTQ files `[C]`

`crates/qrnamap-cli/src/pipeline.rs:1729` (align) vs `:1418-1419` (quant)

```rust
// quant
let staged = stage_reads(sample, true, true, &ctx.scratch, &mut guard)?;
let input_pairs = check_read_counts(sample, &staged.counts)?;   // <- validation runs

// align
let staged = stage_reads(sample, false, false, &ctx.scratch, &mut guard)?.sample;
//                      gzip_ok=false  validate=false            <- no check_read_counts() call
```

`stage_reads`'s third argument is `validate` (`pipeline.rs:749-762`), and `check_read_counts`
(`pipeline.rs:801-825`) is what rejects an empty FASTQ (`NoReads`) and a mate-count mismatch
(`MateCountMismatch`). Neither runs on the align path, so in align mode:

* an **empty** FASTQ is not an error — HISAT2 aligns 0 reads and featureCounts writes an all-zero
  table (only a soft warning, `pipeline.rs:1775-1781`);
* **mismatched mate counts** are not an error — HISAT2 pairs positionally and featureCounts
  (`-p --countReadPairs`) counts mis-paired fragments, producing plausible-looking but wrong counts.

The regression test `quant_and_run_quant_refuse_truncated_gz_and_short_mate`
(`crates/qrnamap-cli/tests/run.rs:405`) covers only the quant paths.

**Already known and deferred** — `docs/superpowers/execution/2026-11-19-qrnamap-cli-core-ledger.md:155`
records "plain align lanes still not validated" as an open minor. It is flagged here because it is a
*silent wrong-answer* path, not a cosmetic one, and it is still open in v0.2.0.

**Fix.** Pass `validate = true` and call `check_read_counts(sample, &staged.counts)?` in
`align_sample`, exactly as `quant_sample` does.

### 7. The `.prepared` marker does not cover the sample sheet `[C]`

`crates/qrnamap-cli/src/run.rs:584-596`

```rust
fn marker_inputs<'a>(mode, reference, gff, tx) -> Vec<(&'static str, &'a Path)> {
    let mut v = vec![("reference", reference), ("gff", gff)];
    if let (Mode::Quant, Some((fa, t2g))) = (mode, tx) {
        v.extend([("transcripts", fa), ("tx2gene", t2g)]);
    }
    v
}
```

The marker stamps the reference, the GFF, the transcripts and tx2gene — but not the **sample
sheet**, which determines both which samples each SLURM array task processes (`task_slice`,
`run.rs:263-281`) and which samples the final matrix contains (`finish`, `run.rs:752-791`).

If the sheet is edited between `run --step prepare` and the array/final step — an ordinary edit,
e.g. repointing a sample at different FASTQ files — the marker check still passes. The array task
IDs then map to different samples than at prepare time, and `--step final` builds a matrix from the
new sheet over count files produced from the old one. The loud cases (a renamed or added sample →
`MissingCountFile`) are fine; the dangerous case is the same sample names pointing at *different*
reads, which produces a matrix with no warning.

**Fix.** Add the sheet to `marker_inputs` as a fifth role (`stamp("samples", path)` already
exists), or record a separate `.prepared.samples` stamp at prepare time with an
`--allow-sheet-change` escape hatch.

### 8. `qrnamap run` cannot use the Rust DESeq2 port `[C]`

`crates/qrnamap-cli/src/run.rs:771-789`

```rust
let de = DeArgs { …, engine: Default::default(), };   // Engine::R, hard-coded
```

`qrnamap de --engine rust` exists, but `RunArgs` has no `--engine` field, so `run --contrast`
always requires Rscript. `required_tools(mode, quantifier, with_de)` (`run.rs:846`, called at
`run.rs:974`) adds `Rscript` to the required tool list whenever a contrast is given, so a user
without R cannot finish a `run` in one command, and the generated SLURM `final.sbatch` dies on a
node without R.

**Fix.** Add `--engine r|rust` to `run` (and to the SLURM plan's `run_args`), mirroring `de`.

### 9. `expand_terms` overflows a `u32` mask — a panic in debug, a **silently wrong model** in release `[R]`

`crates/qrnamap-core/src/deseq/model_matrix.rs:218`

```rust
for chunks in groups {
    for mask in 1u32..(1u32 << chunks.len()) {     // <- line 218
        let mut t: Vec<usize> =
            chunks.iter().enumerate().filter(|(i, _)| mask & (1 << i) != 0).flat_map(|(_, c)| c.iter().copied()).collect();
        t.sort_unstable();
        t.dedup();
        if !terms.contains(&t) { terms.push(t); }
    }
}
```

`chunks.len()` is the number of `*`-separated chunks in one `+`-group. The mask is a `u32`, so a
group of 32 `*`-joined covariates shifts by 32.

Reproduced through the public API (`deseq::model_matrix::model_matrix`) with a probe crate outside
the repo — 6 samples, 32 numeric covariates joined by `*`:

```
debug build:
  thread 'main' panicked at crates/qrnamap-core/src/deseq/model_matrix.rs:218:27:
  attempt to shift left with overflow

release build:
  n= 32  OK  columns=1  first=Some("(Intercept)")
```

**The release build is the one that ships** — the CLI releases and the WASM package are both release
builds — and there it returns **success** with an intercept-only model matrix. The design is
silently discarded, and the DE fit proceeds on the wrong model with no error anywhere. This is the
one finding in the whole review that can turn a user-supplied design formula into a
plausible-but-wrong DE result without a single warning.

Two reachability corrections, both of which narrow it:

* `chunks.len()` counts `*`-separated **chunks**, not variables. A `:`-joined group is a *single*
  chunk, so `v1:v2:...:v33` does **not** overflow — it makes one chunk of 33, `1u32 << 1`, and is
  rejected later by the non-hierarchical-design check. Only `*` chains reach k ≥ 32.
* The hierarchical-design check (`model_matrix.rs:118-131`) runs *after* `expand_terms`
  (`:201`), so it does not protect this path.

For k = 20…31 the shift is legal and the loop runs 2^k − 1 times, each iteration doing an
O(|terms|) `contains` scan over a growing `Vec<Vec<usize>>`. Measured in the release build:
k = 14 → 1 s, k = 16 → 10 s, k = 18 → 186 s, k = 20 → still running after 13 minutes. The cost is
closer to 2^(2k) than 2^k, so k = 20 is hours and k = 24 is years. In the browser build that
wedges the worker thread indefinitely, with no way to cancel it.

**Fix.** Bound the expansion and use a `u64` mask; return an error instead of panicking:

```rust
let k = chunks.len();
if k >= 32 || (1u64 << k) > 4096 {
    return Err(DeseqError::Input(format!(
        "the design joins {k} factors with '*', which expands to too many model matrix columns; \
         split the design or use '+' for additive terms")));
}
for mask in 1u64..(1u64 << k) { … }
```

`expand_terms` must then return `Result<Vec<Vec<usize>>, DeseqError>` (it is a private helper, so
this is a local change). A column-count cap belongs in `model_matrix` too: `p` is the width of every
`p × p` Cholesky and of the IRLS `QR`, so a design that expands to thousands of columns is unusable
long before it is fatal.

### 10. The `optim` fallback starts from the wrong point *and* the wrong scale vs DESeq2 `[R]`

`crates/qrnamap-core/src/deseq/glm.rs:193-196`, `:212-216`, `:221-230`

```rust
let ly: Vec<f64> = (0..m).map(|j| (y[j] / sf[j] + 0.1).ln()).collect();
let beta0 = qr.solve(&ly);                                   // least squares, natural log
let f = fit_beta(y, x, sf, alpha[i], &beta0, &lambda, …);
...
if row.needs_optim {
    optim_row(row, y, x, sf, alpha[i], &beta0, stable)       // <- passes the LS start
}
...
// glm.rs:230 — the fallback start
if stable && row.beta_log2.iter().all(|b| b.abs() < large) { row.beta_log2.clone() } else { beta0.to_vec() };
```

DESeq2's `fitNbinomGLMsOptim` (fetched from `thelovelab/DESeq2@devel`, `R/fitNbinomGLMs.R`) does:

```r
betaRow <- if (rowStable[row] & all(abs(betaMatrix[row,]) < large)) {
  betaMatrix[row,]
} else {
  # beta_mat holds the natural log scale initial values,
  # convert to log2 scale used by objectiveFn
  log2(exp(1)) * beta_mat[row,]
}
```

with `betaMatrix <- log2(exp(1))*betaRes$beta_mat` in the caller — so `beta_mat` is the **IRLS**
result on the natural-log scale, and DESeq2's fallback start is **the IRLS estimate converted to
log2**.

The Rust diverges twice in the same branch: it starts from the **least-squares** estimate (a
different estimator) and it uses it **unconverted**, i.e. a natural-log value inside an objective
that expects log2 (`optim_objective` computes `μ = sf·2^(X·b)`). For a gene with ~100 normalised
counts the optimiser therefore starts at μ ≈ 24 instead of μ ≈ 100. The doc comment at
`glm.rs:221-223` ("else from the initial least-squares β (taken as log2, as DESeq2 does)") is wrong
on both counts. The *stable* branch (`row.beta_log2`) is correct.

**Why it does not corrupt results today.** The NB log-posterior with the ridge is strictly concave,
so a *converged* minimiser is start-independent. Measured on `pasilla_type_condition` (the only
fixture with `optim` rows): \|Δβ\|/SE ≤ 2.8e-5 against R, and on a synthetic separated group both
starts reach the same optimum (objective gap ≈ 1e-15). The risk is **convergence**, not the answer:
`minimize_box` returns `conv = false` when the Armijo line search fails after 60 halvings
(`optim.rs:41-43`), and `optim_row` only marks the row converged when `conv` is true
(`glm.rs:233-235`) — and the rows that reach `optim` are by construction the pathological ones
(separated groups, \|β\| > 30, non-positive variance).

**Fix.** Pass the IRLS result into `optim_row` and convert it exactly as DESeq2 does:

```rust
let beta_irls: Vec<f64> = f.beta.clone();                    // natural log, as fit_beta returns it
…
optim_row(row, y, x, sf, alpha[i], &beta_irls, stable)

let start: Vec<f64> = if stable && row.beta_log2.iter().all(|b| b.abs() < large) {
    row.beta_log2.clone()
} else {
    beta_irls.iter().map(|b| b * std::f64::consts::LOG2_E).collect()   // log2(e)·β, as DESeq2 does
};
```

This removes one of the two reasons the `optim` rows diverge from DESeq2 (the other is the
projected-BFGS minimiser standing in for R's L-BFGS-B, which is inherent).

### 11. GFF3 continuation lines become phantom genes `[C]`

`crates/qseq-io/src/gff.rs:343-413`

The parser has no notion of a continuation line: every line is a new feature. The GFF3
specification allows the ninth column (attributes) of a feature to be continued on following lines
that repeat columns 1–8. A continuation line has no `ID`, so it is not caught by the duplicate-ID
rule at `:418-478` ("first occurrence wins"), and it becomes a second gene with the fallback label
`gene@lineN`.

One GFF gene becomes two. The gene count is inflated, the gene table gains a row named `gene@lineN`,
and `tx2gene` / `gene_info.tsv` carry it. Nothing errors.

The blast radius is bounded today: the 205 catalog GFFs come from NCBI RefSeq, which puts all
attributes on one line (verified — the S. cerevisiae R64 GFF has 0 continuation lines out of
27,176). But the CLI accepts any GFF via `--gff`, and any other GFF3 source that wraps its
attributes gets silently wrong results.

**Fix.** Detect a continuation line (same columns 1–8 as the previous feature) and merge its
attributes into the previous feature. At minimum, reject a feature line with no `ID` that repeats
the coordinates of the previous feature, so the condition fails loudly.

### 12. FASTA keeps inner whitespace as a base — every later coordinate shifts `[C]`

`crates/qseq-io/src/fasta.rs:7-19`

```rust
} else if let Some((_, seq)) = contigs.last_mut() {
    seq.extend(line.trim().bytes());     // trim() does not remove inner whitespace
}
```

`trim()` removes leading and trailing whitespace but not whitespace in the middle of a line, so a
sequence line `ACGT ACGT` yields `ACGT ACGT` — with the space byte kept.

`plus_base` (`crates/qrnamap-core/src/transcripts.rs:94-101`) maps every byte that is not an IUPAC
code to `N`, so the space becomes an `N` **and occupies a coordinate**: every base after it on that
contig is shifted by one, and every transcript overlapping the contig gets a spurious `N` at the
wrong position.

**Fix.** Filter the sequence bytes explicitly:
`seq.extend(line.bytes().filter(|b| !b.is_ascii_whitespace()));`. Add a test.

### 13. `genome-fetch` has no download size cap and treats size equality as integrity `[C]`

`crates/genome-fetch/src/lib.rs:134-183`

```rust
let n = io::copy(&mut reader, &mut file)?;      // unbounded
...
if let Some(expected) = expected {
    if received != expected { return Err(FetchError::SizeMismatch { … }); }
}
```

The size check happens *after* the whole body has been written, so it is a check, not a limit — a
server that keeps streaming fills the user's disk before the check can fire. Byte-length equality
is the only integrity test: a body of exactly the right length but the wrong content (a
captive-portal login page padded to the catalog size, a CDN error page, a corrupted proxy) is
accepted and used as the genome. FungiDB passes `expected = None`
(`crates/genome-fetch/src/fungidb.rs:215-221`), so there is no check at all on that path.

The desktop downloader in the same repository already does this correctly —
`apps/desktop/src/download.rs:67-79` computes an MD5, `:159-165` verifies it before the rename, and
`:61-64` restricts the URL to an https host allowlist. The two download paths disagree, and the
weaker one is the one used for reference genomes.

**Fix.** Bound the copy with `reader.take(limit + 1)` and fail early; add an MD5 to the catalog
(`FileRef { md5: Option<String> }`) and verify it before the rename, mirroring
`apps/desktop/src/download.rs`.

### 14. The pre-built index artifacts are not checksum-verified `[C]`

`site/analyze/genome.js:28`, `:340-352`

The four artifacts (`<acc>.idx.gz`, `<acc>.tx2gene.tsv.gz`, `<acc>.gene_info.tsv.gz`,
`<acc>.genes.tsv.gz`) are downloaded from a third-party host and used directly. The integrity data
already exists: `scripts/build-one-index.sh:81-85` writes a `<accession>.sha256` per genome, and
`scripts/mirror-indexes-to-s3.sh:57` regenerates a complete `checksums.sha256` and uploads it next
to the artifacts (`:73`). The page never fetches it — `grep -n "sha256\|crypto.subtle\|digest("
site/analyze/*.js` returns nothing.

These bytes decide the counts. A wrong `tx2gene.tsv.gz` silently re-maps transcripts to genes and a
wrong `idx.gz` produces wrong or failed quantification, with no error anywhere — the opposite of the
"check every output" discipline the project applies to kallisto's own `abundance.tsv`. The origin is
also settable from the URL (`?index_base=`) with no restriction, while the NCBI downloads do get a
`checkUrl()`-style validation (`site/reference-panel.js:26-32`).

The vendored `kallisto.wasm` *is* hash-verified (`scripts/check-vendor.sh`, run in `ci.yml:23-26`
and again at `scripts/build-site.sh:46`) — the more security-relevant artifact is the one that is not
checked.

**Fix.** Fetch `checksums.sha256` (or `<accession>.sha256`) alongside the assets and verify with
`crypto.subtle.digest('SHA-256', bytes)` before the bytes are used; refuse the genome on a
mismatch. Restrict `?index_base=` the same way the NCBI URLs are restricted, or gate it behind a
measurement-only flag.

### 15. Latent DOM-XSS sinks; the restore path bypasses the validation that protects them `[C]`

`site/analyze/results.js:288-289`, `:313`, `:682` (helper at `:12-13`)

`escSvg` is defined at `results.js:12` and is used by the correlation heatmap (`:183`, `:187`,
`:198`), the volcano (`:425`, `:530`, `:537-540`) and the count table (`:758-769`). Four sites are
the exception, and the two SVG ones land in `innerHTML` at `results.js:890` and `:690`.

Today the values are constrained: `SampleSheet::parse` enforces sample names
`[A-Za-z][A-Za-z0-9_.-]*` (`crates/qrnamap-core/src/sheet.rs:119-123`) and factor values
`[A-Za-z0-9_.-]+` (`:160-164`), and `site/analyze/samples.js:453` runs that validation before every
run. **But the restore path skips it** — `results.js:1311-1328`:

```js
app.state.samples = stored.samples;      // straight out of IndexedDB
displayResults();                        // no validate_sheet() in between
```

So any name in the `qrnamap` IndexedDB store reaches the unescaped sinks. A same-origin script on
any of the site's other pages (`/`, `/sheet/`, `/sra/` — all served from the same origin) can write
such a payload once and have it execute on `/analyze/` on the next visit. It is not remotely
exploitable from the current code, but the only thing standing between an IndexedDB write and script
execution is a validation rule in another crate that this path does not call.

**Fix.** Use the helper that is already there — `escSvg(tip)`, `escSvg(s.sample)`, `escSvg(g)`,
`escSvg(s.name)` — and re-validate the restored samples with `validate_sheet` in `tryRestore()`
before `displayResults()`.

### 16. A failing `assemble_matrix` is uncaught — the results step renders nothing `[C]`

`site/analyze/results.js:1224`, `:1238-1242`, `:1288-1290`

```js
1224:  const assembled = JSON.parse(assemble_matrix(matrixPayload));   // <- not guarded
...
1239:    qcData = JSON.parse(qc(matrixTsv));                            // <- guarded
...
1288:  document.addEventListener('qrnamap:samples-done', () => {
1289:    displayResults();          // async, no .catch()
1290:  });
```

`assemble_matrix` is declared `Result<String, String>` (`crates/qrnamap-wasm/src/lib.rs:653`), so
wasm-bindgen **throws** on error. Any failure inside `assemble_matrix_native` — a duplicate sample
name (`lib.rs:201-203`), a count that is not a non-negative integer (`:210-212`), a gene label with a
tab or newline, or a WASM trap from memory exhaustion — becomes an unhandled promise rejection. The
browser logs it; the user sees the sample table with no results, no error banner and no explanation.

`assemble_matrix` is exactly the call that can fail on hostile or damaged input, and it is the one
call on that path without a handler.

**Fix.** Wrap it the same way `qc()` is wrapped and surface the message in the results panel.

### 17. The desktop scratch directory is shared, world-readable and uses fixed file names `[C]`

`apps/desktop/src/lib.rs:429-433`

```rust
pub fn scratch_dir() -> Result<PathBuf, String> {
    let dir = std::env::temp_dir().join("qrnamap_desktop");
    fs::create_dir_all(&dir)…
    Ok(dir)
}
```

The path is fixed (`$TMPDIR/qrnamap_desktop`), `create_dir_all` creates it with mode
`0777 & ~umask` (typically `0755`) and does not change the mode of a directory that already exists,
and the files inside it have fixed names (`transcripts.idx`, `transcripts.fa`).

On a shared machine another local user can create `/tmp/qrnamap_desktop` first, own it, and then
**read** the contents — `deseq2-<stamp>/` holds the user's DESeq2 output, counts and a copy of the
sample sheet — or **pre-place** `transcripts.idx` as a symlink, so the app's `File::create` truncates
and overwrites the symlink target.

The same file already uses the right pattern elsewhere: `index_work_dir` (`:375-381`) uses
`tempfile::TempDir`.

**Fix.** Create the scratch directory with `tempfile::TempDir` (already a dependency,
`apps/desktop/Cargo.toml:33`) or with `DirBuilder` + `mode(0o700)` and `create_new`, and give every
file a unique name. Never `File::create` onto a path in a directory another user can write to.

### 18. No CSP, no capability file, and the global Tauri API in the desktop app `[C]`

`apps/desktop/tauri.conf.json:17-23`

```json
"app": {
    "withGlobalTauri": true,
    "windows": [],
    "security": { "csp": null }
}
```

There is no `capabilities/` directory anywhere in the repository, so the project has no
capability/ACL layer at all. The command surface (`apps/desktop/src/lib.rs:1089-1111`) includes
`read_local_sample_sheet` (reads any local file that parses as TSV), `resolve_path` (existence and
size of any path), `run_native_quant` (writes files anywhere — see finding 4), `write_native_index` /
`prepare_native_index`, `open_url` and the `pick_*_dialog` commands.

**This is defence in depth, not a live exploit.** The site does escape correctly today
(`site/analyze/gene-links.js:44-45` has `escHtml`; the SRA page uses `textContent` throughout), but
the page also renders data derived from remote annotation files and from the user's own sheet. With
`csp: null`, a single missed escape anywhere in the site becomes local file read + local file write
+ arbitrary URL launch.

**Fix.** (1) Set a restrictive CSP naming only the origins the app uses. (2) Drop
`withGlobalTauri` — `site/analyze/tauri-bridge.js:9-15` already falls back to
`window.__TAURI_INTERNALS__.invoke`, which is always present. (3) Add
`apps/desktop/capabilities/main.json` with `core:default` so a future remote origin or plugin
command is denied by default rather than by accident.

### 19. FASTA sequence before the first header is dropped silently `[C]`

`crates/qseq-io/src/fasta.rs:7-19` — the `else if let Some((_, seq))` branch has no `else`, so
sequence that appears before the first `>` header is discarded with no error. A file whose header is
missing or mis-detected yields a *different, smaller* genome with no complaint.

**Fix.** Return `InvalidData` for sequence before the first header. Add a test.

---

## LOW

### 20. The FASTQ parser accepts a mismatched quality length and a non-`+` separator `[C]`

`crates/qseq-io/src/fastq.rs:53-73` — the `+` line is read and discarded without being checked, and
the quality line is read and discarded without being compared to the sequence length. A file whose
records are truncated or shifted by one line is detected only by luck, when the *next* record's
header happens to start with `@`. No test in `crates/qseq-io/tests/readers.rs` covers either case.

**Fix.** Check the separator (`line.starts_with('+')`) and require
`seq.trim().len() == qual.trim().len()`.

### 21. `qrnamap de` requires a `fastq1` column it never uses `[C]`

`crates/qrnamap-core/src/sheet.rs:234` — `SampleSheet::parse` requires `sample` **and** `fastq1`;
DESeq2 never touches a FASTQ path. The project's own
`validation/de/results/2026-11-29_phase7_lkh1/coldata.tsv` (sample + genotype only) is rejected with
`required column "fastq1" is missing`, and the `--samples` help text
(`crates/qrnamap-cli/src/main.rs:244-248`) does not mention the requirement.

**Fix.** Parse the DE sheet with a parser that requires only `sample` plus the covariate columns
(`SampleSheet::parse_covariates`, or a `require_fastq: bool` flag), keeping the `fastq1`
requirement for `quant`/`align`/`run`. At minimum, document it in the help text.

### 22. The `.prepared` marker trusts size + mtime, not content `[C]`

`crates/qrnamap-cli/src/run.rs:320-345` (stamp) and `:458-533` (check) record each input's canonical
path, byte length and mtime, and compare size and mtime only. An input edited to the same length
with its mtime preserved (`cp -p`, `rsync -t`, `touch -r`) passes the check, and `--step final` then
proceeds against an index built from *different* content — counts silently attributed to the wrong
genome model.

Already noted as deferred: `docs/superpowers/execution/2026-11-19-qrnamap-cli-core-ledger.md:136`
("same-size edit with preserved mtime passes").

**Fix.** Hash the inputs (BLAKE3 over the reference/GFF) and store the digest in the marker. For a
≤50 Mb genome this costs milliseconds against an index build measured in minutes.

### 23. No sample-level parallelism in the CLI `[C]`

`crates/qrnamap-cli/src/main.rs:785-790`, `:842-844` and `run.rs:814-820` loop over samples serially;
there is no `--jobs` flag and no thread pool, `rayon` or worker thread anywhere in the crate. Every
sample is a separate kallisto/salmon/HISAT2 invocation using `--threads N`, which is passed to the
tool, not used for sample-level parallelism.

The browser page already solves this — commit `2ce9146` ("count several samples at a time in the
page") runs up to N samples concurrently with a memory-aware auto limit. The CLI has no equivalent,
so on a 16-core node with `--threads 4` and 20 samples you get 20 sequential 4-thread runs instead
of ~4 waves of 4 concurrent runs. The SLURM path (`--samples-per-task`) exists to work around this.

**Fix.** Add `--jobs N` (default 1) and run samples in `std::thread::scope` with a bounded worker
pool, propagating the first error and keeping per-sample output order deterministic (collect into a
`BTreeMap` keyed by sample name before writing).

### 24. No subprocess timeout or cancellation for external tools `[C]`

`crates/qrnamap-cli/src/exec.rs:162` (kallisto/salmon/HISAT2/featureCounts) and
`crates/qrnamap-cli/src/de.rs:458` (Rscript) call `Command::output()`, which waits for the child
indefinitely. A hung tool blocks the CLI forever; on SLURM the job burns its whole `--time`
allocation instead of failing early. If the parent is killed with SIGTERM/SIGKILL (not SIGINT from
a terminal, which reaches the whole foreground process group), the child is reparented to init and
keeps running, writing into the run directory, while qrnamap's cleanup never runs.

**Fix.** Switch to `Child` + a polling loop with a deadline (`--timeout SECONDS`); on timeout,
`child.kill()`, `child.wait()`, and return an `ExecError::Timeout` naming the tool and the limit.
Install a SIGTERM/SIGINT handler that kills the child process group before exiting.

### 25. The WASM crate uses two failure protocols; the throwing one throws a bare string `[C]`

`crates/qrnamap-wasm/src/lib.rs:641-692` — five exports return `Result<_, String>` and therefore
throw a raw JS **string** (no `.message`, no `.stack`); three return a JSON envelope with `ok:false`
and never throw. `crates/qrnamap-wasm/Cargo.toml:12-18` has no `js-sys`, so it cannot construct a JS
`Error`.

Call sites already have to work around it, and each workaround is a place to get it wrong:
`site/analyze/quant.js:207` (`typeof error === 'string' ? … : error.message`),
`site/analyze/results.js:1042` and `:1241` (`error?.message || error`). A new call site that writes
`e.message` shows the user `undefined`. In the other direction, a caller that forgets to inspect
`ok` on `deseq` / `validate_sheet` / `group_fastq_names` will render `undefined` rows instead of an
error.

**Fix.** Add `js-sys` and change the five exports to `Result<_, js_sys::Error>` so a caught value is
a real `Error`; state the rule in the crate-level doc comment.

### 26. The SharedArrayBuffer streaming path is unreachable in every shipped configuration `[C]`

`site/analyze/worker.js:241` — `const canStream = typeof SharedArrayBuffer !== 'undefined';`.
`SharedArrayBuffer` is only exposed in a cross-origin-isolated context, and the project's own
measurements settle it: `docs/browser/spike0.md:150` (isolation mode "none" fails in all three
browsers with `SharedArrayBuffer is not defined`) and `:209` (the deployed site sets no COOP/COEP
header). GitHub Pages cannot set response headers and the desktop app does not either
(`tauri.conf.json` has `"csp": null`).

So the `canStream` branch (`worker.js:247-299`) and `site/analyze/stream-ring.js` (125 lines) never
execute. `docs/browser/page-v1-measurements.md:114` confirms the gap: "No streaming of reads into
kallisto was tested". Users are not harmed — the preview N limits were derived from the fallback
path — but ~190 lines of the most delicate code in the project are unexercised and unmeasured, and
the comments assert a property the shipped site does not have.

**Fix.** Either serve the site with COOP/COEP headers (the service-worker trick is already
prototyped in `validation/browser-spike0/isolation.mjs`) and re-run the measurements with isolation
on; or, if the fallback is the intended production path, delete `stream-ring.js` and the
`canStream` branch and move the "no unbounded growth" claim out of the comments.

### 27. `build-site.sh` never rebuilds `pkg-web`, so a stale WASM package can ship `[C]`

`scripts/build-site.sh:7` checks only that `pkg-web/` *exists*. The CI path is correct
(`pages.yml:37-38` runs `pixi run build-wasm-web` then `build-site.sh`), but the pixi `build-site`
task and the desktop app's `beforeBuildCommand` both run `build-site.sh` alone. The `__BUILD__`
stamp is computed *from* `pkg-web` (`:32-35`), so a stale package still produces a consistent-looking
stamp and the mismatch is invisible.

**Fix.** Make the site build depend on the package build (combine the two commands in the pixi task
and in `tauri.conf.json`), or record the source hash of `crates/` in `pkg-web/` at build time and
have `build-site.sh` refuse to run when it does not match.

### 28. `execute.mjs` is loaded without the cache-busting stamp `[C]`

`site/vendor/kallisto/runtime/worker.mjs:1` imports `./execute.mjs` relatively, and
`scripts/build-site.sh:39` excludes `dist-site/vendor/kallisto/*` from the stamp pass. GitHub Pages
serves with `cache-control: max-age=600` (the project's own header check,
`docs/browser/spike0.md:208`), so a browser can hold the previous `execute.mjs` for up to ten
minutes and pair it with a new `worker.mjs` after a deploy. The vendored files *can* change —
`scripts/check-vendor.sh` exists precisely because they do.

**Fix.** Stamp the vendored `*.mjs` files too, or thread the stamp in at load time.

### 29. The landing page's privacy text does not mention what is stored locally `[C]`

`site/index.html:36` says only that the reads do not leave the computer. That claim is **accurate** —
every network call in `site/` is a download, and no read bytes, counts, sample names or sheet
contents are ever sent. But the *derived* data — the full count matrix, per-gene counts, sample
names, covariate values and FASTQ file names — is written to the `qrnamap` IndexedDB database
(`site/persist.js:52-89`) and survives the tab, the browser restart and the OS logout on a shared
machine. There is a "Reset / Clear" button (`site/analyze/app.js:70-89`), but nothing tells the user
the data is there.

**Fix.** Extend the privacy sentence to say that the counts and sample names are saved in the
browser's own storage and removed by "Reset / Clear"; and add an explicit opt-out
("Do not save results in this browser") honoured by `site/persist.js:9-15`.

### 30–37. Smaller items

| # | Finding | Where |
|---|---|---|
| 30 | `open_url` accepts any `http`/`https` URL including loopback — a request-forgery primitive against whatever the browser can reach. | `apps/desktop/src/lib.rs:490-497` |
| 31 | The monthly catalog refresh opens its PR with `GITHUB_TOKEN`, so `pull_request` workflows never run on it — the automated change to two large data files reaches a human with an empty check list. | `.github/workflows/catalog-refresh.yml:6-8, 39-64` |
| 32 | No Rust test enforces the catalog invariants (unique accessions, https URLs, non-zero bytes, name == URL basename). The data is correct today, but nothing keeps it that way. | `crates/genome-catalog/tests/catalog.rs` |
| 33 | CI enforces neither `cargo fmt --check` (232 diff hunks today) nor `cargo clippy` (6 lib warnings). | `.github/workflows/ci.yml` |
| 34 | `cargo install tauri-cli --version '^2' --locked` resolves a moving version; `--locked` pins tauri-cli's dependencies, not tauri-cli. | `.github/workflows/release.yml:131` |
| 35 | No `cargo audit` step in CI. The root lockfile is 148 packages and the desktop workspace 538. | `.github/workflows/ci.yml` |
| 36 | `qrnamap-core`'s public numerics API panics on bad input instead of returning an error: `Mat::from_rows` with ragged rows, `Mat::matmul`/`matvec` with mismatched shapes, `Qr::new` with more columns than rows, `cholesky` on a non-square matrix, `quantile7` on an empty slice, `lowess` with mismatched lengths. Inside the crate every one of these is guarded; a library caller gets a panic instead of a `DeseqError`. In the WASM build a panic aborts the worker instead of surfacing an error to the page. | `qrnamap-core/src/deseq/linalg.rs:25, 48, 65, 98, 145, 190`, `filter.rs:7, 14`, `smooth.rs:13` |
| 37 | The dispersion prior table is embedded with `include_str!` and parsed at run time with `.expect()` and unchecked `f[4 + k]` indexing — a regenerated or hand-edited `prior_hist.tsv` with one fewer column panics in the field, on the first DE run that takes the `m − p ≤ 3` path, instead of failing at build time. | `qrnamap-core/src/deseq/prior_table.rs:12, 22-36` |

---

## What is done well — worth keeping

- **No shell strings, ever.** `crates/qrnamap-core/src/toolcall.rs` builds argv lists and
  `crates/qrnamap-cli/src/exec.rs:162` runs `Command::new(program).args(...)` — a space, quote or `$`
  in a path is never interpreted. The comment at `toolcall.rs:86-90` explains *why* `hisat2-align-s`
  is used instead of the `hisat2` Perl wrapper (the wrapper joins args into a string and runs it
  through `system()`), which is exactly the kind of detail most projects get wrong.
- **No R injection.** `crates/qrnamap-core/src/de.rs` documents the contract and honours it: paths
  arrive via `commandArgs`, the design formula is parsed by a strict grammar
  (`design.rs:48-99`) and *rebuilt* from validated parts by `to_r()`, and levels are written as
  escaped R literals.
- **The DESeq2 port is genuinely validated.** `crates/qrnamap-core/src/deseq/mod.rs:1-29` documents
  which R function each Rust module mirrors. `crates/qrnamap-core/tests/data/deseq/` holds
  R-generated fixtures for every stage; `crates/qrnamap-wasm/tests/deseq.test.mjs` repeats the whole
  thing under wasm32 (17/17 pass). On full real datasets the Rust engine matches R within the
  design's tolerances (`validation/de/results/2026-11-28_phase7_full/engines.tsv`: 0 discordant
  `padj<0.05` calls across afum, pasilla and yeast) at 20–50× the speed and ~1/40 the memory.
- **Supply-chain hygiene is above average.** The vendored `kallisto.wasm` is checksum-pinned in
  `site/vendor/kallisto/PROVENANCE.md` and verified in CI by `scripts/check-vendor.sh`, which also
  rejects symlinks, extra files and duplicate rows. `wasm-bindgen` is pinned exactly in both
  `Cargo.toml` and `pixi.toml`, and `scripts/build-wasm-pkg.sh:10-15` fails loudly if the CLI and
  the lockfile disagree.
- **Honest engineering records.** `docs/superpowers/execution/*.md` record every ruling, every
  deferred defect and the cost of each decision — including the R36 parking of a README overclaim
  rather than quietly fixing it. That ledger is why findings 6, 7 and 22 can be labelled "already
  known" rather than "new".
- **Zero `unsafe`**, no `todo!`/`unimplemented!`, no ignored tests, and a clean `cargo clippy` modulo
  6 pedantic lints.
- **The privacy claim holds.** Verified: the only network calls in `site/` are downloads; no read
  bytes, counts or sample names leave the browser.

---

## Suggested order

1. **Finding 2** — one line, re-enables the entire browser suite. Highest leverage per unit of work.
2. **Finding 1** — the `run --step all` data loss. Small fix, real data loss today.
3. **Findings 3 and 4** — one guard each, closes an arbitrary file read in the CLI and the desktop
   app.
4. **Finding 5** — commit a ~1 KB fixture and wire `pixi run test-wasm` into CI.
5. **Findings 6, 7, 8** — the CLI correctness cluster: align validation, the sheet stamp, `--engine`.
6. **Findings 9 and 10** — the DE-port cluster: the `expand_terms` shift overflow (a panic in
   debug, a silently wrong model in release) and the `optim` fallback start.
7. **Findings 11, 12, 13, 14** — the input-integrity cluster: GFF continuations, FASTA whitespace,
   download caps, index checksums.
8. **Findings 15–19** — the page and desktop hardening cluster.
9. **The LOW items**, opportunistically.

---

---

*All six workspace crates, `apps/desktop`, `site/` and the CI workflows have now been audited.
The `crates/qrnamap-core` (DESeq2 port) audit landed last and contributed findings 9 and 10 above
plus two LOW items; its raw report is `audits/04-core.md`. The core audit found **no CRITICAL and
no HIGH** issue in the numerics — the DESeq2 port is the best-tested part of the project — but the
two MEDIUM items are worth fixing because the second one can produce a silently wrong model in a
release build.*
