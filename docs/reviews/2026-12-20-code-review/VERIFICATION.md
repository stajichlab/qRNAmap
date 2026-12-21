# Verification log

Every finding in `REVIEW.md` is tagged with how it was checked. This file holds the detail, so a
future reader can tell a reproduced bug from a code-reading inference from a claim taken on trust.

Legend: **[R]** reproduced with a command · **[C]** confirmed by reading the cited code · **[T]** taken
from a subagent audit, not independently checked · **[X]** REFUTED — do not act on it.

---

## Incident — the review folder was deleted mid-review, and recovered

**At 2026-12-21T02:08:09Z (18:08 local) the whole `bench/` directory of this repository was
deleted by another process, and this review folder with it.** Root cause, from the concurrent
Claude Code session's own transcript (`~/.claude/projects/-Users-jstajich-projects-qRNAmap/e437718b-95b2-4bbb-a584-6e0025869716.jsonl`):

```json
{"timestamp":"2026-12-21T02:08:09.858Z","name":"Bash",
 "input":{"command":"rm -rf bench && echo \"--- sizes now\" && du -sh . && echo \"--- largest remaining\" && du -sh .pixi .git validation site docs crates scripts assets 2>/…"}}
```

A disk-size cleanup in a second agent session working in the same checkout. It removed
`bench/` in one step, which took out:

* this review folder (`README.md`, `VERIFICATION.md`, `REVIEW.md`, `audits/01…04`), and
* **two pre-existing measurement folders that belong to the project, not to this review**:
  `bench/2026-11-26_de-afum/` (counts, DESeq2 results, a coldata table) and
  `bench/2026-11-26_prebuilt-s3/` (Chromium pre-built-index measurements and logs).

The two November folders are **not recoverable** — `bench/` is gitignored (`.gitignore:14`), so
they were never in git, and macOS emptied the Trash. They are listed here so the loss is on the
record rather than discovered later. Everything in them was reproducible from the scripts in
`scripts/` and `validation/`, but the *numbers* (the recorded measurements) are gone.

**Recovery.** The review files were rebuilt from the opencode session database
(`~/.local/share/opencode/opencode.db`, table `session_part`, the `write` tool inputs), which
preserves the exact bytes of every file written in the session. `audits/03-io-catalog-fetch-desktop.md`
came back from the copy the subagent left in the temp directory. The rebuilt files are byte-identical
to the originals except for the edits made after the incident.

**Permanent location:** To establish a single, durable source of truth, this review is tracked
under `docs/reviews/2026-12-20-code-review/` in git.

**Lesson for the project:** `bench/` is the documented home for one-off measurements
(`.gitignore:14`, "one-off measurements and runs (purgeable)"), and it is the right place for them —
but it is *not* a safe home for anything worth keeping, because a single `rm -rf bench` (or
`git clean -xdf`) takes it all. Two other things in the repo are in the same blast radius today:
`.pixi/` (the pixi tool environment) and `target/` (the Rust build cache).

## Reproduced end to end

### [R] Path traversal in `qrnamap ui` — `crates/qrnamap-cli/src/serve.rs:27-29, 42-51, 87-103`

Built the binary, ran `qrnamap ui --port 18099 --no-browser` in a scratch directory containing
`dist-site/` and a `secret.txt` one level above it:

```
$ curl -s --path-as-is "http://127.0.0.1:18099/../secret.txt"
TOP-SECRET-CONTENT
```

`target_path()` strips the leading `/` but never rejects `..`; `local_file()` does
`std::fs::read(Path::new("dist-site").join(path))` and `Path::join` does not normalise `..`.
`DistAssets::get` (the embedded-asset lookup) returns `None` for such a path, so the request always
falls through to the disk read. Independently reproduced by the CLI audit, which reached
`/../../../../../../../../etc/passwd`.

### [R] `qrnamap run --step all` destroys the previous run's results — `crates/qrnamap-cli/src/run.rs:812-822, 716, 679-690`

Tiny synthetic genome (2 kb) + GFF3 + 200 read pairs, kallisto 0.52.0:

```
$ qrnamap run --mode quant --reference genome.fna --gff genes.gff --samples sheet.tsv --out run1/ --step prepare
$ stat -f "%m %N" run1/.prepared run1/transcripts.kidx
1797817089 run1/.prepared
1797817089 run1/transcripts.kidx

$ qrnamap run --mode quant ... --out run1/ --step all
$ stat -f "%m %N" run1/.prepared run1/transcripts.kidx
1797817098 run1/.prepared        <- rebuilt
1797817098 run1/transcripts.kidx <- kallisto index rebuilt
```

And the damaging case — re-running after a *common* user error (wrong strandedness):

```
$ zstd -dc run1/s1.genecounts.tsv.zst        # the good result
gene	s1
gene1	151

$ qrnamap run --mode quant ... --out run1/ --step all --strandedness reverse
[~warn] Warning, zero reads pseudoaligned check your input files and index

$ ls run1/ | grep -E "genecounts|counts.tsv|mapping_summary"
(nothing)
```

The previously successful counts, matrix and mapping summary are gone, and the index was rebuilt
*before* the run failed. Call chain: `Step::All` → `prepare()` (`run.rs:812-822`) →
`remove_old_run_outputs()` (`run.rs:716`) → deletes the marker, the gene table, the mapping
summary, **every sample's count files**, the matrix and the DE files (`run.rs:679-690`).
`Step::All` never calls `check_prepared`, so the `.prepared` marker is ignored.

Pre-flight checks that *do* protect the counts: a missing FASTQ (`check_samples`) and a truncated
FASTQ (the FASTQ content check) are both caught before `prepare()` runs. The failure has to come
from the tool itself — wrong strandedness, OOM, a missing binary, a full disk — to destroy them.

### [R] The browser test suite never runs automatically — `.github/workflows/page-smoke.yml:9-24`

```
$ git ls-remote --heads origin | grep -c page-v1
0
```

`page-v1` no longer exists on the remote, and the same is true of `page.yml`,
`page-quant-memory.yml` and `page-genome-memory.yml`. The GitHub Actions history confirms it:

```
$ gh run list --workflow=page-smoke.yml --limit 100 --json event,createdAt
last push-triggered run : 2026-11-24
every run since         : workflow_dispatch (19 manual runs)
last push to origin/main: 2026-11-29
```

`pages.yml:6-15` deploys the site to `qrnamap.fungalgenomes.org` from `main`. `ci.yml` (the only
workflow with a `pull_request:` trigger) runs the Rust workspace tests, the wasm32 DESeq2 fixture
test, the vendor checksum check and the R dumper test — no browser test.

### [R] The WASM↔native parity check is hermetic-able — `crates/qrnamap-wasm/tests/parity.test.mjs`

The check exists and is not wired into CI. I built `pkg-node` and compared the WASM
`build_transcriptome` against `qrnamap transcripts` on an ~800-byte synthetic genome+GFF3 fixture:

```
fasta          MATCH
tx2gene        MATCH
genes_tsv      MATCH
gene_info_tsv  MATCH
```

So the test can be made hermetic with a committed fixture; it currently defaults to the HPCC path
`/bigdata/stajichlab/jstajich/projects/qRNAmap_data/spike0/fixtures` and hard-throws when
`QRNAMAP_REQUIRE_TOOLS=1`, which `ci.yml:11` sets.

### [R] The `expand_terms` shift overflow — panic in debug, silently wrong model in release

`crates/qrnamap-core/src/deseq/model_matrix.rs:218`

```rust
for mask in 1u32..(1u32 << chunks.len()) {
```

Reproduced through the public API with a throwaway probe crate outside the repo (path dependency on
`crates/qrnamap-core`), 6 samples, 32 numeric covariates joined by `*`:

```
$ OP='*' cargo run -- 32
thread 'main' (20983836) panicked at crates/qrnamap-core/src/deseq/model_matrix.rs:218:27:
attempt to shift left with overflow

$ OP='*' cargo run --release -- 32
n= 32  OK  columns=1  first=Some("(Intercept)")
```

The release build — what the CLI releases and the WASM package ship — returns `Ok` with an
intercept-only model matrix. The design is discarded without a warning.

Two corrections to the raw audit's reachability claim, both verified:

* `chunks.len()` counts the `*`-separated **chunks** of one `+`-group, not the variables. A
  `:`-joined group is a single chunk, so `v1:v2:...:v33` makes one chunk of length 33 and
  `1u32 << 1` — no overflow. It is instead rejected by the non-hierarchical-design check:

  ```
  n= 31  Err the interaction v1:v2:…:v31 without the term v2:v3:…:v31 needs a coding R chooses
               for non-hierarchical designs; the Rust port of DESeq2 does not do this yet
  ```

  Only `*` chains reach k ≥ 32.
* The hierarchical-design check runs *after* `expand_terms` (`model_matrix.rs:118` vs `:201`), so it
  does not protect the overflow path.

The 2^k blow-up was measured too, in the release build (6 samples, k numeric covariates joined by
`*`):

```
k=14  wall=1s
k=16  wall=10s
k=18  wall=186s
k=20  (killed after 13 minutes, still running)
```

Each extra `*` multiplies the cost by roughly 4–10× — the loop runs 2^k − 1 times and each
iteration does an O(|terms|) `terms.contains(&t)` scan over a growing `Vec<Vec<usize>>`, so the
cost is closer to 2^(2k) than 2^k. Extrapolating, k = 20 is ~10 hours, k = 24 is years. In the
browser build this wedges the worker thread indefinitely, with no way to cancel it.

### [R] The `optim` fallback start differs from DESeq2 in both the point and the scale

`crates/qrnamap-core/src/deseq/glm.rs:193-196`, `:212-216`, `:230`

Checked against the DESeq2 source rather than from memory. `fitNbinomGLMsOptim` now lives in its
own file, `R/fitNbinomGLMs.R`:

```
$ curl -s https://raw.githubusercontent.com/thelovelab/DESeq2/devel/R/fitNbinomGLMs.R
  large <- 30
  for (row in rowsForOptim) {
    betaRow <- if (rowStable[row] & all(abs(betaMatrix[row,]) < large)) {
      betaMatrix[row,]
    } else {
      # beta_mat holds the natural log scale initial values,
      # convert to log2 scale used by objectiveFn
      log2(exp(1)) * beta_mat[row,]
    }
    …
    objectiveFn <- function(p) {
      mu_row <- as.numeric(nf * 2^(x %*% p))
```

and in the caller `betaMatrix <- log2(exp(1))*betaRes$beta_mat`, so `beta_mat` is the **IRLS**
result on the natural-log scale and DESeq2's fallback start is **the IRLS estimate converted to
log2**.

The Rust passes `beta0` — the least-squares start `qr.solve(&ly)` with `ly = ln(y/sf + 0.1)` — and
uses it unconverted inside a log2-scale objective (`optim_objective` computes `μ = sf·2^(X·b)`).
Two divergences in one branch: the wrong estimator, and the wrong scale. The doc comment at
`glm.rs:221-223` is wrong on both counts.

The *stable* branch of the Rust (`row.beta_log2`) is correct. The numbers are also unaffected today:
the objective is strictly concave, so a converged minimiser is start-independent, and the core
audit measured \|Δβ\|/SE ≤ 2.8e-5 against R on the only fixture with `optim` rows
(`pasilla_type_condition`, `n_optim_rows = 5`).

### [R] The wasm32 DESeq2 port passes its own fixture suite

```
$ bash scripts/build-wasm-pkg.sh nodejs pkg-node && node --test crates/qrnamap-wasm/tests/deseq.test.mjs
ℹ tests 17   ℹ pass 17   ℹ fail 0
```

### [R] The page unit tests pass

```
$ node --test validation/browser-page/tests/units.test.mjs
ℹ tests 28   ℹ pass 28   ℹ fail 0
```

---

## Confirmed by reading the cited code

### [C] Align mode never validates the FASTQ files — `crates/qrnamap-cli/src/pipeline.rs:1729` vs `:1418-1419`

```rust
// quant
let staged = stage_reads(sample, true, true, &ctx.scratch, &mut guard)?;
let input_pairs = check_read_counts(sample, &staged.counts)?;   // <- validation runs

// align
let staged = stage_reads(sample, false, false, &ctx.scratch, &mut guard)?.sample;
//                      gzip_ok=false  validate=false            <- no check_read_counts() call
```

`stage_reads`'s third argument is `validate` (`pipeline.rs:749-762`); `check_read_counts`
(`pipeline.rs:801-825`) is what rejects an empty FASTQ (`NoReads`) and a mate-count mismatch
(`MateCountMismatch`). Neither runs on the align path. The regression test
`quant_and_run_quant_refuse_truncated_gz_and_short_mate` (`crates/qrnamap-cli/tests/run.rs:405`)
covers only the quant paths.

**Already known and deferred** — `docs/superpowers/execution/2026-11-19-qrnamap-cli-core-ledger.md:155`
records "plain align lanes still not validated" as an open minor. Still open in v0.2.0.

### [C] The `.prepared` marker does not stamp the sample sheet — `crates/qrnamap-cli/src/run.rs:584-596`

```rust
fn marker_inputs<'a>(mode, reference, gff, tx) -> Vec<(&'static str, &'a Path)> {
    let mut v = vec![("reference", reference), ("gff", gff)];
    if let (Mode::Quant, Some((fa, t2g))) = (mode, tx) {
        v.extend([("transcripts", fa), ("tx2gene", t2g)]);
    }
    v
}
```

The sheet determines which samples each SLURM array task processes (`task_slice`,
`run.rs:263-281`) and which samples the final matrix contains (`finish`, `run.rs:752-791`), but it
is not among the stamped inputs.

### [C] `qrnamap run` cannot use the Rust DESeq2 port — `crates/qrnamap-cli/src/run.rs:771-789`

```rust
let de = DeArgs { …, engine: Default::default(), };   // Engine::R, hard-coded
```

`RunArgs` has no `--engine` field. `required_tools(mode, quantifier, with_de)` (`run.rs:846`,
called at `run.rs:974`) adds `Rscript` whenever a contrast is given.

### [C] `qrnamap de` requires a `fastq1` column it never uses — `crates/qrnamap-core/src/sheet.rs:234`

`SampleSheet::parse` requires `sample` **and** `fastq1`; DESeq2 never touches a FASTQ path. The
project's own `validation/de/results/2026-11-29_phase7_lkh1/coldata.tsv` (sample + genotype only)
is rejected:

```
error: sample sheet coldata.tsv:
  required column "fastq1" is missing
```

The `--samples` help text (`crates/qrnamap-cli/src/main.rs:244-248`) does not mention the
requirement.

### [C] Desktop path traversal via `req.name` — `apps/desktop/src/lib.rs:790-796`

```rust
let out_dir = match req.out_dir {
    Some(ref d) => resolve_path_str(d, None).join(&req.name),
    None => std::env::temp_dir().join("qrnamap_quant").join(&req.name),
};
fs::create_dir_all(&out_dir)…
```

`req.name` is not validated in Rust; `Path::join` with an absolute argument replaces the base
entirely, and `..` walks out of it. The only name validation in the project is `is_sample_name` in
`crates/qrnamap-core/src/sheet.rs:119-123` (`[A-Za-z][A-Za-z0-9_.-]*`), applied to sheet rows, not to
the IPC payload. `req.out_dir` is unvalidated too.

### [C] The desktop scratch directory is shared and world-readable — `apps/desktop/src/lib.rs:429-433`

```rust
pub fn scratch_dir() -> Result<PathBuf, String> {
    let dir = std::env::temp_dir().join("qrnamap_desktop");
    fs::create_dir_all(&dir)…
    Ok(dir)
}
```

Fixed path, `create_dir_all` (mode `0777 & ~umask`, and it does not change the mode of an existing
directory), fixed file names (`transcripts.idx`, `transcripts.fa`). The same file already uses
`tempfile::TempDir` correctly elsewhere (`index_work_dir`, `apps/desktop/src/lib.rs:375-381`).

### [C] GFF3 continuation lines become phantom genes — `crates/qseq-io/src/gff.rs:343-413`

The parser has no notion of a continuation line: every line is a new feature. A continuation line
repeats columns 1–8 and continues column 9; it has no `ID`, so the duplicate-ID rule at `:418-478`
does not catch it and it becomes a second gene with the fallback label `gene@lineN`. The blast
radius today is bounded — the 205 catalog GFFs come from NCBI RefSeq, which puts all attributes on
one line (verified: the S. cerevisiae R64 GFF has 0 continuation lines out of 27,176) — but the CLI
accepts any GFF via `--gff`.

### [C] FASTA keeps inner whitespace as a base, and drops sequence before the first header — `crates/qseq-io/src/fasta.rs:7-19`

```rust
} else if let Some((_, seq)) = contigs.last_mut() {
    seq.extend(line.trim().bytes());     // trim() does not remove inner whitespace
}
```

`plus_base` (`crates/qrnamap-core/src/transcripts.rs:94-101`) maps every byte that is not an IUPAC
code to `N`, so a space becomes an `N` **and occupies a coordinate** — every base after it on that
contig is shifted by one. Sequence before the first `>` is dropped silently (the `else if let
Some((_, seq))` has no `else` branch).

### [C] The FASTQ parser accepts a mismatched quality length and a non-`+` separator — `crates/qseq-io/src/fastq.rs:53-73`

```rust
let seq = self.next_line("sequence")?;
self.next_line("+ line")?;      // read and discarded, never checked
self.next_line("quality")?;     // read and discarded, never compared to seq
```

No test in `crates/qseq-io/tests/readers.rs` covers either case.

### [C] `genome-fetch` has no download size cap and no checksum — `crates/genome-fetch/src/lib.rs:134-183`

```rust
let n = io::copy(&mut reader, &mut file)?;      // unbounded
...
if let Some(expected) = expected {
    if received != expected { return Err(FetchError::SizeMismatch { … }); }
}
```

The size check happens *after* the whole body is written, so it is a check, not a limit. Byte-length
equality is the only integrity test. FungiDB passes `expected = None`
(`crates/genome-fetch/src/fungidb.rs:215-221`), so there is no check at all on that path. The
desktop downloader in the same repository does it correctly
(`apps/desktop/src/download.rs:67-79` computes an MD5, `:159-165` verifies it before the rename,
`:61-64` restricts the URL to an https host allowlist).

### [C] The pre-built index artifacts are not checksum-verified — `site/analyze/genome.js:28, 340-352`

```js
const RELEASE_INDEX_URL = new URLSearchParams(location.search).get('index_base') || 'https://s3-west.nrp-nautilus.io/stajichlab/qRNAmap/indexes-v2';
```

The four artifacts are used as fetched. The integrity data already exists on the server
(`scripts/build-one-index.sh:81-85` writes `<accession>.sha256`;
`scripts/mirror-indexes-to-s3.sh:57, 73` regenerates and uploads `checksums.sha256`) but the page
never fetches it:

```
$ grep -n "sha256\|crypto.subtle\|digest(" site/analyze/*.js
(no output)
```

The vendored `kallisto.wasm` *is* hash-verified (`scripts/check-vendor.sh`, run in `ci.yml:23-26`
and again at `scripts/build-site.sh:46`) — the more security-relevant artifact is the one that is not
checked.

### [C] Latent DOM-XSS sinks, with the validation bypassed on the restore path — `site/analyze/results.js:288-289, 313, 682`

`escSvg` is defined at `results.js:12` and used by the heatmap (`:183`, `:187`, `:198`), the volcano
(`:425`, `:530`, `:537-540`) and the count table (`:758-769`). Four sites are the exception. Sample
names are constrained by `SampleSheet::parse` (`crates/qrnamap-core/src/sheet.rs:119-123`) and
`site/analyze/samples.js:453` validates before every run — **but the restore path skips it**
(`results.js:1311-1328`):

```js
app.state.samples = stored.samples;      // straight out of IndexedDB
displayResults();                        // no validate_sheet() in between
```

### [C] A failing `assemble_matrix` is uncaught — `site/analyze/results.js:1224, 1238-1242, 1288-1290`

```js
1224:  const assembled = JSON.parse(assemble_matrix(matrixPayload));   // <- not guarded
1239:    qcData = JSON.parse(qc(matrixTsv));                            // <- guarded
```

`assemble_matrix` is `Result<String, String>` (`crates/qrnamap-wasm/src/lib.rs:653`), so
wasm-bindgen throws; `displayResults()` is `async` and called without a `.catch()`.

### [C] The WASM crate uses two failure protocols — `crates/qrnamap-wasm/src/lib.rs:641-692`

Five exports throw a bare JS **string** (`Result<_, String>`); three return an `{ok:false}` envelope.
`crates/qrnamap-wasm/Cargo.toml:12-18` has no `js-sys`, so it cannot construct a JS `Error`.
Call sites already work around it: `site/analyze/quant.js:207`,
`site/analyze/results.js:1042`, `:1241`.

### [C] The SharedArrayBuffer streaming path is unreachable in production — `site/analyze/worker.js:241`

```js
const canStream = typeof SharedArrayBuffer !== 'undefined';
```

`SharedArrayBuffer` requires a cross-origin-isolated context. The project's own measurements:
`docs/browser/spike0.md:150` (isolation mode "none" fails in all three browsers with
`SharedArrayBuffer is not defined`) and `:209` (the deployed site sets no COOP/COEP/CORP header).
GitHub Pages cannot set response headers and the desktop app does not either
(`apps/desktop/tauri.conf.json` has `"csp": null`).

### [C] The desktop app has no CSP, no capability file, and the global Tauri API — `apps/desktop/tauri.conf.json:17-23`

```json
"app": {
    "withGlobalTauri": true,
    "windows": [],
    "security": { "csp": null }
}
```

`find . -name capabilities -type d` → nothing; the repository has no capability/ACL layer. The
command surface is listed at `apps/desktop/src/lib.rs:1089-1111`.

### [C] The core crate's public numerics API panics instead of returning errors

`crates/qrnamap-core/src/deseq/linalg.rs:25, 48, 65, 98, 145, 190`, `filter.rs:7, 14`,
`smooth.rs:13` — `assert!`/`assert_eq!` inside `pub` items. Inside the crate every one of them is
guarded (`check_model_matrix` rejects a rank-deficient model matrix before `Qr::new` is reached,
`model_matrix.rs:190` → `checks.rs:59-84`; `independent_filtering` always passes a non-empty
`base_mean` and probabilities in [0, 1]), so the crate's own paths are safe — a library caller is
not.

### [C] The embedded dispersion prior table is parsed with `.expect()` and unchecked indexing

`crates/qrnamap-core/src/deseq/prior_table.rs:12, 22-36` — `include_str!("prior_hist.tsv")` is
parsed at run time inside `disp_prior_var`, with `.expect("prior_hist.tsv: count")` and an
unchecked `f[4 + k]`. The table is generated by `validation/de/deseq2_prior_table.R`, so a
regeneration that writes one fewer column panics in the field rather than failing at build time.

### [C] The page never leaves the browser — confirmed

The only network calls in `site/` are downloads (NCBI FASTA/GFF3, the S3 pre-built indexes and test
sets, ENA FASTQ). No read bytes, counts, sample names or sheet contents are sent anywhere. The
landing page's privacy claim (`site/index.html:36`) is accurate — it is merely incomplete about
what is *stored* locally (IndexedDB, `site/persist.js:52-89`).

---

## REFUTED — do not act on these

### [X] "In All-reads mode the damaged-output retry can never succeed" (wasm/site audit, HIGH)

The claim was that `records` stays `0` on the second attempt, so `outputProblems()` always fails and
the retry always throws "kallisto wrote a damaged output twice".

`site/analyze/worker.js:367-368` declares the variable **outside** the attempt loop:

```js
let result;
let records = 0;          // <- declared before `for (let attempt = 1; attempt <= 2; attempt++)`
let firstProblems = null;
try {
  for (let attempt = 1; attempt <= 2; attempt++) {
    ...
    const counting = attempt === 1 ? Promise.all([...]) : Promise.resolve(null);
    ...
    if (counts) {
      ...
      records = c1.records;      // worker.js:402 — only on attempt 1
    }
    const problems = outputProblems(result, records, nTranscripts, unit);   // worker.js:404
```

There is no `records = 0` inside the loop body, so on attempt 2 `records` still holds the attempt-1
count — the correct value, since the files do not change between the two runs (comment at
`worker.js:383`). The retry path works. The other two quant branches recompute the count each
attempt (streaming: `nPairs = r1.records` at `worker.js:282`; non-streaming: `prepare()` re-runs at
`worker.js:327`), so all three branches are consistent. This was a scope misreading.

### [X] "The GFF model costs ~1.7× the annotation file in memory" — measurement not reproduced

The figure (84.7 MB RSS for a 52.0 MB *A. niger* GFF) is plausible and the mechanism is clear from
the code (every attribute is two owned `String`s in a `Vec` per feature, `crates/qseq-io/src/gff.rs:343-544`),
but I did not reproduce the measurement myself. Treat the number as indicative.

---

## Taken from a subagent audit, not independently checked

These come from `audits/03-io-catalog-fetch-desktop.md` and were verified by that audit with a
throwaway probe crate and by reading the `ureq` 2.12.1 and `tauri` 2.12.7 sources. I confirmed the
surrounding code but did not re-run their probes:

- FASTQ wrapped-record handling — the chunker cuts records by counting newlines
  (`crates/qseq-io/src/fastq.rs:122-134`), so a wrapped FASTQ is mis-parsed; the reader emits a
  truncated read before it errors (`:66-68`).
- `genome-fetch` sends no User-Agent, enforces no https, retries nothing
  (`crates/genome-fetch/src/ncbi.rs:1, 13, 39-50`).
- The desktop downloader checks the host allowlist only on the first URL and skips the MD5 check
  when no MD5 is given (`apps/desktop/src/download.rs:61-64, 103, 159-165`).
- `open_url` accepts any `http`/`https` URL including loopback
  (`apps/desktop/src/lib.rs:490-497`).
- `resolve_path` and `read_local_sample_sheet` are arbitrary-path read primitives exposed to the
  webview (`apps/desktop/src/lib.rs:1067-1086`, `:941-1022`).
- Unbounded gzip decompression of an index received from the webview
  (`apps/desktop/src/lib.rs:316-321`, `:682-687`).
- `genome-catalog::builtin()` panics on an invalid snapshot and re-parses ~1 MB of JSON on every
  call (`crates/genome-catalog/src/lib.rs:84-90`).
- The catalog's own `max_genome_size` (70 Mb) is dropped by the `Catalog` struct, leaving three
  independent size limits (50 Mb warning, 67.2 Mb page limit, 70 Mb catalog limit).
- The monthly catalog refresh opens its PR with `GITHUB_TOKEN`, so no CI runs on it
  (`.github/workflows/catalog-refresh.yml:6-8, 39-64`).

---

## Gates run

| Gate | Result |
|---|---|
| `cargo test --workspace` | 640 tests, 0 failures, 0 ignored |
| `cargo test -p qrnamap-core` | 20 suites, 0 failed (the DESeq2 port's own suites) |
| `cargo clippy --workspace --all-targets` | 6 library warnings, 0 errors |
| `cargo fmt --all --check` | 232 diff hunks — formatting drift, not a defect |
| `node --test crates/qrnamap-wasm/tests/deseq.test.mjs` | 17/17 pass |
| `node --test validation/browser-page/tests/units.test.mjs` | 28/28 pass |
| `cargo build -p qrnamap-cli` | clean |
| `cargo build --release --target wasm32-unknown-unknown -p qrnamap-wasm` | clean |
| `grep -rn "unsafe " crates/ apps/ --include="*.rs"` | 0 (one match is the word "unsafe" in a string) |
| `grep -rn "todo!\|unimplemented!\|FIXME" crates/ apps/ --include="*.rs"` | 0 |
| `grep -rn "#\[ignore" crates/ apps/ --include="*.rs"` | 0 |
