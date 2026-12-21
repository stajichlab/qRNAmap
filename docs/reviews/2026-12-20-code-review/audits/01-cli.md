# Raw audit — `qrnamap-cli` (crates/qrnamap-cli)

*Verbatim report from the subagent that audited this crate. For the consolidated, deduplicated and
re-verified version see `../REVIEW.md`; for the verification evidence see `../VERIFICATION.md`.*

**Scope:** `src/main.rs`, `src/pipeline.rs`, `src/run.rs`, `src/slurm.rs`, `src/io.rs`, `src/de.rs`,
`src/exec.rs`, `src/fetch_cmd.rs`, `src/serve.rs`, `src/lib.rs` + skim of `tests/`.
**Verification:** built with `cargo build -p qrnamap-cli`; ran the full suite (`cargo test -p qrnamap-cli`: 256 tests, all pass); reproduced findings 1, 3, 4 and 7 empirically against the built binary.

## Counts by severity

| Severity | Count |
|---|---|
| CRITICAL | 0 |
| HIGH | 1 |
| MEDIUM | 5 |
| LOW | 10 |
| Informational (verified-correct areas) | 6 |

---

## HIGH

### H1 — `qrnamap ui` serves arbitrary files from the filesystem (path traversal)

**File:** `crates/qrnamap-cli/src/serve.rs`, lines 27–29, 42–51, 87–103 (bind: 53–64)

```rust
// serve.rs:27
fn local_file(path: &str) -> Option<Vec<u8>> {
    std::fs::read(Path::new("dist-site").join(path)).ok()
}

// serve.rs:42
fn target_path(url: &str) -> String {
    let trimmed = url.trim_start_matches('/');
    if trimmed.is_empty() { "index.html".to_string() }
    else if trimmed.ends_with('/') { format!("{trimmed}index.html") }
    else { trimmed.to_string() }
}

// serve.rs:87 — the lookup chain
let file = DistAssets::get(&target_path)          // None for ".."
    .or_else(|| { ... })
    .or_else(|| local_file(&target_path))          // <-- reads from disk, no sanitising
```

**What is wrong:** `target_path` never rejects `..` components, and `local_file` joins the request path onto `dist-site/` and reads it. `Path::join` does not normalise `..`, so the OS resolves it. `DistAssets::get` (the embedded-asset lookup) returns `None` for such a path, so the request always falls through to the disk read. `request.url()` is the raw request target, so `..` reaches the handler verbatim.

**Verified (reproduced):**
```
$ curl -s --path-as-is "http://127.0.0.1:18123/../secret.txt"
SECRET-CANARY-12345
$ curl -s --path-as-is "http://127.0.0.1:18123/../../../../../../../../etc/passwd" | head -3
##
# User Database
#
```

**Why it matters:** any local process (or any user on a shared host) can read every file the invoking user can read — `~/.ssh/id_rsa`, `~/.aws/credentials`, `.netrc`, lab data — by walking up out of the CWD. `--host` makes it reachable from the network (`qrnamap ui --host 0.0.0.0`), and the server has no authentication. This is a "dev tool, local only" mitigation at best; the traversal makes it a file-disclosure primitive regardless.

**Concrete fix:** reject any request path whose components contain `..` (or that is not a normalised relative path) before any lookup, and canonicalise the resolved path and require it to stay under the asset root:

```rust
fn safe_target(url: &str) -> Option<String> {
    let trimmed = url.trim_start_matches('/');
    if trimmed.split('/').any(|c| c == ".." ) { return None; }
    let p = Path::new(trimmed);
    if p.is_absolute() || p.components().any(|c| matches!(c, std::path::Component::ParentDir)) {
        return None;
    }
    Some(trimmed.to_string())
}
```
Apply it to `target_path` (or at the top of the request loop) and return 400 for a rejected path. Add a regression test that requests `/../secret.txt` and expects a non-200.

---

## MEDIUM

### M1 — Align mode never validates the FASTQ files: an empty or mismatched-mate sample yields silently wrong counts

**File:** `crates/qrnamap-cli/src/pipeline.rs`, lines 1418–1419 (quant) vs. 1729 (align); helpers at 749–825

```rust
// pipeline.rs:1418 — quant mode
let staged = stage_reads(sample, true, true, &ctx.scratch, &mut guard)?;
let input_pairs = check_read_counts(sample, &staged.counts)?;   // <- validation runs

// pipeline.rs:1729 — align mode
let staged = stage_reads(sample, false, false, &ctx.scratch, &mut guard)?.sample;
//                          gzip_ok=false   validate=false        <- no check_read_counts() call
```

**What is wrong:** `stage_reads`'s third argument (`validate`) is `true` in quant mode and `false` in align mode, and `check_read_counts()` is never called on the align path. So in align mode:

* an **empty** FASTQ is not an error — HISAT2 aligns 0 reads and featureCounts writes an all-zero table (only a soft warning, `pipeline.rs:1775–1781`);
* **mate 1 and mate 2 with different record counts** are not an error — HISAT2 pairs them positionally and featureCounts (`-p --countReadPairs`) counts mis-paired fragments, producing plausible-looking but wrong counts.

Quant mode rejects both (`PipelineError::NoReads`, `PipelineError::MateCountMismatch`, `pipeline.rs:801–825`), and the integration test `quant_and_run_quant_refuse_truncated_gz_and_short_mate` (tests/run.rs:405) covers only the quant paths — the gap is consistent, not accidental in the code.

**Why it matters:** the align path is the mode used for the fungal genomes where strandedness/annotation matter most, and the failure is silent (a matrix is produced). The quant path's own comment calls this class of bug "C1: both used to exit 0 with partial counts".

**Concrete fix:** pass `validate = true` in `align_sample` (`pipeline.rs:1729`) and call `check_read_counts(sample, &staged.counts)?` before the HISAT2 call, exactly as `quant_sample` does. If the full-file read is too expensive for align mode, at minimum count only the mate files' record counts (still a full read, but no decompression copy) and fail with `MateCountMismatch`/`NoReads`.

---

### M2 — `run --step all` always re-runs the prepare step: it deletes every count file and rebuilds the index, even in an already-prepared directory

**File:** `crates/qrnamap-cli/src/run.rs`, lines 679–690 (`remove_old_run_outputs`), 702–750 (`prepare`), 812–822 (`Step::All`)

```rust
// run.rs:679
fn remove_old_run_outputs(out: &Path, sheet: &SampleSheet) -> Result<(), RunError> {
    remove_if_present(&out.join(PREPARED_MARKER))?;
    crate::pipeline::remove_old_genes_table(out)?;
    crate::pipeline::remove_old_mapping_summary(out)?;
    for s in &sheet.samples { remove_old_outputs(out, &s.name)?; }   // <- every sample's counts
    remove_if_present(&out.join("counts.tsv.zst"))?;
    ...
}

// run.rs:812
Step::All => {
    let (sheet, ctx) = prepare(args, &out, &scratch, warn)?;   // <- always re-prepares
    ...
}
```

**What is wrong:** `Step::All` calls `prepare()` unconditionally. `prepare()` deletes the marker, the gene table, the mapping summary, **every sample's counts**, the matrix and the DE files, then rebuilds the transcripts and the index. The `.prepared` marker is never consulted to decide whether the prepare work is already valid for these inputs.

**Verified (reproduced):**
```
$ qrnamap run ... --step prepare      # marker, index, transcripts written
$ stat -f "%m %N" run/.prepared run/transcripts.kidx run/transcripts.fa.zst
1797816484 run/.prepared ...           # prepare
$ qrnamap run ... --step all           # same inputs, one second later
$ stat -f "%m %N" run/.prepared run/transcripts.kidx run/transcripts.fa.zst
1797816485 run/.prepared ...           # rebuilt: prepare ran again
```

**Why it matters:** (a) a HISAT2 index build for a 50 Mb fungal genome takes tens of minutes to hours — `run --step all` after `run --step prepare` throws it away and repeats it; (b) `run --step all` after the SLURM array has finished **deletes the counts the array just produced** and starts the samples over; (c) after a failure at sample 40 of 100, a plain re-run recomputes samples 1–39. The README's `--step prepare/final` split exists precisely to avoid this, but `--step all` cannot cooperate with it.

**Concrete fix:** in `Step::All`, first try `check_prepared(&out, mode, quantifier, &inputs)`; if it succeeds, skip `prepare()` and reuse the existing index/context instead of deleting the sample outputs (only remove the outputs of the samples about to be re-run — `quant_sample`/`align_sample` already call `remove_old_outputs` per sample). Alternatively add an explicit `--resume` flag that means "keep counts that are newer than `.prepared` and skip them". At minimum, make `run --step all` refuse to clobber a prepared directory unless `--force` is given, with a message pointing at `--step prepare` / `--step final`.

---

### M3 — `qrnamap de` requires a `fastq1` column it never uses, and the help text does not say so

**File:** `crates/qrnamap-cli/src/de.rs`, lines 399–407; `crates/qrnamap-core/src/sheet.rs`, lines 234–241; help text `crates/qrnamap-cli/src/main.rs`, lines 243–248

```rust
// de.rs:399
let sheet_text = read_table(&args.samples)?;
let sheet = SampleSheet::parse(&sheet_text).map_err(|errs| { ... })?;

// sheet.rs:234
for req in ["sample", "fastq1"] {
    if !seen.contains(req) { errors.push(SheetError::MissingColumn(req.into())); }
}
```

```rust
// main.rs:244 — the documented contract
/// Sample sheet (TSV with a header row). Its covariate columns are the variables for
/// --design and --contrast. Factor values use only [A-Za-z0-9_.-]. A header `name:numeric`
/// makes a numeric column.
```

**What is wrong:** `de` reuses the full `SampleSheet` parser, which mandates `sample` **and** `fastq1` columns. DESeq2 never touches a FASTQ path; only the sample names and covariate values are used (`coldata_tsv`, `check_design`). The help text describes a sheet of "covariate columns", so the natural DE input (`sample` + `condition`) is rejected.

**Verified (reproduced):**
```
$ printf 'sample\tcondition\nc1\tcontrol\n...' > samples.tsv
$ qrnamap de --counts counts.tsv --samples samples.tsv --contrast condition,treated,control --engine rust --out de
error: sample sheet samples.tsv:
  required column "fastq1" is missing
```

**Why it matters:** a hard, confusing failure on a legitimate DE input; the error names a column the user was never told was needed and that has no meaning for this subcommand. (The page's own `samples.tsv` does contain `fastq1`, so the documented page workflow works — but a user with a counts matrix and a covariate table has no way to know a dummy FASTQ column is mandatory.)

**Concrete fix:** parse the DE sheet with a dedicated parser that requires only `sample` plus the covariate columns (e.g. `SampleSheet::parse_covariates`, or a `require_fastq: bool` flag on `SampleSheet::parse`), and keep the `fastq1` requirement for `quant`/`align`/`run`. At minimum, mention it in the `--samples` help text: "the sheet must have the `sample` and `fastq1` columns (the full tool sheet format)".

---

### M4 — No timeout and no cancellation for external tools; a killed parent orphans the child

**File:** `crates/qrnamap-cli/src/exec.rs`, lines 153–193 (and `de.rs` 458–469 for Rscript)

```rust
// exec.rs:162
let out = Command::new(&program)
    .args(&argv[1..])
    .current_dir(scratch)
    .stdin(Stdio::null())
    .stdout(Stdio::piped())
    .stderr(Stdio::piped())
    .output()          // <- blocks until the child exits; no deadline
    .map_err(|source| ExecError::Spawn { program: program.clone(), source })?;
```

**What is wrong:** `Command::output()` waits for the child indefinitely. There is no `--timeout`, no watchdog, and no `kill_on_drop` (that only applies to a retained `Child`). Consequences:

* A hung or pathologically slow tool (corrupt index, stalled NFS, a tool waiting on a lock) blocks the CLI forever; on SLURM the job burns its whole `--time` allocation instead of failing early.
* If the parent is killed with SIGKILL/SIGTERM (not SIGINT from a terminal, which reaches the whole foreground process group), the child is reparented to init and keeps running, still writing into the run directory and the scratch directory, while qrnamap's cleanup (the `ScratchGuard`/`Cleanup` destructors) never runs.

**Why it matters:** on a cluster this is the difference between "job fails in 5 minutes with a clear message" and "job hangs for 2 hours and leaves a half-written run directory behind".

**Concrete fix:** switch `run_call_stderr` to `Child` + a polling loop (`try_wait` with a sleep) and a deadline (`--timeout SECONDS`, default off or generous); on timeout, `child.kill()`, `child.wait()`, and return a new `ExecError::Timeout { program, seconds }` whose message names the tool and the limit. Install a SIGTERM/SIGINT handler that kills the child process group before exiting so the scratch cleanup runs. The same applies to the `Rscript` call in `de.rs:458`.

---

### M5 — The `.prepared` marker does not cover the sample sheet, so an edited sheet silently changes what the final step counts

**File:** `crates/qrnamap-cli/src/run.rs`, lines 347–393 (`write_prepared_marker`), 458–533 (`check_prepared`), 584–595 (`marker_inputs`)

```rust
// run.rs:584 — what the marker covers
fn marker_inputs<'a>(mode: Mode, reference: &'a Path, gff: &'a Path,
                     tx: Option<(&'a Path, &'a Path)>) -> Vec<(&'static str, &'a Path)> {
    let mut v = vec![("reference", reference), ("gff", gff)];
    if let (Mode::Quant, Some((fa, t2g))) = (mode, tx) {
        v.extend([("transcripts", fa), ("tx2gene", t2g)]);
    }
    v
}
```

**What is wrong:** the marker records the mode, quantifier, version and the stamps of the reference/GFF/transcripts/tx2gene — but not the **sample sheet**. Yet the sheet determines (a) which samples each SLURM array task processes (`task_slice`, `run.rs:263–281`, keyed on the sheet order) and (b) which samples the final matrix and DE step contain (`finish`, `run.rs:752–791`, reads `args.samples` again).

**Why it matters:** if the sheet is edited between `run --step prepare` and the array/final step — a very ordinary edit (fixing a FASTQ path, adding a replicate, renaming a sample) — the marker check still passes. The array task IDs then map to *different* samples than at prepare time, and `run --step final` builds the matrix from the new sheet while the count files on disk came from the old one. The loud failure modes (a renamed/added sample → `MissingCountFile`) are fine, but the dangerous case — the same sample names pointing at **different FASTQ files** — yields a matrix of counts computed from the old reads, with no warning, because `check_counts_not_stale` only compares mtimes against the marker.

**Concrete fix:** add the sheet to the marker as a fifth input role (it is already a file that can be stamped with `stamp("samples", path)`), include it in `marker_inputs`, and compare it in `check_prepared`. Because the sheet changes legitimately between `prepare` and `final` in some workflows, an alternative is a separate `.prepared.samples` stamp recorded at prepare time plus a `--allow-sheet-change` escape hatch.

---

## LOW

### L1 — `qrnamap run` cannot use the Rust DESeq2 port; `--contrast` always needs R
`main.rs:141–228` (the `Run` variant has no `--engine`), `run.rs:771–789`:
```rust
let de = DeArgs { …, engine: Default::default(), };   // Engine::R
```
`qrnamap de --engine rust` exists (main.rs:267–271), but `run --contrast` hard-codes R, and `run --slurm --contrast` therefore adds `Rscript` to the required tools (`run.rs:846–861`, `974`). A user without R cannot finish a `run` in one command, and the SLURM `final.sbatch` job dies on a node without R. *Fix:* add `--engine r|rust` to `run` (and to the SLURM plan's `run_args`), mirroring `de`.

### L2 — The SLURM scripts are written non-atomically
`slurm.rs:559–576` uses `fs::write` for the four scripts. A crash or a full disk leaves a half-written `samples.sbatch` that still looks executable. *Fix:* write to `<name>.partial` and rename, as `pipeline::Output` already does.

### L3 — The empty `qrnamap-<pid>` scratch directory leaks on every error path
`pipeline.rs:300–305` (`Scratch::cleanup` removes `<base>/qrnamap-<pid>` only if empty) is called only on the success path (`main.rs:791, 845, 1114`; `run.rs:824`), because the `?` operators return before it. Verified: three runs in one directory left three empty `qrnamap-<pid>` dirs behind (two of them from failed runs). On a login node with `$SCRATCH` set, these accumulate. *Fix:* wrap the scratch lifetime in a `Drop` guard that removes the pid directory (empty or not) — the existing `ScratchGuard` pattern in `pipeline.rs:308–317` already does this for sub-directories.

### L4 — `.prepared.partial` (and `splice_sites.txt.partial`, `genes.saf.partial`) are never cleaned
`run.rs:397–399` removes only `.prepared`; `pipeline.rs:1629–1632` writes `splice_sites.txt`/`genes.saf` through `write_output`, which leaves a `.partial` behind on failure, and no cleanup path removes them. Harmless (the next run truncates them) but it litters the run directory and makes `ls` output confusing. *Fix:* extend `remove_old_run_outputs` and `remove_prepared_marker` to the `.partial` names.

### L5 — The R engine drops R's stdout
`de.rs:458–473`: `out.stdout` is captured by `Command::output()` and never read; only `out.stderr` is forwarded via `forward_tail`. `DESeq(dds, quiet = TRUE)` suppresses most messages, so the practical loss is small, but any stdout output from a user-supplied `QRNAMAP_RSCRIPT` or a future script change is silently dropped. *Fix:* forward the stdout tail the same way as stderr.

### L6 — The R engine writes the result files directly, not through `.partial`
The generated script writes `paste0(args[3], ".results.csv")` etc. (core `de.rs:308–311`), so a failure midway through `write.csv` (disk full, killed R) leaves a truncated `.results.csv` that looks complete. The Rust engine does use `.partial` (`de.rs:563–565`). *Fix:* have the R script write to `<prefix>.results.csv.partial` and rename at the end, or write to a temp file and copy.

### L7 — Errors from the index build do not say which step failed
`pipeline.rs:1340–1350` and `1643–1646` build `PipelineError::Exec { sample: None, … }`, so the message is just `"'hisat2-build' failed (exit status: 1). stderr: …"` with no indication that this was the *index build* and not a sample. `pipeline.rs:1742–1745` compounds this with a fake path: `path: PathBuf::from("hisat2-align-s stderr")`. *Fix:* add a `stage` label to `PipelineError::Exec` ("index build", "alignment", "counting") and use the real file path for the HISAT2 stderr.

### L8 — `quant --reference` without `--task-id` is silently ignored
`main.rs:101–104` documents `--reference` as "With --task-id (required then)", but the non-task branch (`main.rs:772–784`) never reads `reference`. A user who passes `--reference` to a plain `quant` gets no warning and no effect. *Fix:* reject `--reference` when `--task-id` is absent, or state in the help that it is only used with `--task-id`.

### L9 — `qrnamap sheet --column` does not reject R reserved names
`main.rs:530–539` validates a column name as `[A-Za-z][A-Za-z0-9_.]*`, but `SampleSheet::parse` (core `sheet.rs:222–228`) additionally rejects R reserved words (`if`, `TRUE`, `NA`, `..1`, …). `qrnamap sheet --column if` therefore produces a sheet that qrnamap itself refuses. *Fix:* apply the same `is_r_reserved` check in `sheet_from_names`.

### L10 — README/CLI drift
* `README.md:366–386` (the run-directory file table) omits **`gene_info.tsv.zst`**, which `quant`, `align` and `run` really do write into the run directory (confirmed by `ls` of a run directory; `pipeline.rs:466–493`).
* `README.md:113` lists the reserved sample names but omits **`gene_info.tsv.zst`**, which `qrnamap-core/src/sheet.rs:339–358` does reserve.
* `README.md:33` says the Rust engine "writes `results.csv`, `normalized.csv` and `versions.txt`"; the real names are `<PREFIX>.results.csv`, `<PREFIX>.normalized.csv`, `<PREFIX>.versions.txt` (the CLI help at `main.rs:260–261` is correct).
* `README.md:243–244` says the other tool's index "stays on disk" after a quantifier switch — true for Salmon, but the kallisto branch of `prepare_quant` (`pipeline.rs:1344–1352`) does **not** remove a stale `transcripts.kidx` before rebuilding, unlike the Salmon branch (`pipeline.rs:1362–1372`), which explicitly removes the old index directory. A failed kallisto index build can therefore leave a stale/partial `transcripts.kidx` behind (it is not usable, because the marker is not written, but the README's wording implies the two tools behave alike).

---

## Areas checked and found correct (no findings)

1. **No shell injection anywhere.** Every external tool is started with `Command::new(program).args(&argv[1..])` (`exec.rs:162`, `de.rs:458`, `de.rs:202`) — no `sh -c`, no string interpolation into a shell. `qrnamap-core`'s builders emit argv lists only (`toolcall.rs`), FASTQ paths and sample names are never concatenated into a command string, and `hisat2-align-s` is used deliberately instead of the `hisat2` Perl wrapper, which *does* re-join its arguments into a shell string (`toolcall.rs:85–93`).
2. **SLURM script generation is injection-safe.** Every user-supplied value goes through `sh_quote` (`slurm.rs:158–163`), which refuses newlines/NUL and escapes `'`; `#SBATCH` values are validated by an allow-list (`check_sbatch_value`, `slurm.rs:185–197`); `%` and `\` in the run directory are refused (`slurm.rs:256–258`); `:` in a `--tool-path` directory is refused so it cannot inject a PATH entry (`slurm.rs:264–269`). The scripts contain no sample names or FASTQ paths (asserted by tests).
3. **R injection is prevented.** The generated R script holds no paths or user text: counts/coldata/prefix arrive as `commandArgs` (`core/de.rs:246–247`), design terms and contrast levels are restricted to `[A-Za-z0-9_.-]` and validated against the sheet's columns (`core/design.rs:48–100`), and all string literals are escaped by `r_string` (`core/de.rs:207–225`).
4. **Partial-file discipline is good.** `pipeline::Output` writes to `<path>.partial` and renames on success (`pipeline.rs:348–388`), and every consumer removes stale `.partial` files before a run (`remove_old_genes_table`, `remove_old_mapping_summary`, `remove_old_outputs` per sample, `run_matrix_with_genes`, `de::remove_old_outputs`).
5. **Stale-input protection is strong.** The `.prepared` marker records the canonical path, size and mtime of every input and compares them on every use (`run.rs:328–345`, `458–533`); the quantifier, mode and qrnamap version are recorded too; a run directory prepared with the other quantifier is refused; `check_counts_not_stale` refuses count files older than the marker.
6. **Error handling is otherwise careful.** No `unwrap`/`expect`/`panic!` outside `#[cfg(test)]` except one provably-safe `expect` (`run.rs:1019`, guarded by `is::<InputError>()`) and one infallible `Header::from_bytes` (`serve.rs:109`). Missing binaries produce `"cannot start 'kallisto': No such file or directory (os error 2) (is it on PATH?)"` (`exec.rs:43–45`); non-zero exits carry a bounded, ANSI-stripped 4 KiB stderr tail (`exec.rs:14`, `74–117`); `ExecError::MissingOutput` catches a tool that exits 0 without writing its declared output. Exit code is 1 for errors, 2 for clap usage errors.

---

## Note on the "parallel-quant" premise

There is **no thread pool, worker thread or `rayon` usage in `qrnamap-cli`**. The `parallel-quant` work (PR #26, `78e2a64`) is in the browser page (`site/analyze/worker.js`, Web Workers in JS), not in the CLI. The CLI is strictly sequential: `main.rs:785–790` and `run.rs:814–820` loop over the samples in sheet order, and every table is written in a deterministic order (sheet order for rows, `BTreeMap` for genes). So there is no worker-thread error propagation to review and no non-determinism — but this also means the CLI cannot use more than one core for quantification even when `--threads` is set (that value is passed to the tool, not used for sample-level parallelism). If sample-level parallelism is wanted in the CLI, the current sequential design would need a work queue with a bounded pool and a deterministic merge (e.g. collect per-sample results into a `BTreeMap` keyed by sample name before writing).
