# Raw audit — `qrnamap-wasm` crate and the browser front end

*Verbatim report from the subagent that audited this area. For the consolidated, deduplicated and
re-verified version see `../REVIEW.md`; for the verification evidence see `../VERIFICATION.md`.*

> **Note added after verification:** the HIGH finding below (H1) was **checked and refuted** — see
> `../VERIFICATION.md`, "[X] In All-reads mode the damaged-output retry can never succeed". The
> variable `records` is declared *outside* the attempt loop, so it keeps the attempt-1 value on
> attempt 2 and the retry path works. It is kept here verbatim for the record; do not act on it.

**Scope reviewed:** `crates/qrnamap-wasm/src/lib.rs`, `crates/qrnamap-wasm/tests/native.rs`, `crates/qrnamap-wasm/Cargo.toml`, `site/analyze/*` (worker, prep, fastq, stream-ring, quant, results, samples, genome, de-*, testsets, sheet, tauri-bridge, PROTOCOL.md), `site/persist.js`, `site/gz.js`, `site/reference-panel.js`, `site/index.html`, `scripts/build-{site,wasm-pkg}.sh`, `scripts/{build,check}-index-wasm.mjs`, `scripts/mirror-indexes-to-s3.sh`, `scripts/check-vendor.sh`, `pixi.toml`, `Cargo.lock`, `.github/workflows/{ci,pages}.yml`, `apps/desktop/tauri.conf.json`, and the project's own measurement docs (`docs/browser/spike0.md`, `docs/browser/page-v1-measurements.md`).

### Severity counts

| Severity | Count |
|---|---|
| CRITICAL | 0 |
| HIGH | 1 |
| MEDIUM | 7 |
| LOW | 5 |
| **Total** | **13** |

No repo files were modified.

---

## HIGH

### H1 — In "All reads" mode the damaged-output retry can never succeed; every retry fails with a false diagnosis
**File:** `site/analyze/worker.js`, lines 366–404 (helper at 188–193)

```js
366:  let result;
367:  let records = 0;
...
383:      // The count is needed once: the files do not change between the two runs (a change is caught by n_processed).
384:      const counting = attempt === 1
385:        ? Promise.all([mate1, mate2].map((file, i) => file && countRecords(file, `Mate ${i + 1} of sample ${name} (${file.name})`, {
386:          signal: local.signal, onRecords: (n) => { counted[i] = n; report(); },
387:        })))
388:        : Promise.resolve(null);
...
395:      if (counts) {
...
402:        records = c1.records;
403:      }
404:      const problems = outputProblems(result, records, nTranscripts, unit);
405:      if (!problems.length) break;
```

**What is wrong.** `records` is only assigned inside `if (counts)`, and `counts` is `null` on attempt 2 (line 388). So on the second attempt `records` is still `0`, and `outputProblems(result, 0, …)` compares `result.info.n_processed !== 0`:

```js
191:  if (result.info.n_processed !== nPairs) problems.push(`kallisto processed ${fmt(result.info.n_processed)} ${unit}, but the page gave it ${fmt(nPairs)}`);
```

`n_processed` is the real read/fragment count (> 0), so the check *always* fails on attempt 2, `problems.length` is never 0, and the loop reaches line 406–409 and throws `StepError('output', "kallisto wrote a damaged output twice …")` — even when the second output was perfectly fine.

The other two quant paths are correct: the streaming branch recomputes `nPairs = r1.records` on every attempt (worker.js:282), and the non-streaming branch re-runs `prepare()` (worker.js:327). Only `quantAllReads` is affected.

**Why it matters.** The second run exists for one reason: `docs/browser/page-v1-measurements.md:40` — "Firefox wrote a damaged `abundance.tsv` in 4 of 130 kallisto runs (about 3%), with no error". The retry was mandated by that measurement ("check each `abundance.tsv`, and re-run the sample once when the check fails", line 42–43). In "All reads" mode the recovery path is dead, so a transient, engine-specific kallisto output fault becomes a hard sample failure with a message that blames kallisto for writing damage twice — which is not what happened. The user loses recoverable counts and is sent to the CLI for no reason.

**Concrete fix.** Carry the record count from attempt 1 into attempt 2 instead of resetting it, e.g.

```js
let records = 0;          // hoisted above the loop, never reset
...
      if (counts) { ... records = c1.records; }
      // attempt 2: reuse the count from attempt 1 (the files do not change between runs)
      const problems = outputProblems(result, records, nTranscripts, unit);
```

and keep `records` from attempt 1 when `counts` is `null`. A regression test should drive `quantAllReads` with a deliberately damaged first `abundance.tsv` and assert that the second run's good output is accepted.

---

## MEDIUM

### M1 — The entire SharedArrayBuffer streaming/backpressure path is unreachable in every shipped configuration and has never been measured
**Files:** `site/analyze/worker.js:241`, `site/analyze/stream-ring.js` (all 125 lines), `site/analyze/fastq.js:132–160` (`streamFastqRecords`)

```js
241:  const canStream = typeof SharedArrayBuffer !== 'undefined';
```

**What is wrong.** `SharedArrayBuffer` is only exposed in a cross-origin-isolated context. The project's own measurements settle this:

- `docs/browser/spike0.md:150` — isolation mode `none` (no headers): "error in all 3 browsers (`SharedArrayBuffer is not defined`)"; `docs/browser/spike0.md:159-160`: "The failure comes from the missing `SharedArrayBuffer` global."
- `docs/browser/spike0.md:207-209` — a live header check of the deployed site: `curl -sI https://qrnamap.fungalgenomes.org/` returned "no `cross-origin-opener-policy`, `cross-origin-embedder-policy` or `cross-origin-resource-policy` header".

GitHub Pages (`.github/workflows/pages.yml`) cannot set response headers, and the desktop app does not either: `apps/desktop/tauri.conf.json` has `"csp": null` and no COOP/COEP configuration, and `apps/desktop/src/` contains no header code. So `canStream` is `false` in the deployed site *and* in the desktop app, and the whole `canStream` branch (worker.js:247–299) plus `stream-ring.js` never executes. `docs/browser/page-v1-measurements.md:114` confirms the gap: "No streaming of reads into kallisto was tested", and the harness "sends no isolation headers" (line 66).

**Why it matters.** The ring buffer is the design's answer to "bounded memory, no unbounded growth" (`stream-ring.js:1-2`). In production the page always takes the fallback path, where the preview reads exist about three times in memory (page array → worker message clone → MEMFS; `docs/browser/page-v1-measurements.md:102-111`). The N limits in `preview-limit.js` were derived from that fallback path, so users are not harmed today — but ~190 lines of the most delicate code in the project (lock-free ring buffer, `Atomics.wait`/`waitAsync`, abort/EOF signalling) are unexercised and unmeasured, and the code comments assert a property the shipped site does not have.

**Concrete fix.** Pick one and make it explicit:
- Serve the site with COOP/COEP headers (a small proxy/CDN in front of the bucket, or the service-worker trick already prototyped in `validation/browser-spike0/isolation.mjs`) and re-run the quant measurements with isolation on, so the ring-buffer path has numbers behind it; or
- if the fallback is the intended production path, delete `stream-ring.js` and the `canStream` branch and move the "no unbounded growth" claim out of the comments, so the code matches the measurements.

Either way, add a CI job that loads `/analyze/` with the isolation headers and exercises the streaming branch, otherwise the two paths will keep drifting.

### M2 — `assemble_matrix` and `qc` run on the page's main thread, with a JSON-in/JSON-out WASM API that multiplies memory
**Files:** `site/analyze/results.js:1220–1242`; `crates/qrnamap-wasm/src/lib.rs:179–225`, `231–266`; `crates/qrnamap-core/src/qc.rs:116–118`

```js
1220:    const matrixPayload = JSON.stringify({
1221:      tx2gene: app.state.tx2gene,
1222:      samples: doneSamples.map((s) => ({ name: s.name, counts: s.geneCounts })),
1223:    });
1224:    const assembled = JSON.parse(assemble_matrix(matrixPayload));
...
1238:    try {
1239:      qcData = JSON.parse(qc(matrixTsv));
1240:    } catch (e) {
1241:      qcData = { correlation_error: e.message || String(e), pca_error: e.message || String(e) };
1242:    }
```

**What is wrong.** The DESeq2 fit was deliberately moved off the main thread (`site/analyze/de-worker.js:1-2`: "runs the Rust port of DESeq2 … off the page's main thread, so the page stays responsive during the fit"), but the two heavier steps that precede it were not:

- `results.js` imports the WASM module directly (line 2) and runs in the page's main thread.
- `assemble_matrix_native` parses the whole request into an **untyped** `serde_json::Value` DOM (`lib.rs:180`), then returns the entire matrix TSV *embedded inside a JSON string* (`lib.rs:218-224`), so every tab and newline is escaped and the payload is re-expanded by `JSON.parse` in JS.
- `qc_native` → `parse_matrix_tsv` (`lib.rs:231`) → `pca()` (`qc.rs:116-118`) calls `log_cpm(m)`, i.e. one `f64` per gene per sample, plus an `n×n` Gram matrix and a Jacobi eigen-solve — all synchronous.

For the largest tested genome (67 Mb, `site/analyze/genome.js:16`) `state.tx2gene` alone is a multi-MB string, and the per-sample `geneCounts` objects add ~12 k entries each.

**Why it matters.** Every sample-count run freezes the tab for the duration of a multi-megabyte JSON round trip plus a full-matrix log-CPM/PCA, with no progress indication and no way to cancel. The amplification also lands on the WASM linear memory, which never shrinks, so a single large run permanently raises the page's memory high-water mark. This is the same class of problem the project already solved for DESeq2.

**Concrete fix.** Move `assemble_matrix` and `qc` into a worker (a new `qc-worker.js`, or the existing `de-worker.js` pattern) and report progress back to the page. Change the WASM boundary so the counts cross it once, in a compact form: e.g. `assemble_matrix(counts_tsv: &str, tx2gene: &str) -> Result<String, String>` returning the TSV directly instead of JSON-wrapping it, and deserialize into a typed `struct` (`#[derive(Deserialize)]`) rather than `serde_json::Value` so the intermediate tree is not built.

### M3 — Two renderers interpolate sample/group names into `innerHTML` without escaping; the other six in the same file escape
**File:** `site/analyze/results.js:289–290`, `313`, `681–690` (helper at 12–13)

```js
 12: const escSvg = (s) =>
 13:   String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
...
289:    points += `<circle ...><title>${tip}</title></circle>`;
290:    points += `<text ... fill="currentColor">${s.sample}</text>`;
...
313:      legend += `<text ... fill="currentColor">${g}</text>`;
...
682:        `<td>${s.name}</td>` +
...
690:    table.innerHTML = html;
```

**What is wrong.** `renderPcaSvg` and `renderMappingSummary` are the only renderers in `results.js` that build HTML from unescaped values. The correlation heatmap (183, 187, 198), the volcano (425, 530, 537, 538, 540) and the count table (758, 765, 767, 769) all use `escSvg`. The two exceptions land in `innerHTML` at `results.js:890` and `results.js:690`.

**Why it matters.** Today the values are constrained: `validate_sheet` enforces sample names `[A-Za-z][A-Za-z0-9_.-]*` (`crates/qrnamap-core/src/sheet.rs:119-123`) and factor values `[A-Za-z0-9_.-]+` (`sheet.rs:160-164`), and `samples.js:453` runs that validation before every run. But that constraint lives in a different crate and is **not re-applied on the restore path**: `results.js:1311-1328` loads `app.state.samples` straight out of IndexedDB and calls `displayResults()` without validating it, so any name in the `qrnamap/kv` store reaches the unescaped sinks. A same-origin script on any of the site's other pages (`/`, `/sheet/`, `/sra/`, all served from the same origin) can write such a payload once and have it execute on `/analyze/` on the next visit. This is not directly exploitable from a remote source in the current code, but it is a latent DOM-XSS sink whose only protection is a validation rule in another layer.

**Concrete fix.** Use the helper that is already there, exactly as the heatmap and volcano do:

```js
289:    points += `<circle ...><title>${escSvg(tip)}</title></circle>`;
290:    points += `<text ... fill="currentColor">${escSvg(s.sample)}</text>`;
313:      legend += `<text ... fill="currentColor">${escSvg(g)}</text>`;
682:        `<td>${escSvg(s.name)}</td>` +
```

and add `escSvg` to the other three interpolation sites in `renderPcaSvg` (`tip` at 288, `previewLabel` at 321). Belt and braces: re-validate the restored samples with `validate_sheet` in `tryRestore()` before handing them to `displayResults()`.

### M4 — A failing `assemble_matrix` is uncaught: the results step silently renders nothing
**File:** `site/analyze/results.js:1224`, `1288–1290`

```js
1224:    const assembled = JSON.parse(assemble_matrix(matrixPayload));
...
1288:  document.addEventListener('qrnamap:samples-done', () => {
1289:    displayResults();
1290:  });
```

**What is wrong.** `assemble_matrix` is declared `Result<String, String>` (`crates/qrnamap-wasm/src/lib.rs:653`), so wasm-bindgen **throws** on error. The neighbouring `qc()` call is wrapped in `try/catch` (1238–1242); `assemble_matrix` is not, and `displayResults()` is `async` and invoked without a `.catch()`.

**Why it matters.** Any failure inside `assemble_matrix_native` — a duplicate sample name (`lib.rs:201-203`), a count that is not a non-negative integer (`lib.rs:210-212`), a gene label with a tab or newline (`MatrixError::BadGeneLabel`), or a WASM trap from memory exhaustion — becomes an unhandled promise rejection. The browser logs it; the user sees the sample table with no results, no error banner and no explanation. `assemble_matrix` is exactly the call that can fail on hostile or damaged input, and it is the one call on that path without a handler.

**Concrete fix.** Wrap it the same way `qc()` is wrapped and surface the message in the results panel:

```js
let assembled;
try {
  assembled = JSON.parse(assemble_matrix(matrixPayload));
} catch (e) {
  $('results-error').textContent = `The count matrix could not be assembled: ${e?.message || String(e)}`;
  return;
}
```

Note also that `e.message` is `undefined` here because wasm-bindgen throws a bare string, not an `Error` (see M6) — hence the `|| String(e)` fallback.

### M5 — The pre-built index and the annotation tables are used without the SHA-256 verification the release pipeline already publishes
**Files:** `site/analyze/genome.js:28`, `340–352`; `scripts/mirror-indexes-to-s3.sh:57`, `71–73`

```js
 28: const RELEASE_INDEX_URL = new URLSearchParams(location.search).get('index_base') || 'https://s3-west.nrp-nautilus.io/stajichlab/qRNAmap/indexes-v2';
...
340:          const fetchAsset = async (suffix) => {
341:            const url = `${RELEASE_INDEX_URL}/${accession}.${suffix}`;
342:            const res = await fetch(url, { signal });
343:            if (!res.ok) throw new Error(`HTTP ${res.status}`);
344:            return new Uint8Array(await res.arrayBuffer());
345:          };
```

**What is wrong.** The four artifacts (`<acc>.idx.gz`, `<acc>.tx2gene.tsv.gz`, `<acc>.gene_info.tsv.gz`, `<acc>.genes.tsv.gz`) are downloaded from a third-party host and used directly. The integrity data already exists: `scripts/build-one-index.sh:79-85` writes a `<accession>.sha256` per genome, and `scripts/mirror-indexes-to-s3.sh:57` regenerates a complete `checksums.sha256` and uploads it next to the artifacts (line 71-73). The page never fetches it. The vendored `kallisto.wasm` *is* hash-verified (`scripts/check-vendor.sh`, run in `ci.yml:23-26` and again on the build output in `build-site.sh:46`) — the most security-relevant artifact of the two is the one that is not checked.

**Why it matters.** These bytes decide the counts. A wrong or tampered `tx2gene.tsv.gz` silently re-maps transcripts to genes, and a wrong `idx.gz` produces wrong or failed quantifications, with no error anywhere — the opposite of the "check every output" discipline the project applies to kallisto's own `abundance.tsv`. The origin is also settable from the URL (`?index_base=`), with no `checkUrl()` validation as used for the NCBI downloads (`site/reference-panel.js:26-32`), so a crafted link can point the page at any host.

**Concrete fix.** Fetch `checksums.sha256` (or `<accession>.sha256`) once alongside the assets and verify with `crypto.subtle.digest('SHA-256', bytes)` before the bytes are used; refuse the genome on a mismatch. `crypto.subtle` is available in the secure contexts the site runs in (https, and `http://127.0.0.1` for the measurement harness). Apply the same `checkUrl()`-style restriction to `?index_base=` (https only, no credentials), or drop the parameter from production builds and keep it behind a measurement-only flag.

### M6 — The WASM crate uses two different failure protocols, and the throwing one throws a bare string, not an `Error`
**File:** `crates/qrnamap-wasm/src/lib.rs:6`, `641–692`; `crates/qrnamap-wasm/Cargo.toml:12-18`

```rust
  6: //! Every exported function is a thin layer over a plain Rust function in this file, so native
  7: //! tests can call it. Errors are strings. JSON numbers that are not finite (NaN) become `null`.
```

```rust
641: pub fn build_transcriptome(fasta_bytes: &[u8], gff3_text: &str) -> Result<Transcriptome, String> {
647: pub fn gene_counts(abundance_tsv: &str, tx2gene_tsv: &str) -> Result<String, String> {
653: pub fn assemble_matrix(samples_json: &str) -> Result<String, String> {
659: pub fn qc(matrix_tsv: &str) -> Result<String, String> {
665: pub fn kallisto_args(request_json: &str) -> Result<String, String> {
671: pub fn de_command(...) -> String {
677: pub fn deseq(request_json: &str) -> String {          // never throws: {ok:false,...}
683: pub fn validate_sheet(sheet_tsv: &str) -> String {   // never throws: {ok:false,...}
690: pub fn group_fastq_names(request_json: &str) -> String { // never throws: {ok:false,...}
```

**What is wrong.** Five exports throw; three return an `{ok:false, error}` envelope and never throw. The five throwing ones throw a raw JS **string** (Rust `String` → JS string), so the caught value has no `.message` and no `.stack`. The crate has no `js-sys` dependency (`Cargo.toml:12-18`), so it cannot currently construct a JS `Error`.

**Why it matters.** Call sites already have to work around this, and each workaround is a place to get it wrong:

- `site/analyze/quant.js:207`: `const message = typeof error === 'string' ? \`The gene counts could not be made: ${error}\` : error.message; // gene_counts throws a string`
- `site/analyze/results.js:1042` and `1241`: `error?.message || error` / `e.message || String(e)`

A new call site that writes `e.message` shows the user `undefined`. In the other direction, a caller that forgets to inspect `ok` on `deseq` / `validate_sheet` / `group_fastq_names` will treat `{ok:false, kind:"input", error:"…"}` as a successful result and render `undefined` rows instead of an error. The convention is documented only in a prose comment on line 6.

**Concrete fix.** Pick one protocol for the whole surface and enforce it in one place. The least invasive option: add `js-sys` and change the five `Result<_, String>` exports to `Result<_, js_sys::Error>` so a caught value is a real `Error` with a message and a stack; keep the three envelope-returning exports but state the rule in the crate-level doc comment ("exports that throw throw an `Error`; exports that return `String` return a JSON envelope with `ok`"). Then remove the `typeof error === 'string'` special case in `quant.js:207`.

### M7 — The `get-index` worker message is undocumented and contradicts the protocol's stated invariant
**Files:** `site/analyze/worker.js:483–484`; `site/analyze/genome.js:64–78`; `site/analyze/PROTOCOL.md:5`, `36–54`

```md
site/analyze/PROTOCOL.md:5
  The worker holds one thing after a genome is ready: the kallisto index (with the genome label and
  accession. The index never leaves the worker.
```

```js
site/analyze/worker.js:483
  } else if (data?.type === 'get-index') {
484:    post({ type: 'index-data', id: data.id, index: genome?.index || null });
```

**What is wrong.** `get-index` / `index-data` exist in the code (`genome.js:64-78` `getIndexBytes()`, used by `prepareNativeIndex` for the desktop app's native index) but appear in neither message table in PROTOCOL.md (lines 36-42 and 46-54), and they directly contradict line 5.

**Why it matters.** PROTOCOL.md is the contract the other steps are written against — `quant.js` explicitly relies on it ("The page keeps one pending request", "The index never leaves the worker" is what keeps the index out of the page's memory, since the page and the worker share a process). A reader who trusts the document will believe the index cannot reach the page; it can, and it does so as a full byte copy. The next person to add a step will design against a false invariant.

**Concrete fix.** Document the message in both tables of PROTOCOL.md, e.g.

```md
| `get-index` | `id` | Answers `index-data` with the index bytes. Desktop app only (the native kallisto needs a file on disk). |
```
and amend line 5 to: "The index stays in the worker, except that the desktop app can ask for it with `get-index` to write it to disk for the native kallisto."

---

## LOW

### L1 — Cancelling the genome step leaves the genome request promise unsettled forever
**File:** `site/analyze/genome.js:507–517` (promise created at 112–118)

```js
507:  function cancel() {
508:    run++;
509:    controller?.abort();
510:    controller = null;
511:    pending = null;
512:    restartWorker('cancel');
```

**What is wrong.** `pending` is the resolve/reject pair of the in-flight `runInWorker` promise (`genome.js:112-118`). Setting it to `null` neither resolves nor rejects it, so `const ready = await answer;` (line 405) never returns and the `build()` async function never completes — its `catch` and `finally` never run. The UI recovers (because `cancel()` calls `backToChoose()`/`busy(false)` directly), so this is invisible to the user.

**Why it matters.** Each cancel leaves one unsettled promise and its closure (which holds the `File` references and the `build()` frame) alive for the life of the page. It also means the `finally` at line 436-438 never clears `controller`, so the code relies on `cancel()` doing it by hand.

**Concrete fix.** Reject instead of dropping:

```js
  if (pending) { const p = pending; pending = null; p.reject(Object.assign(new Error('Cancelled.'), { kind: 'cancelled' })); }
```
and let the existing `if (mine !== run) return;` guard in `build()` (line 431) absorb it.

### L2 — The site build never rebuilds or validates `pkg-web`, so a stale WASM package can be published
**Files:** `scripts/build-site.sh:7`; `pixi.toml` (`build-site`, `build-cli` tasks); `apps/desktop/tauri.conf.json` (`beforeBuildCommand`)

```bash
scripts/build-site.sh:7
test -f pkg-web/qrnamap_wasm.js && test -f pkg-web/qrnamap_wasm_bg.wasm || { echo "pkg-web is missing: run pixi run build-wasm-web first" >&2; exit 1; }
```

**What is wrong.** The script checks only that `pkg-web/` *exists*, not that it matches the current `crates/`. The CI path is correct (`.github/workflows/pages.yml:37-38` runs `pixi run build-wasm-web` then `bash scripts/build-site.sh`), but the pixi task `build-site` is `bash scripts/build-site.sh` alone, and the desktop app's `beforeBuildCommand` is `bash scripts/build-site.sh` alone. A developer who edits `crates/qrnamap-core` and runs `pixi run build-site` (or builds the desktop app) ships the previous WASM package with the new JavaScript.

**Why it matters.** The `__BUILD__` stamp (`build-site.sh:32-35`) is computed *from* `pkg-web/qrnamap_wasm_bg.wasm`, so a stale package still produces a consistent-looking stamp and the cache busting works as designed — the mismatch is invisible. The `wasm-bindgen` CLI/lockfile check in `scripts/build-wasm-pkg.sh:10-15` is excellent, but it only runs when the package is actually rebuilt.

**Concrete fix.** Make the site build depend on the package build: change the pixi task to `bash scripts/build-wasm-pkg.sh web pkg-web && bash scripts/build-site.sh`, and point `apps/desktop/tauri.conf.json`'s `beforeBuildCommand` at the same combined command. Alternatively, record the source hash of `crates/` in `pkg-web/` at build time and have `build-site.sh` refuse to run when it does not match.

### L3 — `site/vendor/kallisto/runtime/execute.mjs` is fetched without the cache-busting token
**Files:** `site/analyze/worker.js:16–19`; `site/vendor/kallisto/runtime/worker.mjs:1`

```js
site/analyze/worker.js:16
// Stamped like the page files, so a cached old kallisto cannot meet a new page. The runtime worker imports execute.mjs without a stamp
// (a vendored file, not changed).
```

```js
site/vendor/kallisto/runtime/worker.mjs:1
import { execute } from './execute.mjs';
```

**What is wrong.** Every other file the page loads carries `?v=__BUILD__`; `execute.mjs` (183 lines: the MEMFS writes, the device mounting, the exit handling) does not, because it is imported relatively from a stamped module.

**Why it matters.** GitHub Pages serves with `cache-control: max-age=600` (the project's own header check, `docs/browser/spike0.md:208`), so a browser can hold the previous `execute.mjs` for up to ten minutes and pair it with a new `index.mjs`/`worker.mjs` after a deploy. The comment records the decision but not the consequence; the vendored files *can* change — `scripts/check-vendor.sh` exists precisely because they do, and `PROVENANCE.md` is updated when they do.

**Concrete fix.** Import it with the stamp too, e.g. `import { execute } from './execute.mjs?v=__BUILD__';` in `runtime/worker.mjs` and have `build-site.sh` stamp the vendored `*.mjs` files as well (the current `sed` pass excludes `dist-site/vendor/kallisto/*`). If the vendored directory must stay byte-identical to `PROVENANCE.md`, add the stamp at load time instead: `import(\`./execute.mjs?v=${STAMP}\`)` with the stamp threaded in from `worker.js`.

### L4 — The `Transcriptome` getters clone their whole payload, doubling the peak of the transcript build
**File:** `crates/qrnamap-wasm/src/lib.rs:136–154`; `site/analyze/prep.js:112–116`

```rust
136:    #[wasm_bindgen(getter)]
137:    pub fn fasta(&self) -> Vec<u8> {
138:        self.inner.fasta.clone()
139:    }
140:    /// `transcript<TAB>gene` rows (same bytes as `qrnamap transcripts --tx2gene x.tsv`).
141:    #[wasm_bindgen(getter)]
142:    pub fn tx2gene(&self) -> String {
143:        self.inner.tx2gene.clone()
144:    }
```

```js
site/analyze/prep.js:112
  try {
113:    return { transcripts: tr.fasta, tx2gene: tr.tx2gene, genesTsv: tr.genes_tsv, geneInfoTsv: tr.gene_info_tsv, nTranscripts: tr.n_transcripts, nGenes: tr.n_genes, bases: counter.bases };
114:  } finally {
115:    tr.free();
116:  }
```

**What is wrong.** Every getter copies. At line 113 the WASM heap still holds the original transcript FASTA (`tr.inner.fasta`) while the JS side receives a second copy, so the transcript FASTA exists twice at the peak; `tr.free()` at line 115 releases the Rust allocation but WASM linear memory never shrinks, so the pages stay reserved.

**Why it matters.** For the largest tested genome the transcript FASTA is tens of megabytes, and the page's own memory budget is 1.5–2 GiB per sample (`docs/browser/page-v1-measurements.md:92-95`). The default path bounds the damage by using a short-lived prep worker (`worker.js:37-52`, `prep.terminate()`), but the `?prep_worker=0` path used for measurements builds in the page worker, where the copy is permanent for the worker's lifetime.

**Concrete fix.** Add consuming accessors that move the data out instead of copying it, e.g. `#[wasm_bindgen(js_name = take_fasta)] pub fn take_fasta(&mut self) -> Vec<u8> { std::mem::take(&mut self.inner.fasta) }`, and have `prep.js` use them. This keeps the WASM copy and the JS copy from ever coexisting.

### L5 — Derived results (counts, sample names, FASTQ file names) are persisted in IndexedDB, which the landing page's privacy text does not mention
**Files:** `site/analyze/results.js:1261–1283`; `site/persist.js:52–89`; `site/index.html:36`; `site/analyze/app.js:70–89`

```js
site/analyze/results.js:1261
    const storeEntry = {
      genomeKey: currentResults.genomeKey,
      previewN: currentResults.previewN,
      matrixTsv: currentResults.matrixTsv,
      samples: currentResults.samples.map((s) => ({
        name: s.name,
        covariates: s.covariates,
        fastq1: s.fastq1,
        fastq2: s.fastq2,
        ...
        geneCounts: s.geneCounts,
      })),
```

```html
site/index.html:36
  <li>The web page runs kallisto in your browser. It needs no server and no install, and your reads do not leave your computer.</li>
```

**What is wrong.** The reads themselves never leave the browser — I verified this: the only `fetch`/`XMLHttpRequest`/`WebSocket`/`sendBeacon` calls in `site/` are NCBI genome downloads, the S3 pre-built indexes and test sets, and ENA reads (`site/analyze/genome.js`, `site/analyze/testsets.js`, `site/sra/app.js`, `site/reference-panel.js`); no read bytes, counts or sample names are ever sent anywhere. That claim holds. But the *derived* data — the full count matrix, the per-gene counts, the sample names, the covariate values and the FASTQ file names — is written to the `qrnamap` IndexedDB database (`site/persist.js:6-7`) and survives the tab, the browser restart and the OS logout on a shared machine. The landing page says only that the reads do not leave the computer.

**Why it matters.** On a shared or lab machine the results of a user's analysis (including sample names, which are often identifiable, e.g. `patient07`) remain on disk in the browser profile. There is a "Reset / Clear" button (`app.js:70-89`) that wipes the store and localStorage, but nothing tells the user the data is there in the first place, and nothing warns them before it is written.

**Concrete fix.** Two small changes, both worth doing:
- Extend the privacy sentence in `site/index.html` to say that the counts and the sample names are saved in the browser's own storage (IndexedDB) and are removed by "Reset / Clear" — so the statement is complete without weakening it.
- Add an explicit opt-out that the page honours, e.g. a `?nostore=1` equivalent as a checkbox ("Do not save results in this browser"), persisted in `localStorage` and checked by `persist.js:9-15` (`storeAvailable()`), so a user on a shared machine can keep the tool entirely stateless.

---

## Checked and found correct (no action)

Recording these so the next reviewer does not re-open them:

- **No exfiltration.** Every network call in `site/` is a download (NCBI FASTA/GFF3, S3 pre-built indexes and test sets, ENA FASTQ). Reads are `File` objects that are passed to the vendored `ToolRunner` (same-origin worker) or mounted as blob devices; no read bytes, counts, sample names or sheet contents are ever sent to a network endpoint. The claim on `site/index.html:36` is accurate.
- **Sample-name / covariate sanitization** is real and enforced before every run (`crates/qrnamap-core/src/sheet.rs:119-123`, `125-129`, `160-164`; `site/analyze/samples.js:453`).
- **`kallisto_args` thread guard** (`crates/qrnamap-wasm/src/lib.rs:372-378`) correctly refuses anything but `-t 1`, matching the vendored kallisto build's requirement.
- **wasm-bindgen version pinning** is done properly: `wasm-bindgen = "=0.2.130"` (`Cargo.toml:17`), `wasm-bindgen-cli = "==0.2.130"` (`pixi.toml:21`), pinned to `rust-1.100.0` in `pixi.lock`, and `scripts/build-wasm-pkg.sh:10-15` fails loudly if the CLI and `Cargo.lock` disagree. CI uses `setup-pixi` with `locked: true`.
- **Vendored kallisto is hash-verified** (`scripts/check-vendor.sh`, run in `ci.yml:23-26` and again against `dist-site/vendor/kallisto` in `build-site.sh:46`).
- **The `__BUILD__` stamp** covers all of `site/` plus the WASM package and `genomes-all.json`, and `build-site.sh:42` fails the build if any token is left unreplaced.
- **Cancel semantics** are sound in the quant path: `quant-cancel` aborts the controller for both running and queued requests (`worker.js:474-480`), the queued case is rejected with `AbortError` at `worker.js:442`, and the "worker finished before the cancel arrived" case is handled explicitly in `quant.js:77-79`.
- **The `Transcriptome` handle is freed** on both paths (`prep.js:115` in a `finally`; `prep-worker.js` ends the worker).
- **The ring buffer's abort/EOF protocol** is internally consistent (`stream-ring.js:38-95` wake the right waiters; `read()` returns 0 on EOF and throws on abort) — the problem is only that the path is never reached (M1).
- **`crates/qrnamap-wasm/tests/native.rs`** covers the wrapper functions well (argument lists, sheet validation, reserved names, matrix assembly, QC edge cases, NaN→null). It does not cover the *JavaScript-facing* behaviour of the exports — in particular that a `Result` export throws a bare string — which is why M6's inconsistency has survived.
