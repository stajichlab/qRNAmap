# Code review — qRNAmap

**Scope:** `crates/qseq-io`, `crates/genome-catalog`, `crates/genome-fetch`, `apps/desktop`
(`src/lib.rs`, `src/download.rs`, `tauri.conf.json`), plus `crates/genome-catalog/scripts/make_genome_list.py`
and `.github/workflows/catalog-refresh.yml` where they govern the in-scope crates.

**Method:** every in-scope source file was read line by line; parser behaviour was confirmed empirically with a
throwaway probe crate outside the repo; the network stack was checked against the `ureq` 2.12.1 source in
`~/.cargo/registry`; the Tauri ACL behaviour was checked against `tauri` 2.12.7; the catalog data was checked with
Python; and the largest GFF in the catalog was downloaded and parsed to measure memory. No repository file was
modified (`git status` is clean apart from a pre-existing `assets/.DS_Store` from 2026-11-29).

---

## Severity counts

| Severity | Count |
|---|---|
| CRITICAL | 0 |
| HIGH | 4 |
| MEDIUM | 9 |
| LOW | 7 |
| **Total** | **20** |

Baseline: `cargo test -p qseq-io -p genome-catalog -p genome-fetch` passes (13 + 8 + 12 + smoke tests, 0 failed).
All findings below are gaps that the current test suite does not cover.

---

## HIGH

### H1 — Path traversal in the desktop quant command: `out_dir.join(&req.name)`

**File:** `apps/desktop/src/lib.rs:790-796` (write at `:872-873`, `:847-849`)

```rust
let out_dir = match req.out_dir {
    Some(ref d) => resolve_path_str(d, None).join(&req.name),
    None => std::env::temp_dir()
        .join("qrnamap_quant")
        .join(&req.name),
};
fs::create_dir_all(&out_dir).map_err(|e| format!("cannot create out dir {}: {e}", out_dir.display()))?;
```

**What is wrong.** `req.name` is used as a path component with no validation in Rust. `Path::join` replaces the
base entirely when the argument is absolute, and `..` components walk out of it:

* `name = "/Users/victim/.config/app"` → `out_dir` becomes `/Users/victim/.config/app`;
* `name = "../../../../tmp/x"` → `out_dir` escapes the directory the user picked.

The name is then created (`create_dir_all`) and used as kallisto's working directory, where kallisto writes
`abundance.tsv` and `run_info.json` (`:872-873`).

The only name validation in the project lives in `qrnamap-core`'s sheet parser
(`crates/qrnamap-core/src/sheet.rs:119-123`, `is_sample_name` → `[A-Za-z][A-Za-z0-9_.-]*`), and it is applied to
sheet rows — not to the IPC payload. A direct `invoke('run_native_quant', { req: { name: '/abs/path', ... } })`
bypasses it entirely.

**Why it matters.** In the desktop app the webview is a privileged process: `invoke` reaches
`run_native_quant`, which creates directories and writes files at attacker-chosen paths. Combined with H2
(`csp: null`) this turns any script execution in the page into an arbitrary-directory-creation and
file-write primitive. `req.out_dir` is likewise unvalidated, so the base directory is attacker-chosen too.

**Fix.** Validate the name in Rust, at the trust boundary, and re-check the joined path:

```rust
fn safe_component(name: &str) -> Result<&str, String> {
    if name.is_empty()
        || name.contains(['/', '\\', '\0'])
        || name == "."
        || name == ".."
        || !name.chars().next().is_some_and(|c| c.is_ascii_alphabetic())
        || !name.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '.' | '-'))
    {
        return Err(format!("sample name {name:?} is not a usable folder name"));
    }
    Ok(name)
}
```

Then `let out_dir = base.join(safe_component(&req.name)?);` and assert
`out_dir.canonicalize()?.starts_with(base.canonicalize()?)`. Reuse `qrnamap_core`'s rule rather than
re-implementing it, so the CLI and the desktop app agree.

---

### H2 — `csp: null` and `withGlobalTauri: true`: no Content Security Policy for a webview with OS-level commands

**File:** `apps/desktop/tauri.conf.json:17-23`; command list at `apps/desktop/src/lib.rs:1089-1111`

```json
"app": {
    "withGlobalTauri": true,
    "windows": [],
    "security": {
      "csp": null
    }
}
```

**What is wrong.** The app ships with no CSP and exposes `window.__TAURI__` to page scripts. There is also **no
`capabilities/` directory anywhere in the repository** (`find . -name capabilities -type d` → nothing), so the
project has no capability/ACL layer at all.

In Tauri 2, app commands registered with `generate_handler!` are not ACL-gated for the app's own local origin —
`tauri-2.12.7/src/webview/mod.rs:2080` only applies the ACL when a plugin command is involved, when an app ACL
manifest exists, or when the origin is *not* local:

```rust
if (plugin_command.is_some() || has_app_acl_manifest || !is_local)
    && invoke.acl.is_none()
```

So for the bundled page the entire command surface is reachable: `read_local_sample_sheet` (reads any local file
that parses as TSV), `resolve_path` (existence and size of any path), `run_native_quant` (writes files anywhere,
see H1), `write_native_index` / `prepare_native_index` (write arbitrary bytes to a fixed path), `open_url`
(opens any URL in the system browser), and the `pick_*_dialog` commands.

**Why it matters.** The mitigation for an XSS in this app is currently only "there is no XSS". The site does escape
correctly today (`site/analyze/gene-links.js:44-45` has `escHtml`, the SRA page uses `textContent` throughout), but
the page also renders data derived from remote annotation files (NCBI GFF `product`/`Note` text) and from the
user's own sheet, and the desktop app has no browser-side safety net if that ever changes. `csp: null` means a
single missed escape anywhere in the site becomes local file read + local file write + arbitrary URL launch. This is
defence in depth, not a live exploit today, and the review says so explicitly.

**Fix.**

1. Set a restrictive CSP that names only the origins the app really uses:
   `"csp": "default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data:; connect-src 'self' https://ftp.ncbi.nlm.nih.gov https://ftp.ebi.ac.uk https://sra-pub-run-odp.s3.amazonaws.com"`.
2. Drop `withGlobalTauri`. `site/analyze/tauri-bridge.js:9-15` already falls back to
   `window.__TAURI_INTERNALS__.invoke`, which is always present, so the global is not needed.
3. Add `apps/desktop/capabilities/main.json` with `core:default` and `"windows": ["main"]` so that a future
   remote origin or plugin command is denied by default rather than by accident.

---

### H3 — `genome-fetch` has no download size cap and no checksum; size equality is treated as integrity

**Files:** `crates/genome-fetch/src/lib.rs:134-183` (`save`), `crates/genome-fetch/src/ncbi.rs:27-33`,
`crates/genome-fetch/src/fungidb.rs:215-221`

```rust
let received = if gzip {
    ...
    let n = io::copy(&mut reader, &mut encoder)?;
    ...
} else {
    let mut file = file;
    let n = io::copy(&mut reader, &mut file)?;
    file.flush()?;
    n
};
if let Some(expected) = expected {
    if received != expected {
        return Err(FetchError::SizeMismatch { ... });
    }
}
```

**What is wrong.** Two separate gaps.

* **No cap.** The size check happens *after* the whole body has been written, so it is a check, not a limit. A
  server that keeps streaming fills the user's disk before the check can fire. For FungiDB the check does not
  exist at all — `save(..., None)` at `fungidb.rs:215-221` passes `expected = None`.
* **No checksum.** Byte-length equality is the only integrity test. A body of exactly the right length but the
  wrong content — a captive-portal login page padded to the catalog size, a CDN error page, a corrupted proxy — is
  accepted and used as the genome.

**Why it matters.** This is the code path that puts a genome into the analysis. The catalog's byte counts come
from a HEAD request made at catalogue-generation time (`scripts/make_genome_list.py:225-232`), so they are a
snapshot, not a guarantee. The desktop downloader in the same repository already does this correctly —
`apps/desktop/src/download.rs:67-79` computes an MD5 and `:159-165` verifies it before renaming the `.part` file,
and `:61-64` restricts the URL to an https host allowlist. The two download paths in this repository disagree, and
the weaker one is the one used for reference genomes.

**Fix.**

```rust
// in save(): bound the copy and fail early.
let limit = expected.unwrap_or(DEFAULT_MAX_DOWNLOAD_BYTES);
let mut limited = reader.take(limit + 1);
let n = io::copy(&mut limited, &mut file)?;
if n > limit {
    return Err(FetchError::TooLarge { file: final_name.to_string(), limit });
}
```

Then add an MD5 to the catalog (`FileRef { md5: Option<String> }`) and verify it before the rename, mirroring
`apps/desktop/src/download.rs`. If the catalog cannot carry an MD5, at least reject a body whose length differs
from the catalog *during* the copy instead of after it.

---

### H4 — GFF3 continuation lines become phantom genes: the gene model is silently wrong

**File:** `crates/qseq-io/src/gff.rs:343-413`

```rust
for (idx, line) in reader.lines().enumerate() {
    let line = line?;
    let lineno = idx + 1;
    ...
    let cols: Vec<&str> = line.split('\t').collect();
    if cols.len() < 9 {
        return Err(GffError::BadLine { line: lineno });
    }
    ...
    let attrs: Vec<(String, String)> = cols[8]
        .split(';')
        .filter_map(|kv| kv.trim().split_once('='))
        .map(|(k, v)| (k.trim().to_string(), v.trim().to_string()))
        .collect();
```

**What is wrong.** The GFF3 specification allows the ninth column (attributes) of a feature to be continued on
following lines that repeat columns 1–8. This parser has no notion of a continuation: every line is a new
feature. Verified with a probe against `qseq_io::parse_gff3`:

```
chrA  test  gene  100  200  .  +  .  ID=g1;Name=G1
chrA  test  gene  100  200  .  +  .  Note=continued%3Bhere

→ genes = 2
    gene label="G1"        transcripts=0
    gene label="gene@line3" transcripts=0     <-- phantom
```

The continuation line has no `ID`, so it is not caught by the duplicate-ID rule at `:418-478` ("first occurrence
wins"), and it becomes a second gene with the fallback label `gene@line3`.

**Why it matters.** One GFF gene becomes two. The gene count is inflated, the gene table gains a row named
`gene@lineN`, and `tx2gene`/`gene_info.tsv` carry it. Nothing errors. The blast radius is bounded today: the 205
catalog GFFs come from NCBI RefSeq, which puts all attributes on one line (verified — the S. cerevisiae R64 GFF
has 0 continuation lines out of 27,176). Any other GFF3 source that wraps its attributes — which the CLI accepts
freely via `--gff` — gets silently wrong results.

**Fix.** Detect a continuation line and merge it into the previous feature:

```rust
// A line that repeats columns 1..8 of the previous feature continues its attributes.
if let Some(prev) = feats.last() {
    let same = cols.len() >= 8
        && cols[0] == prev.contig
        && cols[2] == prev.kind
        && cols[3] == prev.start_text
        && cols[6] == prev.strand;
    if same {
        // append the parsed attributes to prev.attrs and `continue`
    }
}
```

At minimum, reject a feature line with no `ID` that repeats the coordinates of the previous feature, so the
condition fails loudly instead of silently.

---

## MEDIUM

### M1 — The FASTQ parser accepts malformed records: no sequence/quality length check, no `+` validation

**File:** `crates/qseq-io/src/fastq.rs:53-73`

```rust
let record = (|| {
    let name = header.strip_prefix('@').ok_or_else(|| { ... })? ...;
    let seq = self.next_line("sequence")?;
    self.next_line("+ line")?;
    self.next_line("quality")?;
    Ok((name, seq.trim().bytes().map(|b| b.to_ascii_uppercase()).collect()))
})();
```

**What is wrong.** The `+` line is read and thrown away without being checked, and the quality line is read and
thrown away without being compared to the sequence length. Verified:

| Input | Result |
|---|---|
| `@r1\nACGTACGT\n+\nIIII\n` | **accepted**, `seq="ACGTACGT"` — quality is 4 bytes, sequence is 8 |
| `@r1\nACGTACGT\n-\nIIIIIIII\n` | **accepted** — the separator line is `-`, not `+` |

**Why it matters.** The parser is the project's FASTQ validator for the CLI (`crates/qrnamap-cli/src/run.rs:1030-1044`,
`count_records`). A file whose records are truncated or shifted by one line is detected only by luck, when the
*next* record's header happens to start with `@`. There is no test in `crates/qseq-io/tests/readers.rs` covering
either case, so a future refactor that keeps the behaviour is invisible.

**Fix.** Check the separator (`line.starts_with('+')`; optionally that it repeats the name) and require
`seq.trim().len() == qual.trim().len()`, returning `io::ErrorKind::InvalidData` with the read name otherwise.
Keep the quality string in the record tuple so the check has something to compare against.

---

### M2 — The FASTQ parser assumes exactly four lines per record and emits a truncated read before it errors

**Files:** `crates/qseq-io/src/fastq.rs:66-68` (reader), `:122-134` (chunker)

```rust
// reader
let seq = self.next_line("sequence")?;
self.next_line("+ line")?;
self.next_line("quality")?;
```
```rust
// chunker
// A record ends at every fourth newline. Only the bytes added since the last push are searched.
for (i, &b) in self.buffer.iter().enumerate().skip(self.scanned) {
    if b == b'\n' {
        self.newlines += 1;
        if self.newlines.is_multiple_of(4) { consumed = i + 1; }
    }
}
```

**What is wrong.** A FASTQ record whose sequence or quality wraps over more than one line (a legal variant produced
by `fastp --line_width`, EMBOSS, and others) is mis-parsed. Verified:

```
input:  "@r1\nACGTAC\nGTACGT\n+\nIIIIII\nIIIII\n"
reader[0] ok name="r1" seq="ACGTAC"          <-- half the sequence, emitted as a valid record
reader[1] ERR FASTQ header does not start with @
chunker err=Some("FASTQ header does not start with @") recs=[("r1", [65,67,71,84,65,67])]
```

The first record is emitted with a truncated sequence *before* the error surfaces. The chunker has the same problem
in a worse form: it decides record boundaries by counting newlines, so with wrapped input it cuts records at the
wrong offsets and hands a misaligned buffer to the reader.

**Why it matters.** Any consumer that acts on records as they arrive has already used half a read. In the current
codebase the only consumer is `count_records`, which stops at the first error, so no wrong count is produced today —
the observable effect is that a wrapped FASTQ is rejected outright with a misleading message
("FASTQ header does not start with @") rather than being read.

**Fix.** Either (a) detect wrapping and support it — read lines until a line starts with `+`, then read quality
lines until the quality length matches the sequence length — or (b) detect it and fail with a clear message:
if the line after the sequence does not start with `+`, return
`"FASTQ record {name} is not four lines long (wrapped FASTQ is not supported)"`. Option (b) is a two-line change
and removes the silent-truncation window.

---

### M3 — FASTA: sequence before the first header is dropped; inner whitespace is kept as a base

**File:** `crates/qseq-io/src/fasta.rs:7-19`

```rust
for line in reader.lines() {
    let line = line?;
    if let Some(header) = line.strip_prefix('>') {
        let name = header.split_whitespace().next().unwrap_or("").to_string();
        contigs.push((name, Vec::new()));
    } else if let Some((_, seq)) = contigs.last_mut() {
        seq.extend(line.trim().bytes());
    }
}
```

**What is wrong.** Two silent behaviours, both verified:

| Input | Result |
|---|---|
| `ACGTACGT\n>c1\nACGT\n` | only `c1` = `"ACGT"` — the 8 bases before the header **vanish**, no error |
| `>c1\nACGT ACGT\nACGT\n` | `c1` = `"ACGT ACGTACGT"` — the space byte (0x20) is kept **inside** the sequence |

`trim()` removes leading and trailing whitespace but not whitespace in the middle of a line.

**Why it matters.** The dropped prefix means a file whose header is missing or mis-detected yields a *different,
smaller* genome with no complaint. The retained space is worse: `plus_base` in
`crates/qrnamap-core/src/transcripts.rs:94-101` maps every byte that is not an IUPAC code to `N`, so the space
becomes an `N` **and occupies a coordinate** — every base after it on that contig is shifted by one, and every
transcript that overlaps the contig gets a spurious `N` at the wrong position.

**Fix.** Error on sequence before the first header, and filter the sequence bytes explicitly:

```rust
} else if let Some((_, seq)) = contigs.last_mut() {
    seq.extend(line.bytes().filter(|b| !b.is_ascii_whitespace()));
} else {
    return Err(io::Error::new(
        io::ErrorKind::InvalidData,
        "the FASTA file has sequence before its first '>' header",
    ));
}
```

Add tests for both cases to `crates/qseq-io/tests/readers.rs`.

---

### M4 — The GFF model costs ~1.7× the size of the annotation file in memory, and no limit bounds it

**Files:** `crates/qseq-io/src/gff.rs:343-544` (two passes, whole file in RAM);
`crates/qrnamap-wasm/src/lib.rs:80-125` (browser path); `site/analyze/genome.js:14-18` (the page's only limit)

**What is wrong.** `parse_gff3` holds every feature and every child record in memory, with each attribute stored
as two heap-allocated `String`s inside a `Vec` per feature. Measured on the **largest GFF in the catalog**
(*Aspergillus niger* `GCF_000002855.4`, 4.42 MB gzipped → 52.0 MB of text, 130,026 lines):

```
file bytes: 51986861
lines: 130026
parsed in 231.92ms
genes: 14404  transcripts: 14404
RSS before: 1616 kB   after: 86272 kB   delta: 84656 kB
```

The parsed model costs **84.7 MB for a 52.0 MB input (1.63×)**. In the browser path
(`crates/qrnamap-wasm/src/lib.rs:87-102`) the page additionally holds the decompressed GFF text as a JS string
(copied into WASM linear memory), the genome FASTA bytes, *and* a second full copy of the FASTA produced by
`read_fasta` (`fasta.rs:7-19` loads everything), before `build_transcripts` makes a third.

**Why it matters.** The page's only guard is `LIMIT_BASES` (67,169,167 bases, `site/analyze/genome.js:14-18`),
which bounds the *genome*, not the *annotation*. A small assembly with a heavily annotated GFF passes the limit and
still blows the memory budget. The project's own measurements already show a 1.7 GB index peak in WebKit for the
largest tested genome; the GFF parse is additional, unbudgeted, and unbounded by any limit the page enforces.

**Fix.** At minimum, measure and document the annotation-size limit next to `LIMIT_BASES`, and enforce it in the
page before handing the GFF to the worker. Longer term, stream the GFF (parse the attributes into a compact
`Vec<(&'a str, &'a str)>` of borrowed slices instead of owned `String`s, and drop `child_recs` after pass 2 by
reusing the same storage), which would cut the model to roughly the size of the input text.

---

### M5 — The desktop scratch directory is shared, world-readable and uses fixed file names

**Files:** `apps/desktop/src/lib.rs:429-433`, `:562-564`, `:665-666`, `:680`, `:712`

```rust
pub fn scratch_dir() -> Result<PathBuf, String> {
    let dir = std::env::temp_dir().join("qrnamap_desktop");
    fs::create_dir_all(&dir).map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
    Ok(dir)
}
```

**What is wrong.** The path is fixed (`$TMPDIR/qrnamap_desktop`), `create_dir_all` creates it with mode `0777 &
~umask` (typically `0755`), and the files inside it have fixed names:

```rust
let scratch_dir = std::env::temp_dir().join("qrnamap_desktop");
...
let target_idx = scratch_dir.join("transcripts.idx");
```

`create_dir_all` does not change the mode of a directory that already exists. So on a shared machine another local
user can create `/tmp/qrnamap_desktop` first, own it, and then:

* **read** the contents — `deseq2-<stamp>/` holds the user's DESeq2 output, counts and the copy of the sample
  sheet (`run_deseq2_local`, `:641-647`), and `native/*.idx` holds the genome index;
* **pre-place** `transcripts.idx` or `transcripts.fa` as a symlink, so the app's `File::create` / `fs::write`
  (`:684`, `:696`, `:713`) truncates and overwrites the symlink target.

Note that the same file already uses the right pattern elsewhere: `index_work_dir` (`:375-381`) uses
`tempfile::TempDir`.

**Why it matters.** On a lab laptop or a shared server this leaks the user's unpublished counts and sample sheet to
every other account on the machine, and gives a local attacker an arbitrary-file-overwrite primitive via a
pre-created symlink.

**Fix.** Create the scratch directory with `tempfile::TempDir` (already a dependency, `apps/desktop/Cargo.toml:33`)
or at least with `std::fs::DirBuilder` + `mode(0o700)` and `create_new`, and give every file a unique name
(`transcripts-<uuid>.idx`) instead of a fixed one. Never `File::create` onto a path in a directory another user
can write to.

---

### M6 — Unbounded gzip decompression of an index received from the webview

**Files:** `apps/desktop/src/lib.rs:316-321` (`write_index_bytes`), `:682-687` (`prepare_native_index`)

```rust
pub fn write_index_bytes(target: &Path, bytes: &[u8], gz: bool) -> Result<(), String> {
    if gz {
        let mut decoder = flate2::read::GzDecoder::new(bytes);
        let mut out = File::create(target).map_err(|e| format!("cannot create {}: {e}", target.display()))?;
        std::io::copy(&mut decoder, &mut out).map_err(|e| format!("cannot decompress index.gz: {e}"))?;
```

**What is wrong.** `io::copy` from a `GzDecoder` has no limit: a few kilobytes of gzip can expand to gigabytes and
fill the disk. The same pattern appears in the `index_gz_bytes` branch of `prepare_native_index` (`:682-687`).

**Why it matters.** The bytes arrive from the webview. It is a self-inflicted DoS rather than a remote one today
(the page only sends indexes it built itself), but it is a disk-fill primitive reachable from the page and it is
free to fix.

**Fix.** Cap the decompressed size — kallisto indexes for the largest catalog genome are ~300 MB, so a cap of
say 2 GB is generous:

```rust
let n = std::io::copy(&mut decoder.take(MAX_INDEX_BYTES), &mut out)?;
if n as u64 > MAX_INDEX_BYTES {
    let _ = fs::remove_file(target);
    return Err("the index is larger than the limit".to_string());
}
```

---

### M7 — `resolve_path` and `read_local_sample_sheet` are arbitrary-path read primitives exposed to the webview

**Files:** `apps/desktop/src/lib.rs:1067-1086` (`resolve_path`), `:941-1022` (`read_local_sample_sheet`),
`:294-313` (`resolve_path_str`)

```rust
#[tauri::command]
pub fn resolve_path(path: String, base_dir: Option<String>) -> Result<serde_json::Value, String> {
    let base = base_dir.as_deref().map(|b| resolve_path_str(b, None));
    let resolved = resolve_path_str(&path, base.as_deref());
    let exists = resolved.is_file() || resolved.is_dir();
    ...
    Ok(serde_json::json!({ "input": path, "resolved": ..., "exists": exists, "isFile": is_file, "size": size }))
}
```

**What is wrong.** `resolve_path` accepts any path (including `~/...`, which `resolve_path_str` expands) and
returns its existence and size. `read_local_sample_sheet` reads any file and returns its parsed contents.
`resolve_path_str` resolves relative paths against the process's current directory when no base is given.

**Why it matters.** Combined with H2, any script in the page can enumerate the filesystem (existence + size of
arbitrary paths) and read the content of any file that parses as a tab-separated sample sheet. The path is not
restricted to a directory the user picked in a dialog — the dialog commands return paths, but the reading commands
accept any path at all, so the dialog provides no confinement.

**Fix.** Keep the "user picked it in a dialog" property: have `pick_file_dialog` / `pick_directory_dialog` return
the chosen path *and* have the reading commands accept only paths inside a directory the user has chosen in this
session (a `State<Mutex<HashSet<PathBuf>>>` of authorised roots), or drop `resolve_path`/`read_local_sample_sheet`
and let the page pass the paths it got from the dialog unchanged, checking them in Rust against the recorded
authorisation.

---

### M8 — The NCBI downloader enforces no https, sends no User-Agent and retries nothing

**File:** `crates/genome-fetch/src/ncbi.rs:1`, `:13`, `:39-50`

```rust
//! NCBI downloads. New code (not from qmutfind). The catalog decides the URLs, so http and https both work.
```
```rust
let agent = ureq::AgentBuilder::new()
    .timeout_connect(std::time::Duration::from_secs(30))
    .timeout_read(std::time::Duration::from_secs(300))
    .build();
```

**What is wrong.**

* **No scheme check.** The module documents that `http` and `https` both work, and nothing verifies the scheme.
  A catalog entry with an `http://` URL is fetched in plaintext. `ureq` also has an `https_only(true)` builder
  option (`ureq-2.12.1/src/agent.rs:339-350`) that refuses an HTTPS→HTTP redirect; it is not used.
* **No User-Agent.** `ureq` sends `ureq/2.12.1` by default (`ureq-2.12.1/src/agent.rs:557-560`). NCBI's
  FTP-over-HTTPS policy asks for a tool-identifying UA; a generic library UA is what gets rate-limited or blocked.
* **No retry.** A single 429 or 503 fails the whole download. The desktop downloader retries six times with
  exponential backoff (`apps/desktop/src/download.rs:98-121`); this path does not.
* **Redirects.** The agent is built with default `redirects(5)`, so a redirect to any host is followed, and the
  size check at `ncbi.rs:27-33` is the only thing that stands between the response and the disk (see H3).

**Why it matters.** The URLs come from the embedded catalog, so today they are all `https://ftp.ncbi.nlm.nih.gov/`.
The risk is that this is enforced nowhere in code — a regenerated catalog, a hand-edited entry, or a MITM on the
first hop silently downgrades to plaintext, and nothing in the download path would notice.

**Fix.**

```rust
let agent = ureq::AgentBuilder::new()
    .user_agent(concat!("qRNAmap/", env!("CARGO_PKG_VERSION"), " (+https://github.com/stajichlab/qRNAmap)"))
    .https_only(true)
    .redirects(5)
    .timeout_connect(Duration::from_secs(30))
    .timeout_read(Duration::from_secs(300))
    .build();
```

and reject a non-`https` URL in `download_one` before the request:

```rust
if !f.url.starts_with("https://") {
    return Err(http_err(Some(0), "the catalog URL is not https".into()));
}
```

Add a bounded retry with backoff for 429/5xx.

---

### M9 — `builtin()` panics at runtime and re-parses the embedded JSON on every call

**File:** `crates/genome-catalog/src/lib.rs:84-90`

```rust
/// Panics only if the embedded snapshot is invalid. The test `builtin_parses`
/// guards this, so a bad snapshot fails in CI and cannot reach a release.
pub fn builtin() -> Catalog {
    parse(BUILTIN_JSON).expect("embedded genomes.json must parse (guarded by test builtin_parses)")
}
```

**What is wrong.** Two things.

* **Panic.** The doc comment's premise is that `builtin_parses` in CI guarantees the snapshot parses. That is true
  only for the snapshot that CI built. `include_str!` bakes the JSON in at compile time, so a build made from a
  dirty tree (or a build whose `data/genomes.json` was edited after the test ran) panics at runtime instead of
  returning an error. In the WASM build a panic aborts the page.
* **Re-parsing.** `builtin()` parses ~1 MB of JSON on every call. It is called from
  `crates/qrnamap-wasm/src/lib.rs:29` (`catalog_json`), `crates/qrnamap-cli/src/fetch_cmd.rs:142`, and
  `crates/qrnamap-wasm/tests/native.rs:24`.

**Why it matters.** An unrecoverable panic in library code that is called from the page and the CLI, for a
condition that is better expressed as an error.

**Fix.** Parse once and return a `Result`:

```rust
use std::sync::OnceLock;
static CATALOG: OnceLock<Result<Catalog, CatalogError>> = OnceLock::new();

pub fn builtin() -> Result<&'static Catalog, &'static CatalogError> {
    CATALOG.get_or_init(|| parse(BUILTIN_JSON)).as_ref().map_err(|e| e)
}
```

If the panic-on-broken-snapshot behaviour is deliberate, at least make it a `LazyLock` so the JSON is parsed once
per process, and keep the panic out of the WASM path by having `catalog_json()` return an empty array on error.

---

## LOW

### L1 — Three different genome-size limits, and the catalog's own limit is dropped by the parser

**Files:** `crates/genome-catalog/src/lib.rs:12-13`, `:45-50`;
`crates/genome-catalog/data/genomes.json` (top-level keys);
`crates/genome-catalog/scripts/make_genome_list.py:254`, `:311`; `site/analyze/genome.js:14-18`;
`site/reference-panel.js:84`

```rust
/// Genomes larger than this (in bases) get a size warning.
pub const SIZE_WARNING_BASES: u64 = 50_000_000;
```
```rust
pub struct Catalog {
    pub schema_version: u32,
    pub generated: String,
    pub genomes: Vec<Genome>,
}
```

The JSON carries `"max_genome_size": 70000000` and a top-level `source` string, but `Catalog` has no field for
either, so serde silently ignores them. Meanwhile the site has its own limit (`LIMIT_BASES = 67,169,167`,
`site/analyze/genome.js:18`) and `reference-panel.js:84` has `const LARGE_GENOME = 50e6;`.

**Why it matters.** A consumer of the catalog cannot tell what size limit the catalog was *built* with (70 Mb) as
opposed to what the code *warns* about (50 Mb) or what the page *enforces* (67.2 Mb). Adding a genome to the
catalog that is between 50 and 70 Mb produces a warning but no problem; changing `--max-size` in the generator
changes the catalog without changing any Rust constant.

**Fix.** Add `pub max_genome_size: Option<u64>` to `Catalog` (with `#[serde(default)]`) and expose it, and
replace the three independent constants with one shared value or an explicit comment naming each distinct purpose
(inclusion limit, warning threshold, page limit).

---

### L2 — No Rust test enforces the catalog invariants; the generator that does is not run in CI

**Files:** `crates/genome-catalog/tests/catalog.rs`; `crates/genome-catalog/scripts/make_genome_list.py`

The Rust tests check two hard-coded genomes and the schema version. Nothing checks the invariants the data must
have. Verified today (2026-12-20, with Python): 205 genomes in `genomes.json`, 5,930 in `genomes-all.json`, no
duplicate accessions, every URL `https`, no zero-byte entries, every `name` equal to the URL's basename, and no
genome over `max_genome_size`. The data is correct — but nothing keeps it that way.

**Why it matters.** The catalog is regenerated monthly by a bot (L3) and can be hand-edited. A duplicate accession
would make `Catalog::find` return an arbitrary one of the two; a `http://` URL would defeat the https check that
M8 asks for; a `bytes` value of 0 would make every download fail the size check in H3.

**Fix.** Add a test to `crates/genome-catalog/tests/catalog.rs` that iterates over `builtin()` and asserts:
accessions are unique; every `fasta.url` and `gff.url` starts with `https://`; `bytes > 0`; `name` equals the
last path segment of `url`; `genome_size <= max_genome_size`; and `gff.is_some()` for every genome the site
offers for RNA-seq. It is a twenty-line test and it is the only thing standing between the bot and a broken
release.

---

### L3 — The monthly catalog refresh opens its pull request with `GITHUB_TOKEN`, so CI never runs on it

**File:** `.github/workflows/catalog-refresh.yml:6-8`, `:39-64`

```yaml
# When a list changed, the job opens (or updates) a pull request on branch catalog-refresh. A pull request made with
# GITHUB_TOKEN does not start the other workflows: close and reopen it, or push to it, to run CI. The repository setting
# "Allow GitHub Actions to create and approve pull requests" must be on.
```

**What is wrong.** GitHub deliberately does not trigger `pull_request` workflows for events created with
`GITHUB_TOKEN`. `ci.yml:4-6` runs on `push` and `pull_request` with no path filter, so the refresh PR gets **no
checks at all** — the automated monthly change to `crates/genome-catalog/data/*.json` reaches a human with an
empty check list.

**Why it matters.** The bot rewrites two large data files monthly. A malformed or truncated file would be reviewed
by eye rather than by the test suite. (The merge to `main` does trigger CI, so a broken catalog would be caught
eventually — after the merge, not before.)

**Fix.** Run the checks inside the refresh job before it opens the PR — the job already has the repository checked
out, so `pixi run test` (or at least `cargo test -p genome-catalog`) is enough to catch a malformed snapshot.
Better still, add `pull_request_target` with a checkout of the PR head, or push the branch with the
`catalog-refresh-bot` PAT instead of `GITHUB_TOKEN` so the normal workflow triggers.

---

### L4 — The refresh's change detection misses a one-line change

**File:** `.github/workflows/catalog-refresh.yml:44`

```bash
changed=$(git diff --numstat -- crates/genome-catalog/data | awk '$1 > 1 || $2 > 1' | wc -l)
```

**What is wrong.** `--numstat` prints `<added>\t<deleted>\t<path>` per file, and the filter requires more than one
added *or* more than one deleted line in a file. A change confined to exactly one line in exactly one file is
invisible to the filter.

In practice the `"generated": "<date>"` line changes on every run, so a file whose only change is the date gives
`1\t1` (correctly ignored) and any real change adds a second line (correctly detected). The gap opens when the
workflow runs twice on the same day (the `workflow_dispatch` trigger at `:13` makes that easy): the date line does
not change, so a one-line edit — for example a single genome's `bytes` value — is silently not reported and no PR
is opened.

**Fix.** Compare the content rather than the line count:

```bash
changed=$(git diff --numstat -- crates/genome-catalog/data \
  | awk '{ split($0, a, "\t"); if (a[1] != 0 || a[2] != 0) print }' \
  | grep -v 'genomes.*json' | wc -l)
```

or, more simply, diff the files with the `generated` key removed:

```bash
changed=$(git show HEAD:crates/genome-catalog/data/genomes.json | grep -v '"generated"' | diff - \
  <(grep -v '"generated"' crates/genome-catalog/data/genomes.json) | wc -l)
```

---

### L5 — The catalog generator writes the data file in place

**File:** `crates/genome-catalog/scripts/make_genome_list.py:236-246`

```python
def write_document(path, document, one_line_per_genome=False):
    """Write the menu. ..."""
    with open(path, "w") as handle:
        if not one_line_per_genome:
            json.dump(document, handle, indent=1)
```

**What is wrong.** `open(path, "w")` truncates the target immediately. If the process is interrupted between the
truncate and the end of the write, the tracked file in the working tree is left half-written and invalid JSON —
and `git commit -am` in the refresh workflow (`:58`) commits whatever is on disk.

**Why it matters.** In CI the failure mode is mostly masked (an interrupted job fails the step and never reaches
the commit), but locally it corrupts a tracked file that then shows up in the next `git commit -a`. And a corrupt
`genomes.json` is a panic at runtime, not an error, until L2's test exists.

**Fix.** Write to a temporary file in the same directory and rename it:

```python
import os, tempfile
def write_document(path, document, one_line_per_genome=False):
    directory = os.path.dirname(os.path.abspath(path))
    fd, tmp = tempfile.mkstemp(dir=directory, prefix=".genomes-", suffix=".json")
    try:
        with os.fdopen(fd, "w") as handle:
            ...
        os.replace(tmp, path)
    except BaseException:
        os.unlink(tmp)
        raise
```

---

### L6 — `open_url` launches any `http`/`https` URL in the system browser without asking

**Files:** `apps/desktop/src/lib.rs:490-497`, `:1119-1131`

```rust
#[tauri::command]
pub fn open_url(url: String) -> Result<(), String> {
    if url.starts_with("http://") || url.starts_with("https://") {
        open::that(&url).map_err(|e| e.to_string())
    } else {
        Err("disallowed scheme".to_string())
    }
}
```

**What is wrong.** The only check is the scheme prefix. Any `http://` or `https://` URL is launched, including
loopback addresses (`http://127.0.0.1:8080/...`), links carrying embedded credentials, and `http://` (plaintext)
links. The same pattern is in the navigation handlers (`:1119-1131`), which hand any http(s) URL the page tries to
navigate to the system browser.

**Why it matters.** In the desktop app this is a request-forgery primitive against whatever the browser can reach:
a page that renders a link from annotation text can make the user's browser issue a request to a local service.
The `http://` allowance also means a link can downgrade to plaintext.

**Fix.** Require `https://`, refuse loopback and private address literals, and show the URL to the user before
launching it (or at least require the page to pass a URL that the user clicked). At minimum, reject `http://` and
any host that is a literal IP address in `127.0.0.0/8`, `10.0.0.0/8`, `172.16.0.0/12` or `192.168.0.0/16`.

---

### L7 — The desktop downloader checks the host allowlist only on the first URL, and skips the integrity check when no MD5 is given

**File:** `apps/desktop/src/download.rs:61-64`, `:103`, `:159-165`

```rust
pub fn allowed_url(url: &str) -> bool {
    url.starts_with("https://ftp.sra.ebi.ac.uk/") || url.starts_with("https://ftp.ebi.ac.uk/")
        || url.starts_with("https://ftp.ncbi.nlm.nih.gov/") || url.starts_with("https://sra-pub-run-odp.s3.amazonaws.com/")
}
```
```rust
let mut req = ureq::get(&file.url).timeout(std::time::Duration::from_secs(120));
```
```rust
if !want.is_empty() {
    let got = file_md5(&part).map_err(|e| format!("{name}: {e}"))?;
    if got != want { ... }
}
```

**What is wrong.** `allowed_url` is applied to the URL the page supplied, but `ureq::get` builds the default agent,
which follows up to 5 redirects to **any** host, and `https_only` is not set, so an HTTPS→HTTP redirect is
followed too. When the page supplies no MD5 (`file.md5` is empty), `want` is empty and the integrity check is
skipped entirely — the bytes are accepted as-is.

**Why it matters.** This is the SRA/ENA FASTQ download path used by the desktop app. Redirecting off the allowlist
defeats the allowlist; the skipped MD5 check means a plaintext or misdirected download is accepted silently. No
credentials are sent on redirect (`redirect_auth_headers` defaults to `Never`), so the impact is limited to
fetching from an unintended host.

**Fix.** Build an explicit agent with the host allowlist applied after each hop, or set
`.https_only(true)` and re-check `allowed_url` on the final URL:

```rust
let agent = ureq::AgentBuilder::new()
    .https_only(true)
    .redirects(0)
    .build();
// follow redirects manually and re-check allowed_url(next) on every hop
```

and make the MD5 mandatory for a file that is going to be used (`if want.is_empty() { return Err(...) }`).

---

## Checked and found sound

Recorded so the reader knows these were examined and deliberately not reported:

* **FungiDB API-key handling** (`crates/genome-fetch/src/fungidb.rs`) is careful and correct: the key is only sent
  to the exact host of the base URL (`key_allowed`, `:26-30`), never downgraded from https to http, never
  included in an error (`FetchError` has no variant that holds a key; transport errors with a key in flight
  withhold the detail, `:198-209`), validated to printable ASCII without spaces (`:286-300`), and the key file's
  permissions are checked and warned about (`:268-280`, `:312-314`). The tests in
  `crates/genome-fetch/tests/fetch.rs` cover key leakage properly.
* **Output file names in `genome-fetch`** are validated (no separators, no `.`/`..`), the download goes through a
  `.part` file and is renamed only on success (`crates/genome-fetch/src/lib.rs:141-147`, `:150`, `:173`).
* **`native_index_path`** (`apps/desktop/src/lib.rs:385-393`) sanitises both the genome key and the kallisto
  version to `[A-Za-z0-9.-]` and strips leading dots, so it cannot escape its directory.
* **`safe_file_name`** (`apps/desktop/src/download.rs:52-58`) reduces a name to its last path segment and rejects
  `.`, `..` and dotfiles.
* **No shell is spawned with unsanitised input.** `Rscript` is invoked as `Command::new(rscript)` with an argument
  vector (`crates/qrnamap-cli/src/de.rs:202`, `:458`); the design/contrast names are validated against
  `[A-Za-z0-9_.-]` and re-serialised; `r_string()` escapes quotes and backslashes. kallisto is invoked with an
  argument vector (`crates/qrnamap-core/src/toolcall.rs:148-194`) and the sample name is not passed to it.
* **`percent_decode`** (`crates/qseq-io/src/gff.rs:188-207`) is bounds-checked before the `to_digit(16).unwrap()`,
  so the `unwrap` cannot panic.
* **The desktop app has no `shell`, `fs`, `http` or `process` plugin** (`apps/desktop/Cargo.toml:27`,
  `default-features = false, features = ["wry"]`), so the dangerous parts of the Tauri plugin surface are absent.
* **The site's HTML rendering escapes remote text** (`site/analyze/gene-links.js:44-45`; the SRA page uses
  `textContent`), so the missing CSP (H2) is defence in depth rather than a live XSS chain.
* **The catalog data is internally consistent today** — verified with Python on 2026-12-20 (L2).

## How the findings were verified

* All in-scope sources were read in full: `crates/qseq-io/src/{lib,fastq,fasta,gff}.rs`,
  `crates/qseq-io/tests/{readers,gff,smoke}.rs`, `crates/genome-catalog/src/lib.rs`,
  `crates/genome-catalog/tests/{catalog,smoke}.rs`, `crates/genome-catalog/scripts/make_genome_list.py`,
  `crates/genome-fetch/src/{lib,ncbi,fungidb}.rs`, `crates/genome-fetch/tests/{fetch,smoke,common}`,
  `apps/desktop/src/{lib,download,main}.rs`, `apps/desktop/tauri.conf.json`, `apps/desktop/Cargo.toml`,
  `.github/workflows/{ci,catalog-refresh}.yml`.
* Parser behaviour was confirmed by running a scratch probe crate outside the repository that depends on
  `qseq-io` by path. Every table in M1, M2, M3 and H4 is the probe's actual output.
* The memory figures in M4 come from parsing the largest GFF in the catalog (*A. niger*, downloaded from NCBI)
  with the same `parse_gff3`, measuring RSS before and after.
* `ureq` 2.12.1 behaviour (default User-Agent `ureq/2.12.1`, `redirects(5)`, `redirect_auth_headers = Never`,
  `into_string()` limited to 10 MB, `https_only` available) was read from
  `~/.cargo/registry/src/index.crates.io-*/ureq-2.12.1/src/`.
* The Tauri ACL behaviour was read from
  `~/.cargo/registry/src/index.crates.io-*/tauri-2.12.7/src/webview/mod.rs:2080` and `src/ipc/authority.rs:462`.
* The catalog data was checked with Python (counts, duplicates, schemes, byte lengths, name/basename agreement,
  size limits).
* `cargo test -p qseq-io -p genome-catalog -p genome-fetch` passes (baseline for every finding above).

No repository file was modified.
