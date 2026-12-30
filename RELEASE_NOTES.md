# Release notes

## v0.2.0 (beta), 2026-12-30

The first tagged release. qRNAmap is still a beta: results, file formats and limits may change between versions.
Check results you publish with DESeq2 in R.

### Downloads
- **Command-line tool** `qrnamap`: `qrnamap-v0.2.0-x86_64-unknown-linux-musl.tar.gz` (Linux; a static binary, so it does
  not depend on the glibc version of the system), `…-aarch64-apple-darwin.tar.gz` (Apple silicon) and
  `…-x86_64-apple-darwin.tar.gz` (Intel Mac). Each holds the binary, `LICENSE`, `README.md` and
  `CITATION.cff`; the web page is built in (`qrnamap ui`). The tools it runs (kallisto, Salmon, HISAT2, featureCounts,
  R with DESeq2) come from the pixi environment in `pixi.toml` or your own install; `qrnamap de --engine rust` needs
  no R.
- **Desktop app**: `qRNAmap_0.2.0_universal.dmg` (macOS 10.15 or later, Apple silicon and Intel) and, for Linux
  x86_64, a `.deb` and an `.AppImage`. Native quantification needs kallisto on your computer; DESeq2 in R needs R with
  DESeq2. The app is not signed or notarized: on macOS, open it with right-click → Open the first time (or run
  `xattr -dr com.apple.quarantine /Applications/qRNAmap.app`).
- Each file has a `.sha256` file next to it.
- **Web page**, no install: <https://qrnamap.fungalgenomes.org/analyze/>.

### What is in it
- **Security & Integrity Hardening**: Pre-built genome index SHA-256 verification and restricted index base URLs; desktop app sandboxing with strict CSP, capabilities permissions, and private user scratch directory; path traversal guards across fetch and native quant; parser validation in FASTA, FASTQ, and sample sheets; and DOM-XSS protections on dynamic SVG/HTML visualizations.
- **Web page** (WebAssembly, reads never leave the browser): fungal genomes from NCBI and pre-built kallisto indexes,
  kallisto in the browser (several samples at a time), streamed counting of whole FASTQ files, count table with gene
  descriptions, PCA and correlation heatmap, downloads of the count matrix and of the matching CLI commands.
  Sample sheet builder (`/sheet/`) and a public RNA-seq data page (`/sra/`: ENA/NCBI search, runs, BioSample columns,
  `samples.tsv` and a download script).
- **Strandedness on the page**: a setting for unstranded, forward and reverse libraries, one for all samples. It applies
  to kallisto in the browser and to native kallisto in the desktop app, and it is shown with the counts. The default is
  unstranded. `qrnamap strand-check` finds the setting from your reads.
- **Input checks on the page**: when all reads are counted in the browser, every FASTQ record is checked and a damaged
  record is named in the error. The page also shows an error when the count matrix cannot be made.
- **Differential expression on the page**: two methods, the quick screen (moderated t on log2 counts, the default; fast,
  less powerful, not DESeq2) and the DESeq2 method (a Rust port of DESeq2 1.50.2's defaults, in a worker).
- **Command-line tool**: `sheet`, `fetch`, `quant` (kallisto or Salmon), `align` (HISAT2 + featureCounts), `matrix`,
  `de`, `strand-check`, `run` (all steps, locally or as SLURM scripts), `ui`.
- **DESeq2 in Rust**: `qrnamap de --engine rust` and `qrnamap run --engine rust` (the default stays `--engine r`, DESeq2
  in R). The port matches DESeq2 1.50.2 on 17 fixtures (natively and as WebAssembly) and on seven full datasets (yeast,
  pasilla, *A. fumigatus*, *C. neoformans* H99 *lkh1*): every padj < 0.05 call is the same, at 10 to 60 times the speed of
  the R engine. Differences and their causes: `validation/de/README.md`. It has no VST and no lfcShrink, and it stops
  (naming the R engine) where DESeq2 would use a local dispersion fit.
- **Desktop app** (macOS, Linux): the page with native kallisto for full-depth counts from disk and DESeq2 in R on
  this computer.

### If you used the web page before this release
Until 2026-12-29, the page counted every library as unstranded. Reads of a stranded library could then also count for a
gene on the other strand. Count stranded libraries again with the correct setting. Unstranded libraries are not affected,
and the command-line tool is not affected: it already had `--strandedness`.

### Licence
GPL-3.0-only. The web page and the binaries include a WebAssembly build of kallisto 0.52.0 (BSD-2-Clause, with Bifrost,
BooPHF, CRoaring, libdivide and zlib) and fflate (MIT); their licences are in `site/vendor/`. The DESeq2 port follows
DESeq2 (LGPL ≥ 3) and R's `lowess`/`loess` (GPL ≥ 2).
