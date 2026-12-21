# Code review — qRNAmap (2026-12-20)

Canonical, tracked review artifact in `docs/reviews/2026-12-20-code-review/`.

## Location & History

This review was originally drafted during an extensive codebase audit on 2026-12-20. It is committed to git in `docs/reviews/2026-12-20-code-review/` as the single source of truth.

An earlier scratch draft in `bench/` was lost when a concurrent agent session executed `rm -rf bench` during disk cleanup; the files were fully recovered from the session database, re-verified, and moved here into tracked docs.

## What is here

```
REVIEW.md                              the consolidated, deduplicated, severity-ordered review — start here
VERIFICATION.md                        how each finding was verified (commands run, reproductions, and what was REFUTED)
audits/01-cli.md                       raw audit: crates/qrnamap-cli
audits/02-wasm-site.md                 raw audit: crates/qrnamap-wasm + site/
audits/03-io-catalog-fetch-desktop.md  raw audit: qseq-io, genome-catalog, genome-fetch, apps/desktop
audits/04-core.md                      raw audit: crates/qrnamap-core (DESeq2 port numerics)
```

The raw audits are the subagents' reports, reproduced verbatim. They contain findings that the
consolidated review refutes or downgrades — `VERIFICATION.md` says which and why. Use `REVIEW.md`
for the work list; use the raw audits for the detail behind each item.

## Method

- Every source file in the six workspace crates and `apps/desktop` was read.
- `cargo test --workspace` was run: 640 tests, 0 failures, 0 ignored.
- `cargo test -p qrnamap-core` was run: 20 suites, 0 failed.
- `cargo clippy --workspace --all-targets`: 6 library warnings, no errors.
- `cargo fmt --all --check`: 232 diff hunks (formatting drift, not a defect).
- The wasm32 DESeq2 fixture suite was built and run: `node --test crates/qrnamap-wasm/tests/deseq.test.mjs` — 17/17 pass.
- The page unit tests were run: `node --test validation/browser-page/tests/units.test.mjs` — 28/28 pass.
- The CLI was built and run end to end against synthetic fixtures (genome + GFF3 + FASTQ) to
  reproduce the path traversal and the `run --step all` data loss.
- A WASM-vs-native parity fixture was built and compared byte for byte
  (`fasta`, `tx2gene`, `genes_tsv`, `gene_info_tsv` all MATCH).
- The DESeq2 port was checked against the actual DESeq2 source
  (`thelovelab/DESeq2@devel`, `R/fitNbinomGLMs.R`), not from memory.
- A probe crate outside the repo reproduced the `expand_terms` shift overflow in both the debug and
  the release profile.
- The live GitHub Actions run history was checked with `gh run list` to establish which workflows
  actually run on push.

## Status

Complete. All six workspace crates, `apps/desktop`, `site/` and the CI workflows were audited:
37 findings — 4 HIGH, 15 MEDIUM, 18 LOW, 0 CRITICAL. See `REVIEW.md`.

## How to regenerate / extend

The repo state reviewed was commit `fd862cb` ("release: v0.2.0 (beta)"), working tree clean
except a pre-existing untracked `assets/.DS_Store`. To re-check a finding later, the file:line
references in `REVIEW.md` point at that commit.
