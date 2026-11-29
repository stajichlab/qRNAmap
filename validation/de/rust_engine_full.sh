#!/usr/bin/env bash
# Phase 7 of docs/superpowers/specs/2026-11-27-deseq2-rust-design.md: `qrnamap de --engine rust` against DESeq2 on the
# full datasets (HPCC, in a job; run from the repository root).
#
#   validation/de/rust_engine_full.sh FULL_INPUTS FULL_DUMPS WORK_DIR
#
# FULL_INPUTS/<run>/ holds counts.tsv, coldata.tsv and spec.tsv, FULL_DUMPS/<run>/ DESeq2's dump of the same run
# (deseq2_dump.R: run.tsv, genes.tsv, ...), as make_deseq2_fixtures.sh writes them under inputs/full and dumps/full.
# For each run:
#   1. the stage-by-stage checks of crates/qrnamap-core/tests/deseq_results.rs (QRNAMAP_DESEQ_FIXTURES) against the dump;
#   2. `qrnamap de` with both engines on the same sheet, timed with /usr/bin/time -v (wall time, peak memory);
#   3. compare_engines.py on the two results.csv files.
# Writes WORK_DIR/stages.log, WORK_DIR/engines.tsv (one row per run), WORK_DIR/timing.tsv, WORK_DIR/outside.log and
# WORK_DIR/runs/<run>/{r,rust}.* . QRNAMAP_RSCRIPT names the Rscript with DESeq2 for the R engine.
set -euo pipefail

if [[ $# -ne 3 ]]; then
  sed -n '2,15p' "$0"
  exit 2
fi
inputs=$(realpath "$1")
dumps=$(realpath "$2")
mkdir -p "$3"
work=$(realpath "$3")
repo=$(pwd)
[[ -f "$repo/validation/de/compare_engines.py" ]] || { echo "run from the repository root" >&2; exit 2; }

cargo build --release -q -p qrnamap-cli
bin="${CARGO_TARGET_DIR:-$repo/target}/release/qrnamap"

# 1. Stage by stage: one folder per run with the inputs and the dump side by side.
stage="$work/stage"
rm -rf "$stage"
for d in "$dumps"/*/; do
  run=$(basename "$d")
  mkdir -p "$stage/$run"
  ln -s "$inputs/$run"/* "$stage/$run/"
  ln -s "$d"* "$stage/$run/"
done
set +e
QRNAMAP_DESEQ_FIXTURES="$stage" cargo test --release -q -p qrnamap-core --test deseq_results -- --nocapture \
  >"$work/stages.log" 2>&1
echo "stage checks exit status: $?" >>"$work/stages.log"
set -e

# 2 and 3. Both engines through the command line.
python3 "$repo/validation/de/compare_engines.py" --header >"$work/engines.tsv"
printf 'run\tengine\twall_s\tmax_rss_kb\texit\n' >"$work/timing.tsv"
: >"$work/outside.log"
for d in "$dumps"/*/; do
  run=$(basename "$d")
  out="$work/runs/$run"
  mkdir -p "$out"
  # The sample sheet the CLI takes: coldata.tsv with a fastq1 column (never read by `de`); numeric columns marked.
  awk -F'\t' -v OFS='\t' 'NR == 1 { $1 = "sample\tfastq1"; for (i = 2; i <= NF; i++) if ($i == "score") $i = $i ":numeric"; print; next }
    { s = $1; $1 = s "\t" s ".fq.gz"; print }' "$inputs/$run/coldata.tsv" >"$out/samples.tsv"
  design=$(awk -F'\t' '$1 == "design" { print $2 }' "$inputs/$run/spec.tsv")
  contrast=$(awk -F'\t' '$1 == "contrast" { print $2 }' "$inputs/$run/spec.tsv")
  for engine in r rust; do
    set +e
    /usr/bin/time -v -o "$out/$engine.time" "$bin" de --engine "$engine" --counts "$inputs/$run/counts.tsv" \
      --samples "$out/samples.tsv" --design "$design" --contrast "$contrast" --out "$out/$engine" \
      --tmpdir "${SCRATCH:-${TMPDIR:-/tmp}}" >"$out/$engine.stdout" 2>"$out/$engine.stderr"
    status=$?
    set -e
    wall=$(awk -F': ' '/Elapsed \(wall clock\)/ { n = split($2, t, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + t[i]; print s }' "$out/$engine.time")
    rss=$(awk -F': ' '/Maximum resident set size/ { print $2 }' "$out/$engine.time")
    printf '%s\t%s\t%s\t%s\t%s\n' "$run" "$engine" "$wall" "$rss" "$status" >>"$work/timing.tsv"
  done
  # Optim rows of DESeq2's run (a documented divergence).
  awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "optimRow") c = i; next } $c == "TRUE" { print $1 }' \
    "$d/genes.tsv" >"$out/optim_rows.txt"
  if [[ -f "$out/r.results.csv" && -f "$out/rust.results.csv" ]]; then
    python3 "$repo/validation/de/compare_engines.py" "$run" "$out/r.results.csv" "$out/rust.results.csv" \
      "$out/optim_rows.txt" >>"$work/engines.tsv" 2>>"$work/outside.log" || true
  else
    printf '%s\tmissing output (see runs/%s/*.stderr)\n' "$run" "$run" >>"$work/engines.tsv"
  fi
done
echo "done: $work/engines.tsv, $work/timing.tsv, $work/stages.log, $work/outside.log"
