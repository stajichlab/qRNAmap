#!/usr/bin/env bash
# Phase 7 of docs/superpowers/specs/2026-11-27-deseq2-rust-design.md, the C. neoformans H99 lkh1 dataset (GSE233612 /
# PRJNA976751, basal condition, 3 wild type against 3 lkh1 deletion) in full: counts from the full reads, DESeq2's dump,
# and the comparison of `qrnamap de --engine rust` with DESeq2 (rust_engine_full.sh). HPCC, in a job (it needs $SCRATCH),
# from the repository root, with the pixi environment's tools (kallisto, R with DESeq2) on PATH.
#
#   validation/de/lkh1_full.sh GENOME.fna.gz GENES.gff.gz WORK_DIR
#
# GENOME and GENES: RefSeq H99, GCF_000149245.1 (CNA3), the reference of the page's cneo-lkh1 test set.
# The reads (about 7 GB) go to $SCRATCH: ENA URLs and MD5s from
# validation/browser-page/measure/results/cneo_prjna976751_ena.tsv. Counts: `qrnamap run --mode quant` (kallisto,
# unstranded), as validation/browser-page/run_cli_expected.sh makes the test set's counts from the preview reads.
# WORK_DIR keeps only small files: inputs/cneo_lkh1/{counts.tsv,coldata.tsv,spec.tsv,mapping_summary.tsv},
# dumps/cneo_lkh1/ (deseq2_dump.R) and out/ (rust_engine_full.sh).
set -euo pipefail

if [[ $# -ne 3 ]]; then
  sed -n '2,15p' "$0"
  exit 2
fi
genome=$(realpath "$1")
gff=$(realpath "$2")
mkdir -p "$3"
work=$(realpath "$3")
repo=$(pwd)
here="$repo/validation/de"
[[ -f "$here/rust_engine_full.sh" ]] || { echo "run from the repository root" >&2; exit 2; }
[[ -n "${SCRATCH:-}" && -d "$SCRATCH" ]] || { echo "\$SCRATCH is not set: run inside a job" >&2; exit 2; }
ena="$repo/validation/browser-page/measure/results/cneo_prjna976751_ena.tsv"
threads=${SLURM_CPUS_PER_TASK:-4}

cargo build --release -q -p qrnamap-cli
bin="${CARGO_TARGET_DIR:-$repo/target}/release/qrnamap"

# The six basal runs, in the page's sample names.
samples="WT_1 SRR24750781 wild_type
WT_2 SRR24750780 wild_type
WT_3 SRR24750777 wild_type
lkh1_1 SRR24750779 lkh1_delta
lkh1_2 SRR24750774 lkh1_delta
lkh1_3 SRR24750773 lkh1_delta"

# 1. Reads from ENA, MD5-checked.
reads="$SCRATCH/lkh1_reads"
mkdir -p "$reads"
while read -r _ run _; do
  row=$(awk -F'\t' -v r="$run" '$1 == r' "$ena")
  [[ -n "$row" ]] || { echo "$run is not in $ena" >&2; exit 1; }
  IFS=';' read -r -a urls <<<"$(cut -f11 <<<"$row")"
  IFS=';' read -r -a md5s <<<"$(cut -f10 <<<"$row")"
  for k in 0 1; do
    f="$reads/$(basename "${urls[$k]}")"
    curl -sS --fail --retry 5 -C - -o "$f" "https://${urls[$k]}"
    echo "${md5s[$k]}  $f" | md5sum -c --quiet - || { echo "MD5 mismatch: $f" >&2; exit 1; }
  done
done <<<"$samples"

# 2. Counts with qrnamap.
sheet="$SCRATCH/lkh1_samples.tsv"
{
  printf 'sample\tfastq1\tfastq2\tgenotype\n'
  while read -r name run genotype; do
    printf '%s\t%s\t%s\t%s\n' "$name" "$reads/${run}_1.fastq.gz" "$reads/${run}_2.fastq.gz" "$genotype"
  done <<<"$samples"
} >"$sheet"
"$bin" run --samples "$sheet" --reference "$genome" --gff "$gff" --mode quant --quantifier kallisto \
  --threads "$threads" --out "$SCRATCH/lkh1_run" --tmpdir "$SCRATCH"

in="$work/inputs/cneo_lkh1"
mkdir -p "$in"
zstd -dcq "$SCRATCH/lkh1_run/counts.tsv.zst" >"$in/counts.tsv"
zstd -dcq "$SCRATCH/lkh1_run/mapping_summary.tsv.zst" >"$in/mapping_summary.tsv"
{
  printf 'sample\tgenotype\n'
  while read -r name _ genotype; do printf '%s\t%s\n' "$name" "$genotype"; done <<<"$samples"
} >"$in/coldata.tsv"
printf 'design\t~ genotype\ncontrast\tgenotype,lkh1_delta,wild_type\nref\twild_type\npurpose\tC. neoformans H99 lkh1 deletion vs wild type, basal, 3 vs 3, full reads\n' \
  >"$in/spec.tsv"

# 3. DESeq2's dump, then both engines against it.
Rscript "$here/deseq2_dump.R" "$in/counts.tsv" "$in/coldata.tsv" "~ genotype" genotype,lkh1_delta,wild_type wild_type \
  "$work/dumps/cneo_lkh1"
QRNAMAP_RSCRIPT="${QRNAMAP_RSCRIPT:-$(command -v Rscript)}" bash "$here/rust_engine_full.sh" \
  "$work/inputs" "$work/dumps" "$work/out"
