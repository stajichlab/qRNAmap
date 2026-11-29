#!/usr/bin/env bash
# Fixture test of page_de.mjs and compare_de.py on a small synthetic matrix, and of compare_engines.py on a DESeq2
# fixture against `qrnamap de --engine rust` (no R needed; builds qrnamap).
#   bash validation/de/test_scripts.sh
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
node -e '
let s = 3; const r = () => ((s = (s * 1103515245 + 12345) % 2147483648) / 2147483648);
const n = ["c1","c2","c3","t1","t2","t3"]; const L = ["gene\t" + n.join("\t")];
for (let g = 0; g < 300; g++) { const mu = 50 + 2000 * r();
  L.push("g" + g + "\t" + n.map((x) => Math.round(mu * (x[0] === "t" && g < 15 ? 4 : 1) * Math.exp(0.15 * (r() + r() + r() - 1.5)))).join("\t")); }
require("fs").writeFileSync(process.argv[1] + "/counts.tsv", L.join("\n") + "\n");
require("fs").writeFileSync(process.argv[1] + "/coldata.tsv", "sample\tcondition\n" + n.map((x) => x + "\t" + (x[0] === "t" ? "trt" : "ctl")).join("\n") + "\n");
' "$T"
node "$HERE/page_de.mjs" "$T/counts.tsv" "$T/coldata.tsv" condition trt ctl "$T/page.tsv" | grep -q "300 genes" || { echo "FAIL: page_de"; exit 1; }
[[ $(head -1 "$T/page.tsv") == $'gene\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj' ]] || { echo "FAIL: header"; exit 1; }
python3 "$HERE/compare_de.py" "$T/page.tsv" "$T/page.tsv" > "$T/cmp"
grep -q "reference only 0, other only 0" "$T/cmp" && grep -q "log2FoldChange: Pearson 1.0000, Spearman 1.0000" "$T/cmp" || { cat "$T/cmp"; echo "FAIL: self-compare"; exit 1; }
grep -Eq "padj < 0.05: both (1[5-9]|2[0-9])," "$T/cmp" || { cat "$T/cmp"; echo "FAIL: the 15 changed genes"; exit 1; }
# compare_engines.py: DESeq2's own results of a fixture (as the R engine's results.csv) against the Rust engine.
FX="$HERE/../../crates/qrnamap-core/tests/data/deseq/yeast_3v3"
python3 - "$FX/genes.tsv" "$T/r.results.csv" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
cols = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
with open(sys.argv[2], "w", newline="") as fh:
    w = csv.writer(fh, quoting=csv.QUOTE_NONNUMERIC)
    w.writerow(["gene"] + cols)
    for r in rows:
        fh.write('"%s",%s\n' % (r["gene"], ",".join(r["res_" + c] for c in cols)))
PY
awk -F'\t' 'NR == 1 { $1 = "sample\tfastq1"; print; next } { s = $1; $1 = s "\t" s ".fq.gz"; print }' OFS='\t' "$FX/coldata.tsv" > "$T/samples.tsv"
cargo run -q -p qrnamap-cli -- de --engine rust --counts "$FX/counts.tsv" --samples "$T/samples.tsv" \
  --design '~ condition' --contrast condition,snf2,wt --out "$T/rust" --tmpdir "$T" > /dev/null 2>&1
python3 "$HERE/compare_engines.py" yeast_3v3 "$T/r.results.csv" "$T/rust.results.csv" > "$T/eng" 2> "$T/eng.err" \
  || { cat "$T/eng" "$T/eng.err"; echo "FAIL: compare_engines on the fixture"; exit 1; }
awk -F'\t' '$9 != $10 || $9 == 0 || $11 != 0 || $12 != 0 { exit 1 }' "$T/eng" || { cat "$T/eng"; echo "FAIL: engines row"; exit 1; }
# A planted difference must be caught: one log2 fold change shifted by 0.5.
awk -F, -v OFS=, 'NR == 3 { $3 = $3 + 0.5 } { print }' "$T/rust.results.csv" > "$T/bad.csv"
if python3 "$HERE/compare_engines.py" yeast_3v3 "$T/r.results.csv" "$T/bad.csv" > /dev/null 2>&1; then
  echo "FAIL: compare_engines missed a shifted log2 fold change"; exit 1
fi
echo "ok: DE comparison scripts"
