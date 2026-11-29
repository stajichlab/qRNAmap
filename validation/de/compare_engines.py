#!/usr/bin/env python3
"""Compare the results.csv of `qrnamap de --engine rust` with that of `--engine r` (same inputs), with the tolerances of
docs/superpowers/specs/2026-11-27-deseq2-rust-design.md:

- the same genes in the same order, and the same NA pattern of log2FoldChange, pvalue and padj;
- baseMean relative 1e-9; log2 fold change |delta| < 1e-3 * max(1, lfcSE); lfcSE relative 1e-4;
- -log10 p relative 1e-4 * max(1, -log10 p) where 1e-300 < p < 1;
- padj < 0.05 calls: every discordant gene listed; each must have both padj within 1e-3 of 0.05.

Genes in OPTIM_ROWS (one gene id per line: the rows DESeq2 refit with optim, a documented divergence) are held to the
NA pattern only.

Usage: compare_engines.py NAME R.results.csv RUST.results.csv [OPTIM_ROWS]
Prints one TSV row (no header; `--header` prints it) and, on stderr, every gene outside a tolerance. Exit status 1 if
any gene is outside a tolerance.
"""
import csv
import math
import sys

HEADER = [
    "name", "genes", "compared", "optim_rows", "worst_lfc_per_se", "worst_lfcse_rel", "worst_mlog10p_rel",
    "na_mismatch", "calls_r", "calls_rust", "discordant", "outside_tolerance",
]


def num(s):
    return math.nan if s in ("NA", "") else float(s)


def read(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    return rows


def main(argv):
    if argv[1:] == ["--header"]:
        print("\t".join(HEADER))
        return 0
    if len(argv) not in (4, 5):
        sys.exit(__doc__)
    name, r_path, rust_path = argv[1:4]
    optim = set()
    if len(argv) == 5:
        with open(argv[4]) as fh:
            optim = {l.strip() for l in fh if l.strip()}
    r, rust = read(r_path), read(rust_path)
    if [x["gene"] for x in r] != [x["gene"] for x in rust]:
        sys.exit(f"{name}: the two files have different genes or gene order")
    worst = {"lfc": 0.0, "se": 0.0, "p": 0.0}
    na_mismatch = compared = calls_r = calls_rust = discordant = bad = 0
    for a, b in zip(r, rust):
        g = a["gene"]
        va = {k: num(a[k]) for k in ("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")}
        vb = {k: num(b[k]) for k in va}
        calls_r += va["padj"] < 0.05
        calls_rust += vb["padj"] < 0.05
        for k in ("log2FoldChange", "pvalue", "padj"):
            if math.isnan(va[k]) != math.isnan(vb[k]):
                na_mismatch += 1
                bad += 1
                print(f"{name}\t{g}\t{k} NA pattern: R {a[k]} Rust {b[k]}", file=sys.stderr)
        if abs(vb["baseMean"] - va["baseMean"]) > 1e-9 * max(va["baseMean"], 1e-300):
            bad += 1
            print(f"{name}\t{g}\tbaseMean R {a['baseMean']} Rust {b['baseMean']}", file=sys.stderr)
        if not math.isnan(va["padj"]) and not math.isnan(vb["padj"]) and (va["padj"] < 0.05) != (vb["padj"] < 0.05):
            discordant += 1
            near = abs(va["padj"] - 0.05) <= 1e-3 and abs(vb["padj"] - 0.05) <= 1e-3
            bad += not near
            print(f"{name}\t{g}\tdiscordant call: padj R {a['padj']} Rust {b['padj']}" + ("" if near else " (not near 0.05)"),
                  file=sys.stderr)
        if g in optim or math.isnan(va["log2FoldChange"]) or math.isnan(vb["log2FoldChange"]):
            continue
        compared += 1
        se = va["lfcSE"]
        dl = abs(vb["log2FoldChange"] - va["log2FoldChange"]) / max(1.0, se)
        ds = abs(vb["lfcSE"]) if se == 0 else abs(vb["lfcSE"] - se) / se
        p, q = va["pvalue"], vb["pvalue"]
        dp = 0.0
        if not math.isnan(p) and not math.isnan(q) and 1e-300 < p < 1 and q > 0:
            dp = abs(math.log10(q) - math.log10(p)) / max(1.0, -math.log10(p))
        worst["lfc"], worst["se"], worst["p"] = max(worst["lfc"], dl), max(worst["se"], ds), max(worst["p"], dp)
        if dl >= 1e-3 or ds >= 1e-4 or dp >= 1e-4:
            bad += 1
            print(f"{name}\t{g}\tLFC {dl:.2e}/SE, lfcSE {ds:.2e}, -log10 p {dp:.2e} (R {a['log2FoldChange']} {a['lfcSE']} "
                  f"{a['pvalue']}; Rust {b['log2FoldChange']} {b['lfcSE']} {b['pvalue']})", file=sys.stderr)
    print("\t".join(str(v) for v in [
        name, len(r), compared, len(optim), f"{worst['lfc']:.1e}", f"{worst['se']:.1e}", f"{worst['p']:.1e}",
        na_mismatch, calls_r, calls_rust, discordant, bad,
    ]))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
