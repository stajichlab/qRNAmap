//! `qrnamap de --engine rust` (the Rust port of DESeq2) against DESeq2's own results on the fixtures of qrnamap-core
//! (`crates/qrnamap-core/tests/data/deseq/`, made by `validation/de/build_deseq2_fixtures.R`). The stage-by-stage checks
//! are in qrnamap-core; this checks the command's files: `results.csv` (the design's tolerances, the NA pattern and the
//! padj < 0.05 calls), `normalized.csv`, `versions.txt`, no VST file, and the errors that only the CLI has.
//! No R is needed.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::Command;

use qrnamap_cli::de::{run_de, DeArgs, DeRunError, Engine};
use qrnamap_core::de::{DeError, Shrink};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../qrnamap-core/tests/data/deseq").join(name)
}

fn tsv(path: &Path) -> Vec<Vec<String>> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.is_empty())
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

fn kv(path: &Path) -> HashMap<String, String> {
    tsv(path).into_iter().map(|r| (r[0].clone(), r[1].clone())).collect()
}

fn csv(path: &Path) -> Vec<Vec<String>> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .map(|l| l.split(',').map(|f| f.trim_matches('"').to_string()).collect())
        .collect()
}

fn num(s: &str) -> f64 {
    if s == "NA" {
        f64::NAN
    } else {
        s.parse().unwrap()
    }
}

/// The fixture's inputs as the CLI takes them: its counts.tsv, and a sample sheet from coldata.tsv (numeric columns
/// as `name:numeric`). Returns the arguments with outputs under `dir`.
fn args(name: &str, dir: &Path, numeric: &[&str]) -> DeArgs {
    let fx = fixture(name);
    let rows = tsv(&fx.join("coldata.tsv"));
    let head: Vec<String> =
        rows[0][1..].iter().map(|c| if numeric.contains(&c.as_str()) { format!("{c}:numeric") } else { c.clone() }).collect();
    let mut sheet = format!("sample\tfastq1\t{}\n", head.join("\t"));
    for r in &rows[1..] {
        sheet.push_str(&format!("{}\t{}.fq.gz\t{}\n", r[0], r[0], r[1..].join("\t")));
    }
    let sheet_path = dir.join("samples.tsv");
    std::fs::write(&sheet_path, sheet).unwrap();
    let spec = kv(&fx.join("spec.tsv"));
    DeArgs {
        counts: fx.join("counts.tsv"),
        samples: sheet_path,
        design: spec["design"].clone(),
        contrast: spec["contrast"].clone(),
        shrink: None,
        out: dir.join("out").join("de"),
        tmpdir: Some(dir.join("tmp")),
        rscript: Some(PathBuf::from("/nonexistent/Rscript")), // the Rust engine never starts R
        engine: Engine::Rust,
    }
}

/// Run the fixture and compare the files with DESeq2's values.
fn check(name: &str, numeric: &[&str]) {
    let dir = tempfile::tempdir().unwrap();
    let a = args(name, dir.path(), numeric);
    let out = run_de(&a).unwrap_or_else(|e| panic!("{name}: {e}"));
    assert_eq!(out.deseq2_version, "1.50.2 (Rust port)");
    let prefix = dir.path().join("out").join("de");
    let file = |s: &str| PathBuf::from(format!("{}{s}", prefix.display()));
    assert_eq!(out.files, vec![file(".results.csv"), file(".normalized.csv"), file(".versions.txt")]);
    assert!(!file(".vst.csv").exists(), "{name}: the Rust engine writes no VST file");

    let versions = std::fs::read_to_string(file(".versions.txt")).unwrap();
    assert!(versions.lines().any(|l| l == "engine: rust"), "{versions}");
    assert!(versions.lines().any(|l| l == format!("contrast: {}", a.contrast)), "{name}: {versions}");
    assert!(versions.lines().any(|l| l.starts_with("design: ~")), "{name}: {versions}");

    let fx = fixture(name);
    let genes = tsv(&fx.join("genes.tsv"));
    let col = |c: &str| genes[0].iter().position(|h| h == c).unwrap();
    let res = csv(&file(".results.csv"));
    assert_eq!(res[0], ["gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]);
    assert_eq!(res.len(), genes.len(), "{name}: one row per gene");
    let mut called = 0;
    for (g, r) in genes[1..].iter().zip(&res[1..]) {
        assert_eq!(r[0], g[0]);
        let v: Vec<f64> = r[1..].iter().map(|s| num(s)).collect();
        let (bm, lfc, se, _stat, p, padj) = (v[0], v[1], v[2], v[3], v[4], v[5]);
        if padj < 0.05 {
            called += 1;
        }
        for (mine, c) in [(p, "res_pvalue"), (padj, "res_padj"), (lfc, "res_log2FoldChange")] {
            assert_eq!(mine.is_nan(), num(&g[col(c)]).is_nan(), "{name} {} {c}: NA pattern", g[0]);
        }
        let rbm = num(&g[col("res_baseMean")]);
        assert!((bm - rbm).abs() <= 1e-12 * rbm.max(1e-300) + 1e-12, "{name} {}: baseMean {bm} vs {rbm}", g[0]);
        if g[col("optimRow")] == "TRUE" || lfc.is_nan() {
            continue; // the quasi-Newton fallback rows are a documented divergence
        }
        let rse = num(&g[col("res_lfcSE")]);
        let dl = (lfc - num(&g[col("res_log2FoldChange")])).abs() / rse.max(1.0);
        let ds = if rse == 0.0 { se.abs() } else { (se - rse).abs() / rse };
        let rp = num(&g[col("res_pvalue")]);
        let dp = if !p.is_nan() && rp > 1e-300 && rp < 1.0 {
            (p.log10() - rp.log10()).abs() / (-rp.log10()).max(1.0)
        } else {
            0.0
        };
        assert!(dl < 1e-3 && ds < 1e-4 && dp < 1e-4, "{name} {}: LFC {dl}, lfcSE {ds}, -log10 p {dp}", g[0]);
    }
    assert_eq!(called.to_string(), kv(&fx.join("run.tsv"))["n_padj_0.05"], "{name}: padj < 0.05 calls");

    // normalized.csv: counts / DESeq2's size factors.
    let sf: HashMap<String, f64> = tsv(&fx.join("sizefactors.tsv"))[1..].iter().map(|r| (r[0].clone(), num(&r[1]))).collect();
    let counts = tsv(&fx.join("counts.tsv"));
    let norm = csv(&file(".normalized.csv"));
    assert_eq!(norm[0], counts[0]);
    for (c, n) in counts[1..].iter().zip(&norm[1..]) {
        assert_eq!(c[0], n[0]);
        for j in 1..c.len() {
            let want = num(&c[j]) / sf[&counts[0][j]];
            assert!((num(&n[j]) - want).abs() <= 1e-9 * want.max(1.0), "{name} {} {}: {} vs {want}", c[0], counts[0][j], n[j]);
        }
    }
}

#[test]
fn yeast_3v3() {
    check("yeast_3v3", &[]);
}

#[test]
fn yeast_batch_3v3() {
    check("yeast_batch_3v3", &[]);
}

#[test]
fn yeast_null_3v3() {
    check("yeast_null_3v3", &[]);
}

#[test]
fn yeast_numeric_3v3() {
    check("yeast_numeric_3v3", &["score"]);
}

#[test]
fn yeast_2v2() {
    check("yeast_2v2", &[]);
}

#[test]
fn yeast_2v5() {
    check("yeast_2v5", &[]);
}

#[test]
fn yeast_7v7_outliers() {
    check("yeast_7v7_outliers", &[]);
}

#[test]
fn yeast_8v3_replace() {
    check("yeast_8v3_replace", &[]);
}

#[test]
fn pasilla() {
    check("pasilla_condition", &[]);
    check("pasilla_type_condition", &[]);
    check("pasilla_interaction", &[]);
}

#[test]
fn afum() {
    check("afum_condition", &[]);
    check("afum_strain_condition", &[]);
}

/// A group of one: the CLI refuses it for both engines (DESeq2 itself would run).
#[test]
fn group_of_one_is_refused_before_the_fit() {
    let dir = tempfile::tempdir().unwrap();
    match run_de(&args("yeast_1v3", dir.path(), &[])) {
        Err(DeRunError::De(DeError::TooFewReplicates { n: 1, .. })) => {}
        other => panic!("expected TooFewReplicates, got {other:?}"),
    }
}

/// A parametric trend that does not fit: the port stops and points at the R engine; no result files are left.
#[test]
fn trend_failure_names_the_r_engine() {
    let dir = tempfile::tempdir().unwrap();
    let a = args("sim_trend_fails", dir.path(), &[]);
    let prefix = dir.path().join("out").join("de");
    std::fs::create_dir_all(prefix.parent().unwrap()).unwrap();
    let stale = PathBuf::from(format!("{}.results.csv", prefix.display()));
    std::fs::write(&stale, "old").unwrap();
    let e = run_de(&a).unwrap_err();
    assert!(matches!(e, DeRunError::Port(qrnamap_core::deseq::DeseqError::Unsupported(_))), "{e:?}");
    assert!(e.to_string().contains("--engine r"), "{e}");
    assert!(!stale.exists(), "an old results file must not survive a failed run");
}

#[test]
fn shrink_needs_the_r_engine() {
    let dir = tempfile::tempdir().unwrap();
    let mut a = args("yeast_3v3", dir.path(), &[]);
    a.shrink = Some(Shrink::Normal);
    let e = run_de(&a).unwrap_err();
    assert!(matches!(e, DeRunError::EngineOption(_)), "{e:?}");
    assert!(e.to_string().contains("--engine r"), "{e}");
}

/// The command line: `--engine rust` runs without R on PATH; `--engine rust --shrink` is refused.
#[test]
fn command_line_engine_flag() {
    let dir = tempfile::tempdir().unwrap();
    let a = args("yeast_3v3", dir.path(), &[]);
    let bin = env!("CARGO_BIN_EXE_qrnamap");
    let run = |extra: &[&str]| {
        Command::new(bin)
            .args(["de", "--counts"])
            .arg(&a.counts)
            .arg("--samples")
            .arg(&a.samples)
            .args(["--design", &a.design, "--contrast", &a.contrast, "--out"])
            .arg(&a.out)
            .arg("--tmpdir")
            .arg(dir.path().join("tmp"))
            .args(extra)
            .env("PATH", "/nonexistent")
            .env_remove("QRNAMAP_RSCRIPT")
            .output()
            .unwrap()
    };
    let ok = run(&["--engine", "rust"]);
    assert!(ok.status.success(), "{}", String::from_utf8_lossy(&ok.stderr));
    assert_eq!(String::from_utf8_lossy(&ok.stdout).trim(), "DESeq2 1.50.2 (Rust port)");
    let bad = run(&["--engine", "rust", "--shrink", "normal"]);
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("--engine r"));
}
