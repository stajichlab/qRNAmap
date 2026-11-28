//! `deseq_native`, the page's entry to the Rust port of DESeq2, on fixtures of `qrnamap-core`
//! (`crates/qrnamap-core/tests/data/deseq/`): from the matrix TSV and a sample sheet, as the page sends them, to the
//! results DESeq2 reported (padj calls and NA pattern; the core tests check every stage), and the refusals.

use qrnamap_wasm::deseq_native;
use serde_json::{json, Value};
use std::fs;
use std::path::PathBuf;

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../qrnamap-core/tests/data/deseq").join(name)
}

fn read(name: &str, file: &str) -> String {
    fs::read_to_string(fixture(name).join(file)).unwrap()
}

/// A sample sheet from the fixture's coldata: `sample`, a placeholder `fastq1`, the covariates (`numeric` columns get
/// the `:numeric` suffix).
fn sheet(name: &str, numeric: &[&str]) -> String {
    let coldata = read(name, "coldata.tsv");
    let mut lines = coldata.lines();
    let head: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .skip(1)
        .map(|c| if numeric.contains(&c) { format!("{c}:numeric") } else { c.to_string() })
        .collect();
    let mut out = format!("sample\tfastq1\t{}\n", head.join("\t"));
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        out.push_str(&format!("{}\t{}.fq.gz\t{}\n", f[0], f[0], f[1..].join("\t")));
    }
    out
}

fn spec(name: &str, key: &str) -> String {
    read(name, "spec.tsv").lines().find_map(|l| l.strip_prefix(&format!("{key}\t")).map(str::to_string)).unwrap()
}

fn run(name: &str, numeric: &[&str]) -> Value {
    let req = json!({
        "counts_tsv": read(name, "counts.tsv"),
        "samples_tsv": sheet(name, numeric),
        "design": spec(name, "design"),
        "contrast": spec(name, "contrast"),
    });
    serde_json::from_str(&deseq_native(&req.to_string())).unwrap()
}

#[test]
fn page_requests_give_deseq2_results() {
    for (name, numeric) in [
        ("yeast_3v3", &[][..]),
        ("yeast_numeric_3v3", &["score"][..]),
        ("pasilla_interaction", &[][..]),
        ("yeast_3level", &[][..]),
        ("yeast_8v3_replace", &[][..]),
    ] {
        let out = run(name, numeric);
        assert_eq!(out["ok"], true, "{name}: {out}");
        let genes = read(name, "genes.tsv");
        let mut lines = genes.lines();
        let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let ip = head.iter().position(|h| *h == "res_padj").unwrap();
        let rows = out["rows"].as_array().unwrap();
        let mut n = 0;
        for (row, line) in rows.iter().zip(lines) {
            let f: Vec<&str> = line.split('\t').collect();
            assert_eq!(row["gene"], f[0]);
            let want = f[ip];
            match row["padj"].as_f64() {
                None => assert_eq!(want, "NA", "{name} {}: padj", f[0]),
                Some(got) => {
                    let w: f64 = want.parse().unwrap_or_else(|_| panic!("{name} {}: R padj NA, port {got}", f[0]));
                    assert_eq!(got < 0.05, w < 0.05, "{name} {}: padj R {w} port {got}", f[0]);
                    // yeast_3level: the fixture keeps `a` as the reference to test DESeq2's contrast between two
                    // non-reference levels; the page (as `qrnamap de`) makes the contrast's denominator the reference, a
                    // reparameterization that changes the fit only through the 1e-6 ridge, so values agree to ~1e-5.
                    let tol = if name == "yeast_3level" { 1e-4 } else { 1e-9 };
                    assert!((got - w).abs() <= tol * w.max(1e-300) + 1e-12, "{name} {}: padj R {w} port {got}", f[0]);
                    n += (got < 0.05) as usize;
                }
            }
        }
        assert_eq!(rows.len(), genes.lines().count() - 1, "{name}");
        let want_calls = read(name, "run.tsv").lines().find_map(|l| l.strip_prefix("n_padj_0.05\t").map(str::to_string)).unwrap();
        assert_eq!(n.to_string(), want_calls, "{name}");
        assert_eq!(out["diagnostics"]["samples"].as_array().unwrap().len(), out["diagnostics"]["size_factors"].as_array().unwrap().len());
    }
    // The interaction design says what its contrast means.
    let out = run("pasilla_interaction", &[]);
    assert!(out["notes"].as_array().unwrap().iter().any(|n| n.as_str().unwrap().contains("interaction")));
    // Replacement is reported.
    let out = run("yeast_8v3_replace", &[]);
    assert_eq!(out["diagnostics"]["replaced"].as_array().unwrap().len(), 6);
}

#[test]
fn refusals_and_bad_requests() {
    let out = run("sim_trend_fails", &[]);
    assert_eq!(out["ok"], false);
    assert_eq!(out["kind"], "unsupported");
    assert!(out["error"].as_str().unwrap().contains("R engine"), "{out}");

    let name = "yeast_3v3";
    let base = json!({"counts_tsv": read(name, "counts.tsv"), "samples_tsv": sheet(name, &[]), "design": "~ condition", "contrast": "condition,snf2,wt"});
    let with = |k: &str, v: &str| {
        let mut r = base.clone();
        r[k] = json!(v);
        serde_json::from_str::<Value>(&deseq_native(&r.to_string())).unwrap()
    };
    for (k, v, needle) in [
        ("design", "~ nosuch", "design"),
        ("contrast", "condition,snf2,zzz", "not a level"),
        ("design", "~ condition +", "design"),
        ("counts_tsv", "gene\tx\ng1\t1\n", "not in the sample sheet"),
    ] {
        let out = with(k, v);
        assert_eq!(out["ok"], false, "{k}={v}: {out}");
        assert_eq!(out["kind"], "input", "{k}={v}");
        assert!(out["error"].as_str().unwrap().contains(needle), "{k}={v}: {out}");
    }
    assert_eq!(serde_json::from_str::<Value>(&deseq_native("not json")).unwrap()["ok"], false);
}


