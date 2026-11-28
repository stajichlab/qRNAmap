//! `deseq::loess` against R 4.5.3: `predict(loess(y ~ x, span = 0.2), newx)` and the k-d tree R builds (`fit$kd`) for
//! every case of `tests/data/deseq_numeric/loess.tsv` (made by `validation/de/deseq2_numeric_reference.R`): the six
//! KL-divergence curves of DESeq2's m - p <= 3 prior, a noisy quadratic, unevenly spaced x, and an exact line.
//! Checked stage by stage (box, splits, vertex values and slopes, predictions) to 1e-9 relative, with the NA pattern
//! and, for the KL curves, the argmin over the fine grid that DESeq2 takes.

use std::fs;
use std::path::PathBuf;

use qrnamap_core::deseq::loess::{loess_fit, loess_predict};

const SPAN: f64 = 0.2;
const TOL: f64 = 1e-9;

fn num(s: &str) -> f64 {
    if s == "NA" {
        f64::NAN
    } else {
        s.parse().unwrap_or_else(|e| panic!("{s:?}: {e}"))
    }
}

fn list(s: &str) -> Vec<f64> {
    s.split(',').map(num).collect()
}

/// Largest |a - b| / max(1, |b|) over the pairs; panics on a length mismatch or a different NA pattern.
fn max_rel(what: &str, a: &[f64], b: &[f64]) -> (f64, f64) {
    assert_eq!(a.len(), b.len(), "{what}: lengths");
    let (mut abs, mut rel) = (0.0f64, 0.0f64);
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        assert_eq!(x.is_nan(), y.is_nan(), "{what}[{i}]: NA pattern ({x} vs {y})");
        if !y.is_nan() {
            abs = abs.max((x - y).abs());
            rel = rel.max((x - y).abs() / y.abs().max(1.0));
        }
    }
    (abs, rel)
}

fn argmin(v: &[f64]) -> usize {
    // R's which.min: the first minimum, ignoring NA.
    let mut best = usize::MAX;
    for (i, &x) in v.iter().enumerate() {
        if !x.is_nan() && (best == usize::MAX || x < v[best]) {
            best = i;
        }
    }
    best
}

#[test]
fn loess_matches_r() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/deseq_numeric/loess.tsv");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines().filter(|l| !l.is_empty());
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |name: &str| header.iter().position(|h| *h == name).unwrap_or_else(|| panic!("no column {name}"));
    let mut cases = 0;
    let mut failures = Vec::new();
    for line in lines {
        let r: Vec<&str> = line.split('\t').collect();
        let case = r[col("case")];
        let (x, y, newx, want) = (list(r[col("x")]), list(r[col("y")]), list(r[col("newx")]), list(r[col("fit")]));

        let kd = loess_fit(&x, &y, SPAN).unwrap();
        // Stage 1: the bounding box.
        let bx = list(r[col("kd_box")]);
        let (_, rel) = max_rel(&format!("{case} box"), &kd.vert[..2], &bx);
        assert!(rel <= TOL, "{case}: box {:?} vs R {bx:?}", &kd.vert[..2]);
        // Stage 2: the splits.
        let nvert: usize = r[col("kd_nvert")].parse().unwrap();
        let ncell: usize = r[col("kd_ncell")].parse().unwrap();
        assert_eq!((kd.vert.len(), kd.cells.len()), (nvert, ncell), "{case}: vertex and cell counts");
        let a: Vec<usize> = kd.cells.iter().map(|c| usize::from(c.children.is_some())).collect();
        let want_a: Vec<usize> = list(r[col("kd_a")]).iter().map(|&v| v as usize).collect();
        assert_eq!(a, want_a, "{case}: split dimension per cell");
        let xi: Vec<f64> = kd.cells.iter().map(|c| c.xi).collect();
        let (_, rel) = max_rel(&format!("{case} xi"), &xi, &list(r[col("kd_xi")]));
        assert!(rel <= TOL, "{case}: split values differ by {rel:e}");
        // Stage 3: vertex values and slopes.
        let (va, vr) = max_rel(&format!("{case} vval"), &kd.vval, &list(r[col("kd_vval")]));
        let (sa, sr) = max_rel(&format!("{case} vslope"), &kd.vslope, &list(r[col("kd_vslope")]));
        // Stage 4: predictions.
        let fit = loess_predict(&x, &y, SPAN, &newx).unwrap();
        let (fa, fr) = max_rel(&format!("{case} fit"), &fit, &want);
        println!(
            "{case:24} vval abs {va:.2e} rel {vr:.2e} | vslope abs {sa:.2e} rel {sr:.2e} | fit abs {fa:.2e} rel {fr:.2e}"
        );
        if vr > TOL || sr > TOL || fr > TOL {
            failures.push(format!("{case}: vval {vr:e}, vslope {sr:e}, fit {fr:e}"));
        }
        if case.starts_with("kl_") {
            assert_eq!(argmin(&fit), argmin(&want), "{case}: argmin over the fine grid");
        }
        cases += 1;
    }
    assert_eq!(cases, 9, "cases in loess.tsv");
    assert!(failures.is_empty(), "beyond {TOL:e} relative:\n{}", failures.join("\n"));
}
