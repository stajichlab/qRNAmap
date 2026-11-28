//! The DESeq2 port's numeric building blocks against R 4.5.3 on fixed inputs (`tests/data/deseq_numeric/`, made by
//! `validation/de/deseq2_numeric_reference.R` on the HPCC): special functions, quantile type 7, Benjamini–Hochberg and
//! lowess; and the linear algebra by its defining properties.

use qrnamap_core::deseq::filter::{bh_adjust, quantile7};
use qrnamap_core::deseq::linalg::{cholesky, inverse_spd, Mat, Qr};
use qrnamap_core::deseq::smooth::lowess;
use qrnamap_core::deseq::special::{digamma, dnbinom_mu_log, lgamma, pnorm_upper, qf, trigamma};
use std::fs;
use std::path::PathBuf;

fn data(name: &str) -> Vec<Vec<String>> {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/deseq_numeric").join(name);
    let text = fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    text.lines().skip(1).filter(|l| !l.is_empty()).map(|l| l.split('\t').map(str::to_string).collect()).collect()
}

fn num(s: &str) -> f64 {
    if s == "NA" {
        f64::NAN
    } else {
        s.parse().unwrap_or_else(|_| panic!("not a number: {s}"))
    }
}

fn list(s: &str) -> Vec<f64> {
    s.split(',').map(num).collect()
}

/// |got - want| <= rel * max(|want|, floor), NaN equal to NaN, infinities equal.
fn close(got: f64, want: f64, rel: f64, floor: f64) -> bool {
    if want.is_nan() || got.is_nan() {
        return want.is_nan() && got.is_nan();
    }
    if want.is_infinite() || got.is_infinite() {
        return want == got;
    }
    (got - want).abs() <= rel * want.abs().max(floor)
}

#[test]
fn special_functions_match_r() {
    let mut worst: std::collections::BTreeMap<String, f64> = Default::default();
    let mut failures = Vec::new();
    for r in data("special.tsv") {
        let (a, b, c, want) = (num(&r[1]), num(&r[2]), num(&r[3]), num(&r[4]));
        let (got, rel, floor) = match r[0].as_str() {
            "lgamma" => (lgamma(a), 1e-14, 1e-300),
            "digamma" => (digamma(a), 1e-13, 1e-300),
            "trigamma" => (trigamma(a), 1e-13, 1e-300),
            "pnorm_upper" => (pnorm_upper(a), 1e-14, 1e-320),
            "qf" => (qf(a, b, c), 1e-10, 1e-300),
            // Log densities near 0 are compared on an absolute scale of 1e-12.
            "dnbinom_mu_log" => (dnbinom_mu_log(a, b, c), 1e-12, 1.0),
            other => panic!("unknown function {other}"),
        };
        // ψ'(1e-300) = 1e600 overflows: R's dpsifn gives NaN, the port +Inf (DESeq2 only needs ψ'((m - p) / 2) >= ψ'(0.5)).
        if r[0] == "trigamma" && want.is_nan() && got == f64::INFINITY {
            continue;
        }
        if !close(got, want, rel, floor) {
            failures.push(format!("{}({}, {}, {}): R {want:e}, Rust {got:e}", r[0], r[1], r[2], r[3]));
        }
        if want.is_finite() && got.is_finite() {
            let e = (got - want).abs() / want.abs().max(floor);
            let w = worst.entry(r[0].clone()).or_insert(0.0);
            *w = w.max(e);
        }
    }
    eprintln!("worst relative differences: {worst:?}");
    assert!(failures.is_empty(), "{} differences:\n{}", failures.len(), failures.join("\n"));
}

#[test]
fn quantile_type7_matches_r() {
    for r in data("quantile7.tsv") {
        let got = quantile7(&list(&r[2]), &list(&r[1]));
        for (g, w) in got.iter().zip(list(&r[3])) {
            assert!(close(*g, w, 1e-15, 1e-300), "{}: R {w}, Rust {g}", r[0]);
        }
    }
}

#[test]
fn bh_matches_r() {
    for r in data("bh.tsv") {
        let got = bh_adjust(&list(&r[1]));
        for (g, w) in got.iter().zip(list(&r[2])) {
            assert!(close(*g, w, 1e-15, 1e-300), "{}: R {w}, Rust {g}", r[0]);
        }
    }
}

#[test]
fn lowess_matches_r() {
    for r in data("lowess.tsv") {
        let (x, y, want) = (list(&r[1]), list(&r[2]), list(&r[3]));
        let (_, got) = lowess(&x, &y, 1.0 / 5.0, 3, None);
        assert_eq!(got.len(), want.len(), "{}", r[0]);
        for (i, (g, w)) in got.iter().zip(&want).enumerate() {
            assert!(close(*g, *w, 1e-12, 1.0), "{} point {i}: R {w}, Rust {g}", r[0]);
        }
    }
}

#[test]
fn qr_least_squares_and_cholesky() {
    // A tall model matrix with an intercept, a factor and a numeric column, and a response.
    let x = Mat::from_rows(&[
        vec![1.0, 0.0, 0.31],
        vec![1.0, 0.0, 1.27],
        vec![1.0, 0.0, 0.84],
        vec![1.0, 1.0, 1.62],
        vec![1.0, 1.0, 0.05],
        vec![1.0, 1.0, 0.97],
        vec![1.0, 1.0, 2.2],
    ]);
    let y = [2.0, 3.1, 2.4, 5.5, 3.9, 4.6, 6.3];
    let qr = Qr::new(&x);
    assert_eq!(qr.rank(1e-7), 3);
    let beta = qr.solve(&y);
    // Normal equations: XᵀX β = Xᵀy.
    let xt = x.transpose();
    let xtx = xt.matmul(&x);
    let xty = xt.matvec(&y);
    let lhs = xtx.matvec(&beta);
    for (l, r) in lhs.iter().zip(&xty) {
        assert!((l - r).abs() < 1e-12 * r.abs().max(1.0), "normal equations: {l} vs {r}");
    }
    // Qᵀ keeps the norm.
    let qty = qr.qt_mul(&y);
    let n1: f64 = y.iter().map(|v| v * v).sum();
    let n2: f64 = qty.iter().map(|v| v * v).sum();
    assert!((n1 - n2).abs() < 1e-12 * n1);
    // |R| on the diagonal equals the Cholesky factor of XᵀX.
    let l = cholesky(&xtx).unwrap();
    for k in 0..3 {
        assert!((qr.r_diag()[k].abs() - l[(k, k)]).abs() < 1e-12 * l[(k, k)]);
    }
    // The inverse.
    let inv = inverse_spd(&xtx).unwrap();
    let id = xtx.matmul(&inv);
    for i in 0..3 {
        for j in 0..3 {
            let want = if i == j { 1.0 } else { 0.0 };
            assert!((id[(i, j)] - want).abs() < 1e-12, "XᵀX (XᵀX)⁻¹ [{i},{j}] = {}", id[(i, j)]);
        }
    }
    // A rank-deficient matrix: the third column is the sum of the first two.
    let d = Mat::from_rows(&[vec![1.0, 0.0, 1.0], vec![1.0, 1.0, 2.0], vec![1.0, 0.0, 1.0], vec![1.0, 1.0, 2.0]]);
    assert_eq!(Qr::new(&d).rank(1e-7), 2);
    assert!(cholesky(&Mat::from_rows(&[vec![1.0, 2.0], vec![2.0, 1.0]])).is_none());
}
