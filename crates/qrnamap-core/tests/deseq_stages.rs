//! Phase 3 of the DESeq2 port, stage by stage against DESeq2 1.50.2's own values on every fixture
//! (`tests/data/deseq/<name>/`, made on the HPCC by `validation/de/make_deseq2_fixtures.sh`): size factors, the model
//! matrix, baseMean and baseVar, the IRLS fit (given DESeq2's final dispersions) and its abandonment rules, and the
//! gene-wise dispersions. Tolerances are the design's (docs/superpowers/specs/2026-11-27-deseq2-rust-design.md).
//!
//! Genes left out, each counted in the output: rows DESeq2 refit with `optim` (compared in `deseq_results.rs`); genes whose counts DESeq2
//! replaced as Cook's outliers (phase 5); and, for the gene-wise dispersions, genes whose GLM for μ did not converge
//! (refit by the `optim` fallback, so μ can differ slightly).

use qrnamap_core::deseq::dispersion::gene_wise_dispersions;
use qrnamap_core::deseq::glm::{fit_nbinom_glms, MAXIT};
use qrnamap_core::deseq::linalg::Mat;
use qrnamap_core::deseq::model_matrix::{model_matrix, Values, Variable};
use qrnamap_core::deseq::size_factors::{base_means_and_variances, size_factors};
use qrnamap_core::design::Design;
use qrnamap_core::sheet::ColType;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

fn tsv(path: &Path) -> Vec<Vec<String>> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines().filter(|l| !l.is_empty()).map(|l| l.split('\t').map(str::to_string).collect()).collect()
}

fn num(s: &str) -> f64 {
    match s {
        "NA" => f64::NAN,
        "Inf" => f64::INFINITY,
        "-Inf" => f64::NEG_INFINITY,
        _ => s.parse().unwrap_or_else(|_| panic!("not a number: {s}")),
    }
}

struct Fixture {
    name: String,
    run: HashMap<String, String>,
    samples: Vec<String>,
    counts: Mat,
    coldata: Vec<Vec<String>>,
    genes: Vec<Vec<String>>,
    hat: Vec<Vec<String>>,
}

impl Fixture {
    fn load(d: &Path) -> Fixture {
        let counts = tsv(&d.join("counts.tsv"));
        let rows: Vec<Vec<f64>> = counts[1..].iter().map(|r| r[1..].iter().map(|v| num(v)).collect()).collect();
        Fixture {
            name: d.file_name().unwrap().to_string_lossy().to_string(),
            run: tsv(&d.join("run.tsv")).into_iter().map(|r| (r[0].clone(), r.get(1).cloned().unwrap_or_default())).collect(),
            samples: counts[0][1..].to_vec(),
            counts: Mat::from_rows(&rows),
            coldata: tsv(&d.join("coldata.tsv")),
            genes: tsv(&d.join("genes.tsv")),
            hat: tsv(&d.join("hat.tsv")),
        }
    }

    fn col(&self, name: &str) -> Vec<String> {
        let i = self.genes[0].iter().position(|h| h == name).unwrap_or_else(|| panic!("{}: no column {name}", self.name));
        self.genes[1..].iter().map(|r| r[i].clone()).collect()
    }

    fn has(&self, name: &str) -> bool {
        self.genes[0].iter().any(|h| h == name)
    }

    fn num_col(&self, name: &str) -> Vec<f64> {
        self.col(name).iter().map(|v| num(v)).collect()
    }

    fn flag(&self, name: &str) -> Vec<bool> {
        if !self.has(name) {
            return vec![false; self.genes.len() - 1];
        }
        self.col(name).iter().map(|v| v == "TRUE").collect()
    }

    /// Design variables from coldata: numeric when every value parses, else a factor.
    fn variables(&self) -> (Vec<Variable>, Vec<(String, ColType)>) {
        let mut vars = Vec::new();
        let mut cols = Vec::new();
        for (k, name) in self.coldata[0].iter().enumerate().skip(1) {
            let vals: Vec<String> = self.coldata[1..].iter().map(|r| r[k].clone()).collect();
            let numeric: Option<Vec<f64>> = vals.iter().map(|v| v.parse::<f64>().ok()).collect();
            let (values, t) = match numeric {
                Some(x) => (Values::Numeric(x), ColType::Numeric),
                None => (Values::Factor(vals), ColType::Factor),
            };
            vars.push(Variable { name: name.clone(), values });
            cols.push((name.clone(), t));
        }
        (vars, cols)
    }
}

fn fixtures() -> Vec<Fixture> {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/deseq");
    let mut v: Vec<PathBuf> = fs::read_dir(&dir).unwrap().map(|e| e.unwrap().path()).filter(|p| p.is_dir()).collect();
    v.sort();
    v.iter().map(|p| Fixture::load(p)).collect()
}

fn rel(got: f64, want: f64) -> f64 {
    if got == want {
        0.0
    } else {
        (got - want).abs() / want.abs()
    }
}

fn setup(f: &Fixture) -> (Vec<f64>, qrnamap_core::deseq::model_matrix::ModelMatrix) {
    let sf = size_factors(&f.counts).unwrap();
    let (vars, cols) = f.variables();
    let design = Design::parse(&f.run["design"], &cols).unwrap();
    let contrast: Vec<&str> = f.run["contrast"].split(',').collect();
    let mm = model_matrix(&design, &vars, Some((contrast[0], &f.run["ref"]))).unwrap();
    (sf, mm)
}

#[test]
fn size_factors_model_matrix_and_base_means_match_deseq2() {
    for f in fixtures() {
        let (sf, mm) = setup(&f);
        let want = tsv(&PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/deseq").join(&f.name).join("sizefactors.tsv"));
        for (j, r) in want[1..].iter().enumerate() {
            assert_eq!(r[0], f.samples[j]);
            assert!(rel(sf[j], num(&r[1])) < 1e-9, "{}: size factor {}: R {}, Rust {}", f.name, r[0], r[1], sf[j]);
        }
        assert_eq!(mm.columns.join(","), f.run["model_matrix_columns"], "{}: model matrix columns", f.name);
        assert_eq!(mm.coefficients.join(","), f.run["coefficients"], "{}: coefficient names", f.name);
        for (name, levels) in &mm.levels {
            assert_eq!(levels.join(","), f.run[&format!("levels.{name}")], "{}: levels of {name}", f.name);
        }
        let bm = base_means_and_variances(&f.counts, &sf);
        let replaced = f.flag("replace");
        for (i, (want_m, want_v)) in f.num_col("baseMean").iter().zip(f.num_col("baseVar")).enumerate() {
            if replaced[i] {
                continue;
            }
            assert!(rel(bm.base_mean[i], *want_m) < 1e-12, "{}: baseMean {i}", f.name);
            assert!(rel(bm.base_var[i], want_v) < 1e-10, "{}: baseVar {i}: R {want_v}, Rust {}", f.name, bm.base_var[i]);
            assert_eq!(bm.all_zero[i], f.col("allZero")[i] == "TRUE", "{}: allZero {i}", f.name);
        }
    }
}

/// The IRLS fit given DESeq2's final dispersions: β and SE (log2), iterations, deviance and hat values on every gene
/// DESeq2 did not refit with `optim`; and every `optim` row must be one the port flags.
#[test]
fn irls_matches_deseq2() {
    let mut report = Vec::new();
    for f in fixtures() {
        let (sf, mm) = setup(&f);
        let all_zero = f.flag("allZero");
        let replaced = f.flag("replace");
        let optim = f.flag("optimRow");
        let nz: Vec<usize> = (0..all_zero.len()).filter(|&i| !all_zero[i]).collect();
        let mut c = Mat::zeros(nz.len(), f.counts.cols);
        for (r, &i) in nz.iter().enumerate() {
            for j in 0..f.counts.cols {
                c[(r, j)] = f.counts[(i, j)];
            }
        }
        let disp = f.num_col("dispersion");
        let alpha: Vec<f64> = nz.iter().map(|&i| disp[i]).collect();
        let fits = fit_nbinom_glms(&c, &mm.x, &sf, &alpha);
        let beta_want: Vec<Vec<f64>> = mm.coefficients.iter().map(|k| f.num_col(k)).collect();
        let se_want: Vec<Vec<f64>> = mm.coefficients.iter().map(|k| f.num_col(&format!("SE_{k}"))).collect();
        let iter_want = f.num_col("betaIter");
        let dev_want = f.num_col("deviance");
        let (mut checked, mut skipped, mut worst_b, mut worst_se, mut worst_h) = (0, 0, 0.0f64, 0.0f64, 0.0f64);
        let mut failures = Vec::new();
        for (r, &i) in nz.iter().enumerate() {
            let g = &fits[r];
            let gene = &f.genes[i + 1][0];
            if optim[i] {
                assert!(g.needs_optim, "{}: {gene}: DESeq2 refit it with optim but the port's IRLS converged", f.name);
                skipped += 1;
                continue;
            }
            if replaced[i] {
                skipped += 1;
                continue;
            }
            assert!(!g.needs_optim, "{}: {gene}: the port flags it for optim but DESeq2 did not", f.name);
            checked += 1;
            for k in 0..mm.coefficients.len() {
                let se = se_want[k][i];
                let db = (g.beta_log2[k] - beta_want[k][i]).abs() / se.max(1.0);
                worst_b = worst_b.max(db);
                worst_se = worst_se.max(rel(g.se_log2[k], se));
                if db > 1e-6 || rel(g.se_log2[k], se) > 1e-6 {
                    failures.push(format!(
                        "{gene} {}: β R {} Rust {}, SE R {se} Rust {}",
                        mm.coefficients[k], beta_want[k][i], g.beta_log2[k], g.se_log2[k]
                    ));
                }
            }
            if g.iter as f64 != iter_want[i] {
                failures.push(format!("{gene}: iterations R {} Rust {}", iter_want[i], g.iter));
            }
            if rel(-2.0 * g.log_like, dev_want[i]) > 1e-9 {
                failures.push(format!("{gene}: deviance R {} Rust {}", dev_want[i], -2.0 * g.log_like));
            }
            for (j, h) in f.hat[i + 1][1..].iter().enumerate() {
                let d = (g.hat[j] - num(h)).abs();
                worst_h = worst_h.max(d);
                if d > 1e-8 {
                    failures.push(format!("{gene}: hat {j} R {h} Rust {}", g.hat[j]));
                }
            }
        }
        assert!(g_iter_ok(&fits), "{}", f.name);
        assert!(failures.is_empty(), "{}: {} differences:\n{}", f.name, failures.len(), failures.join("\n"));
        report.push(format!(
            "{:24} genes {checked:4} (left out {skipped}); worst |Δβ|/max(1,SE) {worst_b:.1e}, SE rel {worst_se:.1e}, hat {worst_h:.1e}",
            f.name
        ));
    }
    eprintln!("IRLS against DESeq2:\n{}", report.join("\n"));
}

fn g_iter_ok(fits: &[qrnamap_core::deseq::glm::GlmRow]) -> bool {
    fits.iter().all(|g| g.iter >= 1 && g.iter <= MAXIT)
}

/// Gene-wise dispersions and their iteration counts.
#[test]
fn gene_wise_dispersions_match_deseq2() {
    let mut report = Vec::new();
    for f in fixtures() {
        let (sf, mm) = setup(&f);
        let gw = gene_wise_dispersions(&f.counts, &sf, &mm.x);
        let want = f.num_col("dispGeneEst");
        let iter_want = f.num_col("dispGeneIter");
        let replaced = f.flag("replace");
        let (mut checked, mut left_out, mut worst, mut grid, mut iter_diff, mut iter_diff_floor) = (0, 0, 0.0f64, 0, 0, 0);
        let mut failures = Vec::new();
        for i in 0..want.len() {
            let gene = &f.genes[i + 1][0];
            if want[i].is_nan() {
                assert!(gw.disp[i].is_nan(), "{}: {gene}: all-zero gene got a dispersion", f.name);
                continue;
            }
            if replaced[i] || gw.mu_needs_optim[i] {
                left_out += 1;
                continue;
            }
            checked += 1;
            grid += gw.grid[i] as usize;
            let e = rel(gw.disp[i], want[i]);
            worst = worst.max(e);
            // The iteration count matters only through DESeq2's convergence rule (iterations not 1 and below maxit,
            // else the grid); the step at which the line search stops can move by one or two with last-bit differences
            // in the log posterior, so other differences are counted, not failed.
            let conv = |it: f64| it != 1.0 && it < 100.0;
            // At the floor (α <= 10 · minDisp) the convergence rule changes nothing (no grid), and the likelihood is flat
            // to rounding there (lgamma(y + 1/α) − lgamma(1/α) with 1/α near 1e8), so the iteration count is not compared.
            let decides = want[i] > 10.0 * 1e-8;
            if gw.iter[i] as f64 != iter_want[i] {
                if decides {
                    iter_diff += 1;
                } else {
                    iter_diff_floor += 1;
                }
            }
            if e > 1e-6 || (decides && conv(gw.iter[i] as f64) != conv(iter_want[i])) {
                failures.push(format!(
                    "{gene}: R {} ({} it), Rust {} ({} it{})",
                    want[i],
                    iter_want[i],
                    gw.disp[i],
                    gw.iter[i],
                    if gw.grid[i] { ", grid" } else { "" }
                ));
            }
        }
        assert!(failures.is_empty(), "{}: {} differences:\n{}", f.name, failures.len(), failures.join("\n"));
        report.push(format!(
            "{:24} genes {checked:4} (left out {left_out}, grid {grid}, linear μ {}); worst rel {worst:.1e}; iterations differ {iter_diff} (+ {iter_diff_floor} at the floor)",
            f.name, gw.linear_mu
        ));
    }
    eprintln!("gene-wise dispersions against DESeq2:\n{}", report.join("\n"));
}
