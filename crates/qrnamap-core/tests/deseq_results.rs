//! Phase 4 of the DESeq2 port: `deseq()` end to end against DESeq2 1.50.2 on every fixture (`tests/data/deseq/`),
//! stage by stage with the design's tolerances (docs/superpowers/specs/2026-11-27-deseq2-rust-design.md):
//! - baseMean (after any replacement): relative 1e-12;
//! - trend coefficients, varLogDispEsts and dispPriorVar (and its path): relative 1e-6;
//! - dispGeneEst, dispFit, dispMAP and the final dispersions: relative 1e-6; dispOutlier exactly;
//! - β (log2) |Δ| < 1e-3 · max(1, SE) and SE relative 1e-4 on every gene not refit by `optim`;
//! - maxCooks relative 1e-6 with the same NA pattern; the Cook's cutoff and the Cook's-flagged set exactly;
//! - log2 fold change, lfcSE and stat as β; p-values by −log10 p relative 1e-4 (where p > 1e-300);
//! - the NA pattern of pvalue and padj, the rejections at every filter level and the chosen θ exactly;
//! - padj < 0.05 calls: every discordant gene must have both padj within 1e-3 of 0.05.
//!
//! Rows DESeq2 refit with `optim` are a documented divergence (the port's fallback is not R's L-BFGS-B): their
//! differences are printed, not failed. The fixture with a failed parametric trend must stop with an `Unsupported`
//! error. In the 7 vs 7 fixture DESeq2 replaces outlier counts and refits: the replaced set must match exactly.
//!
//! `QRNAMAP_DESEQ_FIXTURES=DIR` runs the same checks on another folder of the same layout (one folder per run with
//! `counts.tsv`, `coldata.tsv` and DESeq2's dump: `run.tsv`, `genes.tsv`, ...); `validation/de/rust_engine_full.sh`
//! uses it for the full datasets on the HPCC.

use qrnamap_core::deseq::glm::optim_objective;
use qrnamap_core::deseq::linalg::Mat;
use qrnamap_core::deseq::model_matrix::{model_matrix, Values, Variable};
use qrnamap_core::deseq::pipeline::{deseq, Contrast};
use qrnamap_core::deseq::prior_table::PriorPath;
use qrnamap_core::deseq::DeseqError;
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

fn rel(got: f64, want: f64) -> f64 {
    if got == want || (got.is_nan() && want.is_nan()) {
        0.0
    } else {
        (got - want).abs() / want.abs()
    }
}

struct Fixture {
    name: String,
    dir: PathBuf,
    run: HashMap<String, String>,
    genes: Vec<Vec<String>>,
}

impl Fixture {
    fn col(&self, name: &str) -> Vec<String> {
        let i = self.genes[0].iter().position(|h| h == name).unwrap_or_else(|| panic!("{}: no column {name}", self.name));
        self.genes[1..].iter().map(|r| r[i].clone()).collect()
    }
    fn nums(&self, name: &str) -> Vec<f64> {
        self.col(name).iter().map(|v| num(v)).collect()
    }
    fn flags(&self, name: &str) -> Vec<bool> {
        self.col(name).iter().map(|v| v == "TRUE").collect()
    }
    fn runf(&self, key: &str) -> f64 {
        num(&self.run[key])
    }
}

fn fixtures() -> Vec<Fixture> {
    let dir = std::env::var_os("QRNAMAP_DESEQ_FIXTURES")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/deseq"));
    let mut v: Vec<PathBuf> = fs::read_dir(&dir).unwrap().map(|e| e.unwrap().path()).filter(|p| p.is_dir()).collect();
    v.sort();
    v.into_iter()
        .map(|d| Fixture {
            name: d.file_name().unwrap().to_string_lossy().to_string(),
            run: tsv(&d.join("run.tsv")).into_iter().map(|r| (r[0].clone(), r.get(1).cloned().unwrap_or_default())).collect(),
            genes: tsv(&d.join("genes.tsv")),
            dir: d,
        })
        .collect()
}

type Run = (Result<qrnamap_core::deseq::pipeline::DeseqResult, DeseqError>, Mat, Mat);

fn run(f: &Fixture) -> Run {
    let counts = tsv(&f.dir.join("counts.tsv"));
    let rows: Vec<Vec<f64>> = counts[1..].iter().map(|r| r[1..].iter().map(|v| num(v)).collect()).collect();
    let coldata = tsv(&f.dir.join("coldata.tsv"));
    let mut vars = Vec::new();
    let mut cols = Vec::new();
    for (k, name) in coldata[0].iter().enumerate().skip(1) {
        let vals: Vec<String> = coldata[1..].iter().map(|r| r[k].clone()).collect();
        let numeric: Option<Vec<f64>> = vals.iter().map(|v| v.parse::<f64>().ok()).collect();
        let (values, t) = match numeric {
            Some(x) => (Values::Numeric(x), ColType::Numeric),
            None => (Values::Factor(vals), ColType::Factor),
        };
        vars.push(Variable { name: name.clone(), values });
        cols.push((name.clone(), t));
    }
    let design = Design::parse(&f.run["design"], &cols).unwrap();
    let c: Vec<&str> = f.run["contrast"].split(',').collect();
    let mm = model_matrix(&design, &vars, Some((c[0], &f.run["ref"]))).unwrap();
    let counts = Mat::from_rows(&rows);
    let res = deseq(&counts, &mm, &Contrast { factor: c[0].into(), numerator: c[1].into(), denominator: c[2].into() });
    (res, counts, mm.x)
}

/// −log10 p for the p-value comparison.
fn mlog(p: f64) -> f64 {
    -p.log10()
}

#[test]
fn deseq_matches_deseq2_on_every_fixture() {
    let mut report = Vec::new();
    let mut all_failures = Vec::new();
    for f in fixtures() {
        let (res, counts, x) = run(&f);
        if f.name == "sim_trend_fails" {
            match res {
                Err(DeseqError::Unsupported(msg)) => report.push(format!("{:24} stops as it must: {msg}", f.name)),
                other => panic!("{}: expected the port to stop, got {:?}", f.name, other.map(|_| "a result")),
            }
            continue;
        }
        let r = res.unwrap_or_else(|e| panic!("{}: {e}", f.name));
        let mut fail = Vec::<String>::new();
        let mut check = |ok: bool, what: String| {
            if !ok {
                fail.push(what);
            }
        };

        // Run-level values.
        check(rel(r.trend.asympt_disp, f.runf("trend_asymptDisp")) < 1e-6, format!("asymptDisp R {} Rust {}", f.run["trend_asymptDisp"], r.trend.asympt_disp));
        check(rel(r.trend.extra_pois, f.runf("trend_extraPois")) < 1e-6, format!("extraPois R {} Rust {}", f.run["trend_extraPois"], r.trend.extra_pois));
        check(rel(r.var_log_disp_ests, f.runf("varLogDispEsts")) < 1e-6, format!("varLogDispEsts R {} Rust {}", f.run["varLogDispEsts"], r.var_log_disp_ests));
        check(rel(r.disp_prior_var, f.runf("dispPriorVar")) < 1e-6, format!("dispPriorVar R {} Rust {}", f.run["dispPriorVar"], r.disp_prior_var));
        let path = if r.prior_path == PriorPath::Simulation { "simulation" } else { "trigamma" };
        check(path == f.run["dispPriorVar_path"], format!("prior path R {} Rust {path}", f.run["dispPriorVar_path"]));
        check(rel(r.cooks_cutoff, f.runf("cooks_cutoff")) < 1e-12, format!("Cook's cutoff R {} Rust {}", f.run["cooks_cutoff"], r.cooks_cutoff));
        check((r.filtering.theta[r.filtering.j] - f.runf("filter_theta")).abs() < 1e-12, format!("filter θ R {} Rust {}", f.run["filter_theta"], r.filtering.theta[r.filtering.j]));
        let filt = tsv(&f.dir.join("filter.tsv"));
        for (k, row) in filt[1..].iter().enumerate() {
            check((r.filtering.theta[k] - num(&row[0])).abs() < 1e-14, format!("θ[{k}]"));
            check(r.filtering.num_rej[k] == num(&row[1]), format!("rejections at θ[{k}]: R {} Rust {}", row[1], r.filtering.num_rej[k]));
        }

        // Per gene.
        let gene_names = f.col("gene");
        let optim = f.flags("optimRow");
        let (disp_fit, disp_map, dispersion) = (f.nums("dispFit"), f.nums("dispMAP"), f.nums("dispersion"));
        let (base_mean, disp_gene) = (f.nums("baseMean"), f.nums("dispGeneEst"));
        let disp_outlier = f.col("dispOutlier");
        let max_cooks = f.nums("maxCooks");
        let (lfc, lfc_se, stat, pv, padj) =
            (f.nums("res_log2FoldChange"), f.nums("res_lfcSE"), f.nums("res_stat"), f.nums("res_pvalue"), f.nums("res_padj"));
        let coefs: Vec<String> = f.run["coefficients"].split(',').map(str::to_string).collect();
        assert_eq!(coefs, r.coefficients, "{}", f.name);
        let beta_want: Vec<Vec<f64>> = coefs.iter().map(|c| f.nums(c)).collect();
        let se_want: Vec<Vec<f64>> = coefs.iter().map(|c| f.nums(&format!("SE_{c}"))).collect();
        let (mut worst_disp, mut worst_b, mut worst_p, mut optim_diff, mut discordant) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0);
        let mut flagged_r = 0;
        let mut optim_gain = 0.0f64;
        let (mut disp_outside, mut disp_genes) = (0usize, 0usize);
        for i in 0..gene_names.len() {
            let g = &gene_names[i];
            if r.optim_row_first_fit[i] && !optim[i] {
                eprintln!("{}: {g}: first fit by the fallback (maxCooks R {} Rust {})", f.name, max_cooks[i], r.max_cooks[i]);
            }
            if r.optim_row[i] != optim[i] {
                fail.push(format!("{g}: optim row R {} Rust {}", optim[i], r.optim_row[i]));
            }
            if optim[i] {
                // The fallback must do at least as well as R's optim on DESeq2's own objective (same dispersion).
                let y = &counts.data[i * counts.cols..(i + 1) * counts.cols];
                let bw: Vec<f64> = (0..coefs.len()).map(|k| beta_want[k][i]).collect();
                let bg: Vec<f64> = (0..coefs.len()).map(|k| r.beta[(i, k)]).collect();
                let (fw, _) = optim_objective(y, &x, &r.size_factors, dispersion[i], &bw);
                let (fg, _) = optim_objective(y, &x, &r.size_factors, r.dispersion[i], &bg);
                optim_gain = optim_gain.max(fw - fg);
                if fg > fw + 1e-9 * fw.abs() {
                    fail.push(format!("{g}: the fallback's objective {fg} is worse than R's optim {fw}"));
                }
            }
            if rel(r.base_mean[i], base_mean[i]) > 1e-12 {
                fail.push(format!("{g}: baseMean R {} Rust {}", base_mean[i], r.base_mean[i]));
            }
            let mut outside = false;
            for (got, want, what) in [(r.disp_gene_est[i], disp_gene[i], "dispGeneEst"), (r.disp_fit[i], disp_fit[i], "dispFit"), (r.disp_map[i], disp_map[i], "dispMAP"), (r.dispersion[i], dispersion[i], "dispersion")] {
                let e = rel(got, want);
                if got.is_nan() != want.is_nan() || e > 1e-6 {
                    fail.push(format!("{g}: {what} R {want} Rust {got}"));
                    outside = true;
                }
                if e.is_finite() {
                    worst_disp = worst_disp.max(e);
                }
            }
            if !r.all_zero[i] {
                disp_genes += 1;
                disp_outside += outside as usize;
            }
            if !r.all_zero[i] && (disp_outlier[i] == "TRUE") != r.disp_outlier[i] {
                fail.push(format!("{g}: dispOutlier R {} Rust {}", disp_outlier[i], r.disp_outlier[i]));
            }
            // Coefficients, the contrast and the test.
            let mut pairs: Vec<(f64, f64, f64, f64, String)> = (0..coefs.len())
                .map(|k| (r.beta[(i, k)], beta_want[k][i], r.beta_se[(i, k)], se_want[k][i], coefs[k].clone()))
                .collect();
            pairs.push((r.log2_fold_change[i], lfc[i], r.lfc_se[i], lfc_se[i], "log2FoldChange".into()));
            pairs.push((r.stat[i], stat[i], f64::NAN, f64::NAN, "stat".into()));
            for (b, bw, se, sew, what) in pairs {
                if b.is_nan() != bw.is_nan() {
                    fail.push(format!("{g}: {what} NA pattern R {bw} Rust {b}"));
                    continue;
                }
                if bw.is_nan() {
                    continue;
                }
                let scale = if what == "stat" { 1.0 } else { sew.max(1.0) };
                let d = (b - bw).abs() / scale;
                if optim[i] {
                    optim_diff = optim_diff.max(d);
                    continue;
                }
                worst_b = worst_b.max(d);
                if d > 1e-3 {
                    fail.push(format!("{g}: {what} R {bw} Rust {b}"));
                }
                if !sew.is_nan() && rel(se, sew) > 1e-4 {
                    fail.push(format!("{g}: SE of {what} R {sew} Rust {se}"));
                }
            }
            if !optim[i] && !r.optim_row_first_fit[i] && (max_cooks[i].is_nan() != r.max_cooks[i].is_nan() || rel(r.max_cooks[i], max_cooks[i]) > 1e-6) {
                fail.push(format!("{g}: maxCooks R {} Rust {}", max_cooks[i], r.max_cooks[i]));
            }
            flagged_r += r.cooks_flagged[i] as usize;
            if pv[i].is_nan() != r.pvalue[i].is_nan() {
                fail.push(format!("{g}: pvalue NA pattern R {} Rust {}", pv[i], r.pvalue[i]));
            } else if !pv[i].is_nan() && pv[i] > 1e-300 && pv[i] < 1.0 && !optim[i] {
                let e = rel(mlog(r.pvalue[i]), mlog(pv[i]));
                worst_p = worst_p.max(e);
                if e > 1e-4 {
                    fail.push(format!("{g}: pvalue R {} Rust {}", pv[i], r.pvalue[i]));
                }
            }
            if padj[i].is_nan() != r.padj[i].is_nan() {
                fail.push(format!("{g}: padj NA pattern R {} Rust {}", padj[i], r.padj[i]));
            } else if !padj[i].is_nan() && (padj[i] < 0.05) != (r.padj[i] < 0.05) {
                discordant += 1;
                if (padj[i] - 0.05).abs() > 1e-3 || (r.padj[i] - 0.05).abs() > 1e-3 {
                    fail.push(format!("{g}: padj < 0.05 call R {} Rust {}", padj[i], r.padj[i]));
                }
            }
        }
        let replace_want: Vec<bool> = if f.genes[0].iter().any(|h| h == "replace") { f.flags("replace") } else { vec![false; gene_names.len()] };
        for i in 0..gene_names.len() {
            if replace_want[i] != r.replaced[i] {
                fail.push(format!("{}: replaced R {} Rust {}", gene_names[i], replace_want[i], r.replaced[i]));
            }
        }
        let n_replaced = r.replaced.iter().filter(|&&b| b).count();
        let flagged_want = f.runf("n_cooks_flagged") as usize;
        if flagged_r != flagged_want {
            fail.push(format!("Cook's-flagged genes R {flagged_want} Rust {flagged_r}"));
        }
        let calls = r.padj.iter().filter(|&&q| q < 0.05).count();
        report.push(format!(
            "{:24} padj<0.05 {calls:4} (R {}), discordant {discordant}; worst rel disp {worst_disp:.1e} (genes outside 1e-6: {disp_outside} of {disp_genes}, {:.3}%), |Δβ|/SE {worst_b:.1e}, -log10 p {worst_p:.1e}; optim rows {} (max |Δ|/SE {optim_diff:.1e}, objective better by up to {optim_gain:.1e}); Cook's-flagged {flagged_r}, replaced {n_replaced}",
            f.name,
            f.run["n_padj_0.05"],
            100.0 * disp_outside as f64 / disp_genes.max(1) as f64,
            r.optim_row.iter().filter(|&&o| o).count()
        ));
        if !fail.is_empty() {
            all_failures.push(format!("{}: {} differences:\n  {}", f.name, fail.len(), fail.into_iter().take(25).collect::<Vec<_>>().join("\n  ")));
        }
    }
    eprintln!("deseq() against DESeq2:\n{}", report.join("\n"));
    assert!(all_failures.is_empty(), "{}", all_failures.join("\n"));
}
