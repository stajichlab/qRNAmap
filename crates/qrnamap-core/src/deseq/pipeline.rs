//! `DESeq()` then `results(contrast = c(factor, numerator, denominator))` with DESeq2 1.50.2's defaults (Wald test,
//! parametric trend, no LFC shrinkage, Cook's cutoff, independent filtering at alpha 0.1), after DESeq2 (LGPL >= 3;
//! conveyed under GPL-3.0).
//!
//! With a model-matrix cell of 7 or more samples, outlier counts are replaced and the genes refit as DESeq2 does
//! (`replaceOutliers`, `refitWithoutOutliers`). The port stops ([`DeseqError::Unsupported`]) where DESeq2 would do
//! something it does not have yet: a parametric trend that does not fit (DESeq2 switches to a local fit).

use super::checks::{check_counts, DeseqError};
use super::cooks::{cooks_distances, max_cooks, n_or_more_in_cell, trimmed_mean};
use super::dispersion::{gene_wise_dispersions, map_dispersion, parametric_trend, var_log_disp_ests, Trend, MIN_DISP};
use super::filter::{independent_filtering, Filtering};
use super::glm::{contrast_wald, fit_nbinom_glms, GlmRow};
use super::linalg::Mat;
use super::model_matrix::{make_names, ModelMatrix};
use super::prior_table::{disp_prior_var, PriorPath};
use super::size_factors::{base_means_and_variances, normalized, size_factors};
use super::special::{pnorm_upper, qf};

/// `results(contrast = c(factor, numerator, denominator))`.
#[derive(Debug, Clone, PartialEq)]
pub struct Contrast {
    pub factor: String,
    pub numerator: String,
    pub denominator: String,
}

/// Everything DESeq2 reports per gene and per run (NaN is NA). Per-gene vectors are in the input's gene order.
#[derive(Debug, Clone)]
pub struct DeseqResult {
    pub size_factors: Vec<f64>,
    pub base_mean: Vec<f64>,
    pub base_var: Vec<f64>,
    pub all_zero: Vec<bool>,
    pub disp_gene_est: Vec<f64>,
    pub disp_gene_iter: Vec<usize>,
    pub disp_fit: Vec<f64>,
    pub disp_map: Vec<f64>,
    pub dispersion: Vec<f64>,
    pub disp_iter: Vec<usize>,
    pub disp_outlier: Vec<bool>,
    /// Coefficient names (DESeq2's).
    pub coefficients: Vec<String>,
    /// genes × p, log2 scale.
    pub beta: Mat,
    pub beta_se: Mat,
    pub beta_iter: Vec<usize>,
    pub beta_conv: Vec<bool>,
    /// Rows refit by the quasi-Newton fallback (DESeq2's `optim`): their estimates are a documented divergence.
    pub optim_row: Vec<bool>,
    /// Rows of the first fit refit by the fallback. Differs from `optim_row` only for refit genes; the Cook's
    /// distances (and so maxCooks) come from the first fit.
    pub optim_row_first_fit: Vec<bool>,
    /// −2 × log likelihood.
    pub deviance: Vec<f64>,
    pub hat: Mat,
    /// Cook's distances from the first fit (DESeq2 keeps these after a refit).
    pub cooks: Mat,
    pub max_cooks: Vec<f64>,
    /// Genes with a Cook's distance above the cutoff in a design with a cell of 7 or more samples: their outlier counts
    /// (in those cells) were replaced by the trimmed mean and the gene refit (`mcols(dds)$replace`).
    pub replaced: Vec<bool>,
    pub log2_fold_change: Vec<f64>,
    pub lfc_se: Vec<f64>,
    pub stat: Vec<f64>,
    pub pvalue: Vec<f64>,
    pub padj: Vec<f64>,
    pub trend: Trend,
    pub var_log_disp_ests: f64,
    pub disp_prior_var: f64,
    pub prior_path: PriorPath,
    pub cooks_cutoff: f64,
    /// Genes whose p-value was set to NA by the Cook's cutoff.
    pub cooks_flagged: Vec<bool>,
    pub filtering: Filtering,
    pub notes: Vec<String>,
}

fn sub_rows(m: &Mat, rows: &[usize]) -> Mat {
    let mut out = Mat::zeros(rows.len(), m.cols);
    for (r, &i) in rows.iter().enumerate() {
        out.data[r * m.cols..(r + 1) * m.cols].copy_from_slice(&m.data[i * m.cols..(i + 1) * m.cols]);
    }
    out
}

/// Run DESeq2 on `counts` (genes × samples, whole non-negative numbers) with the model matrix `mm` and a contrast
/// between two levels of a factor in the design.
pub fn deseq(counts: &Mat, mm: &ModelMatrix, contrast: &Contrast) -> Result<DeseqResult, DeseqError> {
    check_counts(counts)?;
    let x = &mm.x;
    let (n, m, p) = (counts.rows, counts.cols, x.cols);
    if x.rows != m {
        return Err(DeseqError::Input(format!("the model matrix has {} rows for {m} samples", x.rows)));
    }
    let levels = mm.levels_of(&contrast.factor).ok_or_else(|| {
        DeseqError::Input(format!("{} should be the name of a factor in the colData of the DESeqDataSet", contrast.factor))
    })?;
    for l in [&contrast.numerator, &contrast.denominator] {
        if !levels.contains(l) {
            return Err(DeseqError::Input(format!("{l} is not a level of {}", contrast.factor)));
        }
    }
    if contrast.numerator == contrast.denominator {
        return Err(DeseqError::Input("the numerator and denominator of the contrast are the same level".into()));
    }
    let sf = size_factors(counts)?;
    let bm = base_means_and_variances(counts, &sf);
    let nz: Vec<usize> = (0..n).filter(|&i| !bm.all_zero[i]).collect();
    let mut notes = Vec::new();

    // Gene-wise dispersions.
    let gw = gene_wise_dispersions(counts, &sf, x);
    let gnz: Vec<f64> = nz.iter().map(|&i| gw.disp[i]).collect();
    let mnz: Vec<f64> = nz.iter().map(|&i| bm.base_mean[i]).collect();

    // Trend.
    let use_fit: Vec<usize> = (0..nz.len()).filter(|&r| gnz[r] > 100.0 * MIN_DISP).collect();
    if use_fit.is_empty() {
        return Err(DeseqError::Input(
            "all gene-wise dispersion estimates are within 2 orders of magnitude from the minimum value, and so the \
             standard curve fitting techniques will not work"
                .into(),
        ));
    }
    let fm: Vec<f64> = use_fit.iter().map(|&r| mnz[r]).collect();
    let fd: Vec<f64> = use_fit.iter().map(|&r| gnz[r]).collect();
    let trend = parametric_trend(&fm, &fd).ok_or_else(|| {
        DeseqError::Unsupported(
            "the parametric dispersion trend did not fit; DESeq2 uses a local fit here, which this version does not have"
                .into(),
        )
    })?;
    let fit_nz: Vec<f64> = mnz.iter().map(|&b| trend.at(b)).collect();

    // Prior variance, MAP dispersions and the final GLM.
    let vlde = var_log_disp_ests(&gnz, &fit_nz);
    let cnz = sub_rows(counts, &nz);
    let mu_gw = sub_rows(&gw.mu, &nz);
    let (prior_var, prior_path, mg) = if !gnz.iter().any(|&g| g >= MIN_DISP * 100.0) {
        notes.push(format!("all genes have dispersion estimates < {}, so every dispersion is {}", MIN_DISP * 10.0, MIN_DISP * 10.0));
        (0.25, PriorPath::Trigamma, map_and_glm(&cnz, &mu_gw, x, &sf, &gnz, &fit_nz, None, vlde))
    } else {
        let (pv, path) = disp_prior_var(&gnz, &fit_nz, vlde, m, p).map_err(DeseqError::Input)?;
        (pv, path, map_and_glm(&cnz, &mu_gw, x, &sf, &gnz, &fit_nz, Some(pv), vlde))
    };
    let mut g = Genes::new(n, m, p);
    g.base_mean = bm.base_mean.clone();
    g.base_var = bm.base_var.clone();
    g.all_zero = bm.all_zero.clone();
    g.disp_gene_est = gw.disp.clone();
    g.disp_gene_iter = gw.iter.clone();
    g.store(&nz, &gnz, &gw_iter_rows(&gw.iter, &nz), &fit_nz, &mg, true);

    let optim_row_first_fit = g.optim_row.clone();

    // Cook's distances (original counts).
    let norm = normalized(counts, &sf);
    let mut cooks = Mat::zeros(n, m);
    cooks.data.fill(f64::NAN);
    let cooks_nz = cooks_distances(&cnz, &sub_rows(&norm, &nz), &sub_rows(&g.mu, &nz), &sub_rows(&g.hat, &nz), x);
    for (r, &i) in nz.iter().enumerate() {
        cooks.data[i * m..(i + 1) * m].copy_from_slice(&cooks_nz.data[r * m..(r + 1) * m]);
    }
    let mut maxc = vec![f64::NAN; n];
    for (r, &v) in max_cooks(&cooks_nz, x).iter().enumerate() {
        maxc[nz[r]] = v;
    }

    // Outlier replacement and refit (`refitWithoutOutliers`) when a cell has 7 or more samples.
    let cutoff = qf(0.99, p as f64, (m - p) as f64);
    let replaceable = n_or_more_in_cell(x, MIN_REPLICATES_FOR_REPLACE);
    let mut replaced = vec![false; n];
    if replaceable.iter().any(|&b| b) {
        for &i in &nz {
            replaced[i] = (0..m).any(|j| cooks[(i, j)] > cutoff);
        }
        let nrefit = replaced.iter().filter(|&&r| r).count();
        if nrefit > 0 {
            let mut new_counts = counts.clone();
            for i in (0..n).filter(|&i| replaced[i]) {
                let tbm = trimmed_mean(&norm.data[i * m..(i + 1) * m], 0.2);
                for j in 0..m {
                    if replaceable[j] && cooks[(i, j)] > cutoff {
                        new_counts[(i, j)] = (tbm * sf[j]).trunc();
                    }
                }
            }
            let bm2 = base_means_and_variances(&new_counts, &sf);
            g.base_mean = bm2.base_mean.clone();
            g.base_var = bm2.base_var.clone();
            g.all_zero = bm2.all_zero.clone();
            let new_all_zero: Vec<usize> = (0..n).filter(|&i| replaced[i] && bm2.all_zero[i]).collect();
            if nrefit > new_all_zero.len() {
                let rows: Vec<usize> = (0..n).filter(|&i| replaced[i] && !bm2.all_zero[i]).collect();
                let sub = sub_rows(&new_counts, &rows);
                let gw2 = gene_wise_dispersions(&sub, &sf, x);
                let fit2: Vec<f64> = rows.iter().map(|&i| trend.at(bm2.base_mean[i])).collect();
                let mg2 = map_and_glm(&sub, &gw2.mu, x, &sf, &gw2.disp, &fit2, Some(prior_var), vlde);
                g.store(&rows, &gw2.disp, &gw2.iter, &fit2, &mg2, false);
                for &i in &new_all_zero {
                    g.clear_results(i);
                }
                if replaceable.iter().all(|&b| b) {
                    maxc = vec![f64::NAN; n];
                } else {
                    let mut rc = cooks.clone();
                    for i in 0..n {
                        for j in 0..m {
                            if replaceable[j] && !rc[(i, j)].is_nan() {
                                rc[(i, j)] = 0.0;
                            }
                        }
                    }
                    for (r, &v) in max_cooks(&sub_rows(&rc, &nz), x).iter().enumerate() {
                        maxc[nz[r]] = v;
                    }
                }
            }
            notes.push(format!(
                "{nrefit} genes had outlier counts (Cook's distance above {cutoff:.3}) replaced by the trimmed mean in groups \
                 of {MIN_REPLICATES_FOR_REPLACE} or more samples and were refit"
            ));
        }
    }
    if g.optim_row.iter().any(|&o| o) {
        notes.push(format!(
            "{} genes did not converge by IRLS and were fit by a quasi-Newton fallback (DESeq2 uses R's optim): their \
             estimates can differ slightly from DESeq2's",
            g.optim_row.iter().filter(|&&o| o).count()
        ));
    }
    let (beta, beta_se, dispersion) = (&g.beta, &g.beta_se, &g.dispersion);

    // The contrast (results / cleanContrast / getContrast).
    let reference = &levels[0];
    let fvals = &mm.factor_values.iter().find(|(f, _)| *f == contrast.factor).unwrap().1;
    let coef_index = |level: &str| {
        let name = make_names(&format!("{}_{}_vs_{}", contrast.factor, level, reference));
        mm.coefficients.iter().position(|c| *c == name)
    };
    let mut lfc = vec![f64::NAN; n];
    let mut lfc_se = vec![f64::NAN; n];
    let mut stat = vec![f64::NAN; n];
    let mut pvalue = vec![f64::NAN; n];
    let in_contrast: Vec<bool> =
        fvals.iter().map(|v| *v == contrast.numerator || *v == contrast.denominator).collect();
    let mut contrast_all_zero: Vec<bool> =
        (0..n).map(|i| (0..m).filter(|&j| in_contrast[j]).all(|j| counts[(i, j)] == 0.0)).collect();
    if contrast.denominator == *reference || contrast.numerator == *reference {
        let (level, sign) =
            if contrast.denominator == *reference { (&contrast.numerator, 1.0) } else { (&contrast.denominator, -1.0) };
        let k = coef_index(level).ok_or_else(|| {
            DeseqError::Input(format!("as {reference} is the reference level, was expecting a coefficient for {level}"))
        })?;
        for i in (0..n).filter(|&i| !g.all_zero[i]) {
            let (b, se) = (beta[(i, k)], beta_se[(i, k)]);
            let s = b / se;
            lfc[i] = sign * b;
            lfc_se[i] = se;
            stat[i] = sign * s;
            pvalue[i] = 2.0 * pnorm_upper(s.abs());
        }
    } else {
        let (kn, kd) = match (coef_index(&contrast.numerator), coef_index(&contrast.denominator)) {
            (Some(a), Some(b)) => (a, b),
            _ => {
                return Err(DeseqError::Input(format!(
                    "{} and {} should be levels of {} with coefficients against the reference level",
                    contrast.numerator, contrast.denominator, contrast.factor
                )))
            }
        };
        let mut c = vec![0.0; p];
        c[kn] = 1.0;
        c[kd] = -1.0;
        // contrastAllZeroNumeric: samples where X · |c|>0 is non-zero.
        let which: Vec<bool> = (0..m).map(|j| x[(j, kn)] + x[(j, kd)] != 0.0).collect();
        contrast_all_zero = (0..n).map(|i| (0..m).filter(|&j| which[j]).all(|j| counts[(i, j)] == 0.0)).collect();
        for i in (0..n).filter(|&i| !g.all_zero[i]) {
            let (est, se) = contrast_wald(x, &sf, dispersion[i], &beta.data[i * p..(i + 1) * p], &c);
            let s = est / se;
            lfc[i] = est;
            lfc_se[i] = se;
            stat[i] = s;
            pvalue[i] = 2.0 * pnorm_upper(s.abs());
        }
    }
    for i in (0..n).filter(|&i| !g.all_zero[i]) {
        if contrast_all_zero[i] {
            lfc[i] = 0.0;
            stat[i] = 0.0;
            pvalue[i] = 1.0;
        }
    }

    // Cook's cutoff, with the two-group exception (original counts and Cook's distances, as DESeq2 keeps them).
    let mut flagged: Vec<bool> = maxc.iter().map(|&c| c > cutoff).collect();
    let two_group = mm.variables.len() == 1 && mm.levels.len() == 1 && mm.levels[0].1.len() == 2;
    if two_group {
        for i in 0..n {
            if flagged[i] {
                let mut jmax = 0;
                for j in 0..m {
                    if cooks[(i, j)] > cooks[(i, jmax)] {
                        jmax = j;
                    }
                }
                let out_count = counts[(i, jmax)];
                if (0..m).filter(|&j| counts[(i, j)] > out_count).count() >= 3 {
                    flagged[i] = false;
                }
            }
        }
    }
    for i in 0..n {
        if flagged[i] {
            pvalue[i] = f64::NAN;
        }
    }

    // Genes whose replaced counts are all zero (`results`: nowZero).
    for i in 0..n {
        if replaced[i] && g.base_mean[i] == 0.0 {
            lfc[i] = 0.0;
            lfc_se[i] = 0.0;
            stat[i] = 0.0;
            pvalue[i] = 1.0;
        }
    }

    let filtering = independent_filtering(&g.base_mean, &pvalue, 0.1);
    Ok(DeseqResult {
        size_factors: sf,
        base_mean: g.base_mean,
        base_var: g.base_var,
        all_zero: g.all_zero,
        disp_gene_est: g.disp_gene_est,
        disp_gene_iter: g.disp_gene_iter,
        disp_fit: g.disp_fit,
        disp_map: g.disp_map,
        dispersion: g.dispersion,
        disp_iter: g.disp_iter,
        disp_outlier: g.disp_outlier,
        coefficients: mm.coefficients.clone(),
        beta: g.beta,
        beta_se: g.beta_se,
        beta_iter: g.beta_iter,
        beta_conv: g.beta_conv,
        optim_row: g.optim_row,
        optim_row_first_fit,
        deviance: g.deviance,
        hat: g.hat,
        cooks,
        max_cooks: maxc,
        replaced,
        log2_fold_change: lfc,
        lfc_se,
        stat,
        padj: filtering.padj.clone(),
        pvalue,
        trend,
        var_log_disp_ests: vlde,
        disp_prior_var: prior_var,
        prior_path,
        cooks_cutoff: cutoff,
        cooks_flagged: flagged,
        filtering,
        notes,
    })
}

/// DESeq2's `minReplicatesForReplace`.
pub const MIN_REPLICATES_FOR_REPLACE: usize = 7;

/// MAP dispersions, outliers and the final GLM for some genes.
struct MapGlm {
    disp_map: Vec<f64>,
    disp_iter: Vec<usize>,
    disp_outlier: Vec<bool>,
    dispersion: Vec<f64>,
    fits: Vec<GlmRow>,
}

/// `estimateDispersionsMAP` then the GLM of `nbinomWaldTest`, for the rows of `cts` (no all-zero rows), given the
/// gene-wise estimates `gene`, their μ, the trend at each gene `fit`, and the prior variance (`None`: no gene-wise
/// estimate reached 100 · minDisp, so DESeq2 sets every dispersion to 10 · minDisp).
#[allow(clippy::too_many_arguments)]
fn map_and_glm(cts: &Mat, mu: &Mat, x: &Mat, sf: &[f64], gene: &[f64], fit: &[f64], prior_var: Option<f64>, vlde: f64) -> MapGlm {
    let (r, m) = (cts.rows, cts.cols);
    let mut out = MapGlm {
        disp_map: vec![f64::NAN; r],
        disp_iter: vec![0; r],
        disp_outlier: vec![false; r],
        dispersion: vec![MIN_DISP * 10.0; r],
        fits: Vec::new(),
    };
    if let Some(pv) = prior_var {
        for k in 0..r {
            let (d, it) = map_dispersion(&cts.data[k * m..(k + 1) * m], &mu.data[k * m..(k + 1) * m], x, gene[k], fit[k], pv);
            out.disp_map[k] = d;
            out.disp_iter[k] = it;
            let outlier = gene[k].ln() > fit[k].ln() + 2.0 * vlde.sqrt();
            out.disp_outlier[k] = outlier;
            out.dispersion[k] = if outlier { gene[k] } else { d };
        }
    }
    out.fits = fit_nbinom_glms(cts, x, sf, &out.dispersion);
    out
}

fn gw_iter_rows(iter: &[usize], rows: &[usize]) -> Vec<usize> {
    rows.iter().map(|&i| iter[i]).collect()
}

/// The per-gene values being assembled.
struct Genes {
    p: usize,
    m: usize,
    base_mean: Vec<f64>,
    base_var: Vec<f64>,
    all_zero: Vec<bool>,
    disp_gene_est: Vec<f64>,
    disp_gene_iter: Vec<usize>,
    disp_fit: Vec<f64>,
    disp_map: Vec<f64>,
    dispersion: Vec<f64>,
    disp_iter: Vec<usize>,
    disp_outlier: Vec<bool>,
    beta: Mat,
    beta_se: Mat,
    beta_iter: Vec<usize>,
    beta_conv: Vec<bool>,
    optim_row: Vec<bool>,
    deviance: Vec<f64>,
    mu: Mat,
    hat: Mat,
}

impl Genes {
    fn new(n: usize, m: usize, p: usize) -> Genes {
        let nan = |r, c| {
            let mut a = Mat::zeros(r, c);
            a.data.fill(f64::NAN);
            a
        };
        Genes {
            p,
            m,
            base_mean: vec![f64::NAN; n],
            base_var: vec![f64::NAN; n],
            all_zero: vec![false; n],
            disp_gene_est: vec![f64::NAN; n],
            disp_gene_iter: vec![0; n],
            disp_fit: vec![f64::NAN; n],
            disp_map: vec![f64::NAN; n],
            dispersion: vec![f64::NAN; n],
            disp_iter: vec![0; n],
            disp_outlier: vec![false; n],
            beta: nan(n, p),
            beta_se: nan(n, p),
            beta_iter: vec![0; n],
            beta_conv: vec![false; n],
            optim_row: vec![false; n],
            deviance: vec![f64::NAN; n],
            mu: nan(n, m),
            hat: nan(n, m),
        }
    }

    /// Store the fits of `rows`. `assays`: also store μ and the hat values (DESeq2 does not copy them from the refit).
    fn store(&mut self, rows: &[usize], gene: &[f64], gene_iter: &[usize], fit: &[f64], mg: &MapGlm, assays: bool) {
        let (p, m) = (self.p, self.m);
        for (k, &i) in rows.iter().enumerate() {
            self.disp_gene_est[i] = gene[k];
            self.disp_gene_iter[i] = gene_iter[k];
            self.disp_fit[i] = fit[k];
            self.disp_map[i] = mg.disp_map[k];
            self.disp_iter[i] = mg.disp_iter[k];
            self.disp_outlier[i] = mg.disp_outlier[k];
            self.dispersion[i] = mg.dispersion[k];
            let f = &mg.fits[k];
            self.beta.data[i * p..(i + 1) * p].copy_from_slice(&f.beta_log2);
            self.beta_se.data[i * p..(i + 1) * p].copy_from_slice(&f.se_log2);
            self.beta_iter[i] = f.iter;
            self.beta_conv[i] = f.converged;
            self.optim_row[i] = f.needs_optim;
            self.deviance[i] = -2.0 * f.log_like;
            if assays {
                self.mu.data[i * m..(i + 1) * m].copy_from_slice(&f.mu);
                self.hat.data[i * m..(i + 1) * m].copy_from_slice(&f.hat);
            }
        }
    }

    /// A gene whose replaced counts are all zero: DESeq2 sets its results columns (coefficients, SEs, tests,
    /// convergence, deviance) to NA.
    fn clear_results(&mut self, i: usize) {
        let p = self.p;
        self.beta.data[i * p..(i + 1) * p].fill(f64::NAN);
        self.beta_se.data[i * p..(i + 1) * p].fill(f64::NAN);
        self.beta_iter[i] = 0;
        self.beta_conv[i] = false;
        self.optim_row[i] = false;
        self.deviance[i] = f64::NAN;
    }
}
