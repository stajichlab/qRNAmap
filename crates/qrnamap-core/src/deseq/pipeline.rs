//! `DESeq()` then `results(contrast = c(factor, numerator, denominator))` with DESeq2 1.50.2's defaults (Wald test,
//! parametric trend, no LFC shrinkage, Cook's cutoff, independent filtering at alpha 0.1), after DESeq2 (LGPL >= 3;
//! conveyed under GPL-3.0).
//!
//! The port stops ([`DeseqError::Unsupported`]) where DESeq2 would do something it does not have yet: a parametric
//! trend that does not fit (DESeq2 switches to a local fit), and any model-matrix cell with 7 or more samples (DESeq2
//! may then replace outlier counts and refit; phase 5).

use super::checks::{check_counts, DeseqError};
use super::cooks::{cooks_distances, max_cooks, n_or_more_in_cell};
use super::dispersion::{gene_wise_dispersions, map_dispersion, parametric_trend, var_log_disp_ests, Trend, MIN_DISP};
use super::filter::{independent_filtering, Filtering};
use super::glm::{contrast_wald, fit_nbinom_glms};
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
    /// −2 × log likelihood.
    pub deviance: Vec<f64>,
    pub hat: Mat,
    pub cooks: Mat,
    pub max_cooks: Vec<f64>,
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
    if n_or_more_in_cell(x, 7).iter().any(|&b| b) {
        return Err(DeseqError::Unsupported(
            "a group of samples (a model-matrix cell) has 7 or more samples, where DESeq2 replaces outlier counts and refits"
                .into(),
        ));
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

    // Prior variance and MAP.
    let vlde = var_log_disp_ests(&gnz, &fit_nz);
    let mut disp_map = vec![f64::NAN; n];
    let mut dispersion = vec![f64::NAN; n];
    let mut disp_iter = vec![0usize; n];
    let mut disp_outlier = vec![false; n];
    let mut disp_fit = vec![f64::NAN; n];
    let (prior_var, prior_path) = if !gnz.iter().any(|&g| g >= MIN_DISP * 100.0) {
        notes.push(format!("all genes have dispersion estimates < {}, so every dispersion is {}", MIN_DISP * 10.0, MIN_DISP * 10.0));
        for &i in &nz {
            dispersion[i] = MIN_DISP * 10.0;
        }
        (0.25, PriorPath::Trigamma)
    } else {
        let (pv, path) = disp_prior_var(&gnz, &fit_nz, vlde, m, p).map_err(DeseqError::Input)?;
        for (r, &i) in nz.iter().enumerate() {
            let y = &counts.data[i * m..(i + 1) * m];
            let u = &gw.mu.data[i * m..(i + 1) * m];
            let (d, it) = map_dispersion(y, u, x, gnz[r], fit_nz[r], pv);
            disp_map[i] = d;
            disp_iter[i] = it;
            let outlier = gnz[r].ln() > fit_nz[r].ln() + 2.0 * vlde.sqrt();
            disp_outlier[i] = outlier;
            dispersion[i] = if outlier { gnz[r] } else { d };
        }
        (pv, path)
    };
    for (r, &i) in nz.iter().enumerate() {
        disp_fit[i] = fit_nz[r];
    }

    // Final GLM and Wald test.
    let cnz = sub_rows(counts, &nz);
    let alpha: Vec<f64> = nz.iter().map(|&i| dispersion[i]).collect();
    let fits = fit_nbinom_glms(&cnz, x, &sf, &alpha);
    let mut beta = Mat::zeros(n, p);
    let mut beta_se = Mat::zeros(n, p);
    beta.data.fill(f64::NAN);
    beta_se.data.fill(f64::NAN);
    let mut beta_iter = vec![0usize; n];
    let mut beta_conv = vec![false; n];
    let mut optim_row = vec![false; n];
    let mut deviance = vec![f64::NAN; n];
    let mut mu = Mat::zeros(n, m);
    let mut hat = Mat::zeros(n, m);
    hat.data.fill(f64::NAN);
    for (r, &i) in nz.iter().enumerate() {
        let f = &fits[r];
        beta.data[i * p..(i + 1) * p].copy_from_slice(&f.beta_log2);
        beta_se.data[i * p..(i + 1) * p].copy_from_slice(&f.se_log2);
        beta_iter[i] = f.iter;
        beta_conv[i] = f.converged;
        optim_row[i] = f.needs_optim;
        deviance[i] = -2.0 * f.log_like;
        mu.data[i * m..(i + 1) * m].copy_from_slice(&f.mu);
        hat.data[i * m..(i + 1) * m].copy_from_slice(&f.hat);
    }
    if optim_row.iter().any(|&o| o) {
        notes.push(format!(
            "{} genes did not converge by IRLS and were fit by a quasi-Newton fallback (DESeq2 uses R's optim): their \
             estimates can differ slightly from DESeq2's",
            optim_row.iter().filter(|&&o| o).count()
        ));
    }

    // Cook's distances.
    let norm = normalized(counts, &sf);
    let mut cooks = Mat::zeros(n, m);
    cooks.data.fill(f64::NAN);
    let cooks_nz = cooks_distances(&cnz, &sub_rows(&norm, &nz), &sub_rows(&mu, &nz), &sub_rows(&hat, &nz), x);
    for (r, &i) in nz.iter().enumerate() {
        cooks.data[i * m..(i + 1) * m].copy_from_slice(&cooks_nz.data[r * m..(r + 1) * m]);
    }
    let mc_nz = max_cooks(&cooks_nz, x);
    let mut maxc = vec![f64::NAN; n];
    for (r, &i) in nz.iter().enumerate() {
        maxc[i] = mc_nz[r];
    }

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
        for &i in &nz {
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
        for &i in &nz {
            let (est, se) =
                contrast_wald(x, &sf, dispersion[i], &beta.data[i * p..(i + 1) * p], &c);
            let s = est / se;
            lfc[i] = est;
            lfc_se[i] = se;
            stat[i] = s;
            pvalue[i] = 2.0 * pnorm_upper(s.abs());
        }
    }
    for &i in &nz {
        if contrast_all_zero[i] {
            lfc[i] = 0.0;
            stat[i] = 0.0;
            pvalue[i] = 1.0;
        }
    }

    // Cook's cutoff, with the two-group exception.
    let cutoff = qf(0.99, p as f64, (m - p) as f64);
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

    let filtering = independent_filtering(&bm.base_mean, &pvalue, 0.1);
    Ok(DeseqResult {
        size_factors: sf,
        base_mean: bm.base_mean,
        base_var: bm.base_var,
        all_zero: bm.all_zero,
        disp_gene_est: gw.disp,
        disp_gene_iter: gw.iter,
        disp_fit,
        disp_map,
        dispersion,
        disp_iter,
        disp_outlier,
        coefficients: mm.coefficients.clone(),
        beta,
        beta_se,
        beta_iter,
        beta_conv,
        optim_row,
        deviance,
        hat,
        cooks,
        max_cooks: maxc,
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
