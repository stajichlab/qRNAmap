//! Dispersion estimation, after DESeq2 1.50.2 (`estimateDispersionsGeneEst` in R; `log_posterior`, `dlog_posterior`,
//! `fitDisp` and `fitDispGrid` in C++; LGPL >= 3, conveyed under GPL-3.0). Phase 3: the gene-wise estimates. The
//! Cox–Reid adjusted profile likelihood is always used (`useCR = TRUE`), with no observation weights.

use super::glm::{fit_nbinom_glms, linear_model_mu, MINMU};
use super::linalg::{cholesky, inverse_spd, Mat};
use super::size_factors::{base_means_and_variances, normalized};
use super::special::{digamma, lgamma};

pub const MIN_DISP: f64 = 1e-8;
pub const KAPPA_0: f64 = 1.0;
pub const DISP_TOL: f64 = 1e-6;
pub const DISP_MAXIT: usize = 100;

/// X' diag(d) X.
fn xtdx(x: &Mat, d: &[f64]) -> Mat {
    let p = x.cols;
    let mut b = Mat::zeros(p, p);
    for a in 0..p {
        for c in 0..p {
            b[(a, c)] = (0..x.rows).map(|j| x[(j, a)] * d[j] * x[(j, c)]).sum();
        }
    }
    b
}

/// A normal prior on log α (used by the MAP step, phase 4).
#[derive(Debug, Clone, Copy)]
pub struct Prior {
    pub mean: f64,
    pub var: f64,
}

/// The log posterior of log α: NB log likelihood − ½ log det(X'WX) (Cox–Reid), plus the prior if given.
pub fn log_posterior(log_alpha: f64, y: &[f64], mu: &[f64], x: &Mat, prior: Option<Prior>) -> f64 {
    let alpha = log_alpha.exp();
    let w: Vec<f64> = mu.iter().map(|&u| 1.0 / (1.0 / u + alpha)).collect();
    let cr = match cholesky(&xtdx(x, &w)) {
        Some(l) => {
            let det: f64 = (0..x.cols).map(|k| l[(k, k)] * l[(k, k)]).product();
            -0.5 * det.ln()
        }
        None => f64::NAN,
    };
    let an1 = 1.0 / alpha;
    let lg = lgamma(an1);
    let mut ll = 0.0;
    for (&yj, &uj) in y.iter().zip(mu) {
        ll += lgamma(yj + an1) - lg - yj * (uj + an1).ln() - an1 * (1.0 + uj * alpha).ln();
    }
    let pr = prior.map_or(0.0, |p| -0.5 * (log_alpha - p.mean).powi(2) / p.var);
    ll + pr + cr
}

/// d log posterior / d log α.
pub fn dlog_posterior(log_alpha: f64, y: &[f64], mu: &[f64], x: &Mat, prior: Option<Prior>) -> f64 {
    let alpha = log_alpha.exp();
    let w: Vec<f64> = mu.iter().map(|&u| 1.0 / (1.0 / u + alpha)).collect();
    let dw: Vec<f64> = mu.iter().map(|&u| -1.0 / (1.0 / u + alpha).powi(2)).collect();
    let p = x.cols;
    let cr = match inverse_spd(&xtdx(x, &w)) {
        Some(bi) => {
            let db = xtdx(x, &dw);
            let mut tr = 0.0;
            for a in 0..p {
                for c in 0..p {
                    tr += bi[(a, c)] * db[(c, a)];
                }
            }
            -0.5 * tr
        }
        None => f64::NAN,
    };
    let an1 = 1.0 / alpha;
    let an2 = an1 * an1;
    let dg = digamma(an1);
    let mut s = 0.0;
    for (&yj, &uj) in y.iter().zip(mu) {
        s += dg + (1.0 + uj * alpha).ln() - uj * alpha / (1.0 + uj * alpha) - digamma(yj + an1) + yj / (uj + an1);
    }
    let pr = prior.map_or(0.0, |p| -(log_alpha - p.mean) / p.var);
    (an2 * s + cr) * alpha + pr
}

/// The result of `fitDisp` for one gene.
#[derive(Debug, Clone, Copy)]
pub struct DispFit {
    pub log_alpha: f64,
    pub iter: usize,
    pub initial_lp: f64,
    pub last_lp: f64,
}

/// `fitDisp`: maximize the log posterior over log α by a backtracking (Armijo) line search along the gradient.
pub fn fit_disp(y: &[f64], mu: &[f64], x: &Mat, log_alpha0: f64, prior: Option<Prior>, min_log_alpha: f64) -> DispFit {
    let epsilon = 1e-4;
    let mut a = log_alpha0;
    let mut lp = log_posterior(a, y, mu, x, prior);
    let mut dlp = dlog_posterior(a, y, mu, x, prior);
    let mut kappa = KAPPA_0;
    let initial_lp = lp;
    let mut iter = 0;
    let mut iter_accept = 0;
    for _ in 0..DISP_MAXIT {
        iter += 1;
        let a_propose = a + kappa * dlp;
        if a_propose < -30.0 {
            kappa = (-30.0 - a) / dlp;
        }
        if a_propose > 10.0 {
            kappa = (10.0 - a) / dlp;
        }
        let theta_kappa = -log_posterior(a + kappa * dlp, y, mu, x, prior);
        let theta_hat_kappa = -lp - kappa * epsilon * dlp * dlp;
        if theta_kappa <= theta_hat_kappa {
            iter_accept += 1;
            a += kappa * dlp;
            let lpnew = log_posterior(a, y, mu, x, prior);
            let change = lpnew - lp;
            if change < DISP_TOL {
                lp = lpnew;
                break;
            }
            if a < min_log_alpha {
                break;
            }
            lp = lpnew;
            dlp = dlog_posterior(a, y, mu, x, prior);
            kappa = (kappa * 1.1).min(KAPPA_0);
            if iter_accept % 5 == 0 {
                kappa /= 2.0;
            }
        } else {
            kappa /= 2.0;
        }
    }
    DispFit { log_alpha: a, iter, initial_lp, last_lp: lp }
}

/// `n` points from `from` to `to` as R's `seq(from, to, length.out = n)` (and Armadillo's `linspace`) make them.
fn seq_len_out(from: f64, to: f64, n: usize) -> Vec<f64> {
    let by = (to - from) / (n - 1) as f64;
    let mut v: Vec<f64> = (0..n).map(|i| from + i as f64 * by).collect();
    v[n - 1] = to;
    v
}

/// `fitDispGridWrapper` + `fitDispGrid`: the best of 20 log α from log(1e-8) to log(max(10, m)), then the best of 20
/// points within one grid step of it. Returns α.
pub fn fit_disp_grid(y: &[f64], mu: &[f64], x: &Mat, prior: Option<Prior>) -> f64 {
    let n = 20;
    let grid = seq_len_out(MIN_DISP.ln(), (x.rows.max(10) as f64).ln(), n);
    let delta = grid[1] - grid[0];
    let best = |g: &[f64]| -> f64 {
        let mut idx = 0;
        let mut max = f64::NEG_INFINITY;
        for (t, &a) in g.iter().enumerate() {
            let lp = log_posterior(a, y, mu, x, prior);
            if lp > max {
                max = lp;
                idx = t;
            }
        }
        g[idx]
    };
    let a_hat = best(&grid);
    let fine = seq_len_out(a_hat - delta, a_hat + delta, n);
    best(&fine).exp()
}

/// Gene-wise dispersion estimates (`estimateDispersionsGeneEst` with its defaults, niter = 1).
#[derive(Debug, Clone)]
pub struct GeneWise {
    /// dispGeneEst; NaN for all-zero genes.
    pub disp: Vec<f64>,
    /// dispGeneIter (fitDisp's iterations); 0 for all-zero genes.
    pub iter: Vec<usize>,
    /// The estimate came from the grid search.
    pub grid: Vec<bool>,
    /// μ used (genes × samples, floored at 0.5; zero rows for all-zero genes).
    pub mu: Mat,
    /// μ came from the linear model (the model matrix has as many distinct rows as columns), not the GLM.
    pub linear_mu: bool,
    /// The GLM for μ did not converge for this gene: DESeq2 refits it with `optim` (phase 4), so μ and the estimate may
    /// differ from DESeq2's.
    pub mu_needs_optim: Vec<bool>,
}

/// Number of distinct rows of the model matrix, comparing values as R's `paste0` prints them (15 significant digits).
pub fn model_matrix_groups(x: &Mat) -> usize {
    let mut rows: Vec<String> =
        (0..x.rows).map(|i| (0..x.cols).map(|k| format!("{:.14e}", x[(i, k)])).collect::<Vec<_>>().join("__")).collect();
    rows.sort();
    rows.dedup();
    rows.len()
}

/// Gene-wise dispersions of `counts` (genes × samples) with size factors `sf` and model matrix `x` (already checked:
/// full rank, m > p).
pub fn gene_wise_dispersions(counts: &Mat, sf: &[f64], x: &Mat) -> GeneWise {
    let (n, m, p) = (counts.rows, counts.cols, x.cols);
    let bm = base_means_and_variances(counts, sf);
    let nz: Vec<usize> = (0..n).filter(|&i| !bm.all_zero[i]).collect();
    let mut cnz = Mat::zeros(nz.len(), m);
    for (r, &i) in nz.iter().enumerate() {
        for j in 0..m {
            cnz[(r, j)] = counts[(i, j)];
        }
    }
    let norm = normalized(&cnz, sf);

    // alpha_init = min(rough, moments), clamped.
    let lin = linear_model_mu(&norm, x);
    let xim = sf.iter().map(|s| 1.0 / s).sum::<f64>() / m as f64;
    let max_disp = (m as f64).max(10.0);
    let alpha_init: Vec<f64> = (0..nz.len())
        .map(|r| {
            let mut est = 0.0;
            for j in 0..m {
                let u = lin[(r, j)].max(1.0);
                let yv = norm[(r, j)];
                est += ((yv - u) * (yv - u) - u) / (u * u);
            }
            let rough = (est / (m - p) as f64).max(0.0);
            let (bmean, bvar) = (bm.base_mean[nz[r]], bm.base_var[nz[r]]);
            let moments = (bvar - xim * bmean) / (bmean * bmean);
            rough.min(moments).max(MIN_DISP).min(max_disp)
        })
        .collect();

    // μ.
    let linear_mu = model_matrix_groups(x) == p;
    let mut mu = Mat::zeros(nz.len(), m);
    let mut mu_needs_optim = vec![false; nz.len()];
    if linear_mu {
        for r in 0..nz.len() {
            for j in 0..m {
                mu[(r, j)] = lin[(r, j)] * sf[j];
            }
        }
    } else {
        for (r, row) in fit_nbinom_glms(&cnz, x, sf, &alpha_init).into_iter().enumerate() {
            mu_needs_optim[r] = row.needs_optim;
            for j in 0..m {
                mu[(r, j)] = row.mu[j];
            }
        }
    }
    for v in &mut mu.data {
        if *v < MINMU {
            *v = MINMU;
        }
    }

    let mut out = GeneWise {
        disp: vec![f64::NAN; n],
        iter: vec![0; n],
        grid: vec![false; n],
        mu: Mat::zeros(n, m),
        linear_mu,
        mu_needs_optim: vec![false; n],
    };
    let min_log_alpha = (MIN_DISP / 10.0).ln();
    for (r, &i) in nz.iter().enumerate() {
        let y = &cnz.data[r * m..(r + 1) * m];
        let u = &mu.data[r * m..(r + 1) * m];
        let f = fit_disp(y, u, x, alpha_init[r].ln(), None, min_log_alpha);
        let mut est = f.log_alpha.exp().min(max_disp);
        if f.last_lp < f.initial_lp + f.initial_lp.abs() / 1e6 {
            est = alpha_init[r];
        }
        let conv = f.iter < DISP_MAXIT && f.iter != 1;
        if !conv && est > MIN_DISP * 10.0 {
            est = fit_disp_grid(y, u, x, None);
            out.grid[i] = true;
        }
        out.disp[i] = est.max(MIN_DISP).min(max_disp);
        out.iter[i] = f.iter;
        out.mu_needs_optim[i] = mu_needs_optim[r];
        out.mu.data[i * m..(i + 1) * m].copy_from_slice(u);
    }
    out
}
