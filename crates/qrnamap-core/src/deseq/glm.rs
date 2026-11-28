//! The negative binomial GLM fit: DESeq2's `fitNbinomGLMs` (R) up to the `optim` fallback, and its C++ `fitBeta`
//! (IRLS with a ridge, solved by QR), after DESeq2 1.50.2 (LGPL >= 3; conveyed under GPL-3.0). Also `linearModelMu`.
//!
//! IRLS works on the natural log scale. Start: least squares of log(normalized count + 0.1) on the model matrix. Each
//! step solves [√W X; √Λ] β = [√W z; 0] by QR, with W = μ / (1 + αμ), z = log(μ / s) + (y − μ) / μ, and μ floored at
//! `minmu`. Converged when |dev − dev_old| / (|dev| + 0.1) < tol after the first step; a row is abandoned
//! (iterations = maxit) when any |β| > 30 or the test is NaN. Rows that did not converge, have a NaN coefficient or a
//! non-positive variance need DESeq2's `optim` fallback, which is phase 4: here they are flagged ([`GlmRow::needs_optim`]).

use super::linalg::{inverse_spd, Mat, Qr};
use super::special::dnbinom_mu_log;

/// DESeq2's floor on μ in the weights, deviance, hat values and dispersion fits.
pub const MINMU: f64 = 0.5;
/// DESeq2's ridge on each coefficient on the log2 scale (`lambda = rep(1e-6, p)`).
pub const LAMBDA_LOG2: f64 = 1e-6;
pub const BETA_TOL: f64 = 1e-8;
pub const MAXIT: usize = 100;

/// `fitBeta` for one gene (natural log scale).
#[derive(Debug, Clone)]
pub struct BetaFit {
    pub beta: Vec<f64>,
    /// Diagonal of (X'WX + Λ)⁻¹ X'WX (X'WX + Λ)⁻¹.
    pub beta_var: Vec<f64>,
    pub iter: usize,
    /// −2 × the log likelihood at the last step, with floored μ (fitBeta's own deviance).
    pub deviance: f64,
    /// Diagonal of the hat matrix √W X (X'WX + Λ)⁻¹ X' √W.
    pub hat: Vec<f64>,
}

fn eta(x: &Mat, beta: &[f64], i: usize) -> f64 {
    (0..x.cols).map(|k| x[(i, k)] * beta[k]).sum()
}

/// `fitBeta` for one gene: counts `y`, model matrix `x`, normalization factors `nf` (size factors), dispersion `alpha`,
/// start `beta0`, ridge `lambda` (natural log scale).
#[allow(clippy::too_many_arguments)]
pub fn fit_beta(y: &[f64], x: &Mat, nf: &[f64], alpha: f64, beta0: &[f64], lambda: &[f64], tol: f64, maxit: usize, minmu: f64) -> BetaFit {
    let (m, p) = (x.rows, x.cols);
    let mut beta = beta0.to_vec();
    let mut mu: Vec<f64> = (0..m).map(|j| (nf[j] * eta(x, &beta, j).exp()).max(minmu)).collect();
    let mut dev = 0.0;
    let mut dev_old = 0.0;
    let mut iter = 0;
    let size = 1.0 / alpha;
    for t in 0..maxit {
        iter += 1;
        let w: Vec<f64> = mu.iter().map(|&u| u / (1.0 + alpha * u)).collect();
        let mut a = Mat::zeros(m + p, p);
        let mut b = vec![0.0; m + p];
        for j in 0..m {
            let sw = w[j].sqrt();
            for k in 0..p {
                a[(j, k)] = x[(j, k)] * sw;
            }
            let z = (mu[j] / nf[j]).ln() + (y[j] - mu[j]) / mu[j];
            b[j] = z * sw;
        }
        for k in 0..p {
            a[(m + k, k)] = lambda[k].sqrt();
        }
        beta = Qr::new(&a).solve(&b);
        if beta.iter().any(|v| v.abs() > 30.0) {
            iter = maxit;
            break;
        }
        for j in 0..m {
            mu[j] = (nf[j] * eta(x, &beta, j).exp()).max(minmu);
        }
        dev = 0.0;
        for j in 0..m {
            dev += -2.0 * dnbinom_mu_log(y[j], size, mu[j]);
        }
        let conv = (dev - dev_old).abs() / (dev.abs() + 0.1);
        if conv.is_nan() {
            iter = maxit;
            break;
        }
        if t > 0 && conv < tol {
            break;
        }
        dev_old = dev;
    }
    // Covariance and hat values at the final μ.
    let w: Vec<f64> = mu.iter().map(|&u| u / (1.0 + alpha * u)).collect();
    let mut xtwx = Mat::zeros(p, p);
    for a in 0..p {
        for b in 0..p {
            xtwx[(a, b)] = (0..m).map(|j| x[(j, a)] * w[j] * x[(j, b)]).sum();
        }
    }
    let mut xtwxr = xtwx.clone();
    for k in 0..p {
        xtwxr[(k, k)] += lambda[k];
    }
    let (beta_var, hat) = match inverse_spd(&xtwxr) {
        Some(inv) => {
            let sigma = inv.matmul(&xtwx).matmul(&inv);
            let hat = (0..m)
                .map(|j| {
                    let mut h = 0.0;
                    for a in 0..p {
                        for b in 0..p {
                            h += x[(j, a)] * w[j].sqrt() * (x[(j, b)] * w[j].sqrt() * inv[(b, a)]);
                        }
                    }
                    h
                })
                .collect();
            ((0..p).map(|k| sigma[(k, k)]).collect(), hat)
        }
        None => (vec![f64::NAN; p], vec![f64::NAN; m]),
    };
    BetaFit { beta, beta_var, iter, deviance: dev, hat }
}

/// One gene's GLM, as `fitNbinomGLMs` reports it before the `optim` fallback.
#[derive(Debug, Clone)]
pub struct GlmRow {
    /// Coefficients on the log2 scale.
    pub beta_log2: Vec<f64>,
    /// Standard errors on the log2 scale (negative variances give 0).
    pub se_log2: Vec<f64>,
    pub iter: usize,
    /// iter < maxit.
    pub converged: bool,
    /// Not converged, a NaN coefficient, or a non-positive variance: DESeq2 refits these rows with `optim` (phase 4).
    pub needs_optim: bool,
    /// μ = s · exp(Xβ), not floored.
    pub mu: Vec<f64>,
    /// Σ log dnbinom(y; 1/α, μ) with the unfloored μ (`nbinomLogLike`); DESeq2's `deviance` column is −2 × this.
    pub log_like: f64,
    pub hat: Vec<f64>,
}

/// Least-squares fitted values of each row of `y` (genes × samples) on `x` (`linearModelMu`).
pub fn linear_model_mu(y: &Mat, x: &Mat) -> Mat {
    let qr = Qr::new(x);
    let mut out = Mat::zeros(y.rows, y.cols);
    for i in 0..y.rows {
        let row = &y.data[i * y.cols..(i + 1) * y.cols];
        let b = qr.solve(row);
        for j in 0..y.cols {
            out[(i, j)] = eta(x, &b, j);
        }
    }
    out
}

/// `fitNbinomGLMs` (without `optim`) for every row of `counts` (genes × samples, no all-zero rows), size factors `sf`,
/// dispersions `alpha`.
pub fn fit_nbinom_glms(counts: &Mat, x: &Mat, sf: &[f64], alpha: &[f64]) -> Vec<GlmRow> {
    let (m, p) = (x.rows, x.cols);
    let qr = Qr::new(x);
    let lambda = vec![LAMBDA_LOG2 / std::f64::consts::LN_2.powi(2); p];
    let log2e = std::f64::consts::LOG2_E;
    (0..counts.rows)
        .map(|i| {
            let y = &counts.data[i * m..(i + 1) * m];
            let ly: Vec<f64> = (0..m).map(|j| (y[j] / sf[j] + 0.1).ln()).collect();
            let beta0 = qr.solve(&ly);
            let f = fit_beta(y, x, sf, alpha[i], &beta0, &lambda, BETA_TOL, MAXIT, MINMU);
            let mu: Vec<f64> = (0..m).map(|j| sf[j] * eta(x, &f.beta, j).exp()).collect();
            let log_like = (0..m).map(|j| dnbinom_mu_log(y[j], 1.0 / alpha[i], mu[j])).sum();
            let converged = f.iter < MAXIT;
            let stable = f.beta.iter().all(|v| !v.is_nan());
            let var_positive = f.beta_var.iter().all(|&v| v > 0.0);
            GlmRow {
                beta_log2: f.beta.iter().map(|b| log2e * b).collect(),
                se_log2: f.beta_var.iter().map(|v| log2e * v.max(0.0).sqrt()).collect(),
                iter: f.iter,
                converged,
                needs_optim: !converged || !stable || !var_positive,
                mu,
                log_like,
                hat: f.hat,
            }
        })
        .collect()
}
