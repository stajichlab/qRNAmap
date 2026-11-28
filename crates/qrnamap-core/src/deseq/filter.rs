//! R's `quantile(type = 7)` and `p.adjust(method = "BH")`, as DESeq2's independent filtering uses them
//! (`pvalueAdjustment`, R/results.R). NA is `f64::NAN`.

/// `quantile(x, probs, type = 7, names = FALSE)` for finite `x` (NaN values are an error in R unless removed; here they
/// must be removed by the caller). Panics on empty `x` or a probability outside [0, 1].
pub fn quantile7(x: &[f64], probs: &[f64]) -> Vec<f64> {
    assert!(!x.is_empty(), "quantile7: empty x");
    let mut s = x.to_vec();
    s.sort_by(f64::total_cmp);
    let n = s.len();
    probs
        .iter()
        .map(|&p| {
            assert!((0.0..=1.0).contains(&p), "quantile7: probability {p} outside [0, 1]");
            // R 4.5 (quantile.default, type 7): index <- 1 + max(n - 1, 0) * probs; lo <- floor(index);
            // hi <- ceiling(index); qs <- x[lo]; i <- which(index > lo & x[hi] != qs); h <- (index - lo)[i];
            // qs[i] <- (1 - h) * qs[i] + h * x[hi[i]]
            let index = 1.0 + (n - 1) as f64 * p;
            let lo = index.floor();
            let qs = s[lo as usize - 1];
            let xhi = s[index.ceil() as usize - 1];
            if index > lo && xhi != qs {
                let h = index - lo;
                (1.0 - h) * qs + h * xhi
            } else {
                qs
            }
        })
        .collect()
}

/// `p.adjust(p, method = "BH")`: Benjamini–Hochberg adjusted p-values; NaN in, NaN out, and n counts only the
/// non-NaN values (R's `n = length(p)` after dropping NA).
pub fn bh_adjust(p: &[f64]) -> Vec<f64> {
    let idx: Vec<usize> = (0..p.len()).filter(|&i| !p[i].is_nan()).collect();
    let n = idx.len();
    let mut out = vec![f64::NAN; p.len()];
    if n == 0 {
        return out;
    }
    // R: i <- lp:1L; o <- order(p, decreasing = TRUE); ro <- order(o);
    //    pmin(1, cummin(n / i * p[o]))[ro]
    let mut o = idx.clone();
    o.sort_by(|&a, &b| p[b].total_cmp(&p[a])); // decreasing, stable
    let mut cm = f64::INFINITY;
    for (k, &j) in o.iter().enumerate() {
        let i = (n - k) as f64;
        let v = n as f64 / i * p[j];
        cm = cm.min(v);
        out[j] = cm.min(1.0);
    }
    out
}

/// The outcome of DESeq2's independent filtering (`pvalueAdjustment` with its defaults).
#[derive(Debug, Clone)]
pub struct Filtering {
    /// Adjusted p-values (NaN for filtered genes and NA p-values).
    pub padj: Vec<f64>,
    /// The 50 quantile levels tried.
    pub theta: Vec<f64>,
    /// Rejections (padj < alpha) at each level.
    pub num_rej: Vec<f64>,
    /// `lowess(numRej ~ theta, f = 1/5)` at each level.
    pub lowess: Vec<f64>,
    /// The chosen level (0-based; DESeq2's j − 1).
    pub j: usize,
    /// The baseMean cutoff at the chosen level.
    pub threshold: f64,
}

/// R's `seq(from, to, length.out = n)` for n > 2.
fn seq_len_out(from: f64, to: f64, n: usize) -> Vec<f64> {
    if from == to {
        return vec![from; n];
    }
    let n1 = (n - 1) as f64;
    let mut v: Vec<f64> = (0..n).map(|i| from + i as f64 * ((to - from) / n1)).collect();
    v[n - 1] = to;
    v
}

/// Independent filtering on the mean of normalized counts (`pvalueAdjustment`, `filtered_p`), alpha = 0.1 by default:
/// at 50 quantiles θ of baseMean, BH-adjust the p-values of genes with baseMean >= the quantile and count rejections;
/// fit `lowess(numRej ~ θ, f = 1/5)`; if at most 10 rejections anywhere, do not filter (j = 1); else take the first θ
/// whose rejections exceed max(fit) − RMSE (residuals at θ with rejections only), else 90% or 80% of max(fit), else 1.
pub fn independent_filtering(base_mean: &[f64], pvalue: &[f64], alpha: f64) -> Filtering {
    let n = base_mean.len();
    let lower = base_mean.iter().filter(|&&b| b == 0.0).count() as f64 / n as f64;
    let upper = if lower < 0.95 { 0.95 } else { 1.0 };
    let theta = seq_len_out(lower, upper, 50);
    let cutoffs = quantile7(base_mean, &theta);
    let mut cols: Vec<Vec<f64>> = Vec::with_capacity(theta.len());
    for &cut in &cutoffs {
        let use_: Vec<usize> = (0..n).filter(|&i| base_mean[i] >= cut).collect();
        let mut col = vec![f64::NAN; n];
        if !use_.is_empty() {
            let sub: Vec<f64> = use_.iter().map(|&i| pvalue[i]).collect();
            for (k, a) in bh_adjust(&sub).into_iter().enumerate() {
                col[use_[k]] = a;
            }
        }
        cols.push(col);
    }
    let num_rej: Vec<f64> = cols.iter().map(|c| c.iter().filter(|&&v| v < alpha).count() as f64).collect();
    let (_, fit) = super::smooth::lowess(&theta, &num_rej, 1.0 / 5.0, 3, None);
    let max_rej = num_rej.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let j = if max_rej <= 10.0 {
        0
    } else {
        let resid: Vec<f64> = (0..theta.len()).filter(|&k| num_rej[k] > 0.0).map(|k| num_rej[k] - fit[k]).collect();
        let max_fit = fit.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let rmse = (resid.iter().map(|r| r * r).sum::<f64>() / resid.len() as f64).sqrt();
        let thresh = max_fit - rmse;
        let first = |t: f64| num_rej.iter().position(|&r| r > t);
        first(thresh).or_else(|| first(0.9 * max_fit)).or_else(|| first(0.8 * max_fit)).unwrap_or(0)
    };
    Filtering { padj: cols[j].clone(), theta, num_rej, lowess: fit, j, threshold: cutoffs[j] }
}
