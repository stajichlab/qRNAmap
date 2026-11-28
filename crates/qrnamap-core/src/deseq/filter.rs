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
