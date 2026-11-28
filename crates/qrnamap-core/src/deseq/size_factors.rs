//! Median-of-ratios size factors (`estimateSizeFactorsForMatrix`, type "ratio") and the per-gene mean and variance of
//! the normalized counts (`getBaseMeansAndVariances`), after DESeq2 1.50.2 (LGPL >= 3; conveyed under GPL-3.0).

use super::checks::{input, DeseqError};
use super::linalg::Mat;

/// Size factors of a genes × samples count matrix: per sample, exp of the median over genes with no zero count of
/// log(count) − mean log count of the gene. Errors when every gene has a zero (DESeq2's message).
pub fn size_factors(counts: &Mat) -> Result<Vec<f64>, DeseqError> {
    let (n, m) = (counts.rows, counts.cols);
    let loggeomeans: Vec<f64> =
        (0..n).map(|i| (0..m).map(|j| counts[(i, j)].ln()).sum::<f64>() / m as f64).collect();
    if loggeomeans.iter().all(|v| v.is_infinite()) {
        return Err(input("every gene contains at least one zero, cannot compute log geometric means"));
    }
    let mut sf = Vec::with_capacity(m);
    for j in 0..m {
        let mut r: Vec<f64> = (0..n)
            .filter(|&i| loggeomeans[i].is_finite() && counts[(i, j)] > 0.0)
            .map(|i| counts[(i, j)].ln() - loggeomeans[i])
            .collect();
        sf.push(median(&mut r).exp());
    }
    Ok(sf)
}

/// R's `median` (the mean of the two middle values for an even count).
fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n == 0 {
        f64::NAN
    } else if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// Normalized counts: each column divided by its size factor.
pub fn normalized(counts: &Mat, sf: &[f64]) -> Mat {
    let mut out = counts.clone();
    for i in 0..counts.rows {
        for j in 0..counts.cols {
            out[(i, j)] = counts[(i, j)] / sf[j];
        }
    }
    out
}

/// Per gene: baseMean (mean of normalized counts), baseVar (their sample variance) and allZero.
pub struct BaseMeans {
    pub base_mean: Vec<f64>,
    pub base_var: Vec<f64>,
    pub all_zero: Vec<bool>,
}

pub fn base_means_and_variances(counts: &Mat, sf: &[f64]) -> BaseMeans {
    let norm = normalized(counts, sf);
    let m = counts.cols as f64;
    let mut out = BaseMeans { base_mean: Vec::new(), base_var: Vec::new(), all_zero: Vec::new() };
    for i in 0..counts.rows {
        let row = &norm.data[i * counts.cols..(i + 1) * counts.cols];
        let mean = row.iter().sum::<f64>() / m;
        let var = row.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (m - 1.0);
        out.base_mean.push(mean);
        out.base_var.push(var);
        out.all_zero.push((0..counts.cols).all(|j| counts[(i, j)] == 0.0));
    }
    out
}
