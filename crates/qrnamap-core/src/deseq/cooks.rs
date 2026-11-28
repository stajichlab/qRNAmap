//! Cook's distances (`calculateCooksDistance`, `robustMethodOfMomentsDisp`, `trimmedCellVariance`, `recordMaxCooks`,
//! `nOrMoreInCell`), after DESeq2 1.50.2 (LGPL >= 3; conveyed under GPL-3.0).
//!
//! Cells are identical rows of the model matrix (values compared as R prints them, 15 significant digits), not factor
//! levels; a numeric covariate usually makes every sample its own cell.

use super::linalg::Mat;

/// A row of the model matrix as a key: each value to 15 significant digits.
fn row_key(x: &Mat, i: usize) -> String {
    (0..x.cols).map(|k| format!("{:.14e}", x[(i, k)])).collect::<Vec<_>>().join("_")
}

/// The cell (index in order of first appearance) of each sample.
pub fn cells(x: &Mat) -> Vec<usize> {
    let mut keys: Vec<String> = Vec::new();
    (0..x.rows)
        .map(|i| {
            let k = row_key(x, i);
            match keys.iter().position(|e| *e == k) {
                Some(p) => p,
                None => {
                    keys.push(k);
                    keys.len() - 1
                }
            }
        })
        .collect()
}

/// `nOrMoreInCell`: for each sample, whether its cell has at least `n` samples.
pub fn n_or_more_in_cell(x: &Mat, n: usize) -> Vec<bool> {
    let c = cells(x);
    c.iter().map(|&ci| c.iter().filter(|&&o| o == ci).count() >= n).collect()
}

/// R's `mean`: the sum divided by n, then one correction pass.
fn r_mean(v: &[f64]) -> f64 {
    let n = v.len() as f64;
    let s = v.iter().sum::<f64>() / n;
    if !s.is_finite() {
        return s;
    }
    let t: f64 = v.iter().map(|x| x - s).sum();
    s + t / n
}

/// R's `mean(x, trim = trim)`.
pub fn trimmed_mean(v: &[f64], trim: f64) -> f64 {
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    if trim >= 0.5 {
        return if n % 2 == 1 { s[n / 2] } else { (s[n / 2 - 1] + s[n / 2]) / 2.0 };
    }
    if trim > 0.0 {
        let lo = (n as f64 * trim).floor() as usize + 1;
        let hi = n + 1 - lo;
        return r_mean(&s[lo - 1..hi]);
    }
    r_mean(&s)
}

/// Trim and scale by cell size (`cut(n, c(0, 3.5, 23.5, Inf))`).
fn trim_scale(n: usize) -> (f64, f64) {
    if n <= 3 {
        (1.0 / 3.0, 2.04)
    } else if n <= 23 {
        (1.0 / 4.0, 1.86)
    } else {
        (1.0 / 8.0, 1.51)
    }
}

/// `robustMethodOfMomentsDisp`: per gene, (v − mean) / mean² floored at 0.04, where v is the largest trimmed cell
/// variance over cells with >= 3 samples (or the trimmed variance over all samples if there is no such cell). `norm`
/// is the normalized counts (genes × samples).
pub fn robust_moments_disp(norm: &Mat, x: &Mat) -> Vec<f64> {
    let (n, m) = (norm.rows, norm.cols);
    let c = cells(x);
    let ncell = c.iter().copied().max().map_or(0, |v| v + 1);
    let size: Vec<usize> = (0..ncell).map(|k| c.iter().filter(|&&o| o == k).count()).collect();
    let big: Vec<usize> = (0..ncell).filter(|&k| size[k] >= 3).collect();
    (0..n)
        .map(|i| {
            let row = &norm.data[i * m..(i + 1) * m];
            let v = if !big.is_empty() {
                big.iter()
                    .map(|&k| {
                        let vals: Vec<f64> = (0..m).filter(|&j| c[j] == k).map(|j| row[j]).collect();
                        let (trim, scale) = trim_scale(vals.len());
                        let mean = trimmed_mean(&vals, trim);
                        let sq: Vec<f64> = vals.iter().map(|v| (v - mean) * (v - mean)).collect();
                        scale * trimmed_mean(&sq, trim)
                    })
                    .fold(f64::NEG_INFINITY, f64::max)
            } else {
                let mean = trimmed_mean(row, 1.0 / 8.0);
                let sq: Vec<f64> = row.iter().map(|v| (v - mean) * (v - mean)).collect();
                1.51 * trimmed_mean(&sq, 1.0 / 8.0)
            };
            let mean = r_mean(row);
            ((v - mean) / (mean * mean)).max(0.04)
        })
        .collect()
}

/// Cook's distances (genes × samples): (y − μ)² / (μ + αμ²) / p · h / (1 − h)², with α from
/// [`robust_moments_disp`], μ and h from the final GLM.
pub fn cooks_distances(counts: &Mat, norm: &Mat, mu: &Mat, hat: &Mat, x: &Mat) -> Mat {
    let disp = robust_moments_disp(norm, x);
    let p = x.cols as f64;
    let mut out = Mat::zeros(counts.rows, counts.cols);
    for i in 0..counts.rows {
        for j in 0..counts.cols {
            let u = mu[(i, j)];
            let v = u + disp[i] * u * u;
            let h = hat[(i, j)];
            out[(i, j)] = (counts[(i, j)] - u).powi(2) / v / p * h / ((1.0 - h) * (1.0 - h));
        }
    }
    out
}

/// `recordMaxCooks`: the largest Cook's distance over samples in cells with >= 3 samples; NaN (NA) when m <= p or
/// there are none.
pub fn max_cooks(cooks: &Mat, x: &Mat) -> Vec<f64> {
    let use_: Vec<bool> = n_or_more_in_cell(x, 3);
    if x.rows <= x.cols || !use_.iter().any(|&u| u) {
        return vec![f64::NAN; cooks.rows];
    }
    (0..cooks.rows)
        .map(|i| (0..cooks.cols).filter(|&j| use_[j]).map(|j| cooks[(i, j)]).fold(f64::NEG_INFINITY, f64::max))
        .collect()
}
