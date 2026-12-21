//! DESeq2's dispersion prior variance (`estimateDispersionsPriorVar`). With m − p > 3 it is
//! max(varLogDispEsts − ψ'((m − p)/2), 0.25). With m − p <= 3 DESeq2 matches the histogram of the log dispersion
//! residuals to simulated ones (`set.seed(2)`, 1e4 draws of log χ²/df plus N(0, x) for x on 200 points in [0, 8]); the
//! simulated histograms depend only on m − p and are precomputed in R (`prior_hist.tsv`, made by
//! `validation/de/deseq2_prior_table.R`). The KL divergences are smoothed with R's `loess(span = 0.2)` and the argmin is
//! taken on 1000 points, floored at 0.25.

use super::dispersion::MIN_DISP;
use super::loess::loess_predict;
use super::special::trigamma;

const TABLE: &str = include_str!("prior_hist.tsv");

/// One simulated histogram: m − p, the variance x, the number of draws inside (−10, 10), and the 40 bin counts.
struct Row {
    df: usize,
    x: f64,
    n: f64,
    counts: [f64; 40],
}

fn table() -> Vec<Row> {
    TABLE
        .lines()
        .skip(1)
        .filter(|l| !l.is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert!(
                f.len() >= 44,
                "prior_hist.tsv row has fewer than 44 columns: found {}",
                f.len()
            );
            let mut counts = [0.0; 40];
            for (k, c) in counts.iter_mut().enumerate() {
                *c = f[4 + k].parse().expect("prior_hist.tsv: count");
            }
            Row {
                df: f[0].parse().expect("prior_hist.tsv: df"),
                x: f[2].parse().expect("prior_hist.tsv: x"),
                n: f[3].parse().expect("prior_hist.tsv: n"),
                counts,
            }
        })
        .collect()
}

/// `hist(v, breaks = -20:20/2)$density`: R's bins are right-closed with the lowest included, and its breaks are moved
/// by 1e-7 × the bin width (down for the first, up for the rest) before counting.
fn hist_density(v: &[f64]) -> [f64; 40] {
    let diddle = 1e-7 * 0.5;
    let fuzzy: Vec<f64> = (0..=40).map(|k| (k as f64 - 20.0) / 2.0 + if k == 0 { -diddle } else { diddle }).collect();
    let mut counts = [0.0; 40];
    let mut n = 0.0;
    for &x in v {
        if x < fuzzy[0] || x > fuzzy[40] {
            continue;
        }
        let k = (1..=40).find(|&k| x <= fuzzy[k]).unwrap();
        counts[k - 1] += 1.0;
        n += 1.0;
    }
    counts.map(|c| c / (n * 0.5))
}

/// R's `seq(from, to, length.out = n)`.
fn seq_len_out(from: f64, to: f64, n: usize) -> Vec<f64> {
    let n1 = (n - 1) as f64;
    let mut v: Vec<f64> = (0..n).map(|i| from + i as f64 * ((to - from) / n1)).collect();
    v[n - 1] = to;
    v
}

/// Which way the prior variance was found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PriorPath {
    /// max(varLogDispEsts − ψ'((m − p)/2), 0.25).
    Trigamma,
    /// The m − p <= 3 histogram match.
    Simulation,
}

/// `dispPriorVar` from the gene-wise estimates and the trend at each non-zero gene, m samples and p coefficients
/// (m > p). Errors (DESeq2's `stop`) when no gene-wise estimate is >= 100 · minDisp.
pub fn disp_prior_var(gene: &[f64], fit: &[f64], var_log_disp_ests: f64, m: usize, p: usize) -> Result<(f64, PriorPath), String> {
    let above: Vec<usize> = (0..gene.len()).filter(|&i| gene[i] >= MIN_DISP * 100.0).collect();
    if above.is_empty() {
        return Err("no data found which is greater than minDisp".into());
    }
    let df = m - p;
    if df > 3 {
        return Ok(((var_log_disp_ests - trigamma(df as f64 / 2.0)).max(0.25), PriorPath::Trigamma));
    }
    let obs: Vec<f64> = above.iter().map(|&i| gene[i].ln() - fit[i].ln()).filter(|&r| r > -10.0 && r < 10.0).collect();
    let od = hist_density(&obs);
    let rows: Vec<Row> = table().into_iter().filter(|r| r.df == df).collect();
    let grid: Vec<f64> = rows.iter().map(|r| r.x).collect();
    let kl: Vec<f64> = rows
        .iter()
        .map(|r| {
            let rd: Vec<f64> = r.counts.iter().map(|c| c / (r.n * 0.5)).collect();
            let small = od.iter().chain(&rd).copied().filter(|&z| z > 0.0).fold(f64::INFINITY, f64::min);
            (0..40).map(|k| od[k] * ((od[k] + small).ln() - (rd[k] + small).ln())).sum()
        })
        .collect();
    let fine = seq_len_out(0.0, 8.0, 1000);
    let fitted = loess_predict(&grid, &kl, 0.2, &fine).map_err(|e| format!("loess for the dispersion prior: {e:?}"))?;
    let mut best = 0;
    for (i, v) in fitted.iter().enumerate() {
        if *v < fitted[best] {
            best = i;
        }
    }
    Ok((fine[best].max(0.25), PriorPath::Simulation))
}
