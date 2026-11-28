//! Input checks with DESeq2's errors (`DESeqDataSet`, `DESeq`, `designAndArgChecker`, `checkFullRank` in DESeq2 1.50.2),
//! and the error type of the port.

use super::linalg::Mat;
use std::fmt;

/// Why the port stops.
#[derive(Debug, Clone, PartialEq)]
pub enum DeseqError {
    /// Input DESeq2 itself rejects; the message is DESeq2's (shortened where it points at its vignette).
    Input(String),
    /// Something DESeq2 does that this version of the port does not; the message names the R engine.
    Unsupported(String),
}

impl fmt::Display for DeseqError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            DeseqError::Input(m) => write!(f, "{m}"),
            DeseqError::Unsupported(m) => {
                write!(f, "{m}; the Rust port of DESeq2 does not do this yet: use the R engine (`qrnamap de`)")
            }
        }
    }
}

impl std::error::Error for DeseqError {}

pub(crate) fn input(msg: &str) -> DeseqError {
    DeseqError::Input(msg.to_string())
}

/// The count matrix (genes × samples): every value finite, non-negative and whole (`DESeqDataSet`), and not every gene
/// constant across samples (`DESeq`).
pub fn check_counts(counts: &Mat) -> Result<(), DeseqError> {
    if counts.rows == 0 || counts.cols == 0 {
        return Err(input("the count matrix is empty"));
    }
    if counts.data.iter().any(|v| v.is_nan()) {
        return Err(input("NA values are not allowed in the count matrix"));
    }
    if counts.data.iter().any(|&v| v < 0.0) {
        return Err(input("some values in assay are negative"));
    }
    if counts.data.iter().any(|v| !v.is_finite() || v.fract() != 0.0) {
        return Err(input("some values in assay are not integers"));
    }
    let constant = (0..counts.rows).all(|i| (1..counts.cols).all(|j| counts[(i, j)] == counts[(i, 0)]));
    if constant {
        return Err(input("all genes have equal values for all samples. will not be able to perform differential analysis"));
    }
    Ok(())
}

/// The model matrix has full column rank (`checkFullRank`) and more rows than columns (`estimateDispersionsGeneEst`).
/// A rank-deficient matrix is reported with the columns that are zero, or else the columns that are linear combinations of
/// the ones before them (R's `qr` rule: a column is dependent when what is left of it after the earlier independent
/// columns is below 1e-7 of its norm).
pub fn check_model_matrix(x: &Mat, columns: &[String]) -> Result<(), DeseqError> {
    let (m, p) = (x.rows, x.cols);
    let zero: Vec<&str> = (0..p).filter(|&k| (0..m).all(|i| x[(i, k)] == 0.0)).map(|k| columns[k].as_str()).collect();
    if !zero.is_empty() {
        return Err(DeseqError::Input(format!(
            "the model matrix is not full rank, so the model cannot be fit as specified. Levels or combinations of levels \
             without any samples have resulted in column(s) of zeros in the model matrix: {}",
            zero.join(", ")
        )));
    }
    let dependent = dependent_columns(x);
    if !dependent.is_empty() {
        let names: Vec<&str> = dependent.iter().map(|&k| columns[k].as_str()).collect();
        return Err(DeseqError::Input(format!(
            "the model matrix is not full rank, so the model cannot be fit as specified. One or more variables or \
             interaction terms in the design formula are linear combinations of the others and must be removed: {}",
            names.join(", ")
        )));
    }
    if m == p {
        return Err(input(
            "the number of samples and the number of model coefficients are equal, i.e., there are no replicates to \
             estimate the dispersion. use an alternate design formula",
        ));
    }
    Ok(())
}

/// Columns that are (numerically) linear combinations of earlier independent columns, by modified Gram–Schmidt with
/// reorthogonalization.
fn dependent_columns(x: &Mat) -> Vec<usize> {
    let (m, p) = (x.rows, x.cols);
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let mut dependent = Vec::new();
    for k in 0..p {
        let col: Vec<f64> = (0..m).map(|i| x[(i, k)]).collect();
        let norm0 = col.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mut v = col;
        for _ in 0..2 {
            for q in &basis {
                let d: f64 = q.iter().zip(&v).map(|(a, b)| a * b).sum();
                for (vi, qi) in v.iter_mut().zip(q) {
                    *vi -= d * qi;
                }
            }
        }
        let norm = v.iter().map(|a| a * a).sum::<f64>().sqrt();
        if norm < 1e-7 * norm0 {
            dependent.push(k);
        } else {
            basis.push(v.iter().map(|a| a / norm).collect());
        }
    }
    dependent
}
