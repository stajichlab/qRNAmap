//! R's `loess` for one predictor (to be ported: see the phase 2 brief).

/// A loess input problem.
#[derive(Debug, Clone, PartialEq)]
pub enum LoessError {
    /// Fewer points than the local fit needs, or x and y of different lengths, or a non-finite value.
    BadInput(String),
}

/// `predict(loess(y ~ x, span = span), newx)` with R's defaults (degree 2, family gaussian, surface "interpolate",
/// cell 0.2). `newx` outside the range of `x` gives NaN (R gives NA).
pub fn loess_predict(x: &[f64], y: &[f64], span: f64, newx: &[f64]) -> Result<Vec<f64>, LoessError> {
    let _ = (x, y, span, newx);
    Err(LoessError::BadInput("not implemented".into()))
}
