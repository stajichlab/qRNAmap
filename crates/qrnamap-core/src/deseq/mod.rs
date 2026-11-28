//! DESeq2 1.50.2 in Rust (design: docs/superpowers/specs/2026-11-27-deseq2-rust-design.md). No I/O, `f64`.
//!
//! Phase 2, the numeric building blocks, each checked against R on fixed inputs
//! (`tests/data/deseq_numeric/`, made by `validation/de/deseq2_numeric_reference.R`):
//! - [`special`]: lgamma, digamma, trigamma, the upper normal tail, `qf`, `dnbinom_mu` (log);
//! - [`linalg`]: dense Householder QR, least squares, Cholesky and the inverse of small symmetric matrices;
//! - [`smooth`]: R's `lowess`;
//! - [`loess`]: R's `loess` for one predictor (degree 2, gaussian, surface "interpolate");
//! - [`filter`]: `quantile()` type 7 and `p.adjust(method = "BH")` with NA.
//!
//! Phase 3, each stage checked against DESeq2's own values on the phase 1 fixtures (`tests/data/deseq/`):
//! - [`checks`]: DESeq2's input errors, and [`DeseqError`];
//! - [`size_factors`]: median-of-ratios size factors, baseMean and baseVar;
//! - [`model_matrix`]: the model matrix of a design formula, with R's columns and DESeq2's coefficient names;
//! - [`glm`]: the negative binomial GLM by IRLS (`fitBeta`), with its rules for abandoning a row;
//! - [`dispersion`]: gene-wise dispersions (`fitDisp`, `fitDispGrid`).
//!
//! Files that follow R's or DESeq2's code say so. R's code is GPL (>= 2) and DESeq2 is LGPL (>= 3); qRNAmap is GPL-3.0.

pub mod checks;
pub mod dispersion;
pub mod filter;
pub mod glm;
pub mod linalg;
pub mod loess;
pub mod model_matrix;
pub mod size_factors;
pub mod smooth;
pub mod special;

pub use checks::DeseqError;
