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
//! Files that follow R's or DESeq2's code say so. R's code is GPL (>= 2) and DESeq2 is LGPL (>= 3); qRNAmap is GPL-3.0.

pub mod filter;
pub mod linalg;
pub mod loess;
pub mod smooth;
pub mod special;
