//! R's `loess` for one predictor: `predict(loess(y ~ x, span = span), newx)` with R's defaults (degree 2, family
//! "gaussian" so no robustness iterations, surface "interpolate", cell 0.2). DESeq2 calls it in
//! `estimateDispersionsPriorVar` to smooth the KL-divergence curve and take its argmin.
//!
//! This file follows R 4.5.3's `loess` (`src/library/stats/R/loess.R`, `src/loessc.c`) and the dloess Fortran it calls
//! (`src/loessf.f`: dloess by Cleveland, Grosse and Shyu, netlib, as altered by the R Core Team), restricted to one
//! predictor and degree 2. R's code is GPL (>= 2); this translation is conveyed under GPL-3.0.
//!
//! The steps, with the Fortran routine each one follows:
//! 1. the bounding box of x, widened by 0.5% of the range at each end (`ehg126`);
//! 2. the k-d tree: a cell with more than `fc = floor(n * span * cell)` points is split at the median point, ties
//!    moving the split to the nearest value change (`ehg124`, `ehg129`, `ehg106`); each split adds one vertex
//!    (`ehg125`), vertices numbered in creation order;
//! 3. at every vertex a local quadratic fit over the `floor(n * span + 1e-5)` nearest points with tricube weights,
//!    solved through a QR decomposition and a pseudo-inverse of R (`ehg127`, `ehg139`); the vertex keeps the fitted
//!    value and the slope;
//! 4. prediction: find the leaf cell holding `z` and blend the two vertex values and slopes with cubic Hermite
//!    polynomials (`ehg128`). Points outside the range of x give NaN (R gives NA, `predLoess`).

use std::fmt;

/// A loess input problem.
#[derive(Debug, Clone, PartialEq)]
pub enum LoessError {
    /// Fewer points than the local fit needs, or x and y of different lengths, or a non-finite value.
    BadInput(String),
}

impl fmt::Display for LoessError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            LoessError::BadInput(m) => write!(f, "loess: {m}"),
        }
    }
}

impl std::error::Error for LoessError {}

/// R's `loess.control()$cell`.
const CELL: f64 = 0.2;
/// Number of local-fit coefficients for degree 2 in one dimension (intercept, linear, quadratic).
const NCOEF: usize = 3;

/// One cell of the k-d tree (R's `a`, `xi`, `lo`, `hi` and `c` arrays for that cell).
#[derive(Debug, Clone, PartialEq)]
pub struct KdCell {
    /// The split value (R's `xi`); 0 for a leaf, as R leaves it.
    pub xi: f64,
    /// The child cells (lower, upper) when the cell is split, `None` for a leaf (R's `a = 0`).
    pub children: Option<(usize, usize)>,
    /// The vertices at the lower and upper end of the cell (indices into [`LoessKd::vert`]).
    pub vertices: (usize, usize),
}

/// A fitted loess surface: R's `fit$kd` for one predictor.
#[derive(Debug, Clone, PartialEq)]
pub struct LoessKd {
    /// Smallest and largest x (the range outside which predictions are NA).
    pub range: (f64, f64),
    /// Vertex positions, in creation order: the two ends of the bounding box, then one per split.
    pub vert: Vec<f64>,
    /// Fitted value at each vertex.
    pub vval: Vec<f64>,
    /// Fitted slope at each vertex.
    pub vslope: Vec<f64>,
    /// The cells, in creation order (cell 0 is the whole box).
    pub cells: Vec<KdCell>,
}

/// `predict(loess(y ~ x, span = span), newx)` with R's defaults (degree 2, family gaussian, surface "interpolate",
/// cell 0.2). `newx` outside the range of `x` gives NaN (R gives NA).
pub fn loess_predict(x: &[f64], y: &[f64], span: f64, newx: &[f64]) -> Result<Vec<f64>, LoessError> {
    Ok(loess_fit(x, y, span)?.predict(newx))
}

/// `loess(y ~ x, span = span)` with R's defaults: builds the k-d tree and fits the value and slope at its vertices.
pub fn loess_fit(x: &[f64], y: &[f64], span: f64) -> Result<LoessKd, LoessError> {
    let n = x.len();
    if y.len() != n {
        return Err(LoessError::BadInput(format!("x has {n} values and y {}", y.len())));
    }
    if !(span.is_finite() && span > 0.0) {
        return Err(LoessError::BadInput(format!("span must be positive and finite, not {span}")));
    }
    if let Some(i) = x.iter().zip(y).position(|(a, b)| !a.is_finite() || !b.is_finite()) {
        return Err(LoessError::BadInput(format!("x or y is not finite at position {}", i + 1)));
    }
    // loess_workspace: nf = min(n, floor(n * span + 1e-5)); nvmax = max(200, n); ncmax = nvmax.
    let nf = n.min((n as f64 * span + 1e-5).floor() as usize);
    if nf < NCOEF + 1 {
        return Err(LoessError::BadInput(format!(
            "span too small: {nf} points in each neighbourhood, the local quadratic needs at least {}",
            NCOEF + 1
        )));
    }
    let nvmax = n.max(200);
    // lowesb passes fc = ifloor(n * wv(2)) with wv(2) = span * cell (simpleLoess passes span*cell as `cell`).
    let fc = (n as f64 * (span * CELL)).floor() as usize;

    let mut kd = build_kd(x, fc, nvmax);
    let mut vval = Vec::with_capacity(kd.vert.len());
    let mut vslope = Vec::with_capacity(kd.vert.len());
    let mut dist = vec![0.0; n];
    for &q in &kd.vert {
        let (v, s) = local_fit(q, x, y, nf, span, &mut dist)?;
        vval.push(v);
        vslope.push(s);
    }
    kd.vval = vval;
    kd.vslope = vslope;
    Ok(kd)
}

impl LoessKd {
    /// Evaluates the surface at each `newx` (R's `predLoess` for surface "interpolate", then `ehg128`); NaN outside the
    /// range of the fitted x or for a NaN input.
    pub fn predict(&self, newx: &[f64]) -> Vec<f64> {
        newx.iter().map(|&z| if z >= self.range.0 && z <= self.range.1 { self.eval(z) } else { f64::NAN }).collect()
    }

    /// `ehg128` for one dimension: descend to the leaf holding `z` (ties go to the lower cell), then cubic Hermite
    /// interpolation between the leaf's two vertices from their values and slopes.
    fn eval(&self, z: f64) -> f64 {
        let mut j = 0;
        while let Some((lo, hi)) = self.cells[j].children {
            j = if z <= self.cells[j].xi { lo } else { hi };
        }
        let (ll, ur) = self.cells[j].vertices;
        let width = self.vert[ur] - self.vert[ll];
        let h = (z - self.vert[ll]) / width;
        let phi0 = (1.0 - h) * (1.0 - h) * (1.0 + 2.0 * h);
        let phi1 = h * h * (3.0 - 2.0 * h);
        let psi0 = h * (1.0 - h) * (1.0 - h);
        let psi1 = h * h * (h - 1.0);
        phi0 * self.vval[ll] + phi1 * self.vval[ur] + (psi0 * self.vslope[ll] + psi1 * self.vslope[ur]) * width
    }
}

/// `ehg126` then `ehg124` for one dimension: the bounding box and the k-d tree (vertex values left empty).
///
/// R partially sorts a permutation of the points within each cell (`ehg106`); the split only ever reads order
/// statistics of the cell's points, so working on the sorted x gives the same splits.
fn build_kd(x: &[f64], fc: usize, nvmax: usize) -> LoessKd {
    let n = x.len();
    let mut xs = x.to_vec();
    xs.sort_by(f64::total_cmp);
    let (alpha, beta) = (xs[0], xs[n - 1]);
    // ehg126: expand the box a little.
    let mu = 0.005 * (beta - alpha).max(1e-10 * alpha.abs().max(beta.abs()) + 1e-30);
    let mut vert = vec![alpha - mu, beta + mu];
    let ncmax = nvmax;
    // fd = wv(3) * diameter of the box, and lowesd sets wv(3) = 0.
    let fd = 0.0 * (vert[1] - vert[0]).abs();

    // Cell p covers the sorted points range[p].0 ..= range[p].1 (R keeps these in lo/hi until the cell is split).
    let mut cells = vec![KdCell { xi: 0.0, children: None, vertices: (0, 1) }];
    let mut range = vec![(0usize, n - 1)];
    let mut p = 0;
    while p < cells.len() {
        let (l, u) = range[p];
        let (vlo, vhi) = cells[p].vertices;
        let diam = ((vert[vhi] - vert[vlo]) * (vert[vhi] - vert[vlo])).sqrt();
        let mut leaf = u - l < fc || diam <= fd;
        if !leaf {
            // ncmax < nc + 2, or nvmax < nv + vc/2 (vc = 2).
            leaf = ncmax < cells.len() + 2 || (nvmax as f64) < vert.len() as f64 + 1.0;
        }
        let mut m = (l + u) / 2;
        if !leaf {
            // All ties go with the hi son: move the split to the nearest change of value, looking at
            // m, m+1, m-1, m+2, m-2, ... and stopping (keeping m) at the first offset that leaves the cell.
            let mut offset: isize = 0;
            loop {
                let mo = m as isize + offset;
                if mo >= u as isize || mo < l as isize {
                    break;
                }
                let mo = mo as usize;
                if xs[mo] == xs[mo + 1] {
                    offset = -offset;
                    if offset >= 0 {
                        offset += 1;
                    }
                } else {
                    m = mo;
                    break;
                }
            }
            leaf = vert[vlo] == xs[m] || vert[vhi] == xs[m];
        }
        if !leaf {
            let t = xs[m];
            // ehg125: the new vertex, unless one at the same place exists already.
            let mid = match vert.iter().position(|&v| v == t) {
                Some(i) => i,
                None => {
                    vert.push(t);
                    vert.len() - 1
                }
            };
            let lo = cells.len();
            cells.push(KdCell { xi: 0.0, children: None, vertices: (vlo, mid) });
            range.push((l, m));
            cells.push(KdCell { xi: 0.0, children: None, vertices: (mid, vhi) });
            range.push((m + 1, u));
            cells[p].xi = t;
            cells[p].children = Some((lo, lo + 1));
        }
        p += 1;
    }
    LoessKd { range: (alpha, beta), vert, vval: Vec::new(), vslope: Vec::new(), cells }
}

/// `ehg127` for one dimension, degree 2, unit prior weights: the local weighted quadratic fit at `q`, returning the
/// fitted value and slope there.
///
/// Neighbourhood: the `nf` nearest points; `rho` is the `nf`-th smallest squared distance times `max(1, span)`, and
/// point i gets the root of its tricube weight `sqrt((1 - (|x_i - q| / sqrt(rho))^3)^3)` (0 for points at distance
/// `sqrt(rho)` or more, so which tied points R picks does not matter). The columns `w`, `w (x - q)`, `w (x - q)^2` are
/// scaled to unit length, decomposed by Householder QR (LINPACK `dqrdc`, no pivoting), and `R` is solved by its
/// singular value decomposition, dropping singular values at or below `100 * eps * sigma_max` (the pseudo-inverse).
fn local_fit(q: f64, x: &[f64], y: &[f64], nf: usize, span: f64, dist: &mut [f64]) -> Result<(f64, f64), LoessError> {
    for (d, &xi) in dist.iter_mut().zip(x) {
        *d = (xi - q) * (xi - q);
    }
    let mut sorted = dist.to_vec();
    let (_, &mut kth, _) = sorted.select_nth_unstable_by(nf - 1, f64::total_cmp);
    let rho = kth * span.max(1.0);
    if rho <= 0.0 {
        return Err(LoessError::BadInput(format!(
            "the {nf} nearest points to x = {q} all sit at the same x (zero neighbourhood width)"
        )));
    }
    // Design matrix (column-major, nf rows: the points inside the neighbourhood, then zero-weight rows).
    let mut b = vec![0.0; nf * NCOEF];
    let mut eta = vec![0.0; nf];
    let mut row = 0;
    for i in 0..x.len() {
        if dist[i] < rho && row < nf {
            let r = (dist[i] / rho).sqrt();
            let w = ((1.0 - r * r * r) * (1.0 - r * r * r) * (1.0 - r * r * r)).sqrt();
            let t = x[i] - q;
            b[row] = w;
            b[nf + row] = w * t;
            b[2 * nf + row] = w * (t * t);
            eta[row] = w * y[i];
            row += 1;
        }
    }
    if row == 0 {
        return Err(LoessError::BadInput(format!("no points with positive weight near x = {q}")));
    }
    // Equilibrate columns.
    let mut colnor = [1.0; NCOEF];
    for (j, cn) in colnor.iter_mut().enumerate() {
        let col = &mut b[j * nf..(j + 1) * nf];
        let scal = col.iter().map(|v| v * v).sum::<f64>().sqrt();
        if scal > 0.0 {
            col.iter_mut().for_each(|v| *v /= scal);
            *cn = scal;
        }
    }
    let qraux = dqrdc(&mut b, nf, NCOEF);
    qty(&b, nf, NCOEF, &qraux, &mut eta);
    let mut r = [[0.0; NCOEF]; NCOEF];
    for (i, ri) in r.iter_mut().enumerate() {
        for (j, rij) in ri.iter_mut().enumerate().skip(i) {
            *rij = b[j * nf + i];
        }
    }
    let coef = pinv_solve(&r, &eta[..NCOEF]);
    Ok((coef[0] / colnor[0], coef[1] / colnor[1]))
}

/// LINPACK `dqrdc` without pivoting (job = 0): Householder QR of the column-major `n x p` matrix `a` in place,
/// returning `qraux`. On return the upper triangle of `a` holds R.
fn dqrdc(a: &mut [f64], n: usize, p: usize) -> Vec<f64> {
    let mut qraux = vec![0.0; p];
    for l in 0..p.min(n) {
        if l == n - 1 {
            break;
        }
        let nrm = a[l * n + l..(l + 1) * n].iter().map(|v| v * v).sum::<f64>().sqrt();
        if nrm == 0.0 {
            continue;
        }
        let nrmxl = if a[l * n + l] != 0.0 { nrm.copysign(a[l * n + l]) } else { nrm };
        for v in &mut a[l * n + l..(l + 1) * n] {
            *v /= nrmxl;
        }
        a[l * n + l] += 1.0;
        for j in l + 1..p {
            let dot: f64 = (l..n).map(|i| a[l * n + i] * a[j * n + i]).sum();
            let t = -dot / a[l * n + l];
            for i in l..n {
                a[j * n + i] += t * a[l * n + i];
            }
        }
        qraux[l] = a[l * n + l];
        a[l * n + l] = -nrmxl;
    }
    qraux
}

/// LINPACK `dqrsl` with job 1000: replaces `y` by `Q^T y` from the output of [`dqrdc`].
fn qty(a: &[f64], n: usize, p: usize, qraux: &[f64], y: &mut [f64]) {
    for j in 0..p.min(n - 1) {
        if qraux[j] == 0.0 {
            continue;
        }
        let ajj = qraux[j];
        let dot = ajj * y[j] + (j + 1..n).map(|i| a[j * n + i] * y[i]).sum::<f64>();
        let t = -dot / ajj;
        y[j] += t * ajj;
        for i in j + 1..n {
            y[i] += t * a[j * n + i];
        }
    }
}

/// Solves `r c = b` through the singular value decomposition of the small square matrix `r`, setting to zero the
/// components whose singular value is at or below `sigma_max * 100 * eps` (`ehg127`'s pseudo-inverse; R uses LINPACK
/// `dsvdc`, here a one-sided Jacobi SVD, which gives the same decomposition up to rounding).
fn pinv_solve(r: &[[f64; NCOEF]; NCOEF], b: &[f64]) -> [f64; NCOEF] {
    // Columns of `w` start as the columns of r; rotate them until orthogonal: r V = W = U Sigma.
    let mut w = [[0.0; NCOEF]; NCOEF]; // w[j] = column j
    for (j, wj) in w.iter_mut().enumerate() {
        for (i, wji) in wj.iter_mut().enumerate() {
            *wji = r[i][j];
        }
    }
    let mut v = [[0.0; NCOEF]; NCOEF]; // v[j] = column j
    for (j, vj) in v.iter_mut().enumerate() {
        vj[j] = 1.0;
    }
    let dot = |a: &[f64; NCOEF], b: &[f64; NCOEF]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    for _sweep in 0..60 {
        let mut rotated = false;
        for p in 0..NCOEF {
            for q in p + 1..NCOEF {
                let alpha = dot(&w[p], &w[p]);
                let beta = dot(&w[q], &w[q]);
                let gamma = dot(&w[p], &w[q]);
                if gamma == 0.0 || gamma.abs() <= f64::EPSILON * (alpha * beta).sqrt() {
                    continue;
                }
                rotated = true;
                let zeta = (beta - alpha) / (2.0 * gamma);
                let t = zeta.signum() / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = c * t;
                for k in 0..NCOEF {
                    let (wp, wq) = (w[p][k], w[q][k]);
                    w[p][k] = c * wp - s * wq;
                    w[q][k] = s * wp + c * wq;
                    let (vp, vq) = (v[p][k], v[q][k]);
                    v[p][k] = c * vp - s * vq;
                    v[q][k] = s * vp + c * vq;
                }
            }
        }
        if !rotated {
            break;
        }
    }
    let sigma: [f64; NCOEF] = std::array::from_fn(|j| dot(&w[j], &w[j]).sqrt());
    let smax = sigma.iter().fold(0.0f64, |m, &s| m.max(s));
    let tol = smax * (100.0 * f64::EPSILON);
    let bb: [f64; NCOEF] = std::array::from_fn(|i| b[i]);
    let mut c = [0.0; NCOEF];
    for j in 0..NCOEF {
        if tol < sigma[j] {
            // (u_j . b) / sigma_j with u_j = w_j / sigma_j.
            let g = dot(&w[j], &bb) / sigma[j] / sigma[j];
            for (ck, vk) in c.iter_mut().zip(&v[j]) {
                *ck += vk * g;
            }
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reproduces_a_quadratic() {
        let x: Vec<f64> = (0..50).map(|i| i as f64 / 7.0).collect();
        let y: Vec<f64> = x.iter().map(|v| 1.0 - 2.0 * v + 0.5 * v * v).collect();
        let newx = [0.0, 1.3, 3.33, 7.0];
        let fit = loess_predict(&x, &y, 0.3, &newx).unwrap();
        for (z, f) in newx.iter().zip(fit) {
            let want = 1.0 - 2.0 * z + 0.5 * z * z;
            assert!((f - want).abs() < 1e-10, "{z}: {f} vs {want}");
        }
    }

    #[test]
    fn outside_the_range_is_nan_and_bad_input_errors() {
        let x: Vec<f64> = (0..20).map(f64::from).collect();
        let fit = loess_predict(&x, &x, 0.5, &[-0.1, 19.5, f64::NAN, 0.0]).unwrap();
        assert!(fit[0].is_nan() && fit[1].is_nan() && fit[2].is_nan());
        assert!((fit[3]).abs() < 1e-12);
        assert!(loess_predict(&x, &x[..5], 0.5, &[1.0]).is_err());
        assert!(loess_predict(&x, &x, 0.1, &[1.0]).is_err());
        let mut bad = x.clone();
        bad[3] = f64::INFINITY;
        assert!(loess_predict(&bad, &x, 0.5, &[1.0]).is_err());
    }
}
