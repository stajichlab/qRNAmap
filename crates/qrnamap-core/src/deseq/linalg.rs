//! Dense linear algebra for the DESeq2 port: tall-and-thin least squares by Householder QR (DESeq2's C++ `fitBeta`
//! solves the IRLS step by QR of [√W·X; √λ]; R's initial β is least squares by QR), and Cholesky factorization and
//! inverse of small symmetric positive-definite matrices (the p × p covariance). Row-major, `f64`.

// Loops index like the textbook algorithms, which is clearer here than iterator chains.
#![allow(clippy::needless_range_loop)]

/// A dense row-major matrix.
#[derive(Debug, Clone, PartialEq)]
pub struct Mat {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}

impl Mat {
    pub fn zeros(rows: usize, cols: usize) -> Mat {
        Mat { rows, cols, data: vec![0.0; rows * cols] }
    }

    /// From rows of equal length.
    pub fn from_rows(rows: &[Vec<f64>]) -> Mat {
        let r = rows.len();
        let c = rows.first().map_or(0, Vec::len);
        assert!(rows.iter().all(|row| row.len() == c), "Mat::from_rows: ragged rows");
        Mat { rows: r, cols: c, data: rows.concat() }
    }

    pub fn identity(n: usize) -> Mat {
        let mut m = Mat::zeros(n, n);
        for i in 0..n {
            m[(i, i)] = 1.0;
        }
        m
    }

    pub fn transpose(&self) -> Mat {
        let mut t = Mat::zeros(self.cols, self.rows);
        for i in 0..self.rows {
            for j in 0..self.cols {
                t[(j, i)] = self[(i, j)];
            }
        }
        t
    }

    pub fn matmul(&self, other: &Mat) -> Mat {
        assert_eq!(self.cols, other.rows, "Mat::matmul: shapes");
        let mut m = Mat::zeros(self.rows, other.cols);
        for i in 0..self.rows {
            for k in 0..self.cols {
                let a = self[(i, k)];
                if a == 0.0 {
                    continue;
                }
                for j in 0..other.cols {
                    m[(i, j)] += a * other[(k, j)];
                }
            }
        }
        m
    }

    pub fn matvec(&self, v: &[f64]) -> Vec<f64> {
        assert_eq!(self.cols, v.len(), "Mat::matvec: shapes");
        (0..self.rows).map(|i| (0..self.cols).map(|j| self[(i, j)] * v[j]).sum()).collect()
    }
}

impl std::ops::Index<(usize, usize)> for Mat {
    type Output = f64;
    fn index(&self, (i, j): (usize, usize)) -> &f64 {
        &self.data[i * self.cols + j]
    }
}

impl std::ops::IndexMut<(usize, usize)> for Mat {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut f64 {
        &mut self.data[i * self.cols + j]
    }
}

/// Householder QR of an n × p matrix (n >= p), without pivoting: R (upper triangular, p × p) and the reflectors.
#[derive(Debug, Clone)]
pub struct Qr {
    /// The factored matrix: R on and above the diagonal, the reflector vectors below it.
    qr: Mat,
    /// Leading elements of the reflectors.
    tau: Vec<f64>,
    /// Diagonal of R.
    rdiag: Vec<f64>,
}

impl Qr {
    /// Factor `a` (n × p, n >= p).
    pub fn new(a: &Mat) -> Qr {
        let (n, p) = (a.rows, a.cols);
        assert!(n >= p, "Qr::new: more columns than rows");
        let mut qr = a.clone();
        let mut tau = vec![0.0; p];
        let mut rdiag = vec![0.0; p];
        for k in 0..p {
            // Norm of column k below the diagonal, scaled to avoid overflow.
            let scale = (k..n).map(|i| qr[(i, k)].abs()).fold(0.0, f64::max);
            if scale == 0.0 {
                rdiag[k] = 0.0;
                continue;
            }
            let mut norm = (k..n).map(|i| (qr[(i, k)] / scale).powi(2)).sum::<f64>().sqrt() * scale;
            if qr[(k, k)] > 0.0 {
                norm = -norm;
            }
            // v = x - norm e1, stored in place; tau = 1 / (norm (norm - x_k)) form via v_k.
            for i in k..n {
                qr[(i, k)] /= -norm;
            }
            qr[(k, k)] += 1.0;
            tau[k] = qr[(k, k)];
            for j in k + 1..p {
                let s: f64 = (k..n).map(|i| qr[(i, k)] * qr[(i, j)]).sum::<f64>() / qr[(k, k)];
                for i in k..n {
                    let v = qr[(i, k)];
                    qr[(i, j)] -= s * v;
                }
            }
            rdiag[k] = norm;
        }
        Qr { qr, tau, rdiag }
    }

    /// The numerical rank: the number of |R_kk| above `tol` times the largest |R_kk|.
    pub fn rank(&self, tol: f64) -> usize {
        let max = self.rdiag.iter().fold(0.0f64, |m, d| m.max(d.abs()));
        self.rdiag.iter().filter(|d| d.abs() > tol * max).count()
    }

    /// Diagonal of R (signs as computed).
    pub fn r_diag(&self) -> &[f64] {
        &self.rdiag
    }

    /// Qᵀb (length n).
    pub fn qt_mul(&self, b: &[f64]) -> Vec<f64> {
        let (n, p) = (self.qr.rows, self.qr.cols);
        assert_eq!(b.len(), n, "Qr::qt_mul: length");
        let mut y = b.to_vec();
        for k in 0..p {
            if self.rdiag[k] == 0.0 {
                continue;
            }
            let s: f64 = (k..n).map(|i| self.qr[(i, k)] * y[i]).sum::<f64>() / self.tau[k];
            for (i, yi) in y.iter_mut().enumerate().skip(k) {
                *yi -= s * self.qr[(i, k)];
            }
        }
        y
    }

    /// The least-squares solution of a x ≈ b (back substitution in R x = (Qᵀb)[..p]). NaN where R is singular.
    pub fn solve(&self, b: &[f64]) -> Vec<f64> {
        let p = self.qr.cols;
        let y = self.qt_mul(b);
        let mut x = vec![0.0; p];
        for k in (0..p).rev() {
            let mut s = y[k];
            for j in k + 1..p {
                s -= self.r(k, j) * x[j];
            }
            x[k] = s / self.rdiag[k];
        }
        x
    }

    /// Element (i, j) of R (i <= j).
    pub fn r(&self, i: usize, j: usize) -> f64 {
        if i == j {
            self.rdiag[i]
        } else if i < j {
            self.qr[(i, j)]
        } else {
            0.0
        }
    }
}

/// Cholesky factor L (lower triangular, a = L Lᵀ) of a symmetric positive-definite matrix; `None` if not positive
/// definite.
pub fn cholesky(a: &Mat) -> Option<Mat> {
    let n = a.rows;
    assert_eq!(n, a.cols, "cholesky: not square");
    let mut l = Mat::zeros(n, n);
    for j in 0..n {
        let mut d = a[(j, j)];
        for k in 0..j {
            d -= l[(j, k)] * l[(j, k)];
        }
        if d.is_nan() || d <= 0.0 {
            return None;
        }
        let ljj = d.sqrt();
        l[(j, j)] = ljj;
        for i in j + 1..n {
            let mut s = a[(i, j)];
            for k in 0..j {
                s -= l[(i, k)] * l[(j, k)];
            }
            l[(i, j)] = s / ljj;
        }
    }
    Some(l)
}

/// Inverse of a symmetric positive-definite matrix through its Cholesky factor; `None` if not positive definite.
pub fn inverse_spd(a: &Mat) -> Option<Mat> {
    let n = a.rows;
    let l = cholesky(a)?;
    let mut inv = Mat::zeros(n, n);
    for c in 0..n {
        // Solve L y = e_c, then Lᵀ x = y.
        let mut y = vec![0.0; n];
        for i in 0..n {
            let mut s = if i == c { 1.0 } else { 0.0 };
            for k in 0..i {
                s -= l[(i, k)] * y[k];
            }
            y[i] = s / l[(i, i)];
        }
        for i in (0..n).rev() {
            let mut s = y[i];
            for k in i + 1..n {
                s -= l[(k, i)] * inv[(k, c)];
            }
            inv[(i, c)] = s / l[(i, i)];
        }
    }
    // Symmetrize the rounding.
    for i in 0..n {
        for j in 0..i {
            let v = 0.5 * (inv[(i, j)] + inv[(j, i)]);
            inv[(i, j)] = v;
            inv[(j, i)] = v;
        }
    }
    Some(inv)
}
