//! A bounded quasi-Newton minimizer (projected BFGS with an Armijo backtracking line search), for DESeq2's `optim`
//! fallback on GLM rows IRLS could not fit. DESeq2 calls R's `optim(method = "L-BFGS-B")` with a finite-difference
//! gradient; this is not a port of R's `lbfgsb.c`. It minimizes the same objective with an analytic gradient to a
//! tighter tolerance, so its estimates can differ from R's in the digits R's stopping rule leaves loose, and the port
//! lists these rows as a divergence.

/// Minimize `f` (returning the value and the gradient) over the box `lower <= x <= upper`, from `x0`.
/// Returns the minimizer and whether the stopping rule was met (projected gradient or relative change below tolerance)
/// within the iteration limit.
pub fn minimize_box<F: Fn(&[f64]) -> (f64, Vec<f64>)>(f: F, x0: &[f64], lower: f64, upper: f64) -> (Vec<f64>, bool) {
    let n = x0.len();
    let proj = |v: f64| v.max(lower).min(upper);
    let mut x: Vec<f64> = x0.iter().map(|&v| proj(v)).collect();
    let (mut fx, mut g) = f(&x);
    let mut h = identity(n);
    let maxit = 500;
    for _ in 0..maxit {
        // Variables held at a bound by the gradient.
        let active: Vec<bool> = (0..n).map(|i| (x[i] <= lower && g[i] > 0.0) || (x[i] >= upper && g[i] < 0.0)).collect();
        let pg = (0..n).filter(|&i| !active[i]).map(|i| g[i].abs()).fold(0.0, f64::max);
        if pg <= 1e-10 * (1.0 + fx.abs()) {
            return (x, true);
        }
        let mut d: Vec<f64> = (0..n).map(|i| if active[i] { 0.0 } else { -(0..n).filter(|&j| !active[j]).map(|j| h[i][j] * g[j]).sum::<f64>() }).collect();
        if d.iter().zip(&g).map(|(a, b)| a * b).sum::<f64>() >= 0.0 {
            h = identity(n);
            d = (0..n).map(|i| if active[i] { 0.0 } else { -g[i] }).collect();
        }
        let mut t = 1.0;
        let mut accepted = None;
        for _ in 0..60 {
            let xn: Vec<f64> = (0..n).map(|i| proj(x[i] + t * d[i])).collect();
            let (fnew, gnew) = f(&xn);
            let dec: f64 = (0..n).map(|i| g[i] * (xn[i] - x[i])).sum();
            if fnew.is_finite() && fnew <= fx + 1e-4 * dec {
                accepted = Some((xn, fnew, gnew));
                break;
            }
            t /= 2.0;
        }
        let Some((xn, fnew, gnew)) = accepted else {
            return (x, false);
        };
        let s: Vec<f64> = (0..n).map(|i| xn[i] - x[i]).collect();
        let y: Vec<f64> = (0..n).map(|i| gnew[i] - g[i]).collect();
        let sy: f64 = s.iter().zip(&y).map(|(a, b)| a * b).sum();
        let change = (fx - fnew).abs();
        x = xn;
        g = gnew;
        let fold = fx;
        fx = fnew;
        if change <= 1e-15 * (1.0 + fold.abs()) {
            return (x, true);
        }
        if sy > 1e-12 {
            // BFGS update of the inverse Hessian.
            let hy: Vec<f64> = (0..n).map(|i| (0..n).map(|j| h[i][j] * y[j]).sum()).collect();
            let yhy: f64 = y.iter().zip(&hy).map(|(a, b)| a * b).sum();
            for i in 0..n {
                for j in 0..n {
                    h[i][j] += (sy + yhy) * s[i] * s[j] / (sy * sy) - (hy[i] * s[j] + s[i] * hy[j]) / sy;
                }
            }
        }
    }
    (x, false)
}

fn identity(n: usize) -> Vec<Vec<f64>> {
    (0..n).map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect()).collect()
}
