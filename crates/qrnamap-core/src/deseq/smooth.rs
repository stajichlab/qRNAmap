//! R's `lowess` (stats/src/lowess.c, `clowess` and `lowest`, R 4.5.3; after Cleveland 1979 and his Fortran code).
//! R's code is GPL (>= 2), conveyed here under GPL-3.0. DESeq2's independent filtering fits
//! `lowess(numRej ~ theta, f = 1/5)` with R's other defaults (`iter = 3`, `delta = 0.01 * diff(range(x))`).
//!
//! The port keeps R's 1-based indices (arrays carry an unused element 0) so it can be read line by line against the C.

// Loops index like R's C code (1-based), so the port reads line by line against it.
#![allow(clippy::needless_range_loop)]

/// `lowess(x, y, f, iter, delta)`: the points sorted by x (stable, as R's `order`), and the smoothed y at each.
/// `delta = None` uses R's default, 0.01 times the range of x. Empty input gives empty output.
pub fn lowess(x: &[f64], y: &[f64], f: f64, iter: usize, delta: Option<f64>) -> (Vec<f64>, Vec<f64>) {
    assert_eq!(x.len(), y.len(), "lowess: x and y differ in length");
    let n = x.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let mut o: Vec<usize> = (0..n).collect();
    o.sort_by(|&a, &b| x[a].total_cmp(&x[b])); // stable, like order()
    let xs: Vec<f64> = o.iter().map(|&i| x[i]).collect();
    let ys: Vec<f64> = o.iter().map(|&i| y[i]).collect();
    let delta = delta.unwrap_or(0.01 * (xs[n - 1] - xs[0]));
    let fit = clowess(&xs, &ys, f, iter, delta);
    (xs, fit)
}

/// One local fit at `xs` from points `nleft..=nright` (1-based; ties to the right are picked up). Returns `None` when
/// all weights are zero. `w` is workspace of length n + 1; `rw` the robustness weights when `userw`.
#[allow(clippy::too_many_arguments)]
fn lowest(x: &[f64], y: &[f64], n: usize, xs: f64, nleft: usize, nright: usize, w: &mut [f64], userw: bool, rw: &[f64]) -> Option<f64> {
    let range = x[n] - x[1];
    let h = (xs - x[nleft]).max(x[nright] - xs);
    let h9 = 0.999 * h;
    let h1 = 0.001 * h;
    let mut a = 0.0;
    let mut j = nleft;
    while j <= n {
        w[j] = 0.0;
        let r = (x[j] - xs).abs();
        if r <= h9 {
            w[j] = if r <= h1 { 1.0 } else { fcube(1.0 - fcube(r / h)) };
            if userw {
                w[j] *= rw[j];
            }
            a += w[j];
        } else if x[j] > xs {
            break;
        }
        j += 1;
    }
    let nrt = j - 1;
    if a <= 0.0 {
        return None;
    }
    for wj in &mut w[nleft..=nrt] {
        *wj /= a;
    }
    if h > 0.0 {
        let mut a = 0.0;
        for j in nleft..=nrt {
            a += w[j] * x[j];
        }
        let mut b = xs - a;
        let mut c = 0.0;
        for j in nleft..=nrt {
            c += w[j] * (x[j] - a) * (x[j] - a);
        }
        if c.sqrt() > 0.001 * range {
            b /= c;
            for j in nleft..=nrt {
                w[j] *= b * (x[j] - a) + 1.0;
            }
        }
    }
    let mut ys = 0.0;
    for j in nleft..=nrt {
        ys += w[j] * y[j];
    }
    Some(ys)
}

fn fcube(v: f64) -> f64 {
    v * v * v
}

/// `clowess` on x sorted ascending: the smoothed values in the same order.
fn clowess(x0: &[f64], y0: &[f64], f: f64, nsteps: usize, delta: f64) -> Vec<f64> {
    let n = x0.len();
    if n < 2 {
        return y0.to_vec();
    }
    // 1-based copies.
    let x: Vec<f64> = std::iter::once(0.0).chain(x0.iter().copied()).collect();
    let y: Vec<f64> = std::iter::once(0.0).chain(y0.iter().copied()).collect();
    let mut ys = vec![0.0; n + 1];
    let mut rw = vec![0.0; n + 1];
    let mut res = vec![0.0; n + 1];
    let mut w = vec![0.0; n + 1];
    let ns = 2usize.max(n.min((f * n as f64 + 1e-7) as usize));

    let mut iter = 1;
    while iter <= nsteps + 1 {
        let mut nleft = 1;
        let mut nright = ns;
        let mut last = 0usize;
        let mut i = 1usize;
        loop {
            if nright < n {
                let d1 = x[i] - x[nleft];
                let d2 = x[nright + 1] - x[i];
                if d1 > d2 {
                    nleft += 1;
                    nright += 1;
                    continue;
                }
            }
            ys[i] = lowest(&x, &y, n, x[i], nleft, nright, &mut w, iter > 1, &rw).unwrap_or(y[i]);
            if last + 1 < i {
                let denom = x[i] - x[last];
                for j in last + 1..i {
                    let alpha = (x[j] - x[last]) / denom;
                    ys[j] = alpha * ys[i] + (1.0 - alpha) * ys[last];
                }
            }
            last = i;
            let cut = x[last] + delta;
            i = last + 1;
            while i <= n {
                if x[i] > cut {
                    break;
                }
                if x[i] == x[last] {
                    ys[i] = ys[last];
                    last = i;
                }
                i += 1;
            }
            i = (last + 1).max(i - 1);
            if last >= n {
                break;
            }
        }
        for i in 1..=n {
            res[i] = y[i] - ys[i];
        }
        let sc = res[1..].iter().map(|r| r.abs()).sum::<f64>() / n as f64;
        if iter > nsteps {
            break;
        }
        let mut sorted: Vec<f64> = res[1..].iter().map(|r| r.abs()).collect();
        sorted.sort_by(f64::total_cmp);
        let m1 = n / 2;
        let cmad = if n.is_multiple_of(2) { 3.0 * (sorted[m1] + sorted[n - m1 - 1]) } else { 6.0 * sorted[m1] };
        if cmad < 1e-7 * sc {
            break;
        }
        let c9 = 0.999 * cmad;
        let c1 = 0.001 * cmad;
        for i in 1..=n {
            let r = res[i].abs();
            rw[i] = if r <= c1 {
                1.0
            } else if r <= c9 {
                let u = 1.0 - (r / cmad) * (r / cmad);
                u * u
            } else {
                0.0
            };
        }
        iter += 1;
    }
    ys[1..].to_vec()
}
