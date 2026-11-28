//! The linear systems behind RamPy's Whittaker-type baselines
//! (`rampy/baseline.py`, `rampy/filters.py`, RamPy 0.6, GPL-2.0).
//!
//! RamPy builds the second-difference penalty as a dense `np.diff(np.eye(L), 2)`
//! (O(L^2) memory and time) and solves with SuperLU. The matrices are
//! pentadiagonal, so here they are assembled as five bands and solved by
//! banded Gaussian elimination in O(L).

/// Bands of a pentadiagonal matrix: `b[k][i]` is `A[i][i + k - 2]`.
pub struct Penta { pub b: [Vec<f64>; 5] }

impl Penta {
    pub fn zeros(n: usize) -> Self { Penta { b: std::array::from_fn(|_| vec![0.0; n]) } }
    fn add(&mut self, i: usize, j: usize, v: f64) { self.b[j + 2 - i][i] += v; }
}

/// `D D^T` for `D = np.diff(np.eye(n), 2)` (columns `[1, -2, 1]`), and
/// for the first difference with columns `[-1, 1]` when `order == 1`.
pub fn diff_gram(n: usize, order: usize) -> Penta {
    let mut m = Penta::zeros(n);
    let col: &[f64] = if order == 1 { &[-1.0, 1.0] } else { &[1.0, -2.0, 1.0] };
    let k = col.len();
    if n >= k {
        for c in 0..=n - k {
            for (a, &x) in col.iter().enumerate() {
                for (b, &y) in col.iter().enumerate() { m.add(c + a, c + b, x * y); }
            }
        }
    }
    m
}

/// Solve `A x = rhs` by Gaussian elimination without pivoting. `None` if a
/// pivot is not safely non-zero (RamPy's SuperLU path then handles it).
pub fn solve(a: &Penta, rhs: &[f64]) -> Option<Vec<f64>> {
    let n = rhs.len();
    let mut b = a.b.clone();
    let mut x = rhs.to_vec();
    let scale = (0..n).map(|i| (0..5).map(|k| b[k][i].abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
    if !(scale > 0.0) || !scale.is_finite() { return None; }
    for i in 0..n {
        let p = b[2][i];
        if !(p.abs() > 1e-13 * scale) { return None; }
        for r in 1..=2usize {
            if i + r >= n { break; }
            // A[i+r][i] lives in band 2 - r of row i + r
            let f = b[2 - r][i + r] / p;
            if f == 0.0 { continue; }
            // row i has entries in columns i..=i+2 (bands 2, 3, 4)
            for c in 0..=2usize {
                if i + c >= n { break; }
                let band_row_i = 2 + c;
                let band_row_r = 2 + c - r; // column i + c in row i + r
                b[band_row_r][i + r] -= f * b[band_row_i][i];
            }
            x[i + r] -= f * x[i];
        }
    }
    for i in (0..n).rev() {
        let mut s = x[i];
        if i + 1 < n { s -= b[3][i] * x[i + 1]; }
        if i + 2 < n { s -= b[4][i] * x[i + 2]; }
        x[i] = s / b[2][i];
    }
    if x.iter().all(|v| v.is_finite()) { Some(x) } else { None }
}

/// `(diag(w) + lam * D D^T) z = w * y` (ALS, arPLS, Whittaker).
pub fn whittaker(w: &[f64], y: &[f64], lam: f64, h: &Penta) -> Option<Vec<f64>> {
    let n = y.len();
    let mut a = Penta::zeros(n);
    for k in 0..5 { for i in 0..n { a.b[k][i] = lam * h.b[k][i]; } }
    for i in 0..n { a.b[2][i] += w[i]; }
    let rhs: Vec<f64> = (0..n).map(|i| w[i] * y[i]).collect();
    solve(&a, &rhs)
}

/// drPLS: `(W + D1 + lam * (I - eta W) D) z = W y`.
pub fn drpls(w: &[f64], y: &[f64], lam: f64, eta: f64, d1: &Penta, d2: &Penta) -> Option<Vec<f64>> {
    let n = y.len();
    let mut a = Penta::zeros(n);
    for i in 0..n {
        let g = lam * (1.0 - eta * w[i]);
        for k in 0..5 { a.b[k][i] = d1.b[k][i] + g * d2.b[k][i]; }
        a.b[2][i] += w[i];
    }
    let rhs: Vec<f64> = (0..n).map(|i| w[i] * y[i]).collect();
    solve(&a, &rhs)
}
