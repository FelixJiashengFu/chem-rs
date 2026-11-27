//! Whittaker smoothing and the iteratively reweighted baselines of chemotools
//! (AsLS, AirPLS, ArPLS) with a pentadiagonal Cholesky solver.
//!
//! The linear system is `(lam * DtD + diag(w)) z = w * x`, where `DtD` comes
//! in LAPACK upper band storage (3 rows: 2nd superdiagonal, superdiagonal,
//! diagonal), exactly the array chemotools builds. The factorisation follows
//! LAPACK `dpbtf2` (upper, kd = 2) step by step; the reductions use NumPy's
//! pairwise summation so the stopping tests see the same sums.

/// NumPy's pairwise summation (contiguous float64), as used by `ndarray.sum`.
pub fn np_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut r = 0.0;
        for &v in a { r += v; }
        r
    } else if n <= 128 {
        let mut r = [0.0f64; 8];
        r.copy_from_slice(&a[..8]);
        let mut i = 8;
        while i < n - (n % 8) {
            for j in 0..8 { r[j] += a[i + j]; }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n { res += a[i]; i += 1; }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        np_sum(&a[..n2]) + np_sum(&a[n2..])
    }
}

/// Banded `DtD` (rows: sup2 at [0][2..], sup1 at [1][1..], main at [2][..]).
pub struct Band<'a> { pub sup2: &'a [f64], pub sup1: &'a [f64], pub main: &'a [f64] }

pub struct Solver { n: usize, lam: f64, s2: Vec<f64>, s1: Vec<f64>, m: Vec<f64> }

impl Solver {
    pub fn new(band: &Band, lam: f64) -> Solver {
        Solver { n: band.main.len(), lam, s2: band.sup2.to_vec(), s1: band.sup1.to_vec(), m: band.main.to_vec() }
    }

    /// Solve `(lam DtD + diag(w)) z = w x`; None if not positive definite.
    pub fn solve(&self, x: &[f64], w: &[f64]) -> Option<Vec<f64>> {
        let n = self.n;
        // a0[j] = A[j][j], a1[j] = A[j][j+1], a2[j] = A[j][j+2]
        let mut a0: Vec<f64> = (0..n).map(|j| self.lam * self.m[j] + w[j]).collect();
        let mut a1: Vec<f64> = (0..n).map(|j| if j + 1 < n { self.lam * self.s1[j + 1] } else { 0.0 }).collect();
        let mut a2: Vec<f64> = (0..n).map(|j| if j + 2 < n { self.lam * self.s2[j + 2] } else { 0.0 }).collect();
        // dpbtf2, upper: U^T U
        for j in 0..n {
            let ajj = a0[j];
            if ajj <= 0.0 || ajj.is_nan() { return None; }
            let ajj = ajj.sqrt();
            a0[j] = ajj;
            let kn = 2.min(n - 1 - j);
            if kn > 0 {
                let r = 1.0 / ajj;
                if kn >= 1 { a1[j] *= r; }
                if kn >= 2 { a2[j] *= r; }
                // dsyr upper on the kn x kn trailing block: A[j+p][j+q] -= u_p u_q
                let u1 = a1[j];
                let u2 = if kn >= 2 { a2[j] } else { 0.0 };
                a0[j + 1] -= u1 * u1;
                if kn >= 2 {
                    a1[j + 1] -= u1 * u2;
                    a0[j + 2] -= u2 * u2;
                }
            }
        }
        // U^T y = b
        let mut y: Vec<f64> = (0..n).map(|i| w[i] * x[i]).collect();
        for i in 0..n {
            let mut t = y[i];
            if i >= 1 { t -= a1[i - 1] * y[i - 1]; }
            if i >= 2 { t -= a2[i - 2] * y[i - 2]; }
            y[i] = t / a0[i];
        }
        // U z = y
        for i in (0..n).rev() {
            let mut t = y[i];
            if i + 1 < n { t -= a1[i] * y[i + 1]; }
            if i + 2 < n { t -= a2[i] * y[i + 2]; }
            y[i] = t / a0[i];
        }
        Some(y)
    }
}

#[derive(Clone, Copy)]
pub enum Method { AsLs { penalty: f64 }, AirPls, ArPls { ratio: f64 } }

/// One `_calculate_baseline` run. Returns (z, w), or None to fall back.
pub fn baseline(s: &Solver, x: &[f64], w0: &[f64], max_iter: usize, method: Method) -> Option<(Vec<f64>, Vec<f64>)> {
    let n = x.len();
    let mut w = w0.to_vec();
    let mut z: Option<Vec<f64>> = None;
    let x_abs_sum = if let Method::AirPls = method { np_sum(&x.iter().map(|v| v.abs()).collect::<Vec<_>>()) } else { 0.0 };
    for i in 0..max_iter {
        let zz = s.solve(x, &w)?;
        let d: Vec<f64> = (0..n).map(|k| x[k] - zz[k]).collect();
        z = Some(zz);
        match method {
            Method::AsLs { penalty } => {
                let new_w: Vec<f64> = d.iter().map(|&v| if v >= 0.0 { penalty } else { 1.0 - penalty }).collect();
                if new_w == w { break; }
                w = new_w;
            }
            Method::AirPls => {
                if d.iter().all(|&v| v == 0.0) { break; }
                let dneg: Vec<f64> = d.iter().map(|&v| if v < 0.0 { v } else { v * 0.0 }).collect();
                let dssn = -np_sum(&dneg);
                if dssn < 0.001 * x_abs_sum { break; }
                let mut new_w = vec![0.0; n];
                if dssn > 0.0 {
                    let fi = i as f64;
                    for k in 0..n { if d[k] < 0.0 { new_w[k] = (fi * (-dneg[k]) / dssn).exp(); } }
                    let mn = dneg.iter().cloned().fold(f64::INFINITY, f64::min);
                    new_w[0] = (fi * (-mn) / dssn).exp();
                    new_w[n - 1] = new_w[0];
                }
                w = new_w;
            }
            Method::ArPls { ratio } => {
                let dn: Vec<f64> = d.iter().cloned().filter(|&v| v < 0.0).collect();
                if dn.is_empty() { break; }
                let cnt = dn.len() as f64;
                let m = np_sum(&dn) / cnt;
                let sq: Vec<f64> = dn.iter().map(|&v| { let t = v - m; t * t }).collect();
                let sd = (np_sum(&sq) / cnt).sqrt();
                if sd == 0.0 { break; }
                let c = 2.0 * sd - m;
                let new_w: Vec<f64> = d.iter().map(|&v| {
                    let e = (2.0 * (v - c) / sd).clamp(-709.0, 709.0);
                    1.0 / (1.0 + e.exp())
                }).collect();
                let diff: Vec<f64> = (0..n).map(|k| w[k] - new_w[k]).collect();
                let dd: f64 = diff.iter().map(|v| v * v).sum();
                let ww: f64 = w.iter().map(|v| v * v).sum();
                w = new_w;
                if dd < ratio * ratio * ww { break; }
            }
        }
    }
    Some((z?, w))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn solves_identity() {
        let n = 6;
        let z = vec![0.0; n];
        let b = Band { sup2: &z, sup1: &z, main: &z };
        let s = Solver::new(&b, 1.0);
        let x = vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        assert_eq!(s.solve(&x, &vec![1.0; n]).unwrap(), x);
    }
}
