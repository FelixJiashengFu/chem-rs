//! `pymbar.timeseries.statistical_inefficiency` and the per-origin loop of
//! `detect_equilibration`, operation for operation: NumPy pairwise sums for
//! every mean and every correlation-function value, Python float arithmetic
//! (left to right, never fused) for everything else.
use cr_numpy::np_sum_by_dispatch as np_sum_by;
use rayon::prelude::*;

/// Zero covariance (`ParameterError` upstream).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZeroCovariance;

/// Returns (g, numpy): `numpy` is true when upstream's result is an `np.float64`
/// (at least one lag was accumulated and g was not clipped to 1.0).
pub fn statistical_inefficiency(a: &[f64], b: &[f64], fast: bool, mintime: f64) -> Result<(f64, bool), ZeroCovariance> {
    let n = a.len();
    let nf = n as f64;
    let mu_a = np_sum_by(0, n, |i| a[i]) / nf;
    let same = a.len() == b.len() && (std::ptr::eq(a, b) || a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()));
    let da: Vec<f64> = a.iter().map(|&x| x - mu_a).collect();
    let db: Vec<f64> = if same {
        da.clone()
    } else {
        let mu_b = np_sum_by(0, n, |i| b[i]) / nf;
        b.iter().map(|&x| x - mu_b).collect()
    };
    let sigma2 = np_sum_by(0, n, |i| da[i] * db[i]) / nf;
    if sigma2 == 0.0 {
        return Err(ZeroCovariance);
    }
    let mut g = 1.0f64;
    let mut numpy = false;
    // Correlation-function values are independent of each other, so lags are
    // evaluated in parallel batches (doubling in size) and then consumed in
    // order with upstream's stopping rule; at most one batch is wasted.
    let corr = |t: usize| {
        let m = n - t;
        let s = if same {
            // x*y + x*y == 2 (x*y) exactly
            np_sum_by(0, m, |i| 2.0 * (da[i] * da[t + i]))
        } else {
            np_sum_by(0, m, |i| da[i] * db[t + i] + db[i] * da[t + i])
        };
        s / (2.0 * (m as f64) * sigma2)
    };
    let (mut t, mut inc) = (1usize, 1usize);
    let mut batch = 4usize;
    'outer: while n >= 2 && t < n - 1 {
        let mut lags = Vec::with_capacity(batch);
        let (mut tt, mut ii) = (t, inc);
        while lags.len() < batch && tt < n - 1 {
            lags.push((tt, ii));
            tt += ii;
            if fast {
                ii += 1;
            }
        }
        let cs: Vec<f64> = if (n - t) * lags.len() > 1 << 15 {
            lags.par_iter().map(|&(tl, _)| corr(tl)).collect()
        } else {
            lags.iter().map(|&(tl, _)| corr(tl)).collect()
        };
        for (&(tl, il), &c) in lags.iter().zip(&cs) {
            if c <= 0.0 && (tl as f64) > mintime {
                break 'outer;
            }
            g += 2.0 * c * (1.0 - (tl as f64) / nf) * (il as f64);
            numpy = true;
        }
        t = tt;
        inc = ii;
        batch = (batch * 2).min(256);
    }
    if g < 1.0 {
        g = 1.0;
        numpy = false;
    }
    Ok((g, numpy))
}

/// `statistical_inefficiency(A[t:], fast=fast)` for t = 0, nskip, 2 nskip, ... < T - 1.
pub fn equilibration_scan(a: &[f64], fast: bool, nskip: usize) -> Vec<Result<f64, ZeroCovariance>> {
    let n = a.len();
    if n < 2 {
        return vec![];
    }
    let ts: Vec<usize> = (0..n - 1).step_by(nskip.max(1)).collect();
    // longest series first for better load balance
    let mut out: Vec<(usize, Result<f64, ZeroCovariance>)> = ts.par_iter().map(|&t| {
        let s = &a[t..];
        (t, statistical_inefficiency(s, s, fast, 3.0).map(|x| x.0))
    }).collect();
    out.sort_by_key(|x| x.0);
    out.into_iter().map(|x| x.1).collect()
}
