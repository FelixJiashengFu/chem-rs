//! NumPy's pairwise summation (`pairwise_sum_DOUBLE`, numpy/_core/src/umath/loops_utils.h.src),
//! as used by `ndarray.sum` / `mean` on contiguous float64 data.

/// Pairwise sum of `f(0) .. f(n-1)` in NumPy's order.
#[inline]
pub fn np_sum_by<F: Fn(usize) -> f64 + Copy>(lo: usize, n: usize, f: F) -> f64 {
    if n < 8 {
        let mut r = 0.0;
        for i in 0..n {
            r += f(lo + i);
        }
        r
    } else if n <= 128 {
        let mut r = [0.0f64; 8];
        for (j, v) in r.iter_mut().enumerate() {
            *v = f(lo + j);
        }
        let mut i = 8;
        while i < n - (n % 8) {
            for (j, v) in r.iter_mut().enumerate() {
                *v += f(lo + i + j);
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += f(lo + i);
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        np_sum_by(lo, n2, f) + np_sum_by(lo + n2, n - n2, f)
    }
}

/// Same as [`np_sum_by`], compiled for AVX2 when the CPU has it (same
/// operation order, no fused multiply-adds, so identical results).
#[inline]
pub fn np_sum_by_dispatch<F: Fn(usize) -> f64 + Copy>(lo: usize, n: usize, f: F) -> f64 {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: the CPU supports AVX2 (checked above).
            return unsafe { np_sum_by_avx2(lo, n, f) };
        }
    }
    np_sum_by(lo, n, f)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn np_sum_by_avx2<F: Fn(usize) -> f64 + Copy>(lo: usize, n: usize, f: F) -> f64 {
    if n < 8 {
        let mut r = 0.0;
        for i in 0..n {
            r += f(lo + i);
        }
        r
    } else if n <= 128 {
        let mut r = [0.0f64; 8];
        for (j, v) in r.iter_mut().enumerate() {
            *v = f(lo + j);
        }
        let mut i = 8;
        while i < n - (n % 8) {
            for (j, v) in r.iter_mut().enumerate() {
                *v += f(lo + i + j);
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += f(lo + i);
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        np_sum_by_avx2(lo, n2, f) + np_sum_by_avx2(lo + n2, n - n2, f)
    }
}

/// `a.sum()` for a contiguous float64 array.
pub fn np_sum(a: &[f64]) -> f64 {
    np_sum_by(0, a.len(), |i| a[i])
}

#[cfg(test)]
mod tests {
    #[test]
    fn small() {
        assert_eq!(super::np_sum(&[1.0, 2.0, 3.0]), 6.0);
        let v: Vec<f64> = (0..1000).map(|i| i as f64 * 0.1).collect();
        assert!((super::np_sum(&v) - 49950.0).abs() < 1e-6);
        for n in [0, 3, 8, 17, 128, 129, 1000, 4097] {
            let w: Vec<f64> = (0..n).map(|i| ((i * 7919) % 1000) as f64 * 1e-3 - 0.37).collect();
            let f = |i: usize| w[i] * 1.1 + w[i] * w[i];
            assert_eq!(super::np_sum_by(0, n, f).to_bits(), super::np_sum_by_dispatch(0, n, f).to_bits());
        }
    }
}
