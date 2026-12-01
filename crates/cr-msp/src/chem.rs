//! Chemical sanity checks on a precursor set (paper Appendix E.4).
//!
//! *Source elements* are the elements a precursor has to deliver: metals,
//! metalloids, P, S and Se. Light elements that come and go with the
//! atmosphere or as gases (H, C, N, O, halogens, noble gases) are not.
//!
//! * [`coverage`]: every source element of the target appears in some precursor.
//! * [`mass_balance`]: positive amounts of the precursors reproduce the
//!   target's source-element amounts exactly, with no source element left
//!   over and every precursor used. Solved as non-negative least squares
//!   (Lawson–Hanson), with a bisection when the amounts are not unique.
//!
//! The paper reports both checks but not their exact definitions; these are
//! the definitions used here.
use crate::formula::{atomic_number, Composition};
use crate::group::INORGANIC;

fn is_source(z: usize) -> bool {
    static TABLE: std::sync::OnceLock<[bool; 119]> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        let mut t = [false; 119];
        for s in INORGANIC.iter().chain(["P", "S", "Se"].iter()) {
            t[atomic_number(s).unwrap()] = true;
        }
        t
    })[z]
}

pub fn source_elements(c: &Composition) -> Vec<usize> {
    let mut v: Vec<usize> = c.items.iter().map(|x| x.0).filter(|&z| is_source(z)).collect();
    v.sort_unstable();
    v
}

#[derive(Debug, Clone, PartialEq)]
pub struct Coverage {
    /// target source elements no precursor supplies
    pub missing: Vec<usize>,
    /// precursor source elements the target does not contain
    pub foreign: Vec<usize>,
}

pub fn coverage(target: &Composition, precursors: &[Composition]) -> Coverage {
    let t = source_elements(target);
    let mut have: Vec<usize> = precursors.iter().flat_map(source_elements).collect();
    have.sort_unstable();
    have.dedup();
    Coverage {
        missing: t.iter().copied().filter(|z| !have.contains(z)).collect(),
        foreign: have.iter().copied().filter(|z| !t.contains(z)).collect(),
    }
}

/// Lawson–Hanson NNLS for a small dense system `a` (rows × cols, row-major).
pub fn nnls(a: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let m = a.len();
    let n = if m == 0 { 0 } else { a[0].len() };
    let mut x = vec![0.0; n];
    let mut passive = vec![false; n];
    let resid = |x: &[f64]| -> Vec<f64> { (0..m).map(|i| b[i] - (0..n).map(|j| a[i][j] * x[j]).sum::<f64>()).collect() };
    let grad = |r: &[f64]| -> Vec<f64> { (0..n).map(|j| (0..m).map(|i| a[i][j] * r[i]).sum()).collect() };
    let lstsq = |cols: &[usize]| -> Vec<f64> {
        // normal equations on the passive set, solved by Gaussian elimination with pivoting
        let k = cols.len();
        let mut mtx = vec![vec![0.0; k + 1]; k];
        for (p, &cp) in cols.iter().enumerate() {
            for (q, &cq) in cols.iter().enumerate() {
                mtx[p][q] = (0..m).map(|i| a[i][cp] * a[i][cq]).sum();
            }
            mtx[p][k] = (0..m).map(|i| a[i][cp] * b[i]).sum();
            mtx[p][p] += 1e-12;
        }
        for col in 0..k {
            let piv = (col..k).max_by(|&r1, &r2| mtx[r1][col].abs().total_cmp(&mtx[r2][col].abs())).unwrap();
            mtx.swap(col, piv);
            let d = mtx[col][col];
            if d.abs() < 1e-300 {
                continue;
            }
            let prow = mtx[col].clone();
            for (r, row) in mtx.iter_mut().enumerate() {
                if r != col {
                    let f = row[col] / d;
                    for (x, p) in row[col..].iter_mut().zip(&prow[col..]) {
                        *x -= f * p;
                    }
                }
            }
        }
        (0..k).map(|p| if mtx[p][p].abs() < 1e-300 { 0.0 } else { mtx[p][k] / mtx[p][p] }).collect()
    };
    let tol = 1e-12 * (1.0 + b.iter().map(|v| v.abs()).sum::<f64>());
    for _outer in 0..(3 * n + 10) {
        let w = grad(&resid(&x));
        let cand = (0..n).filter(|&j| !passive[j] && w[j] > tol).max_by(|&i, &j| w[i].total_cmp(&w[j]));
        let Some(j) = cand else { break };
        passive[j] = true;
        loop {
            let cols: Vec<usize> = (0..n).filter(|&j| passive[j]).collect();
            let z = lstsq(&cols);
            if z.iter().all(|&v| v > 0.0) {
                for (p, &cj) in cols.iter().enumerate() {
                    x[cj] = z[p];
                }
                break;
            }
            let mut alpha = f64::INFINITY;
            for (p, &cj) in cols.iter().enumerate() {
                if z[p] <= 0.0 {
                    alpha = alpha.min(x[cj] / (x[cj] - z[p]));
                }
            }
            for (p, &cj) in cols.iter().enumerate() {
                x[cj] += alpha * (z[p] - x[cj]);
                if x[cj] <= 1e-15 {
                    x[cj] = 0.0;
                    passive[cj] = false;
                }
            }
        }
    }
    x
}

/// Positive precursor amounts per formula unit of target that balance all
/// source elements, or `None` if no such amounts exist.
///
/// When two precursors deliver the same element (Si3N4 and SiO2 for an
/// oxynitride, CaCO3 and CaCl2 for a chloride) the cations alone do not fix
/// the split, and least squares lands on a vertex where one of them is zero.
/// The set still balances if *some* solution uses every precursor. The
/// solutions with every amount at least `d` form a convex set that shrinks
/// as `d` grows, so the largest feasible `d` is found by bisection and the
/// solution there (the one that maximises the smallest amount) is returned.
pub fn mass_balance(target: &Composition, precursors: &[Composition]) -> Option<Vec<f64>> {
    let mut rows: Vec<usize> = source_elements(target);
    for p in precursors {
        rows.extend(source_elements(p));
    }
    rows.sort_unstable();
    rows.dedup();
    if rows.is_empty() || precursors.is_empty() {
        return None;
    }
    let a: Vec<Vec<f64>> = rows.iter().map(|&z| precursors.iter().map(|p| p.amount(z)).collect()).collect();
    let b: Vec<f64> = rows.iter().map(|&z| target.amount(z)).collect();
    let scale = b.iter().map(|v| v.abs()).fold(1.0, f64::max);
    let row_sum: Vec<f64> = a.iter().map(|r| r.iter().sum()).collect();
    // every amount at least `d`: x = d + y with y >= 0 and A y = b - d A 1
    let solve = |d: f64| -> Option<Vec<f64>> {
        let bd: Vec<f64> = b.iter().zip(&row_sum).map(|(bi, si)| bi - d * si).collect();
        let x: Vec<f64> = nnls(&a, &bd).into_iter().map(|v| v + d).collect();
        let ok = (0..rows.len()).all(|i| {
            let r: f64 = b[i] - (0..x.len()).map(|j| a[i][j] * x[j]).sum::<f64>();
            r.abs() <= 1e-6 * scale
        });
        ok.then_some(x)
    };
    let floor = 1e-9 * scale;
    let x0 = solve(0.0)?;
    if x0.iter().all(|&v| v > floor) {
        return Some(x0);
    }
    // no amount can exceed b_i / (row sum) for any row
    let mut hi = (0..rows.len())
        .filter(|&i| row_sum[i] > 0.0)
        .map(|i| b[i] / row_sum[i])
        .fold(f64::INFINITY, f64::min);
    if !hi.is_finite() {
        hi = scale;
    }
    let (mut lo, mut best) = (0.0, None);
    for _ in 0..48 {
        if hi - lo <= 1e-12 * scale || hi <= floor {
            break;
        }
        let mid = 0.5 * (lo + hi);
        match solve(mid) {
            Some(x) => {
                lo = mid;
                best = Some(x);
            }
            None => hi = mid,
        }
    }
    if lo > floor { best } else { None }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn c(s: &str) -> Composition { Composition::parse(s).unwrap() }
    #[test]
    fn checks() {
        let t = c("La1.2Ca1.8Mn2O7");
        let p = [c("CaCO3"), c("La2O3"), c("MnO2")];
        assert!(coverage(&t, &p).missing.is_empty());
        let x = mass_balance(&t, &p).unwrap();
        assert!((x[0] - 1.8).abs() < 1e-9 && (x[1] - 0.6).abs() < 1e-9 && (x[2] - 2.0).abs() < 1e-9, "{x:?}");
        assert!(mass_balance(&t, &[c("CaCO3"), c("La2O3")]).is_none());
        // a foreign cation cannot be balanced away
        assert!(mass_balance(&c("SrTiO3"), &[c("SrCO3"), c("TiO2"), c("BaCO3")]).is_none());
        // phosphorus must balance too
        assert!(mass_balance(&c("Sr3Sm(PO4)3"), &[c("(NH4)2HPO4"), c("Sm2O3"), c("SrCO3")]).is_some());
        // Si from two precursors: not unique, but a positive split exists
        let ps = [c("BaCO3"), c("Si3N4"), c("SiO2")];
        let x = mass_balance(&c("BaSi2O2N2"), &ps).unwrap();
        assert!(x.iter().all(|&v| v > 1e-6), "{x:?}");
        assert!((x[0] - 1.0).abs() < 1e-6 && (3.0 * x[1] + x[2] - 2.0).abs() < 1e-6, "{x:?}");
        // too much Co already in SrCoO3: Co3O4 would need a negative amount
        assert!(mass_balance(&c("SrCo0.85Fe0.1O3"), &[c("Co3O4"), c("Fe2O3"), c("SrCoO3")]).is_none());
        // a precursor with no source element (a fluoride flux) takes part freely
        assert!(mass_balance(&c("LiMnO2"), &[c("Li2CO3"), c("MnO2"), c("NH4F")]).is_some());
    }
}
