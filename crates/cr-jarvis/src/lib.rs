//! JARVIS-Tools `NeighborsAnalysis` reproduced operation by operation.
//!
//! `np.dot` and `np.linalg.norm` on 3-vectors go through BLAS, whose x86-64
//! kernels fuse multiply-adds (`fma(x2, y2, fma(x1, y1, fma(x0, y0, +0.0)))`;
//! the accumulator starts at +0.0, which matters for signed zeros). The Python
//! side checks which form the running NumPy uses and passes `fma`; pure
//! Python arithmetic (`float` products and sums) is never fused.
use rayon::prelude::*;
use std::collections::HashMap;

#[inline]
fn dot3(a: &[f64; 3], b: &[f64; 3], fma: bool) -> f64 {
    if fma {
        a[2].mul_add(b[2], a[1].mul_add(b[1], a[0].mul_add(b[0], 0.0)))
    } else {
        ((0.0 + a[0] * b[0]) + a[1] * b[1]) + a[2] * b[2]
    }
}

#[inline]
fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// `round(x, 3)` exactly as CPython (correctly rounded, ties to even).
#[inline]
pub fn round3(x: f64) -> f64 {
    if !x.is_finite() {
        return x;
    }
    format!("{:.3}", x).parse().unwrap()
}

pub struct Nbor {
    pub max_n: usize,
    pub nat: usize,
    /// (max_n, nat) row-major
    pub dist: Vec<f64>,
    pub nn_id: Vec<i64>,
    pub bond: [Vec<f64>; 3],
    pub nn: Vec<i64>,
    /// (comb index, distances) in first-appearance order
    pub different_bond: Vec<(usize, Vec<f64>)>,
    /// value of `nn_index` in the last "Very large nearest neighbors" warning
    pub warn: Option<i64>,
}

/// `NeighborsAnalysis.nbor_list` given the supercell data. `comb[a * nsym + b]`
/// is the index of the bond-type key for symbols a, b.
pub fn nbor_list(coords: &[[f64; 3]], lat: &[[f64; 3]; 3], sym: &[usize], nsym: usize, comb: &[usize],
                 rcut: f64, max_n: usize, fma: bool) -> Nbor {
    let nat = coords.len();
    // pass 1 (parallel): every pair i < j within the cut-off, in loop order
    let pairs: Vec<Vec<(usize, f64, [f64; 3])>> = (0..nat).into_par_iter().map(|i| {
        let mut out = Vec::new();
        for j in i + 1..nat {
            let mut d = [coords[i][0] - coords[j][0], coords[i][1] - coords[j][1], coords[i][2] - coords[j][2]];
            for v in d.iter_mut() {
                if v.abs() > 0.5 {
                    *v -= v.signum();
                }
            }
            let col = |c: usize| [lat[0][c], lat[1][c], lat[2][c]];
            let nd = [dot3(&d, &col(0), fma), dot3(&d, &col(1), fma), dot3(&d, &col(2), fma)];
            let dd = dot3(&nd, &nd, fma).sqrt();
            if dd < rcut && dd >= 0.1 {
                out.push((j, dd, nd));
            }
        }
        out
    }).collect();
    // pass 2 (sequential): fill exactly as the Python loop does
    let mut r = Nbor { max_n, nat, dist: vec![0.0; max_n * nat], nn_id: vec![0; max_n * nat],
                       bond: [vec![0.0; max_n * nat], vec![0.0; max_n * nat], vec![0.0; max_n * nat]],
                       nn: vec![0; nat], different_bond: vec![], warn: None };
    let mut db_index: HashMap<usize, usize> = HashMap::new();
    for (i, row) in pairs.iter().enumerate() {
        for &(j, dd, nd) in row {
            let key = comb[sym[i] * nsym + sym[j]];
            let k = *db_index.entry(key).or_insert_with(|| {
                r.different_bond.push((key, vec![]));
                r.different_bond.len() - 1
            });
            r.different_bond[k].1.push(dd);
            let (a, b) = (r.nn[i] as usize, r.nn[j] as usize);
            if a < max_n && b < max_n {
                r.nn[i] += 1;
                r.dist[a * nat + i] = dd;
                r.nn_id[a * nat + i] = j as i64;
                r.nn[j] += 1;
                r.dist[b * nat + j] = dd;
                r.nn_id[b * nat + j] = i as i64;
                for c in 0..3 {
                    r.bond[c][a * nat + i] = nd[c];
                    r.bond[c][b * nat + j] = -nd[c];
                }
            } else {
                r.warn = Some(a as i64);
            }
        }
    }
    r
}

/// Insertion-ordered `dict.setdefault(round(x, 3), []).append(i)`, reduced to
/// (keys, len(v) / len(set(v))). Atom ids arrive in non-decreasing order.
struct Binned {
    keys: Vec<f64>,
    count: Vec<u64>,
    distinct: Vec<u64>,
    last: Vec<usize>,
    index: HashMap<u64, usize>,
}

impl Binned {
    fn new() -> Self {
        Binned { keys: vec![], count: vec![], distinct: vec![], last: vec![], index: HashMap::new() }
    }
    fn add(&mut self, key: f64, i: usize) {
        let h = if key == 0.0 { 0u64 } else { key.to_bits() }; // 0.0 == -0.0 as dict keys
        match self.index.get(&h) {
            Some(&k) => {
                self.count[k] += 1;
                if self.last[k] != i {
                    self.distinct[k] += 1;
                    self.last[k] = i;
                }
            }
            None => {
                self.index.insert(h, self.keys.len());
                self.keys.push(key);
                self.count.push(1);
                self.distinct.push(1);
                self.last.push(i);
            }
        }
    }
    fn finish(self) -> (Vec<f64>, Vec<f64>) {
        let w = self.count.iter().zip(&self.distinct).map(|(&c, &d)| c as f64 / d as f64).collect();
        (self.keys, w)
    }
}

pub struct NborView<'a> {
    pub nat: usize,
    pub dist: &'a [f64],
    pub nn_id: &'a [i64],
    pub nn: &'a [i64],
    pub bond: [&'a [f64]; 3],
}

impl NborView<'_> {
    #[inline]
    fn b(&self, slot: usize, i: usize) -> [f64; 3] {
        let k = slot * self.nat + i;
        [self.bond[0][k], self.bond[1][k], self.bond[2][k]]
    }
}

/// `NeighborsAnalysis.ang_dist`: (angle keys, weights) in dict order.
pub fn ang_dist(v: &NborView) -> (Vec<f64>, Vec<f64>) {
    let nat = v.nat;
    // angles per atom in parallel, then merged in atom order
    let per: Vec<Vec<f64>> = (0..nat).into_par_iter().map(|i| {
        let n = v.nn[i].max(0) as usize;
        let mut out = Vec::new();
        for in1 in 0..n {
            for in2 in in1 + 1..n {
                let nm = v.dist[in1 * nat + i] * v.dist[in2 * nat + i];
                if nm != 0.0 {
                    let (a, b) = (v.b(in1, i), v.b(in2, i));
                    let mut cos = ((a[0] * b[0] + a[1] * b[1]) + a[2] * b[2]) / nm;
                    if cos <= -1.0 {
                        cos += 0.000001;
                    }
                    if cos >= 1.0 {
                        cos -= 0.000001;
                    }
                    out.push(round3(cos.acos().to_degrees()));
                }
            }
        }
        out
    }).collect();
    let mut bins = Binned::new();
    for (i, angs) in per.iter().enumerate() {
        for &a in angs {
            bins.add(a, i);
        }
    }
    bins.finish()
}

/// `NeighborsAnalysis.get_ddf` after its `nbor_list` call: (keys, weights).
pub fn ddf(v: &NborView, fma: bool) -> (Vec<f64>, Vec<f64>) {
    let nat = v.nat;
    let per: Vec<Vec<f64>> = (0..nat).into_par_iter().map(|i| {
        let n = v.nn[i].max(0) as usize;
        let mut out = Vec::new();
        for in1 in 0..n {
            let j1 = v.nn_id[in1 * nat + i];
            if j1 <= i as i64 {
                continue;
            }
            let j1u = j1 as usize;
            let b1 = v.b(in1, i);
            let v2 = [-b1[0], -b1[1], -b1[2]];
            let nv2 = dot3(&v2, &v2, fma).sqrt();
            for in2 in 0..n {
                if v.nn_id[in2 * nat + i] == j1 {
                    continue;
                }
                let v1 = v.b(in2, i);
                let v12 = cross(&v1, &v2);
                for in3 in 0..v.nn[j1u].max(0) as usize {
                    if v.nn_id[in3 * nat + j1u] == i as i64 {
                        continue;
                    }
                    let b3 = v.b(in3, j1u);
                    let v3 = [-b3[0], -b3[1], -b3[2]];
                    let v23 = cross(&v2, &v3);
                    let mut theta = (nv2 * dot3(&v1, &v23, fma)).atan2(dot3(&v12, &v23, fma)).to_degrees();
                    if theta < 0.00001 {
                        theta = -theta;
                    }
                    out.push(round3(theta));
                }
            }
        }
        out
    }).collect();
    let mut bins = Binned::new();
    for (i, d) in per.iter().enumerate() {
        for &a in d {
            bins.add(a, i);
        }
    }
    bins.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rounding() {
        assert_eq!(round3(0.0625), 0.062);
        assert_eq!(round3(0.1875), 0.188);
        assert_eq!(round3(-0.0).to_bits(), (-0.0f64).to_bits());
    }
}
