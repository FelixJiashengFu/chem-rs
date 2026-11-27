//! xyz2graph bonds atoms i < j when `0.1 < d_ij < (r_i + r_j) * 1.3`, with
//! `d_ij = sqrt((dx*dx + dy*dy) + dz*dz)` computed over the full n × n
//! matrix. This finds the same pairs with a cell list (cell edge = the
//! largest possible threshold), evaluating each candidate with the same
//! floating-point expression, so the decision is identical pair by pair.
use rayon::prelude::*;
use std::collections::HashMap;

#[inline]
pub fn dist(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let (dx, dy, dz) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[inline]
pub fn bonded(a: &[f64; 3], b: &[f64; 3], ra: f64, rb: f64) -> bool {
    let d = dist(a, b);
    0.1 < d && (ra + rb) * 1.3 > d
}

/// Bonded pairs (i, j), i < j, in row-major order (as `np.nonzero`).
/// Coordinates and radii must be finite.
pub fn bonds(xyz: &[[f64; 3]], radii: &[f64]) -> Vec<(usize, usize)> {
    let n = xyz.len();
    if n < 2 {
        return vec![];
    }
    let rmax = radii.iter().cloned().fold(f64::MIN, f64::max);
    // Any bonded pair has d < (2 rmax) * 1.3 (up to rounding); pad the cell.
    let cut = 2.0 * rmax * 1.3 * (1.0 + 1e-9) + 1e-12;
    let lo = xyz.iter().fold([f64::MAX; 3], |m, p| [m[0].min(p[0]), m[1].min(p[1]), m[2].min(p[2])]);
    let hi = xyz.iter().fold([f64::MIN; 3], |m, p| [m[0].max(p[0]), m[1].max(p[1]), m[2].max(p[2])]);
    let span = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max);
    if !(cut > 0.0) || span / cut > 1e6 || n < 64 {
        // brute force: tiny inputs, non-positive radii or absurdly sparse boxes
        return (0..n).into_par_iter().flat_map_iter(|i| {
            (i + 1..n).filter(move |&j| bonded(&xyz[i], &xyz[j], radii[i], radii[j])).map(move |j| (i, j))
        }).collect();
    }
    let cell = |p: &[f64; 3]| -> (i64, i64, i64) {
        (((p[0] - lo[0]) / cut).floor() as i64, ((p[1] - lo[1]) / cut).floor() as i64, ((p[2] - lo[2]) / cut).floor() as i64)
    };
    let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::new();
    for (i, p) in xyz.iter().enumerate() {
        grid.entry(cell(p)).or_default().push(i);
    }
    (0..n).into_par_iter().flat_map_iter(|i| {
        let (cx, cy, cz) = cell(&xyz[i]);
        let mut js = Vec::new();
        for ax in -1..=1 {
            for ay in -1..=1 {
                for az in -1..=1 {
                    if let Some(v) = grid.get(&(cx + ax, cy + ay, cz + az)) {
                        for &j in v {
                            if j > i && bonded(&xyz[i], &xyz[j], radii[i], radii[j]) {
                                js.push(j);
                            }
                        }
                    }
                }
            }
        }
        js.sort_unstable();
        js.into_iter().map(move |j| (i, j))
    }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn matches_brute_force() {
        let mut s = 12345u64;
        let mut r = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 };
        let xyz: Vec<[f64; 3]> = (0..800).map(|_| [r() * 15.0, r() * 15.0, r() * 15.0]).collect();
        let radii: Vec<f64> = (0..800).map(|_| 0.3 + r()).collect();
        let mut brute = vec![];
        for i in 0..800 { for j in i + 1..800 { if bonded(&xyz[i], &xyz[j], radii[i], radii[j]) { brute.push((i, j)); } } }
        assert_eq!(bonds(&xyz, &radii), brute);
    }
}
