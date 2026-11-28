//! Kernels from PROPKA 3.5 (`propka/energy.py`, `propka/determinants.py`,
//! LGPL-2.1). Distances are `(dx*dx + dy*dy) + dz*dz` with `dx = b.x - a.x`,
//! as in `propka.calculations.squared_distance`, and the volume is summed in
//! atom order, so results are identical to PROPKA's.

#[inline]
fn sq(a: [f64; 3], b: [f64; 3]) -> f64 {
    let (dx, dy, dz) = (b[0] - a[0], b[1] - a[1], b[2] - a[2]);
    dx * dx + dy * dy + dz * dz
}

/// `radial_volume_desolvation`'s loop: returns (volume, num_volume).
#[allow(clippy::too_many_arguments)]
pub fn desolvation(xyz: &[[f64; 3]], res: &[i64], chain: &[i64], dvol: &[f64], g: [f64; 3], gres: i64, gchain: i64,
                   desolv_cut2: f64, buried_cut2: f64, min4: f64) -> (f64, i64) {
    let mut volume = 0.0;
    let mut num = 0i64;
    for i in 0..xyz.len() {
        if res[i] == gres && chain[i] == gchain { continue; }
        let d2 = sq(g, xyz[i]);
        if d2 < desolv_cut2 {
            let q = d2 * d2;
            volume += dvol[i] / if min4 >= q { min4 } else { q };
        }
        if d2 < buried_cut2 { num += 1; }
    }
    (volume, num)
}

/// Smallest squared distance between each group's atoms (`start` offsets into
/// `xyz`) and the atoms `t`, computed as `get_smallest_distance` does.
pub fn min_sq(xyz: &[[f64; 3]], start: &[usize], t: &[[f64; 3]]) -> Vec<f64> {
    (0..start.len() - 1).map(|g| {
        let mut best = f64::INFINITY;
        for a in &xyz[start[g]..start[g + 1]] {
            for b in t { let d = sq(*a, *b); if d < best { best = d; } }
        }
        best
    }).collect()
}
