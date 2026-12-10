//! ASE's `EMT` calculator (effective medium theory, Jacobsen, Stoltze and
//! Nørskov, Surf. Sci. 366, 394 (1996)), ported from `ase/calculators/emt.py`
//! (ASE 3.29, LGPL-2.1-or-later). The formulas, the cutoff and the order of
//! the two passes follow ASE; the neighbour search is a cell list over
//! periodic images.

use rayon::prelude::*;

pub const BETA: f64 = 1.809;

/// Per-species parameters, as ASE's `EMT.par` after `initialize`.
#[derive(Clone, Debug)]
pub struct Params {
    pub e0: Vec<f64>,
    pub s0: Vec<f64>,
    pub v0: Vec<f64>,
    pub eta2: Vec<f64>,
    pub kappa: Vec<f64>,
    pub lambda: Vec<f64>,
    pub inv12gamma1: Vec<f64>,
    pub neghalfv0overgamma2: Vec<f64>,
    /// chi[i][j] = n0[j] / n0[i], row-major.
    pub chi: Vec<f64>,
    pub rc: f64,
    pub rc_list: f64,
    pub acut: f64,
}

pub struct Neighbors {
    /// CSR: neighbours of atom i are `idx[start[i]..start[i+1]]`.
    pub start: Vec<usize>,
    pub idx: Vec<usize>,
    pub d: Vec<[f64; 3]>,
    pub r: Vec<f64>,
}

fn inv3(m: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if !det.is_finite() || det.abs() < 1e-12 { return None; }
    let c = |r1: usize, c1: usize, r2: usize, c2: usize| m[r1][c1] * m[r2][c2] - m[r1][c2] * m[r2][c1];
    Some([
        [c(1, 1, 2, 2) / det, -c(0, 1, 2, 2) / det, c(0, 1, 1, 2) / det],
        [-c(1, 0, 2, 2) / det, c(0, 0, 2, 2) / det, -c(0, 0, 1, 2) / det],
        [c(1, 0, 2, 1) / det, -c(0, 0, 2, 1) / det, c(0, 0, 1, 1) / det],
    ])
}

/// All pairs (i, j, image) with 0 < |d| < `cut`, both ways, sorted by i.
/// `cell` rows are the lattice vectors. Returns None for a periodic
/// direction without a usable cell (the caller falls back to ASE).
pub fn neighbors(pos: &[[f64; 3]], cell: &[[f64; 3]; 3], pbc: [bool; 3], cut: f64) -> Option<Neighbors> {
    let n = pos.len();
    if !cut.is_finite() || cut <= 0.0
        || pos.iter().chain(cell).flatten().any(|x| !x.is_finite())
    {
        return None;
    }
    if n == 0 {
        return Some(Neighbors { start: vec![0], idx: vec![], d: vec![], r: vec![] });
    }
    let any_pbc = pbc.iter().any(|&p| p);
    let mut wpos = pos.to_vec();
    let mut nimg = [0i64; 3];
    if any_pbc {
        let inv = inv3(cell)?; // frac = pos @ inv
        for k in 0..3 {
            if !pbc[k] { continue; }
            // spacing between lattice planes normal to direction k
            let col = [inv[0][k], inv[1][k], inv[2][k]];
            let g = (col[0] * col[0] + col[1] * col[1] + col[2] * col[2]).sqrt();
            nimg[k] = (cut * g).ceil() as i64;
        }
        for p in wpos.iter_mut() {
            let f = [0, 1, 2].map(|k| p[0] * inv[0][k] + p[1] * inv[1][k] + p[2] * inv[2][k]);
            for k in 0..3 {
                if pbc[k] {
                    let s = f[k].floor();
                    if s != 0.0 { for r in 0..3 { p[r] -= s * cell[k][r]; } }
                }
            }
        }
    }
    // Image points.
    let mut shifts = Vec::new();
    for a in -nimg[0]..=nimg[0] { for b in -nimg[1]..=nimg[1] { for c in -nimg[2]..=nimg[2] {
        shifts.push([a, b, c]);
    } } }
    let mut ip: Vec<([f64; 3], usize, bool)> = Vec::with_capacity(n * shifts.len());
    for s in &shifts {
        let off = [0, 1, 2].map(|r| s[0] as f64 * cell[0][r] + s[1] as f64 * cell[1][r] + s[2] as f64 * cell[2][r]);
        let zero = s == &[0, 0, 0];
        for (j, p) in wpos.iter().enumerate() {
            ip.push(([p[0] + off[0], p[1] + off[1], p[2] + off[2]], j, zero));
        }
    }
    // Cell list over the image points, but only within reach of real atoms.
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in &wpos { for k in 0..3 { lo[k] = lo[k].min(p[k] - cut); hi[k] = hi[k].max(p[k] + cut); } }
    let h = cut.max(1e-3);
    let mut dims = [0, 1, 2].map(|k| (((hi[k] - lo[k]) / h).floor() as usize).clamp(1, 1 << 10));
    // Sparse geometries can span a large box with few atoms. Merge bins
    // along the largest axis to keep storage proportional to the input.
    while dims.iter().product::<usize>() > n.saturating_mul(4) {
        let axis = (0..3).max_by_key(|&axis| dims[axis]).unwrap();
        dims[axis] /= 2;
    }
    let hk = [0, 1, 2].map(|k| (hi[k] - lo[k]) / dims[k] as f64);
    let key = |p: &[f64; 3]| -> Option<[usize; 3]> {
        let mut c = [0usize; 3];
        for k in 0..3 {
            if p[k] < lo[k] || p[k] > hi[k] { return None; }
            c[k] = (((p[k] - lo[k]) / hk[k]) as usize).min(dims[k] - 1);
        }
        Some(c)
    };
    let nb = dims[0] * dims[1] * dims[2];
    // Counting sort of the image points by bin, so each bin is contiguous.
    let bins: Vec<usize> = ip.iter().map(|q| key(&q.0).map_or(usize::MAX, |c| (c[0] * dims[1] + c[1]) * dims[2] + c[2])).collect();
    let mut bstart = vec![0usize; nb + 1];
    for &b in &bins { if b != usize::MAX { bstart[b + 1] += 1; } }
    for k in 0..nb { bstart[k + 1] += bstart[k]; }
    let mut fill = bstart.clone();
    let tot = bstart[nb];
    let mut sx = vec![[0.0f64; 3]; tot];
    let mut sj = vec![0usize; tot];
    let mut sz = vec![false; tot];
    for (t, &b) in bins.iter().enumerate() {
        if b == usize::MAX { continue; }
        let k = fill[b];
        fill[b] += 1;
        sx[k] = ip[t].0;
        sj[k] = ip[t].1;
        sz[k] = ip[t].2;
    }
    let reach = [0, 1, 2].map(|k| (cut / hk[k]).ceil() as usize);
    let cut2 = cut * cut * (1.0 + 1e-12);
    let lists: Vec<Vec<(usize, [f64; 3], f64)>> = (0..n).into_par_iter().map(|i| {
        let p = wpos[i];
        let c = key(&p).unwrap();
        let mut out = Vec::with_capacity(96);
        let r0 = [0, 1, 2].map(|k| c[k].saturating_sub(reach[k]));
        let r1 = [0, 1, 2].map(|k| (c[k] + reach[k]).min(dims[k] - 1));
        for x in r0[0]..=r1[0] { for y in r0[1]..=r1[1] {
            // bins (x, y, r0[2]..=r1[2]) are consecutive
            let b0 = (x * dims[1] + y) * dims[2] + r0[2];
            let b1 = (x * dims[1] + y) * dims[2] + r1[2];
            for t in bstart[b0]..bstart[b1 + 1] {
                let q = sx[t];
                let d = [q[0] - p[0], q[1] - p[1], q[2] - p[2]];
                let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                if r2 < cut2 && !(sz[t] && sj[t] == i) {
                    let r = r2.sqrt();
                    if r < cut { out.push((sj[t], d, r)); }
                }
            }
        } }
        out
    }).collect();
    let mut nbr = Neighbors { start: Vec::with_capacity(n + 1), idx: vec![], d: vec![], r: vec![] };
    nbr.start.push(0);
    for l in lists {
        for (j, d, r) in l { nbr.idx.push(j); nbr.d.push(d); nbr.r.push(r); }
        nbr.start.push(nbr.idx.len());
    }
    Some(nbr)
}

pub struct EmtOut {
    /// Before ASE subtracts E0.
    pub energies: Vec<f64>,
    pub forces: Vec<[f64; 3]>,
    /// Before symmetrisation and division by the volume.
    pub stress: [[f64; 3]; 3],
}

/// One ASE `EMT.calculate` pass for species indices `iz` (ASE's `ia2iz`).
pub fn emt(iz: &[usize], nb: &Neighbors, p: &Params) -> EmtOut {
    let n = iz.len();
    let ns = p.e0.len();
    let chi = |a: usize, b: usize| p.chi[a * ns + b];
    // Per-pair quantities.
    struct Pair { dwdroverw: f64, d1s: f64, d1o: f64, d2s: f64, d2o: f64 }
    let pairs: Vec<Pair> = (0..n).into_par_iter().flat_map_iter(|a1| {
        let s = iz[a1];
        (nb.start[a1]..nb.start[a1 + 1]).map(move |k| {
            let o = iz[nb.idx[k]];
            let r = nb.r[k];
            let w = 1.0 / (1.0 + (p.acut * (r - p.rc)).exp());
            let x = chi(s, o);
            let e1o = (-p.eta2[o] * (r - BETA * p.s0[o])).exp();
            let e2o = (-p.kappa[o] * (r / BETA - p.s0[o])).exp();
            let (e1s, e2s) = if s == o { (e1o, e2o) } else {
                ((-p.eta2[s] * (r - BETA * p.s0[s])).exp(), (-p.kappa[s] * (r / BETA - p.s0[s])).exp())
            };
            Pair {

                dwdroverw: p.acut * (w - 1.0),
                d1s: e1o * x * w,
                d1o: e1s / x * w,
                d2s: e2o * x * w,
                d2o: e2s / x * w,
            }
        }).collect::<Vec<_>>().into_iter()
    }).collect();
    // Pass 1: E_c and the second term of E_AS, and dE/ds.
    let pass1: Vec<(f64, f64)> = (0..n).into_par_iter().map(|a1| {
        let (b, e) = (nb.start[a1], nb.start[a1 + 1]);
        if b == e { return (0.0, 0.0); }
        let s = iz[a1];
        let sigma1: f64 = pairs[b..e].iter().map(|q| q.d1s).sum();
        let ds = -1.0 * (sigma1 * p.inv12gamma1[s]).ln() / (BETA * p.eta2[s]);
        let lmdsds = p.lambda[s] * ds;
        let ex = (-1.0 * lmdsds).exp();
        let mut en = p.e0[s] * (1.0 + lmdsds) * ex;
        let mut deds = -1.0 * p.e0[s] * p.lambda[s] * lmdsds * ex;
        let six = 6.0 * p.v0[s] * (-1.0 * p.kappa[s] * ds).exp();
        en += six;
        deds += -1.0 * p.kappa[s] * six;
        deds /= -1.0 * BETA * p.eta2[s] * sigma1;
        (en, deds)
    }).collect();
    // Pass 2: forces, stress and the first term of E_AS.
    let pass2: Vec<(f64, [f64; 3], [[f64; 3]; 3])> = (0..n).into_par_iter().map(|a1| {
        let (b, e) = (nb.start[a1], nb.start[a1 + 1]);
        let s = iz[a1];
        let mut f = [0.0; 3];
        let mut st = [[0.0; 3]; 3];
        let mut ehalf = 0.0;
        for k in b..e {
            let q = &pairs[k];
            let a2 = nb.idx[k];
            let o = iz[a2];
            let d = nb.d[k];
            let invr = 1.0 / nb.r[k];
            // _calc_fs_c_a2
            let dd1s = q.d1s * (q.dwdroverw - p.eta2[o]);
            let dd1o = q.d1o * (q.dwdroverw - p.eta2[s]);
            let g1 = (pass1[a1].1 * dd1s + pass1[a2].1 * dd1o) * invr;
            // _calc_efs_a1
            let es = p.neghalfv0overgamma2[s] * q.d2s;
            let eo = p.neghalfv0overgamma2[o] * q.d2o;
            ehalf += es + eo;
            let g2 = (es * (q.dwdroverw - p.kappa[o] / BETA) + eo * (q.dwdroverw - p.kappa[s] / BETA)) * invr;
            let g = g1 + g2;
            for x in 0..3 {
                f[x] += g * d[x];
                for y in 0..3 { st[x][y] += 0.5 * d[x] * g * d[y]; }
            }
        }
        (0.5 * ehalf, f, st)
    }).collect();
    let mut out = EmtOut { energies: vec![0.0; n], forces: vec![[0.0; 3]; n], stress: [[0.0; 3]; 3] };
    for a in 0..n {
        out.energies[a] = pass1[a].0 + pass2[a].0;
        out.forces[a] = pass2[a].1;
        for x in 0..3 { for y in 0..3 { out.stress[x][y] += pass2[a].2[x][y]; } }
    }
    out
}
