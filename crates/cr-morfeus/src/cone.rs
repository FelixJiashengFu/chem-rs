//! Exact cone angle search (MORFEUS `ConeAngle(method="internal")`).
//!
//! The search makes the same decisions as MORFEUS: the largest one-atom cone,
//! pruning of shadowed atoms, the largest two-atom cone, then the smallest
//! three-atom cone inside the bounds that contains every atom. The Rust side
//! only decides *which* cone wins; Python then rebuilds that one cone with
//! MORFEUS's own functions, so the angle and normal are MORFEUS's to the bit.
//!
//! Every comparison whose outcome could flip under rounding differences
//! between this code and NumPy/LAPACK (a value within `EPS` of a threshold,
//! near-tied maxima/minima, near-double roots, `acos` arguments at ±1) marks
//! the search `fragile`; the caller then runs MORFEUS's own search instead.

const EPS: f64 = 1e-9;

#[inline]
fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] }
/// `np.dot` of two 3-vectors as the BLAS in use computes it (see `chem_rs._blas`).
#[inline]
fn npdot(a: &[f64; 3], b: &[f64; 3], fma: bool) -> f64 {
    if fma { a[2].mul_add(b[2], a[1].mul_add(b[1], a[0].mul_add(b[0], 0.0))) }
    else { ((0.0 + a[0] * b[0]) + a[1] * b[1]) + a[2] * b[2] }
}
#[inline]
fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[derive(Clone, Copy)]
struct C { angle: f64, n: [f64; 3] }

#[derive(Debug, Default, Clone, PartialEq)]
pub struct ConeResult {
    pub fragile: u32,
    /// 1, 2 or 3 tangent atoms.
    pub stage: u8,
    /// Indices of the tangent atoms: into the atom list for stage 1, into the
    /// pruned atom list for stages 2 and 3.
    pub tangent: Vec<usize>,
    /// Half-angle of the winning cone (stage 3 uses it to pick between the two
    /// cones `_get_three_atom_cones` returns, whose order depends on LAPACK).
    pub angle: f64,
    /// Atoms kept after pruning (stages 2 and 3).
    pub kept: Vec<usize>,
    /// Pair (into `kept`) of the largest two-atom cone (stages 2 and 3).
    pub max2: Vec<usize>,
    /// Ill-conditioned triples whose cones the caller must supply.
    pub need: Vec<[usize; 3]>,
}

struct Ctx { fragile: u32, fma: bool }

impl Ctx {
    /// Python's `math.acos` of a value computed here; flags arguments that
    /// MORFEUS might see outside [-1, 1].
    fn acos(&mut self, x: f64) -> f64 {
        if x.abs() > 1.0 - 1e-12 { self.fragile |= 1 << 1; }
        x.clamp(-1.0, 1.0).acos()
    }
    /// `Cone.is_inside`.
    fn inside(&mut self, c: &C, beta: f64, m: &[f64; 3]) -> bool {
        let mut cos = npdot(m, &c.n, self.fma);
        let d = 1.0 - cos;
        if (d - 1e-5).abs() < 1e-12 || d.abs() < 1e-12 { self.fragile |= 1 << 2; }
        if d > 0.0 && d < 1e-5 { cos = 1.0; }
        let angle = cos.clamp(-1.0, 1.0).acos();
        let diff = c.angle - (beta + angle);
        if (diff + 1e-5).abs() < EPS { self.fragile |= 1 << 3; }
        diff > -1e-5
    }
}

fn two_cone(cx: &mut Ctx, bi: f64, bj: f64, mi: &[f64; 3], mj: &[f64; 3]) -> C {
    let bij = cx.acos(npdot(mi, mj, cx.fma));
    let alpha = (bij + bi + bj) / 2.0;
    let s = 1.0 / bij.sin();
    let a = s * (0.5 * (bij + bi - bj)).sin();
    let b = s * (0.5 * (bij - bi + bj)).sin();
    let n = [a * mi[0] + b * mj[0], a * mi[1] + b * mj[1], a * mi[2] + b * mj[2]];
    let l = dot(&n, &n).sqrt();
    C { angle: alpha, n: [n[0] / l, n[1] / l, n[2] / l] }
}

/// The two cones of `_get_three_atom_cones`, in MORFEUS's order.
/// `None` when the triple is ill-conditioned (near-double or near-±1 roots,
/// degenerate geometry): the caller then supplies MORFEUS's own cones.
fn three_cones(cx: &mut Ctx, b: [f64; 3], m: [&[f64; 3]; 3]) -> Option<[C; 2]> {
    let (mi, mj, mk) = (m[0], m[1], m[2]);
    let mut bad = false;
    let x = npdot(mi, mj, cx.fma);
    if x.abs() > 1.0 - 1e-12 { return None; }
    let bij = x.acos();
    let u = [b[0].cos(), b[1].cos(), b[2].cos()];
    let v = [b[0].sin(), b[1].sin(), b[2].sin()];
    let cols = [cross(mj, mk), cross(mk, mi), cross(mi, mj)];
    // N has the cross products as columns; P = N^T N.
    let mut p = [[0.0; 3]; 3];
    for r in 0..3 { for c in 0..3 { p[r][c] = dot(&cols[r], &cols[c]); } }
    let gamma = npdot(mi, &cols[0], cx.fma);
    let q = |x: &[f64; 3], y: &[f64; 3]| {
        let mut s = 0.0;
        for r in 0..3 { for c in 0..3 { s += x[r] * p[r][c] * y[c]; } }
        s
    };
    let (a, bb, c, d) = (q(&u, &u), q(&v, &v), q(&u, &v), gamma * gamma);
    let p2 = (a - bb).powi(2) + 4.0 * c * c;
    let p1 = 2.0 * (a - bb) * (a + bb - 2.0 * d);
    let p0 = (a + bb - 2.0 * d).powi(2) - 4.0 * c * c;
    let scale = p2.abs().max(p1.abs()).max(p0.abs());
    if !(p2.abs() > 1e-8 * scale) { return None; }
    let disc = p1 * p1 - 4.0 * p2 * p0;
    if disc.abs() < 1e-6 * p1 * p1 + 1e-300 || disc < 0.0 { bad = true; }
    let sq = disc.max(0.0).sqrt();
    let mut roots = [(-p1 + sq) / (2.0 * p2), (-p1 - sq) / (2.0 * p2)];
    for r in roots.iter_mut() {
        if (*r - 1.0).abs() < 1e-6 || (*r + 1.0).abs() < 1e-6 { bad = true; }
        *r = r.clamp(-1.0, 1.0);
    }
    let tau = 2.0 * std::f64::consts::PI;
    let cand = [roots[0].acos(), tau - roots[0].acos(), roots[1].acos(), tau - roots[1].acos()];
    let mut dt: Vec<(f64, usize)> = cand.iter().enumerate().map(|(i, r)| {
        let al = r / 2.0;
        let t = a * al.cos().powi(2) + bb * al.sin().powi(2) + 2.0 * c * al.sin() * al.cos();
        ((t - d).abs(), i)
    }).collect();
    dt.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap().then(x.1.cmp(&y.1)));
    if dt[2].0 - dt[1].0 < 1e-8 * (1.0 + d.abs()) { bad = true; }
    // The order of the two physical cones only matters for ties, which are
    // flagged where the minimum is taken.
    let cmij = cols[2];
    let s2 = bij.sin().powi(2);
    let mut out = [C { angle: 0.0, n: [0.0; 3] }; 2];
    for (o, &(_, i)) in out.iter_mut().zip(dt.iter().take(2)) {
        let al = cand[i] / 2.0;
        let aij = ((al - b[0]).cos() - (al - b[1]).cos() * bij.cos()) / s2;
        let bij2 = ((al - b[1]).cos() - (al - b[0]).cos() * bij.cos()) / s2;
        let c2 = 1.0 - aij * aij - bij2 * bij2 - 2.0 * aij * bij2 * bij.cos();
        let mut cij = c2.max(0.0).sqrt();
        let w = [u[0] * al.cos() + v[0] * al.sin(), u[1] * al.cos() + v[1] * al.sin(), u[2] * al.cos() + v[2] * al.sin()];
        let pv = [0, 1, 2].map(|r| cols[0][r] * w[0] + cols[1][r] * w[1] + cols[2][r] * w[2]);
        let dp = dot(&pv, &cmij);
        if cij > 1e-7 && (gamma.abs() < 1e-12 || dp.abs() < 1e-12) { bad = true; }
        let sign = gamma.signum() * dp.signum();
        if cij != 0.0 && cij.signum() != sign { cij = -cij; }
        let k = cij / bij.sin();
        let n = [0, 1, 2].map(|r| aij * mi[r] + bij2 * mj[r] + k * cmij[r]);
        *o = C { angle: al, n };
    }
    if bad { None } else { Some(out) }
}

/// Index of the first maximum (`np.argmax`), flagging near ties.
fn argbest(cx: &mut Ctx, v: &[f64], max: bool) -> usize {
    let mut best = 0;
    for i in 1..v.len() {
        if (max && v[i] > v[best]) || (!max && v[i] < v[best]) { best = i; }
    }
    for (i, &x) in v.iter().enumerate() {
        if i != best && (x - v[best]).abs() < EPS { cx.fragile |= 1 << 9; }
    }
    best
}

/// `upper` is MORFEUS's `_get_upper_bound()` (computed by the caller with
/// MORFEUS's code; NaN if it raised, which makes a three-atom search fragile).
/// `given` holds MORFEUS's cones for ill-conditioned triples (indices into
/// the pruned list); triples still missing are returned in `need`.
pub fn cone_search(betas: &[f64], normals: &[[f64; 3]], upper: f64, fma: bool,
                   given: &[([usize; 3], [(f64, [f64; 3]); 2])]) -> ConeResult {
    let n = betas.len();
    let mut cx = Ctx { fragile: 0, fma };
    let mut res = ConeResult::default();
    if n == 0 { res.fragile |= 1 << 10; return res; }
    // One-atom cones.
    let i1 = argbest(&mut cx, betas, true);
    let c1 = C { angle: betas[i1], n: normals[i1] };
    let mut all = true;
    for j in 0..n { if j != i1 && !cx.inside(&c1, betas[j], &normals[j]) { all = false; } }
    if all {
        res.stage = 1; res.tangent = vec![i1]; res.fragile = cx.fragile; return res;
    }
    // Prune atoms in the shadow of another atom's cone.
    let mut removed = vec![false; n];
    for c in 0..n {
        let cc = C { angle: betas[c], n: normals[c] };
        for t in 0..n { if c != t && cx.inside(&cc, betas[t], &normals[t]) { removed[t] = true; } }
    }
    let kept: Vec<usize> = (0..n).filter(|&i| !removed[i]).collect();
    res.kept = kept.clone();
    let m = kept.len();
    if m < 2 { res.fragile |= 1 << 11; return res; }
    // Two-atom cones.
    let mut pairs = Vec::with_capacity(m * (m - 1) / 2);
    let mut cones2 = Vec::with_capacity(pairs.capacity());
    for a in 0..m { for b in a + 1..m {
        let (i, j) = (kept[a], kept[b]);
        cones2.push(two_cone(&mut cx, betas[i], betas[j], &normals[i], &normals[j]));
        pairs.push((a, b));
    } }
    let ang2: Vec<f64> = cones2.iter().map(|c| c.angle).collect();
    let i2 = argbest(&mut cx, &ang2, true);
    let c2 = cones2[i2];
    res.max2 = vec![pairs[i2].0, pairs[i2].1];
    let mut all = true;
    for &k in &kept { if !cx.inside(&c2, betas[k], &normals[k]) { all = false; } }
    if all {
        res.stage = 2; res.tangent = res.max2.clone(); res.fragile = cx.fragile; return res;
    }
    if upper.is_nan() { res.fragile = cx.fragile | 1 << 15; return res; }
    let lower = c2.angle;
    // Three-atom cones that fit the bounds and contain every kept atom.
    let mut keep: Vec<(f64, [usize; 3], usize)> = Vec::new();
    for a in 0..m { for b in a + 1..m { for c in b + 1..m {
        let (i, j, k) = (kept[a], kept[b], kept[c]);
        let cs = match three_cones(&mut cx, [betas[i], betas[j], betas[k]], [&normals[i], &normals[j], &normals[k]]) {
            Some(cs) => cs,
            None => match given.iter().find(|g| g.0 == [a, b, c]) {
                Some(g) => [C { angle: g.1[0].0, n: g.1[0].1 }, C { angle: g.1[1].0, n: g.1[1].1 }],
                None => { res.need.push([a, b, c]); continue; }
            },
        };
        for (w, cone) in cs.iter().enumerate() {
            let lo = cone.angle - lower;
            let hi = upper - cone.angle;
            if (lo + 1e-5).abs() < EPS || (hi + 1e-5).abs() < EPS { cx.fragile |= 1 << 13; }
            if lo < -1e-5 || hi < -1e-5 { continue; }
            let mut ok = true;
            for &t in &kept { if !cx.inside(cone, betas[t], &normals[t]) { ok = false; break; } }
            if ok { keep.push((cone.angle, [a, b, c], w)); }
        }
    } } }
    if !res.need.is_empty() { res.fragile = cx.fragile; return res; }
    if keep.is_empty() { res.fragile |= 1 << 14; return res; }
    let ang: Vec<f64> = keep.iter().map(|x| x.0).collect();
    let best = argbest(&mut cx, &ang, false);
    res.stage = 3;
    res.tangent = keep[best].1.to_vec();
    res.angle = keep[best].0;
    res.fragile = cx.fragile;
    res
}
