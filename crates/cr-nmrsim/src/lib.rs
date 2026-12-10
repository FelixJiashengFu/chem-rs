//! `nmrsim.qm.qm_spinsystem` for n spin-1/2 nuclei.
//!
//! nmrsim builds the full 2^n x 2^n complex Hamiltonian from Kronecker
//! products and diagonalises it whole. The Hamiltonian commutes with the
//! total Fz, so here it is built directly per Fz sector (states with k beta
//! spins) and each block is diagonalised separately; allowed transitions
//! only connect neighbouring sectors. The peak list is returned in the same
//! order nmrsim produces (upper triangle of the energy-sorted transition
//! matrix, row-major, filtered by the intensity cutoff).

/// Dense row-major square matrix.
#[derive(Clone)]
struct Mat { n: usize, a: Vec<f64> }
impl Mat {
    fn zeros(n: usize) -> Mat { Mat { n, a: vec![0.0; n * n] } }
    fn at(&self, i: usize, j: usize) -> f64 { self.a[i * self.n + j] }
    fn at_mut(&mut self, i: usize, j: usize) -> &mut f64 { &mut self.a[i * self.n + j] }
}

/// Cyclic Jacobi eigen-decomposition of a real symmetric matrix:
/// accurate to working precision (eigenvectors included), which matters
/// for line intensities. Returns (eigenvalues, eigenvectors as columns).
fn jacobi(mut a: Mat) -> (Vec<f64>, Mat) {
    let n = a.n;
    let mut v = Mat::zeros(n);
    for i in 0..n { *v.at_mut(i, i) = 1.0; }
    for _sweep in 0..100 {
        let mut off = 0.0;
        let mut diag = 0.0;
        for i in 0..n { diag += a.at(i, i) * a.at(i, i); for j in (i + 1)..n { off += a.at(i, j) * a.at(i, j); } }
        if off <= 1e-34 * diag.max(1e-300) || off == 0.0 { break; }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a.at(p, q);
                if apq == 0.0 { continue; }
                let app = a.at(p, p);
                let aqq = a.at(q, q);
                let theta = (aqq - app) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a.at(k, p);
                    let akq = a.at(k, q);
                    *a.at_mut(k, p) = c * akp - s * akq;
                    *a.at_mut(k, q) = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a.at(p, k);
                    let aqk = a.at(q, k);
                    *a.at_mut(p, k) = c * apk - s * aqk;
                    *a.at_mut(q, k) = s * apk + c * aqk;
                }
                for k in 0..n {
                    let vkp = v.at(k, p);
                    let vkq = v.at(k, q);
                    *v.at_mut(k, p) = c * vkp - s * vkq;
                    *v.at_mut(k, q) = s * vkp + c * vkq;
                }
            }
        }
    }
    ((0..n).map(|i| a.at(i, i)).collect(), v)
}

fn bit(s: usize, i: usize, n: usize) -> usize { (s >> (n - 1 - i)) & 1 }

/// (frequencies, intensities) before normalisation.
pub fn peaklist(v: &[f64], j: &[Vec<f64>], cutoff: f64) -> Result<Vec<(f64, f64)>, &'static str> {
    let n = v.len();
    if !(1..=16).contains(&n) || j.len() != n || j.iter().any(|row| row.len() != n) {
        return Err("each system needs n frequencies and an n x n coupling matrix (1 <= n <= 16)");
    }
    if v.iter().chain(j.iter().flatten()).any(|value| !value.is_finite()) {
        return Err("frequencies and coupling constants must be finite");
    }
    let dim = 1usize << n;
    // sector index of each state and position inside it
    let mut sectors: Vec<Vec<usize>> = vec![vec![]; n + 1];
    let mut pos = vec![0usize; dim];
    for s in 0..dim { let k = s.count_ones() as usize; pos[s] = sectors[k].len(); sectors[k].push(s); }
    let mz = |s: usize, i: usize| if bit(s, i, n) == 0 { 0.5 } else { -0.5 };
    // eigen-decompose each block
    let mut evals: Vec<(f64, usize, usize)> = vec![]; // (E, sector, column)
    let mut vecs: Vec<Mat> = Vec::with_capacity(n + 1);
    for (k, st) in sectors.iter().enumerate() {
        let m = st.len();
        let mut h = Mat::zeros(m);
        for (a, &s) in st.iter().enumerate() {
            let mut d = 0.0;
            for i in 0..n { d += v[i] * mz(s, i); }
            for i in 0..n {
                for jj in 0..n {
                    if i == jj { d += 0.5 * j[i][i] * 0.75; } else { d += 0.5 * j[i][jj] * mz(s, i) * mz(s, jj); }
                }
            }
            *h.at_mut(a, a) += d;
            for i in 0..n {
                for jj in (i + 1)..n {
                    if bit(s, i, n) != bit(s, jj, n) {
                        let t = s ^ (1 << (n - 1 - i)) ^ (1 << (n - 1 - jj));
                        *h.at_mut(pos[t], a) += 0.25 * (j[i][jj] + j[jj][i]);
                    }
                }
            }
        }
        if h.a.iter().any(|e| !e.is_finite()) {
            return Err("spin Hamiltonian exceeded floating-point range");
        }
        // Keep the squared norms in the Jacobi stopping rule in range.
        let max_entry = h.a.iter().map(|e| e.abs()).fold(0.0, f64::max);
        let scale = if max_entry > 0.0 && !(1e-100..=1e100).contains(&max_entry) {
            for e in &mut h.a { *e /= max_entry; }
            max_entry
        } else {
            1.0
        };
        let (mut ev, vv) = jacobi(h);
        for e in &mut ev { *e *= scale; }
        if ev.iter().any(|e| !e.is_finite()) {
            return Err("spin Hamiltonian exceeded floating-point range");
        }
        for (c, &e) in ev.iter().enumerate() { evals.push((e, k, c)); }
        vecs.push(vv);
    }
    // global ascending energy order (as numpy eigh)
    let mut order: Vec<usize> = (0..evals.len()).collect();
    order.sort_by(|&a, &b| evals[a].0.partial_cmp(&evals[b].0).expect("finite eigenvalues"));
    // transition amplitudes between sector k and k+1: A = V_k^T T V_{k+1}
    // amp[k][ca * nb + cb] = sum_{s in k, u in k+1, u = s + one beta} V_k[s, ca] V_{k+1}[u, cb]
    let mut amp: Vec<(usize, Vec<f64>)> = vec![];
    for k in 0..n {
        let (sa, sb) = (&sectors[k], &sectors[k + 1]);
        let (na, nb) = (sa.len(), sb.len());
        // W = T V_{k+1}  (na x nb)
        let mut w = vec![0.0; na * nb];
        for (a, &s) in sa.iter().enumerate() {
            for i in 0..n {
                if bit(s, i, n) == 0 {
                    let u = pos[s | (1 << (n - 1 - i))];
                    for cb in 0..nb { w[a * nb + cb] += vecs[k + 1].at(u, cb); }
                }
            }
        }
        let mut r = vec![0.0; na * nb];
        for ca in 0..na { for a in 0..na { let x = vecs[k].at(a, ca); if x != 0.0 { for cb in 0..nb { r[ca * nb + cb] += x * w[a * nb + cb]; } } } }
        amp.push((nb, r));
    }
    let mut out = vec![];
    for (x, &ia) in order.iter().enumerate() {
        for &ib in &order[x..] {
            let (ea, ka, ca) = evals[ia];
            let (eb, kb, cb) = evals[ib];
            let i = if kb == ka + 1 { amp[ka].1[ca * amp[ka].0 + cb] } else if ka == kb + 1 { amp[kb].1[cb * amp[kb].0 + ca] } else { 0.0 };
            let inten = i * i;
            if inten >= cutoff {
                let frequency = (ea - eb).abs();
                if !frequency.is_finite() {
                    return Err("transition frequency exceeded floating-point range");
                }
                out.push((frequency, inten));
            }
        }
    }
    Ok(out)
}
