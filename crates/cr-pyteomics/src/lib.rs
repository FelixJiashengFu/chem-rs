//! Exact Rust kernels for the plain-sequence hot paths of Pyteomics.
//!
//! Every function reproduces the floating-point operation order of the
//! corresponding Pyteomics code so results are bit-identical:
//! * dict iteration order = first appearance of a label in the sequence
//!   (`Counter`/`defaultdict` insertion order),
//! * `sum()` of floats = CPython >= 3.12 Neumaier-compensated summation,
//! * plain `x += y` loops stay sequential.
//!
//! Labels are ASCII bytes 0..128 plus [`NTERM`] (`H-`) and [`CTERM`] (`-OH`).

pub const NTERM: usize = 128;
pub const CTERM: usize = 129;
pub const NLAB: usize = 130;

/// Labels in first-appearance order with their counts.
/// `termini`: prepend `H-` and append `-OH` (show_unmodified_termini=True).
/// True for a plain one-letter uppercase ASCII sequence.
pub fn plain(seq: &[u8]) -> bool { !seq.is_empty() && seq.iter().all(|c| c.is_ascii_uppercase()) }

pub fn label_counts(seq: &[u8], termini: bool) -> Vec<(usize, i64)> {
    let mut idx = [usize::MAX; NLAB];
    let mut out: Vec<(usize, i64)> = Vec::with_capacity(24);
    let mut push = |l: usize, out: &mut Vec<(usize, i64)>| {
        if idx[l] == usize::MAX { idx[l] = out.len(); out.push((l, 1)); } else { out[idx[l]].1 += 1; }
    };
    if termini { push(NTERM, &mut out); }
    for &c in seq { push(c as usize, &mut out); }
    if termini { push(CTERM, &mut out); }
    out
}

/// Ordered integer composition (an insertion-ordered dict of key -> count).
#[derive(Clone, Default, Debug, PartialEq)]
pub struct Comp { pub items: Vec<(u32, i64)> }

impl Comp {
    fn find(&self, k: u32) -> Option<usize> { self.items.iter().position(|x| x.0 == k) }
    /// `defaultdict(int)` style: zeros are kept, order is first touch.
    pub fn add_keep(&mut self, k: u32, v: i64) {
        match self.find(k) { Some(i) => self.items[i].1 += v, None => self.items.push((k, v)) }
    }
    /// `BasicComposition.__setitem__` style: a zero result deletes the key.
    pub fn add_drop(&mut self, k: u32, v: i64) {
        match self.find(k) {
            Some(i) => { let n = self.items[i].1 + v; if n == 0 { self.items.remove(i); } else { self.items[i].1 = n; } }
            None => if v != 0 { self.items.push((k, v)) },
        }
    }
}

/// `Composition(sequence=seq, aa_comp=...)` (+ optional `ion_type`).
/// `labels[l]` is the composition of label `l` as (key, count) in dict order.
/// Returns None if a residue has no composition (caller falls back).
pub fn composition(seq: &[u8], labels: &[Option<Vec<(u32, i64)>>], ion: &[(u32, i64)]) -> Option<Comp> {
    let mut acc = Comp::default();
    for (l, n) in label_counts(seq, true) {
        for &(k, c) in labels[l].as_ref()? { acc.add_keep(k, c * n); }
    }
    // _from_composition: assigning 0 is rejected (the key is not inserted)
    let mut comp = Comp { items: acc.items.into_iter().filter(|x| x.1 != 0).collect() };
    for &(k, c) in ion { comp.add_drop(k, c); }
    Some(comp)
}

/// One mass term per composition key: `(m, None)` adds `amount * m`,
/// a list of `(m, Some(abundance))` adds `amount * m * a` for each isotope.
pub type Terms = Vec<(f64, Option<f64>)>;

/// `Composition.mass()` before m/z conversion.
pub fn comp_mass(comp: &Comp, terms: &[Option<Terms>]) -> Option<f64> {
    let mut mass = 0.0f64;
    for &(k, amount) in &comp.items {
        for &(m, a) in terms.get(k as usize)?.as_ref()? {
            let am = amount as f64;
            mass += match a { None => am * m, Some(a) => am * m * a };
        }
    }
    Some(mass)
}

/// `Composition._mass_to_mz` for a carrier that is not in the composition.
pub fn to_mz(mut mass: f64, charge: i64, carrier_mass: f64, num: i64, absolute: bool) -> f64 {
    if charge != 0 {
        mass += carrier_mass * num as f64;
        mass /= charge as f64;
        if charge < 0 && absolute { mass = -mass; }
    }
    mass
}

/// CPython (>= 3.12) `sum()` over floats, starting from the int 0.
pub fn py_sum<I: IntoIterator<Item = f64>>(it: I) -> f64 {
    let mut it = it.into_iter();
    let Some(first) = it.next() else { return 0.0 };
    let (mut s, mut c) = (0.0 + first, 0.0f64);
    for x in it {
        let t = s + x;
        if s.abs() >= x.abs() { c += (s - t) + x; } else { c += (x - t) + s; }
        s = t;
    }
    if c != 0.0 && c.is_finite() { s += c; }
    s
}

/// `sum(aa_mass[i] for i in sequence)` from `fast_mass`.
pub fn residue_sum(seq: &[u8], aa: &[Option<f64>]) -> Option<f64> {
    let mut it = seq.iter().map(|&c| aa[c as usize]);
    let mut vals = Vec::with_capacity(seq.len());
    for v in &mut it { vals.push(v?); }
    Some(py_sum(vals))
}

/// The residue part of `fast_mass2`: `mass = 0; mass += aa_mass[l] * n` over
/// labels in order, with the terminal groups given as precomputed masses.
pub fn fast_mass2(seq: &[u8], aa: &[Option<f64>], nterm: f64, cterm: f64) -> Option<f64> {
    let mut mass = 0.0f64;
    let mut first = true;
    for (l, n) in label_counts(seq, true) {
        let v = match l { NTERM => nterm, CTERM => cterm, _ => aa[l]? * n as f64 };
        if first { mass = 0.0 + v; first = false; } else { mass += v; }
    }
    Some(mass)
}

/// Ionizable groups (pK, charge) of a label.
pub type Groups = Vec<(f64, f64)>;

/// `_charge_for_dict` at one pH. Returns (charge, whether any term was added).
pub fn charge_at(counts: &[(usize, i64)], groups: &[&Groups], ph: f64) -> (f64, bool) {
    let mut charge = 0.0f64;
    let mut any = false;
    for (i, &(_, n)) in counts.iter().enumerate() {
        for &(pk, q) in groups[i] {
            let term = (n as f64 * q) * (1.0 / (1.0 + 10f64.powf(q * (ph - pk))));
            if any { charge += term; } else { charge = 0.0 + term; any = true; }
        }
    }
    (charge, any)
}

/// Resolve the ionizable groups for each label of a sequence.
/// `nterm_by[c]` / `cterm_by[c]` override the `H-` / `-OH` groups when the
/// terminal residue is `c` (pK_nterm / pK_cterm).
pub fn groups_for<'a>(counts: &[(usize, i64)], seq: &[u8], pk: &'a [Groups],
                      nterm_by: &'a [Option<Groups>], cterm_by: &'a [Option<Groups>]) -> Vec<&'a Groups> {
    counts.iter().map(|&(l, _)| match l {
        NTERM => nterm_by.get(seq[0] as usize).and_then(|g| g.as_ref()).unwrap_or(&pk[NTERM]),
        CTERM => cterm_by.get(seq[seq.len() - 1] as usize).and_then(|g| g.as_ref()).unwrap_or(&pk[CTERM]),
        _ => &pk[l],
    }).collect()
}

/// Largest |exponent| passed to `10 **` (callers fall back above ~300,
/// where CPython raises OverflowError).
pub fn max_exponent(groups: &[&Groups], lo: f64, hi: f64) -> f64 {
    let mut m = 0.0f64;
    for g in groups { for &(pk, q) in g.iter() { m = m.max((q * (lo - pk)).abs()).max((q * (hi - pk)).abs()); } }
    m
}

/// `electrochem.pI` bisection.
pub fn pi(counts: &[(usize, i64)], groups: &[&Groups], lo: f64, hi: f64, precision: f64) -> f64 {
    let f = |x: f64| charge_at(counts, groups, x).0;
    let (mut lx, mut rx) = (lo, hi);
    let mut ly = f(lx);
    let mut ry = f(rx);
    if ly == 0.0 { return lx; }
    if ry == 0.0 { return rx; }
    while rx - lx > precision {
        if ly * ry > 0.0 { return if ly.abs() < ry.abs() { lx } else { rx }; }
        let mx = (lx + rx) / 2.0;
        let my = f(mx);
        if my == 0.0 { return mx; }
        if my * ly < 0.0 { rx = mx; ry = my; } else { lx = mx; ly = my; }
    }
    let _ = ry;
    (lx + rx) / 2.0
}

/// The `RT += n * RC[aa]` loop of `achrom.calculate_RT` (no termini).
pub fn rt_sum(seq: &[u8], rc: &[Option<f64>]) -> Option<f64> {
    let mut rt = 0.0f64;
    for (l, n) in label_counts(seq, false) { rt += n as f64 * rc[l]?; }
    Some(rt)
}

/// Neutral masses of the N- (`reverse=false`) or C-terminal fragment series
/// from `ProForma.fragments` for an unmodified sequence: running sum starting
/// at `start` (= 0 + ion shift + water), `X` contributes nothing.
pub fn fragments(seq: &[u8], aa: &[Option<f64>], start: f64, reverse: bool) -> Option<Vec<f64>> {
    let n = seq.len();
    if n == 0 { return Some(vec![]); }
    let mut mass = start;
    let mut out = Vec::with_capacity(n - 1);
    let idx: Box<dyn Iterator<Item = usize>> = if reverse { Box::new((1..n).rev()) } else { Box::new(0..n - 1) };
    for i in idx {
        let c = seq[i];
        if c != b'X' { mass += aa[c as usize]?; }
        out.push(mass);
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn counts_order() {
        assert_eq!(label_counts(b"PEPTIDE", true), vec![(NTERM, 1), (b'P' as usize, 2), (b'E' as usize, 2), (b'T' as usize, 1), (b'I' as usize, 1), (b'D' as usize, 1), (CTERM, 1)]);
    }
    #[test]
    fn neumaier() { assert_eq!(py_sum([1e100, 1.0, -1e100]), 1.0); }
}
