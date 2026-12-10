//! Equivalent-circuit impedance for impedance.py's built-in elements.
//!
//! Arithmetic follows NumPy where it is cheap to do so (Smith's complex
//! division, `npy_cpow`'s exact small-integer powers, `2*pi*f`), and libm
//! style `sqrt`/`tanh`/`exp`/`ln` otherwise, so values agree with
//! impedance.py to round-off.

use num_complex::Complex64 as C;

const TWO_PI: f64 = 2.0 * std::f64::consts::PI;

/// NumPy's complex division.
#[inline]
pub fn cdiv(a: C, b: C) -> C {
    let (ar, ai, br, bi) = (a.re, a.im, b.re, b.im);
    let (bra, bia) = (br.abs(), bi.abs());
    if bra >= bia {
        if bra == 0.0 && bia == 0.0 { return C::new(ar / bra, ai / bra); }
        let rat = bi / br;
        let scl = 1.0 / (br + bi * rat);
        C::new((ar + ai * rat) * scl, (ai - ar * rat) * scl)
    } else {
        let rat = br / bi;
        let scl = 1.0 / (bi + br * rat);
        C::new((ar * rat + ai) * scl, (ai * rat - ar) * scl)
    }
}

/// glibc `ctanh` (finite arguments): saturates instead of overflowing.
pub fn ctanh(z: C) -> C {
    let (x, y) = (z.re, z.im);
    let (siny, cosy) = if y.abs() > f64::MIN_POSITIVE { y.sin_cos() } else { (y, 1.0) };
    let t = ((f64::MAX_EXP - 1) as f64 * std::f64::consts::LN_2 / 2.0).floor();
    if x.abs() > t {
        let exp_2t = (-2.0 * t).exp();
        return C::new(1.0f64.copysign(x), 4.0 * siny * cosy * exp_2t);
    }
    let (sinhx, coshx) = if x.abs() > f64::MIN_POSITIVE { (x.sinh(), x.cosh()) } else { (x, 1.0) };
    let den = if sinhx.abs() > cosy.abs() * f64::EPSILON { sinhx * sinhx + cosy * cosy } else { cosy * cosy };
    C::new(sinhx * coshx / den, siny * cosy / den)
}

#[inline]
fn cmul(a: C, b: C) -> C { C::new(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re) }

/// NumPy's `complex ** real`.
pub fn cpow(a: C, br: f64) -> C {
    if br == 0.0 { return C::new(1.0, 0.0); }
    if a.re == 0.0 && a.im == 0.0 {
        return if br > 0.0 { C::new(0.0, 0.0) } else { C::new(f64::NAN, f64::NAN) };
    }
    if br.fract() == 0.0 && br.abs() < 100.0 {
        let n0 = br as i64;
        match n0 {
            1 => return a,
            2 => return cmul(a, a),
            3 => return cmul(cmul(a, a), a),
            _ => {
                let mut n = n0.abs();
                let (mut aa, mut p, mut mask) = (C::new(1.0, 0.0), a, 1i64);
                loop {
                    if n & mask != 0 { aa = cmul(aa, p); }
                    mask <<= 1;
                    if n < mask { break; }
                    p = cmul(p, p);
                }
                let _ = &mut n;
                return if br < 0.0 { cdiv(C::new(1.0, 0.0), aa) } else { aa };
            }
        }
    }
    (C::new(br, 0.0) * a.ln()).exp()
}

/// `x * 1j * omega` as NumPy evaluates it: (x*1j) is (0, x), times real omega.
#[inline]
fn jx(x: f64, w: f64) -> C { let c = C::new(x * 0.0 - 0.0 * 1.0, x * 1.0 + 0.0 * 0.0); C::new(c.re * w - c.im * 0.0, c.re * 0.0 + c.im * w) }

/// `1j * omega * t`
#[inline]
fn jwt(w: f64, t: f64) -> C { let c = C::new(0.0 * w - 1.0 * 0.0, 0.0 * 0.0 + 1.0 * w); C::new(c.re * t, c.im * t) }

#[inline]
fn rdiv(x: f64, z: C) -> C { cdiv(C::new(x, 0.0), z) }

/// Impedance of element `code` with parameters `p` at frequency `f`.
pub fn element(code: u8, p: &[f64], f: f64) -> Option<C> {
    if p.len() != *NPARAMS.get(code as usize)? { return None; }
    let w = TWO_PI * f;
    Some(match code {
        0 => C::new(p[0], 0.0),
        1 => rdiv(1.0, jx(p[0], w)),
        2 => jx(p[0], w),
        3 => cdiv(C::new(p[0], -p[0]), C::new(w.sqrt(), 0.0)),
        4 => { let s = jwt(w, p[1]).sqrt(); rdiv(p[0], cmul(s, ctanh(s))) }
        5 => { let s = jwt(w, p[1]).sqrt(); cdiv(C::new(p[0], 0.0) * ctanh(s), s) }
        6 => { let jw = C::new(0.0 * w - 1.0 * 0.0, 1.0 * w); rdiv(1.0, C::new(p[0], 0.0) * cpow(jw, p[1])) }
        7 => cpow(jx(p[0], w), p[1]),
        8 => rdiv(p[0], (C::new(1.0, 0.0) + jwt(w, p[1])).sqrt()),
        9 => { let s = (C::new(1.0, 0.0) + jwt(w, p[1])).sqrt(); rdiv(p[0], cmul(s, ctanh(C::new(p[2], 0.0) * s))) }
        10 => rdiv(p[0], C::new(1.0, 0.0) + jwt(w, p[1])),
        11 => rdiv(p[0], C::new(1.0, 0.0) + cpow(jwt(w, p[1]), p[2])),
        12 => {
            let jw = C::new(0.0 * w - 1.0 * 0.0, 1.0 * w);
            let zs = rdiv(1.0, C::new(p[1], 0.0) * cpow(jw, p[2]));
            cdiv((C::new(p[0], 0.0) * zs).sqrt(), ctanh(cdiv(C::new(p[0], 0.0), zs).sqrt()))
        }
        _ => return None,
    })
}

pub const NPARAMS: [usize; 13] = [1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 2, 3, 3];

/// Postfix circuit program.
#[derive(Clone, Debug)]
pub enum Op {
    /// element code with parameter slots (Ok(index into params) | Err(constant))
    Elem(u8, Vec<Result<usize, f64>>),
    Series(usize),
    Parallel(usize),
}

/// Evaluate a program at every frequency.
pub fn evaluate(prog: &[Op], params: &[f64], f: &[f64]) -> Option<Vec<C>> {
    let mut stack: Vec<Vec<C>> = Vec::new();
    for op in prog {
        match op {
            Op::Elem(code, slots) => {
                let p: Vec<f64> = slots.iter().map(|s| match s { Ok(i) => params.get(*i).copied(), Err(c) => Some(*c) })
                    .collect::<Option<_>>()?;
                if p.len() != *NPARAMS.get(*code as usize)? { return None; }
                let mut v = Vec::with_capacity(f.len());
                for &x in f { v.push(element(*code, &p, x)?); }
                stack.push(v);
            }
            Op::Series(k) | Op::Parallel(k) => {
                if stack.len() < *k || *k == 0 { return None; }
                let kids = stack.split_off(stack.len() - k);
                let par = matches!(op, Op::Parallel(_));
                let mut z = vec![C::new(0.0, 0.0); f.len()];
                for e in &kids {
                    for (zi, &ei) in z.iter_mut().zip(e) { *zi += if par { rdiv(1.0, ei) } else { ei }; }
                }
                if par { for zi in z.iter_mut() { *zi = rdiv(1.0, *zi); } }
                stack.push(z);
            }
        }
    }
    if stack.len() == 1 { stack.pop() } else { None }
}
