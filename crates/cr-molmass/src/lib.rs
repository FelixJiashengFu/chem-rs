//! Rust port of the formula engine of `molmass` (Christoph Gohlke,
//! BSD-3-Clause): formula preprocessing (`from_string`), charge handling,
//! the element/isotope parser (`Formula._elements`), masses, Hill notation,
//! composition and the isotope-pattern spectrum.
//!
//! Every routine follows the upstream algorithm operation for operation, so
//! floating-point results are bit-identical. Inputs that upstream rejects, or
//! routes through its rarely used preprocessors (mass fractions, oligo and
//! peptide sequences), return [`Error::Fallback`]: the Python wrapper then
//! calls molmass itself, which raises or computes exactly as before.

mod data;
pub use data::{ELECTRON_MASS, ELEMENTS, MOLMASS_VERSION};

use std::collections::HashMap;
use std::sync::LazyLock;

#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    Fallback,
}
type R<T> = Result<T, Error>;
use Error::Fallback;

static INDEX: LazyLock<HashMap<&'static str, usize>> =
    LazyLock::new(|| ELEMENTS.iter().enumerate().map(|(i, e)| (e.0, i)).collect());

pub fn element_index(sym: &str) -> Option<usize> { INDEX.get(sym).copied() }

/// `Formula._elements`: per element (first-seen order, right to left), the
/// counts per mass number (0 = natural abundance), also in first-seen order.
pub type Elements = Vec<(usize, Vec<(u32, i64)>)>;

// ---------------------------------------------------------------------------
// charge handling
// ---------------------------------------------------------------------------

fn is_open(c: u8) -> bool { matches!(c, b'(' | b'[' | b'{' | b'<') }
fn is_close(c: u8) -> bool { matches!(c, b')' | b']' | b'}' | b'>') }

/// `split_charge(formula)`
pub fn split_charge(f: &str) -> R<(String, i64)> {
    let b = f.as_bytes();
    let n = b.len();
    // trailing run of +/- signs
    let mut s0 = n;
    while s0 > 0 && matches!(b[s0 - 1], b'+' | b'-') { s0 -= 1; }
    let mut d0 = s0;
    while d0 > 0 && b[d0 - 1].is_ascii_digit() { d0 -= 1; }
    let mut charge = 0i64;
    let mut cut: Option<(usize, u8)> = None; // (start of removed suffix, delimiter kind)
    if s0 < n && d0 < s0 && d0 > 0 && matches!(b[d0 - 1], b']' | b'_') {
        // _CHARGE_PATTERN  ([\]_])([0-9]+)([+-]+)$
        let signs = &f[s0..];
        if signs.len() != 1 { return Err(Fallback); } // int('++2') raises ValueError
        let v: i64 = f[d0..s0].parse().map_err(|_| Fallback)?;
        charge = if signs == "+" { v } else { -v };
        cut = Some((d0 - 1, b[d0 - 1]));
    } else {
        // _CHARGE_NO_DELIM_PATTERN  ([+-])([0-9]+)$
        let mut t0 = n;
        while t0 > 0 && b[t0 - 1].is_ascii_digit() { t0 -= 1; }
        if t0 < n && t0 > 0 && matches!(b[t0 - 1], b'+' | b'-') {
            let v: i64 = f[t0..].parse().map_err(|_| Fallback)?;
            charge = if b[t0 - 1] == b'+' { v } else { -v };
            cut = Some((t0 - 1, 0));
        } else if s0 < n {
            // _CHARGE_NO_COUNT_PATTERN  ([\]_]?)([+-]+)$
            for &c in &b[s0..] { charge += if c == b'+' { 1 } else { -1 }; }
            if s0 > 0 && matches!(b[s0 - 1], b']' | b'_') {
                cut = Some((s0 - 1, b[s0 - 1]));
            } else {
                cut = Some((s0, 0));
            }
        }
    }
    let Some((at, delim)) = cut else { return Ok((f.to_string(), 0)) };
    let mut out = match delim {
        b']' => format!("{}]", &f[..at]),
        _ => f[..at].to_string(),
    };
    if out.starts_with('[') && out.ends_with(']') {
        let ob = out.as_bytes();
        let mut level = 0i64;
        let mut broke = false;
        for (i, &c) in ob.iter().enumerate() {
            if is_open(c) { level += 1; } else if is_close(c) {
                level -= 1;
                if level == 0 && i < ob.len() - 1 { broke = true; break; }
            }
        }
        if !broke { out = out[1..out.len() - 1].to_string(); }
    }
    Ok((out, charge))
}

/// `format_charge(charge, prefix)`
pub fn format_charge(charge: i64, prefix: &str) -> String {
    if charge == 0 { return "0".into(); }
    let prefix = if !prefix.is_empty() && charge.abs() <= 1 { "" } else { prefix };
    let sign = if charge > 0 { '+' } else { '-' };
    let count = if charge.abs() > 1 { charge.abs().to_string() } else { String::new() };
    format!("{prefix}{count}{sign}")
}

/// `join_charge(formula, charge)` with the default (empty) separator.
pub fn join_charge(f: &str, charge: i64) -> String {
    if charge != 0 { format!("[{f}]{}", format_charge(charge, "")) } else { f.to_string() }
}

// ---------------------------------------------------------------------------
// from_string
// ---------------------------------------------------------------------------

pub struct Options<'a> {
    /// None = molmass.GROUPS
    pub groups: Option<&'a [(String, String)]>,
    pub parse_groups: bool,
    pub parse_oligos: bool,
    pub parse_fractions: bool,
    pub parse_arithmetic: bool,
}

impl Default for Options<'_> {
    fn default() -> Self {
        Options { groups: None, parse_groups: true, parse_oligos: true, parse_fractions: true, parse_arithmetic: true }
    }
}

static GROUPS_SORTED: LazyLock<Vec<(&'static str, String)>> = LazyLock::new(|| {
    let mut g: Vec<(&str, String)> = data::GROUPS.iter().map(|(k, v)| (*k, format!("({v})"))).collect();
    g.sort_by(|a, b| b.0.cmp(a.0)); // sorted(groups, reverse=True)
    g
});

fn python_strip(s: &str) -> &str {
    // str.strip() strips Unicode whitespace; ASCII-only input is enforced by the caller
    s.trim_matches(|c: char| matches!(c, ' ' | '\t' | '\n' | '\x0b' | '\x0c' | '\r' | '\x1c'..='\x1f'))
}

/// `from_string(formula, groups, ...)`
pub fn from_string(formula: &str, o: &Options) -> R<String> {
    // non-ASCII text and embedded line breaks ('.' and '$' in molmass' regexes
    // treat them specially) go to the upstream implementation
    if !formula.is_ascii() || python_strip(formula).contains(['\n', '\r']) { return Err(Fallback); }
    let mut f = python_strip(formula).replace(' ', "");
    if o.parse_groups {
        match o.groups {
            None => {
                for (g, rep) in GROUPS_SORTED.iter() {
                    if f.contains(g) { f = f.replace(g, rep); }
                }
            }
            Some(groups) if !groups.is_empty() => {
                let mut g: Vec<&(String, String)> = groups.iter().collect();
                g.sort_by(|a, b| b.0.cmp(&a.0));
                for (k, v) in g {
                    if f.contains(k.as_str()) { f = f.replace(k.as_str(), &format!("({v})")); }
                }
            }
            _ => {}
        }
    }
    if o.parse_fractions && f.contains(':') && f.contains(',') { return Err(Fallback); }
    let (sequence, _) = split_charge(&f)?;
    if o.parse_oligos && sequence.len() > 1 {
        let has = |set: &str| sequence.bytes().all(|c| set.as_bytes().contains(&c));
        let any = |set: &str| sequence.bytes().any(|c| set.as_bytes().contains(&c));
        if (has("ATCG") && any("ATG")) || (has("AUCG") && any("AG")) || (has(data::AMINOACIDS) && any("AEGMLQRT")) {
            return Err(Fallback);
        }
        for p in ["peptide(", "ssdna(", "dsdna(", "ssrna(", "dsrna("] {
            if f.contains(p) { return Err(Fallback); }
        }
    }
    // _DEUTERIUM_PATTERN: 'D' not followed by a lower-case letter -> [2H]
    if f.contains('D') {
        let b = f.as_bytes();
        let mut out = String::with_capacity(f.len() + 8);
        for (i, &c) in b.iter().enumerate() {
            if c == b'D' && !b.get(i + 1).is_some_and(|x| x.is_ascii_lowercase()) {
                out.push_str("[2H]");
            } else {
                out.push(c as char);
            }
        }
        f = out;
    }
    let mut level = 0i64;
    for &c in f.as_bytes() {
        if is_open(c) { level += 1; } else if is_close(c) { level -= 1; } else if level > 0 && (c == b'+' || c == b'-') {
            return Err(Fallback);
        }
    }
    let (mut f, charge) = split_charge(&f)?;
    if o.parse_arithmetic {
        f = f.replace('.', "+");
        if f.contains('+') || f.contains('*') {
            f = arithmetic_sub(&f);
            let b = f.as_bytes();
            if b.windows(2).any(|w| w[0] == b'+' && w[1].is_ascii_lowercase()) { return Err(Fallback); }
            f = f.replace('+', "");
        }
        if f.contains('-') { return Err(Fallback); }
    }
    if charge != 0 { f = format!("[{f}]{}", format_charge(charge, "")); }
    Ok(f)
}

/// `_ARITHMETIC_PATTERN.sub(r'+(\3)\2', f)` with the pattern
/// `(?:\+|^)((\d+)\*?(.*?))(?:(?=\+)|$)`: every '+'-separated segment that
/// starts with digits N (optionally followed by '*') becomes "+(rest)N".
fn arithmetic_sub(f: &str) -> String {
    let mut out = String::with_capacity(f.len() + 8);
    for (k, seg) in f.split('+').enumerate() {
        if k > 0 { out.push('+'); }
        let b = seg.as_bytes();
        let nd = b.iter().take_while(|c| c.is_ascii_digit()).count();
        if nd == 0 {
            out.push_str(seg);
            continue;
        }
        let rest = if b.get(nd) == Some(&b'*') { &seg[nd + 1..] } else { &seg[nd..] };
        if k == 0 { out.push('+'); }
        out.push('(');
        out.push_str(rest);
        out.push(')');
        out.push_str(&seg[..nd]);
    }
    out
}

// ---------------------------------------------------------------------------
// element parser
// ---------------------------------------------------------------------------

fn valid_first(c: u8) -> bool { b"([{<123456789ABCDEFGHIKLMNOPRSTUVWXYZ".contains(&c) }
fn valid_any(c: u8) -> bool { valid_first(c) || b"]})>0abcdefghiklmnoprstuy".contains(&c) }

/// `Formula._elements` for a formula without charge.
pub fn parse_elements(formula: &str) -> R<Elements> {
    let f = formula.as_bytes();
    let mut elements: Elements = Vec::new();
    if f.is_empty() { return Ok(elements); }
    if !valid_first(f[0]) { return Err(Fallback); }
    let mut ele_lower: Option<u8> = None;
    let mut num: i64 = 0;
    let mut level: usize = 0;
    let mut counts: Vec<i64> = vec![1];
    let mut closing: Vec<u8> = Vec::new();
    let mut i = f.len();
    while i > 0 {
        i -= 1;
        let c = f[i];
        if !valid_any(c) { return Err(Fallback); }
        if is_open(c) {
            if level == 0 || num != 0 { return Err(Fallback); }
            level -= 1;
            let want = match c { b'(' => b')', b'[' => b']', b'{' => b'}', _ => b'>' };
            if closing.pop() != Some(want) { return Err(Fallback); }
            if is_close(f[i + 1]) { return Err(Fallback); }
        } else if is_close(c) {
            if num == 0 { num = 1; }
            level += 1;
            if level > counts.len() - 1 { counts.push(0); }
            counts[level] = num.checked_mul(counts[level - 1]).ok_or(Fallback)?;
            num = 0;
            closing.push(c);
        } else if c.is_ascii_digit() {
            let j = i;
            while i > 0 && f[i - 1].is_ascii_digit() { i -= 1; }
            num = std::str::from_utf8(&f[i..=j]).unwrap().parse().map_err(|_| Fallback)?;
            if num == 0 { return Err(Fallback); }
        } else if c.is_ascii_lowercase() {
            // i == 0 is impossible here (first char was validated)
            if !f[i - 1].is_ascii_uppercase() { return Err(Fallback); }
            ele_lower = Some(c);
        } else {
            // upper case
            let mut sym = [c, 0];
            let sym: &str = match ele_lower.take() {
                Some(l) => { sym[1] = l; std::str::from_utf8(&sym[..2]).unwrap() }
                None => std::str::from_utf8(&sym[..1]).unwrap(),
            };
            if num == 0 { num = 1; }
            let e = element_index(sym).ok_or(Fallback)?;
            let j = i;
            let mut k = i;
            while k > 0 && f[k - 1].is_ascii_digit() { k -= 1; }
            let mut iso: u32 = 0;
            if k < j {
                if k > 0 && !is_open(f[k - 1]) {
                    // digits belong to a preceding count, not an isotope
                } else {
                    i = k;
                    let v: u64 = std::str::from_utf8(&f[k..j]).unwrap().parse().map_err(|_| Fallback)?;
                    if !ELEMENTS[e].3.iter().any(|x| x.0 as u64 == v) { return Err(Fallback); }
                    iso = v as u32;
                }
            }
            let number = num.checked_mul(counts[level]).ok_or(Fallback)?;
            match elements.iter_mut().find(|x| x.0 == e) {
                Some((_, item)) => match item.iter_mut().find(|x| x.0 == iso) {
                    Some(x) => x.1 = x.1.checked_add(number).ok_or(Fallback)?,
                    None => item.push((iso, number)),
                },
                None => elements.push((e, vec![(iso, number)])),
            }
            num = 0;
        }
    }
    if num != 0 || level != 0 || elements.is_empty() { return Err(Fallback); }
    Ok(elements)
}

// ---------------------------------------------------------------------------
// derived quantities
// ---------------------------------------------------------------------------

fn iso_of(e: usize, massnumber: u32) -> &'static (u32, f64, f64) {
    ELEMENTS[e].3.iter().find(|x| x.0 == massnumber).unwrap()
}

/// `Formula.mass`
pub fn mass(el: &Elements, charge: i64) -> f64 {
    let mut r = 0.0f64;
    for (e, items) in el {
        for &(mn, count) in items {
            let m = if mn != 0 { iso_of(*e, mn).1 } else { ELEMENTS[*e].1 };
            r += m * count as f64;
        }
    }
    r - ELECTRON_MASS * charge as f64
}

/// `Formula.isotope` -> (mass, abundance, massnumber)
pub fn isotope(el: &Elements, charge: i64) -> (f64, f64, i64) {
    let mut m = -ELECTRON_MASS * charge as f64;
    let mut ab = 1.0f64;
    let mut mnum = 0i64;
    for (e, items) in el {
        for &(mn, count) in items {
            let iso = if mn != 0 {
                iso_of(*e, mn)
            } else {
                let i = iso_of(*e, ELEMENTS[*e].2);
                ab *= powi_py(i.2, count);
                i
            };
            m += iso.1 * count as f64;
            mnum += iso.0 as i64 * count;
        }
    }
    (m, ab, mnum)
}

/// Python's float ** int. CPython computes `x ** n` for float x and int n
/// with C `pow(x, (double)n)`.
fn powi_py(x: f64, n: i64) -> f64 { x.powf(n as f64) }

/// `hill_sorted(symbols)`
pub fn hill_order(el: &Elements) -> Vec<usize> {
    let mut syms: Vec<&str> = el.iter().map(|x| ELEMENTS[x.0].0).collect();
    let mut out = Vec::with_capacity(syms.len());
    if let Some(p) = syms.iter().position(|s| *s == "C") {
        syms.remove(p);
        out.push(element_index("C").unwrap());
        if let Some(p) = syms.iter().position(|s| *s == "H") {
            syms.remove(p);
            out.push(element_index("H").unwrap());
        }
    }
    syms.sort_unstable();
    out.extend(syms.into_iter().map(|s| element_index(s).unwrap()));
    out
}

fn items_of(el: &Elements, e: usize) -> &Vec<(u32, i64)> { &el.iter().find(|x| x.0 == e).unwrap().1 }

/// `from_elements(elements, divisor=, charge=)`
pub fn hill_formula(el: &Elements, divisor: i64, charge: i64) -> String {
    let mut s = String::new();
    for e in hill_order(el) {
        let mut items = items_of(el, e).clone();
        items.sort_by_key(|x| x.0);
        let sym = ELEMENTS[e].0;
        for (mn, count) in items {
            let count = count.div_euclid(divisor);
            match (mn != 0, count == 1) {
                (true, true) => s.push_str(&format!("[{mn}{sym}]")),
                (true, false) => s.push_str(&format!("[{mn}{sym}]{count}")),
                (false, true) => s.push_str(sym),
                (false, false) => s.push_str(&format!("{sym}{count}")),
            }
        }
    }
    join_charge(&s, charge.div_euclid(divisor))
}

/// `Formula.gcd`
pub fn gcd(el: &Elements, charge: i64) -> i64 {
    // reduce(_gcd, set(values)): set iteration order does not change a gcd
    let mut vals: Vec<i64> = el.iter().flat_map(|x| x.1.iter().map(|y| y.1)).collect();
    if charge != 0 { vals.push(charge.abs()); }
    vals.sort_unstable();
    vals.dedup();
    let mut it = vals.into_iter();
    let Some(mut a) = it.next() else { return 1 };
    for mut b in it {
        while b != 0 { let t = a % b; a = b; b = t; }
    }
    a
}

pub fn atoms(el: &Elements) -> i64 { el.iter().map(|x| x.1.iter().map(|y| y.1).sum::<i64>()).sum() }

/// `Formula.composition(isotopic=)` -> (symbol, count, mass, fraction)
pub fn composition(el: &Elements, charge: i64, isotopic: bool) -> Vec<(String, i64, f64, f64)> {
    let total = mass(el, charge);
    let mut out = Vec::new();
    for e in hill_order(el) {
        let items = items_of(el, e);
        let sym = ELEMENTS[e].0;
        if isotopic {
            let mut sorted = items.clone();
            sorted.sort_by_key(|x| x.0);
            for (mn, count) in sorted {
                let (m, s) = if mn != 0 {
                    (iso_of(e, mn).1 * count as f64, format!("{mn}{sym}"))
                } else {
                    (ELEMENTS[e].1 * count as f64, sym.to_string())
                };
                out.push((s, count, m, m / total));
            }
        } else {
            let mut m = 0.0;
            let mut c = 0;
            for &(mn, count) in items {
                c += count;
                m += if mn != 0 { iso_of(e, mn).1 } else { ELEMENTS[e].1 } * count as f64;
            }
            out.push((sym.to_string(), c, m, m / total));
        }
    }
    if charge != 0 {
        let m = -ELECTRON_MASS * charge as f64;
        out.push(("e-".into(), -charge, m, m / total));
    }
    out
}

/// Dense spectrum: entry `i` holds mass number `base + i` (None = absent).
struct Dense { base: i64, v: Vec<Option<(f64, f64)>> }

impl Dense {
    /// One pass of `Formula.spectrum`'s inner loop: sources visited in
    /// descending mass number, then shifts in the given (molmass dict) order;
    /// a target's running weighted-mean mass is updated in that same order.
    fn fold(&self, shifts: &[(i64, f64, f64)], min_fraction: f64, scale_abundance: bool) -> Dense {
        let lo = shifts.iter().map(|s| s.0).min().unwrap();
        let hi = shifts.iter().map(|s| s.0).max().unwrap();
        let base = self.base + lo;
        let mut v: Vec<Option<(f64, f64)>> = vec![None; self.v.len() + (hi - lo) as usize];
        for (i, src) in self.v.iter().enumerate().rev() {
            let Some((m0, f0)) = *src else { continue };
            if f0 < min_fraction { continue; }
            for &(mn, im, ab) in shifts {
                let f = if scale_abundance { f0 * ab } else { f0 };
                let m = m0 + im;
                let slot = &mut v[i + (mn - lo) as usize];
                match slot {
                    Some(s) => { s.0 = (s.1 * s.0 + f * m) / (s.1 + f); s.1 += f; }
                    None => *slot = Some((m, f)),
                }
            }
        }
        // trim empty ends so the arrays stay compact
        let first = v.iter().position(|x| x.is_some()).unwrap_or(v.len());
        let last = v.iter().rposition(|x| x.is_some()).map(|p| p + 1).unwrap_or(first);
        Dense { base: base + first as i64, v: v[first..last].to_vec() }
    }
}

/// `Formula.spectrum(min_fraction=, min_intensity=)` as sorted
/// (mass number, mass, fraction), before the Spectrum container is built.
pub fn spectrum(el: &Elements, charge: i64, min_fraction: f64, min_intensity: Option<f64>) -> Vec<(i64, f64, f64)> {
    if el.is_empty() { return Vec::new(); }
    let mut spec = Dense { base: 0, v: vec![Some((0.0, 1.0))] };
    for (e, items) in el {
        for &(mn, count) in items {
            if mn != 0 {
                let iso = iso_of(*e, mn);
                // specific isotope: abundance 1, shifted by `count` atoms at once
                spec = spec.fold(&[(iso.0 as i64 * count, iso.1 * count as f64, 1.0)], min_fraction, false);
            } else {
                let isos: Vec<(i64, f64, f64)> = ELEMENTS[*e].3.iter().map(|x| (x.0 as i64, x.1, x.2)).collect();
                for _ in 0..count { spec = spec.fold(&isos, min_fraction, true); }
            }
        }
    }
    let mut out: Vec<(i64, f64, f64)> =
        spec.v.iter().enumerate().filter_map(|(i, x)| x.map(|(m, f)| (spec.base + i as i64, m, f))).collect();
    if let Some(mi) = min_intensity {
        if !out.is_empty() {
            let mx = out.iter().map(|v| v.2).fold(f64::NEG_INFINITY, f64::max);
            let norm = 100.0 / mx;
            out.retain(|v| v.2 * norm >= mi);
        }
    }
    if charge != 0 {
        let mc = ELECTRON_MASS * charge as f64;
        for v in out.iter_mut() { v.1 -= mc; }
    }
    out
}

/// Parsed formula: `Formula.__init__` plus `_elements`.
#[derive(Debug, Clone)]
pub struct Formula {
    pub expanded: String,
    pub nocharge: String,
    pub charge: i64,
    pub elements: Elements,
}

pub fn parse(formula: &str, o: &Options, allow_empty: bool) -> R<Formula> {
    let expanded = from_string(formula, o)?;
    let (nocharge, charge) = split_charge(&expanded)?;
    if nocharge.is_empty() && (charge != 0 || !allow_empty) { return Err(Fallback); }
    let elements = parse_elements(&nocharge)?;
    Ok(Formula { expanded, nocharge, charge, elements })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn basics() {
        let f = parse("C8H10N4O2", &Options::default(), true).unwrap();
        assert_eq!(hill_formula(&f.elements, 1, 0), "C8H10N4O2");
        assert!((mass(&f.elements, 0) - 194.1909).abs() < 1e-3);
        assert_eq!(split_charge("[AsO4]3-").unwrap(), ("AsO4".into(), -3));
        assert_eq!(from_string("CuSO4.5H2O", &Options::default()).unwrap(), "CuSO4(H2O)5");
    }
}
