//! Rust port of `chemlib.parse.parse_formula` (chemlib 2.2.4), quirks included.
//!
//! Upstream runs two regexes with `re.finditer`:
//! `\((.*?)\)(\d*)` (each bracket group is parsed recursively, multiplied and
//! merged with `dict.update`, so it *overwrites*), then
//! `(\(?)([A-Z][a-z]?)(\d*)(\)?)` (matches touching a bracket are skipped,
//! the rest are added). Only ASCII input is handled here; non-ASCII strings
//! (Unicode `\d`, `.` vs newline subtleties beyond `\n`) return None.

/// Ordered element counts (Python dict insertion order).
pub type Counts = Vec<(String, u64)>;

fn upsert_set(d: &mut Counts, k: &str, v: u64) {
    match d.iter_mut().find(|(x, _)| x == k) { Some(e) => e.1 = v, None => d.push((k.to_string(), v)) }
}

fn digits(b: &[u8], mut i: usize) -> usize {
    while i < b.len() && b[i].is_ascii_digit() { i += 1; }
    i
}

fn int(s: &[u8]) -> Option<u64> {
    if s.is_empty() { return Some(1); }
    std::str::from_utf8(s).ok()?.parse().ok()
}

pub fn parse_formula(formula: &str) -> Option<Counts> {
    if !formula.is_ascii() { return None; }
    let b = formula.as_bytes();
    let mut d: Counts = Vec::new();
    // PARENS
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'(' {
            // lazy .*? up to the first ')' ; '.' does not match '\n'
            let mut j = i + 1;
            while j < b.len() && b[j] != b')' && b[j] != b'\n' { j += 1; }
            if j < b.len() && b[j] == b')' {
                let inner = &formula[i + 1..j];
                let k = digits(b, j + 1);
                let mul = int(&b[j + 1..k])?;
                let mut p = parse_formula(inner)?;
                for e in p.iter_mut() { e.1 = e.1.checked_mul(mul)?; }
                for (s, v) in p { upsert_set(&mut d, &s, v); }
                i = k;
                continue;
            }
        }
        i += 1;
    }
    // REST
    let mut i = 0;
    while i < b.len() {
        let left = b[i] == b'(';
        let s = if left { i + 1 } else { i };
        if s < b.len() && b[s].is_ascii_uppercase() {
            let mut e = s + 1;
            if e < b.len() && b[e].is_ascii_lowercase() { e += 1; }
            let k = digits(b, e);
            let right = k < b.len() && b[k] == b')';
            let end = if right { k + 1 } else { k };
            if !left && !right {
                let sym = &formula[s..e];
                let m = int(&b[e..k])?;
                match d.iter_mut().find(|(x, _)| x == sym) {
                    Some(x) => x.1 = x.1.checked_add(m)?,
                    None => d.push((sym.to_string(), m)),
                }
            }
            i = end;
            continue;
        }
        i += 1;
    }
    Some(d)
}
