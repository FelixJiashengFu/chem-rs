//! Rust port of the parsing pipeline of `chemformula.ChemFormula`
//! (chemformula 1.5.1, MIT, Axel Müller): `_clean_up_formula`,
//! `_check_formula`, `_resolve_brackets` and the `element` property.
//! Each regular expression is replaced by an equivalent hand-written scan.
//! `None` means: let chemformula handle this input (errors, non-ASCII,
//! counts beyond 64 bits).

pub struct Parsed {
    pub clean: String,
    pub resolved: String,
    /// element counts in first-occurrence order (dict insertion order)
    pub elements: Vec<(String, i64)>,
}

fn is_py_space(c: u8) -> bool { matches!(c, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c | 0x1c..=0x1f) }

/// `_clean_up_formula`
pub fn clean_up(formula: &str) -> String {
    let mut f = String::with_capacity(formula.len() + 4);
    f.push('(');
    for c in formula.chars() {
        match c {
            '{' | '[' | '(' => f.push('('),
            ')' | ']' | '}' => f.push(')'),
            '.' | '*' => {}
            c if c.is_ascii() && is_py_space(c as u8) => {}
            c => f.push(c),
        }
    }
    f.push_str(")1");
    // re.sub(r"\)(\D)", r")1\g<1>", f): non-overlapping, left to right
    let b = f.as_bytes();
    let mut out = String::with_capacity(f.len() + 8);
    let mut i = 0;
    while i < b.len() {
        if b[i] == b')' && i + 1 < b.len() && !b[i + 1].is_ascii_digit() {
            out.push_str(")1");
            out.push(b[i + 1] as char);
            i += 2;
        } else {
            out.push(b[i] as char);
            i += 1;
        }
    }
    out
}

/// `_check_formula`: true if chemformula accepts the bracket structure.
pub fn check(f: &str) -> bool {
    let mut level = 0i64;
    for c in f.bytes() {
        if c == b'(' { level += 1; }
        if c == b')' {
            level -= 1;
            if level < 0 { return false; }
        }
    }
    level == 0 && !f.as_bytes().windows(2).any(|w| w[0].is_ascii_lowercase() && w[1].is_ascii_lowercase())
}

/// findall(r"[A-Z]{1}[a-z]{0,1}\d*" or r"...\d+") over `s`: (symbol, digits)
fn element_tokens(s: &str, need_digits: bool) -> Vec<(&str, &str)> {
    let b = s.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b[i].is_ascii_uppercase() {
            let mut j = i + 1;
            if j < b.len() && b[j].is_ascii_lowercase() { j += 1; }
            let mut k = j;
            while k < b.len() && b[k].is_ascii_digit() { k += 1; }
            if !need_digits || k > j {
                out.push((&s[i..j], &s[j..k]));
                i = k;
                continue;
            }
            // `[a-z]{0,1}` may give the lower-case letter back: "Ab1" fails
            // with the letter, and without it "A" is not followed by a digit either
        }
        i += 1;
    }
    out
}

/// `_resolve_brackets`
pub fn resolve(mut f: String) -> Option<String> {
    while f.contains('(') {
        // leftmost  \(([A-Za-z0-9]*)\)(\d+)
        let b = f.as_bytes();
        let mut found = None;
        for (p, &c) in b.iter().enumerate() {
            if c != b'(' { continue; }
            let mut q = p + 1;
            while q < b.len() && b[q].is_ascii_alphanumeric() { q += 1; }
            if q < b.len() && b[q] == b')' {
                let mut r = q + 1;
                while r < b.len() && b[r].is_ascii_digit() { r += 1; }
                if r > q + 1 { found = Some((p, q, r)); break; }
            }
        }
        let (p, q, r) = found?; // upstream: assertion error
        let mult: i64 = f[q + 1..r].parse().ok()?;
        let mut res = String::new();
        for (sym, d) in element_tokens(&f[p + 1..q], false) {
            let n: i64 = if d.is_empty() { 1 } else { d.parse().ok()? };
            res.push_str(sym);
            res.push_str(&n.checked_mul(mult)?.to_string());
        }
        f = format!("{}{}{}", &f[..p], res, &f[r..]);
    }
    Some(f)
}

/// `ChemFormula.element` on a resolved formula.
pub fn elements(resolved: &str) -> Option<Vec<(String, i64)>> {
    let mut out: Vec<(String, i64)> = Vec::new();
    for (sym, d) in element_tokens(resolved, true) {
        let n: i64 = d.parse().ok()?;
        match out.iter_mut().find(|x| x.0 == sym) {
            Some(x) => x.1 = x.1.checked_add(n)?,
            None => out.push((sym.to_string(), n)),
        }
    }
    Some(out)
}

pub fn parse(formula: &str) -> Option<Parsed> {
    if !formula.is_ascii() { return None; }
    let clean = clean_up(formula);
    if !check(&clean) { return None; }
    let resolved = resolve(clean.clone())?;
    let elements = elements(&resolved)?;
    Some(Parsed { clean, resolved, elements })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn basic() {
        let p = parse("(NH4)2SO4").unwrap();
        assert_eq!(p.elements, vec![("N".into(), 2), ("H".into(), 8), ("S".into(), 1), ("O".into(), 4)]);
        assert_eq!(clean_up("A)))H"), "(A)1))1H)1");
    }
}
