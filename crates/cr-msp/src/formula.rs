//! Chemical formulas with pymatgen's grammar.
//!
//! [`parse_sym_amounts`] follows `pymatgen.core.Composition._parse_formula`
//! (pymatgen 2026.10): `@` is dropped, `[]{}` become `()`, the innermost
//! leftmost bracket group is expanded repeatedly, then element tokens
//! `[A-Z][a-z]*` with optional amounts `[-*.e0-9]*` are summed in order of
//! first appearance. [`Composition`] then keeps real elements only (D and T
//! fold into H, by assignment, as pymatgen does) and drops amounts below
//! 1e-8. pymatgen also accepts "dummy species" such as `Q` or `M2O3`; here
//! those are errors, so a model that invents an element fails validation.
//!
//! [`reduced_key`] is the scoring key. Two formulas share a key exactly when
//! pymatgen gives them the same `reduced_formula`: integer compositions are
//! divided by their gcd, non-integer ones keep their amounts rounded to 8
//! decimals. Formulas that do not parse fall back to their stripped text, as
//! the paper's `standardize_formula` does.

pub const ELEMENTS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",
    "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce",
    "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir",
    "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm",
    "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc",
    "Lv", "Ts", "Og",
];

pub const AMOUNT_TOLERANCE: f64 = 1e-8;

/// Atomic number (1-based) of a symbol, D and T counted as hydrogen.
pub fn atomic_number(sym: &str) -> Option<usize> {
    if sym == "D" || sym == "T" {
        return Some(1);
    }
    ELEMENTS.iter().position(|e| *e == sym).map(|i| i + 1)
}

pub fn symbol(z: usize) -> &'static str { ELEMENTS[z - 1] }

#[derive(Debug, Clone, PartialEq)]
pub enum FormulaError {
    Empty,
    Syntax(String),
    BadAmount(String),
    UnknownElement(String),
    Negative,
}

impl std::fmt::Display for FormulaError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FormulaError::Empty => write!(f, "empty or numeric-only formula"),
            FormulaError::Syntax(s) => write!(f, "{s} is an invalid formula"),
            FormulaError::BadAmount(s) => write!(f, "invalid amount {s:?}"),
            FormulaError::UnknownElement(s) => write!(f, "unknown element {s:?}"),
            FormulaError::Negative => write!(f, "negative amount"),
        }
    }
}

/// Python's `str.isspace` for the characters a formula can hold.
fn py_space(c: char) -> bool {
    c.is_whitespace() || matches!(c, '\u{1c}'..='\u{1f}')
}

/// Python `float()` restricted to the characters pymatgen's amount group can
/// capture (`-`, `*`, `.`, `e`, digits). Returns `None` where Python raises.
fn py_float(s: &str) -> Option<f64> {
    let b = s.as_bytes();
    let mut i = 0;
    if i < b.len() && b[i] == b'-' {
        i += 1;
    }
    let int_start = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let n_int = i - int_start;
    let mut n_frac = 0;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let fs = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        n_frac = i - fs;
    }
    if n_int + n_frac == 0 {
        return None;
    }
    if i < b.len() && b[i] == b'e' {
        i += 1;
        if i < b.len() && b[i] == b'-' {
            i += 1;
        }
        let es = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == es {
            return None;
        }
    }
    if i != b.len() {
        return None;
    }
    // Rust's parser accepts "1.", ".5" and "1.e3"; normalise to be safe.
    let mut t = String::with_capacity(s.len() + 2);
    let mut prev = '\0';
    for c in s.chars() {
        if c == '.' && !prev.is_ascii_digit() {
            t.push('0');
        }
        if c == 'e' && prev == '.' {
            t.push('0');
        }
        t.push(c);
        prev = c;
    }
    if prev == '.' {
        t.push('0');
    }
    t.parse::<f64>().ok()
}

/// One pass of pymatgen's `get_sym_dict`: element tokens summed in order.
fn sym_dict(form: &str, factor: f64) -> Result<Vec<(String, f64)>, FormulaError> {
    let chars: Vec<char> = form.chars().collect();
    let mut out: Vec<(String, f64)> = Vec::new();
    let mut leftover_bad = false;
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        if c.is_ascii_uppercase() {
            let mut j = i + 1;
            while j < chars.len() && chars[j].is_ascii_lowercase() {
                j += 1;
            }
            let el: String = chars[i..j].iter().collect();
            let mut k = j;
            while k < chars.len() && py_space(chars[k]) {
                k += 1;
            }
            let a0 = k;
            while k < chars.len() && matches!(chars[k], '-' | '*' | '.' | 'e' | '0'..='9') {
                k += 1;
            }
            let amt_s: String = chars[a0..k].iter().collect();
            let amt = if amt_s.is_empty() {
                1.0
            } else {
                py_float(&amt_s).ok_or(FormulaError::BadAmount(amt_s))?
            };
            let v = amt * factor;
            match out.iter_mut().find(|(e, _)| *e == el) {
                Some(slot) => slot.1 += v,
                None => out.push((el, v)),
            }
            i = k;
        } else {
            if !py_space(c) {
                leftover_bad = true;
            }
            i += 1;
        }
    }
    if leftover_bad {
        return Err(FormulaError::Syntax(form.to_string()));
    }
    Ok(out)
}

/// Shortest round-trip text of a float, in a form the amount grammar
/// re-reads to the same value. `None` where Python's `repr` would produce
/// text pymatgen cannot re-read (`1e+16` and up, `inf`, `nan`).
fn amount_text(v: f64) -> Option<String> {
    if !v.is_finite() || v.abs() >= 1e16 {
        return None;
    }
    Some(format!("{v:?}"))
}

/// pymatgen's `_parse_formula`: symbol → amount in first-appearance order.
/// Symbols are not checked against the periodic table here.
pub fn parse_sym_amounts(formula: &str) -> Result<Vec<(String, f64)>, FormulaError> {
    if formula.chars().all(|c| py_space(c) || c.is_ascii_digit() || matches!(c, '.' | '*' | '/')) {
        return Err(FormulaError::Empty);
    }
    let mut f: String = formula
        .chars()
        .filter(|&c| c != '@')
        .map(|c| match c {
            '[' | '{' => '(',
            ']' | '}' => ')',
            c => c,
        })
        .collect();
    loop {
        // leftmost "(" whose content up to the next ")" holds no "(" and is non-empty
        let chars: Vec<char> = f.chars().collect();
        let mut found = None;
        let mut i = 0;
        while i < chars.len() {
            if chars[i] == '(' {
                let mut j = i + 1;
                while j < chars.len() && chars[j] != '(' && chars[j] != ')' {
                    j += 1;
                }
                if j < chars.len() && chars[j] == ')' && j > i + 1 {
                    found = Some((i, j));
                    break;
                }
            }
            i += 1;
        }
        let Some((open, close)) = found else { break };
        let mut k = close + 1;
        while k < chars.len() && py_space(chars[k]) {
            k += 1;
        }
        let a0 = k;
        while k < chars.len() && matches!(chars[k], '.' | 'e' | '0'..='9') {
            k += 1;
        }
        let amt_s: String = chars[a0..k].iter().collect();
        let factor = if amt_s.is_empty() { 1.0 } else { py_float(&amt_s).ok_or(FormulaError::BadAmount(amt_s))? };
        let inner: String = chars[open + 1..close].iter().collect();
        let unit = sym_dict(&inner, factor)?;
        let mut expanded = String::new();
        for (el, amt) in &unit {
            expanded.push_str(el);
            expanded.push_str(&amount_text(*amt).ok_or(FormulaError::BadAmount(format!("{amt}")))?);
        }
        let head: String = chars[..open].iter().collect();
        let tail: String = chars[k..].iter().collect();
        f = format!("{head}{expanded}{tail}");
    }
    sym_dict(&f, 1.0)
}

/// A parsed formula: real elements with positive amounts, in pymatgen's order.
#[derive(Debug, Clone, PartialEq)]
pub struct Composition {
    /// (atomic number, amount); D and T are stored as hydrogen (Z = 1)
    pub items: Vec<(usize, f64)>,
}

impl Composition {
    pub fn parse(formula: &str) -> Result<Composition, FormulaError> {
        let raw = parse_sym_amounts(formula)?;
        let mut items: Vec<(usize, f64)> = Vec::with_capacity(raw.len());
        for (sym, val) in raw {
            let z = atomic_number(&sym).ok_or(FormulaError::UnknownElement(sym))?;
            if val < -AMOUNT_TOLERANCE {
                return Err(FormulaError::Negative);
            }
            if val.abs() >= AMOUNT_TOLERANCE {
                // dict assignment: a later D/T/H entry overwrites, keeping position
                match items.iter_mut().find(|(e, _)| *e == z) {
                    Some(slot) => slot.1 = val,
                    None => items.push((z, val)),
                }
            }
        }
        Ok(Composition { items })
    }

    pub fn amount(&self, z: usize) -> f64 {
        self.items.iter().find(|(e, _)| *e == z).map_or(0.0, |x| x.1)
    }

    /// Atomic numbers, sorted.
    pub fn elements(&self) -> Vec<usize> {
        let mut v: Vec<usize> = self.items.iter().map(|x| x.0).collect();
        v.sort_unstable();
        v
    }

    /// Sorted element symbols joined by "-", e.g. "La-Mn-O-Sr".
    pub fn chemical_system(&self) -> String {
        let mut s: Vec<&str> = self.items.iter().map(|x| symbol(x.0)).collect();
        s.sort_unstable();
        s.join("-")
    }

    /// Atomic fractions as (Z, fraction), sorted by Z.
    pub fn fractions(&self) -> Vec<(usize, f64)> {
        let total: f64 = self.items.iter().map(|x| x.1.abs()).sum();
        let mut v: Vec<(usize, f64)> = self.items.iter().map(|&(z, a)| (z, a / total)).collect();
        v.sort_unstable_by_key(|x| x.0);
        v
    }

    /// Canonical key with pymatgen `reduced_formula` equality semantics.
    pub fn reduced_key(&self) -> String {
        let all_int = self.items.iter().all(|&(_, v)| (v - py_round(v)).abs() < AMOUNT_TOLERANCE);
        let mut items: Vec<(&str, f64)> = self.items.iter().map(|&(z, v)| (symbol(z), v)).collect();
        items.sort_unstable_by(|a, b| a.0.cmp(b.0));
        let mut out = String::new();
        if all_int {
            let ints: Vec<i64> = items.iter().map(|x| py_round(x.1) as i64).collect();
            let g = ints.iter().fold(0i64, |acc, &n| gcd(acc, n.abs())).max(1);
            for ((sym, _), n) in items.iter().zip(&ints) {
                out.push_str(sym);
                out.push_str(&(n / g).to_string());
            }
        } else {
            out.push('~');
            for (sym, v) in items {
                out.push_str(sym);
                if (v - v.trunc()).abs() < AMOUNT_TOLERANCE {
                    out.push_str(&(v.trunc() as i64).to_string());
                } else {
                    out.push_str(&format!("{:?}", round8(v)));
                }
            }
        }
        out
    }
}

/// Python's `round(x)` (half to even) for finite x.
pub fn py_round(x: f64) -> f64 {
    let r = x.round();
    if (x - x.trunc()).abs() == 0.5 { 2.0 * (x / 2.0).round() } else { r }
}

/// Python's `round(x, 8)`: correctly rounded to 8 decimals.
fn round8(x: f64) -> f64 { format!("{x:.8}").parse::<f64>().unwrap_or(x) }

fn gcd(a: i64, b: i64) -> i64 { if b == 0 { a } else { gcd(b, a % b) } }

/// Scoring key for one formula: [`Composition::reduced_key`], or the
/// stripped text marked as raw when the formula does not parse.
pub fn reduced_key(formula: &str) -> String {
    let t = formula.trim_matches(py_space);
    match Composition::parse(t) {
        Ok(c) => c.reduced_key(),
        Err(_) => format!("\u{0}raw:{t}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basic() {
        assert_eq!(reduced_key("Sr3Sm(PO4)3"), reduced_key("Sr6Sm2P6O24"));
        assert_ne!(reduced_key("La0.5Sr0.5MnO3"), reduced_key("LaSrMn2O6"));
        assert_eq!(reduced_key("La0.5Sr0.5MnO3"), reduced_key("Sr0.5La0.5O3Mn"));
        assert_eq!(reduced_key("D2O"), reduced_key("H2O"));
        assert!(Composition::parse("Samarium2O3").is_err());
        assert!(Composition::parse("CaCl2·2H2O").is_err());
        assert!(Composition::parse("123").is_err());
        let c = Composition::parse("Ca(OH)2").unwrap();
        assert_eq!(c.items, vec![(20, 1.0), (8, 2.0), (1, 2.0)]);
    }
}
