//! Rust port of PyValem 3.1's `Formula` parser (`pyvalem/formula.py`).
//!
//! The pyparsing grammar is replayed as a PEG with the same ordered choice,
//! greedy repetition and no backtracking, then the attribute builder of
//! `Formula._parse_formula` runs on the parse.  Anything upstream treats as an
//! error, plus integer overflow, returns `None` so the caller can hand the
//! formula to PyValem and get its exact exception.
use std::collections::HashMap;

const ELEMENTS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

/// (keyword, slug) in the order of `prefix_tokens`, which is the MatchFirst order.
const PREFIXES: [(&str, &str); 31] = [
    ("(+)", "p"), ("(-)", "m"), ("(±)", "pm"), ("D", "D"), ("L", "L"), ("(R)", "R"),
    ("(S)", "S"), ("(E)", "E"), ("(Z)", "Z"), ("c", "c"), ("l", "l"), ("cis", "cis"),
    ("trans", "trans"), ("s", "syn"), ("a", "anti"), ("Δ", "Delta"), ("Λ", "Lambda"),
    ("α", "alpha"), ("β", "beta"), ("γ", "gamma"), ("n", "n"), ("i", "i"), ("t", "t"),
    ("neo", "neo"), ("sec", "sec"), ("o", "o"), ("m", "m"), ("p", "p"), ("ortho", "ortho"),
    ("meta", "meta"), ("para", "para"),
];

fn latex_prefix(p: &str) -> &str {
    match p {
        "(±)" => r"(\pm)", "Δ" => r"\Delta", "Λ" => r"\Lambda", "α" => r"\alpha",
        "β" => r"\beta", "γ" => r"\gamma", _ => p,
    }
}

/// Mass tables taken from `pyvalem.atom_data` (None = no atomic weight).
#[derive(Default)]
pub struct Tables {
    pub atoms: HashMap<String, Option<f64>>,
    pub isotopes: HashMap<String, Option<f64>>,
}

#[derive(Debug, Clone)]
enum Sym { El(&'static str), Iso(String, &'static str), D, T }

#[derive(Debug, Clone)]
struct Ref { sym: Sym, stoich: String }

#[derive(Debug, Clone)]
struct Moiety {
    bracketed: bool,
    stoich: String,     // stoich (unbracketed) or prestoich (bracketed)
    poststoich: String, // bracketed only
    atoms: Vec<Ref>,
    radical: bool,
    charge: String,
}

struct P<'a> { s: &'a [char] }

fn is_ident(c: char) -> bool { c.is_ascii_alphanumeric() || c == '_' || c == '$' }

impl<'a> P<'a> {
    fn at(&self, i: usize) -> Option<char> { self.s.get(i).copied() }

    fn count(&self, i: usize) -> Option<(usize, String)> {
        match self.at(i) { Some('1'..='9') => {}, _ => return None }
        let mut j = i + 1;
        while matches!(self.at(j), Some('0'..='9')) { j += 1; }
        Some((j, self.s[i..j].iter().collect()))
    }

    fn count_or_x(&self, i: usize) -> Option<(usize, String)> {
        self.count(i).or_else(|| (self.at(i) == Some('x')).then(|| (i + 1, "x".to_string())))
    }

    fn element(&self, i: usize) -> Option<(usize, &'static str)> {
        let a = self.at(i)?;
        if let Some(b) = self.at(i + 1) {
            if let Some(e) = ELEMENTS.iter().find(|e| { let mut c = e.chars(); c.next() == Some(a) && c.next() == Some(b) }) {
                return Some((i + 2, e));
            }
        }
        ELEMENTS.iter().find(|e| e.len() == 1 && e.starts_with(a)).map(|e| (i + 1, *e))
    }

    fn isotope(&self, i: usize) -> Option<(usize, Sym)> {
        if self.at(i) == Some('(') {
            if let Some((j, c)) = self.count(i + 1) {
                if let Some((k, e)) = self.element(j) {
                    if self.at(k) == Some(')') { return Some((k + 1, Sym::Iso(c, e))); }
                }
            }
        }
        match self.at(i) { Some('D') => Some((i + 1, Sym::D)), Some('T') => Some((i + 1, Sym::T)), _ => None }
    }

    fn element_ref(&self, i: usize) -> Option<(usize, Ref)> {
        let (j, sym) = match self.element(i) { Some((j, e)) => (j, Sym::El(e)), None => self.isotope(i)? };
        let (k, stoich) = self.count_or_x(j).unwrap_or((j, "1".into()));
        Some((k, Ref { sym, stoich }))
    }

    fn chemical_formula(&self, mut i: usize) -> Option<(usize, Vec<Ref>)> {
        let mut v = Vec::new();
        while let Some((j, r)) = self.element_ref(i) { v.push(r); i = j; }
        if v.is_empty() { None } else { Some((i, v)) }
    }

    fn radical(&self, i: usize) -> (usize, bool) {
        if self.at(i) == Some('·') { (i + 1, true) } else { (i, false) }
    }

    fn charge(&self, i: usize) -> (usize, String) {
        match self.at(i) {
            Some(c @ ('+' | '-')) => {
                let (j, n) = self.count(i + 1).unwrap_or((i + 1, "1".into()));
                (j, format!("{c}{n}"))
            }
            _ => (i, "0".into()),
        }
    }

    fn charged(&self, i: usize) -> Option<(usize, Moiety)> {
        let (i, stoich) = self.count_or_x(i).unwrap_or((i, "1".into()));
        let (i, atoms) = self.chemical_formula(i)?;
        let (i, radical) = self.radical(i);
        let (i, charge) = self.charge(i);
        Some((i, Moiety { bracketed: false, stoich, poststoich: String::new(), atoms, radical, charge }))
    }

    fn bracketed(&self, i: usize) -> Option<(usize, Moiety)> {
        let (i, pre) = self.count(i).unwrap_or((i, "1".into()));
        if self.at(i) != Some('(') { return None; }
        let (i, atoms) = self.chemical_formula(i + 1)?;
        let (i, radical) = self.radical(i);
        let (i, charge) = self.charge(i);
        if self.at(i) != Some(')') { return None; }
        let (i, post) = self.count_or_x(i + 1).unwrap_or((i + 1, "1".into()));
        Some((i, Moiety { bracketed: true, stoich: pre, poststoich: post, atoms, radical, charge }))
    }

    fn fragment(&self, i: usize) -> Option<(usize, Moiety)> {
        self.charged(i).or_else(|| self.bracketed(i))
    }

    fn keyword(&self, i: usize, kw: &str) -> Option<usize> {
        let n = kw.chars().count();
        if i + n > self.s.len() || !self.s[i..i + n].iter().copied().eq(kw.chars()) { return None; }
        if i > 0 && is_ident(self.s[i - 1]) { return None; }
        if i + n < self.s.len() && is_ident(self.s[i + n]) { return None; }
        Some(i + n)
    }

    fn prefix_token(&self, i: usize) -> Option<(usize, String)> {
        if let Some((mut j, mut t)) = self.count(i) {
            while self.at(j) == Some(',') {
                match self.count(j + 1) { Some((k, c)) => { t.push(','); t.push_str(&c); j = k; } None => break }
            }
            return Some((j, t));
        }
        PREFIXES.iter().find_map(|(kw, _)| self.keyword(i, kw).map(|j| (j, kw.to_string())))
    }

    fn prefix_list(&self) -> Option<(usize, Vec<String>)> {
        let mut i = 0;
        let mut v = Vec::new();
        while let Some((j, t)) = self.prefix_token(i) {
            if self.at(j) != Some('-') { break; }
            v.push(t);
            i = j + 1;
        }
        if v.is_empty() || self.fragment(i).is_none() { None } else { Some((i, v)) }
    }
}

struct Parse { prefix: Option<Vec<String>>, moieties: Vec<(Moiety, bool)>, charge: String }

fn parse_grammar(s: &[char]) -> Option<Parse> {
    let p = P { s };
    let (mut i, prefix) = match p.prefix_list() { Some((i, v)) => (i, Some(v)), None => (0, None) };
    let (j, m) = p.fragment(i)?;
    i = j;
    let mut moieties = vec![(m, false)];
    loop {
        let (k, sep) = if p.at(i) == Some('.') { (i + 1, true) } else { (i, false) };
        match p.fragment(k) { Some((k2, m)) => { moieties.push((m, sep)); i = k2; } None => break }
    }
    let (i, charge) = p.charge(i);
    if i != s.len() { return None; }
    Some(Parse { prefix, moieties, charge })
}

/// Everything `Formula._parse_formula` sets, for the non-special-case path.
#[derive(Debug, Clone, PartialEq)]
pub struct Formula {
    pub formula: String,
    pub html: String,
    pub latex: String,
    pub slug: String,
    pub charge: i64,
    pub natoms: Option<i64>,
    pub rmm: Option<f64>,
    /// (atom_stoich key, stoichiometry, is_isotope) in insertion order.
    pub stoich: Vec<(String, Option<i64>, bool)>,
}

fn num(s: &str) -> Option<Option<i64>> {
    if s == "x" { Some(None) } else { s.parse::<i64>().ok().map(Some) }
}

fn charge_text(c: i64) -> String {
    match c { 0 => String::new(), 1 => "+".into(), -1 => "-".into(),
              _ => format!("{}{}", if c > 0 { '+' } else { '-' }, c.unsigned_abs()) }
}

fn charge_reps(c: i64, html: &mut String, latex: &mut String, slug: &mut String) {
    if c == 0 { return; }
    let n = if c.unsigned_abs() > 1 { c.unsigned_abs().to_string() } else { String::new() };
    let (sign, sl) = if c < 0 { ('-', 'm') } else { ('+', 'p') };
    html.push_str(&format!("<sup>{n}{sign}</sup>"));
    latex.push_str(&format!("^{{{n}{sign}}}"));
    slug.push_str(&format!("_{sl}{n}"));
}

/// Parse `formula` the way `pyvalem.formula.Formula` does, or return None if
/// PyValem has to handle it (special cases, any error, int overflow).
pub fn parse(formula: &str, t: &Tables) -> Option<Formula> {
    if ["++", "--", "+-", "-+"].iter().any(|x| formula.contains(x)) { return None; }
    if matches!(formula, "e" | "hv" | "M" | "hν" | "e-" | "e+") { return None; }
    let chars: Vec<char> = formula.chars().collect();
    let pr = parse_grammar(&chars)?;

    let (mut html, mut latex, mut slug, mut canon) = (String::new(), String::new(), String::new(), String::new());
    if let Some(prefix) = &pr.prefix {
        let numeric: Vec<bool> = prefix.iter().map(|t| t.starts_with(|c: char| c.is_ascii_digit())).collect();
        if numeric.windows(2).any(|w| w[0] && w[1]) { return None; }
        let joined = prefix.join("-");
        html.push_str(&joined.replace('D', r#"<span style="font-size: 80%;">D</span>"#)
            .replace('L', r#"<span style="font-size: 80%;">L</span>"#));
        html.push('-');
        latex.push_str(&prefix.iter().map(|p| latex_prefix(p)).collect::<Vec<_>>().join("-"));
        latex.push('-');
        let slugs: Vec<String> = prefix.iter().map(|p| {
            if p.starts_with(|c: char| c.is_ascii_digit()) { p.replace(',', "_") }
            else { PREFIXES.iter().find(|(k, _)| k == p).unwrap().1.to_string() }
        }).collect();
        slug.push_str(&slugs.join("_"));
        slug.push_str("__");
        canon.push_str(&joined);
        canon.push('-');
    }

    let ms = &pr.moieties;
    if ms[..ms.len() - 1].iter().any(|(m, _)| !m.bracketed && m.charge != "0") { return None; }
    let total_charge: i64 = pr.charge.parse().ok()?;
    if total_charge != 0 && (!ms.last().unwrap().0.bracketed || ms.iter().any(|(m, _)| m.charge != "0")) {
        return None;
    }

    let mut charge_sum: i64 = 0;
    let mut natoms: Option<i64> = Some(0);
    let mut rmm: Option<f64> = Some(0.0);
    let mut stoichs: Vec<(String, Option<i64>, bool)> = Vec::new();
    let n = ms.len();
    for (i, (m, sep)) in ms.iter().enumerate() {
        if *sep { html.push_str("&#183;"); latex.push_str(r"\cdot "); canon.push('.'); }
        let stoich: Option<i64>;
        let mut poststoich: Option<i64> = None;
        if m.bracketed {
            let pre: i64 = m.stoich.parse().ok()?;
            if pre > 1 { for s in [&mut slug, &mut html, &mut latex, &mut canon] { s.push_str(&m.stoich); } }
            html.push('('); latex.push('('); slug.push_str("_l_"); canon.push('(');
            poststoich = num(&m.poststoich)?;
            stoich = match poststoich { None => None, Some(p) => Some(pre.checked_mul(p)?) };
        } else {
            stoich = num(&m.stoich)?;
            if stoich.map_or(true, |s| s > 1) {
                for s in [&mut slug, &mut html, &mut latex, &mut canon] { s.push_str(&m.stoich); }
            }
        }
        let charge: i64 = m.charge.parse().ok()?;
        if charge != 0 {
            charge_sum = charge_sum.checked_add(charge.checked_mul(stoich?)?)?;
        }
        for r in &m.atoms {
            let (key, mass_number, el) = match &r.sym {
                Sym::El(e) => { canon.push_str(e); ((*e).to_string(), None, *e) }
                Sym::Iso(c, e) => { canon.push_str(&format!("({c}{e})")); (format!("{c}{e}"), Some(c.as_str()), *e) }
                Sym::D => { canon.push('D'); ("2H".into(), Some("2"), "H") }
                Sym::T => { canon.push('T'); ("3H".into(), Some("3"), "H") }
            };
            let mass = if let Some(a) = mass_number {
                let a: u64 = a.parse().ok()?; // "%d" of int(...)
                let key2 = format!("{a}{el}");
                html.push_str(&format!("<sup>{a}</sup>{el}"));
                latex.push_str(&format!("{{}}^{{{a}}}\\mathrm{{{el}}}"));
                slug.push('-'); slug.push_str(&key2);
                *t.isotopes.get(&key2)?
            } else {
                html.push_str(el);
                latex.push_str(&format!("\\mathrm{{{el}}}"));
                slug.push_str(el);
                *t.atoms.get(el)?
            };
            let count = num(&r.stoich)?;
            let total = match (count, stoich) {
                (Some(c), Some(s)) => {
                    let tot = c.checked_mul(s)?;
                    if let Some(na) = natoms { natoms = Some(na.checked_add(tot)?); }
                    if let Some(rm) = rmm { rmm = mass.map(|ma| rm + ma * tot as f64); }
                    Some(tot)
                }
                _ => { natoms = None; rmm = None; None }
            };
            let iso = mass_number.is_some();
            let idx = match stoichs.iter().position(|(k, _, _)| *k == key) {
                Some(p) => p,
                None => { stoichs.push((key, Some(0), iso)); stoichs.len() - 1 }
            };
            let e = &mut stoichs[idx].1;
            *e = match (total, *e) { (Some(a), Some(b)) => Some(b.checked_add(a)?), _ => None };
            if r.stoich != "1" {
                html.push_str(&format!("<sub>{}</sub>", r.stoich));
                latex.push_str(&format!("_{{{}}}", r.stoich));
                slug.push_str(&r.stoich);
                canon.push_str(&r.stoich);
            }
        }
        if m.radical { html.push_str("&#183;"); latex.push_str(r"\cdot"); canon.push('·'); }
        charge_reps(charge, &mut html, &mut latex, &mut slug);
        canon.push_str(&charge_text(charge));
        if m.bracketed {
            html.push(')'); latex.push(')'); slug.push_str("_r_"); canon.push(')');
            if poststoich.map_or(true, |p| p > 1) {
                let s = poststoich.map_or("x".to_string(), |p| p.to_string());
                html.push_str(&format!("<sub>{s}</sub>"));
                latex.push_str(&format!("_{{{s}}}"));
                slug.push_str(&s);
                canon.push_str(&s);
            }
        }
        if m.radical { slug.push_str("_dot"); }
        if i != n - 1 { slug.push('-'); }
    }
    if total_charge != 0 {
        charge_sum = total_charge;
        charge_reps(total_charge, &mut html, &mut latex, &mut slug);
        canon.push_str(&charge_text(total_charge));
    }
    Some(Formula {
        formula: canon, html, latex,
        slug: slug.trim_start_matches('-').to_string(),
        charge: charge_sum, natoms, rmm, stoich: stoichs,
    })
}
