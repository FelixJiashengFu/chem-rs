//! Turning beam outputs into candidates.
//!
//! The adapters answer with a Python list literal such as
//! `[['oxide'], ['Fe2O3', 'La2O3', 'SrCO3']]`. [`parse_output`] reads the
//! first bracketed literal in the text (lists or tuples of quoted strings,
//! with Python string escapes). Output cut off by the token limit is closed
//! and kept with `repaired = true` rather than thrown away, so the caller
//! decides. [`validate`] then checks a candidate against the vocabularies
//! and the formula grammar.
use crate::formula::Composition;
use crate::group::GROUPS;
use crate::ptype::TYPE_ORDER;

#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Str(String),
    List(Vec<Value>),
}

impl Value {
    /// Python `str()` of the value (lists use `repr` of their items).
    pub fn to_py_str(&self) -> String {
        match self {
            Value::Str(s) => s.clone(),
            Value::List(_) => self.to_py_repr(),
        }
    }
    fn to_py_repr(&self) -> String {
        match self {
            Value::Str(s) => crate::prompt::py_repr(s),
            Value::List(v) => format!("[{}]", v.iter().map(|x| x.to_py_repr()).collect::<Vec<_>>().join(", ")),
        }
    }
    /// The value as a flat list of strings: a list's items (each stringified),
    /// or a string that itself holds a list literal, parsed.
    pub fn as_str_list(&self) -> Vec<String> {
        match self {
            Value::List(v) => v.iter().map(|x| x.to_py_str()).collect(),
            Value::Str(s) => parse_slot(s),
        }
    }
}

struct P<'a> {
    c: &'a [char],
    i: usize,
    repaired: bool,
}

impl P<'_> {
    fn ws(&mut self) {
        while self.i < self.c.len() && self.c[self.i].is_whitespace() {
            self.i += 1;
        }
    }
    fn string(&mut self) -> Option<String> {
        let q = self.c[self.i];
        self.i += 1;
        let mut s = String::new();
        while self.i < self.c.len() {
            let ch = self.c[self.i];
            if ch == q {
                self.i += 1;
                return Some(s);
            }
            if ch == '\\' && self.i + 1 < self.c.len() {
                let e = self.c[self.i + 1];
                self.i += 2;
                match e {
                    'n' => s.push('\n'),
                    't' => s.push('\t'),
                    'r' => s.push('\r'),
                    '\\' | '\'' | '"' => s.push(e),
                    'x' | 'u' | 'U' => {
                        let n = match e { 'x' => 2, 'u' => 4, _ => 8 };
                        let hex: String = self.c[self.i..(self.i + n).min(self.c.len())].iter().collect();
                        match u32::from_str_radix(&hex, 16).ok().and_then(char::from_u32) {
                            Some(cp) if hex.len() == n => {
                                s.push(cp);
                                self.i += n;
                            }
                            _ => return None,
                        }
                    }
                    '\n' => {}
                    other => {
                        s.push('\\');
                        s.push(other);
                    }
                }
                continue;
            }
            if ch == '\n' {
                return None; // unterminated single-line string
            }
            s.push(ch);
            self.i += 1;
        }
        self.repaired = true; // cut off inside a string
        None
    }
    fn list(&mut self) -> Option<Vec<Value>> {
        let close = if self.c[self.i] == '[' { ']' } else { ')' };
        self.i += 1;
        let mut items = Vec::new();
        loop {
            self.ws();
            if self.i >= self.c.len() {
                self.repaired = true;
                return Some(items);
            }
            let ch = self.c[self.i];
            if ch == close {
                self.i += 1;
                return Some(items);
            }
            match ch {
                '[' | '(' => items.push(Value::List(self.list()?)),
                '\'' | '"' => match self.string() {
                    Some(s) => items.push(Value::Str(s)),
                    None if self.repaired => return Some(items),
                    None => return None,
                },
                _ => {
                    // bare token (a number, or a formula the model forgot to quote)
                    let st = self.i;
                    while self.i < self.c.len() && !matches!(self.c[self.i], ',' | ']' | ')' | '[' | '(' | '\n') {
                        self.i += 1;
                    }
                    let t: String = self.c[st..self.i].iter().collect::<String>().trim().to_string();
                    if t.is_empty() {
                        return None;
                    }
                    items.push(Value::Str(t));
                }
            }
            self.ws();
            if self.i >= self.c.len() {
                self.repaired = true;
                return Some(items);
            }
            match self.c[self.i] {
                ',' => self.i += 1,
                c if c == close => {}
                _ => return None,
            }
        }
    }
}

/// Parsed model output: top-level items and whether it had to be closed.
#[derive(Debug, Clone, PartialEq)]
pub struct Parsed {
    pub items: Vec<Value>,
    pub repaired: bool,
}

/// Parse the first list literal in `text`.
pub fn parse_output(text: &str) -> Option<Parsed> {
    let c: Vec<char> = text.chars().collect();
    let start = c.iter().position(|&x| x == '[')?;
    let mut p = P { c: &c, i: start, repaired: false };
    let items = p.list()?;
    Some(Parsed { items, repaired: p.repaired })
}

/// A slot such as `"['oxide']"`: its strings, or empty if it is not a list
/// literal (the behaviour of the paper's `_parse_list_of_str`).
pub fn parse_slot(s: &str) -> Vec<String> {
    let t = s.trim();
    if !t.starts_with('[') {
        return Vec::new();
    }
    match parse_output(t) {
        Some(p) if !p.repaired => p.items.iter().map(|v| v.to_py_str()).collect(),
        _ => Vec::new(),
    }
}

/// Canonical operation name, using the aliases the paper's scorer accepts.
pub fn normalize_operation(op: &str) -> String {
    let k = op.trim().to_lowercase();
    let canon = match k.as_str() {
        "heating" | "heated" | "heat" | "firing" | "calcination" => "heating",
        "sintering" | "sinter" => "sintering",
        "annealing" | "anneal" => "annealing",
        "mixing" | "mix" => "mixing",
        "shaping" | "shape" | "pressing" => "shaping",
        "quenching" | "quench" => "quenching",
        "drying" | "dry" => "drying",
        _ => return k,
    };
    canon.to_string()
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Candidate {
    pub group: String,
    pub precursor_types: Vec<String>,
    pub precursors: Vec<String>,
    pub operations: Vec<String>,
    /// problems found; empty means the candidate is well formed
    pub issues: Vec<String>,
}

/// Interpret parsed items as a PP (`[group, precursors]`) or SOP
/// (`[group, types, precursors, operations]`) candidate and check it.
pub fn validate(items: &[Value], sop: bool) -> Candidate {
    let mut c = Candidate::default();
    let want = if sop { 4 } else { 2 };
    if items.len() != want {
        c.issues.push(format!("expected {want} slots, got {}", items.len()));
    }
    let slot = |i: usize| items.get(i).map(|v| v.as_str_list()).unwrap_or_default();
    let g = slot(0);
    c.group = g.first().cloned().unwrap_or_default();
    if g.len() != 1 || !GROUPS.contains(&c.group.as_str()) {
        c.issues.push(format!("invalid material group {g:?}"));
    }
    c.precursors = slot(if sop { 2 } else { 1 });
    if c.precursors.is_empty() || c.precursors.len() > 12 {
        c.issues.push(format!("{} precursors", c.precursors.len()));
    }
    for p in &c.precursors {
        if let Err(e) = Composition::parse(p) {
            c.issues.push(format!("precursor {p:?}: {e}"));
        }
    }
    if sop {
        c.precursor_types = slot(1);
        for t in &c.precursor_types {
            if !TYPE_ORDER.contains(&t.as_str()) {
                c.issues.push(format!("unknown precursor type {t:?}"));
            }
        }
        c.operations = slot(3).iter().map(|o| normalize_operation(o)).collect();
        if c.operations.is_empty() {
            c.issues.push("no operations".into());
        }
        for o in &c.operations {
            if !crate::prompt::OPERATIONS.contains(&o.as_str()) {
                c.issues.push(format!("unknown operation {o:?}"));
            }
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parse() {
        let p = parse_output("[['phosphate'], ['NH4H2PO4', 'Sm2O3', 'SrCO3']]").unwrap();
        assert!(!p.repaired);
        let c = validate(&p.items, false);
        assert!(c.issues.is_empty(), "{:?}", c.issues);
        assert_eq!(c.precursors, vec!["NH4H2PO4", "Sm2O3", "SrCO3"]);
        let t = parse_output("[['oxide'], ['La2O3', 'Mn").unwrap();
        assert!(t.repaired);
        assert_eq!(parse_slot("['a', 'b']"), vec!["a", "b"]);
        assert_eq!(parse_slot("abc"), Vec::<String>::new());
        let s = parse_output("noise [['oxide'], ['carbonate'], ['SrCO3', 'TiO2'], ['mixing', 'Heat']] tail").unwrap();
        let c = validate(&s.items, true);
        assert_eq!(c.operations, vec!["mixing", "heating"]);
        assert!(c.issues.is_empty());
    }
}
