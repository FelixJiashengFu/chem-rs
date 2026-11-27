//! Rust port of the compound grammar in `periodictable.formulas.formula_grammar`
//! (periodictable 2.1.0, public domain; grammar written for pyparsing 3).
//!
//! The parser reproduces pyparsing's semantics step for step: tokens skip the
//! default whitespace `" \n\t\r"` before matching, `White()` and `~White()`
//! look at the raw position, `|` is ordered choice without backtracking into
//! a choice once it has matched, and `Optional`/`ZeroOrMore` restore the
//! position on failure. Only the "compound" branch (elements, isotopes,
//! ions, counts, groups, `+`/space separators, `@density`) is ported; when it
//! does not consume the whole string, the caller falls back to periodictable
//! (mixtures by weight/volume/layer/mass, FASTA sequences, unicode
//! subscripts and every error path).

/// A count token: Python int or float.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Num {
    Int(i64),
    Float(f64),
}

impl Num {
    fn is_one(&self) -> bool {
        match *self { Num::Int(i) => i == 1, Num::Float(f) => f == 1.0 }
    }
}

/// One token of the parsed structure (the shape of pyparsing's results).
#[derive(Debug, Clone, PartialEq)]
pub enum Tok {
    /// (count, element[isotope].ion[ion])
    Atom { count: Num, sym: String, iso: u64, ion: i64 },
    /// (count, (fragment ...))
    Group { count: Num, items: Vec<Tok> },
}

#[derive(Debug, Clone, PartialEq)]
pub struct Parsed {
    pub tokens: Vec<Tok>,
    /// (value, 'n' or 'i') from "@density"
    pub density: Option<(Num, u8)>,
    /// Every symbol the grammar looked up, and every (symbol, isotope, ion)
    /// it built, in order, including ones on branches that were later
    /// abandoned: periodictable raises on an unknown one as soon as it is
    /// seen, so the caller must validate all of them.
    pub lookups: Vec<(String, u64, i64)>,
}

struct P<'a> {
    s: &'a [u8],
    lookups: Vec<(String, u64, i64)>,
    /// set when a parse action would raise (float('.'), int overflow)
    raised: bool,
}

const NOVAL: u64 = u64::MAX; // marker for "symbol lookup only"

fn is_ws(c: u8) -> bool { matches!(c, b' ' | b'\n' | b'\t' | b'\r') }

impl<'a> P<'a> {
    fn at(&self, i: usize) -> Option<u8> { self.s.get(i).copied() }
    fn skip(&self, mut i: usize) -> usize { while i < self.s.len() && is_ws(self.s[i]) { i += 1; } i }
    fn not_white(&self, i: usize) -> bool { !self.at(i).is_some_and(is_ws) }
    /// `Optional(White())`
    fn space(&self, i: usize) -> usize { self.skip(i) }
    fn lit(&self, i: usize, c: u8) -> Option<usize> {
        let j = self.skip(i);
        (self.at(j) == Some(c)).then_some(j + 1)
    }
    fn digits(&self, mut i: usize) -> usize { while self.at(i).is_some_and(|c| c.is_ascii_digit()) { i += 1; } i }

    /// Regex("(0|[1-9][0-9]*|)([.][0-9]*)") then float(); position is after skipping.
    fn fract(&mut self, i: usize) -> Option<(usize, Num)> {
        let j = self.skip(i);
        let end = match self.at(j) {
            Some(b'0') if self.at(j + 1) == Some(b'.') => self.digits(j + 2),
            Some(b'1'..=b'9') => {
                let d = self.digits(j);
                if self.at(d) == Some(b'.') { self.digits(d + 1) } else { return None; }
            }
            Some(b'.') => self.digits(j + 1),
            _ => return None,
        };
        let txt = std::str::from_utf8(&self.s[j..end]).unwrap();
        if txt == "." { self.raised = true; return None; } // float('.') raises ValueError
        Some((end, Num::Float(txt.parse().unwrap())))
    }
    /// Regex("(0|[1-9][0-9]*)") then int()
    fn whole(&mut self, i: usize) -> Option<(usize, Num)> {
        let j = self.skip(i);
        let end = match self.at(j) {
            Some(b'0') => j + 1,
            Some(b'1'..=b'9') => self.digits(j),
            _ => return None,
        };
        match std::str::from_utf8(&self.s[j..end]).unwrap().parse::<i64>() {
            Ok(v) => Some((end, Num::Int(v))),
            Err(_) => { self.raised = true; None } // beyond i64: let Python handle it
        }
    }
    /// `Optional(~White() + (fract | whole), default=1)`; sub_count's
    /// unicode alternatives cannot match ASCII input.
    fn number(&mut self, i: usize) -> (usize, Num) {
        if self.not_white(i) {
            if let Some(r) = self.fract(i) { return r; }
            if let Some(r) = self.whole(i) { return r; }
        }
        (i, Num::Int(1))
    }
    fn symbol(&mut self, i: usize) -> Option<(usize, String)> {
        let j = self.skip(i);
        if !self.at(j).is_some_and(|c| c.is_ascii_uppercase()) { return None; }
        let mut e = j + 1;
        if self.at(e).is_some_and(|c| c.is_ascii_lowercase()) { e += 1; }
        let sym = std::str::from_utf8(&self.s[j..e]).unwrap().to_string();
        self.lookups.push((sym.clone(), NOVAL, 0));
        Some((e, sym))
    }
    fn isotope(&mut self, i: usize) -> (usize, u64) {
        if self.not_white(i) {
            if let Some(j) = self.lit(i, b'[') {
                let k = self.skip(j);
                if self.at(k).is_some_and(|c| (b'1'..=b'9').contains(&c)) {
                    let e = self.digits(k);
                    if let Some(m) = self.lit(e, b']') {
                        match std::str::from_utf8(&self.s[k..e]).unwrap().parse::<u64>() {
                            Ok(v) if v != NOVAL => return (m, v),
                            _ => { self.raised = true; }
                        }
                    }
                }
            }
        }
        (i, 0)
    }
    fn ion(&mut self, i: usize) -> (usize, i64) {
        if self.not_white(i) {
            if let Some(j) = self.lit(i, b'{') {
                let k = self.skip(j);
                let mut e = k;
                if self.at(e).is_some_and(|c| (b'1'..=b'9').contains(&c)) { e = self.digits(e); }
                let sign_at = if matches!(self.at(e), Some(b'+') | Some(b'-')) {
                    Some(e)
                } else if matches!(self.at(k), Some(b'+') | Some(b'-')) {
                    Some(k)
                } else {
                    None
                };
                if let Some(sa) = sign_at {
                    if let Some(m) = self.lit(sa + 1, b'}') {
                        let mag: i64 = if sa > k {
                            match std::str::from_utf8(&self.s[k..sa]).unwrap().parse() { Ok(v) => v, Err(_) => { self.raised = true; return (i, 0); } }
                        } else { 1 };
                        return (m, if self.s[sa] == b'+' { mag } else { -mag });
                    }
                }
            }
        }
        (i, 0)
    }
    fn sub_count(&mut self, i: usize) -> (usize, Num) { self.number(i) }

    fn element(&mut self, i: usize) -> Option<(usize, Tok)> {
        let (i, sym) = self.symbol(i)?;
        let (i, iso) = self.isotope(i);
        let (i, ion) = self.ion(i);
        let (i, count) = self.sub_count(i);
        self.lookups.push((sym.clone(), iso, ion));
        Some((i, Tok::Atom { count, sym, iso, ion }))
    }

    fn implicit_group(&mut self, i: usize, out: &mut Vec<Tok>) -> Option<usize> {
        let (mut i, count) = self.number(i);
        let mut els = Vec::new();
        while let Some((j, t)) = self.element(i) { els.push(t); i = j; }
        if els.is_empty() { return None; }
        if count.is_one() { out.extend(els); } else { out.push(Tok::Group { count, items: els }); }
        Some(i)
    }

    fn explicit_group(&mut self, i: usize, out: &mut Vec<Tok>) -> Option<usize> {
        let i = self.space(i);
        let i = self.lit(i, b'(')?;
        let i = self.space(i);
        let mut inner = Vec::new();
        let i = self.composite(i, &mut inner)?;
        let i = self.space(i);
        let i = self.lit(i, b')')?;
        let i = self.space(i);
        let (i, count) = self.sub_count(i);
        if count.is_one() { out.extend(inner); } else { out.push(Tok::Group { count, items: inner }); }
        Some(i)
    }

    fn group(&mut self, i: usize, out: &mut Vec<Tok>) -> Option<usize> {
        let n = out.len();
        if let Some(j) = self.implicit_group(i, out) { return Some(j); }
        out.truncate(n);
        let r = self.explicit_group(i, out);
        if r.is_none() { out.truncate(n); }
        r
    }

    fn composite(&mut self, i: usize, out: &mut Vec<Tok>) -> Option<usize> {
        let mut i = self.group(i, out)?;
        loop {
            // implicit_separator = (space + '+' + space) | space
            let sep = {
                let a = self.space(i);
                match self.lit(a, b'+') { Some(b) => self.space(b), None => self.space(i) }
            };
            let n = out.len();
            match self.group(sep, out) {
                Some(j) => i = j,
                None => { out.truncate(n); break; }
            }
        }
        Some(i)
    }

    fn compound(&mut self, i: usize) -> Option<(usize, Vec<Tok>, Option<(Num, u8)>)> {
        let mut toks = Vec::new();
        let i = self.composite(i, &mut toks)?;
        // Optional('@' + number + Optional(Regex("[ni]"), default='i'))
        if let Some(j) = self.lit(i, b'@') {
            let (j, v) = self.number(j);
            let k = self.skip(j);
            let (k, form) = match self.at(k) { Some(c @ (b'n' | b'i')) => (k + 1, c), _ => (j, b'i') };
            return Some((k, toks, Some((v, form))));
        }
        Some((i, toks, None))
    }
}

/// Parse `s` with the compound grammar. Returns None whenever periodictable
/// itself must be consulted (other grammar branches, errors, non-ASCII).
pub fn parse(s: &str) -> Option<Parsed> {
    if !s.is_ascii() { return None; }
    let mut p = P { s: s.as_bytes(), lookups: Vec::new(), raised: false };
    let r = p.compound(0);
    if p.raised { return None; }
    let (end, tokens, density) = r?;
    if p.skip(end) != s.len() { return None; } // StringEnd()
    if tokens.is_empty() { return None; }
    Some(Parsed { tokens, density, lookups: p.lookups })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn simple() {
        let p = parse("CaCO3+6H2O").unwrap();
        assert_eq!(p.tokens.len(), 4);
        assert!(parse("50wt% H2O // D2O").is_none());
        let p = parse("D2O@1.11n").unwrap();
        assert_eq!(p.density, Some((Num::Float(1.11), b'n')));
    }
}
