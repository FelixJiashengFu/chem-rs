//! Rust port of the SELFIES encoder and decoder from the `selfies` Python
//! package (version 2.2.0, Apache-2.0, Krenn, Aspuru-Guzik et al.).
//!
//! The port reproduces upstream output byte for byte, including the
//! traversal order, ring numbering and kekulization choices (the augmenting
//! path search draws its start nodes from an emulation of CPython's `set.pop`,
//! see [`pyset`]). Inputs outside the ASCII range, attribution maps and the
//! `compatible=True` mode are left to the Python fallback.

use std::collections::{BinaryHeap, HashMap, VecDeque};
use std::hash::{BuildHasherDefault, Hasher};

use smallvec::SmallVec;
use std::cmp::Reverse;
use std::sync::{LazyLock, RwLock};


mod pyset;

// ---------------------------------------------------------------------------
// constants
// ---------------------------------------------------------------------------

pub const ELEMENTS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",
    "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce",
    "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir",
    "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm",
    "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc",
    "Lv", "Ts", "Og",
];
/// FxHash (rustc's hasher): much faster than SipHash for small integer keys.
#[derive(Default, Clone, Copy)]
pub struct Fx(u64);
impl Hasher for Fx {
    #[inline] fn finish(&self) -> u64 { self.0 }
    #[inline] fn write(&mut self, bytes: &[u8]) { for &b in bytes { self.write_u64(b as u64); } }
    #[inline] fn write_u64(&mut self, i: u64) { self.0 = (self.0.rotate_left(5) ^ i).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95); }
    #[inline] fn write_usize(&mut self, i: usize) { self.write_u64(i as u64); }
    #[inline] fn write_u8(&mut self, i: u8) { self.write_u64(i as u64); }
    #[inline] fn write_i64(&mut self, i: i64) { self.write_u64(i as u64); }
}
pub type FxMap<K, V> = HashMap<K, V, BuildHasherDefault<Fx>>;

static ELEM_IDX: LazyLock<FxMap<&'static str, u8>> =
    LazyLock::new(|| ELEMENTS.iter().enumerate().map(|(i, e)| (*e, i as u8)).collect());
fn elem_index(s: &str) -> Option<u8> {
    // fast path for the organic subset
    Some(match s { "C" => 5, "N" => 6, "O" => 7, "F" => 8, "S" => 15, "P" => 14, "Cl" => 16, "Br" => 34, "I" => 52, "H" => 0, "B" => 4,
        _ => return ELEM_IDX.get(s).copied() })
}

/// Elements accepted by `selfies` (its ELEMENTS set lacks Nh, Mc, Ts and Og).
fn is_element(s: &str) -> bool {
    !matches!(s, "Nh" | "Mc" | "Ts" | "Og") && ELEMENTS.contains(&s)
}
fn is_organic(s: &str) -> bool {
    matches!(s, "B" | "C" | "N" | "O" | "S" | "P" | "F" | "Cl" | "Br" | "I")
}
fn is_aromatic_symbol(s: &str) -> bool {
    matches!(s, "b" | "al" | "c" | "si" | "n" | "p" | "as" | "o" | "s" | "se" | "te")
}
fn aromatic_valences(e: &str) -> Option<&'static [i32]> {
    Some(match e {
        "B" | "Al" => &[3],
        "C" | "Si" => &[4],
        "N" | "P" | "As" => &[3, 5],
        "O" | "S" | "Se" | "Te" => &[2, 4],
        _ => return None,
    })
}
fn valence_electrons(e: &str) -> Option<i32> {
    Some(match e {
        "B" | "Al" => 3,
        "C" | "Si" => 4,
        "N" | "P" | "As" => 5,
        "O" | "S" | "Se" | "Te" => 6,
        _ => return None,
    })
}

pub const INDEX_ALPHABET: [&str; 16] = [
    "[C]", "[Ring1]", "[Ring2]", "[Branch1]", "[=Branch1]", "[#Branch1]", "[Branch2]", "[=Branch2]", "[#Branch2]",
    "[O]", "[N]", "[=N]", "[=C]", "[#C]", "[S]", "[P]",
];
fn index_code(s: &str) -> i64 {
    INDEX_ALPHABET.iter().position(|x| *x == s).map(|p| p as i64).unwrap_or(0)
}

// ---------------------------------------------------------------------------
// semantic constraints
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq)]
pub struct Constraints {
    pub map: HashMap<String, i32>,
    neutral: Vec<i32>,
    charged: FxMap<(u8, i64), i32>,
}

impl Constraints {
    pub fn new(map: HashMap<String, i32>) -> Self {
        let default = map.get("?").copied().unwrap_or(8);
        let mut neutral = vec![default; ELEMENTS.len()];
        let mut charged = FxMap::default();
        for (k, &v) in &map {
            if let Some(i) = elem_index(k) { neutral[i as usize] = v; continue; }
            // only keys that "{e}{charge:+}" can produce are ever looked up
            if let Some(j) = k.get(1..).and_then(|r| r.find(['+', '-'])).map(|j| j + 1) {
                if let (Some(e), Ok(c)) = (elem_index(&k[..j]), k[j..].parse::<i64>()) {
                    if format!("{}{:+}", &k[..j], c) == *k { charged.insert((e, c), v); }
                }
            }
        }
        Constraints { map, neutral, charged }
    }
    fn default_cap(&self) -> i32 { self.map["?"] }
    pub fn preset(name: &str) -> Option<Self> {
        let mut m: HashMap<String, i32> = [
            ("H", 1), ("F", 1), ("Cl", 1), ("Br", 1), ("I", 1), ("B", 3), ("B+1", 2), ("B-1", 4), ("O", 2),
            ("O+1", 3), ("O-1", 1), ("N", 3), ("N+1", 4), ("N-1", 2), ("C", 4), ("C+1", 3), ("C-1", 3), ("P", 5),
            ("P+1", 4), ("P-1", 6), ("S", 6), ("S+1", 5), ("S-1", 5), ("?", 8),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_string(), v))
        .collect();
        match name {
            "default" => {}
            "octet_rule" => {
                for (k, v) in [("S", 2), ("S+1", 3), ("S-1", 1), ("P", 3), ("P+1", 4), ("P-1", 2)] {
                    m.insert(k.into(), v);
                }
            }
            "hypervalent" => {
                for (k, v) in [("Cl", 7), ("Br", 7), ("I", 7), ("N", 5)] {
                    m.insert(k.into(), v);
                }
            }
            _ => return None,
        }
        Some(Constraints::new(m))
    }
    /// `get_bonding_capacity(element, charge)`
    #[inline]
    pub fn capacity(&self, el: u8, charge: i64) -> i32 {
        if charge == 0 { self.neutral[el as usize] } else { self.charged.get(&(el, charge)).copied().unwrap_or_else(|| self.default_cap()) }
    }
    /// Validate a user dictionary the way `selfies.set_semantic_constraints` does.
    pub fn validate(&self) -> Result<(), String> {
        if !self.map.contains_key("?") {
            return Err("bond_constraints missing '?' as a key".into());
        }
        for (key, value) in &self.map {
            let valid = if key == "?" {
                true
            } else if key.contains(['+', '-']) {
                // upstream: j = max(key.find("+"), key.find("-"))
                let j = max_find(key);
                is_element(&key[..j]) && !key[j + 1..].is_empty() && key[j + 1..].chars().all(|c| c.is_numeric())
            } else {
                is_element(key)
            };
            if !valid {
                return Err(format!("invalid key '{key}' in bond_constraints"));
            }
            if *value < 0 {
                return Err(format!("invalid value at bond_constraints['{key}'] = {value}"));
            }
        }
        Ok(())
    }
}

/// `max(key.find("+"), key.find("-"))` with Python's -1 for "absent".
fn max_find(key: &str) -> usize {
    let a = key.find('+').map(|x| x as i64).unwrap_or(-1);
    let b = key.find('-').map(|x| x as i64).unwrap_or(-1);
    a.max(b) as usize
}

pub static CONSTRAINTS: LazyLock<RwLock<Constraints>> =
    LazyLock::new(|| RwLock::new(Constraints::preset("default").unwrap()));

pub fn current_constraints() -> Constraints {
    CONSTRAINTS.read().unwrap().clone()
}

// ---------------------------------------------------------------------------
// molecular graph
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct Atom {
    /// index into [`ELEMENTS`]
    pub el: u8,
    pub aromatic: bool,
    pub isotope: Option<u64>,
    /// 1 = "@", 2 = "@@"
    pub chirality: u8,
    pub h_count: Option<i64>,
    pub charge: i64,
}

impl Atom {
    fn plain(el: u8, aromatic: bool) -> Self {
        Atom { el, aromatic, isotope: None, chirality: 0, h_count: None, charge: 0 }
    }
    #[inline] fn element(&self) -> &'static str { ELEMENTS[self.el as usize] }
    fn capacity(&self, c: &Constraints) -> i64 {
        c.capacity(self.el, self.charge) as i64 - self.h_count.unwrap_or(0)
    }
    fn invert_chirality(&mut self) {
        self.chirality = match self.chirality { 1 => 2, 2 => 1, x => x };
    }
}

#[derive(Clone, Copy, Debug)]
struct Bond {
    src: usize,
    dst: usize,
    /// bond order times two (1.5 -> 3)
    order2: i64,
    /// b'/' or b'\\' or 0
    stereo: u8,
    ring: bool,
}

#[derive(Default)]
struct Mol {
    roots: Vec<usize>,
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
    bond_dict: FxMap<(usize, usize), usize>,
    adj: Vec<SmallVec<[Option<usize>; 4]>>,
    counts2: Vec<i64>,
    ring_flags: Vec<bool>,
    ds: FxMap<usize, SmallVec<[usize; 3]>>,
}

impl Mol {
    fn with_capacity(n: usize) -> Self {
        let mut bd = FxMap::default();
        bd.reserve(n + n / 2);
        Mol {
            roots: Vec::new(),
            atoms: Vec::with_capacity(n),
            bonds: Vec::with_capacity(n + n / 4),
            bond_dict: bd,
            adj: Vec::with_capacity(n),
            counts2: Vec::with_capacity(n),
            ring_flags: Vec::with_capacity(n),
            ds: FxMap::default(),
        }
    }
    fn len(&self) -> usize { self.atoms.len() }
    fn has_bond(&self, a: usize, b: usize) -> bool {
        let (a, b) = if a > b { (b, a) } else { (a, b) };
        self.bond_dict.contains_key(&(a, b))
    }
    fn add_atom(&mut self, atom: Atom, root: bool) -> usize {
        let idx = self.atoms.len();
        if root { self.roots.push(idx); }
        if atom.aromatic { self.ds.insert(idx, SmallVec::new()); }
        self.atoms.push(atom);
        self.adj.push(SmallVec::new());
        self.counts2.push(0);
        self.ring_flags.push(false);
        idx
    }
    fn add_bond_at_loc(&mut self, b: usize, pos: Option<usize>) {
        let bond = self.bonds[b];
        self.bond_dict.insert((bond.src, bond.dst), b);
        let out = &mut self.adj[bond.src];
        match pos {
            None => out.push(Some(b)),
            Some(p) if p == out.len() => out.push(Some(b)),
            Some(p) if out[p].is_none() => out[p] = Some(b),
            Some(p) => out.insert(p, Some(b)),
        }
    }
    fn add_bond(&mut self, src: usize, dst: usize, order2: i64, stereo: u8) {
        let b = self.bonds.len();
        self.bonds.push(Bond { src, dst, order2, stereo, ring: false });
        self.add_bond_at_loc(b, None);
        self.counts2[src] += order2;
        self.counts2[dst] += order2;
        if order2 == 3 {
            self.ds.entry(src).or_default().push(dst);
            self.ds.entry(dst).or_default().push(src);
        }
    }
    fn add_placeholder_bond(&mut self, src: usize) -> usize {
        self.adj[src].push(None);
        self.adj[src].len() - 1
    }
    #[allow(clippy::too_many_arguments)]
    fn add_ring_bond(&mut self, a: usize, b: usize, order2: i64, a_st: u8, b_st: u8, a_pos: Option<usize>, b_pos: Option<usize>) {
        let ab = self.bonds.len();
        self.bonds.push(Bond { src: a, dst: b, order2, stereo: a_st, ring: true });
        let ba = self.bonds.len();
        self.bonds.push(Bond { src: b, dst: a, order2, stereo: b_st, ring: true });
        self.add_bond_at_loc(ab, a_pos);
        self.add_bond_at_loc(ba, b_pos);
        self.counts2[a] += order2;
        self.counts2[b] += order2;
        self.ring_flags[a] = true;
        self.ring_flags[b] = true;
        if order2 == 3 {
            self.ds.entry(a).or_default().push(b);
            self.ds.entry(b).or_default().push(a);
        }
    }
    fn update_bond_order(&mut self, a: usize, b: usize, new2: i64) {
        let (a, b) = if a > b { (b, a) } else { (a, b) };
        let ab = self.bond_dict[&(a, b)];
        if self.bonds[ab].order2 == new2 { return; }
        let old2 = self.bonds[ab].order2;
        self.bonds[ab].order2 = new2;
        if self.bonds[ab].ring {
            let ba = self.bond_dict[&(b, a)];
            self.bonds[ba].order2 = new2;
        }
        self.counts2[a] += new2 - old2;
        self.counts2[b] += new2 - old2;
    }
    fn dirbond(&self, src: usize, dst: usize) -> usize { self.bond_dict[&(src, dst)] }

    /// Returns Err(()) when upstream would raise a non-SELFIES exception
    /// (KeyError for a non-aromatic element in the delocalisation subgraph).
    fn kekulize(&mut self) -> Result<bool, ()> {
        if self.ds.is_empty() { return Ok(true); }
        let mut kept: Vec<usize> = Vec::new();
        let mut nodes: Vec<usize> = self.ds.keys().copied().collect();
        nodes.sort_unstable();
        for &n in &nodes {
            if !self.prune_from_ds(n)? { kept.push(n); }
        }
        // kept is already sorted
        let label: FxMap<usize, usize> = kept.iter().enumerate().map(|(i, &v)| (v, i)).collect();
        let pruned: Vec<Vec<usize>> = kept
            .iter()
            .map(|n| self.ds[n].iter().filter_map(|a| label.get(a).copied()).collect())
            .collect();
        let Some(matching) = find_perfect_matching(&pruned) else { return Ok(false) };
        for &node in &nodes {
            let adjs = self.ds[&node].clone();
            for adj in adjs { self.update_bond_order(node, adj, 2); }
            self.atoms[node].aromatic = false;
            // int(bond_count): counts are non-negative, truncation == floor
            self.counts2[node] = (self.counts2[node] / 2) * 2;
        }
        for (i, &j) in matching.iter().enumerate() {
            self.update_bond_order(kept[i], kept[j], 4);
        }
        self.ds.clear();
        Ok(true)
    }

    fn prune_from_ds(&self, node: usize) -> Result<bool, ()> {
        let adj = &self.ds[&node];
        if adj.is_empty() { return Ok(true); }
        let atom = &self.atoms[node];
        let valences = aromatic_valences(atom.element()).ok_or(())?;
        let bc2 = self.counts2[node];
        // int(bond_count - 0.5 * len(adj)), argument is >= 0
        let mut used = (bc2 - adj.len() as i64).div_euclid(2);
        match atom.h_count {
            None => Ok(valences.iter().any(|&v| used == v as i64)),
            Some(h) => {
                let charge = atom.charge;
                let valence = *valences.last().unwrap() as i64 - charge;
                used += h;
                let bound = charge.max(0) + h + bc2.div_euclid(2) + (bc2 % 2);
                let ve = valence_electrons(atom.element()).ok_or(())? as i64;
                let radical = (ve - bound).max(0) % 2;
                let free = valence - used - radical;
                if valences.iter().any(|&v| used == v as i64 - charge) {
                    Ok(true)
                } else {
                    Ok(!(free >= 0 && free % 2 != 0))
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// perfect matching (port of selfies.utils.matching_utils)
// ---------------------------------------------------------------------------

fn find_perfect_matching(graph: &[Vec<usize>]) -> Option<Vec<usize>> {
    let n = graph.len();
    let mut matching = greedy_matching(graph);
    let mut unmatched = pyset::PySet::from_iter((0..n).filter(|&i| matching[i].is_none()));
    while let Some(root) = unmatched.pop() {
        let path = find_augmenting_path(graph, root, &matching)?;
        for k in (0..path.len()).step_by(2) {
            let (a, b) = (path[k], path[k + 1]);
            matching[a] = Some(b);
            matching[b] = Some(a);
        }
        unmatched.discard(path[0]);
        unmatched.discard(*path.last().unwrap());
    }
    Some(matching.into_iter().map(|m| m.unwrap()).collect())
}

fn greedy_matching(graph: &[Vec<usize>]) -> Vec<Option<usize>> {
    let n = graph.len();
    let mut matching = vec![None; n];
    let mut free: Vec<i64> = graph.iter().map(|g| g.len() as i64).collect();
    let mut heap: BinaryHeap<Reverse<(i64, usize)>> = (0..n).map(|i| Reverse((free[i], i))).collect();
    while let Some(Reverse((_, node))) = heap.pop() {
        if matching[node].is_some() || free[node] == 0 { continue; }
        let mate = *graph[node].iter().find(|&&i| matching[i].is_none()).unwrap();
        matching[node] = Some(mate);
        matching[mate] = Some(node);
        for &adj in graph[node].iter().chain(graph[mate].iter()) {
            free[adj] -= 1;
            if matching[adj].is_none() && free[adj] > 0 {
                heap.push(Reverse((free[adj], adj)));
            }
        }
    }
    matching
}

fn find_augmenting_path(graph: &[Vec<usize>], root: usize, matching: &[Option<usize>]) -> Option<Vec<usize>> {
    let n = graph.len();
    let mut other_end = None;
    let mut queue = VecDeque::from([root]);
    let mut parents: Vec<Option<(Option<usize>, Option<usize>)>> = vec![None; n];
    parents[root] = Some((None, None));
    'outer: while let Some(node) = queue.pop_front() {
        for &adj in &graph[node] {
            match matching[adj] {
                None => {
                    if adj != root {
                        parents[adj] = Some((Some(node), Some(adj)));
                        other_end = Some(adj);
                        break 'outer;
                    }
                }
                Some(mate) => {
                    if parents[mate].is_none() {
                        parents[mate] = Some((Some(node), Some(adj)));
                        queue.push_back(mate);
                    }
                }
            }
        }
    }
    let mut node = other_end?;
    let mut path = Vec::new();
    while node != root {
        let (p0, p1) = parents[node].unwrap();
        path.push(p1.unwrap());
        path.push(p0.unwrap());
        node = p0.unwrap();
    }
    Some(path)
}

// ---------------------------------------------------------------------------
// errors
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// `selfies.EncoderError` / `DecoderError` with this message.
    Selfies(String),
    /// Anything else: the caller should rerun the upstream Python code to
    /// reproduce its exact exception (or result).
    Fallback,
}

// ---------------------------------------------------------------------------
// SMILES -> graph
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Debug)]
enum TokType { Atom, Branch, Ring, Dot }

#[derive(Clone, Copy, Debug)]
struct Tok { bond: Option<usize>, start: usize, end: usize, ty: TokType }

fn tokenize_smiles(s: &[u8]) -> Result<Vec<Tok>, Error> {
    let bond_char = |c: u8| matches!(c, b'-' | b'/' | b'\\' | b':' | b'=' | b'#');
    let mut out = Vec::new();
    let mut i = 0;
    while i < s.len() {
        if s[i] == b'.' {
            out.push(Tok { bond: None, start: i, end: i + 1, ty: TokType::Dot });
            i += 1;
            continue;
        }
        let bond = if bond_char(s[i]) { i += 1; Some(i - 1) } else { None };
        if i == s.len() { return Err(Error::Selfies("hanging bond".into())); }
        let c = s[i];
        let tok = if c.is_ascii_alphabetic() {
            let two = i + 2 <= s.len() && (&s[i..i + 2] == b"Br" || &s[i..i + 2] == b"Cl");
            Tok { bond, start: i, end: i + if two { 2 } else { 1 }, ty: TokType::Atom }
        } else if c == b'[' {
            let r = s[i + 1..].iter().position(|&x| x == b']').ok_or(Error::Selfies("hanging bracket [".into()))?;
            Tok { bond, start: i, end: i + 1 + r + 1, ty: TokType::Atom }
        } else if c == b'(' || c == b')' {
            if bond.is_some() { return Err(Error::Selfies("hanging_bond".into())); }
            Tok { bond: None, start: i, end: i + 1, ty: TokType::Branch }
        } else if c.is_ascii_digit() {
            Tok { bond, start: i, end: i + 1, ty: TokType::Ring }
        } else if c == b'%' {
            let ok = i + 3 <= s.len() && s[i + 1].is_ascii_digit() && s[i + 2].is_ascii_digit();
            if !ok { return Err(Error::Selfies("invalid ring number".into())); }
            Tok { bond, start: i, end: i + 3, ty: TokType::Ring }
        } else {
            return Err(Error::Selfies(format!("unrecognized symbol '{}'", c as char)));
        };
        i = tok.end;
        out.push(tok);
    }
    Ok(out)
}

/// Hand-written equivalent of selfies' SMILES_BRACKETED_ATOM_PATTERN
/// `^\[(\d*)([A-Za-z][a-z]?)(@{0,2})((?:H\d?)?)((?:[+]+|[-]+|[+-]\d+)?)((?:[:]\d+)?)[]]$`
/// on ASCII input. Returns the six capture groups.
fn match_smiles_bracket(s: &str) -> Option<[&str; 6]> {
    let b = s.as_bytes();
    let n = b.len();
    if n < 3 || b[0] != b'[' || b[n - 1] != b']' { return None; }
    let end = n - 1;
    let mut i = 1;
    let take = |i: &mut usize, f: &dyn Fn(u8) -> bool, max: usize| { let s0 = *i; while *i < end && *i - s0 < max && f(b[*i]) { *i += 1; } s0 };
    let g1 = take(&mut i, &|c| c.is_ascii_digit(), usize::MAX);
    let iso = &s[g1..i];
    if i >= end || !b[i].is_ascii_alphabetic() { return None; }
    let g2 = i;
    i += 1;
    if i < end && b[i].is_ascii_lowercase() { i += 1; }
    let el = &s[g2..i];
    let g3 = take(&mut i, &|c| c == b'@', 2);
    let chir = &s[g3..i];
    let g4 = i;
    if i < end && b[i] == b'H' {
        i += 1;
        if i < end && b[i].is_ascii_digit() { i += 1; }
    }
    let h = &s[g4..i];
    let g5 = i;
    if i < end && (b[i] == b'+' || b[i] == b'-') {
        let sign = b[i];
        let run = take(&mut i, &|c| c == sign, usize::MAX);
        let run_len = i - run;
        if i < end && b[i].is_ascii_digit() {
            // `[+-]\d+` needs exactly one sign character before the digits
            if run_len != 1 { return None; }
            take(&mut i, &|c| c.is_ascii_digit(), usize::MAX);
        }
    }
    let ch = &s[g5..i];
    let g6 = i;
    if i < end && b[i] == b':' {
        i += 1;
        let d = take(&mut i, &|c| c.is_ascii_digit(), usize::MAX);
        if i == d { return None; }
    }
    let cls = &s[g6..i];
    if i != end { return None; }
    Some([iso, el, chir, h, ch, cls])
}

fn capitalize(s: &str) -> String {
    let mut c = s.chars();
    match c.next() {
        Some(f) => f.to_ascii_uppercase().to_string() + &c.as_str().to_ascii_lowercase(),
        None => String::new(),
    }
}

fn smiles_to_atom(sym: &str) -> Result<Option<Atom>, Error> {
    let b = sym.as_bytes();
    if !(b[0] == b'[' && *b.last().unwrap() == b']') {
        if is_organic(sym) { return Ok(Some(Atom::plain(elem_index(sym).unwrap(), false))); }
        if is_aromatic_symbol(sym) { return Ok(Some(Atom::plain(elem_index(&capitalize(sym)).unwrap(), true))); }
        return Ok(None);
    }
    let Some([iso, el, chir, h, ch, _]) = match_smiles_bracket(sym) else { return Ok(None) };
    let isotope = if iso.is_empty() { None } else { Some(iso.parse::<u64>().map_err(|_| Error::Fallback)?) };
    let aromatic = el.chars().all(|c| c.is_ascii_lowercase()) && is_aromatic_symbol(el);
    let element = capitalize(el);
    if !is_element(&element) { return Ok(None); }
    let element = elem_index(&element).unwrap();
    let h_count = if h.is_empty() { 0 } else if h.len() == 1 { 1 } else { h[1..].parse().unwrap() };
    let charge = if ch.is_empty() {
        0
    } else {
        let mag: i64 = if ch.as_bytes().last().unwrap().is_ascii_digit() {
            ch[1..].parse().map_err(|_| Error::Fallback)?
        } else {
            ch.len() as i64
        };
        if ch.starts_with('+') { mag } else { -mag }
    };
    Ok(Some(Atom { el: element, aromatic, isotope, chirality: chir.len() as u8, h_count: Some(h_count), charge }))
}

fn smiles_to_bond(c: Option<u8>) -> (i64, u8) {
    match c {
        Some(b':') => (3, 0),
        Some(b'=') => (4, 0),
        Some(b'#') => (6, 0),
        Some(b'/') => (2, b'/'),
        Some(b'\\') => (2, b'\\'),
        _ => (2, 0),
    }
}

fn smiles_to_mol(smiles: &str) -> Result<Mol, Error> {
    if smiles.is_empty() { return Err(Error::Selfies("empty SMILES".into())); }
    let s = smiles.as_bytes();
    let toks = tokenize_smiles(s)?;
    let mut mol = Mol::with_capacity(smiles.len());
    let mut pos = 0;
    while pos < toks.len() {
        pos = derive_mol_from_tokens(&mut mol, s, &toks, pos)?;
    }
    Ok(mol)
}

fn derive_mol_from_tokens(mol: &mut Mol, s: &[u8], toks: &[Tok], mut pos: usize) -> Result<usize, Error> {
    let mut prev_stack: Vec<Option<usize>> = vec![None];
    let mut branch_depth = 0usize;
    // ring number -> (token, atom, placeholder position); insertion ordered
    let mut ring_log: Vec<(String, Tok, usize, usize)> = Vec::new();
    let mut chain_start = true;
    let text = |t: &Tok| std::str::from_utf8(&s[t.start..t.end]).unwrap().to_string();
    while pos < toks.len() {
        let tok = toks[pos];
        pos += 1;
        let bond_char = tok.bond.map(|i| s[i]);
        let prev = *prev_stack.last().unwrap();
        match tok.ty {
            TokType::Dot => break,
            TokType::Atom => {
                let sym = text(&tok);
                let atom = smiles_to_atom(&sym)?.ok_or_else(|| Error::Selfies(format!("invalid atom symbol '{sym}'")))?;
                let cur_arom = atom.aromatic;
                let idx = mol.add_atom(atom, prev.is_none());
                if let Some(p) = prev {
                    let (mut order2, stereo) = smiles_to_bond(bond_char);
                    if mol.atoms[p].aromatic && cur_arom && bond_char.is_none() { order2 = 3; }
                    mol.add_bond(p, idx, order2, stereo);
                }
                prev_stack.pop();
                prev_stack.push(Some(idx));
                chain_start = false;
            }
            _ if chain_start => return Err(Error::Selfies("SMILES chain begins with non-atom".into())),
            TokType::Branch => {
                if s[tok.start] == b'(' {
                    branch_depth += 1;
                    prev_stack.push(prev);
                    chain_start = true;
                } else {
                    if branch_depth == 0 { return Err(Error::Selfies("hanging ')' bracket".into())); }
                    branch_depth -= 1;
                    prev_stack.pop();
                }
            }
            TokType::Ring => {
                let sym = text(&tok);
                let p = prev.unwrap();
                if let Some(k) = ring_log.iter().position(|r| r.0 == sym) {
                    let (_, ltok, latom, lpos) = ring_log.remove(k);
                    make_ring_bonds(mol, s, ltok, latom, lpos, tok, p)?;
                } else {
                    let lpos = mol.add_placeholder_bond(p);
                    ring_log.push((sym, tok, p, lpos));
                }
            }
        }
    }
    if mol.len() == 0 { return Err(Error::Selfies("empty SMILES fragment".into())); }
    if branch_depth > 0 { return Err(Error::Selfies("hanging '(' bracket".into())); }
    if !ring_log.is_empty() { return Err(Error::Selfies("hanging ring number".into())); }
    Ok(pos)
}

fn make_ring_bonds(mol: &mut Mol, s: &[u8], ltok: Tok, latom: usize, lpos: usize, rtok: Tok, ratom: usize) -> Result<(), Error> {
    if mol.has_bond(latom, ratom) {
        return Err(Error::Selfies("ring bond specified between already-bonded atoms".into()));
    }
    let lb = ltok.bond.map(|i| s[i]);
    let rb = rtok.bond.map(|i| s[i]);
    let bonds = if lb.is_none() { (rb, lb) } else { (lb, rb) };
    let stereo = |c: Option<u8>| matches!(c, Some(b'/') | Some(b'\\'));
    if !(bonds.0 == bonds.1 || bonds.1.is_none() || (stereo(bonds.0) && stereo(bonds.1))) {
        return Err(Error::Selfies("mismatched ring bonds".into()));
    }
    let (mut lo, ls) = smiles_to_bond(lb);
    let (mut ro, rs) = smiles_to_bond(rb);
    if mol.atoms[latom].aromatic && mol.atoms[ratom].aromatic && bonds == (None, None) {
        lo = 3;
        ro = 3;
    }
    mol.add_ring_bond(latom, ratom, lo.max(ro), ls, rs, Some(lpos), None);
    Ok(())
}

// ---------------------------------------------------------------------------
// graph -> SMILES / SELFIES text
// ---------------------------------------------------------------------------

fn atom_to_smiles(a: &Atom, brackets: bool, out: &mut String) {
    if a.isotope.is_none() && a.chirality == 0 && a.h_count.is_none() && a.charge == 0 {
        out.push_str(a.element());
        return;
    }
    if brackets { out.push('['); }
    if let Some(i) = a.isotope { out.push_str(&i.to_string()); }
    out.push_str(a.element());
    match a.chirality { 1 => out.push('@'), 2 => out.push_str("@@"), _ => {} }
    match a.h_count {
        Some(0) => {
            if a.isotope.is_none() && a.chirality == 0 && a.charge == 0 && is_organic(a.element()) {
                out.push_str("H0");
            }
        }
        Some(h) => { out.push('H'); out.push_str(&h.to_string()); }
        None => out.push_str("HNone"),
    }
    if a.charge != 0 { out.push_str(&format!("{:+}", a.charge)); }
    if brackets { out.push(']'); }
}

fn bond_to_smiles(b: &Bond, out: &mut String) -> Result<(), Error> {
    match b.order2 {
        2 => { if b.stereo != 0 { out.push(b.stereo as char); } }
        4 => out.push('='),
        6 => out.push('#'),
        _ => return Err(Error::Fallback),
    }
    Ok(())
}

fn mol_to_smiles(mol: &Mol) -> Result<String, Error> {
    let mut frags: Vec<String> = Vec::with_capacity(mol.roots.len());
    let mut ring_log: FxMap<(usize, usize), usize> = FxMap::default();
    for &root in &mol.roots {
        let mut d = String::new();
        let mut stack = vec![(root, 0usize, mol.adj[root].len(), false)];
        while let Some(&(cur, bi, total, closing)) = stack.last() {
            if bi == 0 { atom_to_smiles(&mol.atoms[cur], true, &mut d); }
            if bi < total {
                let b = &mol.bonds[mol.adj[cur][bi].ok_or(Error::Fallback)?];
                stack.last_mut().unwrap().1 = bi + 1;
                if b.ring {
                    bond_to_smiles(b, &mut d)?;
                    let ends = (b.src.min(b.dst), b.src.max(b.dst));
                    let n = ring_log.len() + 1;
                    let r = *ring_log.entry(ends).or_insert(n);
                    if r >= 10 { d.push('%'); }
                    d.push_str(&r.to_string());
                } else {
                    let more = bi < total - 1;
                    if more { d.push('('); }
                    bond_to_smiles(b, &mut d)?;
                    stack.push((b.dst, 0, mol.adj[b.dst].len(), more));
                }
            } else {
                stack.pop();
                if closing { d.push(')'); }
            }
        }
        frags.push(d);
    }
    Ok(frags.join("."))
}

fn selfies_from_index(mut index: usize, out: &mut Vec<&'static str>) {
    if index == 0 { out.push(INDEX_ALPHABET[0]); return; }
    let start = out.len();
    while index > 0 {
        out.push(INDEX_ALPHABET[index % 16]);
        index /= 16;
    }
    out[start..].reverse();
}

fn bond_to_selfies(b: &Bond, show_stereo: bool, out: &mut String) -> Result<(), Error> {
    if !show_stereo && b.order2 == 2 { return Ok(()); }
    bond_to_smiles(b, out)
}

/// Writes the SELFIES of one fragment/branch into `out`; returns its symbol count.
fn fragment_to_selfies(mol: &Mol, into_root: Option<usize>, root: usize, out: &mut String) -> Result<usize, Error> {
    let (mut into, mut cur) = (into_root, root);
    let mut ntok = 0usize;
    let mut q: Vec<&'static str> = Vec::new();
    loop {
        out.push('[');
        if let Some(b) = into { bond_to_selfies(&mol.bonds[b], true, out)?; }
        atom_to_smiles(&mol.atoms[cur], false, out);
        out.push(']');
        ntok += 1;
        let adj = &mol.adj[cur];
        let n = adj.len();
        let mut last_ring = false;
        let mut next = None;
        for (i, &bi) in adj.iter().enumerate() {
            let bi = bi.ok_or(Error::Fallback)?;
            let b = &mol.bonds[bi];
            last_ring = b.ring;
            if b.ring {
                if b.src < b.dst { continue; }
                let rev = &mol.bonds[mol.dirbond(b.dst, b.src)];
                let ring_len = b.src - b.dst;
                // a ring bond from an atom to itself: upstream raises IndexError
                if ring_len == 0 { return Err(Error::Fallback); }
                q.clear();
                selfies_from_index(ring_len - 1, &mut q);
                out.push('[');
                // _ring_bonds_to_selfies(rev, b)
                if rev.order2 != 2 || (rev.stereo == 0 && b.stereo == 0) {
                    bond_to_selfies(rev, false, out)?;
                } else {
                    out.push(if rev.stereo == 0 { '-' } else { rev.stereo as char });
                    out.push(if b.stereo == 0 { '-' } else { b.stereo as char });
                }
                push_symbol_kind(out, "Ring", q.len());
                for s in &q { out.push_str(s); }
                ntok += 1 + q.len();
            } else if i == n - 1 {
                next = Some((bi, b.dst));
            } else {
                // write the branch first, then insert its header in front of it
                let at = out.len();
                let blen = fragment_to_selfies(mol, Some(bi), b.dst, out)?;
                q.clear();
                selfies_from_index(blen - 1, &mut q);
                let mut head = String::with_capacity(16);
                head.push('[');
                bond_to_selfies(b, false, &mut head)?;
                push_symbol_kind(&mut head, "Branch", q.len());
                for s in &q { head.push_str(s); }
                out.insert_str(at, &head);
                ntok += 1 + q.len() + blen;
            }
        }
        if n == 0 || last_ring { break; }
        let (bi, dst) = next.unwrap();
        into = Some(bi);
        cur = dst;
    }
    Ok(ntok)
}

#[inline]
fn push_symbol_kind(out: &mut String, kind: &str, l: usize) {
    out.push_str(kind);
    out.push(char::from(b'0' + (l % 10) as u8));
    if l >= 10 { return push_symbol_kind_slow(out, kind, l); }
    out.push(']');
}
#[cold]
fn push_symbol_kind_slow(out: &mut String, kind: &str, l: usize) {
    let n = kind.len() + 1;
    out.truncate(out.len() - n);
    out.push_str(&format!("{kind}{l}]"));
}

fn should_invert_chirality(mol: &Mol, atom: usize) -> bool {
    let out: Vec<&Bond> = mol.adj[atom].iter().map(|b| &mol.bonds[b.unwrap()]).collect(); // rare: chiral ring atoms only
    let (mut p0, mut p1, mut p2) = (vec![], vec![], vec![]);
    for (i, b) in out.iter().enumerate() {
        if !b.ring { p2.push(i) } else if b.src < b.dst { p1.push(i) } else { p0.push(i) }
    }
    p1.sort_by_key(|&x| out[x].dst); // stable, like list.sort
    let perm: Vec<usize> = p0.into_iter().chain(p1).chain(p2).collect();
    let mut count = 0;
    for i in 0..perm.len() {
        for j in i + 1..perm.len() {
            if perm[i] > perm[j] { count += 1; }
        }
    }
    count % 2 != 0
}

/// `selfies.encoder(smiles, strict)` with the given constraints.
pub fn encoder(smiles: &str, strict: bool, c: &Constraints) -> Result<String, Error> {
    if !smiles.is_ascii() { return Err(Error::Fallback); }
    let mut mol = smiles_to_mol(smiles).map_err(|e| match e {
        Error::Selfies(_) => Error::Selfies(format!("failed to parse input\n\tSMILES: {smiles}")),
        f => f,
    })?;
    match mol.kekulize() {
        Ok(true) => {}
        Ok(false) => return Err(Error::Selfies(format!("kekulization failed\n\tSMILES: {smiles}"))),
        Err(()) => return Err(Error::Fallback),
    }
    if strict {
        for (i, a) in mol.atoms.iter().enumerate() {
            // after kekulization every count is an integer
            if mol.counts2[i] / 2 > a.capacity(c) {
                // let upstream format the (long) message
                return Err(Error::Fallback);
            }
        }
    }
    for i in 0..mol.len() {
        if mol.atoms[i].chirality != 0 && mol.ring_flags[i] && should_invert_chirality(&mol, i) {
            mol.atoms[i].invert_chirality();
        }
    }
    let mut out = String::with_capacity(smiles.len() * 4);
    for (k, &r) in mol.roots.iter().enumerate() {
        if k > 0 { out.push('.'); }
        fragment_to_selfies(&mol, None, r, &mut out)?;
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// SELFIES -> graph
// ---------------------------------------------------------------------------

/// Hand-written equivalent of selfies' SELFIES_ATOM_PATTERN
/// `^[\[]([=#/\\]?)(\d*)([A-Z][a-z]?)([@]{0,2})((?:[H]\d)?)((?:[+-][1-9]+)?)[]]$` on ASCII input.
fn match_selfies_atom(s: &str) -> Option<[&str; 6]> {
    let b = s.as_bytes();
    let n = b.len();
    if n < 3 || b[0] != b'[' || b[n - 1] != b']' { return None; }
    let end = n - 1;
    let mut i = 1;
    if matches!(b[i], b'=' | b'#' | b'/' | b'\\') { i += 1; }
    let bc = &s[1..i];
    let g = i;
    while i < end && b[i].is_ascii_digit() { i += 1; }
    let iso = &s[g..i];
    if i >= end || !b[i].is_ascii_uppercase() { return None; }
    let g = i;
    i += 1;
    if i < end && b[i].is_ascii_lowercase() { i += 1; }
    let el = &s[g..i];
    let g = i;
    while i < end && i - g < 2 && b[i] == b'@' { i += 1; }
    let chir = &s[g..i];
    let g = i;
    if i + 1 < end && b[i] == b'H' && b[i + 1].is_ascii_digit() { i += 2; }
    let h = &s[g..i];
    let g = i;
    if i + 1 < end && (b[i] == b'+' || b[i] == b'-') && (b'1'..=b'9').contains(&b[i + 1]) {
        i += 1;
        while i < end && (b'1'..=b'9').contains(&b[i]) { i += 1; }
    }
    let ch = &s[g..i];
    if i != end { return None; }
    Some([bc, iso, el, chir, h, ch])
}

/// (bond order ×2, stereo), atom
fn process_atom_symbol(sym: &str, c: &Constraints) -> Option<((i64, u8), Atom)> {
    let [bc, iso, el, chir, h, ch] = match_selfies_atom(sym)?;
    let bond = smiles_to_bond(bc.bytes().next());
    let atom = if is_organic(&sym[1 + bc.len()..sym.len() - 1]) {
        Atom::plain(elem_index(el).unwrap(), false)
    } else {
        if !is_element(el) { return None; }
        let isotope = if iso.is_empty() { None } else { Some(iso.parse::<u64>().ok()?) };
        let h_count = if h.is_empty() { 0 } else { h[1..].parse().ok()? };
        let charge = if ch.is_empty() {
            0
        } else {
            let v: i64 = ch[1..].parse().ok()?;
            if ch.starts_with('+') { v } else { -v }
        };
        Atom {
            el: elem_index(el).unwrap(),
            aromatic: false,
            isotope,
            chirality: chir.len() as u8,
            h_count: Some(h_count),
            charge,
        }
    };
    if atom.capacity(c) < 0 { return None; }
    Some((bond, atom))
}

fn process_branch_symbol(sym: &str) -> Option<(i64, usize)> {
    let b = sym.as_bytes();
    let (bc, rest) = match b.get(1)? {
        b'=' => (4, &sym[2..]),
        b'#' => (6, &sym[2..]),
        _ => (2, &sym[1..]),
    };
    match rest {
        "Branch1]" => Some((bc, 1)),
        "Branch2]" => Some((bc, 2)),
        "Branch3]" => Some((bc, 3)),
        _ => None,
    }
}

/// (order ×2, L, (lstereo, rstereo))
fn process_ring_symbol(sym: &str) -> Option<(i64, usize, (u8, u8))> {
    let b = sym.as_bytes();
    if b.len() < 7 || b[0] != b'[' { return None; }
    let l = match &sym[sym.len() - 6..] { "Ring1]" => 1, "Ring2]" => 2, "Ring3]" => 3, _ => return None };
    let pre = &b[1..b.len() - 6];
    let st = |c: u8| if c == b'/' || c == b'\\' { c } else { 0 };
    match pre {
        [] => Some((2, l, (0, 0))),
        [b'='] => Some((4, l, (0, 0))),
        [b'#'] => Some((6, l, (0, 0))),
        [x, y] if b"-/\\".contains(x) && b"-/\\".contains(y) && !(*x == b'-' && *y == b'-') => Some((2, l, (st(*x), st(*y)))),
        _ => None,
    }
}

/// Port of `split_selfies` (including its handling of stray characters).
fn split_selfies(s: &str) -> Result<Vec<&str>, Error> {
    let b = s.as_bytes();
    let mut out = Vec::new();
    let Some(mut left) = b.iter().position(|&c| c == b'[') else { return Ok(out) };
    while left < b.len() {
        let right = b[left + 1..].iter().position(|&c| c == b']').map(|r| r + left + 1).ok_or(Error::Selfies("malformed SELFIES string, hanging '[' bracket".into()))?;
        out.push(&s[left..right + 1]);
        left = right + 1;
        if b.get(left) == Some(&b'.') {
            out.push(".");
            left += 1;
        }
    }
    Ok(out)
}

struct Decoder<'a> {
    toks: Vec<&'a str>,
    pos: usize,
    c: &'a Constraints,
}

impl<'a> Decoder<'a> {
    fn next(&mut self) -> Option<&'a str> {
        let t = self.toks.get(self.pos).copied();
        if t.is_some() { self.pos += 1; }
        t
    }
    fn read_index(&mut self, n: usize) -> usize {
        let syms: Vec<Option<&str>> = (0..n).map(|_| self.next()).collect();
        let mut idx = 0usize;
        for (i, s) in syms.iter().rev().enumerate() {
            idx += s.map(index_code).unwrap_or(0) as usize * 16usize.pow(i as u32);
        }
        idx
    }
    #[allow(clippy::too_many_arguments)]
    fn derive(&mut self, mol: &mut Mol, max_derive: usize, init_state: i64, root: Option<usize>,
              rings: &mut Vec<(usize, Option<usize>, (i64, (u8, u8)))>) -> Result<usize, Error> {
        let mut n_derived = 0usize;
        let mut state = Some(init_state);
        // prev atom: Some(Some(idx)) = added atom, Some(None) = atom never added
        let mut prev: Option<Option<usize>> = root.map(Some);
        while let Some(st) = state {
            if n_derived >= max_derive { break; }
            let Some(sym) = self.next() else { break };
            n_derived += 1;
            let sb = sym.as_bytes();
            let tail = |a: usize, b: usize| -> &[u8] {
                // Python slice sym[-a:-b] on an ASCII string
                let n = sb.len();
                let s = n.saturating_sub(a);
                let e = n.saturating_sub(b);
                if s < e { &sb[s..e] } else { &[] }
            };
            let next_state: Option<i64>;
            if tail(4, 2) == b"ch" {
                let (btype, n) = process_branch_symbol(sym).ok_or_else(|| invalid(sym))?;
                if st <= 1 {
                    next_state = Some(st);
                } else {
                    let binit = (st - 1).min(btype / 2);
                    next_state = Some(st - binit);
                    let q = self.read_index(n);
                    let root_atom = prev.flatten();
                    n_derived += n + self.derive(mol, q + 1, binit, root_atom, rings)?;
                }
            } else if tail(4, 2) == b"ng" {
                let (rtype, n, stereo) = process_ring_symbol(sym).ok_or_else(|| invalid(sym))?;
                if st == 0 {
                    next_state = Some(st);
                } else {
                    let order = (rtype / 2).min(st);
                    let left = st - order;
                    next_state = if left == 0 { None } else { Some(left) };
                    let q = self.read_index(n);
                    n_derived += n;
                    // prev_atom.index; an atom that was never added has index None
                    let pidx = prev.flatten().ok_or(Error::Fallback)?;
                    let lidx = pidx.saturating_sub(q + 1);
                    rings.push((lidx, Some(pidx), (order, stereo)));
                }
            } else if sym.contains("eps") {
                next_state = if st == 0 { Some(0) } else { None };
            } else {
                let ((order2, stereo), atom) = process_atom_symbol(sym, self.c).ok_or_else(|| invalid(sym))?;
                let cap = atom.capacity(self.c);
                let mut order = if st == 0 { 0 } else { order2 / 2 };
                order = order.min(st).min(cap);
                let left = cap - order;
                next_state = if left == 0 { None } else { Some(left) };
                if order == 0 {
                    if st == 0 {
                        let i = mol.add_atom(atom, true);
                        prev = Some(Some(i));
                    } else {
                        prev = Some(None);
                    }
                } else {
                    let i = mol.add_atom(atom, false);
                    let src = prev.flatten().ok_or(Error::Fallback)?;
                    mol.add_bond(src, i, order * 2, stereo);
                    prev = Some(Some(i));
                }
            }
            state = next_state;
        }
        while n_derived < max_derive {
            if self.next().is_none() { break; }
            n_derived += 1;
        }
        Ok(n_derived)
    }
}

fn invalid(sym: &str) -> Error { Error::Selfies(format!("invalid symbol '{sym}'")) }

/// `selfies.decoder(selfies)` with the given constraints.
pub fn decoder(selfies: &str, c: &Constraints) -> Result<String, Error> {
    if !selfies.is_ascii() { return Err(Error::Fallback); }
    let mut mol = Mol::with_capacity(len_selfies(selfies));
    let mut rings = Vec::new();
    for s in selfies.split('.') {
        let toks: Vec<&str> = split_selfies(s)?.into_iter().filter(|t| *t != "[nop]").collect();
        let mut d = Decoder { toks, pos: 0, c };
        d.derive(&mut mol, usize::MAX, 0, None, &mut rings)
            .map_err(|e| match e { Error::Selfies(m) => Error::Selfies(format!("{m}\n\tSELFIES: {selfies}")), f => f })?;
    }
    form_rings_bilocally(&mut mol, &rings, c);
    mol_to_smiles(&mol)
}

fn form_rings_bilocally(mol: &mut Mol, rings: &[(usize, Option<usize>, (i64, (u8, u8)))], c: &Constraints) {
    let mut made = vec![0usize; mol.len()];
    for &(l, r, (order, (ls, rs))) in rings {
        let r = r.unwrap();
        if l == r { continue; }
        let lfree = mol.atoms[l].capacity(c) - mol.counts2[l] / 2;
        let rfree = mol.atoms[r].capacity(c) - mol.counts2[r] / 2;
        if lfree <= 0 || rfree <= 0 { continue; }
        let order = order.min(lfree).min(rfree);
        if mol.has_bond(l, r) {
            let b = mol.dirbond(l, r);
            let new = (order + mol.bonds[b].order2 / 2).min(3);
            mol.update_bond_order(l, r, new * 2);
        } else {
            let (pl, pr) = (made[l], made[r]);
            mol.add_ring_bond(l, r, order * 2, ls, rs, Some(pl), Some(pr));
            made[l] += 1;
            made[r] += 1;
        }
    }
}

// ---------------------------------------------------------------------------
// utilities
// ---------------------------------------------------------------------------

/// `selfies.len_selfies`
pub fn len_selfies(s: &str) -> usize { s.matches('[').count() + s.matches('.').count() }

/// `selfies.split_selfies` as owned strings.
pub fn split(s: &str) -> Result<Vec<String>, Error> {
    Ok(split_selfies(s)?.into_iter().map(String::from).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn c() -> Constraints { Constraints::preset("default").unwrap() }
    #[test]
    fn roundtrip_basic() {
        assert_eq!(encoder("C=CF", true, &c()).unwrap(), "[C][=C][F]");
        assert_eq!(decoder("[C][=C][F]", &c()).unwrap(), "C=CF");
        assert_eq!(encoder("c1ccccc1", true, &c()).unwrap(), "[C][=C][C][=C][C][=C][Ring1][=Branch1]");
    }
}
