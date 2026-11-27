//! CPython `set` table emulation (Objects/setobject.c, 3.8–3.14) for keys
//! whose hashes we know: small ints (hash = value) and 2-tuples of ints
//! (xxHash-style tuple hash). Iteration order = slot order, exactly as
//! CPython, which is what networkx's subgraph views and pysmiles' set
//! comprehensions end up depending on.
const LINEAR_PROBES: usize = 9;
const PERTURB_SHIFT: u32 = 5;
const MINSIZE: usize = 8;

#[derive(Clone, Copy, PartialEq, Debug)]
enum Slot<K> { Empty, Dummy, Key(u64, K) }

#[derive(Clone, Debug)]
pub struct PySet<K: Copy + PartialEq> {
    table: Vec<Slot<K>>,
    fill: usize,
    used: usize,
    finger: usize,
}

pub fn int_hash(v: u64) -> u64 {
    // hash(int) for 0 <= v: v mod (2**61 - 1)
    const M: u64 = (1 << 61) - 1;
    v % M
}

pub fn tuple_hash(items: &[u64]) -> u64 {
    const P1: u64 = 11400714785074694791;
    const P2: u64 = 14029467366897019727;
    const P5: u64 = 2870177450012600261;
    let mut acc = P5;
    for &lane in items {
        acc = acc.wrapping_add(lane.wrapping_mul(P2));
        acc = acc.rotate_left(31);
        acc = acc.wrapping_mul(P1);
    }
    acc = acc.wrapping_add((items.len() as u64) ^ (P5 ^ 3527539));
    if acc == u64::MAX { 1546275796 } else { acc }
}

impl<K: Copy + PartialEq> Default for PySet<K> { fn default() -> Self { Self::new() } }

impl<K: Copy + PartialEq> PySet<K> {
    pub fn new() -> Self { PySet { table: vec![Slot::Empty; MINSIZE], fill: 0, used: 0, finger: 0 } }
    fn mask(&self) -> usize { self.table.len() - 1 }
    pub fn len(&self) -> usize { self.used }
    pub fn is_empty(&self) -> bool { self.used == 0 }

    /// Probe sequence; `f(i)` returns Some(stop) to end the probe.
    fn probe<R, F: FnMut(usize) -> Option<R>>(mask: usize, hash: u64, mut f: F) -> R {
        let mut perturb = hash;
        let mut i = (hash as usize) & mask;
        loop {
            if let Some(r) = f(i) { return r; }
            if i + LINEAR_PROBES <= mask {
                for j in 1..=LINEAR_PROBES {
                    if let Some(r) = f(i + j) { return r; }
                }
            }
            perturb >>= PERTURB_SHIFT;
            i = (i.wrapping_mul(5).wrapping_add(1).wrapping_add(perturb as usize)) & mask;
        }
    }

    pub fn add(&mut self, hash: u64, key: K) {
        let mask = self.mask();
        let t = &self.table;
        let mut freeslot: Option<usize> = None;
        // (index, found_active)
        let (i, active) = Self::probe(mask, hash, |i| match t[i] {
            Slot::Empty => Some((i, false)),
            Slot::Key(h, k) if h == hash && k == key => Some((i, true)),
            Slot::Dummy => { if freeslot.is_none() { freeslot = Some(i); } None }
            _ => None,
        });
        if active { return; }
        if let Some(f) = freeslot {
            self.table[f] = Slot::Key(hash, key);
            self.used += 1;
            return;
        }
        self.table[i] = Slot::Key(hash, key);
        self.fill += 1;
        self.used += 1;
        if self.fill * 5 < mask * 3 { return; }
        let minused = if self.used > 50000 { self.used * 2 } else { self.used * 4 };
        self.resize(minused);
    }

    fn insert_clean(table: &mut [Slot<K>], hash: u64, key: K) {
        let mask = table.len() - 1;
        let i = Self::probe(mask, hash, |i| matches!(table[i], Slot::Empty).then_some(i));
        table[i] = Slot::Key(hash, key);
    }

    fn resize(&mut self, minused: usize) {
        let mut newsize = MINSIZE;
        while newsize <= minused { newsize <<= 1; }
        let old = std::mem::replace(&mut self.table, vec![Slot::Empty; newsize]);
        for s in old {
            if let Slot::Key(h, k) = s { Self::insert_clean(&mut self.table, h, k); }
        }
        self.fill = self.used;
    }

    pub fn contains(&self, hash: u64, key: K) -> bool {
        let t = &self.table;
        Self::probe(self.mask(), hash, |i| match t[i] {
            Slot::Empty => Some(false),
            Slot::Key(h, k) if h == hash && k == key => Some(true),
            _ => None,
        })
    }

    pub fn discard(&mut self, hash: u64, key: K) -> bool {
        let t = &self.table;
        let i = Self::probe(self.mask(), hash, |i| match t[i] {
            Slot::Empty => Some(None),
            Slot::Key(h, k) if h == hash && k == key => Some(Some(i)),
            _ => None,
        });
        if let Some(i) = i { self.table[i] = Slot::Dummy; self.used -= 1; true } else { false }
    }

    pub fn iter(&self) -> impl Iterator<Item = K> + '_ {
        self.table.iter().filter_map(|s| if let Slot::Key(_, k) = s { Some(*k) } else { None })
    }

    fn entries(&self) -> impl Iterator<Item = (u64, K)> + '_ {
        self.table.iter().filter_map(|s| if let Slot::Key(h, k) = s { Some((*h, *k)) } else { None })
    }

    pub fn pop(&mut self) -> Option<K> {
        if self.used == 0 { return None; }
        let n = self.table.len();
        let mut i = self.finger & self.mask();
        loop {
            if let Slot::Key(_, k) = self.table[i] {
                self.table[i] = Slot::Dummy;
                self.used -= 1;
                self.finger = i + 1;
                return Some(k);
            }
            i += 1;
            if i >= n { i = 0; }
        }
    }

    /// set_merge(self, other) (used by set(other), copy, |=, update(set)).
    pub fn merge(&mut self, other: &PySet<K>) {
        if other.used == 0 { return; }
        if (self.fill + other.used) * 5 >= self.mask() * 3 {
            self.resize((self.used + other.used) * 2);
        }
        if self.fill == 0 && self.mask() == other.mask() && other.fill == other.used {
            self.table = other.table.clone();
            self.fill = other.fill;
            self.used = other.used;
            return;
        }
        if self.fill == 0 {
            self.fill = other.used;
            self.used = other.used;
            for (h, k) in other.entries().collect::<Vec<_>>() { Self::insert_clean(&mut self.table, h, k); }
            return;
        }
        for (h, k) in other.entries().collect::<Vec<_>>() { self.add(h, k); }
    }

    /// set(other) for a set argument.
    pub fn copy(&self) -> Self { let mut s = Self::new(); s.merge(self); s }

    /// self | other
    pub fn or(&self, other: &PySet<K>) -> Self { let mut s = self.copy(); s.merge(other); s }

    /// self & other
    pub fn and(&self, other: &PySet<K>) -> Self {
        let (big, small) = if other.len() > self.len() { (other, self) } else { (self, other) };
        let mut r = Self::new();
        for (h, k) in small.entries() { if big.contains(h, k) { r.add(h, k); } }
        r
    }
}
