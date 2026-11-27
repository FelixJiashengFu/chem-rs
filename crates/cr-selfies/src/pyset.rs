//! Minimal emulation of CPython's `set` of small non-negative ints, enough to
//! reproduce the order in which `set.pop()` returns elements after the set was
//! built with `set(iterable)` and then only popped from and discarded from.
//!
//! This matters because `selfies.utils.matching_utils.find_perfect_matching`
//! picks augmenting-path roots with `unmatched.pop()`, and the root decides
//! which Kekulé structure (and therefore which SELFIES string) comes out.
//! Follows Objects/setobject.c (CPython 3.8–3.14): PySet_MINSIZE = 8,
//! LINEAR_PROBES = 9, PERTURB_SHIFT = 5, resize when fill*5 >= mask*3 to
//! `used*4` (used <= 50000), and pop() scanning from a moving finger.

const LINEAR_PROBES: usize = 9;
const PERTURB_SHIFT: u32 = 5;

#[derive(Clone, Copy, PartialEq)]
enum Slot { Empty, Dummy, Key(usize) }

pub struct PySet {
    table: Vec<Slot>,
    fill: usize,
    used: usize,
    finger: usize,
}

impl PySet {
    pub fn new() -> Self {
        PySet { table: vec![Slot::Empty; 8], fill: 0, used: 0, finger: 0 }
    }

    pub fn from_iter<I: IntoIterator<Item = usize>>(it: I) -> Self {
        let mut s = Self::new();
        for k in it { s.add(k); }
        s
    }

    fn mask(&self) -> usize { self.table.len() - 1 }

    /// Probe sequence shared by set_add_entry / set_lookkey / set_insert_clean.
    fn probe<F: FnMut(usize) -> bool>(&self, hash: usize, mut stop: F) -> usize {
        let mask = self.mask();
        let mut perturb = hash;
        let mut i = hash & mask;
        loop {
            if stop(i) { return i; }
            if i + LINEAR_PROBES <= mask {
                for j in 1..=LINEAR_PROBES {
                    if stop(i + j) { return i + j; }
                }
            }
            perturb >>= PERTURB_SHIFT;
            i = (i.wrapping_mul(5).wrapping_add(1).wrapping_add(perturb)) & mask;
        }
    }

    pub fn add(&mut self, key: usize) {
        // Only used while building: the table holds no dummies yet, so the
        // first empty slot or the key itself ends the probe.
        let t = &self.table;
        let i = self.probe(key, |i| matches!(t[i], Slot::Empty) || t[i] == Slot::Key(key));
        if self.table[i] == Slot::Key(key) { return; }
        self.table[i] = Slot::Key(key);
        self.fill += 1;
        self.used += 1;
        if self.fill * 5 < self.mask() * 3 { return; }
        let minused = if self.used > 50000 { self.used * 2 } else { self.used * 4 };
        self.resize(minused);
    }

    fn resize(&mut self, minused: usize) {
        let mut newsize = 8;
        while newsize <= minused { newsize <<= 1; }
        let old = std::mem::replace(&mut self.table, vec![Slot::Empty; newsize]);
        self.fill = self.used;
        for s in old {
            if let Slot::Key(k) = s {
                let t = &self.table;
                let i = self.probe(k, |i| matches!(t[i], Slot::Empty));
                self.table[i] = Slot::Key(k);
            }
        }
    }

    pub fn discard(&mut self, key: usize) {
        if self.used == 0 { return; }
        let t = &self.table;
        let i = self.probe(key, |i| matches!(t[i], Slot::Empty) || t[i] == Slot::Key(key));
        if self.table[i] == Slot::Key(key) {
            self.table[i] = Slot::Dummy;
            self.used -= 1;
        }
    }

    pub fn pop(&mut self) -> Option<usize> {
        if self.used == 0 { return None; }
        let n = self.table.len();
        let mut i = self.finger & self.mask();
        loop {
            if let Slot::Key(k) = self.table[i] {
                self.table[i] = Slot::Dummy;
                self.used -= 1;
                self.finger = i + 1;
                return Some(k);
            }
            i += 1;
            if i >= n { i = 0; }
        }
    }
}

impl Default for PySet { fn default() -> Self { Self::new() } }
