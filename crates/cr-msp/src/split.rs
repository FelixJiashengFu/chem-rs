//! Dataset splits and a leakage audit (my critique of Split 2: "target
//! disjoint" there means the formula *strings* differ, so close relatives
//! such as La0.7Sr0.3MnO3 and La0.67Sr0.33MnO3 can sit on both sides).
//!
//! [`group_split`] assigns whole groups to train/valid/test with a seeded
//! shuffle; the group of a record can be its formula string (the paper's
//! Split 2), its reduced formula, its chemical system or its source DOI.
//! [`audit`] measures, for every test target, how close the nearest training
//! target is.
use crate::formula::Composition;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};

/// Grouping used by [`group_key`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Grouping {
    /// the formula text as written (the paper's Split 2)
    Formula,
    /// pymatgen-style reduced formula
    Reduced,
    /// sorted element set, e.g. "La-Mn-O-Sr"
    ChemicalSystem,
}

pub fn group_key(formula: &str, g: Grouping) -> String {
    match g {
        Grouping::Formula => formula.to_string(),
        Grouping::Reduced => crate::formula::reduced_key(formula),
        Grouping::ChemicalSystem => match Composition::parse(formula) {
            Ok(c) => c.chemical_system(),
            Err(_) => format!("\u{0}raw:{formula}"),
        },
    }
}

/// SplitMix64, so splits are reproducible across platforms.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
}

/// Assign each record to 0 (train), 1 (valid) or 2 (test) so that no group
/// spans two parts. Groups are shuffled with `seed` and filled in order
/// until each part reaches its share of records.
pub fn group_split(groups: &[String], frac_valid: f64, frac_test: f64, seed: u64) -> Vec<u8> {
    let mut order: Vec<&String> = Vec::new();
    let mut size: HashMap<&String, usize> = HashMap::new();
    for g in groups {
        let e = size.entry(g).or_insert(0);
        if *e == 0 {
            order.push(g);
        }
        *e += 1;
    }
    let mut rng = Rng(seed);
    for i in (1..order.len()).rev() {
        let j = (rng.next() % (i as u64 + 1)) as usize;
        order.swap(i, j);
    }
    let n = groups.len() as f64;
    let (want_test, want_valid) = ((frac_test * n).round() as usize, (frac_valid * n).round() as usize);
    let mut part: HashMap<&String, u8> = HashMap::new();
    let (mut t, mut v) = (0usize, 0usize);
    for g in order {
        let s = size[g];
        let p = if t < want_test {
            t += s;
            2
        } else if v < want_valid {
            v += s;
            1
        } else {
            0
        };
        part.insert(g, p);
    }
    groups.iter().map(|g| part[g]).collect()
}

/// Per test target: is the same formula text, reduced formula or chemical
/// system present in training, and the L1 distance between atomic-fraction
/// vectors to the nearest training target (0 = same composition, 2 = no
/// element in common).
#[derive(Debug, Clone, PartialEq)]
pub struct AuditRow {
    pub same_text: bool,
    pub same_reduced: bool,
    pub same_system: bool,
    pub nearest_l1: f64,
    pub nearest_index: usize,
}

fn l1(a: &[(usize, f64)], b: &[(usize, f64)]) -> f64 {
    let (mut i, mut j, mut d) = (0, 0, 0.0);
    while i < a.len() || j < b.len() {
        if j >= b.len() || (i < a.len() && a[i].0 < b[j].0) {
            d += a[i].1;
            i += 1;
        } else if i >= a.len() || b[j].0 < a[i].0 {
            d += b[j].1;
            j += 1;
        } else {
            d += (a[i].1 - b[j].1).abs();
            i += 1;
            j += 1;
        }
    }
    d
}

pub fn audit(train: &[String], test: &[String]) -> Vec<AuditRow> {
    let tr_comp: Vec<Option<Composition>> = train.par_iter().map(|f| Composition::parse(f).ok()).collect();
    let tr_frac: Vec<(usize, Vec<(usize, f64)>)> = tr_comp
        .iter()
        .enumerate()
        .filter_map(|(i, c)| c.as_ref().map(|c| (i, c.fractions())))
        .collect();
    let texts: HashSet<&str> = train.iter().map(|s| s.as_str()).collect();
    let reduced: HashSet<String> = train.par_iter().map(|f| crate::formula::reduced_key(f)).collect();
    let systems: HashSet<String> = tr_comp.iter().flatten().map(|c| c.chemical_system()).collect();
    test.par_iter()
        .map(|f| {
            let c = Composition::parse(f).ok();
            let (mut best, mut bi) = (f64::INFINITY, usize::MAX);
            if let Some(c) = &c {
                let fr = c.fractions();
                for (i, t) in &tr_frac {
                    let d = l1(&fr, t);
                    if d < best {
                        best = d;
                        bi = *i;
                    }
                }
            }
            AuditRow {
                same_text: texts.contains(f.as_str()),
                same_reduced: reduced.contains(&crate::formula::reduced_key(f)),
                same_system: c.as_ref().is_some_and(|c| systems.contains(&c.chemical_system())),
                nearest_l1: best,
                nearest_index: bi,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn split_and_audit() {
        let g: Vec<String> = ["a", "a", "b", "c", "c", "c", "d", "e"].iter().map(|s| s.to_string()).collect();
        let p = group_split(&g, 0.25, 0.25, 42);
        for i in 0..g.len() {
            for j in 0..g.len() {
                if g[i] == g[j] {
                    assert_eq!(p[i], p[j]);
                }
            }
        }
        let tr = vec!["La0.67Sr0.33MnO3".to_string(), "BaTiO3".to_string()];
        let te = vec!["La0.7Sr0.3MnO3".to_string()];
        let a = audit(&tr, &te);
        assert!(!a[0].same_text && !a[0].same_reduced && a[0].same_system);
        assert!(a[0].nearest_l1 < 0.02 && a[0].nearest_index == 0);
    }
}
