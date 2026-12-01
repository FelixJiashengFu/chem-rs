//! Scores used in the paper (Section 4, Appendix E.5), computed in parallel.
//!
//! Inputs are the raw beam items as the inference scripts store them: each
//! candidate is a list of slots, each slot a string holding a list literal,
//! e.g. `["['oxide']", "['Fe2O3', 'SrCO3']"]`. The way candidates are read
//! from those items follows the paper's evaluation:
//!
//! * PP: 2 slots `[group, precursors]` (3 or more: precursors in slot 2).
//! * SOP: 3 slots `[group, precursors, ops]`, 4 or more `[group, types,
//!   precursors, ops]`, 2 slots `[precursors, ops]`; malformed items are
//!   dropped before taking the top K.
//! * MSP: items need at least 4 slots; the top K is taken before dropping
//!   malformed ones; precursors come from the PP top-1 set.
//!
//! Precursor sets are compared by [`reduced_key`]; operations after
//! [`normalize_operation`]. Soft scores take the best of the top K.
use crate::formula::{reduced_key, Composition};
use crate::parse::{normalize_operation, parse_slot};
use rayon::prelude::*;
use std::collections::HashMap;

pub fn levenshtein<T: PartialEq>(a: &[T], b: &[T]) -> usize {
    if a.is_empty() {
        return b.len();
    }
    if b.is_empty() {
        return a.len();
    }
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut cur = vec![0; b.len() + 1];
    for i in 1..=a.len() {
        cur[0] = i;
        for j in 1..=b.len() {
            let cost = usize::from(a[i - 1] != b[j - 1]);
            cur[j] = (prev[j] + 1).min(cur[j - 1] + 1).min(prev[j - 1] + cost);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

/// 1 − edit distance / longer length (1.0 for two empty sequences).
pub fn ned_similarity<T: PartialEq>(pred: &[T], gt: &[T]) -> f64 {
    if pred.is_empty() && gt.is_empty() {
        return 1.0;
    }
    1.0 - levenshtein(pred, gt) as f64 / pred.len().max(gt.len()).max(1) as f64
}

pub fn lcs_len<T: PartialEq>(a: &[T], b: &[T]) -> usize {
    let mut prev = vec![0usize; b.len() + 1];
    let mut cur = vec![0usize; b.len() + 1];
    for x in a {
        for (j, y) in b.iter().enumerate() {
            cur[j + 1] = if x == y { prev[j] + 1 } else { prev[j + 1].max(cur[j]) };
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

/// F1 of LCS precision (LCS/|pred|) and recall (LCS/|gt|). This is what the
/// paper's tables call "LCS".
pub fn lcs_f1<T: PartialEq>(pred: &[T], gt: &[T]) -> f64 {
    if pred.is_empty() || gt.is_empty() {
        return 0.0;
    }
    let l = lcs_len(pred, gt) as f64;
    let (p, r) = (l / pred.len() as f64, l / gt.len() as f64);
    if p + r > 0.0 { 2.0 * p * r / (p + r) } else { 0.0 }
}

/// F1 of the two multisets (order ignored, repeats counted).
pub fn multiset_f1<T: Eq + std::hash::Hash>(pred: &[T], gt: &[T]) -> f64 {
    let mut cg: HashMap<&T, i64> = HashMap::new();
    for x in gt {
        *cg.entry(x).or_default() += 1;
    }
    let mut matched = 0i64;
    for x in pred {
        if let Some(v) = cg.get_mut(x) {
            if *v > 0 {
                *v -= 1;
                matched += 1;
            }
        }
    }
    if matched == 0 {
        return 0.0;
    }
    let (p, r) = (matched as f64 / pred.len() as f64, matched as f64 / gt.len() as f64);
    2.0 * p * r / (p + r)
}

/// F1 between two sets.
pub fn set_f1<T: PartialEq>(pred: &[T], gt: &[T]) -> f64 {
    let inter = pred.iter().filter(|x| gt.contains(x)).count() as f64;
    if inter == 0.0 {
        return 0.0;
    }
    2.0 * inter / (pred.len() + gt.len()) as f64
}

/// Sorted, de-duplicated reduced keys of a precursor list (empty names skipped).
pub fn precursor_key_set<S: AsRef<str>>(list: &[S]) -> Vec<String> {
    let mut v: Vec<String> = list.iter().map(|s| s.as_ref()).filter(|s| !s.is_empty()).map(reduced_key).collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// Element-level F1 between the source elements of a precursor set and of
/// the target (the "PP Elem-F1" of Appendix E.5, as defined here).
pub fn element_f1<S: AsRef<str>>(target: &str, precursors: &[S]) -> f64 {
    let Ok(t) = Composition::parse(target) else { return 0.0 };
    let te = crate::chem::source_elements(&t);
    let mut pe: Vec<usize> = precursors
        .iter()
        .filter_map(|p| Composition::parse(p.as_ref()).ok())
        .flat_map(|c| crate::chem::source_elements(&c))
        .collect();
    pe.sort_unstable();
    pe.dedup();
    set_f1(&pe, &te)
}

fn ops_of(slot: &str) -> Vec<String> { parse_slot(slot).iter().filter(|o| !o.is_empty()).map(|o| normalize_operation(o)).collect() }

/// Result of a Top-K evaluation: hit counts and soft-score sums per K.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TopK {
    pub ks: Vec<usize>,
    pub n: usize,
    pub hits: Vec<usize>,
    pub ned: Vec<f64>,
    pub lcs: Vec<f64>,
    pub msf1: Vec<f64>,
}

impl TopK {
    fn new(ks: &[usize]) -> Self {
        let z = vec![0.0; ks.len()];
        TopK { ks: ks.to_vec(), n: 0, hits: vec![0; ks.len()], ned: z.clone(), lcs: z.clone(), msf1: z }
    }
    fn merge(mut self, o: TopK) -> TopK {
        self.n += o.n;
        for i in 0..self.ks.len() {
            self.hits[i] += o.hits[i];
            self.ned[i] += o.ned[i];
            self.lcs[i] += o.lcs[i];
            self.msf1[i] += o.msf1[i];
        }
        self
    }
    pub fn rate(&self, i: usize) -> f64 { if self.n == 0 { 0.0 } else { self.hits[i] as f64 / self.n as f64 } }
}

/// PP Top-K exact match of the precursor set.
pub fn eval_pp(gt: &[Vec<String>], preds: &[Vec<Vec<String>>], ks: &[usize]) -> TopK {
    gt.par_iter()
        .zip(preds.par_iter())
        .map(|(g, items)| {
            let mut r = TopK::new(ks);
            let gs = precursor_key_set(g);
            if gs.is_empty() {
                return r;
            }
            r.n = 1;
            let cands: Vec<Vec<String>> = items
                .iter()
                .filter(|it| !it.is_empty())
                .filter_map(|it| match it.len() {
                    0 | 1 => None,
                    2 => Some(&it[1]),
                    _ => Some(&it[2]),
                })
                .map(|s| precursor_key_set(&parse_slot(s)))
                .collect();
            for (i, &k) in ks.iter().enumerate() {
                if cands.iter().take(k).any(|c| *c == gs) {
                    r.hits[i] = 1;
                }
            }
            r
        })
        .reduce(|| TopK::new(ks), TopK::merge)
}

/// SOP Top-K exact match of the operation sequence, plus best-of-K NED,
/// LCS-F1 and multiset F1.
pub fn eval_sop(gt_ops: &[Vec<String>], preds: &[Vec<Vec<String>>], ks: &[usize]) -> TopK {
    gt_ops
        .par_iter()
        .zip(preds.par_iter())
        .map(|(g, items)| {
            let mut r = TopK::new(ks);
            let go: Vec<String> = g.iter().filter(|o| !o.is_empty()).map(|o| normalize_operation(o)).collect();
            if go.is_empty() {
                return r;
            }
            r.n = 1;
            let cands: Vec<Vec<String>> = items
                .iter()
                .filter_map(|it| match it.len() {
                    0 | 1 => None,
                    2 => Some(ops_of(&it[1])),
                    3 => Some(ops_of(&it[2])),
                    _ => Some(ops_of(&it[3])),
                })
                .collect();
            for (i, &k) in ks.iter().enumerate() {
                let top = &cands[..k.min(cands.len())];
                if top.contains(&go) {
                    r.hits[i] = 1;
                }
                for c in top {
                    r.ned[i] = r.ned[i].max(ned_similarity(c, &go));
                    r.lcs[i] = r.lcs[i].max(lcs_f1(c, &go));
                    r.msf1[i] = r.msf1[i].max(multiset_f1(c, &go));
                }
            }
            r
        })
        .reduce(|| TopK::new(ks), TopK::merge)
}

/// MSP Top-K joint exact match: the PP top-1 set equals the recorded set and
/// one of the top-K SOP sequences equals the recorded operations.
pub fn eval_msp(
    gt_prec: &[Vec<String>],
    gt_ops: &[Vec<String>],
    pp_top1: &[Vec<String>],
    preds: &[Vec<Vec<String>>],
    ks: &[usize],
) -> TopK {
    (0..gt_prec.len())
        .into_par_iter()
        .map(|idx| {
            let mut r = TopK::new(ks);
            let gs = precursor_key_set(&gt_prec[idx]);
            let go: Vec<String> = gt_ops[idx].iter().filter(|o| !o.is_empty()).map(|o| normalize_operation(o)).collect();
            if gs.is_empty() || go.is_empty() {
                return r;
            }
            r.n = 1;
            if precursor_key_set(&pp_top1[idx]) != gs {
                return r;
            }
            for (i, &k) in ks.iter().enumerate() {
                for it in preds[idx].iter().take(k) {
                    if it.len() < 4 {
                        continue;
                    }
                    let c = ops_of(&it[3]);
                    if c == go {
                        r.hits[i] = 1;
                    }
                    r.ned[i] = r.ned[i].max(ned_similarity(&c, &go));
                    r.lcs[i] = r.lcs[i].max(lcs_f1(&c, &go));
                    r.msf1[i] = r.msf1[i].max(multiset_f1(&c, &go));
                }
            }
            r
        })
        .reduce(|| TopK::new(ks), TopK::merge)
}

/// Relaxed criteria of Appendix E.5.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PpCriterion {
    Exact,
    SetF1(f64),
    ElemF1(f64),
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OpCriterion {
    Exact,
    Ned(f64),
    Lcs(f64),
    F1(f64),
}

/// Relaxed MSP Top-K: the PP top-1 set passes `pp`, and one of the top-K SOP
/// sequences passes `op`. Returns (rate per K, share of records passing `pp`).
#[allow(clippy::too_many_arguments)]
pub fn eval_msp_relaxed(
    targets: &[String],
    gt_prec: &[Vec<String>],
    gt_ops: &[Vec<String>],
    pp_top1: &[Vec<String>],
    preds: &[Vec<Vec<String>>],
    ks: &[usize],
    pp: PpCriterion,
    op: OpCriterion,
) -> (Vec<f64>, f64) {
    let rows: Vec<(bool, Vec<bool>)> = (0..gt_prec.len())
        .into_par_iter()
        .filter_map(|idx| {
            let gs = precursor_key_set(&gt_prec[idx]);
            let go: Vec<String> = gt_ops[idx].iter().filter(|o| !o.is_empty()).map(|o| normalize_operation(o)).collect();
            if gs.is_empty() || go.is_empty() {
                return None;
            }
            let ps = precursor_key_set(&pp_top1[idx]);
            let pass_pp = match pp {
                PpCriterion::Exact => ps == gs,
                PpCriterion::SetF1(t) => set_f1(&ps, &gs) >= t,
                PpCriterion::ElemF1(t) => element_f1(&targets[idx], &pp_top1[idx]) >= t,
            };
            let hits = ks
                .iter()
                .map(|&k| {
                    pass_pp
                        && preds[idx].iter().take(k).filter(|it| it.len() >= 4).any(|it| {
                            let c = ops_of(&it[3]);
                            match op {
                                OpCriterion::Exact => c == go,
                                OpCriterion::Ned(t) => ned_similarity(&c, &go) >= t,
                                OpCriterion::Lcs(t) => lcs_f1(&c, &go) >= t,
                                OpCriterion::F1(t) => multiset_f1(&c, &go) >= t,
                            }
                        })
                })
                .collect();
            Some((pass_pp, hits))
        })
        .collect();
    let n = rows.len().max(1) as f64;
    let rates = (0..ks.len()).map(|i| rows.iter().filter(|r| r.1[i]).count() as f64 / n).collect();
    (rates, rows.iter().filter(|r| r.0).count() as f64 / n)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn seq() {
        let a = ["mixing", "heating", "sintering"];
        let b = ["mixing", "sintering"];
        assert!((ned_similarity(&a, &b) - (1.0 - 1.0 / 3.0)).abs() < 1e-12);
        assert!((lcs_f1(&a, &b) - 0.8).abs() < 1e-12);
        assert!((multiset_f1(&a, &b) - 0.8).abs() < 1e-12);
        let empty: [&str; 0] = [];
        assert_eq!(ned_similarity(&empty, &empty), 1.0);
    }
}
