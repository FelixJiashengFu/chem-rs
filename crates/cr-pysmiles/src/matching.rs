//! Line-by-line port of `networkx.max_weight_matching` (networkx 3.x,
//! maxcardinality=False), keeping every dict iteration order that can
//! influence which maximum matching comes out.
use crate::graph::{Ctx, Edge, Gr, Real};
use crate::pyset::PySet;
use std::collections::HashSet;

/// Insertion-ordered map keyed by small ids, with deletion (Python dict).
struct OrdMap<V: Clone> { order: Vec<usize>, pos: Vec<Option<usize>>, val: Vec<Option<V>> }

impl<V: Clone> OrdMap<V> {
    fn new() -> Self { OrdMap { order: vec![], pos: vec![], val: vec![] } }
    fn grow(&mut self, k: usize) { if k >= self.pos.len() { self.pos.resize(k + 1, None); self.val.resize(k + 1, None); } }
    fn set(&mut self, k: usize, v: V) {
        self.grow(k);
        if self.pos[k].is_none() { self.pos[k] = Some(self.order.len()); self.order.push(k); }
        self.val[k] = Some(v);
    }
    fn get(&self, k: usize) -> Option<&V> { self.val.get(k).and_then(|x| x.as_ref()) }
    fn contains(&self, k: usize) -> bool { self.get(k).is_some() }
    fn del(&mut self, k: usize) {
        if let Some(p) = self.pos[k] { self.order[p] = usize::MAX; self.pos[k] = None; self.val[k] = None; }
    }
    fn keys(&self) -> Vec<usize> { self.order.iter().copied().filter(|&k| k != usize::MAX).collect() }
    fn len(&self) -> usize { self.order.iter().filter(|&&k| k != usize::MAX).count() }
}

struct Blossom { childs: Vec<usize>, edges: Vec<Edge>, mybestedges: Option<Vec<Edge>> }

struct M<'a, G: Gr, W: Fn(usize, usize) -> f64> {
    g: &'a G,
    base: &'a Real,
    w: W,
    n: usize,
    blossoms: Vec<Blossom>,
    mate: OrdMap<usize>,
    label: Vec<Option<u8>>,
    labeledge: Vec<Option<Edge>>,
    inblossom: Vec<usize>,
    blossomparent: OrdMap<Option<usize>>,
    blossombase: Vec<Option<usize>>,
    bestedge: Vec<Option<Edge>>,
    dualvar: Vec<f64>,
    blossomdual: OrdMap<f64>,
    allowedge: HashSet<Edge>,
    queue: Vec<usize>,
    nbr_cache: Vec<Option<Vec<usize>>>,
}

const NONODE: usize = usize::MAX;

impl<'a, G: Gr, W: Fn(usize, usize) -> f64> M<'a, G, W> {
    fn isb(&self, x: usize) -> bool { x >= self.n }
    fn bl(&self, x: usize) -> &Blossom { &self.blossoms[x - self.n] }
    fn bl_mut(&mut self, x: usize) -> &mut Blossom { &mut self.blossoms[x - self.n] }
    fn lab(&self, x: usize) -> Option<u8> { self.label.get(x).copied().flatten() }
    fn set_lab(&mut self, x: usize, v: Option<u8>) { if x >= self.label.len() { self.label.resize(x + 1, None); } self.label[x] = v; }
    fn le(&self, x: usize) -> Option<Edge> { self.labeledge.get(x).copied().flatten() }
    fn set_le(&mut self, x: usize, v: Option<Edge>) { if x >= self.labeledge.len() { self.labeledge.resize(x + 1, None); } self.labeledge[x] = v; }
    fn be(&self, x: usize) -> Option<Edge> { self.bestedge.get(x).copied().flatten() }
    fn set_be(&mut self, x: usize, v: Option<Edge>) { if x >= self.bestedge.len() { self.bestedge.resize(x + 1, None); } self.bestedge[x] = v; }
    fn bbase(&self, x: usize) -> usize { self.blossombase[x].unwrap() }
    fn mate_of(&self, v: usize) -> usize { *self.mate.get(v).unwrap() }
    fn bparent(&self, x: usize) -> Option<usize> { self.blossomparent.get(x).copied().flatten() }

    fn neighbors(&mut self, v: usize) -> Vec<usize> {
        if self.nbr_cache[v].is_none() { self.nbr_cache[v] = Some(self.g.nbrs(self.base, v)); }
        self.nbr_cache[v].clone().unwrap()
    }

    fn slack(&self, v: usize, w: usize) -> f64 { self.dualvar[v] + self.dualvar[w] - 2.0 * (self.w)(v, w) }

    fn leaves(&self, b: usize) -> Vec<usize> {
        let mut out = vec![];
        let mut stack: Vec<usize> = self.bl(b).childs.clone();
        while let Some(t) = stack.pop() {
            if self.isb(t) { stack.extend(self.bl(t).childs.iter().copied()); } else { out.push(t); }
        }
        out
    }

    fn assign_label(&mut self, w: usize, t: u8, v: Option<usize>) {
        let b = self.inblossom[w];
        self.set_lab(w, Some(t)); self.set_lab(b, Some(t));
        let e = v.map(|v| (v, w));
        self.set_le(w, e); self.set_le(b, e);
        self.set_be(w, None); self.set_be(b, None);
        if t == 1 {
            if self.isb(b) { let l = self.leaves(b); self.queue.extend(l); } else { self.queue.push(b); }
        } else if t == 2 {
            let base = self.bbase(b);
            let m = self.mate_of(base);
            self.assign_label(m, 1, Some(base));
        }
    }

    fn scan_blossom(&mut self, mut v: usize, mut w: usize) -> usize {
        let mut path = vec![];
        let mut base = NONODE;
        while v != NONODE {
            let mut b = self.inblossom[v];
            if self.lab(b).unwrap() & 4 != 0 { base = self.bbase(b); break; }
            path.push(b);
            self.set_lab(b, Some(5));
            match self.le(b) {
                None => v = NONODE,
                Some(e) => {
                    v = e.0;
                    b = self.inblossom[v];
                    v = self.le(b).unwrap().0;
                }
            }
            if w != NONODE { std::mem::swap(&mut v, &mut w); }
        }
        for b in path { self.set_lab(b, Some(1)); }
        base
    }

    fn add_blossom(&mut self, base: usize, mut v: usize, mut w: usize) {
        let bb = self.inblossom[base];
        let mut bv = self.inblossom[v];
        let mut bw = self.inblossom[w];
        let b = self.n + self.blossoms.len();
        self.blossoms.push(Blossom { childs: vec![], edges: vec![], mybestedges: None });
        if b >= self.blossombase.len() { self.blossombase.resize(b + 1, None); }
        self.blossombase[b] = Some(base);
        self.blossomparent.set(b, None);
        self.blossomparent.set(bb, Some(b));
        let mut path = vec![];
        let mut edgs = vec![(v, w)];
        while bv != bb {
            self.blossomparent.set(bv, Some(b));
            path.push(bv);
            edgs.push(self.le(bv).unwrap());
            v = self.le(bv).unwrap().0;
            bv = self.inblossom[v];
        }
        path.push(bb);
        path.reverse();
        edgs.reverse();
        while bw != bb {
            self.blossomparent.set(bw, Some(b));
            path.push(bw);
            let e = self.le(bw).unwrap();
            edgs.push((e.1, e.0));
            w = e.0;
            bw = self.inblossom[w];
        }
        self.set_lab(b, Some(1));
        let l = self.le(bb);
        self.set_le(b, l);
        self.blossomdual.set(b, 0.0);
        {
            let bl = self.bl_mut(b);
            bl.childs = path.clone();
            bl.edges = edgs;
        }
        for v in self.leaves(b) {
            if self.lab(self.inblossom[v]) == Some(2) { self.queue.push(v); }
            self.inblossom[v] = b;
        }
        let mut bestedgeto: OrdMap<Edge> = OrdMap::new();
        for &bv in &path {
            let nblist: Vec<Edge> = if self.isb(bv) {
                if let Some(nb) = self.bl_mut(bv).mybestedges.take() { nb } else {
                    let mut l = vec![];
                    for v in self.leaves(bv) { for w in self.neighbors(v) { if v != w { l.push((v, w)); } } }
                    l
                }
            } else {
                let mut l = vec![];
                for w in self.neighbors(bv) { if bv != w { l.push((bv, w)); } }
                l
            };
            for k in nblist {
                let (mut i, mut j) = k;
                if self.inblossom[j] == b { std::mem::swap(&mut i, &mut j); }
                let bj = self.inblossom[j];
                if bj != b && self.lab(bj) == Some(1) {
                    let better = match bestedgeto.get(bj) { None => true, Some(&(a, c)) => self.slack(i, j) < self.slack(a, c) };
                    if better { bestedgeto.set(bj, k); }
                }
            }
            self.set_be(bv, None);
        }
        let mbe: Vec<Edge> = bestedgeto.keys().into_iter().map(|k| *bestedgeto.get(k).unwrap()).collect();
        let mut mybestedge: Option<Edge> = None;
        let mut mybestslack = 0.0;
        self.set_be(b, None);
        for &k in &mbe {
            let ks = self.slack(k.0, k.1);
            if mybestedge.is_none() || ks < mybestslack { mybestedge = Some(k); mybestslack = ks; }
        }
        self.bl_mut(b).mybestedges = Some(mbe);
        self.set_be(b, mybestedge);
    }

    fn expand_rec(&mut self, b: usize, endstage: bool) {
        let childs = self.bl(b).childs.clone();
        for &s in &childs {
            self.blossomparent.set(s, None);
            if self.isb(s) {
                if endstage && *self.blossomdual.get(s).unwrap() == 0.0 {
                    self.expand_rec(s, endstage);
                } else {
                    for v in self.leaves(s) { self.inblossom[v] = s; }
                }
            } else {
                self.inblossom[s] = s;
            }
        }
        if !endstage && self.lab(b) == Some(2) {
            let childs = self.bl(b).childs.clone();
            let bedges = self.bl(b).edges.clone();
            let nc = childs.len() as isize;
            let at = |j: isize| -> usize { childs[(((j % nc) + nc) % nc) as usize] };
            let eat = |j: isize| -> Edge { bedges[(((j % nc) + nc) % nc) as usize] };
            let entrychild = self.inblossom[self.le(b).unwrap().1];
            let mut j = childs.iter().position(|&c| c == entrychild).unwrap() as isize;
            let jstep: isize;
            if j & 1 != 0 { j -= nc; jstep = 1; } else { jstep = -1; }
            let (mut v, mut w) = self.le(b).unwrap();
            while j != 0 {
                let (p, q) = if jstep == 1 { eat(j) } else { let e = eat(j - 1); (e.1, e.0) };
                self.set_lab(w, None);
                self.set_lab(q, None);
                self.assign_label(w, 2, Some(v));
                self.allowedge.insert((p, q)); self.allowedge.insert((q, p));
                j += jstep;
                if jstep == 1 { let e = eat(j); v = e.0; w = e.1; } else { let e = eat(j - 1); w = e.0; v = e.1; }
                self.allowedge.insert((v, w)); self.allowedge.insert((w, v));
                j += jstep;
            }
            let bw = at(j);
            self.set_lab(w, Some(2)); self.set_lab(bw, Some(2));
            self.set_le(w, Some((v, w))); self.set_le(bw, Some((v, w)));
            self.set_be(bw, None);
            j += jstep;
            while at(j) != entrychild {
                let bv = at(j);
                if self.lab(bv) == Some(1) { j += jstep; continue; }
                let mut vv = bv;
                if self.isb(bv) {
                    for x in self.leaves(bv) { vv = x; if self.lab(x).is_some() { break; } }
                }
                if self.lab(vv).is_some() {
                    self.set_lab(vv, None);
                    let m = self.mate_of(self.bbase(bv));
                    self.set_lab(m, None);
                    let src = self.le(vv).unwrap().0;
                    self.assign_label(vv, 2, Some(src));
                }
                j += jstep;
            }
        }
        if b < self.label.len() { self.label[b] = None; }
        if b < self.labeledge.len() { self.labeledge[b] = None; }
        if b < self.bestedge.len() { self.bestedge[b] = None; }
        self.blossomparent.del(b);
        self.blossombase[b] = None;
        self.blossomdual.del(b);
    }

    fn augment_rec(&mut self, b: usize, v: usize) {
        let mut t = v;
        while self.bparent(t) != Some(b) { t = self.bparent(t).unwrap(); }
        if self.isb(t) { self.augment_rec(t, v); }
        let nc = self.bl(b).childs.len() as isize;
        let i = self.bl(b).childs.iter().position(|&c| c == t).unwrap() as isize;
        let mut j = i;
        let jstep: isize;
        if i & 1 != 0 { j -= nc; jstep = 1; } else { jstep = -1; }
        let idx = |j: isize| -> usize { (((j % nc) + nc) % nc) as usize };
        while j != 0 {
            j += jstep;
            let t = self.bl(b).childs[idx(j)];
            let (w, x) = if jstep == 1 { self.bl(b).edges[idx(j)] } else { let e = self.bl(b).edges[idx(j - 1)]; (e.1, e.0) };
            if self.isb(t) { self.augment_rec(t, w); }
            j += jstep;
            let t = self.bl(b).childs[idx(j)];
            if self.isb(t) { self.augment_rec(t, x); }
            self.mate.set(w, x);
            self.mate.set(x, w);
        }
        let i = i as usize;
        let bl = self.bl_mut(b);
        bl.childs.rotate_left(i);
        bl.edges.rotate_left(i);
        let c0 = self.bl(b).childs[0];
        self.blossombase[b] = self.blossombase[c0];
    }

    fn augment_matching(&mut self, v: usize, w: usize) {
        for (mut s, mut j) in [(v, w), (w, v)] {
            loop {
                let bs = self.inblossom[s];
                if self.isb(bs) { self.augment_rec(bs, s); }
                self.mate.set(s, j);
                let Some(le) = self.le(bs) else { break };
                let t = le.0;
                let bt = self.inblossom[t];
                let e = self.le(bt).unwrap();
                s = e.0; j = e.1;
                if self.isb(bt) { self.augment_rec(bt, j); }
                self.mate.set(j, s);
            }
        }
    }

    fn run(&mut self, gnodes: &[usize]) {
        loop {
            for x in self.label.iter_mut() { *x = None; }
            for x in self.labeledge.iter_mut() { *x = None; }
            for x in self.bestedge.iter_mut() { *x = None; }
            for b in self.blossomdual.keys() { self.bl_mut(b).mybestedges = None; }
            self.allowedge.clear();
            self.queue.clear();
            for &v in gnodes {
                if !self.mate.contains(v) && self.lab(self.inblossom[v]).is_none() { self.assign_label(v, 1, None); }
            }
            let mut augmented = false;
            loop {
                while !augmented {
                    let Some(v) = self.queue.pop() else { break };
                    for w in self.neighbors(v) {
                        if w == v { continue; }
                        let bv = self.inblossom[v];
                        let bw = self.inblossom[w];
                        if bv == bw { continue; }
                        let mut kslack = 0.0;
                        if !self.allowedge.contains(&(v, w)) {
                            kslack = self.slack(v, w);
                            if kslack <= 0.0 { self.allowedge.insert((v, w)); self.allowedge.insert((w, v)); }
                        }
                        if self.allowedge.contains(&(v, w)) {
                            if self.lab(bw).is_none() {
                                self.assign_label(w, 2, Some(v));
                            } else if self.lab(bw) == Some(1) {
                                let base = self.scan_blossom(v, w);
                                if base != NONODE { self.add_blossom(base, v, w); } else {
                                    self.augment_matching(v, w);
                                    augmented = true;
                                    break;
                                }
                            } else if self.lab(w).is_none() {
                                self.set_lab(w, Some(2));
                                self.set_le(w, Some((v, w)));
                            }
                        } else if self.lab(bw) == Some(1) {
                            let better = match self.be(bv) { None => true, Some(e) => kslack < self.slack(e.0, e.1) };
                            if better { self.set_be(bv, Some((v, w))); }
                        } else if self.lab(w).is_none() {
                            let better = match self.be(w) { None => true, Some(e) => kslack < self.slack(e.0, e.1) };
                            if better { self.set_be(w, Some((v, w))); }
                        }
                    }
                }
                if augmented { break; }
                let mut deltatype = 1;
                let mut delta = gnodes.iter().map(|&v| self.dualvar[v]).fold(f64::INFINITY, f64::min);
                let mut deltaedge: Option<Edge> = None;
                let mut deltablossom = NONODE;
                for &v in self.g.nodes() {
                    if self.lab(self.inblossom[v]).is_none() {
                        if let Some(e) = self.be(v) {
                            let d = self.slack(e.0, e.1);
                            if d < delta { delta = d; deltatype = 2; deltaedge = Some(e); }
                        }
                    }
                }
                for b in self.blossomparent.keys() {
                    if self.bparent(b).is_none() && self.lab(b) == Some(1) {
                        if let Some(e) = self.be(b) {
                            let d = self.slack(e.0, e.1) / 2.0;
                            if d < delta { delta = d; deltatype = 3; deltaedge = Some(e); }
                        }
                    }
                }
                for b in self.blossomdual.keys() {
                    if self.bparent(b).is_none() && self.lab(b) == Some(2) && *self.blossomdual.get(b).unwrap() < delta {
                        delta = *self.blossomdual.get(b).unwrap();
                        deltatype = 4;
                        deltablossom = b;
                    }
                }
                for &v in gnodes {
                    match self.lab(self.inblossom[v]) {
                        Some(1) => self.dualvar[v] -= delta,
                        Some(2) => self.dualvar[v] += delta,
                        _ => {}
                    }
                }
                for b in self.blossomdual.keys() {
                    if self.bparent(b).is_none() {
                        let d = *self.blossomdual.get(b).unwrap();
                        match self.lab(b) {
                            Some(1) => self.blossomdual.set(b, d + delta),
                            Some(2) => self.blossomdual.set(b, d - delta),
                            _ => {}
                        }
                    }
                }
                match deltatype {
                    1 => break,
                    2 | 3 => {
                        let (v, w) = deltaedge.unwrap();
                        self.allowedge.insert((v, w)); self.allowedge.insert((w, v));
                        self.queue.push(v);
                    }
                    _ => self.expand_rec(deltablossom, false),
                }
            }
            if !augmented { break; }
            for b in self.blossomdual.keys() {
                if !self.blossomdual.contains(b) { continue; }
                if self.bparent(b).is_none() && self.lab(b) == Some(1) && *self.blossomdual.get(b).unwrap() == 0.0 {
                    self.expand_rec(b, true);
                }
            }
        }
    }
}

/// `nx.max_weight_matching(G, weight=...)` as the set networkx returns
/// (oriented tuples, CPython set order).
pub fn max_weight_matching<G: Gr, W: Fn(usize, usize) -> f64>(ctx: &Ctx, g: &G, base: &Real, w: W) -> PySet<Edge> {
    let gnodes: Vec<usize> = g.nodes().to_vec();
    if gnodes.is_empty() { return PySet::new(); }
    let n = ctx.n();
    let mut maxweight = 0.0f64;
    {
        let mut seen = vec![false; n];
        for &u in &gnodes {
            for v in g.nbrs(base, u) {
                if !seen[v] && u != v { let wt = w(u, v); if wt > maxweight { maxweight = wt; } }
            }
            seen[u] = true;
        }
    }
    let mut bp = OrdMap::new();
    for &v in &gnodes { bp.set(v, None); }
    let mut dual = vec![0.0; n];
    for &v in &gnodes { dual[v] = maxweight; }
    let mut bb = vec![None; n];
    for &v in &gnodes { bb[v] = Some(v); }
    let mut m = M {
        g, base, w, n,
        blossoms: vec![],
        mate: OrdMap::new(),
        label: vec![None; n],
        labeledge: vec![None; n],
        inblossom: (0..n).collect(),
        blossomparent: bp,
        blossombase: bb,
        bestedge: vec![None; n],
        dualvar: dual,
        blossomdual: OrdMap::new(),
        allowedge: HashSet::new(),
        queue: vec![],
        nbr_cache: vec![None; n],
    };
    m.run(&gnodes);
    // matching_dict_to_set
    let mut out: PySet<Edge> = PySet::new();
    for u in m.mate.keys() {
        let v = *m.mate.get(u).unwrap();
        if out.contains(ctx.th((v, u)), (v, u)) || out.contains(ctx.th((u, v)), (u, v)) { continue; }
        out.add(ctx.th((u, v)), (u, v));
    }
    let _ = m.blossomdual.len();
    out
}
