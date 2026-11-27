//! `pysmiles.smiles_helper.correct_aromatic_rings` + `dekekulize`
//! (pysmiles 2.x), run on an exact replica of the networkx graphs they
//! build, so the same matching and the same cycles come out.
use crate::cycles::{biconnected_components, cycle_basis, simple_cycles};
use crate::graph::{ekey, Ctx, Edge, Gr, Real, View};
use crate::matching::max_weight_matching;
use crate::pyset::PySet;
use std::collections::HashSet;
use std::rc::Rc;

pub struct Atom {
    pub aromatic: bool,
    /// element missing or '*'
    pub star: bool,
    /// element in "B C N O P S Se As *"
    pub arom_element: bool,
    pub hcount: f64,
    /// valence(atom); only needed for aromatic non-star atoms
    pub valence: Option<Vec<i64>>,
}

/// Final value written to an edge's 'order' (Python types matter).
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Wr { Keep, Int1, Int2, F15 }

pub struct Out { pub aromatic: Vec<bool>, pub edges: Vec<Wr>, pub kekule_warning: bool }

pub struct Input {
    pub keys: Vec<u64>,
    pub atoms: Vec<Atom>,
    /// adjacency per node, dict order (indices into keys)
    pub adj: Vec<Vec<usize>>,
    /// mol.edges in EdgeView order with their 'order' (None = missing)
    pub edges: Vec<(usize, usize, Option<f64>)>,
}

struct St<'a> {
    ctx: Ctx,
    inp: &'a Input,
    mol: Real,
    writes: std::collections::HashMap<Edge, Wr>,
    aromatic: Vec<bool>,
}

impl<'a> St<'a> {
    fn write(&mut self, u: usize, v: usize, w: Wr) {
        let k = ekey(u, v);
        let val = match w { Wr::Int1 => 1.0, Wr::Int2 => 2.0, Wr::F15 => 1.5, Wr::Keep => unreachable!() };
        self.mol.data.insert(k, Some(val));
        self.writes.insert(k, w);
    }

    fn bonds_missing(&self, v: usize) -> Result<i64, ()> {
        let mut bonds = 0.0f64;
        for &w in &self.mol.adj[v] { bonds += self.mol.order_of(v, w).unwrap_or(1.0); }
        bonds += self.inp.atoms[v].hcount;
        let val = self.inp.atoms[v].valence.as_ref().ok_or(())?;
        if val.is_empty() { return Ok(0); }
        let first = val.iter().copied().find(|&x| x as f64 >= bonds).unwrap_or(*val.last().unwrap());
        Ok((first as f64 - bonds).trunc() as i64)
    }

    fn reorder_cycle(&self, rs: &View, base: &Real) -> Result<Vec<usize>, ()> {
        let nodes = rs.order.clone();
        if nodes.is_empty() { return Ok(nodes); }
        let mut ordered = vec![nodes[0]];
        let mut rest = self.ctx.nset(nodes[1..].iter().copied());
        loop {
            let nb = self.ctx.nset(rs.nbrs(base, *ordered.last().unwrap()));
            let options = rest.and(&nb);
            if options.is_empty() { return Err(()); }
            let mut best = None;
            let mut bestd = usize::MAX;
            for o in options.iter() { let d = rs.degree(base, o); if d < bestd { bestd = d; best = Some(o); } }
            let node = best.unwrap();
            rest.discard(self.ctx.h(node), node);
            ordered.push(node);
            if rest.is_empty() { break; }
        }
        Ok(ordered)
    }

    fn ring_is_aromatic(&self, submol: &Real, cycle: &[usize]) -> bool {
        let n = self.ctx.n();
        let mut inset = vec![false; n];
        for &c in cycle { inset[c] = true; }
        cycle.iter().all(|&c| {
            submol.adj[c].iter().filter(|&&w| inset[w] && submol.order_of(c, w) == Some(2.0)).count() == 1
        })
    }

    fn estimate(&self, rs: &View, submol: &Real, submol_view: &View) -> Vec<Vec<usize>> {
        let ctx = &self.ctx;
        let ok: Vec<usize> = rs.order.iter().copied().filter(|&v| {
            let os: Vec<f64> = rs.nbrs(submol, v).iter().map(|&w| submol.order_of(v, w).unwrap_or(1.0)).collect();
            os.contains(&1.0) && os.contains(&2.0)
        }).collect();
        let nwcb = ctx.nset(ok);
        let s1 = View::subgraph(ctx, rs, submol_view, nwcb.iter(), None);
        let cb = cycle_basis(ctx, &s1, submol);
        let mut eset: PySet<Edge> = PySet::new();
        for c in &cb {
            for i in 0..c.len() { let e = (c[i], c[(i + 1) % c.len()]); eset.add(ctx.th(e), e); }
        }
        let mut nodes: PySet<usize> = PySet::new();
        for e in eset.iter() { nodes.add(ctx.h(e.0), e.0); nodes.add(ctx.h(e.1), e.1); }
        let induced = nodes.copy();
        let filt: Rc<HashSet<Edge>> = Rc::new(eset.iter().map(|e| ekey(e.0, e.1)).collect());
        let s2 = View::from_set(ctx, &induced, &s1, Some(filt.clone()));
        let matching = max_weight_matching(ctx, &s2, submol, |u, v| submol.order_of(u, v).unwrap_or(1.0));
        let mut arom: PySet<usize> = PySet::new();
        for e in matching.iter() { arom.add(ctx.h(e.0), e.0); arom.add(ctx.h(e.1), e.1); }
        let s3 = View::subgraph(ctx, &s2, &s1, arom.iter(), Some(filt));
        cycle_basis(ctx, &s3, submol)
    }

    fn mark(&mut self, cycle: &[usize], found: &mut HashSet<Edge>) {
        for &v in cycle { self.aromatic[v] = true; }
        for i in 0..cycle.len() {
            let (a, b) = (cycle[i], cycle[(i + 1) % cycle.len()]);
            self.write(a, b, Wr::F15);
            found.insert(ekey(a, b));
        }
    }

    fn dekekulize(&mut self) -> Result<(), ()> {
        let ctx_n = self.ctx.n();
        let ce = self.ctx.nset((0..ctx_n).filter(|&v| self.inp.atoms[v].arom_element));
        let molv = View::of(&self.mol);
        let sv = View::subgraph(&self.ctx, &molv, &molv, ce.iter(), None);
        let mut submol = sv.copy(&self.mol);
        let zero: Vec<Edge> = self.mol.data.iter().filter(|(_, &o)| o == Some(0.0)).map(|(&e, _)| e).collect();
        for (u, v) in zero { if submol.present[u] && submol.adj[u].contains(&v) { submol.remove_edge(u, v); } }
        let submol_view = View::of(&submol);
        for comp in biconnected_components(&self.ctx, &submol_view, &submol) {
            let rs = View::subgraph(&self.ctx, &submol_view, &submol_view, comp.iter(), None);
            let nn = rs.len();
            let ne = rs.edge_list(&submol).len();
            let mut found: HashSet<Edge> = HashSet::new();
            if nn == ne && nn > 0 {
                let c = self.reorder_cycle(&rs, &submol)?;
                if self.ring_is_aromatic(&submol, &c) { self.mark(&c, &mut found); }
            } else if nn <= 30 {
                let approx = self.estimate(&rs, &submol, &submol_view);
                let to_find: HashSet<Edge> = approx.iter()
                    .flat_map(|c| (0..c.len()).map(move |i| ekey(c[i], c[(i + 1) % c.len()]))).collect();
                // collect lazily: stop as soon as the break condition holds
                let mut aromatic_cycles: Vec<Vec<usize>> = vec![];
                let mut fnd: HashSet<Edge> = HashSet::new();
                simple_cycles(&self.ctx, &rs, &submol, 25, |c| {
                    if self.ring_is_aromatic(&submol, c) {
                        aromatic_cycles.push(c.to_vec());
                        for i in 0..c.len() { fnd.insert(ekey(c[i], c[(i + 1) % c.len()])); }
                        if !to_find.is_empty() && to_find.is_subset(&fnd) { return true; }
                    }
                    false
                });
                for c in aromatic_cycles { self.mark(&c, &mut found); }
            } else {
                for c in self.estimate(&rs, &submol, &submol_view) { self.mark(&c, &mut found); }
            }
        }
        Ok(())
    }
}

/// None when pysmiles has to do it (unsupported input, or it raises).
pub fn correct_aromatic_rings(inp: &Input) -> Option<Out> {
    let n = inp.keys.len();
    let ctx = Ctx { keys: inp.keys.clone() };
    let mut mol = Real::new(n);
    for v in 0..n { mol.add_node(v); }
    mol.adj = inp.adj.clone();
    for &(u, v, o) in &inp.edges { mol.data.insert(ekey(u, v), o); }
    let mut st = St { ctx, inp, mol, writes: Default::default(), aromatic: vec![false; n] };

    let arom_atoms = st.ctx.nset((0..n).filter(|&v| inp.atoms[v].aromatic));
    let stars = st.ctx.nset((0..n).filter(|&v| inp.atoms[v].star));
    for &(u, v, o) in &inp.edges { if o == Some(1.5) { st.write(u, v, Wr::Int1); } }
    let mut ds = PySet::new();
    for v in arom_atoms.or(&stars).iter() {
        if inp.atoms[v].star { ds.add(st.ctx.h(v), v); continue; }
        if st.bonds_missing(v).ok()? > 0 { ds.add(st.ctx.h(v), v); }
    }
    let molv = View::of(&st.mol);
    let sv = View::subgraph(&st.ctx, &molv, &molv, ds.iter(), None);
    let mut sub = sv.copy(&st.mol);
    let zero: Vec<Edge> = sub.data.iter().filter(|(_, &o)| o == Some(0.0)).map(|(&e, _)| e).collect();
    for (u, v) in zero { sub.remove_edge(u, v); }
    let is_star = |v: usize| inp.atoms[v].star;
    let subv = View::of(&sub);
    let max_match = max_weight_matching(&st.ctx, &subv, &sub, |u, v| {
        match is_star(u) as u8 + is_star(v) as u8 { 0 => 1.0, 1 => 0.1, _ => 0.1 * 0.1 }
    });
    let mut matched = vec![false; n];
    for e in max_match.iter() { matched[e.0] = true; matched[e.1] = true; }
    let unmatched = sub.order.iter().any(|&v| !matched[v] && !is_star(v));
    let kekule_warning = !max_match.is_empty() && unmatched;
    for e in max_match.iter() {
        if !(is_star(e.0) && is_star(e.1)) { st.write(e.0, e.1, Wr::Int2); }
    }
    st.dekekulize().ok()?;
    let edges = inp.edges.iter().map(|&(u, v, _)| *st.writes.get(&ekey(u, v)).unwrap_or(&Wr::Keep)).collect();
    Some(Out { aromatic: st.aromatic, edges, kekule_warning })
}
