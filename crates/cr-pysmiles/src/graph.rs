//! Just enough of networkx's `Graph`, subgraph views and `.copy()` to
//! reproduce their node and neighbour iteration orders.
//!
//! Nodes are internal indices into a universe `0..n`; `keys[i]` is the
//! Python int node key (its hash). Neighbour order is always the order of
//! the underlying real graph's adjacency dict, filtered. Node order of a
//! view follows `FilterAtlas.__iter__`: the filter set's slot order when
//! `2 * len(set) < len(parent)`, the parent's order otherwise.
use crate::pyset::{int_hash, tuple_hash, PySet};
use std::collections::HashMap;

pub type Edge = (usize, usize);

pub fn ekey(u: usize, v: usize) -> Edge { if u < v { (u, v) } else { (v, u) } }

pub struct Ctx { pub keys: Vec<u64> }

impl Ctx {
    pub fn h(&self, i: usize) -> u64 { int_hash(self.keys[i]) }
    pub fn th(&self, e: Edge) -> u64 { tuple_hash(&[self.h(e.0), self.h(e.1)]) }
    pub fn nset<I: IntoIterator<Item = usize>>(&self, it: I) -> PySet<usize> {
        let mut s = PySet::new();
        for i in it { s.add(self.h(i), i); }
        s
    }
    pub fn n(&self) -> usize { self.keys.len() }
}

/// A real `nx.Graph`: ordered node dict, ordered adjacency dicts, edge data.
#[derive(Clone)]
pub struct Real {
    pub order: Vec<usize>,
    pub present: Vec<bool>,
    pub adj: Vec<Vec<usize>>,
    /// edge 'order' attribute: None = key absent
    pub data: HashMap<Edge, Option<f64>>,
}

impl Real {
    pub fn new(n: usize) -> Self {
        Real { order: vec![], present: vec![false; n], adj: vec![vec![]; n], data: HashMap::new() }
    }
    pub fn add_node(&mut self, u: usize) {
        if !self.present[u] { self.present[u] = true; self.order.push(u); }
    }
    pub fn add_edge(&mut self, u: usize, v: usize, d: Option<f64>) {
        self.add_node(u);
        self.add_node(v);
        if !self.adj[u].contains(&v) { self.adj[u].push(v); }
        if !self.adj[v].contains(&u) { self.adj[v].push(u); }
        self.data.insert(ekey(u, v), d);
    }
    pub fn remove_edge(&mut self, u: usize, v: usize) {
        self.adj[u].retain(|&x| x != v);
        self.adj[v].retain(|&x| x != u);
        self.data.remove(&ekey(u, v));
    }
    pub fn order_of(&self, u: usize, v: usize) -> Option<f64> { self.data.get(&ekey(u, v)).copied().flatten() }
}

/// Graph-like: a real graph or a (possibly nested) subgraph view of one.
#[derive(Clone)]
pub struct View {
    pub order: Vec<usize>,
    pub member: Vec<bool>,
    /// undirected edge filter (normalised keys), None = all edges
    pub edges: Option<std::rc::Rc<std::collections::HashSet<Edge>>>,
}

pub trait Gr {
    fn nodes(&self) -> &[usize];
    fn has(&self, v: usize) -> bool;
    fn nbrs(&self, base: &Real, v: usize) -> Vec<usize>;
    fn len(&self) -> usize { self.nodes().len() }
}

impl Gr for View {
    fn nodes(&self) -> &[usize] { &self.order }
    fn has(&self, v: usize) -> bool { self.member[v] }
    fn nbrs(&self, base: &Real, v: usize) -> Vec<usize> {
        base.adj[v].iter().copied()
            .filter(|&w| self.member[w] && self.edges.as_ref().map_or(true, |e| e.contains(&ekey(v, w))))
            .collect()
    }
}

impl View {
    /// The whole real graph as a view (identity filter).
    pub fn of(base: &Real) -> View {
        View { order: base.order.clone(), member: base.present.clone(), edges: None }
    }

    /// `parent.subgraph(nodes)` where `nodes` is iterated in `nodes_iter`
    /// order; `atlas` is the view whose `_node` the new FilterAtlas wraps
    /// (the real graph for a subgraph of a real graph or of a node view).
    pub fn subgraph(ctx: &Ctx, parent: &View, atlas: &View, nodes_iter: impl IntoIterator<Item = usize>,
                    edges: Option<std::rc::Rc<std::collections::HashSet<Edge>>>) -> View {
        // show_nodes(parent.nbunch_iter(nodes)): set built by add, members of parent only
        let set = ctx.nset(nodes_iter.into_iter().filter(|&v| parent.member[v]));
        Self::from_set(ctx, &set, atlas, edges)
    }

    /// subgraph_view(atlas, filter_node=show_nodes-with-`set`, filter_edge=edges)
    pub fn from_set(ctx: &Ctx, set: &PySet<usize>, atlas: &View,
                    edges: Option<std::rc::Rc<std::collections::HashSet<Edge>>>) -> View {
        let mut member = vec![false; ctx.n()];
        for v in set.iter() { if atlas.member[v] { member[v] = true; } }
        let order = if 2 * set.len() < atlas.len() {
            set.iter().filter(|&v| atlas.member[v]).collect()
        } else {
            atlas.order.iter().copied().filter(|&v| member[v]).collect()
        };
        View { order, member, edges }
    }

    /// EdgeView iteration order.
    pub fn edge_list(&self, base: &Real) -> Vec<Edge> {
        let mut seen = vec![false; self.member.len()];
        let mut out = vec![];
        for &n in &self.order {
            for w in self.nbrs(base, n) { if !seen[w] { out.push((n, w)); } }
            seen[n] = true;
        }
        out
    }

    /// `self.copy()` as a new real graph (data copied from `base`).
    pub fn copy(&self, base: &Real) -> Real {
        let mut g = Real::new(self.member.len());
        for &n in &self.order { g.add_node(n); }
        for &u in &self.order {
            for v in self.nbrs(base, u) {
                let d = base.data.get(&ekey(u, v)).copied().flatten();
                g.add_edge(u, v, d);
            }
        }
        g
    }

    pub fn degree(&self, base: &Real, v: usize) -> usize { self.nbrs(base, v).len() }
}
