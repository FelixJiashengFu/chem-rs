//! Ports of networkx `biconnected_components`, `cycle_basis` and the
//! length-bounded undirected `simple_cycles`, in networkx's yield order.
use crate::graph::{Ctx, Gr, Real, View};
use crate::pyset::PySet;
use std::collections::HashMap;

/// `nx.biconnected_components(G)`: each component as the set
/// `set(chain.from_iterable(edges))` (CPython slot order).
pub fn biconnected_components<G: Gr>(ctx: &Ctx, g: &G, base: &Real) -> Vec<PySet<usize>> {
    let n = ctx.n();
    let mut out = vec![];
    let mut visited = vec![false; n];
    for &start in g.nodes() {
        if visited[start] { continue; }
        let mut discovery: HashMap<usize, usize> = HashMap::new();
        let mut low: HashMap<usize, usize> = HashMap::new();
        discovery.insert(start, 0);
        low.insert(start, 0);
        visited[start] = true;
        let mut edge_stack: Vec<(usize, usize)> = vec![];
        let mut edge_index: HashMap<(usize, usize), usize> = HashMap::new();
        // (grandparent, parent, neighbours, next index)
        let mut stack: Vec<(usize, usize, Vec<usize>, usize)> = vec![(start, start, g.nbrs(base, start), 0)];
        while !stack.is_empty() {
            let top = stack.len() - 1;
            let (grandparent, parent) = (stack[top].0, stack[top].1);
            if stack[top].3 < stack[top].2.len() {
                let child = stack[top].2[stack[top].3];
                stack[top].3 += 1;
                if grandparent == child { continue; }
                if visited[child] {
                    if discovery[&child] <= discovery[&parent] {
                        let l = low[&parent].min(discovery[&child]);
                        low.insert(parent, l);
                        edge_index.insert((parent, child), edge_stack.len());
                        edge_stack.push((parent, child));
                    }
                } else {
                    let d = discovery.len();
                    low.insert(child, d);
                    discovery.insert(child, d);
                    visited[child] = true;
                    stack.push((parent, child, g.nbrs(base, child), 0));
                    edge_index.insert((parent, child), edge_stack.len());
                    edge_stack.push((parent, child));
                }
            } else {
                stack.pop();
                if stack.len() > 1 {
                    if low[&parent] >= discovery[&grandparent] {
                        let ind = edge_index[&(grandparent, parent)];
                        out.push(ctx.nset(edge_stack[ind..].iter().flat_map(|&(a, b)| [a, b])));
                        edge_stack.truncate(ind);
                    }
                    let l = low[&parent].min(low[&grandparent]);
                    low.insert(grandparent, l);
                } else if !stack.is_empty() {
                    let ind = edge_index[&(grandparent, parent)];
                    out.push(ctx.nset(edge_stack[ind..].iter().flat_map(|&(a, b)| [a, b])));
                    edge_stack.truncate(ind);
                }
            }
        }
    }
    out
}

/// `nx.cycle_basis(G)`.
pub fn cycle_basis<G: Gr>(ctx: &Ctx, g: &G, base: &Real) -> Vec<Vec<usize>> {
    let n = ctx.n();
    // gnodes = dict.fromkeys(G): popitem() takes the last remaining node
    let mut gnodes: Vec<usize> = g.nodes().to_vec();
    let mut alive = vec![false; n];
    for &v in &gnodes { alive[v] = true; }
    let mut cycles = vec![];
    loop {
        while let Some(&l) = gnodes.last() { if alive[l] { break; } gnodes.pop(); }
        let Some(root) = gnodes.pop() else { break };
        alive[root] = false;
        let mut stack = vec![root];
        let mut pred: Vec<usize> = vec![usize::MAX; n];
        let mut pred_order = vec![root];
        pred[root] = root;
        let mut used: Vec<Option<Vec<usize>>> = vec![None; n];
        used[root] = Some(vec![]);
        while let Some(z) = stack.pop() {
            for nbr in g.nbrs(base, z) {
                if used[nbr].is_none() {
                    pred[nbr] = z;
                    pred_order.push(nbr);
                    stack.push(nbr);
                    used[nbr] = Some(vec![z]);
                } else if nbr == z {
                    cycles.push(vec![z]);
                } else if !used[z].as_ref().unwrap().contains(&nbr) {
                    let pn = used[nbr].clone().unwrap();
                    let mut cycle = vec![nbr, z];
                    let mut p = pred[z];
                    while !pn.contains(&p) { cycle.push(p); p = pred[p]; }
                    cycle.push(p);
                    cycles.push(cycle);
                    used[nbr].as_mut().unwrap().push(z);
                }
            }
        }
        for v in pred_order { alive[v] = false; }
    }
    cycles
}

/// `nx.simple_cycles(G, length_bound)` for an undirected simple graph `g`
/// (a view of `base`), calling `f` on each cycle in networkx's order until
/// it returns true.
pub fn simple_cycles<G: Gr, F: FnMut(&[usize]) -> bool>(ctx: &Ctx, g: &G, base: &Real, length_bound: usize, mut f: F) {
    if length_bound == 0 { return; }
    // self loops: none in a simple molecular graph (yielded first otherwise)
    for &v in g.nodes() { if g.nbrs(base, v).contains(&v) { if f(&[v]) { return; } } }
    if length_bound == 1 { return; }
    // H = nx.Graph((u, v) for u, Gu in G.adj.items() for v in Gu if v != u)
    let mut h = Real::new(ctx.n());
    for &u in g.nodes() { for v in g.nbrs(base, u) { if v != u { h.add_edge(u, v, None); } } }
    if length_bound == 2 { return; }
    let hv = View::of(&h);
    let mut components: Vec<PySet<usize>> =
        biconnected_components(ctx, &hv, &h).into_iter().filter(|c| c.len() >= 3).collect();
    while let Some(c) = components.pop() {
        let hv = View::of(&h);
        // G.subgraph(c): show_nodes(set(G.nbunch_iter(c)))
        let gc = View::subgraph(ctx, &hv, &hv, c.iter(), None);
        let uv = gc.edge_list(&h)[0];
        h.remove_edge(uv.0, uv.1);
        if bounded_cycle_search(ctx, &gc, &h, vec![uv.0, uv.1], length_bound, &mut f) { return; }
        components.extend(biconnected_components(ctx, &gc, &h).into_iter().filter(|c| c.len() >= 3));
    }
}

fn bounded_cycle_search<G: Gr, F: FnMut(&[usize]) -> bool>(ctx: &Ctx, g: &G, base: &Real, mut path: Vec<usize>,
                                                            length_bound: usize, f: &mut F) -> bool {
    let n = ctx.n();
    let mut cache: Vec<Option<std::rc::Rc<Vec<usize>>>> = vec![None; n];
    let mut nb = |v: usize| -> std::rc::Rc<Vec<usize>> {
        if cache[v].is_none() { cache[v] = Some(std::rc::Rc::new(g.nbrs(base, v))); }
        cache[v].clone().unwrap()
    };
    let mut lock: Vec<usize> = vec![length_bound; n];
    for &v in &path { lock[v] = 0; }
    let mut b: Vec<Vec<usize>> = vec![vec![]; n];
    let start = path[0];
    let mut stack: Vec<(std::rc::Rc<Vec<usize>>, usize)> = vec![(nb(*path.last().unwrap()), 0)];
    let mut blen = vec![length_bound];
    while !stack.is_empty() {
        let top = stack.len() - 1;
        let mut pushed = false;
        while stack[top].1 < stack[top].0.len() {
            let w = stack[top].0[stack[top].1];
            stack[top].1 += 1;
            if w == start {
                if f(&path) { return true; }
                *blen.last_mut().unwrap() = 1;
            } else if path.len() < lock[w] {
                path.push(w);
                blen.push(length_bound);
                lock[w] = path.len();
                let nw = nb(w);
                stack.push((nw, 0));
                pushed = true;
                break;
            }
        }
        if pushed { continue; }
        stack.pop();
        let v = path.pop().unwrap();
        let bl = blen.pop().unwrap();
        if let Some(last) = blen.last_mut() { *last = (*last).min(bl); }
        if bl < length_bound {
            let mut relax = vec![(bl, v)];
            while let Some((bl, u)) = relax.pop() {
                let cap = length_bound as i64 - bl as i64 + 1;
                if (lock[u] as i64) < cap {
                    lock[u] = cap as usize;
                    for &w in &b[u] { if !path.contains(&w) { relax.push((bl + 1, w)); } }
                }
            }
        } else {
            for &w in nb(v).iter() { if !b[w].contains(&v) { b[w].push(v); } }
        }
    }
    let _ = ctx;
    false
}
