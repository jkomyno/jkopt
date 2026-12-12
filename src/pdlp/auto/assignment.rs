//! Sparse minimum-cost perfect matching with primal and dual recovery.

use super::{Point, Problem};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

pub(super) fn candidate(p: &Problem) -> bool {
    let m = p.num_rows();
    m > 0
        && m.is_multiple_of(2)
        && p.constraints().nnz() == p.num_vars().saturating_mul(2)
        && p.row_bounds().lower() == p.row_bounds().upper()
}

// Normalize each equality by its RHS. Every variable must link two
// different rows with coefficient one on each end. Color each component
// independently so row and column permutations do not affect recognition.
fn graph(p: &Problem) -> Option<(Vec<[usize; 2]>, Vec<usize>)> {
    let (m, n) = (p.num_rows(), p.num_vars());
    let a = p.constraints();
    let vars = p.var_bounds();
    if !candidate(p)
        || vars.lower().iter().any(|&v| v != 0.)
        || vars.upper().iter().any(|&v| v < 1.)
    {
        return None;
    }
    let mut edges = vec![[m; 2]; n];
    for (i, &rhs) in p.row_bounds().lower().iter().enumerate() {
        let (cols, values) = a.row(i);
        if rhs == 0. || cols.is_empty() || values.iter().any(|&v| v != rhs) {
            return None;
        }
        for &j in cols {
            let edge = &mut edges[j as usize];
            if edge[1] != m {
                return None;
            }
            *edge = [i, edge[0]];
        }
    }
    // The nonzero count and the degree cap imply exactly two ends per edge.
    let mut color = vec![None; m];
    let mut left = Vec::with_capacity(m / 2);
    let mut stack = Vec::new();
    for root in 0..m {
        if color[root].is_some() {
            continue;
        }
        color[root] = Some(true);
        stack.push(root);
        while let Some(i) = stack.pop() {
            let side = color[i]?;
            if side {
                left.push(i);
            }
            for &j in a.row(i).0 {
                let edge = &mut edges[j as usize];
                if edge[usize::from(!side)] != i {
                    edge.swap(0, 1);
                }
                let other = edge[usize::from(side)];
                match color[other] {
                    None => {
                        color[other] = Some(!side);
                        stack.push(other);
                    }
                    Some(v) if v == side => return None,
                    _ => {}
                }
            }
        }
    }
    (left.len() == m / 2).then_some((edges, left))
}

pub(super) fn solve(
    p: &Problem,
    iterations: &mut u64,
    limit: u64,
    expired: impl Fn() -> bool,
) -> Option<Point> {
    let m = p.num_rows();
    if (m / 2) as u64 > limit || expired() {
        return None;
    }
    let (edges, left) = graph(p)?;
    let cost = |j: usize| p.sense().sign() * p.objective()[j];
    let mut y = vec![0.; m];
    let mut mate = vec![None::<usize>; m];
    let mut dist = vec![f64::INFINITY; m];
    let mut from = vec![0; m];
    let mut queue = BinaryHeap::new();
    let mut reached = Vec::new();
    let mut touched = Vec::new();
    for &root in &left {
        if expired() {
            return None;
        }
        *iterations += 1;
        // Dual feasibility on the newly introduced left vertex.
        y[root] = p
            .constraints()
            .row(root)
            .0
            .iter()
            .map(|&j| {
                let j = j as usize;
                cost(j) - y[edges[j][1]]
            })
            .fold(f64::INFINITY, f64::min);
        // Only clear right vertices touched by the last search. Every
        // left distance is overwritten on entry to the alternating tree.
        for v in touched.drain(..) {
            dist[v] = f64::INFINITY;
        }
        dist[root] = 0.;
        queue.clear();
        reached.clear();
        let mut u = root;
        let mut end = loop {
            reached.push(u);
            // Matched edges are tight. Crossing one backwards costs zero.
            for &j in p.constraints().row(u).0 {
                let j = j as usize;
                let v = edges[j][1];
                let d = dist[u] + (cost(j) - y[u] - y[v]).max(0.);
                if d < dist[v] {
                    if dist[v].is_infinite() {
                        touched.push(v);
                    }
                    dist[v] = d;
                    from[v] = j;
                    // Nonnegative finite distances have the same ordering
                    // as their bits. Prefer a free endpoint on equal paths.
                    queue.push(Reverse((d.to_bits(), mate[v].is_some(), v)));
                }
            }
            let v = loop {
                let Reverse((bits, _, v)) = queue.pop()?;
                if bits == dist[v].to_bits() {
                    break v;
                }
            };
            let Some(j) = mate[v] else { break v };
            u = edges[j][0];
            dist[u] = dist[v];
            if expired() {
                return None;
            }
        };
        // Shift the prices along the search tree. Its matched edges stay
        // tight and all edges on the augmenting path become tight.
        for &i in &reached {
            let delta = dist[end] - dist[i];
            y[i] += delta;
            if let Some(j) = mate[i] {
                y[edges[j][1]] -= delta;
            }
        }
        loop {
            let j = from[end];
            let i = edges[j][0];
            mate[end] = Some(j);
            let Some(old) = mate[i].replace(j) else { break };
            end = edges[old][1];
        }
    }
    let mut x = vec![0.; p.num_vars()];
    for i in left {
        x[mate[i]?] = 1.;
    }
    for (v, rhs) in y.iter_mut().zip(p.row_bounds().lower()) {
        *v /= rhs;
    }
    Some(Point { x, y })
}
