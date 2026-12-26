//! Sparse minimum-cost perfect matching with primal and dual recovery.

use super::{Point, Problem};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

pub(super) fn candidate(p: &Problem) -> bool {
    let m = p.num_rows();
    m > 0
        && p.constraints().nnz() == p.num_vars().saturating_mul(2)
        && p.row_bounds().lower() == p.row_bounds().upper()
}

pub(in crate::pdlp) struct Graph {
    edges: Vec<[u32; 2]>,
    left: Vec<usize>,
    scale: Vec<f64>,
    // A supply variable fixed to one, its singleton row and its balance row.
    supplies: Vec<(usize, usize, usize)>,
    fixed: Vec<bool>,
}

// Normalize each equality by its RHS. Every variable must link two
// different rows with coefficient one on each end. Color each component
// independently so row and column permutations do not affect recognition.
pub(super) fn graph(p: &Problem) -> Option<Graph> {
    let (m, n) = (p.num_rows(), p.num_vars());
    let a = p.constraints();
    let vars = p.var_bounds();

    if !candidate(p)
        || vars.lower().iter().any(|&v| v != 0.)
        || vars.upper().iter().any(|&v| v < 1.)
    {
        return None;
    }

    let missing = u32::try_from(m).ok()?;
    let mut edges = vec![[missing; 2]; n];

    for (i, &rhs) in p.row_bounds().lower().iter().enumerate() {
        let (cols, values) = a.row(i);

        if cols.is_empty() || (rhs != 0. && values.iter().any(|&v| v != rhs)) {
            return None;
        }

        for &j in cols {
            let edge = &mut edges[j as usize];

            if edge[1] != missing {
                return None;
            }

            *edge = [i as u32, edge[0]];
        }
    }
    // Contract a singleton supply x_s = 1 into sum x_j - x_s = 0.
    // Keep original indices so matching needs no rebuilt model or fill.
    let mut scale = p.row_bounds().lower().to_vec();
    let mut supplies = Vec::new();

    let mut fixed = vec![false; n];

    let mut removed = vec![false; m];

    for (i, rhs) in scale.iter_mut().enumerate() {
        if *rhs != 0. {
            continue;
        }

        let (cols, values) = a.row(i);
        // A job with just one eligible worker is also a singleton. Only
        // the supply has the opposite sign to all other coefficients.
        let positive = values.iter().filter(|&&v| v > 0.).count();
        let mut supply = None;

        for (&j, &v) in cols.iter().zip(values) {
            let j = j as usize;
            let [u, w] = edges[j].map(|row| row as usize);
            let r = if u == i { w } else { u };
            let same_sign = if v > 0. {
                positive
            } else {
                cols.len() - positive
            };

            if same_sign == 1 && a.row(r).0.len() == 1 && p.row_bounds().lower()[r] != 0. {
                supply = Some((j, r, -v));
                break;
            }
        }

        let (j, r, s) = supply?;

        if s == 0.
            || cols.len() < 2
            || cols
                .iter()
                .zip(values)
                .any(|(&k, &v)| k as usize != j && v != s)
        {
            return None;
        }

        *rhs = s;
        fixed[j] = true;
        removed[r] = true;
        supplies.push((j, r, i));
    }

    // The nonzero count and the degree cap imply exactly two ends per edge.
    let mut color = vec![None; m];
    let mut left = Vec::with_capacity(m / 2);
    let mut stack = Vec::new();

    for root in 0..m {
        if removed[root] || color[root].is_some() {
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
                if fixed[j as usize] {
                    continue;
                }
                let edge = &mut edges[j as usize];

                if edge[usize::from(!side)] as usize != i {
                    edge.swap(0, 1);
                }
                let other = edge[usize::from(side)] as usize;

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
    (2 * left.len() + supplies.len() == m).then_some(Graph {
        edges,
        left,
        scale,
        supplies,
        fixed,
    })
}

pub(super) fn solve(
    p: &Problem,
    graph: &Graph,
    iterations: &mut u64,
    limit: u64,
    expired: impl Fn() -> bool,
) -> Option<Point> {
    let m = p.num_rows();

    if expired() {
        return None;
    }

    let Graph {
        edges,
        left,
        scale,
        supplies,
        fixed,
    } = graph;

    if left.len() as u64 > limit {
        return None;
    }

    let cost = |j: usize| p.sense().sign() * p.objective()[j];

    let mut y = vec![f64::INFINITY; m];

    // Estimate job offsets from column means. Use one common half-unit
    // shift before flooring. Newly introduced workers take the best
    // feasible response to these prices, including after each repair.
    // Bound the sum of absolute costs so integer accumulation is exact.
    if cfg!(feature = "assignment-prices")
        && supplies.is_empty()
        && p.objective()
            .iter()
            .all(|c| c.fract() == 0. && c.abs() * (edges.len() as f64) < 2_f64.powi(53))
    {
        y.fill(0.);

        for (j, &[_, v]) in edges.iter().enumerate() {
            y[v as usize] += cost(j);
        }

        for (v, price) in y.iter_mut().enumerate() {
            if *price != 0. {
                *price = (*price / p.constraints().row(v).0.len() as f64 + 0.5).floor();
            }
        }
    } else {
        // Start with feasible prices on the right. Subtracting the cheapest
        // incident cost removes large column offsets before the first search.
        for (j, &[_, v]) in edges.iter().enumerate() {
            if !fixed[j] {
                let v = v as usize;
                y[v] = f64::min(y[v], cost(j));
            }
        }
    }

    let mut mate = vec![None::<usize>; m];

    let mut dist = vec![f64::INFINITY; m];

    let mut from = vec![0; m];
    let mut queue = BinaryHeap::new();
    let mut reached = Vec::new();
    let mut touched = Vec::new();

    for &root in left {
        if expired() {
            return None;
        }

        *iterations += 1;
        // Dual feasibility on the newly introduced left vertex.
        let mut best = f64::INFINITY;
        let mut free = None;

        for &j in p.constraints().row(root).0 {
            let j = j as usize;

            if fixed[j] {
                continue;
            }
            let v = edges[j][1] as usize;
            let price = cost(j) - y[v];

            if price < best {
                best = price;
                free = None;
            }
            if price == best && mate[v].is_none() {
                free = Some(j);
            }
        }
        y[root] = best;

        // A free tight edge is already a shortest augmenting path.
        if let Some(j) = free {
            mate[root] = Some(j);
            mate[edges[j][1] as usize] = Some(j);
            continue;
        }

        // Only clear right vertices touched by the last search. Every
        // left distance is overwritten on entry to the alternating tree.
        for v in touched.drain(..) {
            dist[v] = f64::INFINITY;
        }
        dist[root] = 0.;
        queue.clear();
        reached.clear();

        let mut u = root;
        let mut best_free = f64::INFINITY;
        let mut end = 'search: loop {
            reached.push(u);

            // Matched edges are tight. Crossing one backwards costs zero.
            for &j in p.constraints().row(u).0 {
                let j = j as usize;

                if fixed[j] {
                    continue;
                }
                let v = edges[j][1] as usize;
                let d = dist[u] + (cost(j) - y[u] - y[v]).max(0.);

                if d < best_free && d < dist[v] {
                    if dist[v].is_infinite() {
                        touched.push(v);
                    }
                    dist[v] = d;
                    from[v] = j;

                    // No later path can beat the current search distance.
                    if mate[v].is_none() {
                        if d == dist[u] {
                            break 'search v;
                        }
                        best_free = d;
                    }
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
            u = edges[j][0] as usize;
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
                y[edges[j][1] as usize] -= delta;
            }
        }

        loop {
            let j = from[end];
            let i = edges[j][0] as usize;
            mate[end] = Some(j);
            let Some(old) = mate[i].replace(j) else { break };
            end = edges[old][1] as usize;
        }
    }

    let mut x = vec![0.; p.num_vars()];

    for &i in left {
        x[mate[i]?] = 1.;
    }
    for &(j, r, i) in supplies {
        x[j] = 1.;
        y[r] = cost(j) + y[i];
    }

    for (v, rhs) in y.iter_mut().zip(scale) {
        *v /= rhs;
    }

    Some(Point { x, y })
}
