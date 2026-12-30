//! A clique of pairwise separated points needs a distinct cell per point.
//! Each axis of length L with separation d takes floor(L/d)+1 cells,
//! including the upper endpoint. Coordinates may be continuous.

use super::{
    Problem,
    integral::Signs,
    rounding::{quotient, sum},
};
use std::collections::{BTreeMap, BTreeSet};

type Point = Vec<u32>;
type Grid = Vec<(i64, i64, i64)>;

#[derive(Default)]
struct Graph {
    neighbors: BTreeMap<Point, BTreeSet<Point>>,
}

impl Graph {
    fn crowded(&self, grid: &Grid, stop: &impl Fn() -> bool) -> bool {
        let mut capacity = 1usize;

        for &(lo, hi, d) in grid {
            let cells = ((hi - lo) / d + 1) as u64;

            if cells > (self.neighbors.len() / capacity) as u64 {
                return false;
            }
            capacity *= cells as usize;
        }

        for (start, adjacent) in &self.neighbors {
            if stop() {
                return false;
            }

            if adjacent.len() < capacity {
                continue;
            }

            let mut clique = vec![start];

            for point in adjacent {
                if clique.iter().all(|p| self.neighbors[*p].contains(point)) {
                    clique.push(point);

                    if clique.len() > capacity {
                        return true;
                    }
                }
            }
        }
        false
    }
}

fn small(x: f64) -> Option<i64> {
    (x.abs() <= (1_u64 << 51) as f64 && x.fract() == 0.).then_some(x as i64)
}

pub(super) fn conflict(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> bool {
    let n = p.num_vars();

    if ids.len() < 2 || ids.len() >= n || n > 8192 || p.num_rows() > 16384 || stop() {
        return false;
    }

    let mut lo = p.var_bounds().lower().to_vec();
    let mut hi = p.var_bounds().upper().to_vec();

    let mut binary = vec![false; n];

    for &j in ids {
        binary[j] = lo[j] >= 0. && hi[j] <= 1.;
    }

    let rows = p.row_bounds();

    let mut gates = vec![None; n];

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return false;
        }
        let (cols, a) = p.constraints().row(i);
        let (l, h) = (rows.lower()[i], rows.upper()[i]);

        if let ([j], [scale]) = (cols, a)
            && *scale != 0.
        {
            let j = *j as usize;
            let (l, h) = if *scale > 0. { (l, h) } else { (h, l) };

            if l.is_finite() {
                lo[j] = lo[j].max(quotient(l, *scale).0);
            }

            if h.is_finite() {
                hi[j] = hi[j].min(quotient(h, *scale).1);
            }
        } else if cols.len() == 3 {
            let mut from = None;
            let mut to = None;
            let mut gate = None;

            for (&j, &v) in cols.iter().zip(a) {
                if binary[j as usize] {
                    gate = Some((j as usize, v));
                } else if v > 0. {
                    to = Some((j, v));
                } else if v < 0. {
                    from = Some((j, -v));
                }
            }
            // Either bit value can impose a distance. Keeping just one
            // implication per column weakens the conflict test safely.
            if let (Some((j, v)), Some((x, vx)), Some((y, vy))) = (gate, from, to)
                && vx == vy
            {
                for active in [false, true] {
                    let shift = if active { -v } else { 0. };
                    let min = if l.is_finite() { sum(l, shift).0 } else { l };
                    let max = if h.is_finite() { sum(h, shift).1 } else { h };

                    if let Some(d) = small(quotient(min.max(-max), vx).0)
                        && d > 0
                    {
                        gates[j] = Some(if min > 0. {
                            (x, y, d, active)
                        } else {
                            (y, x, d, active)
                        });
                        break;
                    }
                }
            }
        }
    }

    if gates.iter().all(Option::is_none) {
        return false;
    }

    // A row implies a separation if the assignment with every
    // direction inactive violates a side. This works with arbitrary
    // signs and weights. Enclose the activity before comparing.
    let mut groups = Vec::new();

    'row: for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return false;
        }
        let (cols, a) = p.constraints().row(i);

        if !(2..=12).contains(&cols.len()) {
            continue;
        }

        let (mut min, mut max) = (0., 0.);

        for (&j, &v) in cols.iter().zip(a) {
            let Some((_, _, _, active)) = gates[j as usize] else {
                continue 'row;
            };

            if !active {
                min = sum(min, v).0;
                max = sum(max, v).1;
            }
        }
        if min > rows.upper()[i] || max < rows.lower()[i] {
            groups.push(cols);
        }
    }

    if groups.is_empty() {
        return false;
    }

    // Each distinct switch set contributes the same disjunction
    // wherever it occurs. Counting its copies as separate groups can
    // make two points share both their first and last incident group.
    groups.sort_unstable();
    groups.dedup();

    // In a clique the coordinates of a point occur in the same separation
    // groups. Use the first and last such groups to orient each axis, and
    // connected components to distinguish even axes with equal lengths.
    // Ties may hide a clique. Every edge still needs a real disjunction.
    let mut axes = Signs::new(n);

    let mut incident = vec![(usize::MAX, 0); n];

    for (i, &cols) in groups.iter().enumerate() {
        if i % 256 == 0 && stop() {
            return false;
        }

        for &j in cols {
            if let Some((x, y, _, _)) = gates[j as usize] {
                axes.join(x as usize, y as usize, false);

                for k in [x, y] {
                    let range = &mut incident[k as usize];
                    range.0 = range.0.min(i);
                    range.1 = i;
                }
            }
        }
    }

    let mut graphs = BTreeMap::<Grid, Graph>::new();
    let mut directions = Vec::new();

    // At least one gate in each group is active. Its row then enforces
    // y - x >= d. Ignore directions impossible even at box extremes.
    'group: for cols in groups {
        if stop() {
            return false;
        }

        directions.clear();

        for &j in cols {
            let Some((x, y, d, _)) = gates[j as usize] else {
                continue 'group;
            };
            let (Some(l), Some(h)) = (small(lo[x as usize]), small(hi[y as usize])) else {
                continue 'group;
            };

            if h - l >= d {
                let key = |k: u32| (incident[k as usize], k);
                let (x, y) = if key(x) < key(y) { (x, y) } else { (y, x) };
                directions.push((axes.root(x as usize).0, d, x, y));
            }
        }

        if directions.is_empty() {
            return true;
        }

        directions.sort_unstable();
        directions.dedup();
        let count = directions.len();
        let mut grid = Vec::with_capacity(count);
        let (mut a, mut b) = (Vec::with_capacity(count), Vec::with_capacity(count));

        for &(_, d, x, y) in &directions {
            let (i, j) = (x as usize, y as usize);

            if lo[i] != lo[j] || hi[i] != hi[j] || hi[i] < lo[i] {
                continue 'group;
            }
            let (Some(l), Some(h)) = (small(lo[i]), small(hi[i])) else {
                continue 'group;
            };
            grid.push((l, h, d));
            a.push(x);
            b.push(y);
        }
        let graph = graphs.entry(grid).or_default();
        graph
            .neighbors
            .entry(a.clone())
            .or_default()
            .insert(b.clone());
        graph.neighbors.entry(b).or_default().insert(a);
    }

    graphs
        .iter()
        .any(|(grid, graph)| graph.crowded(grid, &stop))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    #[test]
    fn separated_points_include_the_upper_boundary_and_need_every_pair() {
        for (((n, missing, reverse), rescale), complement) in [
            (9, false, false),
            (10, false, false),
            (10, true, false),
            (9, false, true),
            (10, false, true),
            (10, true, true),
        ]
        .into_iter()
        .flat_map(|case| [(case, false), (case, true)])
        .flat_map(|case| (0u32..16).map(move |mask| (case, mask)))
        {
            // Interleave axes and reverse only the second coordinate order.
            let x = |i| if reverse { 2 * i } else { i };
            let y = |i| if reverse { 2 * (n - i) - 1 } else { n + i };
            let mut entries = Vec::new();
            let mut lo = Vec::new();
            let mut hi = Vec::new();

            let mut point = vec![0.; 2 * n];

            for i in 0..n {
                point[x(i)] = (i % 3) as f64;
                point[y(i)] = (i / 3 % 3) as f64;

                for j in 0..i {
                    if missing && i == 9 && j == 0 {
                        continue;
                    }

                    let group = lo.len();
                    lo.push(f64::NEG_INFINITY);
                    hi.push(3.);

                    for (x, y) in [(x(i), x(j)), (x(j), x(i)), (y(i), y(j)), (y(j), y(i))] {
                        let r = lo.len();
                        let z = point.len();
                        point.push(f64::from(point[x] - point[y] < 1.));
                        entries.extend([(group, z, 1.), (r, x, 1.), (r, y, -1.), (r, z, 3.)]);
                        lo.push(1.);
                        hi.push(f64::INFINITY);
                    }
                }
            }
            let ids = (2 * n..point.len()).collect::<Vec<_>>();

            let mut upper = vec![1.; point.len()];
            upper[..2 * n].fill(2.);

            if rescale {
                // Repeat the first disjunction after all other pairs.
                // With opposite axis orders, comparing physical row
                // positions alone would cross the first two points.
                entries.extend((2 * n..2 * n + 4).map(|j| (lo.len(), j, 1.)));
                lo.push(f64::NEG_INFINITY);
                hi.push(3.);

                // The singleton bounds, cardinalities and distances may
                // use different units and opposite inequality signs.
                for (j, bound) in upper.iter_mut().take(2 * n).enumerate() {
                    entries.push((lo.len(), j, 1.));
                    lo.push(0.);
                    hi.push(2.);
                    *bound = 4.;
                }

                let scale = |i: usize| [3., -7., 0.5, -0.25, 1.][i % 5];

                for (i, _, value) in &mut entries {
                    *value *= scale(*i);
                }

                for (i, (l, h)) in lo.iter_mut().zip(&mut hi).enumerate() {
                    *l *= scale(i);
                    *h *= scale(i);

                    if scale(i) < 0. {
                        std::mem::swap(l, h);
                    }
                }
            }

            // Try all sixteen choices of active switch values for the
            // four directed separations, including opposite row signs.
            let flipped = |j: usize| j >= 2 * n && (complement >> ((j - 2 * n) % 4)) & 1 != 0;

            for (i, j, a) in &mut entries {
                if flipped(*j) {
                    lo[*i] -= *a;
                    hi[*i] -= *a;
                    *a = -*a;
                }
            }

            for &j in &ids {
                if flipped(j) {
                    point[j] = 1. - point[j];
                }
            }

            let p = Problem::minimize(
                vec![0.; point.len()],
                Csr::from_triplets(lo.len(), point.len(), entries).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; point.len()], upper).unwrap(),
            )
            .unwrap();

            if n == 10 && !missing {
                assert!(conflict(&p, &ids, || false));

                if !matches!(complement, 0 | 5 | 15) {
                    continue;
                }

                let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
                assert_eq!(result.status, MilpStatus::Infeasible);
                assert_eq!(result.nodes, 0);
            } else {
                assert!(super::super::candidate(&p, point, &ids, 0.).is_some());
                assert!(!conflict(&p, &ids, || false));
            }
        }
    }
}
