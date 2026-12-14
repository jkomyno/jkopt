//! Unit assignments competing for pairs of resources. Each activated
//! switch buys one matching. A small subset can certify the full cost.

use super::Problem;

const NONE: usize = usize::MAX;
const MAX: usize = 32;

#[derive(Clone, Copy)]
struct Choice {
    switch: usize,
    rows: [usize; 2],
}

impl Choice {
    fn conflicts(self, other: Self) -> bool {
        self.switch != other.switch || self.rows.iter().any(|i| other.rows.contains(i))
    }
}

// A switch with unit cost gates each capacity row. The other columns
// in the row compete for its single slot. Ignore unrelated constraints.
fn choices(p: &Problem, stop: &impl Fn() -> bool) -> Option<Vec<Choice>> {
    let mut choices = vec![
        Choice {
            switch: NONE,
            rows: [NONE; 2]
        };
        p.num_vars()
    ];

    let c = p.objective();

    for (i, &rhs) in p.row_bounds().upper().iter().enumerate() {
        if i % 512 == 0 && stop() {
            return None;
        }

        if rhs != 0. {
            continue;
        }

        let (js, a) = p.constraints().row(i);
        let Some(k) = a.iter().position(|&v| v == -1.) else {
            continue;
        };
        let switch = js[k] as usize;

        if c[switch] != 1. || a.iter().enumerate().any(|(l, &v)| l != k && v != 1.) {
            continue;
        }

        for &j in js {
            let j = j as usize;

            if j != switch {
                let slot = &mut choices[j];

                if slot.switch == NONE {
                    slot.switch = switch;
                    slot.rows[0] = i;
                } else if slot.switch == switch && slot.rows[1] == NONE {
                    slot.rows[1] = i;
                }
            }
        }
    }

    Some(choices)
}

// Use one switch to propose a graph. An edge names the original
// assignment row. Its endpoints are the two capacity rows it uses.
type Graph = Vec<Vec<(usize, usize)>>;

fn graph(p: &Problem, choices: &[Choice], first: usize) -> Option<Graph> {
    let mut g = vec![vec![]; p.num_rows()];

    for (i, &rhs) in p.row_bounds().lower().iter().enumerate() {
        if rhs != 1. || p.row_bounds().upper()[i] != 1. {
            continue;
        }
        let (js, a) = p.constraints().row(i);

        if js.len() > 16 || a.iter().any(|&v| v != 1.) {
            continue;
        }

        let mut edge = None;

        for &j in js {
            let choice = choices[j as usize];

            if choice.rows[1] == NONE {
                return None;
            }
            if choice.switch == first {
                edge = Some(choice.rows);
            }
        }
        if let Some([u, v]) = edge {
            g[u].push((v, i));
            g[v].push((u, i));
        }
    }

    Some(g)
}

// Every pair of incident edges must conflict under EVERY common
// switch, even if the switch layouts differ or alternatives repeat.
fn verified(p: &Problem, choices: &[Choice], edges: &[usize], conflicts: &[u32]) -> bool {
    for (k, &i) in edges.iter().enumerate() {
        for (l, &j) in edges[..k].iter().enumerate() {
            if conflicts[k] & (1 << l) != 0 {
                for &a in p.constraints().row(i).0 {
                    for &b in p.constraints().row(j).0 {
                        if a == b || !choices[a as usize].conflicts(choices[b as usize]) {
                            return false;
                        }
                    }
                }
            }
        }
    }
    true
}

// Pick the most constrained remaining assignment. Colors have no
// identity in this relaxation, so only try one previously unused color.
fn color(
    neighbors: &[u32],
    mut left: u32,
    used: u32,
    free: &[u32; MAX],
    budget: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    if left == 0 {
        return Some(true);
    }

    *budget = budget.checked_sub(1)?;

    if budget.is_multiple_of(256) && stop() {
        return None;
    }

    let mut scan = left;
    let mut j = left.trailing_zeros() as usize;

    while scan != 0 {
        let k = scan.trailing_zeros() as usize;

        if free[k].count_ones() < free[j].count_ones() {
            j = k;
        }

        scan &= scan - 1;
    }
    left ^= 1 << j;
    let mut colors = (free[j] & used) | (free[j] & !used).isolate_lowest_one();

    while colors != 0 {
        let bit = colors.isolate_lowest_one();
        let mut next = *free;
        let mut blocked = neighbors[j] & left;

        while blocked != 0 {
            next[blocked.trailing_zeros() as usize] &= !bit;
            blocked &= blocked - 1;
        }
        if color(neighbors, left, used | bit, &next, budget, stop)? {
            return Some(true);
        }
        colors ^= bit;
    }
    Some(false)
}

// Iterative depth-first search. Edges on a cycle stay together.
// At a bridge, test only the edges wholly inside the finished block.
fn blocks(g: &Graph, mut test: impl FnMut(&[usize]) -> Option<bool>) -> Option<bool> {
    let mut order = vec![NONE; g.len()];

    let mut low = vec![0; g.len()];
    let mut stack = Vec::new();
    let mut pending = Vec::new();
    let mut time = 0;

    for root in 0..g.len() {
        if g[root].is_empty() || order[root] != NONE {
            continue;
        }
        stack.push((root, NONE, 0));

        while let Some((v, parent, k)) = stack.pop() {
            if k == 0 {
                order[v] = time;
                low[v] = time;
                time += 1;
                pending.push(v);
            }
            if let Some(&(w, edge)) = g[v].get(k) {
                stack.push((v, parent, k + 1));

                if edge != parent {
                    if order[w] == NONE {
                        stack.push((w, edge, 0));
                    } else {
                        low[v] = low[v].min(order[w]);
                    }
                }

                continue;
            }
            if let Some(&(u, _, _)) = stack.last() {
                low[u] = low[u].min(low[v]);
            }

            if low[v] == order[v] {
                let start = pending.iter().rposition(|&w| w == v)?;

                if test(&pending[start..])? {
                    return Some(true);
                }
                pending.truncate(start);
            }
        }
    }
    Some(false)
}

pub(super) fn proves(p: &Problem, ids: &[usize], cost: f64, stop: impl Fn() -> bool) -> bool {
    if p.sense() != crate::Sense::Minimize
        || p.offset() != 0.
        || !(2. ..=16.).contains(&cost)
        || cost.fract() != 0.
        || p.num_rows() > 131072
        || p.constraints().nnz() > 500_000
        || !super::binary(p, ids)
        || p.objective().iter().any(|&v| v != 0. && v != 1.)
        || stop()
    {
        return false;
    }

    let Some(first) = p.objective().iter().position(|&v| v == 1.) else {
        return false;
    };

    let Some(choices) = choices(p, &stop) else {
        return false;
    };
    let Some(g) = graph(p, &choices, first) else {
        return false;
    };

    let mut budget = 100_000;

    let mut incident = vec![0u32; g.len()];

    blocks(&g, |vertices| {
        if stop() {
            return None;
        }

        if vertices.len() > MAX || vertices.len() < 2 {
            return Some(false);
        }

        let mut edges = Vec::new();
        let mut conflicts = [0u32; MAX];

        for &u in vertices {
            for &(v, i) in &g[u] {
                if u < v && vertices.contains(&v) {
                    let j = edges.len();

                    if j == MAX {
                        return Some(false);
                    }

                    edges.push(i);

                    let mut mask = incident[u] | incident[v];
                    conflicts[j] = mask;

                    while mask != 0 {
                        conflicts[mask.trailing_zeros() as usize] |= 1 << j;
                        mask &= mask - 1;
                    }

                    incident[u] |= 1 << j;
                    incident[v] |= 1 << j;
                }
            }
        }
        if edges.len() < cost as usize {
            return Some(false);
        }
        let left = u32::MAX >> (MAX - edges.len());
        let free = [(1 << (cost as usize - 1)) - 1; MAX];
        Some(
            !color(&conflicts, left, 0, &free, &mut budget, &stop)?
                && verified(p, &choices, &edges, &conflicts),
        )
    }) == Some(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    // Each item can choose any of three switches. A pair of endpoints
    // specifies which capacity rows the choice occupies on that switch.
    fn model(items: &[[[usize; 2]; 3]]) -> Problem {
        let n = items.len();
        let mut entries = Vec::new();

        for (i, options) in items.iter().enumerate() {
            for (s, pair) in options.iter().enumerate() {
                let j = 3 + 3 * i + s;
                entries.push((i, j, 1.));

                for &r in pair {
                    entries.push((n + 8 * s + r, j, 1.));
                }
            }
        }
        for i in 0..24 {
            entries.push((n + i, i / 8, -1.));
        }

        let cols = 3 + 3 * n;
        let mut c = vec![0.; cols];
        c[..3].fill(1.);
        let mut lo = vec![f64::NEG_INFINITY; n + 24];

        let mut hi = vec![0.; n + 24];
        lo[..n].fill(1.);
        hi[..n].fill(1.);

        Problem::minimize(
            c,
            Csr::from_triplets(n + 24, cols, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; cols], vec![1.; cols]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn odd_block_beyond_a_bridge_requires_three_identical_matchings() {
        let mut items = [
            [[0, 1]; 3],
            [[1, 2]; 3],
            [[2, 3]; 3],
            [[3, 4]; 3],
            [[4, 2]; 3],
        ];
        let p = model(&items);
        let ids = (0..p.num_vars()).rev().collect::<Vec<_>>();
        assert!(proves(&p, &ids, 3., || false));
        assert!(!proves(&p, &ids, 3., || true));
        assert!(!proves(&p, &ids[1..], 3., || false));
        // Switching just one endpoint makes a two-switch solution possible.
        items[4][2] = [4, 5];
        assert!(!proves(&model(&items), &ids, 3., || false));
    }

    #[test]
    fn a_single_placement_can_satisfy_two_assignments() {
        let p = Problem::minimize(
            vec![1., 1., 0., 0.],
            Csr::from_triplets(
                4,
                4,
                [
                    (0, 2, 1.),
                    (0, 3, 1.),
                    (1, 2, 1.),
                    (1, 3, 1.),
                    (2, 0, -1.),
                    (2, 2, 1.),
                    (2, 3, 1.),
                    (3, 0, -1.),
                    (3, 2, 1.),
                    (3, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![1., 1., f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![1., 1., 0., 0.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();
        assert!(!proves(&p, &[0, 1, 2, 3], 2., || false));
    }

    #[test]
    fn bounded_coloring_matches_labeled_enumeration() {
        let mut state = 77u64;

        for _ in 0..128 {
            let mut conflicts = [0u32; 6];

            for j in 0..6 {
                for k in 0..j {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);

                    if state >> 63 != 0 {
                        conflicts[j] |= 1 << k;
                        conflicts[k] |= 1 << j;
                    }
                }
            }

            for k in 1..=3u32 {
                let feasible = (0..k.pow(6)).any(|mut code| {
                    let mut groups = [0u32; 3];

                    for (j, &mask) in conflicts.iter().enumerate() {
                        let group = &mut groups[(code % k) as usize];

                        if *group & mask != 0 {
                            return false;
                        }

                        *group |= 1 << j;
                        code /= k;
                    }
                    true
                });

                let free = [(1 << k) - 1; MAX];
                assert_eq!(color(&conflicts, 63, 0, &free, &mut 0, &|| false), None);
                assert_eq!(
                    color(&conflicts, 63, 0, &free, &mut 1000, &|| false),
                    Some(feasible)
                );
            }
        }
    }
}
