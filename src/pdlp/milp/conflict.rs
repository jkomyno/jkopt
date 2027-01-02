//! Binary probing for multiple-choice models with balances and covering rows.
//! Bit k in row j means that choosing k rules out j. Every pass propagates
//! many hypothetical choices together, without touching the LP basis.

use super::bits;
use super::{Problem, odd_cycle};
use crate::pdlp::Solver;

struct Group {
    inside: Vec<usize>,
    outside: Vec<usize>,
}

struct Cover {
    groups: Vec<Group>,
    need: usize,
}

#[derive(Default)]
struct Rules {
    units: Vec<Vec<usize>>,
    balances: Vec<(Vec<usize>, Vec<usize>)>,
    covers: Vec<Cover>,
}

impl Rules {
    fn read(p: &Problem) -> Option<Self> {
        let mut rules = Rules::default();
        let b = p.row_bounds();
        let a = p.constraints();

        let mut owner = vec![usize::MAX; p.num_vars()];

        for i in 0..p.num_rows() {
            if b.lower()[i] != b.upper()[i] {
                continue;
            }
            let (js, vs) = a.row(i);

            if b.upper()[i] == 1. && vs.iter().all(|&v| v == 1.) {
                for &j in js {
                    if owner[j as usize] == usize::MAX {
                        owner[j as usize] = rules.units.len();
                    }
                }

                rules.units.push(js.iter().map(|&j| j as usize).collect());
            } else if b.upper()[i] == 0. && vs.iter().all(|v| v.abs() == 1.) {
                let mut plus = Vec::new();
                let mut minus = Vec::new();

                for (&j, &v) in js.iter().zip(vs) {
                    if v > 0. {
                        plus.push(j as usize);
                    } else {
                        minus.push(j as usize);
                    }
                }
                rules.balances.push((plus, minus));
            }
        }

        if rules.balances.is_empty() || owner.contains(&usize::MAX) {
            return None;
        }

        let mut marked = vec![false; p.num_vars()];
        let mut space = 4 * a.nnz();

        for i in 0..p.num_rows() {
            let need = b.lower()[i];
            let (js, vs) = a.row(i);

            if !(need == 1. || need == 2.)
                || b.upper()[i].is_finite()
                || vs.iter().any(|&v| v != 1.)
            {
                continue;
            }

            let mut ids = js.iter().map(|&j| owner[j as usize]).collect::<Vec<_>>();
            ids.sort_unstable();
            ids.dedup();

            if ids.len() > 12 || ids.len() < need as usize {
                continue;
            }

            for &j in js {
                marked[j as usize] = true;
            }

            let mut groups = Vec::new();

            for id in ids {
                let unit = &rules.units[id];
                space = space.checked_sub(unit.len())?;
                let (inside, outside) = unit
                    .iter()
                    .copied()
                    .partition(|&j| marked[j] && owner[j] == id);
                groups.push(Group { inside, outside });
            }

            for &j in js {
                marked[j as usize] = false;
            }

            rules.covers.push(Cover {
                groups,
                need: need as usize,
            });
        }

        (!rules.covers.is_empty()).then_some(rules)
    }
}

pub(super) struct Conflicts {
    rows: Vec<Vec<u64>>,
}

impl Conflicts {
    pub(super) fn probe(
        p: &Problem,
        integers: &[usize],
        hi: &mut [f64],
        stop: impl Fn() -> bool,
    ) -> Option<Self> {
        let n = p.num_vars();

        if n > 12288
            || p.num_rows() > 1024
            || p.constraints().nnz() > 250000
            || !super::binary(p, integers)
            || stop()
        {
            return None;
        }
        let rules = Rules::read(p)?;
        let words = n.div_ceil(64);
        // At most 18 MiB of packed conflicts. Clear padding bits even
        // when every alternative in a group has already been ruled out.
        let mut full = vec![!0u64; words];
        full[words - 1] >>= words * 64 - n;

        let mut rows = vec![vec![0u64; words]; n];

        for unit in &rules.units {
            let mut mask = vec![0u64; words];

            for &j in unit {
                mask[j / 64] |= 1 << (j % 64);
            }

            for &j in unit {
                for (v, b) in rows[j].iter_mut().zip(&mask) {
                    *v |= b;
                }
                rows[j][j / 64] &= !(1 << (j % 64));
            }
        }

        packing_conflicts(p, &mut rows);
        let mut dead = vec![0u64; words];

        for (j, &u) in hi.iter().enumerate() {
            if u == 0. {
                dead[j / 64] |= 1 << (j % 64);
            }
        }

        let mut bad = vec![0; words];

        let mut one = vec![0; words];

        let mut missing = vec![vec![0; words]; 12];

        for _ in 0..5 {
            if stop() {
                return None;
            }

            // A zero sum on one side forces every term opposite to zero.
            for (a, b) in &rules.balances {
                for (from, to) in [(a, b), (b, a)] {
                    unavailable(&full, &rows, from, &dead, &mut bad);
                    exclude(&mut rows, to, &bad);
                }
            }

            // If at most need-1 other groups can still contribute, this
            // unit must choose inside the cover, excluding its complement.
            for Cover { groups, need } in &rules.covers {
                for (g, s) in groups.iter().zip(&mut missing) {
                    unavailable(&full, &rows, &g.inside, &dead, s);
                }

                for (k, g) in groups.iter().enumerate() {
                    // Consecutive independent words let LLVM vectorize
                    // the zero/one-available recurrences on SIMD targets.
                    bad.copy_from_slice(&full);
                    one.fill(0);

                    for (i, m) in missing[..groups.len()].iter().enumerate() {
                        if i != k {
                            intersect(&mut bad, &mut one, m);
                        }
                    }
                    if *need == 2 {
                        bad.copy_from_slice(&one);
                    }

                    for ((d, &forced), &absent) in dead.iter_mut().zip(&bad).zip(&missing[k]) {
                        *d |= forced & absent;
                    }
                    exclude(&mut rows, &g.outside, &bad);
                }
            }

            if stop() {
                return None;
            }

            // A conflict is symmetric. A self-conflict proves a fixing.
            for j in 0..n {
                if j % 64 == 0 && stop() {
                    return None;
                }
                dead[j / 64] |= rows[j][j / 64] & (1 << (j % 64));

                if dead[j / 64] >> (j % 64) & 1 != 0 {
                    continue;
                }
                for w in 0..words {
                    for k in bits(rows[j][w] & !dead[w]) {
                        rows[64 * w + k][j / 64] |= 1 << (j % 64);
                    }
                }
            }
        }

        for (j, u) in hi.iter_mut().enumerate() {
            if dead[j / 64] >> (j % 64) & 1 != 0 {
                *u = 0.;
            }
        }

        Some(Self { rows })
    }

    pub(super) fn strengthen(
        &self,
        solver: &mut Solver,
        x: &[f64],
        stop: impl Fn() -> bool,
    ) -> Option<()> {
        let hi = solver.problem().var_bounds().upper();

        let mut live = vec![0u64; x.len().div_ceil(64)];
        let mut support = Vec::new();

        for (j, &u) in hi.iter().enumerate() {
            if u > 0. {
                live[j / 64] |= 1 << (j % 64);

                if x[j] > 1e-7 {
                    support.push(j);
                }
            }
        }

        support.sort_by(|&a, &b| x[b].total_cmp(&x[a]));
        let mut cuts = Vec::new();
        let mut rem = live.clone();

        for &j in &support {
            if stop() {
                return None;
            }

            let mut clique = vec![j as u32];
            let mut sum = x[j];

            for ((r, &l), &v) in rem.iter_mut().zip(&live).zip(&self.rows[j]) {
                *r = l & v;
            }

            let mut add = |k: usize, rem: &mut [u64]| {
                rem[k / 64] &= !(1 << (k % 64));
                clique.push(k as u32);

                for (r, &v) in rem.iter_mut().zip(&self.rows[k]) {
                    *r &= v;
                }
            };

            for &k in &support {
                if rem[k / 64] >> (k % 64) & 1 != 0 {
                    sum += x[k];
                    add(k, &mut rem);
                }
            }
            if sum <= 1.000001 {
                continue;
            }

            for w in 0..rem.len() {
                while rem[w] != 0 {
                    let k = 64 * w + rem[w].trailing_zeros() as usize;
                    add(k, &mut rem);
                }
            }

            clique.sort_unstable();
            cuts.push((sum, clique));

            if cuts.len() >= 128 {
                break;
            }
        }

        if cuts.is_empty() {
            let mut edges = Vec::new();

            support.retain(|&j| x[j] < 1. - 1e-7);
            live.fill(0);

            for &j in &support {
                live[j / 64] |= 1 << (j % 64);
            }

            'vertices: for &j in &support {
                if stop() {
                    return None;
                }

                for (w, &word) in self.rows[j].iter().enumerate() {
                    for bit in bits(word & live[w]) {
                        let k = 64 * w + bit;

                        if j < k {
                            edges.push((j, k));

                            if edges.len() == odd_cycle::MAX_EDGES {
                                break 'vertices;
                            }
                        }
                    }
                }
            }
            return super::partition::append_many(solver, odd_cycle::separate(x, &edges, &stop));
        }

        cuts.sort_unstable_by(|a, b| a.1.cmp(&b.1));
        cuts.dedup_by(|a, b| a.1 == b.1);
        cuts.sort_by(|a, b| b.0.total_cmp(&a.0));
        let cuts = cuts
            .into_iter()
            .take(32)
            .map(|(_, c)| {
                let a = vec![1.; c.len()];
                (c, a)
            })
            .collect();

        super::partition::append(solver, cuts, 1.)
    }
}

// A nonnegative packing row forbids any pair that exceeds its capacity.
// The two small integer terms sum exactly, even on a fractional RHS.
fn packing_conflicts(p: &Problem, rows: &mut [Vec<u64>]) {
    for (i, &cap) in p.row_bounds().upper().iter().enumerate() {
        let (js, a) = p.constraints().row(i);

        if !cap.is_finite()
            || js.len() > 128
            || a.iter()
                .any(|&v| !(0.0..=1e9).contains(&v) || v.fract() != 0.)
        {
            continue;
        }
        for (k, &j) in js.iter().enumerate() {
            for (l, &other) in js[..k].iter().enumerate() {
                if a[k] + a[l] > cap {
                    let (u, v) = (j as usize, other as usize);
                    rows[u][v / 64] |= 1 << (v % 64);
                    rows[v][u / 64] |= 1 << (u % 64);
                }
            }
        }
    }
}

fn intersect(none: &mut [u64], one: &mut [u64], missing: &[u64]) {
    for ((n, o), &m) in none.iter_mut().zip(one).zip(missing) {
        *o = (*o & m) | *n;
        *n &= m;
    }
}

fn unavailable(full: &[u64], rows: &[Vec<u64>], cols: &[usize], dead: &[u64], bad: &mut [u64]) {
    bad.copy_from_slice(full);

    for &j in cols {
        if dead[j / 64] >> (j % 64) & 1 == 0 {
            for (b, &r) in bad.iter_mut().zip(&rows[j]) {
                *b &= r;
            }
        }
    }
}

fn exclude(rows: &mut [Vec<u64>], cols: &[usize], bad: &[u64]) {
    for &j in cols {
        for (r, &b) in rows[j].iter_mut().zip(bad) {
            *r |= b;
        }
    }
}

// Bias near-ties slightly toward rounding up. Selecting a column in
// a unit equality rules out all other choices in the same group.
pub(super) fn pivot(x: &[f64], lo: &[f64], hi: &[f64]) -> Option<(usize, f64, f64, f64)> {
    let (j, &v) = x
        .iter()
        .enumerate()
        .filter(|&(j, &v)| lo[j] < hi[j] && v > 1e-6 && v < 1. - 1e-6)
        .min_by(|a, b| (a.1 - 0.51).abs().total_cmp(&(b.1 - 0.51).abs()))?;
    Some((j, 0., 1., v))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn weighted_pair_conflicts_require_nonnegative_other_terms() {
        let p = Problem::minimize(
            vec![0.; 4],
            Csr::from_triplets(
                2,
                4,
                [
                    (0, 0, 4.),
                    (0, 1, 5.),
                    (0, 2, 3.),
                    (1, 0, 9.),
                    (1, 2, 9.),
                    (1, 3, -10.),
                ],
            )
            .unwrap(),
            Bounds::at_most(vec![8., 10.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();

        let mut rows = vec![vec![0]; 4];
        packing_conflicts(&p, &mut rows);
        assert_eq!(rows, [[2], [1], [0], [0]]);
    }

    #[test]
    fn probing_preserves_feasible_choices_and_conflicts_across_word_boundaries() {
        // Three groups and a duplicate membership. Selecting 0 forces 65,
        // so neither 1 nor 64 can supply the required cover in that case.
        let n = 69;
        let entries = (0..n)
            .map(|j| (usize::from(j >= 64) + usize::from(j >= 66), j, 1.))
            .chain([
                (3, 0, 1.),
                (3, 65, -1.),
                (4, 1, 1.),
                (4, 64, 1.),
                (5, 64, 1.),
                (5, 66, 1.),
                (5, 67, 1.),
                (6, 1, 1.),
                (6, 64, 1.),
                (6, 68, 1.),
            ]);

        let p = Problem::minimize(
            vec![1.; n],
            Csr::from_triplets(7, n, entries).unwrap(),
            Bounds::new(
                vec![1., 1., 1., 0., 1., 1., 2.],
                vec![1., 1., 1., 0., f64::INFINITY, 1., f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap();

        let mut hi = vec![1.; n];
        let ints = (0..n).collect::<Vec<_>>();
        let graph = Conflicts::probe(&p, &ints, &mut hi, || false).unwrap();
        assert_eq!(hi[0], 0.);
        let mut kept = 0;

        for i in 0..64 {
            for j in 64..66 {
                for k in 66..69 {
                    let mut x = vec![0.; n];
                    let chosen = [i, j, k];

                    for col in chosen {
                        x[col] = 1.;
                    }

                    if super::super::candidate(&p, x, &ints, 0.).is_some() {
                        kept += 1;

                        for a in chosen {
                            assert_eq!(hi[a], 1.);

                            for b in chosen {
                                assert_eq!(graph.rows[a][b / 64] >> (b % 64) & 1, 0);
                            }
                        }
                    }
                }
            }
        }
        assert!(kept > 0);
    }

    fn cycles(scale: f64, pentagons: usize) -> Problem {
        // Choosing one endpoint of every edge costs two on a triangle,
        // three on a pentagon. The clique cuts close the triangle alone.
        let groups = 128;
        let n = 2 * groups;
        let mut entries: Vec<_> = (0..n).map(|j| (j / 2, j, 1.)).collect();

        let mut lower = vec![1.; groups];
        let mut upper = lower.clone();

        for (start, size) in std::iter::once((0, 3)).chain((0..pentagons).map(|k| (3 + 5 * k, 5))) {
            for i in 0..size {
                let row = lower.len();
                let weight = if size == 3 { 1. } else { scale };
                entries.push((row, 2 * (start + i), weight));
                entries.push((row, 2 * (start + (i + 1) % size), weight));
                lower.push(weight);
                upper.push(f64::INFINITY);
            }
        }
        // Link enough of the remaining pairs to exceed the exact
        // enumerator's local table limit without changing the optimum.
        let rest = 3 + 5 * pentagons;

        for first in rest..rest + 7 {
            let row = lower.len();
            entries.extend([(row, 2 * first, 1.), (row, 2 * first + 2, -1.)]);
            lower.push(0.);
            upper.push(0.);
        }

        Problem::minimize(
            [1., 0.].repeat(groups),
            Csr::from_triplets(lower.len(), n, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn probing_closes_both_pentagons_after_the_triangle() {
        use crate::{MilpStatus, Settings, solve_milp};
        let p = cycles(1., 2);
        let indices = (0..p.num_vars()).collect::<Vec<_>>();
        let result = solve_milp(&p, &indices, Settings::default(), 3).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.incumbent.unwrap().objective, 8.);
    }

    #[test]
    fn odd_cycles_keep_valid_bounds_through_cuts_and_sibling_restores() {
        use crate::{MilpStatus, Settings, solve_milp};
        // Scaling the pentagons keeps their edges outside unit probing.
        let p = cycles(0.5, 2);
        let indices = (0..p.num_vars()).collect::<Vec<_>>();
        let run = |limit| solve_milp(&p, &indices, Settings::default(), limit).unwrap();
        let root = run(1);
        assert_eq!(root.status, MilpStatus::NodeLimit);
        // The LP costs 6.5. The objective cut rounds it up to seven.
        assert_eq!(root.best_bound, Some(7.));
        let solved = run(100);
        assert_eq!(solved.status, MilpStatus::Optimal);
        assert_eq!(solved.incumbent.as_ref().unwrap().objective, 8.);
        assert!(solved.nodes <= 3, "{solved:?}");

        // Pricing both directions can now close the two pentagons
        // before restoring a sibling. Use four to exercise backtracking.
        let p = cycles(0.5, 4);
        let run = |limit| solve_milp(&p, &indices, Settings::default(), limit).unwrap();
        let solved = run(100);
        assert_eq!(solved.status, MilpStatus::Optimal);
        assert_eq!(solved.incumbent.as_ref().unwrap().objective, 14.);
        assert!(solved.nodes > 3, "{solved:?}");

        for limit in 2..solved.nodes {
            let partial = run(limit);
            assert_eq!(partial.status, MilpStatus::NodeLimit);
            assert!((12. - 1e-7..=14. + 1e-7).contains(&partial.best_bound.unwrap()));

            if let Some(point) = partial.incumbent {
                assert!(point.objective >= 14.);
            }
        }
    }
}
