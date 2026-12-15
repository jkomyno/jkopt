//! Independent sets with unit profits. Search and price each connected
//! component independently, rounding each upper bound before summing.

use super::{Instant, MilpSolution, Problem, Progress, Settings, binary, blocks, candidate};

mod cover;
mod walk;

struct Component {
    columns: Vec<usize>,
    neighbors: Vec<Vec<usize>>,
    chosen: Vec<bool>,
    upper: usize,
}

pub(super) struct Graph(Vec<Component>);

impl Graph {
    pub(super) fn read(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Self> {
        let a = p.constraints();
        let b = p.row_bounds();

        if p.num_vars() > 4096
            || p.num_rows() > 65536
            || a.nnz() != 2 * p.num_rows()
            || p.offset() != 0.
            || !binary(p, ids)
            || p.objective().iter().any(|c| *c * p.sense().sign() != -1.)
        {
            return None;
        }
        for i in 0..p.num_rows() {
            let (_, v) = a.row(i);
            let (lo, hi) = (b.lower()[i], b.upper()[i]);

            if !(v == [1., 1.] && lo <= 0. && hi == 1. || v == [-1., -1.] && lo == -1. && hi >= 0.)
            {
                return None;
            }
        }

        let mut components = Vec::new();

        let mut index = vec![0; p.num_vars()];

        for block in blocks::split(p, &a.transpose(), &[], 4096, &stop)? {
            let n = block.cols.len();

            if n > 512 {
                return None;
            }

            for (k, &j) in block.cols.iter().enumerate() {
                index[j] = k;
            }

            let mut neighbors = vec![Vec::new(); n];

            for r in block.rows {
                let js = a.row(r).0;
                let (u, v) = (index[js[0] as usize], index[js[1] as usize]);
                neighbors[u].push(v);
                neighbors[v].push(u);
            }
            for row in &mut neighbors {
                row.sort_unstable();
                row.dedup();

                if row.len() > 64 {
                    return None;
                }
            }

            let mut chosen = vec![false; n];

            for (i, row) in neighbors.iter().enumerate() {
                if row.iter().all(|&j| !chosen[j]) {
                    chosen[i] = true;
                }
            }
            components.push(Component {
                columns: block.cols,
                neighbors,
                chosen,
                upper: n,
            });
        }

        Some(Self(components))
    }

    fn publish(&self, p: &Problem, ids: &[usize], result: &mut MilpSolution) {
        let mut x = vec![0.; p.num_vars()];
        let mut upper = 0;

        for part in &self.0 {
            upper += part.upper;

            for (&j, &v) in part.columns.iter().zip(&part.chosen) {
                x[j] = f64::from(v);
            }
        }
        result.best_bound = Some(-p.sense().sign() * upper as f64);
        result.incumbent = candidate(p, x, ids, 0.);
    }

    pub(super) fn strengthen(
        mut self,
        p: &Problem,
        ids: &[usize],
        start: Instant,
        settings: &Settings,
        result: &mut MilpSolution,
        report: &impl Fn(Progress),
    ) {
        self.publish(p, ids, result);
        result.first_incumbent_time = result.incumbent.as_ref().map(|_| start.elapsed());
        report(result.progress());
        let stop = || settings.expired(start);

        // Give every component a short search before spending a
        // larger budget on the first unresolved component.
        for part in &mut self.0 {
            if stop() {
                break;
            }
            walk::improve(&part.neighbors, &mut part.chosen, part.upper, 256, &stop);
        }
        self.publish(p, ids, result);
        report(result.progress());

        for part in &mut self.0 {
            if stop() {
                break;
            }

            let chosen = part.chosen.iter().filter(|&&v| v).count();
            let mut step = || {
                if result.iterations >= settings.iteration_limit || stop() {
                    return false;
                }
                result.iterations += 1;
                true
            };
            part.upper = cover::bound(&part.neighbors, chosen, &mut step);

            if result.iterations >= settings.iteration_limit {
                break;
            }
        }

        for part in &mut self.0 {
            if result.iterations >= settings.iteration_limit || stop() {
                break;
            }
            walk::improve(&part.neighbors, &mut part.chosen, part.upper, 32768, &stop);
        }
        self.publish(p, ids, result);
        report(result.progress());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, solve_milp};

    #[test]
    fn signed_components_round_separately_and_keep_isolated_vertices() {
        let mut entries = Vec::new();
        let mut lower = Vec::new();
        let mut upper = Vec::new();

        for component in 0..8 {
            let sign = if component % 2 == 0 { 1. } else { -1. };

            for i in 0..5 {
                let row = lower.len();
                entries.push((row, 5 * component + i, sign));
                entries.push((row, 5 * component + (i + 1) % 5, sign));
                lower.push(if sign > 0. { 0. } else { -1. });
                upper.push(if sign > 0. { 1. } else { 0. });
            }
        }

        let p = Problem::maximize(
            vec![1.; 41],
            Csr::from_triplets(40, 41, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; 41], vec![1.; 41]).unwrap(),
        )
        .unwrap();

        let ids: Vec<_> = (0..41).rev().collect();
        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.best_bound, Some(17.));
        let point = result.incumbent.unwrap();
        assert_eq!(point.objective, 17.);
        assert_eq!(point.x[40], 1.);
    }
}
