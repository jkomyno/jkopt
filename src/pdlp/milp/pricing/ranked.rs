//! Search complete switch assignments in increasing order of certified
//! loss. The smallest pending loss bounds every unexplored descendant.

use super::super::{Bounds, MilpMethod, Solver, Status, prices};
use super::{GateCut, Instant, MilpSolution, Model, Progress, Settings, UNIT, candidate};
use std::{cmp::Reverse, collections::BinaryHeap};

struct Frontier {
    flips: Vec<(i128, u128)>,
    pending: BinaryHeap<Reverse<(i128, usize, u128)>>,
}

impl Frontier {
    fn new(cut: &GateCut) -> Self {
        let mut preferred = 0;
        let mut flips = Vec::new();
        for (i, &(_, cost)) in cut.costs.iter().enumerate() {
            let bit = 1u128 << i;
            if cost < 0 {
                preferred |= bit;
            }
            flips.push((i128::from(cost.abs()), bit));
        }
        flips.sort_unstable();
        Self {
            flips,
            pending: BinaryHeap::from([Reverse((cut.lower, 0, preferred))]),
        }
    }

    fn bound(&self) -> f64 {
        self.pending
            .peek()
            .map_or(f64::INFINITY, |Reverse((b, _, _))| GateCut::unscale(*b))
    }

    fn pop(&mut self) -> Option<u128> {
        let Reverse((lower, k, mask)) = self.pending.pop()?;
        // Append the next flip, or replace the highest flip by it.
        // Every nonempty subset has exactly one such predecessor.
        if let Some(&(cost, bit)) = self.flips.get(k) {
            self.pending
                .push(Reverse((lower + cost, k + 1, mask ^ bit)));
            if k > 0 {
                let (old, last) = self.flips[k - 1];
                self.pending
                    .push(Reverse((lower + cost - old, k + 1, mask ^ bit ^ last)));
            }
        }
        Some(mask)
    }
}

impl Model<'_> {
    fn domain(&self, mask: u128, cap: i64) -> Option<Bounds> {
        let active = |k: usize| (mask & (1 << k) != 0) != self.blocks[k].slack.is_some();
        let required = self
            .blocks
            .iter()
            .enumerate()
            .filter(|(k, _)| active(*k))
            .map(|(_, b)| b.ticks)
            .sum::<i64>();
        if required > cap {
            return None;
        }
        let mut lo = self.problem.var_bounds().lower().to_vec();
        let mut hi = self.problem.var_bounds().upper().to_vec();
        for (k, b) in self.blocks.iter().enumerate() {
            lo[b.gate] = f64::from(mask & (1 << k) != 0);
            hi[b.gate] = lo[b.gate];
            if !active(k) {
                for item in &b.items {
                    hi[item.col] = 0.;
                }
                if let Some(j) = b.slack {
                    hi[j] = 0.;
                }
            }
        }
        Some(Bounds::new(lo, hi).expect("binary assignment"))
    }

    pub fn ranked(
        &self,
        cut: &GateCut,
        start: Instant,
        settings: &Settings,
        nodes: u64,
        result: &mut MilpSolution,
        report: &impl Fn(Progress),
    ) {
        let sign = self.problem.sense().sign();
        let Some(point) = &result.incumbent else {
            return;
        };
        let mut best = sign * point.objective;
        if self.blocks.len() > 128
            || settings.expired(start)
            || result.iterations >= settings.iteration_limit
            || GateCut::unscale(cut.lower) >= best
        {
            return;
        }
        let Ok(mut solver) = Solver::new_simplex(self.problem, settings.clone()) else {
            return;
        };
        solver.settings.tolerance = settings.tolerance.min(1e-8);
        let cap = self.capacities.iter().sum::<i64>() * UNIT;
        let mut frontier = Frontier::new(cut);
        let mut closed = f64::INFINITY;
        for _ in 0..65536 {
            let bound = frontier.bound();
            if bound >= best
                || settings.expired(start)
                || result.nodes >= nodes.min(4096)
                || result.iterations >= settings.iteration_limit
            {
                break;
            }
            let Some(mask) = frontier.pop() else { break };
            let Some(domain) = self.domain(mask, cap) else {
                continue;
            };
            solver.set_var_bounds(domain).expect("original columns");
            solver.settings.iteration_limit = settings.iteration_limit - result.iterations;
            solver.settings.time_limit = settings
                .time_limit
                .map(|t| t.saturating_sub(start.elapsed()));
            result.method = MilpMethod::BranchAndBound;
            result.nodes += 1;
            let mut lp = solver.solve();
            result.iterations += lp.iterations;
            let node = solver.problem();
            if lp.status == Status::Infeasible
                && lp.certificate.as_ref().is_some_and(|c| c.verify(node))
            {
                continue;
            }
            prices::project(node, &mut lp.y);
            let lower =
                prices::bound(node, node.var_bounds(), &lp.y, None).map_or(bound, |b| b.max(bound));
            closed = closed.min(lower);
            if lp.status == Status::Optimal
                && let Some(pt) = candidate(self.problem, lp.x, self.ids, solver.settings.tolerance)
                && sign * pt.objective < best
            {
                best = sign * pt.objective;
                result.incumbent = Some(pt);
            }
            result.best_bound = Some(sign * closed.min(frontier.bound()).min(best));
            if settings.control.is_some() {
                report(result.progress());
            }
            if lp.status != Status::Optimal {
                break;
            }
        }
        result.best_bound = Some(sign * closed.min(frontier.bound()).min(best));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::pricing::{SCALE, tests::instance};
    use crate::{MilpStatus, solve_milp};

    #[test]
    fn sorted_losses_visit_every_assignment_once_including_ties() {
        let cut = GateCut {
            lower: -12,
            costs: vec![(2, 0), (4, -5), (1, 5), (7, 3), (8, -1)],
        };
        let mut queue = Frontier::new(&cut);
        let mut seen = [false; 32];
        let mut last = f64::NEG_INFINITY;
        loop {
            let bound = queue.bound();
            assert!(bound >= last);
            let Some(mask) = queue.pop() else { break };
            let loss = cut
                .costs
                .iter()
                .enumerate()
                .filter(|(i, (_, cost))| (mask & (1 << i) != 0) != (*cost < 0))
                .map(|(_, (_, cost))| cost.abs())
                .sum::<i64>();
            assert_eq!(bound, (loss - 12) as f64 / SCALE as f64);
            assert!(!std::mem::replace(&mut seen[mask as usize], true));
            last = bound;
        }
        assert!(seen.into_iter().all(|b| b));
    }

    #[test]
    fn interrupted_frontier_still_bounds_the_optimum() {
        for maximize in [false, true] {
            let p = instance([5., 4., 1., 6.], 3., maximize, 3.);
            let sign = p.sense().sign();
            for limit in [1, 2, 10] {
                let r = solve_milp(&p, &[2, 0], Settings::default(), limit).unwrap();
                assert!(r.nodes <= limit);
                assert!(sign * r.best_bound.unwrap() <= -8. + 1e-10);
                assert!(sign * r.incumbent.as_ref().unwrap().objective >= -8. - 1e-10);
                if limit == 10 {
                    assert_eq!(r.status, MilpStatus::Optimal);
                    assert!((sign * r.incumbent.unwrap().objective + 8.).abs() < 1e-10);
                }
            }
        }
    }
}
