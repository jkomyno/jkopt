//! Search complete switch assignments in increasing order of certified
//! loss. The smallest pending loss bounds every unexplored descendant.

use super::super::{Bounds, MilpMethod, Solver, Status, prices};
use super::{GateCut, Instant, MilpSolution, Model, Progress, SCALE, Settings, UNIT, candidate};
use std::{cmp::Reverse, collections::BinaryHeap};

struct Frontier {
    flips: Vec<(i128, u128)>,
    ready: BinaryHeap<Reverse<(i128, u128)>>,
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
            ready: BinaryHeap::new(),
            pending: BinaryHeap::from([Reverse((cut.lower, 0, preferred))]),
        }
    }

    fn next_loss(&self) -> i128 {
        self.pending
            .peek()
            .map_or(i128::MAX, |Reverse((b, _, _))| *b)
    }

    fn next_leaf(&self) -> i128 {
        self.ready.peek().map_or(i128::MAX, |Reverse((b, _))| *b)
    }

    fn bound(&self) -> f64 {
        GateCut::unscale(self.next_loss().min(self.next_leaf()))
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
    // When fixed switches leave more spare capacity than the relaxed
    // solution, prices can be too high. A common downward shift keeps
    // relative item densities intact until a price hits zero.
    fn shifted(&mut self) -> GateCut {
        let shift = self.best_prices.iter().sum::<i64>() / (2 * self.best_prices.len() as i64);
        let prices = self
            .best_prices
            .iter()
            .map(|&p| (p - shift).max(0))
            .collect::<Vec<_>>();
        let mut excess = vec![0; prices.len()];
        let mut upper = self.base as i128 * SCALE as i128;
        for (&p, &cap) in prices.iter().zip(&self.capacities) {
            upper += p as i128 * cap as i128;
        }
        for block in &mut self.blocks {
            upper += block.price(&prices, &mut excess) as i128;
        }
        GateCut::capture(upper, &self.blocks)
    }

    fn screen(&self, mask: u128, cap: i64, cut: &GateCut) -> Option<i128> {
        let mut required = 0;
        let mut lower = cut.lower;
        for (k, (block, &(_, cost))) in self.blocks.iter().zip(&cut.costs).enumerate() {
            let on = mask & (1 << k) != 0;
            if on != block.slack.is_some() {
                required += block.ticks;
            }
            if on != (cost < 0) {
                lower += cost.abs() as i128;
            }
        }
        (required <= cap).then_some(lower)
    }

    fn domain(&self, mask: u128) -> Bounds {
        let mut lo = self.problem.var_bounds().lower().to_vec();
        let mut hi = self.problem.var_bounds().upper().to_vec();
        for (k, b) in self.blocks.iter().enumerate() {
            lo[b.gate] = f64::from(mask & (1 << k) != 0);
            hi[b.gate] = lo[b.gate];
            if !b.active(&lo) {
                for item in &b.items {
                    hi[item.col] = 0.;
                }
                if let Some(j) = b.slack {
                    hi[j] = 0.;
                }
            }
        }
        Bounds::new(lo, hi).expect("binary assignment")
    }

    pub fn ranked(
        &mut self,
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
        let shifted = self.shifted();
        result.iterations += 1;
        let mut closed = f64::INFINITY;
        for _ in 0..262144 {
            let bound = frontier.bound();
            if bound >= best
                || settings.expired(start)
                || result.nodes >= nodes.min(4096)
                || result.iterations >= settings.iteration_limit
            {
                break;
            }
            // The shifted bound holds for this assignment alone. Its
            // successors remain ordered by the original additive losses.
            if frontier.next_loss() < frontier.next_leaf() {
                let loss = frontier.next_loss();
                let Some(mask) = frontier.pop() else { break };
                if let Some(lower) = self.screen(mask, cap, &shifted)
                    && GateCut::unscale(lower.max(loss)) < best
                {
                    frontier.ready.push(Reverse((lower.max(loss), mask)));
                }
                continue;
            }
            let Some(Reverse((_, mask))) = frontier.ready.pop() else {
                break;
            };
            solver
                .set_var_bounds(self.domain(mask))
                .expect("original columns");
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
    fn ranked_search_brackets_two_resource_optima_under_limits() {
        use crate::{Bounds, Csr, Problem};
        // Disabled or at least three units total, at most two per resource.
        // With gates fixed the load problem is a bipartite flow with integral
        // capacities, so these four choices include an optimal vertex.
        let mut seed = 17u32;
        let mut reached_limit = false;
        for trial in 0..40 {
            let mut entries = Vec::new();
            let mut lo = vec![f64::NEG_INFINITY; 12];
            let mut hi = vec![0.; 12];
            hi[0] = (trial % 7 + 2) as f64;
            hi[1] = (trial / 7 + 2) as f64;
            let costs = (0..15)
                .map(|_| {
                    seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                    ((seed >> 16) % 13) as f64
                })
                .collect::<Vec<_>>();
            for i in 0..5 {
                let row = 2 + i * 2;
                let col = 3 * i;
                lo[row] = 0.;
                hi[row] = f64::INFINITY;
                entries.extend([(row, col, -3.), (row + 1, col, -4.)]);
                for r in 0..2 {
                    let j = col + 1 + r;
                    entries.extend([(r, j, 2.), (row, j, 2.), (row + 1, j, 2.)]);
                }
            }
            let mut best = 0.0_f64;
            for mut code in 0..1024 {
                let mut used = [0.; 2];
                let mut score = 0.;
                for c in costs.chunks_exact(3) {
                    let (a, b) = [(0., 0.), (1., 2.), (2., 1.), (2., 2.)][code % 4];
                    code /= 4;
                    used[0] += a;
                    used[1] += b;
                    if a > 0. {
                        score += c[0] + (c[1] * a + c[2] * b) / 2.;
                    }
                }
                if used[0] <= hi[0] && used[1] <= hi[1] {
                    best = best.max(score);
                }
            }
            let p = Problem::maximize(
                costs,
                Csr::from_triplets(12, 15, entries).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; 15], vec![1.; 15]).unwrap(),
            )
            .unwrap();
            for (limit, iterations) in [(1, 10000), (100, 162), (100, 10000)] {
                let settings = Settings {
                    iteration_limit: iterations,
                    ..Default::default()
                };
                let result = solve_milp(&p, &[9, 0, 3, 12, 6], settings, limit).unwrap();
                assert!(result.nodes <= limit && result.iterations <= iterations);
                assert!(
                    result.best_bound.unwrap() + 1e-9 >= best,
                    "{result:?}, target {best}"
                );
                assert!(result.incumbent.as_ref().unwrap().objective <= best + 1e-9);
                reached_limit |= result.status == MilpStatus::NodeLimit;
                if limit == 100 && iterations == 10000 {
                    assert_eq!(result.status, MilpStatus::Optimal, "{result:?}");
                    assert!((result.incumbent.unwrap().objective - best).abs() < 1e-9);
                }
            }
        }
        assert!(reached_limit);
    }
}
