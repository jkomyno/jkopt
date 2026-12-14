//! Rank switch assignments using two complete pricing passes. Keep a
//! bounded list of LPs and a lower bound on every omitted assignment.

use super::super::{Bounds, MilpMethod, Solver, Status, prices};
use super::{GateCut, Instant, MilpSolution, Model, Progress, SCALE, Settings, UNIT, candidate};
use std::{cmp::Reverse, collections::BinaryHeap};

const KEEP: usize = 64;
const VISITS: usize = 2_000_000;

#[derive(Clone, Copy)]
struct Pattern {
    mask: u128,
    primary: i128,
    shifted: i128,
    load: i64,
}

struct Frontier {
    ready: BinaryHeap<(i128, u128)>,
    omitted: i128,
    visits: usize,
}

impl Frontier {
    fn new(best: f64) -> Self {
        Self {
            ready: BinaryHeap::with_capacity(KEEP + 1),
            omitted: (best * SCALE as f64).ceil() as i128,
            visits: 0,
        }
    }

    // Enumerate subsets of flips in descending index order. Children
    // can only increase the primary loss. The shifted loss and minimum
    // load may decrease, so those tests apply only to this assignment.
    fn visit(&mut self, current: Pattern, flips: &[Pattern], stop: &impl Fn() -> bool) {
        if current.primary >= self.omitted {
            return;
        }
        if self.visits >= VISITS || (self.visits.is_multiple_of(1024) && stop()) {
            self.omitted = current.primary;
            return;
        }
        self.visits += 1;
        let lower = current.primary.max(current.shifted);

        if current.load <= 0 && lower < self.omitted {
            self.ready.push((lower, current.mask));

            if self.ready.len() > KEEP {
                self.omitted = self
                    .omitted
                    .min(self.ready.pop().expect("overflowing queue").0);
            }
        }
        for (i, f) in flips.iter().enumerate() {
            let primary = current.primary + f.primary;

            if primary >= self.omitted {
                break;
            }
            self.visit(
                Pattern {
                    mask: current.mask ^ f.mask,
                    primary,
                    shifted: current.shifted + f.shifted,
                    load: current.load + f.load,
                },
                &flips[..i],
                stop,
            );
        }
    }
}

impl Model<'_> {
    fn patterns(
        &self,
        cut: &GateCut,
        shifted: &GateCut,
        best: f64,
        stop: impl Fn() -> bool,
    ) -> Frontier {
        let mut preferred = Pattern {
            mask: 0,
            primary: cut.lower,
            shifted: shifted.lower,
            load: -self.capacities.iter().sum::<i64>() * UNIT,
        };

        let mut flips = Vec::with_capacity(self.blocks.len());

        for (i, block) in self.blocks.iter().enumerate() {
            let bit = 1u128 << i;
            let cost = cut.costs[i].1;
            let other = shifted.costs[i].1;
            let on = cost < 0;

            if on {
                preferred.mask |= bit;
            }
            let active = on != block.slack.is_some();

            if active {
                preferred.load += block.ticks;
            }

            if on != (other < 0) {
                preferred.shifted += other.abs() as i128;
            }
            flips.push(Pattern {
                mask: bit,
                primary: cost.abs() as i128,
                shifted: if on { -other as i128 } else { other as i128 },
                load: if active { -block.ticks } else { block.ticks },
            });
        }

        flips.sort_unstable_by_key(|f| f.primary);
        let mut frontier = Frontier::new(best);
        frontier.visit(preferred, &flips, &stop);
        frontier
    }

    // When fixed switches leave more spare capacity than the relaxed
    // solution, prices can be too high. A common downward shift keeps
    // relative item densities intact until a price hits zero.
    fn shifted(&self) -> Vec<i64> {
        let shift = self.best_prices.iter().sum::<i64>() / (2 * self.best_prices.len() as i64);
        self.best_prices
            .iter()
            .map(|&p| (p - shift).max(0))
            .collect()
    }

    // Adjust resource prices for this assignment only. Reordering by
    // the resulting bound never changes the bound for omitted patterns.
    fn refine(
        &mut self,
        shifted: &[i64],
        mask: u128,
        mut lower: i128,
        best: f64,
        stop: impl Fn() -> bool,
        remaining: u64,
    ) -> (i128, u64) {
        let mut used = 0;
        let mut prices = shifted.to_vec();
        let mut excess = vec![0; prices.len()];

        for step in 0..11.min(remaining) {
            if stop() {
                break;
            }
            let Some(upper) = self.pass(&prices, &mut excess, Some(mask), &stop) else {
                break;
            };

            used += 1;
            lower = lower.max(-upper);

            if GateCut::unscale(lower) >= best
                || !Self::update(&mut prices, &excess, 0.018 / (1. + 0.3 * step as f64))
            {
                break;
            }
        }
        (lower, used)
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
        let shifted = self.shifted();
        let Some(upper) = self.pass(&shifted, &mut vec![0; shifted.len()], None, || {
            settings.expired(start)
        }) else {
            return;
        };
        let extra = GateCut::capture(upper, &self.blocks);
        result.iterations += 1;

        if result.iterations == settings.iteration_limit || settings.expired(start) {
            return;
        }

        let frontier = self.patterns(cut, &extra, best, || settings.expired(start));
        let mut closed = GateCut::unscale(frontier.omitted);
        let mut queue = frontier
            .ready
            .into_iter()
            .map(|(lower, mask)| Reverse((lower, false, mask)))
            .collect::<BinaryHeap<_>>();

        while let Some(Reverse((lower, refined, mask))) = queue.pop() {
            let bound = GateCut::unscale(lower);

            if bound >= best
                || settings.expired(start)
                || result.nodes >= nodes
                || result.iterations >= settings.iteration_limit
            {
                closed = closed.min(bound);
                break;
            }

            // Reinsert with a stronger conditional bound. The LP is
            // needed only if this assignment still leads the queue.
            if !refined && !queue.is_empty() {
                let remaining = settings.iteration_limit - result.iterations;
                let (next, used) = self.refine(
                    &shifted,
                    mask,
                    lower,
                    best,
                    || settings.expired(start),
                    remaining,
                );
                result.iterations += used;
                queue.push(Reverse((next, true, mask)));
                continue;
            }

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

            if !matches!(
                lp.status,
                Status::Optimal | Status::TimeLimit | Status::IterationLimit
            ) {
                closed = closed.min(bound);
                break;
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
            result.best_bound = Some(sign * closed.min(bound).min(best));

            if settings.control.is_some() {
                report(result.progress());
            }

            if lp.status != Status::Optimal {
                closed = closed.min(bound);
                break;
            }
        }

        result.best_bound = Some(sign * closed.min(best));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MilpStatus, solve_milp};

    #[test]
    fn retained_and_omitted_costs_cover_every_assignment_including_ties() {
        let initial = Pattern {
            mask: 0,
            primary: 0,
            shifted: 11,
            load: 0,
        };

        let flips = (0..10)
            .map(|i| Pattern {
                mask: 1 << i,
                primary: i / 2,
                shifted: i - 6,
                load: 0,
            })
            .collect::<Vec<_>>();

        for width in [5, 10] {
            let mut queue = Frontier::new(1.);
            queue.visit(initial, &flips[..width], &|| false);
            let mut expected = Vec::new();

            for mask in 0..1 << width {
                let mut a = initial.primary;
                let mut b = initial.shifted;

                for f in &flips {
                    if f.mask & mask != 0 {
                        a += f.primary;
                        b += f.shifted;
                    }
                }
                expected.push(a.max(b));
            }
            expected.sort_unstable();
            assert_eq!(
                queue.omitted,
                expected.get(KEEP).copied().unwrap_or(SCALE as i128)
            );
            expected.truncate(KEEP);
            assert_eq!(
                queue
                    .ready
                    .into_sorted_vec()
                    .into_iter()
                    .map(|v| v.0)
                    .collect::<Vec<_>>(),
                expected
            );
        }

        let mut interrupted = Frontier::new(1.);
        interrupted.visit(initial, &flips, &|| true);
        assert_eq!(interrupted.omitted, 0);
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

                for c in costs.as_chunks::<3>().0 {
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
