//! Separate demands inducing recourse from other users of the same
//! resources. Add the separate bounds only when they charge disjoint
//! costs. Reprice surviving pairs together on the original resources.

mod certify;
mod margins;

use margins::Margins;

use super::boxes::{Region, SCALE, Workspace};
use super::prices::ticks;
use super::read::{entries, rhs};
use super::support::{Plan, Supports};
use super::{Incumbent, Kink, Model, Prices, Problem, Q, candidate};

impl Model {
    fn expand(&self, p: &Problem, plan: &Plan, values: &[f64], selected: &[usize]) -> Vec<f64> {
        let mut point = vec![0.; p.num_vars()];

        for (d, j) in self.demands.iter().zip(plan.anchors(0)) {
            point[self.routes[j].flow()] = d.amount as f64;
            point[self.routes[j].switch()] = 1.;
        }
        for (s, &x) in plan.shifts[..plan.len].iter().zip(values) {
            point[self.routes[s.route()].flow()] = x;
            point[self.routes[plan.anchor(s.group())].flow()] -=
                point[self.routes[s.route()].flow()];
            point[self.routes[s.route()].switch()] = 1.;
        }

        self.finish(p, point, selected)
    }

    // Row multipliers on the upper bounds of the price LP are
    // negated route flows. Leave rounding error on the largest
    // route and reconstruct the responses from the primary flows.
    pub(super) fn recover(&self, p: &Problem, prices: &Prices, y: &[f64]) -> Option<Vec<f64>> {
        let y = y.get(..self.routes.len())?;

        if y.iter().any(|v| !v.is_finite()) {
            return None;
        }

        let mut point = vec![0.; p.num_vars()];

        for d in &self.demands {
            let &anchor = d.routes.iter().min_by(|&&j, &&k| {
                y[j].total_cmp(&y[k])
                    .then_with(|| prices.excess[j].cmp(&prices.excess[k]))
            })?;

            let mut rest = d.amount as f64;

            for &k in &d.routes {
                if k != anchor && y[k] < -1e-10 && rest > 0. {
                    let v = (-y[k]).min(rest);
                    point[self.routes[k].flow()] = v;
                    point[self.routes[k].switch()] = 1.;
                    rest -= v;
                }
            }
            point[self.routes[anchor].flow()] = rest;
            point[self.routes[anchor].switch()] = 1.;
        }

        let mut selected = [0usize; 32];

        for (i, r) in self.responses.iter().enumerate().skip(1) {
            selected[i] = *r.branches.iter().min_by(|&&j, &&k| {
                y[j].total_cmp(&y[k])
                    .then_with(|| prices.fee[j].cmp(&prices.fee[k]))
            })?;
        }

        Some(self.finish(p, point, &selected))
    }

    fn finish(&self, p: &Problem, mut point: Vec<f64>, selected: &[usize]) -> Vec<f64> {
        for (r, &j) in self.responses.iter().zip(selected).skip(1) {
            point[self.routes[j].flow()] = self
                .routes
                .iter()
                .zip(&r.takes)
                .filter(|&(_, &v)| v != 0)
                .map(|(r, _)| point[r.flow()])
                .sum();
            point[self.routes[j].switch()] = 1.;
        }

        for z in &self.charges {
            point[z.col] = z
                .faces
                .iter()
                .map(|&(i, s)| {
                    entries(p, i)
                        .filter(|&(j, _)| j != z.col)
                        .fold(rhs(p, (i, s)), |sum, (j, a)| sum - (a / s) * point[j])
                })
                .fold(
                    if z.increment {
                        point[z.col]
                    } else {
                        p.var_bounds().lower()[z.col]
                    },
                    f64::max,
                );
        }

        for gate in &self.routes {
            if gate.sign < 0 {
                let k = gate.switch();
                point[k] = 1. - point[k];
            }
        }
        point
    }

    pub(super) fn search(
        &mut self,
        super::Target { p, ids, tol }: super::Target<'_>,
        prices: &Prices,
        stop: impl Fn() -> bool,
        mut found: impl FnMut(),
        cap: usize,
    ) -> Option<(Incumbent, f64)> {
        for d in &mut self.demands {
            d.routes.sort_unstable_by_key(|&j| prices.unit[j]);
        }

        self.demands[self.feeding..].sort_unstable_by_key(|d| std::cmp::Reverse(d.amount));
        let min_fee = self
            .demands
            .iter()
            .flat_map(|d| &d.routes)
            .map(|&j| prices.fee[j])
            .min()?;

        let max_fee = prices.fee.iter().copied().max()?;
        let limit = (2 * max_fee).max(1);
        let mut work = Workspace::default();
        let mut best = limit;
        let mut head = None;
        let mut points = vec![];
        let feeding = Supports {
            model: self,
            prices,
            end: self.feeding,
            limit,
            truncate: Some(1),
            min_fee,
            stop: &stop,
        };
        feeding.visit(0, &mut |plan| {
            if work.calls >= cap {
                return None;
            }
            if plan.excess < best
                && let Some(domain) = work.prepare(self, prices, plan, false)
            {
                work.cutpoints(domain, &mut points, &[]);

                for &t in &points {
                    let value = work.point(&[], t, best);

                    if value < best {
                        best = value;
                        head = Some((*plan, t));
                    }
                }
            }
            Some(())
        })?;
        let ordinary = Supports {
            end: self.demands.len(),
            limit: (max_fee / 1024).max(1),
            truncate: Some(0),
            ..feeding
        };

        let mut margins = self.margins(prices);
        let mut gap = i64::MAX / 4;
        let mut incumbent = None;
        let mut try_plan = |plan: &Plan, t: Option<i64>, gap: &mut i64| {
            if work.calls >= cap {
                return;
            }

            if plan.excess >= *gap {
                return;
            }
            let Some(domain) = work.prepare(self, prices, plan, true) else {
                return;
            };

            if let Some(t) = t {
                points.clear();
                points.push(t);
            } else {
                work.cutpoints(domain, &mut points, &prices.kinks);
            }

            for &t in &points {
                if work.point(&prices.kinks, t, *gap) < *gap
                    && let Some(point) = candidate(
                        p,
                        self.expand(p, plan, &[t as f64 / SCALE as f64], &work.selected),
                        ids,
                        tol,
                    )
                    && let Some(cost) = ticks(point.objective)
                    && cost - prices.lower < *gap
                {
                    if incumbent.is_none() {
                        found();
                    }

                    *gap = cost - prices.lower;
                    incumbent = Some(point);
                }
            }
        };

        if let Some((head, t)) = head {
            let mut range = Region {
                n: head.len,
                ..Region::default()
            };
            range.lo[0] = t;
            range.hi[0] = t;
            self.ranges(
                prices,
                &mut margins,
                &[(best, head, range)],
                ordinary.limit,
                false,
            );
            let _ = ordinary.filtered(self.feeding, |tail, end| {
                if end == self.feeding {
                    return Some(0);
                }
                let cost = self.penalty(prices, tail, end, &mut margins, gap - best);

                if end < ordinary.end {
                    return Some(if best + cost >= gap {
                        ordinary.limit
                    } else {
                        0
                    });
                }

                if best + cost < gap {
                    try_plan(&head.join(tail, self.feeding)?, Some(t), &mut gap);
                }
                Some(0)
            });
        }

        // A cheap split can force another demand onto an expensive
        // route. If the Cartesian product is small, price single splits
        // jointly at capacity and tariff changes before proving the gap.
        let count = self
            .demands
            .iter()
            .fold(1usize, |n, d| n.saturating_mul(d.routes.len()));

        if gap > 2 * max_fee || count.saturating_mul(p.constraints().nnz()) <= 2_000_000 {
            let single = Supports {
                limit: gap,
                truncate: Some(1),
                ..ordinary
            };

            let mut visits = 0;
            let _ = single.visit(0, &mut |plan| {
                try_plan(plan, None, &mut gap);
                visits += 1;
                (visits < 65536.min(2 * cap)).then_some(())
            });
        }

        let mut point = incumbent?;
        let target = |candidate: &Incumbent| {
            ticks(candidate.objective - 0.5 * tol * candidate.objective.abs().max(1.))
        };
        let mut gap = target(&point)? - prices.lower;
        // An interrupted enumeration leaves the root bound and the
        // independently checked incumbent intact.
        let all = Supports {
            limit: gap,
            truncate: None,
            ..feeding
        };

        let mut lower = prices.lower;

        if gap > 0 {
            let improved = self.certify(
                all,
                &mut work,
                &mut margins,
                cap,
                |plan, values, selected| {
                    if let Some(new) =
                        candidate(p, self.expand(p, plan, &values, selected), ids, tol)
                        && new.objective < point.objective
                        && let Some(level) = target(&new)
                    {
                        point = new;
                        gap = level - prices.lower;
                    }
                    gap
                },
            );
            if let Some(v) = improved {
                lower += v.min(gap).max(0);
            }
        }

        Some((point, (lower as f64 / Q).next_down()))
    }
}
