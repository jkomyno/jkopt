//! Separate demands inducing recourse from other users of the same
//! resources. Add the separate bounds only when they charge disjoint
//! costs. Reprice surviving pairs together on the original resources.

use super::boxes::{SCALE, Workspace};
use super::prices::ticks;
use super::read::{entries, rhs};
use super::support::{Plan, Supports};
use super::{GROUPS, Incumbent, Kink, Model, Prices, Problem, Q, candidate};

struct Margin<'a> {
    kink: &'a Kink,
    slope: &'a [i64],
    // Add these load intervals for every group without a chosen support.
    suffix: [(i64, i64); GROUPS + 1],
}

impl Model {
    // Limit the load from the feeding demands and all responses by
    // comparing the kink slope with each nonnegative capacity row.
    fn margins<'a>(&self, prices: &'a Prices) -> Vec<Margin<'a>> {
        let routes: Vec<_> = self.demands[..self.feeding]
            .iter()
            .flat_map(|d| &d.routes)
            .chain(self.responses[1..].iter().flat_map(|r| &r.branches))
            .copied()
            .collect();

        let total = self.demands[..self.feeding]
            .iter()
            .map(|d| d.amount)
            .sum::<i64>();

        let mut margins = Vec::with_capacity(prices.kinks.len());
        let mut terms = Vec::with_capacity(routes.len());

        for (i, kink) in prices.kinks.iter().enumerate() {
            let slope = prices.slope(i);

            terms.clear();
            terms.extend(routes.iter().copied().filter(|&j| slope[j] != 0));
            let mut ceiling = 2 * total * terms.iter().map(|&j| slope[j]).max().unwrap_or(0);

            'cap: for row in self.responses.iter().flat_map(|r| &r.limits) {
                let mut upper = 0;

                for &j in &terms {
                    let a = self.load(row)[j] as i128;

                    if a == 0 {
                        continue 'cap;
                    }
                    let bound = (row.capacity as i128 * slope[j] as i128 + a - 1) / a;

                    if bound >= ceiling as i128 {
                        continue 'cap;
                    }
                    upper = upper.max(bound as i64);
                }
                ceiling = upper;
            }

            let mut suffix = [(0, ceiling); GROUPS + 1];

            for i in (self.feeding..self.demands.len()).rev() {
                let d = &self.demands[i];
                let lo = d.routes.iter().map(|&j| slope[j]).min().unwrap();
                let hi = d.routes.iter().map(|&j| slope[j]).max().unwrap();
                suffix[i] = (
                    suffix[i + 1].0 + d.amount * lo,
                    suffix[i + 1].1 + d.amount * hi,
                );
            }

            margins.push(Margin {
                kink,
                slope,
                suffix,
            });
        }

        margins.sort_unstable_by_key(|m| std::cmp::Reverse(m.kink.fraction));

        margins
    }

    fn penalty(&self, plan: &Plan, end: usize, margins: &[Margin<'_>], cut: i64) -> i64 {
        let mut score = plan.excess;

        for m in margins {
            let a = m.slope;
            // Bound every paid shift independently over its full range.
            let assigned = self.demands[self.feeding..end]
                .iter()
                .zip(plan.anchors(self.feeding))
                .map(|(d, j)| d.amount * a[j])
                .sum::<i64>();

            let (mut lo, mut hi) = m.suffix[end];

            for s in &plan.shifts[..plan.len] {
                let delta =
                    self.demands[s.group()].amount * (a[s.route()] - a[plan.anchor(s.group())]);
                lo += delta.min(0);
                hi += delta.max(0);
            }
            lo += assigned;
            hi += assigned;
            score += m.kink.residual(lo, hi);

            if score >= cut {
                break;
            }
        }

        score
    }

    fn expand(&self, p: &Problem, plan: &Plan, x: i64, selected: &[usize]) -> Vec<f64> {
        let mut point = vec![0.; p.num_vars()];

        for (d, j) in self.demands.iter().zip(plan.anchors(0)) {
            point[self.column[j]] = d.amount as f64;
            point[self.gate[j]] = 1.;
        }
        if plan.len == 1 {
            let s = plan.shifts[0];
            point[self.column[s.route()]] = x as f64 / SCALE as f64;
            point[self.column[plan.anchor(s.group())]] -= point[self.column[s.route()]];
            point[self.gate[s.route()]] = 1.;
        }

        for (r, &j) in self.responses.iter().zip(selected).skip(1) {
            point[self.column[j]] = self
                .column
                .iter()
                .zip(&r.takes)
                .filter(|&(_, &v)| v != 0)
                .map(|(&k, _)| point[k])
                .sum();
            point[self.gate[j]] = 1.;
        }

        for z in &self.charges {
            point[z.col] = z
                .faces
                .iter()
                .map(|&(i, s)| {
                    entries(p, i)
                        .filter(|&(j, _)| j != z.col)
                        .fold(rhs(p, (i, s)), |sum, (j, a)| sum - s * a * point[j])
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
        let limit = 2 * max_fee;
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

        let margins = self.margins(prices);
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
                    && let Some(point) =
                        candidate(p, self.expand(p, plan, t, &work.selected), ids, tol)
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
            let _ = ordinary.visit(self.feeding, &mut |tail| {
                let cost = self.penalty(tail, self.demands.len(), &margins, gap - best);

                if best + cost < gap {
                    try_plan(&head.join(tail, self.feeding)?, Some(t), &mut gap);
                }
                Some(())
            });
        }

        // A cheap split can force another demand onto an expensive
        // route. If the Cartesian product is small, price single splits
        // jointly at capacity and tariff changes before proving the gap.
        let count = self
            .demands
            .iter()
            .fold(1usize, |n, d| n.saturating_mul(d.routes.len()));

        if gap == i64::MAX / 4 || count.saturating_mul(p.constraints().nnz()) <= 2_000_000 {
            let single = Supports {
                limit: gap,
                truncate: Some(1),
                ..ordinary
            };

            let mut visits = 0;
            let _ = single.visit(0, &mut |plan| {
                try_plan(plan, None, &mut gap);
                visits += 1;
                (visits < 8192.min(2 * cap)).then_some(())
            });
        }

        let point = incumbent?;
        let threshold = ticks(point.objective - 0.5 * tol * point.objective.abs().max(1.))?;
        let gap = threshold - prices.lower;
        // An interrupted enumeration leaves the root bound and the
        // independently checked incumbent intact.
        let all = Supports {
            limit: gap,
            truncate: None,
            ..feeding
        };
        let lower = if gap > 0 && self.certify(all, &mut work, &margins, cap).is_some() {
            threshold
        } else {
            prices.lower
        };
        Some((point, (lower as f64 / Q).next_down()))
    }

    fn certify(
        &self,
        all: Supports<'_>,
        work: &mut Workspace,
        margins: &[Margin<'_>],
        cap: usize,
    ) -> Option<()> {
        let prices = all.prices;
        let gap = all.limit;
        let mut kept = Vec::new();
        all.visit(0, &mut |plan| {
            if work.calls >= cap {
                return None;
            }
            if let Some(domain) = work.prepare(self, prices, plan, false) {
                let mut domain = domain;

                if domain.n != 0 && !work.contract(&[], &mut domain, gap, 8) {
                    return Some(());
                }
                let v = work.refine(&[], domain, gap, (work.calls + 256).min(cap));

                if v < gap {
                    if kept.len() >= 4096 {
                        return None;
                    }
                    kept.push((v, *plan));
                }
            }
            Some(())
        })?;
        kept.sort_unstable_by_key(|&(v, _)| v);

        if let Some(&(least, _)) = kept.first() {
            let others = Supports {
                limit: gap - least,
                truncate: None,
                end: self.demands.len(),
                ..all
            };

            let skip = |plan: &Plan, end: usize| {
                end > self.feeding && self.penalty(plan, end, margins, gap - least) >= gap - least
            };
            others.filtered(self.feeding, skip, &mut |tail| {
                let b = self.penalty(tail, self.demands.len(), margins, gap - least);

                for (price, head) in &kept {
                    if b + price >= gap {
                        break;
                    }

                    if work.calls >= cap || (all.stop)() {
                        return None;
                    }

                    let plan = head.join(tail, self.feeding)?;

                    if let Some(mut domain) = work.prepare(self, prices, &plan, true) {
                        if domain.n != 0 && !work.contract(&prices.kinks, &mut domain, gap, 12) {
                            continue;
                        }
                        let value =
                            work.refine(&prices.kinks, domain, gap, (work.calls + 8192).min(cap));

                        if value < gap {
                            return None;
                        }
                    }
                }
                Some(())
            })?;
        }
        Some(())
    }
}
