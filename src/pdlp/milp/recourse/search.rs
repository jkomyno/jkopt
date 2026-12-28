//! Separate demands inducing recourse from other users of the same
//! resources. Add the separate bounds only when they charge disjoint
//! costs. Reprice surviving pairs together on the original resources.

use super::boxes::{SCALE, Workspace};
use super::prices::ticks;
use super::read::{entries, rhs};
use super::support::{Plan, Supports};
use super::{Incumbent, Kink, Model, Prices, Problem, Q, candidate};

struct Margin<'a> {
    kink: &'a Kink,
    ceiling: i64,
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
        let mut margins = Vec::new();
        for kink in &prices.kinks {
            let terms: Vec<_> = routes
                .iter()
                .copied()
                .filter(|&j| kink.slope[j] != 0)
                .collect();
            let mut ceiling = 2 * total * terms.iter().map(|&j| kink.slope[j]).max().unwrap_or(0);
            'cap: for row in self.responses.iter().flat_map(|r| &r.limits) {
                let mut upper = 0;
                for &j in &terms {
                    let a = row.load[j] as i128;
                    if a == 0 {
                        continue 'cap;
                    }
                    let bound = (row.capacity as i128 * kink.slope[j] as i128 + a - 1) / a;
                    if bound >= ceiling as i128 {
                        continue 'cap;
                    }
                    upper = upper.max(bound as i64);
                }
                ceiling = upper;
            }
            margins.push(Margin { kink, ceiling });
        }
        margins.sort_unstable_by_key(|m| std::cmp::Reverse(m.kink.fraction));
        margins
    }

    fn penalty(&self, plan: &Plan, margins: &[Margin<'_>], cut: i64) -> i64 {
        let mut score = plan.excess;
        for m in margins {
            let a = &m.kink.slope;
            let mut lo = 0;
            let mut hi = m.ceiling;
            for (i, d) in self.demands.iter().enumerate().skip(self.feeding) {
                let mut l = a[plan.anchor[i]];
                let mut h = l;
                for s in &plan.shifts[..plan.len] {
                    if s.group == i {
                        l = l.min(a[s.route]);
                        h = h.max(a[s.route]);
                    }
                }
                lo += l * d.amount;
                hi += h * d.amount;
            }
            score += m.kink.residual(lo, hi);
            if score >= cut {
                break;
            }
        }
        score
    }

    fn expand(&self, p: &Problem, plan: &Plan, x: i64, selected: &[usize]) -> Vec<f64> {
        let mut point = vec![0.; p.num_vars()];
        for (d, &j) in self.demands.iter().zip(&plan.anchor) {
            point[j] = d.amount as f64;
            point[self.gate[j]] = 1.;
        }
        if plan.len == 1 {
            let s = plan.shifts[0];
            point[s.route] = x as f64 / SCALE as f64;
            point[plan.anchor[s.group]] -= point[s.route];
            point[self.gate[s.route]] = 1.;
        }
        for (r, &j) in self.responses.iter().zip(selected).skip(1) {
            point[j] = point
                .iter()
                .zip(&r.takes)
                .filter(|&(_, &v)| v != 0)
                .map(|(&v, _)| v)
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
                .fold(p.var_bounds().lower()[z.col], f64::max);
        }
        point
    }

    pub(super) fn search(
        mut self,
        p: &Problem,
        ids: &[usize],
        tol: f64,
        prices: &Prices,
        stop: impl Fn() -> bool,
        mut found: impl FnMut(),
    ) -> Option<(Incumbent, f64)> {
        for d in &mut self.demands {
            d.routes.sort_unstable_by_key(|&j| prices.unit[j]);
        }
        let max_fee = prices.fee.iter().copied().max()?;
        let limit = 2 * max_fee;
        let mut work = Workspace::default();
        let mut best = limit;
        let mut head = None;
        let mut points = vec![];
        let feeding = Supports {
            model: &self,
            prices,
            end: self.feeding,
            limit,
            truncate: Some(1),
            stop: &stop,
        };
        feeding.visit(0, &mut |plan| {
            if plan.excess < best
                && let Some(domain) = work.prepare(&self, prices, plan, false)
            {
                work.cutpoints(domain, &mut points);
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
        let (head, t) = head?;
        let ordinary = Supports {
            end: self.demands.len(),
            limit: (max_fee / 1024).max(1),
            truncate: Some(0),
            ..feeding
        };
        let margins = self.margins(prices);
        let mut choices = vec![];
        ordinary.visit(self.feeding, &mut |tail| {
            let cost = self.penalty(tail, &margins, limit);
            if cost < limit {
                if choices.len() >= 24_576 {
                    return None;
                }
                choices.push((cost, *tail));
            }
            Some(())
        })?;
        choices.sort_unstable_by_key(|&(cost, _)| cost);
        let mut gap = limit;
        let mut incumbent = None;
        for (cost, tail) in choices {
            if best + cost >= gap || stop() {
                break;
            }
            let plan = head.join(&tail, self.feeding)?;
            if work.prepare(&self, prices, &plan, true).is_some()
                && work.point(&prices.kinks, t, gap) < gap
                && let Some(point) =
                    candidate(p, self.expand(p, &plan, t, &work.selected), ids, tol)
            {
                let v = ticks(point.objective)? - prices.lower;
                if v < gap {
                    if incumbent.is_none() {
                        found();
                    }
                    gap = v;
                    incumbent = Some(point);
                }
            }
        }
        let point = incumbent?;
        let threshold = ticks(point.objective - 0.5 * tol * point.objective.abs().max(1.))?;
        let gap = threshold - prices.lower;
        let mut kept = Vec::new();
        let all = Supports {
            limit: gap,
            truncate: None,
            ..feeding
        };
        all.visit(0, &mut |plan| {
            if let Some(domain) = work.prepare(&self, prices, plan, false) {
                let v = work.refine(&[], domain, gap, work.calls + 256);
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
                ..ordinary
            };
            others.visit(self.feeding, &mut |tail| {
                let b = self.penalty(tail, &margins, gap - least);
                for (price, head) in &kept {
                    if b + price >= gap {
                        break;
                    }
                    if work.calls > 1_000_000 || stop() {
                        return None;
                    }
                    let plan = head.join(tail, self.feeding)?;
                    if let Some(domain) = work.prepare(&self, prices, &plan, true) {
                        let value = work.refine(&prices.kinks, domain, gap, work.calls + 8192);
                        if value < gap {
                            return None;
                        }
                    }
                }
                Some(())
            })?;
        }
        Some((point, (threshold as f64 / Q).next_down()))
    }
}
