//! Bound each joint set of paid routes below the current target.
//! An improved point can reduce this target during enumeration.
//! If any set is unfinished, keep only the independent root bound.

use super::super::SPLITS;
use super::{Margins, Model, Plan, Supports, Workspace};

impl Model {
    pub(super) fn certify(
        &self,
        all: Supports<'_>,
        work: &mut Workspace,
        margins: &mut Margins<'_>,
        cap: usize,
        mut improve: impl FnMut(&Plan, [f64; SPLITS], &[usize]) -> i64,
    ) -> Option<i64> {
        let prices = all.prices;
        let gap = all.limit;
        let mut lowest = gap;
        let mut target = gap;
        // Match effort on a partial plan to the number of possible
        // completions. A small bound here only admits extra plans.
        let width = self.demands[self.feeding..]
            .iter()
            .fold(1usize, |x, d| x.saturating_mul(d.routes.len()))
            .clamp(7, 256);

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
                let v = work.refine(&[], domain, gap, (work.calls + width).min(cap));

                if v < gap {
                    if kept.len() >= 4096 {
                        return None;
                    }
                    kept.push((v, *plan, domain));
                }
            }
            Some(())
        })?;
        kept.sort_unstable_by_key(|&(v, ..)| v);

        if let Some(&(least, ..)) = kept.first() {
            self.ranges(prices, margins, &kept, gap - least, true);
            let others = Supports {
                limit: gap - least,
                truncate: None,
                end: self.demands.len(),
                ..all
            };

            // Cache one interval per surviving first support and
            // active price if the table is small. A missing table
            // only requires recomputing the same intervals.
            let n = margins.terms.len();
            let mut known = Vec::new();

            if n * kept.len() <= 16384 && kept.len() > 1 {
                known.reserve_exact(n * kept.len());

                for (_, head, range) in &kept {
                    known.extend(
                        margins
                            .terms
                            .iter()
                            .map(|m| self.restricted(head, m, range)),
                    );
                }
            }

            // Cheap low-dimensional intersections often tighten
            // the target before any larger sets have to be visited.
            let mut pending = Vec::new();
            let mut test = |work: &mut Workspace, plan: Plan, current: &mut i64| -> Option<()> {
                let mut target = *current;

                if let Some(domain) = work.prepare(self, prices, &plan, true) {
                    let mut v = work.lower(&prices.kinks, &domain, target);

                    if v < target {
                        let mut domain = domain;

                        if !work.contract(&prices.kinks, &mut domain, target, 12) {
                            return Some(());
                        }
                        if domain.n > 3
                            && work.refine(
                                &prices.kinks,
                                domain,
                                target,
                                (work.calls + 4096).min(cap),
                            ) >= target
                        {
                            return Some(());
                        }
                        if work.calls >= cap || (all.stop)() {
                            return None;
                        }

                        if let Some(known) =
                            work.vertices(&prices.kinks, &domain, target, all.stop, |x, choices| {
                                target = improve(&plan, x, choices);
                                target
                            })
                        {
                            v = v.max(known);
                        }

                        if v < target {
                            if (all.stop)() {
                                return None;
                            }

                            v = v.max(work.refine(
                                &prices.kinks,
                                domain,
                                target,
                                (work.calls + 8192).min(cap),
                            ));
                        }
                    }
                    lowest = lowest.min(v);
                }

                *current = target;
                Some(())
            };
            others.filtered(self.feeding, |tail, end| {
                if end == self.feeding {
                    return Some(0);
                }
                let b = self.penalty(prices, tail, end, margins, gap - least);

                if end < others.end {
                    return Some(b - tail.excess);
                }

                for (slot, (price, head, range)) in kept.iter().enumerate() {
                    if b + price >= target {
                        break;
                    }

                    if work.calls >= cap || (all.stop)() {
                        return None;
                    }

                    if kept.len() > 1
                        && self.envelope(
                            tail,
                            head,
                            range,
                            margins,
                            gap - price,
                            known.get(slot * n..).unwrap_or_default(),
                        )
                    {
                        continue;
                    }
                    if head.len + tail.len <= 3 {
                        test(work, head.join(tail, self.feeding)?, &mut target)?;
                    } else {
                        let plan = head.join(tail, self.feeding)?;

                        if let Some(mut domain) = work.prepare(self, prices, &plan, true) {
                            let v = work.lower(&prices.kinks, &domain, target);

                            if v < target && work.contract(&prices.kinks, &mut domain, target, 3) {
                                if pending.len() >= 4096 {
                                    return None;
                                }
                                pending.push((plan.len, v.max(price + b), plan));
                            }
                        }
                    }
                }
                Some(0)
            })?;
            pending.sort_unstable_by_key(|&(d, b, _)| (d, b));

            for (_, b, plan) in pending {
                if b >= target {
                    continue;
                }

                if work.calls >= cap || (all.stop)() {
                    return None;
                }
                test(work, plan, &mut target)?;
            }
        }

        Some(lowest)
    }
}
