//! Price binary production decisions with a common sequence of ramp limits.
//!
//! The root relaxation gives a lower bound, a loss for each departure
//! from the cheapest box endpoint and a price for unused capacity.
//! For any better solution their sum must fit in the remaining gap.
//! A binding ramp therefore restricts the next output to a narrow
//! interval. Join independent packing components in this interval,
//! fix a period at a time and verify complete plans on the original rows.

use super::{Incumbent, Problem, assess_point, rounding, units, wide_bits};
use join::{Input, Join, Plans};
use model::Model;
pub(super) use model::linked_totals;
use price::{FREE, Prices, Range, Window};
use rounding::{product, sum};

mod join;
mod model;
mod price;
mod profile;
#[cfg(test)]
mod tests;

// Leave room for a reduced cost times a box width, a priced ramp
// slack and their accumulated rounding bounds. Reject more extreme
// scales before they can overflow in a subset or a comparison.
const LIMIT: f64 = 1e60;

struct Work<'a> {
    left: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Work<'_> {
    fn spend(&mut self, n: usize) -> Option<()> {
        let old = self.left;
        self.left = self.left.checked_sub(n)?;

        if old / 4096 != self.left / 4096 && (self.stop)() {
            return None;
        }
        Some(())
    }
}

struct Search<'a> {
    p: &'a Problem,
    ids: &'a [usize],
    m: Model,
    prices: Prices,
    domain: Vec<u8>,
    totals: Vec<Range>,
    intervals: Vec<Range>,
    x: Vec<f64>,
    tolerance: f64,
    join: Join,
    best: f64,
    winner: Option<Incumbent>,
    work: Work<'a>,
}

impl Search<'_> {
    // Substitute the exact production sums at an ambiguous boundary.
    // A rounded output is only a witness. If the witness fails, return
    // to ordinary search instead of discarding a feasible plan.
    fn finish(&mut self) -> Option<()> {
        let p = self.p;
        self.work.spend(p.num_vars() + p.constraints().nnz())?;
        let sign = p.sense().sign();
        let mut lower = sign * p.offset();

        for &j in self.ids {
            let value = self.m.origin[j] + self.m.sign[j] * f64::from(self.domain[j]);
            self.intervals[j] = Range {
                lo: value,
                hi: value,
            };
            self.x[j] = value;

            if value != 0. {
                lower = sum(lower, product(sign * p.objective()[j], value).0).0;
            }
        }
        if lower >= self.best {
            return Some(());
        }

        for (stage, &r) in self.m.stages.iter().zip(&self.totals) {
            let j = stage.total;
            let r = r.plus(self.m.origin[j]);

            if !r.inside(p.var_bounds().lower()[j], p.var_bounds().upper()[j], || {
                stage
                    .choices
                    .iter()
                    .filter(|&&k| self.domain[k] == 1)
                    .map(|&k| [self.m.targets[k], 1.])
                    .chain([[self.m.origin[j], 1.]])
            }) {
                return Some(());
            }
            self.intervals[j] = r;
        }

        for &i in &self.m.sides {
            let mut row = Range::default();
            let (cols, vs) = p.constraints().row(i);

            for (&j, &a) in cols.iter().zip(vs) {
                let r = self.intervals[j as usize];
                let (lo, hi) = if a > 0. { (r.lo, r.hi) } else { (r.hi, r.lo) };
                row = row.add(Range {
                    lo: product(a, lo).0,
                    hi: product(a, hi).1,
                });
            }

            if !row.inside(p.row_bounds().lower()[i], p.row_bounds().upper()[i], || {
                cols.iter().zip(vs).flat_map(|(&k, &a)| {
                    let j = k as usize;
                    let values = &self.m.targets;
                    let states = &self.domain;
                    let stage = self.m.stages.iter().find(|s| s.total == j);

                    stage
                        .into_iter()
                        .flat_map(|s| s.choices.iter())
                        .filter(move |&&k| states[k] == 1)
                        .map(move |&k| [a, values[k]])
                        .chain([[
                            a,
                            if stage.is_none() {
                                self.x[j]
                            } else {
                                self.m.origin[j]
                            },
                        ]])
                })
            }) {
                return Some(());
            }
        }

        for s in &self.m.stages {
            self.x[s.total] = rounding::rounded_pairs(
                s.choices
                    .iter()
                    .map(|&j| [f64::from(self.domain[j]), self.m.targets[j]])
                    .chain([[self.m.origin[s.total], 1.]]),
            );
        }
        let (objective, violation) =
            assess_point(p, p.row_bounds(), &mut self.x, self.ids, self.tolerance)?;

        let cost = sign * objective;

        if cost < self.best
            && self
                .winner
                .as_ref()
                .is_none_or(|old| cost < sign * old.objective)
        {
            self.best = cost.next_up();
            let incumbent = self.winner.get_or_insert_with(|| Incumbent {
                x: Vec::new(),
                objective,
                violation,
            });
            incumbent.objective = objective;
            incumbent.violation = violation;
            incumbent.x.clone_from(&self.x);
        }
        Some(())
    }

    fn visit(&mut self, step: usize, lower: f64, plans: &mut [Plans]) -> Option<()> {
        if lower >= self.best {
            return Some(());
        }
        let Some((here, rest)) = plans.split_first_mut() else {
            return self.finish();
        };
        let gap = sum(self.best, -lower).1;
        let Some(left) =
            self.prices
                .filter(self.p, &self.m, &self.domain, step, gap, &mut self.work)?
        else {
            return Some(());
        };
        let previous = if step == 0 {
            Range::default()
        } else {
            self.totals[step - 1]
        };

        let window = Window::new(step, self.p, &self.m, previous, left)?;
        self.join.choices(
            Input {
                p: self.p,
                m: &self.m,
                step,
                prices: &self.prices,
                window,
            },
            here,
            &mut self.work,
        )?;

        for &j in &self.m.stages[step].choices {
            self.domain[j] = 0;
        }
        for &j in &here.forced {
            self.domain[j] = 1;
        }
        for &(selected, total, paid) in &here.list {
            // The offers are sorted by a lower bound for this stage.
            if sum(lower, paid).0 >= self.best {
                break;
            }
            for &(j, mask) in &here.defaults {
                self.domain[j] = u8::from(mask & selected == 0);
            }
            for k in wide_bits(selected) {
                self.domain[here.choices[k]] = 1;
            }
            self.totals[step] = total;
            // Carry only losses from fixed columns and completed ramps.
            // Recompute empty packing rows after the next propagation.
            let stage = &self.m.stages[step];
            let mut next = lower;

            for &j in &stage.choices {
                next = sum(next, self.prices.loss(j, self.domain[j])).0;
            }
            if let Some(q) = stage.limit {
                next = sum(next, q.charge(previous, total)).0;
            }
            self.visit(step + 1, next, rest)?;

            for k in wide_bits(selected) {
                self.domain[here.choices[k]] = 0;
            }
        }
        for &j in &self.m.stages[step].choices {
            self.domain[j] = FREE;
        }
        Some(())
    }
}

fn extreme(p: &Problem) -> bool {
    p.constraints()
        .values()
        .iter()
        .chain(p.objective())
        .chain([&p.offset()])
        .any(|v| v.abs() > LIMIT)
        || p.row_bounds()
            .lower()
            .iter()
            .chain(p.row_bounds().upper())
            .chain(p.var_bounds().lower())
            .any(|v| v.is_finite() && v.abs() > LIMIT)
}

pub(super) fn profiles(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let (m, _, domain) = Model::read(p, ids, None)?;

    if extreme(p) || stop() {
        return None;
    }
    profile::solve(p, ids, &m, &domain, &stop)
}

pub(super) fn solve(
    p: &Problem,
    ids: &[usize],
    dual: &[f64],
    tolerance: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let (m, dual, domain) = Model::read(p, ids, Some(dual))?;

    if extreme(p) || dual.iter().any(|v| !v.is_finite() || v.abs() > LIMIT) {
        return None;
    }

    if stop() {
        return None;
    }

    let prices = Prices::new(p, &m, dual)?;
    let lower = prices.lower;
    let n = p.num_vars();
    let mut plans: Vec<_> = (0..m.stages.len()).map(|_| Plans::default()).collect();
    let mut search = Search {
        p,
        ids,
        totals: vec![Range::default(); m.stages.len()],
        intervals: vec![Range::default(); n],
        m,
        prices,
        domain,
        x: vec![0.; n],
        tolerance,
        join: Join::default(),
        best: f64::INFINITY,
        winner: None,
        work: Work {
            left: 1 << 28,
            stop: &stop,
        },
    };

    // Widen the initial objective window until a complete traversal
    // finds a plan below its ceiling. No plan is reported after a
    // partial traversal. The width affects work only.
    let scale = (lower - search.prices.base).abs().max(1.);
    let mut width = scale * tolerance.sqrt() * 0.5;

    for _ in 0..16 {
        search.best = sum(lower, width).1;

        if !search.best.is_finite() || stop() {
            return None;
        }
        search.visit(0, lower, &mut plans)?;

        if let Some(point) = search.winner.take() {
            return (!stop()).then_some(point);
        }

        width *= 2.;
    }
    None
}
