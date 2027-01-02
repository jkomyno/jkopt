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
    x: Vec<f64>,
    tolerance: f64,
    join: Join,
    best: f64,
    winner: Option<Incumbent>,
    work: Work<'a>,
}

// Keep two different lower bounds. The prices bound the remaining
// search. The actual costs of selected choices test a complete plan
// before constructing all its original coordinates.
#[derive(Clone, Copy)]
struct Prefix {
    lower: f64,
    cost: f64,
}

impl Search<'_> {
    fn select(&mut self, prefix: &mut Prefix, j: usize) {
        self.domain[j] = 1;
        prefix.lower = sum(prefix.lower, self.prices.cost[j]).0;
        let price = self.p.sense().sign() * self.p.objective()[j] * self.m.sign[j];
        prefix.cost = sum(prefix.cost, price).0;
    }

    fn value(&self, j: usize) -> f64 {
        // For a total this returns its origin. Its slope here is zero.
        self.m.origin[j] + self.m.sign[j] * f64::from(self.domain[j])
    }

    // Substitute the exact production sums at an ambiguous boundary.
    // A rounded output is only a witness. If the witness fails, return
    // to ordinary search instead of discarding a feasible plan.
    fn finish(&mut self) -> Option<()> {
        let p = self.p;
        self.work.spend(p.num_vars() + p.constraints().nnz())?;
        let sign = p.sense().sign();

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
        }

        for &i in &self.m.sides {
            let mut row = Range::default();
            let (cols, vs) = p.constraints().row(i);

            for (&j, &a) in cols.iter().zip(vs) {
                let j = j as usize;
                let v = self.value(j);
                let r = if self.m.sign[j] == 0. {
                    let k = self.m.stages.iter().position(|s| s.total == j)?;
                    self.totals[k].plus(v)
                } else {
                    Range { lo: v, hi: v }
                };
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
                        .chain([[a, self.value(j)]])
                })
            }) {
                return Some(());
            }
        }

        for &j in self.ids {
            self.x[j] = self.value(j);
        }

        for s in &self.m.stages {
            let terms = s
                .choices
                .iter()
                .filter(|&&j| self.domain[j] == 1)
                .map(|&j| [1., self.m.targets[j]])
                .chain([[self.m.origin[s.total], 1.]]);
            let value = rounding::rounded_pairs(terms.clone());

            // A rounded output is enough to check feasibility, but
            // changing a priced output could tighten the cutoff. Fall
            // back unless its value is also exact in the input model.
            if p.objective()[s.total] != 0.
                && !crate::scalar::products::product_sum_sign(terms.chain([[-value, 1.]])).is_eq()
            {
                return None;
            }
            self.x[s.total] = value;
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

    fn visit(&mut self, step: usize, mut prefix: Prefix, plans: &mut [Plans]) -> Option<()> {
        let lower = prefix.lower;

        if lower >= self.best {
            return Some(());
        }
        let Some((here, rest)) = plans.split_first_mut() else {
            return if prefix.cost < self.best {
                self.finish()
            } else {
                Some(())
            };
        };
        let gap = sum(self.best, -lower).1;
        let Some(left) = self
            .prices
            .filter(&self.m, &self.domain, step, gap, &mut self.work)?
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
                m: &self.m,
                step,
                prices: &self.prices,
                window,
            },
            here,
            &mut self.work,
        )?;

        // Assume all choices are clear once per stage. The loss is
        // max(0, -c) + c*z. Only selected columns change between plans.
        for &j in self.m.stages[step].live() {
            self.domain[j] = 0;
            let c = self.prices.cost[j];

            if c < 0. {
                prefix.lower = sum(prefix.lower, -c).0;
            }
        }
        for &j in &here.forced {
            self.select(&mut prefix, j);
        }
        let rate = self.p.sense().sign() * self.p.objective()[self.m.stages[step].total];

        for &(selected, total, paid) in &here.list {
            // The offers are sorted by a lower bound for this stage.
            if sum(lower, paid).0 >= self.best {
                break;
            }

            let mut next = prefix;

            for &(j, mask) in &here.defaults {
                if mask & selected == 0 {
                    self.select(&mut next, j);
                } else {
                    self.domain[j] = 0;
                }
            }
            for k in wide_bits(selected) {
                self.select(&mut next, here.choices[k]);
            }
            self.totals[step] = total;

            // The origin is already in the objective constant.
            if rate != 0. {
                let amount = if rate > 0. { total.lo } else { total.hi };
                next.cost = sum(next.cost, product(rate, amount).0).0;
            }

            // Do not carry provisional fees for unfilled packings.
            if let Some(q) = self.m.stages[step].limit {
                next.lower = sum(next.lower, q.charge(previous, total)).0;
            }
            // Downward rounding of a cancelled credit can only weaken
            // the bound. The previous prefix remains valid as well.
            next.lower = next.lower.max(lower);
            self.visit(step + 1, next, rest)?;

            for k in wide_bits(selected) {
                self.domain[here.choices[k]] = 0;
            }
        }
        for &j in self.m.stages[step].live() {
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
    let (mut m, dual, domain) = Model::read(p, ids, Some(dual))?;

    if extreme(p) || dual.iter().any(|v| !v.is_finite() || v.abs() > LIMIT) {
        return None;
    }

    if stop() {
        return None;
    }

    let prices = Prices::new(p, &mut m, dual)?;
    let lower = prices.lower;
    let root = Prefix {
        lower,
        cost: prices.base,
    };

    let n = p.num_vars();
    let mut plans: Vec<_> = (0..m.stages.len()).map(|_| Plans::default()).collect();
    let mut search = Search {
        p,
        ids,
        totals: vec![Range::default(); m.stages.len()],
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
        let gap = sum(search.best, -lower).1;
        search
            .prices
            .restrict(p, &mut search.m, &mut search.domain, gap);
        search.visit(0, root, &mut plans)?;

        if let Some(point) = search.winner.take() {
            return (!stop()).then_some(point);
        }

        width *= 2.;
    }
    None
}
