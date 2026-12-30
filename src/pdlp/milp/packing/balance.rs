//! Dense binary allocations with demand equalities and optional
//! nonnegative unit slacks. Solve the exact balance first. If it is
//! impossible, every feasible allocation costs at least the cheapest
//! slack, since an integral load leaves an integral shortfall.
//!
//! The search follows Wassermann, [Solving the Market Split Problem
//! with Lattice Enumeration](https://arxiv.org/abs/2508.08702).
//! Recheck the exclusion tests using integer customer prices.

mod frame;
mod search;
mod small;

use super::{Incumbent, Problem, candidate};
use crate::Sense;
use std::cmp::Reverse;

const MAX: usize = 80;
const ROWS: usize = 12;

#[derive(PartialEq)]
struct Demand {
    a: [i32; MAX],
    rhs: i32,
    slack: Option<usize>,
}

struct Allocation {
    rows: Vec<Demand>,
    n: usize,
    items: Vec<usize>,
    inverted: u128,
}

fn integer(v: f64) -> Option<i32> {
    (v.fract() == 0. && v.abs() <= 1_000_000.).then_some(v as i32)
}

fn fixed(p: &Problem, ids: &[usize]) -> Vec<bool> {
    let bounds = p.row_bounds();
    let vars = p.var_bounds();
    let mut fixed: Vec<_> = vars
        .lower()
        .iter()
        .zip(vars.upper())
        .map(|(&l, &h)| l == 0. && h == 0.)
        .collect();

    for i in 0..p.num_rows() {
        let ([j], [v]) = p.constraints().row(i) else {
            continue;
        };
        let j = *j as usize;
        let (lo, hi) = (bounds.lower()[i], bounds.upper()[i]);

        if lo <= 0.
            && hi >= 0.
            && (*v < lo || *v > hi)
            && vars.lower()[j] == 0.
            && vars.upper()[j] == 1.
            && ids.contains(&j)
        {
            fixed[j] = true;
        }
    }
    fixed
}

// A customer may be marked with a bit for exclusion instead of
// service. Align the load signs before ordering customers. Keep the
// input convention if any two demands suggest conflicting settings.
fn orientations(rows: &[Demand], n: usize) -> u128 {
    let (mut seen, mut inverted) = (0_u128, 0_u128);

    for r in rows
        .iter()
        .filter(|r| r.slack.is_some())
        .chain(rows.iter().filter(|r| r.slack.is_none()))
    {
        let (mut used, mut negative) = (0_u128, 0_u128);

        for (j, &v) in r.a[..n].iter().enumerate() {
            if v != 0 {
                used |= 1 << j;
            }
            if v < 0 {
                negative |= 1 << j;
            }
        }
        // A missing load says nothing about the customer. Compare
        // signs only where demands overlap. A row without a shortfall
        // variable can also be negated as a whole.
        let common = seen & used;

        if (negative ^ inverted) & common != 0 {
            if r.slack.is_some() || (negative ^ inverted) & common != common {
                return 0;
            }
            negative ^= used;
        }

        // Each magnitude is at most 10^6 and MAX <= 80, so even
        // the sum of all load magnitudes fits comfortably in i32.
        let adjusted = r.a[..n]
            .iter()
            .enumerate()
            .filter(|(j, _)| negative >> j & 1 != 0)
            .fold(r.rhs, |b, (_, v)| b - *v);

        if integer(f64::from(adjusted)).is_none() {
            return 0;
        }

        seen |= used;
        inverted |= negative;
    }

    inverted
}

impl Allocation {
    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        if p.sense() != Sense::Minimize
            || p.num_rows() > 3 * ROWS
            || p.num_vars() > MAX + 3 * ROWS
            || ids.len() < 2
        {
            return None;
        }
        let fixed = fixed(p, ids);
        let vars = p.var_bounds();
        let bounds = p.row_bounds();
        let c = p.objective();
        let mut items = Vec::with_capacity(ids.len());

        let mut index = vec![None; p.num_vars()];

        for &j in ids {
            if !fixed[j] {
                if c[j] != 0. || vars.lower()[j] != 0. || vars.upper()[j] != 1. {
                    return None;
                }
                index[j] = Some(items.len());
                items.push(j);
            }
        }
        let n = items.len();

        if !(2..=MAX).contains(&n) {
            return None;
        }

        for j in 0..p.num_vars() {
            if !fixed[j] && index[j].is_none() && (vars.lower()[j] != 0. || c[j] <= 0.) {
                return None;
            }
        }

        let mut demands: Vec<(Demand, u8)> = Vec::new();

        for i in 0..p.num_rows() {
            let (cols, vs) = p.constraints().row(i);
            let mut a = [0; MAX];
            let mut slack = None;
            let mut sign = 1;

            for (&j, &v) in cols.iter().zip(vs) {
                let j = j as usize;

                if fixed[j] {
                    continue;
                }
                if let Some(k) = index[j] {
                    a[k] = integer(v)?;
                } else if v.abs() != 1. || slack.replace(j).is_some() {
                    return None;
                } else {
                    sign = v as i32;
                }
            }

            if slack.is_none() && a[..n].iter().all(|&x| x == 0) {
                continue;
            }

            let (lo, hi) = (bounds.lower()[i], bounds.upper()[i]);
            let (value, mut sides) = if lo == hi {
                (lo, 3)
            } else if hi.is_infinite() {
                (lo, 1)
            } else if lo.is_infinite() {
                (hi, 2)
            } else {
                return None;
            };

            let rhs = integer(value)?;

            // Represent opposing inequalities as the same signed row.
            if slack.is_none() && (rhs < 0 || (rhs == 0 && *a.iter().find(|&&x| x != 0)? < 0)) {
                sign = -1;
            }

            if sign < 0 {
                for v in &mut a[..n] {
                    *v = -*v;
                }

                sides = (sides >> 1) | ((sides & 1) << 1);
            }
            let row = Demand {
                a,
                rhs: sign * rhs,
                slack,
            };

            if let Some((_, mask)) = demands.iter_mut().find(|(r, _)| *r == row) {
                *mask |= sides;
            } else {
                demands.push((row, sides));
            }
        }

        if demands.is_empty()
            || (n > small::MAX_ITEMS && demands.len() >= n)
            || demands.len() > ROWS
            || demands.iter().any(|(_, s)| *s != 3)
        {
            return None;
        }

        let mut rows: Vec<_> = demands.into_iter().map(|(r, _)| r).collect();

        if rows
            .iter()
            .enumerate()
            .any(|(i, r)| r.slack.is_some() && rows[..i].iter().any(|s| s.slack == r.slack))
        {
            return None;
        }

        let switches = orientations(&rows, n);

        if switches != 0 {
            for r in &mut rows {
                for (j, v) in r.a[..n].iter_mut().enumerate() {
                    if switches >> j & 1 != 0 {
                        r.rhs -= *v;
                        *v = -*v;
                    }
                }

                if r.slack.is_none() && r.rhs < 0 {
                    r.rhs = -r.rhs;

                    for v in &mut r.a[..n] {
                        *v = -*v;
                    }
                }
            }
        }

        // Stable physical roles under file reordering. Start with
        // customers serving the greatest aggregate demand.
        rows.sort_unstable_by_key(|r| {
            let mut sorted = r.a;
            sorted[..n].sort_unstable();
            Reverse((r.rhs, sorted))
        });
        let mut order = std::array::from_fn::<_, MAX, _>(|i| i);
        order[..n].sort_unstable_by_key(|&j| {
            let mut col = [0_i32; ROWS];

            for (v, r) in col.iter_mut().zip(&rows) {
                *v = r.a[j];
            }
            (Reverse(col.iter().sum::<i32>()), col)
        });

        for r in &mut rows {
            r.a = order.map(|j| r.a[j]);
        }

        let items = order[..n].iter().map(|&j| items[j]).collect();

        let inverted = order[..n]
            .iter()
            .enumerate()
            .fold(0, |mask, (k, &j)| mask | (((switches >> j) & 1) << k));

        Some(Self {
            rows,
            n,
            items,
            inverted,
        })
    }
}

fn balanced(model: &Allocation, p: &Problem, stop: &impl Fn() -> bool) -> Option<u128> {
    let frame = frame::Frame::build(model, stop)?;
    let cost = |r: &Demand| r.slack.map_or(f64::INFINITY, |j| p.objective()[j]);
    let min = model.rows.iter().map(cost).fold(f64::INFINITY, f64::min);
    let cheapest =
        (0..model.rows.len()).filter(|&i| min.is_finite() && cost(&model.rows[i]) == min);

    search::attempt(model, &frame, cheapest, stop)
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if stop() {
        return None;
    }

    let model = Allocation::read(p, ids)?;
    let mask = if model.n <= small::MAX_ITEMS {
        small::minimize(&model, p, &stop)?
    } else {
        balanced(&model, p, &stop)?
    };

    let mut x = vec![0.; p.num_vars()];

    for (i, &j) in model.items.iter().enumerate() {
        x[j] = (((mask ^ model.inverted) >> i) & 1) as f64;
    }

    for r in &model.rows {
        if let Some(j) = r.slack {
            let load: i32 = r.a[..model.n]
                .iter()
                .enumerate()
                .filter(|(k, _)| mask >> k & 1 != 0)
                .map(|(_, &v)| v)
                .sum();
            x[j] = f64::from(r.rhs - load);
        }
    }

    candidate(p, x, ids, 0.)
}

#[cfg(test)]
mod tests;
