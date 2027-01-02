//! Recover a representable point after undoing singleton equalities.
//! Even the closest float to an auxiliary value can miss a tight row.
//! Try alternative switches, then small integer moves measured in float
//! spacings. These are primal proposals only. Neither the movement
//! model nor its approximate propagation contributes to a bound.

use super::super::{Incumbent, Problem, certificate::activity_minus, row_distance, take_candidate};
use crate::Csr;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Goal {
    Interior,
    Full,
    Polish,
}

// Values below DIM index joint search directions. Reserve the rest
// for switches, fixed or private terms and columns awaiting compaction.
const DIM: usize = 64;
const SWITCH: u8 = DIM as u8;
const NO_SLOT: u8 = SWITCH + 1;
const DEFERRED: u8 = SWITCH + 2;
const LINK: u8 = SWITCH + 3;

struct Lift<'a> {
    p: &'a Problem,
    pivot: Vec<Option<(usize, f64)>>,
    slot: Vec<u8>,
    shared: Vec<usize>,
    // The full set of continuous directions exceeded DIM.
    wide: bool,
    columns: Csr<f64>,
    tol: f64,
    goal: Goal,
}

fn spacing(value: f64) -> f64 {
    value.abs().next_up() - value.abs()
}

// The nearest float to a large objective column can miss the absolute
// row tolerance. Try to absorb the residual in one unpriced free
// coordinate. Keep the price, bound and every integer fixed.
pub(in super::super) fn balance(
    p: &Problem,
    ids: &[usize],
    x: &mut Vec<f64>,
    tol: f64,
) -> Option<Incumbent> {
    if tol <= 0. {
        return None;
    }

    let total = super::super::reduce::total_column(p)?;
    let vars = p.var_bounds();
    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        if rows.lower()[i] != rows.upper()[i] {
            continue;
        }
        let (cols, vs) = p.constraints().row(i);
        let Ok(k) = cols.binary_search(&(total as u32)) else {
            continue;
        };

        let miss = activity_minus(p, i, x, rows.lower()[i]);

        if !miss.is_finite()
            || miss.abs() <= tol
            || miss.abs() > 2. * spacing(x[total]) * vs[k].abs()
        {
            continue;
        }

        // Prefer a small move. The fused operation only screens
        // proposals. Recompute the full residual before accepting.
        let moves = cols.iter().zip(vs).filter_map(|(&j, &a)| {
            let j = j as usize;

            if j == total || vars.lower()[j].is_finite() || vars.upper()[j].is_finite() {
                return None;
            }
            let next = x[j] - miss / a;
            let step = next - x[j];

            (step != 0. && step.abs() <= tol && a.mul_add(step, miss).abs() <= tol).then_some((
                j,
                next,
                step.abs(),
            ))
        });
        let (j, next, _) = moves.min_by(|a, b| a.2.total_cmp(&b.2))?;

        if ids.contains(&j) {
            return None;
        }
        let old = std::mem::replace(&mut x[j], next);

        if let Some(point) = take_candidate(p, rows, x, ids, tol) {
            return Some(point);
        }
        x[j] = old;
        return None;
    }
    None
}

impl<'a> Lift<'a> {
    fn new(p: &'a Problem, ids: &[usize], tol: f64) -> Self {
        let mut slot = vec![NO_SLOT; p.num_vars()];

        for &j in ids {
            slot[j] = SWITCH;
        }

        let vars = p.var_bounds();
        let mut lift = Self {
            p,
            columns: p.constraints().transpose(),
            pivot: vec![None; p.num_rows()],
            slot,
            shared: Vec::new(),
            wide: false,
            tol,
            goal: Goal::Interior,
        };

        for j in 0..p.num_vars() {
            let lo = vars.lower()[j];
            let hi = vars.upper()[j];

            if lift.slot[j] == SWITCH {
                if p.objective()[j] != 0.
                    || lo.abs() >= (1u64 << 52) as f64
                    || lo.fract() != 0.
                    || lo + 1. != hi
                {
                    lift.slot[j] = NO_SLOT;
                }

                continue;
            }

            let (rows, values) = lift.columns.row(j);

            // Keep a private objective variable fixed. Its row then
            // constrains changes to the variables it prices.
            if lo == hi || rows.is_empty() || (p.objective()[j] != 0. && rows.len() == 1) {
                continue;
            }

            // Eliminate the private term with the largest range
            // of contributions. Preserve the previous one as a
            // search direction when a wider interval replaces it.
            let mut shared = j;

            if let &[i] = rows
                && p.row_bounds().lower()[i as usize] == p.row_bounds().upper()[i as usize]
                && values[0] != 0.
            {
                let pivot = &mut lift.pivot[i as usize];
                let width = (hi - lo) * values[0].abs();

                if pivot.is_none_or(|(old, b)| {
                    width > (vars.upper()[old] - vars.lower()[old]) * b.abs()
                }) {
                    let Some((old, _)) = pivot.replace((j, values[0])) else {
                        continue;
                    };
                    shared = old;
                }
            }

            // The dimension limit applies to the joint search only.
            // Finish collecting independent pivots even on wider models.
            if lift.shared.len() == DIM {
                lift.wide = true;
                lift.slot[shared] = DEFERRED;
                continue;
            }
            lift.slot[shared] = lift.shared.len() as u8;
            lift.shared.push(shared);
        }

        lift
    }

    // At fixed integers, each two-term equality with one continuous
    // column determines that column. Reserve the joint search for
    // independent directions. Reuse the same slots and storage.
    fn compact(&mut self, ids: &[usize]) -> Option<()> {
        for j in self.shared.drain(..) {
            self.slot[j] = DEFERRED;
        }
        let bounds = self.p.row_bounds();

        for &j in ids {
            for &i in self.columns.row(j).0 {
                let i = i as usize;

                if bounds.lower()[i] == bounds.upper()[i]
                    && let &[a, b] = self.p.constraints().row(i).0
                {
                    let k = (if a as usize == j { b } else { a }) as usize;

                    if self.slot[k] == DEFERRED {
                        self.slot[k] = LINK;
                    }
                }
            }
        }

        for (j, slot) in self.slot.iter_mut().enumerate() {
            if *slot == DEFERRED {
                if self.shared.len() == DIM {
                    return None;
                }

                *slot = self.shared.len() as u8;
                self.shared.push(j);
            }
        }
        Some(())
    }

    // A non-dyadic conversion can put a private slack between
    // representable values. Try the two neighbors of the unpriced
    // link with the greatest leverage in the first such row.
    fn adjacent(&self, x: &mut Vec<f64>, ids: &[usize]) -> Option<Incumbent> {
        let i = (0..self.p.num_rows())
            .find(|&i| self.free_slack(i, x) && self.distance(i, x) > self.tol)?;
        let (cols, terms) = self.p.constraints().row(i);
        let (j, _) = cols
            .iter()
            .zip(terms)
            .filter_map(|(&j, &a)| {
                let j = j as usize;
                (self.slot[j] == LINK && self.p.objective()[j] == 0.)
                    .then(|| (j, a.abs() * spacing(x[j])))
            })
            .max_by(|a, b| a.1.total_cmp(&b.1))?;

        let old = x[j];
        let set = |x: &mut [f64], value| {
            x[j] = value;

            for &r in self.columns.row(j).0 {
                self.set_slack(r as usize, x);
            }
        };

        for v in [old.next_down(), old.next_up()] {
            if v.is_finite() {
                set(x, v);

                if let Some(point) = take_candidate(self.p, self.p.row_bounds(), x, ids, self.tol) {
                    return Some(point);
                }
            }
        }
        set(x, old);
        None
    }

    fn tolerance(&self, i: usize) -> f64 {
        let (cols, terms) = self.p.constraints().row(i);
        let scale = terms.iter().fold(0f64, |v, x| v.max(x.abs()));
        let mut tol = self.tol * scale.min(1.);
        let bounds = self.p.row_bounds();

        // Moving a free copy independently of its source can amplify
        // a small mismatch by the largest coefficient that uses it.
        // Share the residual budget of each affected row among its
        // terms. This only tightens the search for a repair.
        if self.wide && cols.len() == 2 && bounds.lower()[i] == 0. && bounds.upper()[i] == 0. {
            let vars = self.p.var_bounds();

            for (&j, &a) in cols.iter().zip(terms) {
                let j = j as usize;

                if self.slot[j] >= SWITCH
                    || vars.lower()[j].is_finite()
                    || vars.upper()[j].is_finite()
                {
                    continue;
                }
                let (rows, weights) = self.columns.row(j);
                let largest = rows.iter().zip(weights).fold(0f64, |m, (&r, &w)| {
                    m.max(w.abs() * self.p.constraints().row(r as usize).0.len() as f64)
                });
                tol = tol.min(self.tol * a.abs() / largest);
            }
        }

        tol
    }

    fn set_slack(&self, i: usize, x: &mut [f64]) {
        if let Some((j, a)) = self.pivot[i] {
            let old = x[j];
            let b = self.p.var_bounds();
            let rhs = self.p.row_bounds().lower()[i];
            x[j] = 0.;
            let slack = -activity_minus(self.p, i, x, rhs) / a;
            x[j] = slack.clamp(b.lower()[j], b.upper()[j]);

            if !x[j].is_finite() {
                x[j] = old;
                return;
            }
            // Rounding the numerator before division can choose the
            // wrong neighbor. Apply the residual of the rounded quotient.
            let delta = -activity_minus(self.p, i, x, rhs) / a;
            let corrected = (x[j] + delta).clamp(b.lower()[j], b.upper()[j]);

            if corrected.is_finite() {
                x[j] = corrected;
            }
        }
    }

    fn distance(&self, i: usize, x: &[f64]) -> f64 {
        let rows = self.p.row_bounds();
        row_distance(self.p, x, i, rows.lower()[i], rows.upper()[i])
    }

    fn free_slack(&self, i: usize, x: &[f64]) -> bool {
        let b = self.p.var_bounds();
        self.pivot[i].is_some_and(|(j, _)| b.lower()[j] < x[j] && x[j] < b.upper()[j])
    }

    // A row still within tolerance in one choice of units can fail
    // after undoing scaling. Prefer using at most half the tolerance
    // on active sides, allowing two spacings for a large right hand
    // side. This preference can only tighten the input tolerance.
    fn margin(&self, i: usize, tol: f64) -> f64 {
        let b = self.p.row_bounds();
        let size = b.lower()[i].abs().min(b.upper()[i].abs());
        tol.min(0.5 * tol + 2. * spacing(size))
    }

    fn has_margin(&self, x: &[f64]) -> bool {
        (0..self.p.num_rows()).all(|i| {
            self.free_slack(i, x) || self.distance(i, x) <= self.margin(i, self.tolerance(i))
        })
    }

    fn tight(&self, i: usize, x: &[f64], tol: f64) -> bool {
        if self
            .p
            .constraints()
            .row(i)
            .0
            .iter()
            .all(|&j| self.slot[j as usize] >= SWITCH)
        {
            return false;
        }
        if self.pivot[i].is_some() {
            return !self.free_slack(i, x);
        }
        let rows = self.p.row_bounds();
        [rows.lower()[i], rows.upper()[i]]
            .into_iter()
            .any(|side| side.is_finite() && activity_minus(self.p, i, x, side).abs() <= tol)
    }

    // An interval wider than one float spacing is easy to hit after
    // other coordinates change. First score the available room for
    // movement. On a retry give current violations higher priority.
    fn penalty(&self, i: usize, x: &[f64]) -> Option<f64> {
        let error = self.distance(i, x);
        let tol = self.tolerance(i);

        if !error.is_finite() || error > 32. * tol {
            return None;
        }
        // A tight row using shared variables can prevent an otherwise
        // small displacement. Favor a strictly slack option at equal price.
        let term = if self.goal != Goal::Full && self.tight(i, x, tol) {
            16. * tol
        } else {
            0.
        };

        let Some((j, a)) = self.pivot[i] else {
            return (error <= tol).then_some(term);
        };
        let width = spacing(x[j]) * a.abs();
        let miss = if self.goal == Goal::Full && error > tol {
            16. * error
        } else {
            0.
        };
        Some(term + miss + (width - 2. * tol).max(0.))
    }

    fn better<'b>(
        &self,
        j: usize,
        k: usize,
        x: &mut [f64],
        scores: &[f64],
        affected: impl Iterator<Item = &'b u32> + Clone,
    ) -> bool {
        let vars = self.p.var_bounds();
        let other = |j: usize, value: f64| {
            if value == vars.lower()[j] {
                vars.upper()[j]
            } else {
                vars.lower()[j]
            }
        };

        let old = (x[j], x[k]);
        x[j] = other(j, x[j]);
        x[k] = other(k, x[k]);
        let change = affected.clone().try_fold(0., |sum, &r| {
            let r = r as usize;
            self.set_slack(r, x);
            Some(sum + self.penalty(r, x)? - scores[r])
        });

        if change.is_some_and(|d| d < -0.01 * self.tol) {
            return true;
        }

        (x[j], x[k]) = old;

        for &r in affected {
            self.set_slack(r as usize, x);
        }

        false
    }

    fn exchange(&self, x: &mut [f64], scores: &mut Vec<f64>, stop: &impl Fn() -> bool) {
        let bit = |j: usize| self.slot[j] == SWITCH;
        let columns = &self.columns;
        let mut budget = 32_768usize;

        scores.clear();
        scores.reserve(self.p.num_rows().max(self.p.num_vars()));
        scores.extend((0..self.p.num_rows()).map(|i| self.penalty(i, x).unwrap_or(0.)));

        'rows: for i in 0..self.p.num_rows() {
            if scores[i] == 0. {
                continue;
            }

            for &j in self.p.constraints().row(i).0 {
                let j = j as usize;

                if !bit(j) {
                    continue;
                }

                for &link in columns.row(j).0 {
                    for &k in self.p.constraints().row(link as usize).0 {
                        let k = k as usize;

                        if j == k || !bit(k) {
                            continue;
                        }
                        let first = columns.row(j).0;
                        let affected = first.iter().chain(
                            columns
                                .row(k)
                                .0
                                .iter()
                                .filter(|r| first.binary_search(r).is_err()),
                        );

                        budget = budget.saturating_sub(first.len() + columns.row(k).0.len());

                        if budget == 0 || stop() {
                            return;
                        }

                        if self.better(j, k, x, scores, affected.clone()) {
                            for &r in affected {
                                scores[r as usize] = self.penalty(r as usize, x).unwrap_or(0.);
                            }

                            continue 'rows;
                        }
                    }
                }
            }
        }
    }
}

pub(in super::super) fn repair(
    p: &Problem,
    ids: &[usize],
    mut x: Vec<f64>,
    tol: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if !tol.is_finite()
        || tol <= 0.
        || p.num_vars() > 4096
        || p.num_rows() > 4096
        || p.constraints().nnz() > 32_768
        || x.iter().any(|v| !v.is_finite())
        || stop()
    {
        return None;
    }
    let vars = p.var_bounds();

    if x.iter()
        .enumerate()
        .any(|(j, &v)| v < vars.lower()[j] || v > vars.upper()[j])
    {
        return None;
    }
    let price = super::super::point_objective(p, &x);

    if !price.is_finite() {
        return None;
    }

    let mut lift = Lift::new(p, ids, tol);

    if !lift
        .pivot
        .iter()
        .enumerate()
        .any(|(i, a)| (a.is_some() || lift.wide) && lift.distance(i, &x) > lift.tolerance(i))
    {
        return None;
    }

    for i in 0..p.num_rows() {
        lift.set_slack(i, &mut x);
    }
    if let Some(point) = take_candidate(p, p.row_bounds(), &mut x, ids, tol) {
        return (point.objective == price).then_some(point);
    }

    if lift.wide {
        lift.compact(ids)?;

        if let Some(point) = lift.adjacent(&mut x, ids) {
            return (point.objective == price).then_some(point);
        }
    }

    let mut probes = moves::Probes::default();

    // Both probes are identical when no switches can be exchanged
    // and no row reserves headroom. Avoid a copy and a repeat search.
    if lift.slot.contains(&SWITCH) || (0..p.num_rows()).any(|i| !lift.free_slack(i, &x)) {
        // Prefer a choice with room on all active inequalities.
        if let Some(point) = probes.probe(&lift, x.clone(), ids, price, &stop) {
            return Some(point);
        }
    }

    // Change the switch priorities before spending the full tolerance.
    lift.goal = Goal::Full;
    let point = probes.probe(&lift, x, ids, price, &stop)?;

    // Recenter the result of the fallback search. Keep the verified
    // point if the shorter search fails or is interrupted.
    if !stop() && !lift.has_margin(&point.x) {
        lift.goal = Goal::Polish;

        if let Some(better) = probes.probe(&lift, point.x.clone(), ids, price, &stop) {
            return Some(better);
        }
    }

    Some(point)
}

mod moves;
#[cfg(test)]
mod tests;
