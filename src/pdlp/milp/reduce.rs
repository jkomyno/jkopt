//! Structural presolve for the general MILP search. Every surviving row
//! and the objective must be representable exactly after substitution.

use super::rounding::{product, quotient, sum};
use super::{Bounds, MilpError, Problem};
use crate::{Csr, Sense};

mod aliases;
mod order;
mod origins;
mod singletons;
mod totals;

pub(super) use aliases::aliases;
pub(super) use order::schedule;
pub(super) use origins::{consecutive, movable, move_point, shifted, translate, translate_early};
pub(super) use totals::aggregate;

pub(super) use singletons::{
    COMPLETION_LIMIT, alternate, complete, project, project_discrete_total, search_time,
    total_column,
};

const MAX: f64 = (1_u64 << 53) as f64;

struct CopyColumn {
    column: u32,
    source: u32,
    factor: aliases::Factor,
}

// Each reduction records exactly one way to recover the original point.
enum Restore {
    Fixed(Vec<f64>),
    Permutation,
    Copies(Vec<CopyColumn>),
    Singletons(Vec<singletons::Singleton>),
    Totals(Vec<totals::Member>),
}

pub(super) struct Reduced {
    pub problem: Problem,
    pub integers: Vec<usize>,
    pub columns: Vec<usize>,
    restore: Restore,
}

impl Reduced {
    pub fn restrict(&self, point: &super::Incumbent) -> Option<super::Incumbent> {
        let mut x: Vec<_> = self.columns.iter().map(|&j| point.x[j]).collect();

        if let Restore::Totals(group) = &self.restore {
            for m in group {
                x[m.total as usize] += m.signed(point.x[m.column as usize]);
            }
        }

        super::candidate(&self.problem, x, &self.integers, 0.)
            .filter(|reduced| reduced.objective == point.objective)
    }

    pub fn removed_singletons(&self) -> bool {
        matches!(&self.restore, Restore::Singletons(group) if !group.is_empty())
    }

    pub fn expand_error(&self, error: MilpError) -> MilpError {
        match error {
            MilpError::InvalidDomain(j) => MilpError::InvalidDomain(self.columns[j]),
            other => other,
        }
    }

    pub fn expand(self, parent: &Problem, free: Vec<f64>) -> Vec<f64> {
        self.expand_at(parent, free, None)
    }

    pub fn expand_at(
        mut self,
        parent: &Problem,
        mut free: Vec<f64>,
        mut cost: Option<&mut f64>,
    ) -> Vec<f64> {
        // Only fixed columns need values saved through search. For
        // a projection, reserve the original point only if one exists.
        let mut values = match &mut self.restore {
            Restore::Fixed(values) => std::mem::take(values),
            _ => vec![0.; parent.num_vars()],
        };

        if let Restore::Totals(group) = &self.restore {
            totals::distribute(group, &self.columns, parent, &mut free, &mut values);
        }
        for (&j, x) in self.columns.iter().zip(free) {
            values[j] = x;
        }

        match self.restore {
            Restore::Copies(group) => CopyColumn::restore(group, parent, &mut values, cost),
            Restore::Singletons(group) => {
                let mut rounded = false;

                for pivot in &group {
                    rounded |=
                        pivot.restore(parent, &mut values, parent.objective(), cost.as_deref_mut());
                }

                if rounded && self.columns.len() > self.integers.len() {
                    singletons::align(
                        parent,
                        self.integers.iter().map(|&k| self.columns[k]),
                        &group,
                        parent.objective(),
                        &mut values,
                    );
                }
            }
            _ => {}
        }

        values
    }
}

impl CopyColumn {
    fn restore(group: Vec<Self>, parent: &Problem, values: &mut [f64], cost: Option<&mut f64>) {
        let mut charge = None;
        let mut largest = 0.;

        for copy in group {
            let j = copy.column as usize;
            let source = values[copy.source as usize];
            values[j] = copy.factor.restore(source);

            // If a nonintegral unit conversion rounds a charged
            // coordinate, try the adjacent value with most leverage.
            let price = parent.objective()[j];

            if price != 0. && copy.factor.apply(source).is_none() {
                let amount = (price * values[j]).abs();

                if amount > largest {
                    largest = amount;
                    charge = Some(j);
                }
            }
        }

        if let (Some(j), Some(target)) = (charge, cost) {
            values[j] = priced_value(
                values[j],
                parent.objective()[j],
                parent.sense(),
                target,
                |x| {
                    values[j] = x;
                    super::point_objective(parent, values)
                },
            );
        }
    }
}

// A projected coordinate and its price can both round. If adjacent
// coordinates straddle the target, keep the conservative primal cost.
// The search bound is never changed. Postsolve checks both the gap
// and the original rows after expansion.
fn priced_value(
    value: f64,
    price: f64,
    sense: Sense,
    target: &mut f64,
    mut cost: impl FnMut(f64) -> f64,
) -> f64 {
    let actual = cost(value);

    if actual == *target || !actual.is_finite() {
        return value;
    }
    let other = if (actual < *target) == (price > 0.) {
        value.next_up()
    } else {
        value.next_down()
    };

    let alternate = cost(other);

    if alternate == *target {
        return other;
    }

    if alternate.is_finite() && (actual < *target) != (alternate < *target) {
        if sense.sign() * actual < sense.sign() * *target {
            *target = alternate;
            return other;
        }

        *target = actual;
    }

    value
}

pub(super) fn exact((l, u): (f64, f64)) -> Option<f64> {
    (l == u && l.is_finite()).then_some(l)
}

pub(super) fn shift(side: f64, value: f64) -> Option<f64> {
    if side.is_infinite() {
        Some(side)
    } else {
        exact(sum(side, -value))
    }
}

// Round each box extremum away from the row's interior. A failed
// enclosure (including overflow) disables just that side.
fn activity(cols: &[u32], a: &[f64], lo: &[f64], hi: &[f64]) -> (f64, f64) {
    let (mut min, mut max) = (0., 0.);

    for (&j, &v) in cols.iter().zip(a) {
        let j = j as usize;
        let (l, u) = if v > 0. {
            (lo[j], hi[j])
        } else {
            (hi[j], lo[j])
        };
        min = sum(min, product(v, l).0).0;
        max = sum(max, product(v, u).1).1;
    }

    (
        if min.is_finite() {
            min
        } else {
            f64::NEG_INFINITY
        },
        if max.is_finite() { max } else { f64::INFINITY },
    )
}

// Integer movement from the minimizing endpoint costs |a| per step.
// The available slack is an upper bound, including on scaled rows.
fn tighten(l: &mut f64, u: &mut f64, a: f64, slack: f64) -> bool {
    if !slack.is_finite() || a == 0. || (*u - *l == 1. && slack >= a.abs()) {
        return false;
    }
    let steps = quotient(slack, a.abs()).1.floor();

    if a > 0. {
        let bound = sum(*l, steps).1;

        if bound.abs() <= MAX && bound < *u {
            *u = bound;
            return true;
        }
    } else {
        let bound = sum(*u, -steps).0;

        if bound.abs() <= MAX && bound > *l {
            *l = bound;
            return true;
        }
    }
    false
}

// With 0 <= x <= 1 and binary z, sum(x) = k*z forces all k
// terms to equal z. Keep any overlapping equalities as ordinary rows.
fn collapse_copies(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Reduced> {
    let n = p.num_vars();
    let vars = p.var_bounds();
    let a = p.constraints();

    if ids.is_empty() || ids.len() == n
        || vars.lower().iter().any(|&v| v != 0.)
        || vars.upper().iter().any(|&v| v != 1.)
        // Even if every entry in a u32-sized row merges into one
        // column, all partial sums in from_triplets are exact.
        || a.values().iter().any(|v| v.fract() != 0. || v.abs() > 1_048_576.)
    {
        return None;
    }
    let mut columns = ids.to_vec();
    columns.sort_unstable();
    let mut index = vec![usize::MAX; n];

    for (k, &j) in columns.iter().enumerate() {
        index[j] = k;
    }

    let mut copies = Vec::new();
    let mut keep = Vec::new();
    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, values) = a.row(i);

        if rows.lower()[i] == 0.
            && rows.upper()[i] == 0.
            && cols.len() >= 2
            && let Some(k) = cols.iter().position(|&j| index[j as usize] != usize::MAX)
            && values[k].abs() == (cols.len() - 1) as f64
            && cols.iter().zip(values).enumerate().all(|(l, (&j, &v))| {
                l == k
                    || (v == -values[k].signum()
                        && index[j as usize] == usize::MAX
                        && p.objective()[j as usize] == 0.)
            })
        {
            let source = cols[k] as usize;

            for &j in cols {
                let j = j as usize;

                if j != source {
                    index[j] = index[source];
                    copies.push(CopyColumn {
                        column: j as u32,
                        source: source as u32,
                        factor: aliases::Factor::ONE,
                    });
                }
            }
        } else {
            keep.push(i);
        }
    }

    if index.contains(&usize::MAX) || stop() {
        return None;
    }

    let entries = keep.iter().enumerate().flat_map(|(i, &r)| {
        let (cols, values) = a.row(r);
        let index = &index;
        cols.iter()
            .zip(values)
            .map(move |(&j, &v)| (i, index[j as usize], v))
    });

    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let pick = |v: &[f64]| keep.iter().map(|&i| v[i]).collect();
    let problem = build(
        columns.iter().map(|&j| p.objective()[j]).collect(),
        Csr::from_triplets(keep.len(), columns.len(), entries).ok()?,
        Bounds::new(pick(rows.lower()), pick(rows.upper())).ok()?,
        Bounds::new(vec![0.; columns.len()], vec![1.; columns.len()]).ok()?,
    )
    .ok()?
    .with_offset(p.offset())
    .ok()?;

    Some(Reduced {
        problem,
        integers: (0..columns.len()).collect(),
        columns,
        restore: Restore::Copies(copies),
    })
}

pub(super) fn compress(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Reduced> {
    let (m, n) = (p.num_rows(), p.num_vars());

    // Keep the original supports for wide integer pricing, roster
    // recognition and signed-unit dives. Tiny LPs rarely recover the
    // cost of rebuilding the model and running recognition twice.
    if n < 8
        || (ids.len() == n
            && p.objective().iter().all(|c| p.sense().sign() * c >= 0.)
            && (m < n || p.constraints().values().iter().all(|a| a.abs() == 1.)))
    {
        return None;
    }

    if let Some(reduced) = collapse_copies(p, ids, &stop) {
        return Some(reduced);
    }

    let rows = p.row_bounds();
    let mut lo = p.var_bounds().lower().to_vec();
    let mut hi = p.var_bounds().upper().to_vec();

    let mut integer = vec![false; n];

    for &j in ids {
        if [lo[j], hi[j]]
            .iter()
            .any(|v| v.is_finite() && v.abs() > MAX)
        {
            return None;
        }
        integer[j] = true;
        lo[j] = lo[j].ceil();
        hi[j] = hi[j].floor();

        if lo[j] > hi[j] {
            return None;
        }
    }

    // A binary can move to an endpoint if that direction
    // worsens neither the objective nor any row. This preserves an
    // optimum, even when other integer values would also be feasible.
    let mut blocked = vec![(false, false); n];

    for i in 0..m {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, values) = p.constraints().row(i);

        for (&j, &v) in cols.iter().zip(values) {
            let (down, up) = &mut blocked[j as usize];

            if v > 0. {
                *down |= rows.lower()[i].is_finite();
                *up |= rows.upper()[i].is_finite();
            } else {
                *down |= rows.upper()[i].is_finite();
                *up |= rows.lower()[i].is_finite();
            }
        }
    }

    for &j in ids {
        if lo[j] != 0. || hi[j] != 1. {
            continue;
        }
        let c = p.sense().sign() * p.objective()[j];
        let (down, up) = blocked[j];

        if !down && c >= 0. {
            hi[j] = lo[j];
        } else if !up && c <= 0. {
            lo[j] = hi[j];
        }
    }

    let mut redundant = vec![false; m];

    let mut caps = vec![f64::INFINITY; m];

    for _ in 0..8 {
        let mut changed = false;

        for (i, skip) in redundant.iter_mut().enumerate() {
            if i % 128 == 0 && stop() {
                return None;
            }

            if *skip {
                continue;
            }

            let (cols, a) = p.constraints().row(i);
            let (min, max) = activity(cols, a, &lo, &hi);
            let (l, u) = (rows.lower()[i], rows.upper()[i]);

            if min >= l && max <= u {
                *skip = true;
                continue;
            }
            if min > u || max < l {
                // Leave conflicting boxes to the existing proof path.
                return None;
            }

            // For ax <= u, measure distance from the maximizing corner:
            // sum |a_j| d_j >= max(ax) - u. An integer distance is zero
            // or at least one. Capping its weight at an upper enclosure
            // of this deficit preserves every integer solution and cuts
            // fractional movement. Reverse the row for a lower side.
            let cap = if l.is_infinite() {
                sum(max, -u).1
            } else if u.is_infinite() {
                sum(l, -min).1
            } else {
                f64::INFINITY
            };

            let upper = sum(u, -min).1;
            let lower = sum(max, -l).1;

            for (&j, &v) in cols.iter().zip(a) {
                let j = j as usize;

                if integer[j] && lo[j] < hi[j] {
                    if cap > 0. && v.abs() > cap {
                        caps[i] = cap;
                    }
                    changed |= tighten(&mut lo[j], &mut hi[j], v, upper);
                    changed |= tighten(&mut lo[j], &mut hi[j], -v, lower);
                }
            }
        }

        if !changed {
            break;
        }
    }

    let columns: Vec<_> = (0..n).filter(|&j| lo[j] != hi[j]).collect();

    if (columns.len() == n
        && caps.iter().all(|c| c.is_infinite())
        && redundant.iter().filter(|&&r| r).count() <= m / 20)
        || (columns.is_empty() && redundant.contains(&false))
    {
        return None;
    }
    let mut index = vec![u32::MAX; n];
    let mut offset = p.offset();

    for (k, &j) in columns.iter().enumerate() {
        index[j] = k as u32;
    }

    for j in 0..n {
        if lo[j] == hi[j] {
            offset = exact(sum(offset, exact(product(p.objective()[j], lo[j]))?))?;
        }
    }

    let mut ptr = vec![0];
    let (mut indices, mut values) = (Vec::new(), Vec::new());
    let (mut lower, mut upper) = (Vec::new(), Vec::new());

    for (i, skip) in redundant.into_iter().enumerate() {
        if i % 128 == 0 && stop() {
            return None;
        }

        if skip {
            continue;
        }

        let (cols, a) = p.constraints().row(i);
        let mut fixed = 0.;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if index[j] == u32::MAX {
                fixed = exact(sum(fixed, exact(product(v, lo[j]))?))?;
            } else {
                indices.push(index[j]);

                let mut value = v;

                if integer[j] && v.abs() > caps[i] {
                    let corner = if (v > 0.) == rows.upper()[i].is_finite() {
                        hi[j]
                    } else {
                        lo[j]
                    };

                    let smaller = caps[i].copysign(v);

                    if let Some(delta) = exact(sum(v, -smaller))
                        .and_then(|d| exact(product(d, corner)))
                        .and_then(|d| exact(sum(fixed, d)))
                    {
                        fixed = delta;
                        value = smaller;
                    }
                }

                values.push(value);
            }
        }

        ptr.push(indices.len() as u32);
        lower.push(shift(rows.lower()[i], fixed)?);
        upper.push(shift(rows.upper()[i], fixed)?);
    }

    let pick = |v: &[f64]| columns.iter().map(|&j| v[j]).collect();
    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let problem = build(
        pick(p.objective()),
        Csr::from_raw_parts(lower.len(), columns.len(), ptr, indices, values).ok()?,
        Bounds::new(lower, upper).ok()?,
        Bounds::new(pick(&lo), pick(&hi)).ok()?,
    )
    .ok()?
    .with_offset(offset)
    .ok()?;

    let integers = ids
        .iter()
        .filter(|&&j| index[j] != u32::MAX)
        .map(|&j| index[j] as usize)
        .collect();

    Some(Reduced {
        problem,
        integers,
        columns,
        restore: Restore::Fixed(lo),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MilpStatus, Settings, solve_milp};

    #[test]
    fn adjacent_prices_prefer_the_target_and_keep_the_conservative_side() {
        for sign in [-1., 1.] {
            for sense in [Sense::Minimize, Sense::Maximize] {
                for (n, d) in [(1_f64, 49.), (3., 47.), (7., 25.)] {
                    let mut target = n;
                    let price = sign * d;
                    let value = priced_value(n / price, price, sense, &mut target, |v| v * price);
                    let expected = if n == 1. {
                        n
                    } else if sense == Sense::Minimize {
                        n.next_up()
                    } else {
                        n.next_down()
                    };
                    assert_eq!(price * value, expected);
                    assert_eq!(target, expected);
                }

                // An unrelated mismatch is not rounding evidence.
                let mut target = 4.;
                assert_eq!(
                    priced_value(sign, sign, sense, &mut target, |v| sign * v),
                    sign
                );
                assert_eq!(target, 4.);
            }
        }
    }

    #[test]
    fn monotone_switches_relax_rows_and_preserve_the_optimum() {
        // Increasing x0 helps both inequalities. Decreasing x1 helps
        // the first. x2 trades off the two rows, x3 has a price for
        // moving up, and x4 belongs to an equality.
        for (sense, build) in [
            (1., Problem::minimize as fn(_, _, _, _) -> _),
            (-1., Problem::maximize),
        ] {
            let p = build(
                [0., 2., 0., 1., 0., -1., 1., 0.]
                    .map(|c| sense * c)
                    .to_vec(),
                Csr::from_triplets(
                    3,
                    8,
                    [
                        (0, 0, -3.),
                        (0, 1, 1.),
                        (0, 2, 1.),
                        (0, 3, -2.),
                        (0, 5, 1.),
                        (1, 0, 1.),
                        (1, 2, 1.),
                        (1, 6, 1.),
                        (2, 4, 1.),
                        (2, 7, -1.),
                    ],
                )
                .unwrap(),
                Bounds::new(vec![f64::NEG_INFINITY, 2., 0.], vec![0., f64::INFINITY, 0.]).unwrap(),
                Bounds::new(vec![0.; 8], vec![1., 1., 1., 1., 1., 6., 6., 1.]).unwrap(),
            )
            .unwrap();

            let ids = [0, 1, 2, 3, 4];
            let reduced = compress(&p, &ids, || false).unwrap();
            assert_eq!(reduced.columns, [2, 3, 4, 5, 6, 7]);
            assert_eq!(reduced.problem.row_bounds().upper()[0], 3.);
            assert_eq!(reduced.problem.row_bounds().lower()[1], 1.);
            let answer = solve_milp(&p, &ids, Settings::default(), 100).unwrap();
            assert_eq!(answer.status, MilpStatus::Optimal);
            let point = answer.incumbent.unwrap();
            assert_eq!(point.objective, -3. * sense);
            assert_eq!(point.violation, 0.);
        }
    }

    #[test]
    fn saturated_averages_expand_chains_and_sum_duplicate_entries() {
        // 2a = x + y, 2y = u + v, 2b = w + t, x + u + v + w <= 3.
        let entries = [
            (0, 0, -2.),
            (0, 1, 1.),
            (0, 2, 1.),
            (1, 2, 2.),
            (1, 3, -1.),
            (1, 4, -1.),
            (2, 5, 2.),
            (2, 6, -1.),
            (2, 7, -1.),
            (3, 1, 1.),
            (3, 3, 1.),
            (3, 4, 1.),
            (3, 6, 1.),
        ];

        let make = |upper| {
            Problem::maximize(
                vec![5., 0., 0., 0., 0., 3., 0., 0.],
                Csr::from_triplets(4, 8, entries).unwrap(),
                Bounds::new(vec![0.; 4], vec![0., 0., 0., 3.]).unwrap(),
                Bounds::new(vec![0.; 8], upper).unwrap(),
            )
            .unwrap()
            .with_offset(2.)
            .unwrap()
        };
        let p = make(vec![1.; 8]);
        let ids = [5, 0];
        let reduced = compress(&p, &ids, || false).unwrap();
        assert_eq!(reduced.problem.num_vars(), 2);
        assert_eq!(reduced.problem.constraints().row(0).1, &[3., 1.]);
        assert!(collapse_copies(&p, &ids, || true).is_none());

        let answer = solve_milp(&p, &ids, Settings::default(), 100).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        let point = answer.incumbent.unwrap();
        assert_eq!(point.objective, 7.);
        assert_eq!(point.x, [1., 1., 1., 1., 1., 0., 0., 0.]);

        let mut upper = vec![1.; 8];
        upper[1] = 2.;
        assert!(collapse_copies(&make(upper), &ids, || false).is_none());
    }

    #[test]
    fn linked_fixings_preserve_signed_rows_offsets_and_column_order() {
        // x2 = 1 forces x0 = 0 on the next pass. x3 is a fixed
        // continuous column, and the remaining capacity is 5.5.
        for (sign, build) in [
            (1., Problem::maximize as fn(_, _, _, _) -> _),
            (-1., Problem::minimize),
        ] {
            let p = build(
                [8., 4., -3., 2., 1., -1., -2., -1.]
                    .map(|c| sign * c)
                    .to_vec(),
                Csr::from_triplets(
                    4,
                    8,
                    [
                        (0, 0, 2.),
                        (0, 2, 2.),
                        (1, 2, -3.),
                        (2, 2, 2.),
                        (2, 3, -1.),
                        (2, 1, 2.),
                        (2, 4, 1.),
                        (3, 6, -1.),
                        (3, 7, 2.),
                    ],
                )
                .unwrap(),
                Bounds::new(vec![0., -3., -1., -1.], vec![2.5, -2.5, 7., 2.]).unwrap(),
                Bounds::new(
                    vec![0., 0., 0., 0.5, 0., 0., 0., 0.],
                    vec![1., 4., 1., 0.5, 4., 1., 1., 1.],
                )
                .unwrap(),
            )
            .unwrap()
            .with_offset(11.)
            .unwrap();

            let ids = [7, 0, 1, 5, 2, 6];
            let r = compress(&p, &ids, || false).unwrap();
            // The unused switch x5 also moves to its cheaper endpoint.
            assert_eq!(r.columns, [1, 4, 6, 7]);
            assert_eq!(r.integers, [3, 0, 2]);
            assert_eq!(r.problem.offset(), 11. - 2. * sign);
            assert_eq!(r.problem.num_rows(), 1);
            assert_eq!(r.problem.row_bounds().upper(), [5.5]);
            assert_eq!(r.problem.var_bounds().upper()[0], 2.);
            let result = solve_milp(&p, &ids, Settings::default(), 64).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(result.best_bound, Some(11. + 7.5 * sign));
            assert_eq!(
                result.incumbent.unwrap().x,
                [0., 2., 1., 0.5, 1.5, 0., 0., 0.]
            );
            assert_eq!(result.gap, Some(0.));
            assert!(result.first_incumbent_time.unwrap() <= result.solve_time);
        }
    }

    #[test]
    fn inexact_substitution_and_cancellation_leave_the_model_intact() {
        let mut lo = vec![0.; 8];
        lo[1] = 1.;
        let p = Problem::minimize(
            vec![-1.; 8],
            Csr::from_triplets(1, 8, [(0, 0, 2.), (0, 1, 1e-20)]).unwrap(),
            Bounds::at_most(vec![1.]).unwrap(),
            Bounds::new(lo, vec![1.; 8]).unwrap(),
        )
        .unwrap();
        // x0 is continuous. Subtracting the fixed 1e-20 would leave a
        // rounded RHS of 1 and admit x0 = 0.5.
        assert!(compress(&p, &[1], || false).is_none());
        assert!(compress(&p, &[0, 1], || true).is_none());
        let r = compress(&p, &[0, 1], || false).unwrap();
        assert_eq!(r.problem.num_vars(), 6);
    }

    #[test]
    fn fully_forced_box_is_checked_without_starting_a_relaxation() {
        let p = Problem::minimize(
            vec![-1.; 8],
            Csr::from_triplets(1, 8, (0..8).map(|j| (0, j, if j < 4 { -1. } else { 1. }))).unwrap(),
            Bounds::at_most(vec![-3.75]).unwrap(),
            Bounds::new(vec![0.; 8], vec![1.; 8]).unwrap(),
        )
        .unwrap();

        let ids = (0..8).collect::<Vec<_>>();
        let r = compress(&p, &ids, || false).unwrap();
        assert_eq!(r.problem.num_vars(), 0);
        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.nodes, 0);
        assert_eq!(
            result.incumbent.unwrap().x,
            [1., 1., 1., 1., 0., 0., 0., 0.]
        );
    }

    #[test]
    fn saturated_switches_close_the_gap_in_one_relaxation() {
        // x <= 20, x + 100 z <= 103, z binary. The original relaxation
        // earns 28.3 at (20, .83). The two integral alternatives earn
        // at most 20 and 13 respectively.
        let p = Problem::maximize(
            [1., 10.].repeat(16),
            Csr::from_triplets(
                16,
                32,
                (0..16).flat_map(|i| [(i, 2 * i, 1.), (i, 2 * i + 1, 100.)]),
            )
            .unwrap(),
            Bounds::at_most(vec![103.; 16]).unwrap(),
            Bounds::new(vec![0.; 32], [20., 1.].repeat(16)).unwrap(),
        )
        .unwrap();

        let integers = (1..32).step_by(2).collect::<Vec<_>>();
        let answer = solve_milp(&p, &integers, Settings::default(), 1).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        assert_eq!(answer.best_bound, Some(320.));
        assert_eq!(answer.incumbent.unwrap().x, [20., 0.].repeat(16));
    }

    #[test]
    fn both_row_orientations_preserve_every_integer_slice() {
        // Two large signed integer terms, both anchored away from zero,
        // and a continuous term. Compare the exact feasible intervals.
        for sign in [-1., 1.] {
            for power in [-60, 0, 60] {
                let s = sign * 2_f64.powi(power);
                let p = Problem::minimize(
                    vec![1.; 8],
                    Csr::from_triplets(1, 8, [(0, 0, 16. * s), (0, 1, -10. * s), (0, 2, s)])
                        .unwrap(),
                    if s > 0. {
                        Bounds::at_most(vec![65. * s])
                    } else {
                        Bounds::at_least(vec![65. * s])
                    }
                    .unwrap(),
                    Bounds::new(
                        vec![1., -2., 0., 0., 0., 0., 0., 0.],
                        vec![3., 1., 4., 1., 1., 1., 1., 1.],
                    )
                    .unwrap(),
                )
                .unwrap();
                let r = compress(&p, &[0, 1], || false).unwrap();
                let q = r.problem;
                assert_eq!(q.constraints().values(), [7. * s, -7. * s, s]);
                let limit = if s > 0. {
                    q.row_bounds().upper()[0]
                } else {
                    q.row_bounds().lower()[0]
                };

                for x in 1..=3 {
                    for y in -2..=1 {
                        let rhs = 65 - 16 * x + 10 * y;
                        let reduced = limit / s - 7. * f64::from(x - y);
                        assert_eq!(rhs.min(4) as f64, reduced.min(4.));
                    }
                }
            }
        }
    }
}
