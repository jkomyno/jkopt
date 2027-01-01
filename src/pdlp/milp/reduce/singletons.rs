//! Recover direct costs and inequalities from auxiliary continuous
//! variables that occur only once. Eliminate at most one per equality
//! so the removed coordinates are independent during reconstruction.

use super::{Bounds, Csr, Problem, Reduced, Sense, exact, product, quotient, sum};
use crate::scalar::Dot;

mod grid;
mod neighbor;

pub(in crate::pdlp::milp) use neighbor::alternate;

pub(super) use grid::align;

pub(super) struct Singleton {
    row: usize,
    column: usize,
    coefficient: f64,
}

impl Singleton {
    fn target(&self, p: &Problem) -> f64 {
        let b = p.row_bounds();
        let lower = b.lower()[self.row];

        if lower.is_finite() {
            lower
        } else {
            b.upper()[self.row]
        }
    }

    // From a*x + v*z = b infer z >= 0 only if the least possible
    // value of -sign(v)*a*x is at least -sign(v)*b. Round each
    // intermediate lower bound down, even for integral columns.
    fn redundant_charge(&self, p: &Problem) -> bool {
        let j = self.column;
        let vars = p.var_bounds();
        let (cols, vs) = p.constraints().row(self.row);

        if vars.lower()[j] != 0.
            || vars.upper()[j] != f64::INFINITY
            || cols.iter().all(|&k| p.objective()[k as usize] == 0.)
        {
            return false;
        }

        let sign = -self.coefficient.signum();
        let mut min = 0.;

        for (&k, &v) in cols.iter().zip(vs) {
            let k = k as usize;

            if k != j {
                let x = if sign * v > 0. {
                    vars.lower()[k]
                } else {
                    vars.upper()[k]
                };

                if !x.is_finite() {
                    return false;
                }
                min = sum(min, product(v * sign, x).0).0;
            }
        }
        min.is_finite() && min >= sign * p.row_bounds().lower()[self.row]
    }

    // Report a rounded unpriced slack so the parent can try a joint repair.
    pub(super) fn restore(
        &self,
        p: &Problem,
        x: &mut [f64],
        prices: &[f64],
        cost: Option<&mut f64>,
    ) -> bool {
        let mut residual = Dot::default();
        residual.accumulate(self.target(p), 1.);
        let (cols, values) = p.constraints().row(self.row);

        for (&j, &a) in cols.iter().zip(values) {
            if j as usize != self.column {
                residual.accumulate(-a, x[j as usize]);
            }
        }
        let mut value = residual.value() / self.coefficient;
        // If a singleton alone carries the price, the recorded cost
        // determines its target. With multiple charges we must
        // reconstruct every coordinate from its own equation.
        // Rounding its definition before adding the offset can change
        // the rounded cost. Prefer the exact target. If consecutive
        // coordinates straddle it, only the conservative endpoint can
        // stand in for the primal cost. The dual bound stays unchanged.
        let price = prices[self.column];

        if price == 0. && residual.error != 0. && value.is_finite() {
            // Recover the low part of b - a*x before division.
            // Rounding it away can move a large slack by one ulp.
            let error = (-value).mul_add(self.coefficient, residual.sum) + residual.error;
            let corrected = value + error / self.coefficient;

            if corrected.is_finite() {
                value = corrected;
            }
        }

        if price != 0.
            && value.is_finite()
            && let Some(target) = cost
            && single_cost(p) == Some(self.column)
        {
            let actual = price.mul_add(value, p.offset());

            if actual != *target && actual.is_finite() {
                let other = if (actual < *target) == (price > 0.) {
                    value.next_up()
                } else {
                    value.next_down()
                };

                let alternate = price.mul_add(other, p.offset());

                if alternate == *target {
                    value = other;
                } else if alternate.is_finite() && (actual < *target) != (alternate < *target) {
                    if p.sense().sign() * actual < p.sense().sign() * *target {
                        value = other;
                        *target = alternate;
                    } else {
                        *target = actual;
                    }
                }
            }
        }
        x[self.column] = if value.is_finite() {
            value.clamp(
                p.var_bounds().lower()[self.column],
                p.var_bounds().upper()[self.column],
            )
        } else {
            value
        };

        price == 0.
            && value.is_finite()
            && (-x[self.column]).mul_add(self.coefficient, residual.sum) + residual.error != 0.
    }
}

pub(in crate::pdlp::milp) const COMPLETION_LIMIT: usize = 768;

// Complete a trial assignment in place. Rows with the same shared
// support can be opposite sides of a single equality. Ignore private
// terms when grouping them. Prefer a repeated unbounded column over
// the independent slacks, and leave the latter at their bounds.
// This only picks a trial basis. The caller checks all original rows.
pub(in crate::pdlp::milp) fn complete(
    p: &Problem,
    ids: &[usize],
    prices: &[f64],
    x: &mut [f64],
) -> bool {
    if p.num_vars() > COMPLETION_LIMIT {
        return false;
    }

    let mut owner = [usize::MAX; COMPLETION_LIMIT];
    let b = p.row_bounds();
    let equality = |i: usize| b.lower()[i] == b.upper()[i];
    let shared = p.num_rows();
    let mut degree = [0u8; COMPLETION_LIMIT];

    for &j in p.constraints().col_idx() {
        let count = &mut degree[j as usize];
        *count = (*count + 1).min(2);
    }

    let same = |i: usize, k: usize| {
        let first = p.constraints().row(i).0;
        let second = p.constraints().row(k).0;
        let repeated = |&&j: &&u32| degree[j as usize] > 1;
        first == second
            || first
                .iter()
                .filter(repeated)
                .eq(second.iter().filter(repeated))
    };

    for &j in ids {
        owner[j] = shared;
    }

    for i in 0..shared {
        let cols = p.constraints().row(i).0;

        for &j in cols {
            let slot = &mut owner[j as usize];

            if *slot == shared {
                continue;
            }

            if *slot == usize::MAX {
                *slot = i;
            } else if !same(*slot, i) {
                *slot = shared;
            } else if equality(i) && !equality(*slot) {
                *slot = i;
            }
        }
    }

    let mut pivots = [const {
        Singleton {
            column: 0,
            row: 0,
            coefficient: 0.,
        }
    }; COMPLETION_LIMIT];

    let mut n = 0;
    let vars = p.var_bounds();
    let mut misses = false;

    for i in 0..shared {
        if !b.lower()[i].is_finite() && !b.upper()[i].is_finite() {
            continue;
        }
        let (cols, vs) = p.constraints().row(i);
        let repeated = cols.iter().any(|&j| {
            let j = j as usize;
            degree[j] > 1 && owner[j] != shared && vars.upper()[j].is_infinite()
        });

        let mut widest = 0.;

        for (&j, &a) in cols.iter().zip(vs) {
            let j = j as usize;

            if owner[j] != i || prices[j] != 0. || repeated && degree[j] == 1 {
                continue;
            }
            let width = (vars.upper()[j] - vars.lower()[j]) * a.abs();

            if width > widest {
                widest = width;
                pivots[n] = Singleton {
                    row: i,
                    column: j,
                    coefficient: a,
                };
            }
        }
        if widest > 0. {
            misses |= pivots[n].restore(p, x, prices, None);
            n += 1;
        }
    }

    if misses {
        let fixed = (0..p.num_vars()).filter(|&j| degree[j] == 1 && vars.upper()[j].is_infinite());
        grid::align(p, ids.iter().copied().chain(fixed), &pivots[..n], prices, x);
    }

    n > 0
}

// A single cost avoids cancellation with existing prices.
fn single_cost(p: &Problem) -> Option<usize> {
    let mut priced = p.objective().iter().enumerate().filter(|(_, c)| **c != 0.);
    let (j, _) = priced.next()?;
    priced.next().is_none().then_some(j)
}

// Only a free total can absorb a translation without adding a row.
pub(in crate::pdlp::milp) fn total_column(p: &Problem) -> Option<usize> {
    single_cost(p).filter(|&j| free(p.var_bounds(), j))
}

// Restoring the total before its continuous copies can miss a row
// that admits a representable point in the full model. In that case
// eliminate it now so both maps can be undone before validation.
// The magnitude estimate only selects a processing order.
pub(in crate::pdlp::milp) fn project_discrete_total(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: impl Fn() -> bool,
) -> Option<Reduced> {
    let j = coarse_total(p, ids, tol, &stop)?;
    project(p, ids, stop).filter(|r| r.columns.binary_search(&j).is_err())
}

// A wide price interval is harmless if the constant and every
// integer increment lie on the coarsest grid that it can reach.
// Otherwise reconstructing the cost can skip the row tolerance.
// This test selects presolve order only.
pub(super) fn coarse_total(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: &impl Fn() -> bool,
) -> Option<usize> {
    let j = total_column(p)?;
    let b = p.row_bounds();

    for i in 0..p.num_rows() {
        if i % 512 == 0 && stop() {
            return None;
        }
        if b.lower()[i] != b.upper()[i] {
            continue;
        }
        let (cols, values) = p.constraints().row(i);
        let Ok(k) = cols.binary_search(&(j as u32)) else {
            continue;
        };

        let vars = p.var_bounds();
        let mut size = b.lower()[i].abs();

        for (&q, &a) in cols.iter().zip(values) {
            let q = q as usize;

            if j != q {
                let m = vars.lower()[q].abs().max(vars.upper()[q].abs());
                size += a.abs() * m;
            }
        }
        let quantity = size / values[k].abs();

        if !quantity.is_finite() || (quantity.next_up() - quantity) * values[k].abs() <= tol {
            return None;
        }

        // This order matters when no priced quantity can absorb a rounding
        // error in the reduced model. Keep continuous prices available
        // for its usual postsolve.
        let discrete = ids
            .iter()
            .filter(|&&id| cols.binary_search(&(id as u32)).is_ok())
            .count();

        if discrete + 1 != cols.len() {
            return None;
        }

        let spacing = quantity.next_up() - quantity;
        let aligned = |v| {
            super::super::units::quotient(v, values[k]).is_some_and(|q| (q / spacing).fract() == 0.)
        };

        return (!aligned(b.lower()[i]) || values.iter().any(|&v| !aligned(v))).then_some(j);
    }
    None
}

fn free(bounds: &Bounds, j: usize) -> bool {
    bounds.lower()[j].is_infinite() && bounds.upper()[j].is_infinite()
}

// Project l <= (b - a*x)/v <= u. Every finite endpoint must be
// representable exactly, including the product before subtraction.
fn range(b: f64, v: f64, l: f64, u: f64) -> Option<(f64, f64)> {
    let end = |x: f64| {
        if x.is_infinite() {
            Some(-v * x)
        } else {
            exact(sum(b, -exact(product(v, x))?))
        }
    };
    let (a, c) = (end(l)?, end(u)?);
    Some(if v > 0. { (c, a) } else { (a, c) })
}

// a*x + v*z = b, so c*z = (c/v)*b - (c/v)*a*x.
pub(super) fn direct_cost(p: &Problem, column: usize, v: f64, b: f64) -> Option<(f64, f64)> {
    substitute(p.objective()[column], v, b, p.offset())
}

fn substitute(price: f64, v: f64, b: f64, base: f64) -> Option<(f64, f64)> {
    let ratio = exact(quotient(price, v))?;
    let offset = exact(sum(base, exact(product(ratio, b))?))?;
    Some((ratio, offset))
}

pub(in crate::pdlp::milp) fn project(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Reduced> {
    let n = p.num_vars();
    let m = p.num_rows();
    let rows = p.row_bounds();
    let vars = p.var_bounds();
    let unpriced = |j: usize| {
        p.objective()[j] == 0. && vars.lower()[j] == 0. && vars.upper()[j] == f64::INFINITY
    };

    if ids.len() >= n || !(0..m).any(|i| rows.lower()[i] == rows.upper()[i]) {
        return None;
    }
    let continuous = n - ids.len();
    let cost = single_cost(p);
    let total = cost.filter(|&j| free(vars, j));
    // Keep an isolated, bounded objective column in the basis as a
    // cheap dense cutoff unless substitution exposes a small selection
    // or removes a block of private slacks.
    let bounded_slack = |&j: &usize| {
        p.objective()[j] == 0.
            && vars.lower()[j] != vars.upper()[j]
            && !free(vars, j)
            && !unpriced(j)
    };

    // Multiple nonnegative private charges can hide an otherwise
    // discrete model. Check their actual incidence in the shared
    // column pass below before eliminating any priced variable.
    let charges = continuous <= m
        && continuous > 1
        && cost.is_none()
        && p.objective().iter().filter(|&&c| c != 0.).count()
            > ids.iter().filter(|&&j| p.objective()[j] != 0.).count()
        && (0..n)
            .filter(|&j| vars.lower()[j] == 0. && vars.upper()[j] == f64::INFINITY)
            .take(continuous)
            .count()
            == continuous;

    let selection =
        charges || continuous <= m && total.is_none() && super::super::cardinality::capped(p, ids);

    let bounded = selection
        || continuous <= m
            && (0..n).filter(bounded_slack).count()
                > ids.iter().copied().filter(bounded_slack).count();

    if total.is_none() && !(0..n).any(unpriced) {
        // Only the all-private projection could remove a column. Each
        // continuous variable needs its own equality. A small binary
        // selection may spread costs over its bounded resources.
        if !bounded
            || (0..m)
                .filter(|&i| rows.lower()[i] == rows.upper()[i])
                .take(continuous)
                .count()
                < continuous
            || (!selection
                && cost.is_none()
                && p.objective().iter().filter(|&&c| c != 0.).count()
                    > ids.iter().filter(|&&j| p.objective()[j] != 0.).count())
        {
            return None;
        }
    }

    // Reuse the column counts as the old-to-new index map.
    let a = p.constraints();

    let mut index = vec![0u32; n];

    for block in a.col_idx().chunks(4096) {
        if stop() {
            return None;
        }

        for &j in block {
            let count = &mut index[j as usize];
            *count = (*count + 1).min(2);
        }
    }

    for &j in ids {
        index[j] = 0;
    }

    // When every continuous column has a private equality, expose
    // the pure integer problem and its objective lattice. Otherwise
    // retain structural continuous variables for the mixed solvers.
    let all = bounded
        && index
            .iter()
            .enumerate()
            .filter(|(_, count)| **count == 1)
            .filter(|&(j, _)| selection || p.objective()[j] == 0. || Some(j) == cost)
            .count()
            == continuous
        && (0..m).all(|i| {
            let mut singleton = a.row(i).0.iter().filter(|&&j| index[j as usize] == 1);
            singleton.next().is_none()
                || rows.lower()[i] == rows.upper()[i] && singleton.next().is_none()
        });

    let total = if all { cost } else { total };
    let mut singletons = Vec::new();

    for i in 0..m {
        if rows.lower()[i] != rows.upper()[i] {
            continue;
        }
        let (cols, values) = a.row(i);

        let mut slack = None;

        for (&j, &v) in cols.iter().zip(values) {
            let j = j as usize;

            if index[j] != 1 || v == 0. {
                continue;
            }

            if total == Some(j) {
                slack = Some((j, v));
                break;
            }
            if slack.is_none() && (all || unpriced(j)) {
                slack = Some((j, v));

                if total.is_none() {
                    break;
                }
            }
        }
        if let Some((column, coefficient)) = slack {
            index[column] = u32::MAX;
            singletons.push(Singleton {
                row: i,
                column,
                coefficient,
            });
        }
    }
    if singletons.is_empty() || stop() {
        return None;
    }

    let mut columns = Vec::with_capacity(n - singletons.len());

    for (j, slot) in index.iter_mut().enumerate() {
        if *slot != u32::MAX {
            *slot = columns.len() as u32;
            columns.push(j);
        }
    }

    let mut lower = rows.lower().to_vec();
    let mut upper = rows.upper().to_vec();

    let pick = |v: &[f64]| columns.iter().map(|&j| v[j]).collect::<Vec<_>>();
    let mut objective = pick(p.objective());
    let mut offset = p.offset();
    let mut nnz = a.nnz() - singletons.len();

    let mut row_count = m;

    for pivot in &singletons {
        let price = p.objective()[pivot.column];

        if price != 0. {
            let (ratio, constant) = substitute(price, pivot.coefficient, lower[pivot.row], offset)?;
            offset = constant;
            let (cols, values) = a.row(pivot.row);

            for (&j, &value) in cols.iter().zip(values) {
                let k = index[j as usize];

                if k != u32::MAX {
                    let cost = &mut objective[k as usize];
                    *cost = exact(sum(*cost, exact(product(-ratio, value))?))?;
                }
            }
        }

        let (i, j) = (pivot.row, pivot.column);

        if free(vars, j) || charges && all && pivot.redundant_charge(p) {
            lower[i] = f64::NEG_INFINITY;
            upper[i] = f64::INFINITY;
            nnz -= a.row(i).0.len() - 1;
            row_count -= 1;
        } else {
            (lower[i], upper[i]) = range(
                lower[i],
                pivot.coefficient,
                vars.lower()[j],
                vars.upper()[j],
            )?;
        }
    }

    let mut ptr = Vec::with_capacity(row_count + 1);
    let mut cols = Vec::with_capacity(nnz);
    let mut values = Vec::with_capacity(nnz);

    ptr.push(0);

    for i in 0..m {
        if i % 128 == 0 && stop() {
            return None;
        }
        // Only a projected equality can have become free. Compact
        // both bound arrays while copying the retained rows.
        if rows.lower()[i] == rows.upper()[i]
            && lower[i] == f64::NEG_INFINITY
            && upper[i] == f64::INFINITY
        {
            continue;
        }

        let k = ptr.len() - 1;
        lower[k] = lower[i];
        upper[k] = upper[i];
        let (js, vs) = a.row(i);

        for (&j, &v) in js.iter().zip(vs) {
            let k = index[j as usize];

            if k != u32::MAX {
                cols.push(k);
                values.push(v);
            }
        }
        ptr.push(cols.len() as u32);
    }

    lower.truncate(row_count);
    upper.truncate(row_count);

    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let problem = build(
        objective,
        Csr::from_raw_parts(row_count, columns.len(), ptr, cols, values).ok()?,
        Bounds::new(lower, upper).ok()?,
        Bounds::new(pick(vars.lower()), pick(vars.upper())).ok()?,
    )
    .ok()?
    .with_offset(offset)
    .ok()?;

    Some(Reduced {
        problem,
        integers: ids.iter().map(|&j| index[j] as usize).collect(),
        columns,
        values: Vec::new(),
        copies: Vec::new(),
        singletons,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MilpStatus, Settings, solve_milp};

    #[test]
    fn both_sides_survive_column_mapping_and_exact_cost_checks() {
        let p = Problem::maximize(
            vec![0., 3., 0., 1.],
            Csr::from_triplets(
                2,
                4,
                [
                    (0, 0, 3.),
                    (0, 1, 2.),
                    (0, 3, 1.),
                    (1, 1, 1.),
                    (1, 2, -7.),
                    (1, 3, 2.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![5., 1.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![f64::INFINITY, 3., f64::INFINITY, 3.]).unwrap(),
        )
        .unwrap()
        .with_offset(-2.)
        .unwrap();
        let r = project(&p, &[3, 1], || false).unwrap();
        assert_eq!(r.columns, [1, 3]);
        assert_eq!(r.integers, [1, 0]);
        assert_eq!(r.problem.row_bounds().lower(), &[f64::NEG_INFINITY, 1.]);
        assert_eq!(r.problem.row_bounds().upper(), &[5., f64::INFINITY]);
        assert_eq!(r.expand(&p, vec![2., 0.]), [1. / 3., 2., 1. / 7., 0.]);
        assert!(project(&p, &[1, 3], || true).is_none());
        let mut mixed = p.clone();
        let bounds = Bounds::new(vec![5., 1.], vec![5., f64::INFINITY]).unwrap();
        mixed.set_row_bounds(bounds).unwrap();
        let partial = project(&mixed, &[1, 3], || false).unwrap();
        assert_eq!(partial.columns, [1, 2, 3]);
        assert_eq!(
            partial.problem.row_bounds().lower(),
            &[f64::NEG_INFINITY, 1.]
        );
        assert_eq!(partial.problem.row_bounds().upper(), &[5., f64::INFINITY]);
        assert!(project(&partial.problem, &partial.integers, || false).is_none());
        let answer = solve_milp(&p, &[3, 1], Settings::default(), 64).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        let point = answer.incumbent.unwrap();
        assert_eq!(point.objective, 5.);
        assert_eq!(point.x, [0., 2., 3. / 7., 1.]);
    }

    #[test]
    fn projected_optima_match_direct_enumeration_with_signed_slacks() {
        let mut state = 851043_u64;
        let mut sample = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 32) % 13) as f64 - 6.
        };

        let ids = [1, 3, 4, 6];

        for trial in 0..96 {
            let mut costs = vec![0.; 7];
            let mut upper = vec![f64::INFINITY; 7];

            for j in ids {
                costs[j] = sample();
                upper[j] = 1.;
            }

            let mut entries = Vec::new();
            let mut rhs = Vec::new();
            let mut signs = Vec::new();

            for (i, column) in [0, 2, 5].into_iter().enumerate() {
                let sign = if trial & (1 << i) == 0 { 1. } else { -1. };
                signs.push(sign);
                entries.push((i, column, sign * [3., 7., 0.5][i]));

                for j in ids {
                    entries.push((i, j, sample()));
                }

                rhs.push(sample());
            }

            let p = Problem::minimize(
                costs,
                Csr::from_triplets(3, 7, entries).unwrap(),
                Bounds::equal_to(rhs.clone()).unwrap(),
                Bounds::new(vec![0.; 7], upper).unwrap(),
            )
            .unwrap()
            .with_offset(-2.)
            .unwrap();

            let mut best = f64::INFINITY;

            for assignment in 0..16 {
                let mut x = [0.; 7];

                for (i, j) in ids.into_iter().enumerate() {
                    x[j] = f64::from(assignment & (1 << i) != 0);
                }

                if (0..3).all(|i| signs[i] * (rhs[i] - p.constraints().row_dot(i, &x)) >= 0.) {
                    best = best.min(p.objective_value(&x));
                }
            }

            let answer = solve_milp(&p, &ids, Settings::default(), 512).unwrap();

            if best.is_finite() {
                assert_eq!(answer.status, MilpStatus::Optimal, "trial {trial}");
                let point = answer.incumbent.unwrap();
                assert_eq!(point.objective, best);
                assert!(point.violation <= 1e-8);
            } else {
                assert_eq!(answer.status, MilpStatus::Infeasible, "trial {trial}");
            }
        }
    }

    #[test]
    fn total_and_slacks_are_recovered_together_with_either_sign() {
        // The middle equality defines a signed cost. The others
        // impose x + y <= 3 and y >= 1 in the original coordinates.
        for scale in [-4., -0.5, 0.25, 1., 2.] {
            for sign in [-1., 1.] {
                let p = Problem::maximize(
                    vec![0., sign, 0., 0., 0.],
                    Csr::from_triplets(
                        3,
                        5,
                        [
                            (0, 0, 1.),
                            (0, 2, 1.),
                            (0, 4, 1.),
                            (1, 0, 2. * scale),
                            (1, 1, -scale * sign),
                            (1, 2, -3. * scale),
                            (2, 2, 1.),
                            (2, 3, -2.),
                        ],
                    )
                    .unwrap(),
                    Bounds::equal_to(vec![3., 4. * scale, 1.]).unwrap(),
                    Bounds::new(
                        vec![0., f64::NEG_INFINITY, 0., 0., 0.],
                        vec![3., f64::INFINITY, 3., f64::INFINITY, f64::INFINITY],
                    )
                    .unwrap(),
                )
                .unwrap()
                .with_offset(0.25)
                .unwrap();

                let ids = [2, 0];
                assert!(project(&p, &ids, || true).is_none());
                let r = project(&p, &ids, || false).unwrap();
                assert_eq!(r.columns, [0, 2]);
                assert_eq!(r.integers, [1, 0]);
                assert_eq!(r.problem.objective(), [2., -3.]);
                assert_eq!(r.problem.offset(), -3.75);
                assert_eq!(r.problem.row_bounds().lower(), [f64::NEG_INFINITY, 1.]);
                assert_eq!(r.problem.row_bounds().upper(), [3., f64::INFINITY]);
                assert_eq!(r.expand(&p, vec![0., 2.]), [0., -10. * sign, 2., 0.5, 1.]);
                let answer = solve_milp(&p, &ids, Settings::default(), 64).unwrap();
                assert_eq!(answer.status, MilpStatus::Optimal);
                let best = answer.incumbent.unwrap();
                assert_eq!(best.objective, -2.75);
                assert_eq!(best.x, [2., -3. * sign, 1., 0., 0.]);
            }
        }
    }

    #[test]
    fn divide_the_unrounded_remainder_of_a_private_row() {
        // At y = 3 * 2^26, the floats around 3y are four
        // y steps apart. The numerator rounds six steps to eight,
        // losing an exactly representable solution on division.
        let base = 3. * 2f64.powi(26);
        let step = base.next_up() - base;
        let y = base + 2. * step;
        assert_ne!((3. * base + 6. * step) / 3., y);

        for a in [-3., 3.] {
            let p = Problem::minimize(
                vec![-1., 0.],
                Csr::from_triplets(1, 2, [(0, 0, -2. * a * step), (0, 1, a)]).unwrap(),
                Bounds::equal_to(vec![a * base]).unwrap(),
                Bounds::new(vec![0.; 2], vec![1., f64::INFINITY]).unwrap(),
            )
            .unwrap();
            let reduced = project(&p, &[0], || false).unwrap();
            assert_eq!(reduced.expand(&p, vec![1.]), [1., y]);
        }
    }

    #[test]
    fn shifted_total_avoids_rounding_the_cost_twice() {
        // With x=w=1 the exact objective is just above the midpoint
        // between 3 and its successor. Rounding y first gives a tie.
        let tail = 5. * 2f64.powi(-54);

        for sign in [1., -1.] {
            let p = Problem::minimize(
                vec![0., 0., sign],
                Csr::from_triplets(
                    2,
                    3,
                    [
                        (0, 0, 1.),
                        (0, 1, tail),
                        (0, 2, -sign),
                        (1, 0, 1.),
                        (1, 1, 1.),
                    ],
                )
                .unwrap(),
                Bounds::equal_to(vec![0., 2.]).unwrap(),
                Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY]).unwrap(),
            )
            .unwrap()
            .with_offset(2.)
            .unwrap();

            let ids = &[0, 1];
            let reduced = project(&p, ids, || false).unwrap();
            let cost = reduced.problem.objective_value(&[1., 1.]);
            assert_eq!(cost, 3f64.next_up());
            let mut expected = cost;
            let x = reduced.expand_at(&p, vec![1., 1.], Some(&mut expected));
            assert_eq!(expected, cost);
            assert_eq!(p.objective_value(&x), cost);
            let result = solve_milp(&p, ids, Settings::default(), 64).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(result.best_bound, Some(cost));
            let point = result.incumbent.unwrap();
            assert_eq!(point.objective, cost);
            assert!(point.violation <= f64::EPSILON);
        }
    }

    #[test]
    fn a_free_cost_column_can_skip_the_projected_objective() {
        // 84 - 52 - 2^-48 is representable. Neither binary64
        // neighbor of -52 - 2^-48 produces it after adding 84.
        let tail = 2f64.powi(-48);
        let target = 32f64.next_down();

        for sense in [1., -1.] {
            for price in [1., -1.] {
                let build = if sense > 0. {
                    Problem::minimize
                } else {
                    Problem::maximize
                };

                let p = build(
                    vec![0., 0., price],
                    Csr::from_triplets(
                        2,
                        3,
                        [
                            (0, 0, -52.),
                            (0, 1, -tail),
                            (0, 2, -price),
                            (1, 0, 1.),
                            (1, 1, 1.),
                        ],
                    )
                    .unwrap(),
                    Bounds::equal_to(vec![0., 2.]).unwrap(),
                    Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY])
                        .unwrap(),
                )
                .unwrap()
                .with_offset(84.)
                .unwrap();

                let ids = &[0, 1];
                let reduced = project(&p, ids, || false).unwrap();
                assert_eq!(reduced.problem.objective_value(&[1., 1.]), target);
                let result = solve_milp(&p, ids, Settings::default(), 64).unwrap();
                assert_eq!(result.status, MilpStatus::Optimal);
                assert_eq!(result.best_bound, Some(target));
                let point = result.incumbent.unwrap();
                assert_eq!(point.objective, p.objective_value(&point.x));
                assert_eq!(sense * (point.objective - target), tail);
                assert!(point.violation <= tail);
                assert_eq!(result.gap, Some(tail / point.objective));
            }
        }
    }

    #[test]
    fn an_adjacent_cost_must_still_close_the_gap() {
        // The defining equality misses by less than 10^-17, but
        // adjoining values of the cost column give 0 or 128 for a
        // projected objective of 1. Neither justifies an optimum.
        let price = 2f64.powi(60);
        let p = Problem::minimize(
            vec![0., 0., price],
            Csr::from_triplets(
                2,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, -price.recip()),
                    (0, 2, 1.),
                    (1, 0, 1.),
                    (1, 1, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![0., 2.]).unwrap(),
            Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY]).unwrap(),
        )
        .unwrap()
        .with_offset(price)
        .unwrap();

        let ids = &[0, 1];
        let reduced = project(&p, ids, || false).unwrap();
        let mut cost = reduced.problem.objective_value(&[1., 1.]);
        assert_eq!(cost, 1.);
        let x = reduced.expand_at(&p, vec![1., 1.], Some(&mut cost));
        assert_eq!(p.objective_value(&x), 128.);
        let result = solve_milp(&p, ids, Settings::default(), 64).unwrap();
        assert_eq!(result.status, MilpStatus::NumericalError);
        assert!(result.incumbent.is_none() && result.gap.is_none());
    }

    #[test]
    fn bounded_singletons_expose_the_integer_problem_without_losing_either_limit() {
        for v in [-4., -0.5, 0.25, 2.] {
            for w in [-8., -2., 1., 0.5] {
                for sign in [-1., 1.] {
                    // -1 <= 2x - y - 3 <= 2, 1 <= 3x + y - 5 <= 5.
                    let p = Problem::minimize(
                        vec![0., 0., sign * 2., 0.],
                        Csr::from_triplets(
                            2,
                            4,
                            [
                                (0, 0, 2. * v),
                                (0, 1, -v),
                                (0, 3, -v),
                                (1, 0, 3. * w),
                                (1, 1, w),
                                (1, 2, -w),
                            ],
                        )
                        .unwrap(),
                        Bounds::equal_to(vec![3. * v, 5. * w]).unwrap(),
                        Bounds::new(vec![0., 0., 1., -1.], vec![4., 4., 5., 2.]).unwrap(),
                    )
                    .unwrap()
                    .with_offset(-0.25)
                    .unwrap();

                    let ids = [1, 0];
                    let r = project(&p, &ids, || false).unwrap();
                    assert_eq!(r.integers, [1, 0]);
                    assert_eq!(r.columns, [0, 1]);
                    assert_eq!(r.problem.num_rows(), 2);
                    let mut best = f64::INFINITY;

                    for x in 0..=4 {
                        for y in 0..=4 {
                            let (x, y) = (f64::from(x), f64::from(y));
                            let (s, t) = (2. * x - y - 3., 3. * x + y - 5.);
                            let want = (-1. ..=2.).contains(&s) && (1. ..=5.).contains(&t);
                            let got = (0..2).all(|i| {
                                let z = r.problem.constraints().row_dot(i, &[x, y]);
                                let b = r.problem.row_bounds();
                                b.lower()[i] <= z && z <= b.upper()[i]
                            });
                            assert_eq!(got, want);

                            if want {
                                let expected = p.objective_value(&[x, y, t, s]);
                                assert_eq!(r.problem.objective_value(&[x, y]), expected);
                                best = best.min(expected);
                            }
                        }
                    }

                    let answer = solve_milp(&p, &ids, Settings::default(), 64).unwrap();
                    assert_eq!(answer.status, MilpStatus::Optimal);
                    let point = answer.incumbent.unwrap();
                    assert_eq!(point.violation, 0.);
                    assert_eq!(point.objective, best);
                }
            }
        }
    }

    #[test]
    fn a_private_total_can_expose_a_selection_with_both_spending_limits() {
        for pivot in [-2., 0.5] {
            for sign in [-1., 1.] {
                let p = Problem::minimize(
                    vec![0., sign, 0., 0.],
                    Csr::from_triplets(
                        2,
                        4,
                        [
                            (0, 0, -pivot),
                            (0, 1, pivot),
                            (0, 2, -3. * pivot),
                            (0, 3, -5. * pivot),
                            (1, 0, 2.),
                            (1, 2, 2.),
                            (1, 3, 2.),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(vec![0., 2.], vec![0., 4.]).unwrap(),
                    Bounds::new(vec![0., 4., 0., 0.], vec![1., 6., 1., 1.]).unwrap(),
                )
                .unwrap();

                let ids = [3, 0, 2];
                let reduced = project(&p, &ids, || false).unwrap();
                assert_eq!(reduced.problem.num_vars(), 3);
                let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
                assert_eq!(result.status, MilpStatus::Optimal);
                assert_eq!(result.nodes, 0);
                let point = result.incumbent.unwrap();
                assert_eq!(point.violation, 0.);
                assert_eq!(point.objective, if sign > 0. { 4. } else { -6. });
            }
        }
    }

    #[test]
    fn private_charges_disappear_only_when_the_full_box_allows_it() {
        let ids = [2, 1];

        for rhs in [-8., (-8f64).next_up()] {
            // a = 3x - 2y - rhs, b = x/4. At x=0, y=4, even a
            // single ulp above -8 makes the first charge negative.
            let p = Problem::minimize(
                vec![0.5, 0., 0., 2.],
                Csr::from_triplets(
                    4,
                    4,
                    [
                        (0, 0, -1.),
                        (0, 1, 3.),
                        (0, 2, -2.),
                        (1, 1, 1.),
                        (1, 2, 1.),
                        (2, 1, -0.5),
                        (2, 3, 2.),
                        (3, 1, 1.),
                        (3, 2, -1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![rhs, f64::NEG_INFINITY, 0., -4.],
                    vec![rhs, 6., 0., f64::INFINITY],
                )
                .unwrap(),
                Bounds::new(vec![0.; 4], vec![f64::INFINITY, 3., 4., f64::INFINITY]).unwrap(),
            )
            .unwrap();

            let r = project(&p, &ids, || false).unwrap();
            let b = r.problem.row_bounds();
            let extra = usize::from(rhs > -8.);
            assert_eq!(r.integers, [1, 0]);
            assert_eq!(r.problem.num_rows(), 2 + extra);
            assert_eq!(r.problem.objective(), [2., -1.]);
            assert_eq!(&b.lower()[extra..], [f64::NEG_INFINITY, -4.]);
            assert_eq!(&b.upper()[extra..], [6., f64::INFINITY]);
            assert_eq!(r.problem.constraints().row(extra).1, [1., 1.]);
            assert_eq!(r.problem.constraints().row(extra + 1).1, [1., -1.]);

            if extra > 0 {
                assert_eq!(b.lower()[0], rhs);
                assert_eq!(b.upper()[0], f64::INFINITY);
                assert_eq!(r.problem.constraints().row(0).1, [3., -2.]);
            } else {
                let free = vec![1., 4.];
                let cost = r.problem.objective_value(&free);
                let full = r.expand(&p, free);
                assert_eq!(full, [3., 1., 4., 0.25]);
                assert_eq!(p.objective_value(&full), cost);
            }
        }
    }

    #[test]
    fn reprice_several_resources_and_restore_each_private_quantity() {
        let ids = [4, 0, 2];

        for build in [Problem::minimize, Problem::maximize] {
            for a in [-2., 0.25] {
                for b in [-0.5, 4.] {
                    let p = build(
                        vec![10., 2., -3., -4., 7.],
                        Csr::from_triplets(
                            3,
                            5,
                            [
                                (0, 0, 1.),
                                (0, 2, 1.),
                                (0, 4, 1.),
                                (1, 0, a),
                                (1, 1, a),
                                (1, 2, 3. * a),
                                (1, 4, 2. * a),
                                (2, 0, 2. * b),
                                (2, 2, b),
                                (2, 3, -b),
                                (2, 4, 5. * b),
                            ],
                        )
                        .unwrap(),
                        Bounds::equal_to(vec![1., 5. * a, b]).unwrap(),
                        Bounds::new(vec![0.; 5], vec![1., 4., 1., 4., 1.]).unwrap(),
                    )
                    .unwrap()
                    .with_offset(-3.)
                    .unwrap();
                    let q = crate::pdlp::milp::units::reprice(&p, |i| [3., -3., 0.5][i]);

                    for (k, (first, second)) in
                        [(4., 1.), (2., 0.), (3., 4.)].into_iter().enumerate()
                    {
                        let r = project(&q, &ids, || false).unwrap();
                        assert_eq!(r.integers, [2, 0, 1]);
                        let mut free = vec![0.; 3];
                        free[k] = 1.;
                        let mut objective = r.problem.objective_value(&free);
                        let x = r.expand_at(&q, free, Some(&mut objective));
                        assert_eq!((x[1], x[3]), (first, second));
                        assert_eq!(p.objective_value(&x), objective);
                        assert_eq!(q.objective_value(&x), objective);
                    }
                }
            }
        }
    }

    #[test]
    fn defer_shared_or_inexact_resource_charges() {
        for (price, shared) in [(1., false), (3., true), (3., false)] {
            let mut entries = vec![
                (0, 0, 1.),
                (0, 1, 1.),
                (1, 0, 1.),
                (1, 2, 3.),
                (2, 1, 1.),
                (2, 3, 2.),
            ];

            if shared {
                entries.push((2, 2, 1.));
            }

            let p = Problem::minimize(
                vec![1., 2., price, 4.],
                Csr::from_triplets(3, 4, entries).unwrap(),
                Bounds::equal_to(vec![1., 2., 2.]).unwrap(),
                Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
            )
            .unwrap();
            assert_eq!(
                project(&p, &[0, 1], || false).is_some(),
                !shared && price == 3.
            );
        }
    }

    #[test]
    fn finite_limits_must_project_exactly() {
        let inf = f64::INFINITY;
        assert_eq!(range(3., -4., -2., inf), Some((-5., inf)));
        assert_eq!(range(3., -4., -inf, 1.), Some((-inf, 7.)));
        assert_eq!(range(3., 4., -inf, 1.), Some((-1., inf)));
        assert_eq!(range(1., 1., 0., 2f64.powi(-60)), None);
        assert_eq!(range(0., 3., 1., 1f64.next_up()), None);
        assert_eq!(range(0., f64::MAX, 0., 2.), None);
    }

    #[test]
    fn keep_isolated_bounded_integer_shared_and_inexact_cost_columns() {
        let model = |pivot: f64, ub: f64, extra: bool, offset: f64| {
            let mut rows = vec![(0, 0, 1.), (0, 1, pivot), (1, 0, 1.)];

            if extra {
                rows.push((1, 1, 1.));
            }

            Problem::minimize(
                vec![0., 1.],
                Csr::from_triplets(2, 2, rows).unwrap(),
                Bounds::equal_to(vec![1., 0.]).unwrap(),
                Bounds::new(vec![0., f64::NEG_INFINITY], vec![1., ub]).unwrap(),
            )
            .unwrap()
            .with_offset(offset)
            .unwrap()
        };

        let free = f64::INFINITY;
        let base = model(1., free, false, 0.);
        assert!(project(&base, &[0], || false).is_some());
        assert!(project(&base, &[1], || false).is_none());

        for p in [
            model(1., 2., false, 0.),
            model(1., free, true, 0.),
            model(3., free, false, 0.),
            model(1., free, false, 1e20),
        ] {
            assert!(project(&p, &[0], || false).is_none());
        }
    }

    #[test]
    fn keep_priced_bounded_shared_and_integer_columns() {
        let p = Problem::minimize(
            vec![1., 0., 0., 0., 0.],
            Csr::from_triplets(
                2,
                5,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 2, -1.),
                    (1, 3, 1.),
                    (1, 4, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![5., 1.]).unwrap(),
            Bounds::new(
                vec![0., 0., 0., 0., -1.],
                vec![
                    f64::INFINITY,
                    2.,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                ],
            )
            .unwrap(),
        )
        .unwrap();
        assert!(project(&p, &[3], || false).is_none());
    }
}
