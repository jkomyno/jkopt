//! LP bound propagation. The session keeps its original model and dimensions.

use super::{Bounds, Certificate, Instant, Point, Problem, Settings};

pub(super) enum Reduction {
    Unchanged,
    Tightened(Bounds),
    Conflict(Vec<f64>),
}

/// The signed row that supplied a tighter variable bound.
struct Tightening {
    row: usize,
    col: usize,
    coefficient: f64,
    lower: bool,
}

/// Expand a contradiction in the tightened box into original row multipliers.
fn explain(problem: &Problem, row: usize, sign: f64, changes: &[Tightening]) -> Reduction {
    let mut work = problem.constraints().nnz().saturating_mul(8);

    let mut y = vec![0.0; problem.num_rows()];

    let mut aty = vec![0.0; problem.num_vars()];
    let add = |y: &mut [f64], prices: &mut [f64], row: usize, weight: f64| {
        y[row] += weight;
        let (indices, values) = problem.constraints().row(row);

        for (&col, &a) in indices.iter().zip(values) {
            prices[col as usize] += weight * a;
        }
    };
    add(&mut y, &mut aty, row, sign);

    for change in changes.iter().rev() {
        let price = aty[change.col];

        if price != 0.0 && (price < 0.0) == change.lower {
            let Some(remaining) = work.checked_sub(problem.constraints().row(change.row).0.len())
            else {
                return Reduction::Unchanged;
            };
            work = remaining;
            let a = change.coefficient;
            let mut weight = -price / a;

            // A rounded quotient such as 2/3 leaves a remainder that voids
            // the certificate on an unbounded column. Scaling the whole
            // combination by |a| instead keeps integer multipliers exact.
            if weight.mul_add(a, price) != 0.0
                && let Some(remaining) = work.checked_sub(y.len() + aty.len())
            {
                work = remaining;

                for v in y.iter_mut().chain(&mut aty) {
                    *v *= a.abs();
                }

                weight = -price * a.signum();
            }
            add(&mut y, &mut aty, change.row, weight);
            aty[change.col] = 0.0;
        }
    }

    Reduction::Conflict(y)
}

pub(super) fn inspect(
    problem: &Problem,
    center: &mut Point,
    settings: &Settings,
    start: Instant,
) -> Option<Certificate> {
    let expired = || settings.expired(start);

    // Only the LP may move isolated columns to a cheaper endpoint.
    // Quadratic terms can still couple those columns to other variables.
    let center = problem.quadratic().is_none().then_some(center);

    if let Reduction::Conflict(y) = propagate(problem, center, expired) {
        let proof = Certificate::Infeasible { y };
        return proof.verify(problem).then_some(proof);
    }
    None
}

pub(super) fn propagate(
    problem: &Problem,
    center: Option<&mut Point>,
    expired: impl Fn() -> bool,
) -> Reduction {
    propagate_from(problem, problem.var_bounds(), center, expired)
}

// For a trial objective U, every point either costs at least U or lies
// in this smaller box. The lesser of U and its checked price bound is
// valid for the whole node, even when the LP estimate U is inaccurate.
pub(super) fn sublevel_bound(
    p: &Problem,
    vars: &Bounds,
    y: &[f64],
    cutoff: f64,
    expired: impl Fn() -> bool,
) -> Option<f64> {
    if !cutoff.is_finite() || expired() {
        return None;
    }

    let sign = p.sense().sign();
    // Bound the available increase above the cheapest box corner.
    let mut slack = (cutoff - sign * p.offset()).next_up();

    for (j, &c) in p.objective().iter().enumerate() {
        if c != 0. {
            let a = sign * c;
            let x = if a > 0. {
                vars.lower()[j]
            } else {
                vars.upper()[j]
            };
            slack = (-a).mul_add(x, slack).next_up();
        }
    }

    if !(slack >= 0. && slack.is_finite()) {
        return None;
    }

    let mut lo = vars.lower().to_vec();
    let mut hi = vars.upper().to_vec();

    for (j, &c) in p.objective().iter().enumerate() {
        let a = sign * c;

        if a > 0. {
            hi[j] = hi[j].min((lo[j] + (slack / a).next_up()).next_up());
        } else if a < 0. {
            lo[j] = lo[j].max((hi[j] + (slack / a).next_down()).next_down());
        }
    }
    let vars = Bounds::new(lo, hi).ok()?;
    let vars = match propagate_from(p, &vars, None, expired) {
        Reduction::Tightened(tighter) => tighter,
        Reduction::Unchanged => vars,
        Reduction::Conflict(_) => return None,
    };

    super::certificate::lower_bound(p, &vars, y).map(|bound| bound.min(cutoff))
}

const ROUNDS: usize = 8;

// Return the sign of a contradictory side. A continuous relaxation
// records the rows needed to explain every bound. Integer propagation
// only needs to know whether the box changed.
fn tighten_row<const COMPENSATED: bool>(
    problem: &Problem,
    row: usize,
    lower: &mut [f64],
    upper: &mut [f64],
    mut report: impl FnMut(Tightening),
) -> Option<f64> {
    use super::rounding::{product, quotient, sum as add, two_sum};
    let rows = problem.row_bounds();
    let (indices, values) = problem.constraints().row(row);
    let entries = || {
        indices
            .iter()
            .zip(values)
            .filter(|&(_, a)| *a != 0.0)
            .map(|(&j, &a)| (j as usize, a))
    };

    for (sign, bound) in [(1.0, rows.lower()[row]), (-1.0, -rows.upper()[row])] {
        if !bound.is_finite() {
            continue;
        }

        // For aᵀx ≥ b, isolate each aⱼxⱼ using the largest possible
        // contribution of the other columns, even if xⱼ is unbounded.
        let mut sum = 0.0;
        let mut tail = 0.;
        let mut infinite = 0;

        for (j, a) in entries() {
            let a = sign * a;
            let end = if a > 0.0 { upper[j] } else { lower[j] };
            let term = a * end;

            if !term.is_finite() {
                infinite += 1;
            } else if end != 0.0 {
                if COMPENSATED {
                    // Keep the addition error separate. A later subtraction
                    // can expose a demand smaller than an ulp of this sum.
                    let (t, e) = two_sum(sum, product(a, end).1);
                    tail = add(tail, e).1;
                    sum = t;
                } else {
                    sum = (sum + term.next_up()).next_up();
                }
            }
        }
        let total = if COMPENSATED { add(sum, tail).1 } else { sum };

        if infinite == 0 && total < bound {
            return Some(sign);
        }
        if infinite > 1 || !total.is_finite() {
            continue;
        }

        for (col, coefficient) in entries() {
            let a = sign * coefficient;
            let end = if a > 0.0 { upper[col] } else { lower[col] };
            let term = a * end;
            let others = if infinite == 0 && end != 0.0 {
                if COMPENSATED {
                    // Remove the same upper product included in the sum.
                    // Neither side can change its own maximizing endpoint.
                    let (t, e) = two_sum(sum, -product(a, end).1);
                    add(t, add(tail, e).1).1
                } else {
                    (sum - term.next_down()).next_up()
                }
            } else if infinite == 0 || term.is_infinite() {
                total
            } else {
                continue;
            };

            // Round outward so replay of a certificate may safely use
            // this box. Zero endpoints and a zero slack are exact. A
            // step away from them is a subnormal bound, and the exact
            // dot products that check points and prices reject it.
            let slack = bound - others;
            let implied = if COMPENSATED {
                let div = quotient(add(bound, -others).0, a);

                if a > 0. { div.0 } else { div.1 }
            } else if slack == 0.0 {
                0.0
            } else if a > 0.0 {
                (slack.next_down() / a).next_down()
            } else {
                (slack.next_down() / a).next_up()
            };
            let current = if a > 0.0 {
                &mut lower[col]
            } else {
                &mut upper[col]
            };

            if implied.is_finite() && (implied - *current) * a > 0.0 {
                *current = implied;
                report(Tightening {
                    row,
                    col,
                    coefficient,
                    lower: a > 0.0,
                });
            }
        }
    }

    None
}

// Running the integer hull after each round lets a fixed choice
// change the interval of a quantity in the next round. No LP
// multiplier can certify that rounding, so keep this search local.
pub(super) fn integer_box<const COMPENSATED: bool>(
    p: &Problem,
    ids: &[usize],
    lower: &mut [f64],
    upper: &mut [f64],
    expired: impl Fn() -> bool,
) -> bool {
    // Allow one more pass per integer decision, up to 64.
    // Extend the usual eight passes only while rounding helps.
    let mut limit = ROUNDS;

    for pass in 0..(ROUNDS + ids.len()).min(8 * ROUNDS) {
        let mut changed = false;

        for i in 0..p.num_rows() {
            if i % 256 == 0 && expired() {
                return true;
            }
            // With wide domains, sweep in both directions so an input
            // order opposite to a production chain keeps making progress.
            let i = if !COMPENSATED || pass % 2 == 0 {
                i
            } else {
                p.num_rows() - i - 1
            };

            if tighten_row::<COMPENSATED>(p, i, lower, upper, |_| changed = true).is_some() {
                return false;
            }
        }

        let Some(rounded) = integer_hull(ids, lower, upper) else {
            return false;
        };

        if rounded {
            limit = pass + 1 + ROUNDS;
        }
        if (!changed && !rounded) || pass + 1 >= limit {
            break;
        }
    }

    lower.iter().zip(upper.iter()).all(|(&l, &h)| l <= h)
}

// The integer hull can be empty even when both LP endpoints are
// finite. Return whether any rounding can tighten a later row.
pub(super) fn integer_hull(ids: &[usize], lower: &mut [f64], upper: &mut [f64]) -> Option<bool> {
    let mut rounded = false;

    for &j in ids {
        let l = lower[j].ceil();
        let h = upper[j].floor();

        if l > h {
            return None;
        }
        rounded |= l != lower[j] || h != upper[j];
        lower[j] = l;
        upper[j] = h;
    }
    Some(rounded)
}

fn propagate_from(
    problem: &Problem,
    vars: &Bounds,
    mut center: Option<&mut Point>,
    expired: impl Fn() -> bool,
) -> Reduction {
    let rows = problem.row_bounds();
    let mut lower = vars.lower().to_vec();
    let mut upper = vars.upper().to_vec();

    const LIMIT: usize = 1_000_000;
    let mut isolated = vec![true; center.as_ref().map_or(0, |_| problem.num_vars())];
    let mut changes = Vec::new();

    for pass in 0..ROUNDS {
        let before = changes.len();

        for row in 0..problem.num_rows() {
            if row % 256 == 0 && expired() {
                return Reduction::Unchanged;
            }

            let sign = tighten_row::<false>(problem, row, &mut lower, &mut upper, |change| {
                // Keep one sentinel entry if the explanation exceeds the cap.
                if changes.len() <= LIMIT {
                    changes.push(change);
                }
            });

            if changes.len() > LIMIT {
                return Reduction::Unchanged;
            }
            if let Some(sign) = sign {
                return explain(problem, row, sign, &changes);
            }

            if pass == 0
                && let Some(point) = &mut center
            {
                let (indices, values) = problem.constraints().row(row);

                if indices.is_empty()
                    || (rows.lower()[row].is_infinite() && rows.upper()[row].is_infinite())
                {
                    point.y[row] = 0.;
                } else {
                    for (&j, &a) in indices.iter().zip(values) {
                        if a != 0. {
                            isolated[j as usize] = false;
                        }
                    }
                }
            }
        }

        if before == changes.len() {
            break;
        }
    }

    for (col, isolated) in isolated.into_iter().enumerate() {
        if isolated && let Some(center) = &mut center {
            let cost = problem.sense().sign() * problem.objective()[col];
            let best = if cost > 0.0 { lower[col] } else { upper[col] };

            if cost != 0.0 && best.is_finite() {
                center.x[col] = best;
            }
        }
    }

    if changes.is_empty() {
        return Reduction::Unchanged;
    }

    Bounds::new(lower, upper).map_or(Reduction::Unchanged, Reduction::Tightened)
}

// Average two upper rows with identical supports and equal coefficient
// magnitudes. Opposite signs cancel exactly. A single remaining open
// variable can now be bounded even when neither row permits it alone.
pub(super) fn paired_box(p: &Problem, expired: impl Fn() -> bool) -> Option<Bounds> {
    let a = p.constraints();
    let rhs = p.row_bounds().upper();
    let vars = p.var_bounds();
    let mut lower = vars.lower().to_vec();
    let mut upper = vars.upper().to_vec();
    let mut changed = false;

    for i in 0..p.num_rows() {
        if i.is_multiple_of(256) && expired() {
            return None;
        }
        let (cols, v) = a.row(i);

        if rhs[i] != 0. || cols.len() < 2 || cols.len() > 32 {
            continue;
        }
        // Limit the scan to a local block of at most 16 sign patterns.
        'pair: for (t, &limit) in rhs[..i].iter().enumerate().rev().take(15) {
            if limit != 0. {
                continue;
            }

            let (other, w) = a.row(t);

            if other != cols {
                continue;
            }

            let mut target = None;
            let mut slack = 0.;

            for ((&j, &c), &d) in cols.iter().zip(v).zip(w) {
                if c == -d {
                    continue;
                }
                if c != d {
                    continue 'pair;
                }

                let j = j as usize;
                let end = if c > 0. {
                    vars.lower()[j]
                } else {
                    vars.upper()[j]
                };

                if !end.is_finite() {
                    if target.replace((j, c)).is_some() {
                        continue 'pair;
                    }
                } else if end != 0. {
                    slack = (slack - (c * end).next_down()).next_up();
                }
            }
            if let Some((j, c)) = target {
                let bound = if slack == 0. {
                    0.
                } else if c > 0. {
                    (slack / c).next_up()
                } else {
                    (slack / c).next_down()
                };

                if bound.is_finite() && c > 0. && bound < upper[j] {
                    upper[j] = bound;
                    changed = true;
                } else if bound.is_finite() && c < 0. && bound > lower[j] {
                    lower[j] = bound;
                    changed = true;
                }
            }
        }
    }
    if !changed || expired() {
        return None;
    }

    let bounds = Bounds::new(lower, upper).ok()?;

    match propagate_from(p, &bounds, None, expired) {
        Reduction::Tightened(b) => Some(b),
        _ => Some(bounds),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    #[test]
    fn integer_propagation_can_reject_a_feasible_relaxation_in_either_order() {
        // x >= 1/2, z >= (2x - 1)/4, y >= z and x + y <= 1.
        // The LP has (1/2,0,0), but integer x and y both need to be one.
        for reverse in [false, true] {
            let row = |i: usize| if reverse { 3 - i } else { i };
            let mut l = [1., -1., 0., f64::NEG_INFINITY];
            let mut h = [f64::INFINITY, f64::INFINITY, f64::INFINITY, 1.];

            if reverse {
                l.reverse();
                h.reverse();
            }

            let p = Problem::minimize(
                vec![1., 1., 0.],
                Csr::from_triplets(
                    4,
                    3,
                    [
                        (row(0), 0, 2.),
                        (row(1), 0, -2.),
                        (row(1), 2, 4.),
                        (row(2), 1, 1.),
                        (row(2), 2, -1.),
                        (row(3), 0, 1.),
                        (row(3), 1, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(l.into(), h.into()).unwrap(),
                Bounds::new(vec![0.; 3], vec![4., 4., f64::INFINITY]).unwrap(),
            )
            .unwrap();

            for sharp in [true, false] {
                let mut lo = [0.; 3];
                let mut hi = [4., 4., f64::INFINITY];
                let possible = if sharp {
                    integer_box::<true>(&p, &[0, 1], &mut lo, &mut hi, || false)
                } else {
                    integer_box::<false>(&p, &[1, 0], &mut lo, &mut hi, || false)
                };
                assert!(!possible);
            }

            // The LP trace must still include the fractional point.
            let Reduction::Tightened(b) = propagate(&p, None, || false) else {
                panic!("missing LP bounds");
            };

            for (j, v) in [0.5, 0., 0.].into_iter().enumerate() {
                assert!(b.lower()[j] <= v && v <= b.upper()[j]);
            }
        }
    }

    #[test]
    fn removing_a_large_endpoint_recovers_the_small_signed_remainder() {
        let huge = (1_u64 << 59) as f64;

        for sign in [1., -1.] {
            for j in 0..2 {
                let k = 1 - j;
                let mut lo = [0.25; 2];
                let mut hi = lo;
                lo[j] = -huge;
                hi[j] = huge;
                let p = Problem::minimize(
                    vec![0.; 2],
                    Csr::from_triplets(1, 2, [(0, j, sign), (0, k, 1.)]).unwrap(),
                    Bounds::new(vec![0.5], vec![f64::INFINITY]).unwrap(),
                    Bounds::new(lo.into(), hi.into()).unwrap(),
                )
                .unwrap();
                assert!(integer_box::<true>(&p, &[], &mut lo, &mut hi, || false));
                let best = if sign > 0. { lo[j] } else { -hi[j] };
                assert_eq!(best, 0.25);
            }
        }
    }

    #[test]
    fn signed_rounds_preserve_every_enumerated_witness() {
        // All arithmetic in the oracle below is exact in binary64.
        for a in -3..=3 {
            for b in -3..=3 {
                for rhs in -5..=5 {
                    let a = f64::from(a);
                    let b = f64::from(b);
                    let rhs = f64::from(rhs);
                    let p = Problem::maximize(
                        vec![0., 1., 2.],
                        Csr::from_triplets(
                            2,
                            3,
                            [
                                (0, 0, a),
                                (0, 1, b),
                                (0, 2, 3.),
                                (1, 0, -b),
                                (1, 1, a),
                                (1, 2, -1.),
                            ],
                        )
                        .unwrap(),
                        Bounds::new(vec![rhs, -2.], vec![rhs + 2.25, 4.]).unwrap(),
                        Bounds::new(vec![-2.; 3], vec![2.; 3]).unwrap(),
                    )
                    .unwrap();

                    let mut lo = [-2.; 3];
                    let mut hi = [2.; 3];
                    let possible = integer_box::<true>(&p, &[0, 1], &mut lo, &mut hi, || false);

                    for i in -2..=2 {
                        for j in -2..=2 {
                            for k in -8..=8 {
                                let (x, y, z) = (f64::from(i), f64::from(j), f64::from(k) / 4.);

                                if (rhs..=rhs + 2.25).contains(&(a * x + b * y + 3. * z))
                                    && (-2.0..=4.0).contains(&(-b * x + a * y - z))
                                {
                                    assert!(possible);

                                    for (t, v) in [x, y, z].into_iter().enumerate() {
                                        assert!(lo[t] <= v && v <= hi[t]);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn only_a_center_uses_isolated_columns_and_inactive_rows() {
        let p = Problem::minimize(
            vec![1., -1., 1.],
            Csr::from_triplets(3, 3, [(0, 0, 1.), (1, 1, -1.)]).unwrap(),
            Bounds::new(vec![2., f64::NEG_INFINITY, 0.], vec![4., f64::INFINITY, 0.]).unwrap(),
            Bounds::new(vec![0., 0., -2.], vec![5.; 3]).unwrap(),
        )
        .unwrap();

        let mut center = Point {
            x: vec![3.; 3],
            y: vec![1.; 3],
        };

        for seed in [None, Some(&mut center)] {
            let Reduction::Tightened(b) = propagate(&p, seed, || false) else {
                panic!("missing LP bounds");
            };
            assert!(b.lower()[0] > 1. && b.lower()[0] <= 2.);
            assert!(b.upper()[0] >= 4. && b.upper()[0] < 5.);
        }
        assert_eq!(center.x, [3., 5., -2.]);
        assert_eq!(center.y, [1., 0., 0.]);
    }

    #[test]
    fn a_bound_on_an_empty_sublevel_cannot_exclude_the_optimum() {
        // Maximize x + 7 subject to -x ± (y + z) >= 2. At x = -2
        // the objective is 5. Restricting to x >= -1 would let prices
        // [1, 1] claim a false upper bound of 4 without the cutoff.
        let p = Problem::maximize(
            vec![1., 0., 0.],
            Csr::from_triplets(
                2,
                3,
                [
                    (0, 0, -1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 0, -1.),
                    (1, 1, -1.),
                    (1, 2, -1.),
                ],
            )
            .unwrap(),
            Bounds::at_least(vec![2.; 2]).unwrap(),
            Bounds::at_most(vec![0., f64::INFINITY, f64::INFINITY]).unwrap(),
        )
        .unwrap()
        .with_offset(7.)
        .unwrap();

        let bound =
            |prices: &[f64], cutoff| sublevel_bound(&p, p.var_bounds(), prices, cutoff, || false);

        assert_eq!(bound(&[1., 1.], -6.), Some(-6.));
        assert_eq!(bound(&[0.5, 0.5], -4.), Some(-5.));
        assert_eq!(bound(&[1., 0.], -4.), None);
    }

    #[test]
    fn paired_box_replays_a_separation_only_on_the_original_sign_pattern() {
        // 3|x| + |y| <= t and 3|z| + |w| <= t, with t <= 1.
        // Each separate inequality has two open variables. Combining
        // signs proves x + z <= 2/3 with outward rounding.
        let make = |rhs: f64, last| {
            let mut entries = Vec::new();

            for i in 0..8 {
                let j = 2 * (i / 4);
                entries.extend([
                    (i, j, if i % 4 < 2 { 3. } else { -3. }),
                    (
                        i,
                        j + 1,
                        if i == 1 {
                            last
                        } else if i % 2 == 0 {
                            1.
                        } else {
                            -1.
                        },
                    ),
                    (i, 4, -1.),
                ]);
            }
            entries.extend([(8, 0, -1.), (8, 2, -1.)]);
            let mut upper = vec![0.; 9];
            upper[8] = -rhs;

            Problem::minimize(
                vec![0.; 5],
                Csr::from_triplets(9, 5, entries).unwrap(),
                Bounds::at_most(upper).unwrap(),
                Bounds::new(
                    vec![f64::NEG_INFINITY; 5],
                    vec![
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::INFINITY,
                        1.,
                    ],
                )
                .unwrap(),
            )
            .unwrap()
        };
        let p = make(1., -1.);
        assert!(paired_box(&p, || true).is_none());
        let bounds = paired_box(&p, || false).unwrap();
        assert!(bounds.upper()[0] >= 1. / 3. && bounds.upper()[0] < 0.34);
        assert!(bounds.lower()[0] <= -1. / 3. && bounds.lower()[0] > -0.34);
        let mut y = vec![0.; 9];
        y[8] = -1.;
        let proof = Certificate::Infeasible { y };
        assert!(proof.verify(&p));
        assert!(!proof.verify(&make(2. / 3., -1.)));
        // Duplicating the positive y sign permits x=2/3, y=-1.
        assert!(!proof.verify(&make(1., 1.)));
    }
}
