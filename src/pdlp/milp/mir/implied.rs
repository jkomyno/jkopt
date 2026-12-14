//! Interpolate bounds at the two endpoints of a binary switch. For
//! example, sum(y) <= M z with y >= 0 implies y_j <= min(M,u_j) z.

use super::super::rounding::{product, quotient, sum};
use super::{Cut, Problem};

pub(super) fn candidates(
    p: &Problem,
    integer: &[bool],
    x: &[f64],
    rows: usize,
    stop: &dyn Fn() -> bool,
) -> Vec<Cut> {
    let mut cuts = Vec::new();
    let vars = p.var_bounds();
    let mut work = 4 * p.constraints().nnz();
    let mut switches = Vec::new();

    for i in 0..rows {
        if i % 32 == 0 && stop() {
            break;
        }
        let (cols, a) = p.constraints().row(i);

        if !(2..=256).contains(&cols.len()) {
            continue;
        }

        switches.clear();

        for (&j, &v) in cols.iter().zip(a) {
            let k = j as usize;

            if v != 0.
                && integer[k]
                && vars.lower()[k] == 0.
                && vars.upper()[k] == 1.
                && x[k] > 1e-6
                && x[k] < 1. - 1e-6
            {
                switches.push((j, v));
            }
        }
        if switches.is_empty() {
            continue;
        }

        for (sign, mut slack) in [
            (1., p.row_bounds().upper()[i]),
            (-1., -p.row_bounds().lower()[i]),
        ] {
            if !slack.is_finite() {
                continue;
            }

            // Upper enclosure of how far the row can move from its
            // minimizing corner. Changing the switch consumes |v|.
            for (&j, &v) in cols.iter().zip(a) {
                let j = j as usize;
                let end = if sign * v > 0. {
                    vars.lower()[j]
                } else {
                    vars.upper()[j]
                };
                slack = sum(slack, -product(sign * v, end).0).1;
            }
            if !slack.is_finite() || slack < 0. {
                continue;
            }

            for &(z, trigger) in &switches {
                if work < cols.len() || stop() {
                    return cuts;
                }
                work -= cols.len();
                let remaining = sum(slack, -trigger.abs()).1;

                if remaining < 0. || !remaining.is_finite() {
                    continue;
                }

                for (&j, &v) in cols.iter().zip(a) {
                    if j == z || v == 0. {
                        continue;
                    }
                    let k = j as usize;
                    let (l, u, s) = if sign * v > 0. {
                        (vars.lower()[k], vars.upper()[k], 1.)
                    } else {
                        (-vars.upper()[k], -vars.lower()[k], -1.)
                    };

                    let limit = |budget| {
                        let steps = quotient(budget, v.abs()).1;
                        let upper = sum(l, steps).1.min(u);

                        if integer[k] { upper.floor() } else { upper }
                    };
                    let tight = limit(remaining);

                    if s * x[k] <= tight + 1e-6 {
                        continue;
                    }

                    let loose = limit(slack);
                    let (zero, one) = if sign * trigger > 0. {
                        (loose, tight)
                    } else {
                        (tight, loose)
                    };

                    // Round the coefficient down because z is nonnegative.
                    let slope = sum(zero, -one).0;

                    if !zero.is_finite()
                        || !(1e-8..=1e8).contains(&slope.abs())
                        || s * x[k] + slope * x[z as usize] <= zero + 1e-6 * slope.abs().max(1.)
                    {
                        continue;
                    }

                    let terms = if j < z {
                        (vec![j, z], vec![s, slope])
                    } else {
                        (vec![z, j], vec![slope, s])
                    };
                    cuts.push((terms, zero));

                    if cuts.len() == super::ROUND {
                        return cuts;
                    }
                }
            }
        }
    }

    cuts
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Settings, Solver, Status};

    #[test]
    fn disaggregation_at_a_binary_switch_improves_the_lp() {
        // x+y <= 100z with independent unit bounds permits x=1
        // for z=0.01. Integer feasibility requires x<=z.
        let p = Problem::maximize(
            vec![1., -0.1, -0.5],
            Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.), (0, 2, -100.)]).unwrap(),
            Bounds::at_most(vec![0.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let lp = solver.solve();
        assert!((lp.objective - 0.995).abs() < 1e-10);
        let cuts = candidates(&p, &[false, false, true], &lp.x, 1, &|| false);
        assert_eq!(cuts, vec![((vec![0, 2], vec![1., -1.]), 0.)]);
        let mut next = super::super::super::partition::append_many(&solver, cuts).unwrap();
        let result = next.solve();
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.objective, 0.5);
    }

    #[test]
    fn signed_sides_and_rounded_integer_bounds_preserve_all_slices() {
        let mut count = 0;

        for z_sign in [-1., 1.] {
            for x_sign in [-1., 1.] {
                for orientation in [-1., 1.] {
                    for scale in [0.125, 1., 1024.] {
                        // The switch consumes either 0 or 9 units.
                        // With 10.5 available, the other integer can
                        // move at most 3 or 0 steps from its endpoint.
                        let s = orientation * scale;
                        let rhs = s * (10.5 + if z_sign < 0. { -9. } else { 0. } - 6.);
                        let p = Problem::minimize(
                            vec![0.; 3],
                            Csr::from_triplets(
                                1,
                                3,
                                [(0, 0, 9. * z_sign * s), (0, 1, 3. * x_sign * s), (0, 2, s)],
                            )
                            .unwrap(),
                            if orientation > 0. {
                                Bounds::at_most(vec![rhs])
                            } else {
                                Bounds::at_least(vec![rhs])
                            }
                            .unwrap(),
                            Bounds::new(vec![0., -2., 0.], vec![1., 2., 3.]).unwrap(),
                        )
                        .unwrap();

                        let cuts =
                            candidates(&p, &[true, true, false], &[0.5, 0., 0.], 1, &|| false);
                        count += cuts.len();

                        for ((cols, values), b) in cuts {
                            for z in [0., 1.] {
                                for x in -2..=2 {
                                    for y in [0., 0.5, 1., 1.5, 2., 2.5, 3.] {
                                        let point = [z, f64::from(x), y];

                                        if orientation * p.constraints().row_dot(0, &point)
                                            <= orientation * rhs
                                        {
                                            let lhs: f64 = cols
                                                .iter()
                                                .zip(&values)
                                                .map(|(&j, &v)| v * point[j as usize])
                                                .sum();
                                            assert!(lhs <= b);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(count, 24);
    }
}
