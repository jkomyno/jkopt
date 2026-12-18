//! Try an all-active box corner, then seek supporting row prices.
//! Both reductions supply minimization models with nonnegative variables.

use super::{Instant, Point, Problem, Settings};

pub(super) fn trial(
    p: &Problem,
    opts: &Settings,
    start: Instant,
    iterations: &mut u64,
) -> Option<Point> {
    let a = p.constraints();
    let rhs = p.row_bounds().upper();

    if !rhs.iter().all(|v| v.is_finite()) || !p.var_bounds().lower().iter().all(|&l| l == 0.) {
        return None;
    }

    // Leave at least three quarters of the remaining trial for simplex.
    let limit = *iterations + opts.iteration_limit.saturating_sub(*iterations) / 4;

    if *iterations >= limit || opts.expired(start) {
        return None;
    }

    let mut charge = || {
        if *iterations >= limit || opts.expired(start) {
            return None;
        }

        *iterations += 1;
        Some(())
    };

    let mut x = vec![0.; p.num_vars()];

    if rhs.iter().any(|&v| v != 0.) {
        if !p.var_bounds().upper().iter().all(|&v| v == 1.) {
            return None;
        }
        // Project from the midpoint onto the active rows. Rounding is
        // speculative. Require every row to be tight before seeking prices.
        let mut z = vec![0.5; p.num_vars()];
        let mut previous = z.clone();

        for sweep in 1..=48 {
            charge()?;

            for (v, old) in z.iter_mut().zip(&mut previous) {
                let last = *v;
                *v = f64::clamp(last + 0.9 * (last - *old), 0., 1.);
                *old = last;
            }

            for (i, &b) in rhs.iter().enumerate() {
                let miss = b - a.row_dot(i, &z);

                if miss == 0. {
                    continue;
                }

                let (ix, values) = a.row(i);
                let step = 1.5 * miss / values.iter().map(|v| v * v).sum::<f64>();

                if !step.is_finite() {
                    return None;
                }

                for (&j, &v) in ix.iter().zip(values) {
                    let j = j as usize;
                    z[j] = (z[j] + step * v).clamp(0., 1.);
                }
            }

            if sweep % 4 == 0 {
                for (u, &v) in x.iter_mut().zip(&z) {
                    *u = f64::from(v > 0.5);
                }

                if rhs.iter().enumerate().all(|(i, &b)| a.row_dot(i, &x) == b) {
                    break;
                }

                if sweep == 48 {
                    return None;
                }
            }
        }
    }

    let mut y = vec![0.; p.num_rows()];
    let t = a.transpose();
    let inv: Vec<_> = (0..p.num_rows())
        .map(|i| {
            let max = a.row(i).1.iter().map(|x| x.abs()).fold(0., f64::max);

            if max == 0. { 0. } else { 1. / (max * max) }
        })
        .collect();

    let norms: Vec<_> = (0..p.num_vars())
        .map(|j| {
            let (ix, values) = t.row(j);
            ix.iter()
                .zip(values)
                .map(|(&i, v)| v * v * inv[i as usize])
                .sum::<f64>()
        })
        .collect();

    // Project onto A_j^T y <= c_j at the lower bound and >= c_j
    // at the upper. A diagonal metric cancels row rescaling.
    for _ in 0..64 {
        charge()?;

        let mut ok = true;

        for (j, &c) in p.objective().iter().enumerate() {
            let miss = t.row_dot(j, &y) - c;

            if !miss.is_finite() {
                return None;
            }
            if (x[j] == 0. && miss > 0.) || (x[j] != 0. && miss < 0.) {
                ok = false;
                // Clipping a price at zero can leave the other corrections
                // too small to change a floating-point value. Aim a few
                // ulps inside the half-space on tiny misses. The next
                // sweep still checks the original inequality.
                let step = miss.abs().max(8. * f64::EPSILON * c.abs());
                let delta = 1.6 * step.copysign(miss) / norms[j];

                if !delta.is_finite() {
                    return None;
                }

                let (ix, values) = t.row(j);

                for (&i, v) in ix.iter().zip(values) {
                    let i = i as usize;
                    let next = y[i] - delta * v * inv[i];

                    if !next.is_finite() {
                        return None;
                    }
                    y[i] = next.min(0.);
                }
            }
        }
        if ok {
            return Some(Point { x, y });
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn certifies_both_sides_of_the_box_under_row_scaling() {
        for scale in [0.125, 1., 256.] {
            // The first row forces x=0, so its price must absorb the
            // negative cost. The second row is tight at the upper bound.
            let lp = Problem::minimize(
                vec![-2., -3.],
                Csr::from_triplets(2, 2, [(0, 0, scale), (1, 1, 1. / scale)]).unwrap(),
                Bounds::at_most(vec![0., 1. / scale]).unwrap(),
                Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
            )
            .unwrap();

            let mut used = 0;
            let point = trial(&lp, &Settings::default(), Instant::now(), &mut used).unwrap();
            assert_eq!(point.x, [0., 1.]);
            assert!(point.y[0] * scale <= -2.);
            assert_eq!(
                super::super::kkt::evaluate(&lp, &point.x, &point.y, &mut Default::default())
                    .worst(),
                0.
            );
        }
    }

    #[test]
    fn clipped_price_can_clear_a_one_ulp_miss() {
        // The second price stays at zero. The first must reach -1/2
        // to support the second column, while the first limits it to
        // at least -4/3.
        let lp = Problem::minimize(
            vec![4., -1.],
            Csr::from_triplets(2, 2, [(0, 0, -3.), (0, 1, 2.), (1, 0, -1.), (1, 1, -1.)]).unwrap(),
            Bounds::at_most(vec![0.; 2]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let point = trial(&lp, &Settings::default(), Instant::now(), &mut 0).unwrap();
        assert_eq!(point.x, [0., 0.]);
        assert_eq!(point.y[1], 0.);
        assert!(-3. * point.y[0] <= 4.);
        assert!(2. * point.y[0] <= -1.);
    }

    #[test]
    fn unsupported_origin_stops_with_budget_for_simplex() {
        // -x <= 0 cannot support a negative objective coefficient at zero.
        let lp = Problem::minimize(
            vec![-1.],
            Csr::from_triplets(1, 1, [(0, 0, -1.)]).unwrap(),
            Bounds::at_most(vec![0.]).unwrap(),
            Bounds::new(vec![0.], vec![1.]).unwrap(),
        )
        .unwrap();

        let mut used = 4;
        let settings = Settings {
            iteration_limit: 20,
            ..Settings::default()
        };

        let start = Instant::now();
        assert!(trial(&lp, &settings, start, &mut used).is_none());
        assert_eq!(used, 8);
        let mut basis = super::super::simplex::Simplex::new(&lp).unwrap();
        let result = basis.solve_after(&lp, &settings, start, used);
        assert_eq!(result.status, crate::Status::Optimal);
        assert_eq!(result.x, [1.]);
        assert!(result.iterations >= used && result.iterations <= settings.iteration_limit);
    }
}
