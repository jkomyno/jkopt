//! Try an all-active solution on sparse signed systems. Integral row
//! data motivate rounding but imply neither integrality nor tightness.
//! The caller checks the candidate against the original LP.

use super::{Instant, Point, Problem, Settings};
use crate::Csr;

pub(super) fn candidate(p: &Problem) -> bool {
    let (m, n) = (p.num_rows(), p.num_vars());
    m >= 128
        && n >= m
        && n <= 2 * m
        && (4..=16).contains(&(p.constraints().nnz() / n))
        && super::one_sided(p)
        && p.var_bounds().lower().iter().all(|&l| l == 0.)
        && p.row_bounds().upper().iter().any(|&v| v < 0.)
}

// Give the compiler a fixed trip count for short, regular columns.
#[inline(always)]
fn dot(t: &Csr<f64>, j: usize, x: &[f64]) -> f64 {
    let (ix, vs) = t.row(j);

    if let (Ok(indices), Ok(values)) = (<&[u32; 8]>::try_from(ix), <&[f64; 8]>::try_from(vs)) {
        let mut pairs = [0.; 4];

        for k in 0..4 {
            pairs[k] =
                values[k] * x[indices[k] as usize] + values[k + 4] * x[indices[k + 4] as usize];
        }
        (pairs[0] + pairs[2]) + (pairs[1] + pairs[3])
    } else {
        t.row_dot(j, x)
    }
}

#[inline(always)]
fn update(t: &Csr<f64>, j: usize, values: &mut [f64], delta: f64) {
    let (ix, vs) = t.row(j);

    if let (Ok(indices), Ok(v)) = (<&[u32; 8]>::try_from(ix), <&[f64; 8]>::try_from(vs)) {
        for k in 0..8 {
            values[indices[k] as usize] -= delta * v[k];
        }
    } else {
        for (&i, &v) in ix.iter().zip(vs) {
            values[i as usize] -= delta * v;
        }
    }
}

pub(super) fn solve(p: &Problem, opts: &Settings, start: Instant, used: &mut u64) -> Option<Point> {
    if opts.expired(start) || *used >= opts.iteration_limit {
        return None;
    }

    let a = p.constraints();
    let rhs = p.row_bounds().upper();
    let (m, n) = (a.nrows(), a.ncols());
    let mut scale = Vec::with_capacity(m);
    let mut residual = Vec::with_capacity(m);

    for (i, &b) in rhs.iter().enumerate() {
        let v = a.row(i).1;
        let s = v.first()?.abs();

        if !s.is_normal() || !v.iter().all(|x| x.abs() == s) || (b / s).fract() != 0. {
            return None;
        }
        scale.push(s);
        residual.push(b / s);
    }

    // Normalize costs to keep the penalty independent of objective units.
    let mean = p.objective().iter().map(|c| c.abs()).sum::<f64>() / n as f64;
    let weight = 16. / mean;

    if !weight.is_normal() {
        return None;
    }

    let c: Vec<_> = p
        .objective()
        .iter()
        .map(|v| p.sense().sign() * v * weight)
        .collect();

    if !c.iter().all(|v| v.is_finite()) {
        return None;
    }

    let mut t = a.transpose();
    let inv: Vec<_> = (0..n).map(|j| 1. / t.row(j).0.len() as f64).collect();

    if inv.iter().any(|v| !v.is_finite()) {
        return None;
    }

    t.scale(
        &vec![1.; n],
        &scale.iter().map(|s| 1. / s).collect::<Vec<_>>(),
    );
    let mut charge = || {
        if *used >= opts.iteration_limit || opts.expired(start) {
            return None;
        }

        *used += 1;
        Some(())
    };

    // Coordinate minimization of c'x + ||b - Ax + y||²/2 with x >= 0.
    // The squared column norm equals its degree after row normalization.
    let mut x = vec![0_f64; n];
    let mut rounded = x.clone();

    let mut y = vec![0.; m];

    let mut working = Vec::with_capacity(n);

    for step in 1..=64 {
        charge()?;

        for (r, price) in residual.iter_mut().zip(&y) {
            *r += price;
        }

        // Refresh every fourth sweep so a previously inactive variable
        // can re-enter. Reuse this buffer for the dual projection below.
        if step % 4 == 1 {
            working.clear();
            working.extend(0..n);
        }

        for &j in &working {
            let val = &mut x[j];
            let next = (*val + (dot(&t, j, &residual) - c[j]) * inv[j]).max(0.);
            let diff = next - *val;

            if diff != 0. {
                *val = next;
                update(&t, j, &mut residual, diff);
            }
        }

        // End with full sweeps if delayed re-entry slows convergence.
        if (5..=32).contains(&step) && step % 4 == 1 {
            working.retain(|&j| x[j] > 0.);
        }

        // Remove the old shift before adding the feasibility residual.
        for (r, price) in residual.iter_mut().zip(&mut y) {
            *r -= *price;
            *price += *r;
        }

        if step % 4 == 0 {
            for (r, &v) in rounded.iter_mut().zip(&x) {
                *r = v.round().max(0.);
            }

            if rhs
                .iter()
                .enumerate()
                .all(|(i, &b)| a.row_dot(i, &rounded) == b)
            {
                break;
            }

            if step == 64 {
                return None;
            }
        }
    }

    // Positive variables need exact prices. Revisit all other half-spaces
    // periodically, keeping nearly tight ones in intervening sweeps.
    let mut old = y.clone();
    let mut refresh = true;

    // Allow extra projections only while close to a dual certificate.
    for step in 0..384 {
        charge()?;

        let momentum = if step < 72 { 0.5 } else { 0.62 };

        for (v, w) in y.iter_mut().zip(&mut old) {
            let r = *v;
            *v = (r + momentum * (r - *w)).min(0.);
            *w = r;
        }

        if refresh || step % 12 == 0 {
            working.clear();

            let mut worst = 0_f64;

            for (j, &cost) in c.iter().enumerate() {
                let miss = dot(&t, j, &y) - cost;

                if rounded[j] != 0. || miss >= -0.01 {
                    working.push(j);
                    worst = worst.max(if rounded[j] != 0. { miss.abs() } else { miss });
                }
            }

            if step >= 192 && worst > 1e-3 {
                return None;
            }

            if worst <= 1e-8 {
                for (price, s) in y.iter_mut().zip(scale) {
                    *price = (*price / weight) / s;
                }
                return Some(Point { x: rounded, y });
            }
        }

        let mut error = 0_f64;

        for &j in &working {
            let mut miss = dot(&t, j, &y) - c[j];

            if rounded[j] == 0. {
                miss += 1e-5;

                if miss <= 0. {
                    continue;
                }
            }
            error = error.max(miss.abs());
            update(&t, j, &mut y, 1.25 * miss * inv[j]);
        }
        refresh = error < 1e-8;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    fn blocks(demand: f64) -> Problem {
        // Orthogonal signed columns. The first column alone satisfies
        // all four rows at the requested demand, with strict slack on other dual bounds.
        let n = 128;
        let scales = [0.125, 1., 16., 256.];
        let entries = (0..n).flat_map(|i| {
            (0..4).map(move |j| {
                let sign = if (((i % 4) & j) as u32).count_ones().is_multiple_of(2) {
                    -1.
                } else {
                    1.
                };
                (i, i / 4 * 4 + j, sign * scales[i % 4])
            })
        });
        Problem::maximize(
            (0..n).map(|j| if j % 4 == 0 { -4. } else { -1. }).collect(),
            Csr::from_triplets(n, n, entries).unwrap(),
            Bounds::at_most((0..n).map(|i| -demand * scales[i % 4]).collect()).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap()
    }

    #[test]
    fn short_column_gathers_and_updates_the_same_signed_rows() {
        let t = Csr::from_triplets(
            1,
            16,
            (0..8).map(|i| (0, 2 * i, if i % 2 == 0 { 1. } else { -1. })),
        )
        .unwrap();

        let mut x: Vec<_> = (0..16).map(f64::from).collect();
        let old = t.row_dot(0, &x);
        assert_eq!(dot(&t, 0, &x), old);
        update(&t, 0, &mut x, 0.5);
        assert_eq!(dot(&t, 0, &x), old - 4.);
    }

    #[test]
    fn refresh_reactivates_a_coordinate_after_an_empty_working_set() {
        // Unit demand adds one to the shifted residual per sweep. The
        // first coordinate needs more than 9 units to overcome its cost,
        // so the working sets after sweeps 5 and 9 are both empty.
        let p = blocks(1.);
        let mut used = 0;
        let point = solve(&p, &Settings::default(), Instant::now(), &mut used).unwrap();
        assert!(used >= 16);
        assert_eq!(point.x, [1., 0., 0., 0.].repeat(32));
    }

    #[test]
    fn restores_scaled_prices_for_maximization() {
        let p = blocks(2.);
        assert!(candidate(&p));
        let mut used = 0;
        let point = solve(&p, &Settings::default(), Instant::now(), &mut used).unwrap();
        assert_eq!(point.x, [2., 0., 0., 0.].repeat(32));
        assert!(
            super::super::kkt::evaluate(&p, &point.x, &point.y, &mut Default::default()).worst()
                < 1e-8
        );
    }

    #[test]
    fn nonintegral_rows_skip_rounding_and_keep_the_fractional_optimum() {
        let p = blocks(1.5);
        let mut used = 0;
        assert!(solve(&p, &Settings::default(), Instant::now(), &mut used).is_none());
        assert_eq!(used, 0);
        let mut solver = super::super::Solver::new_auto(&p, Settings::default()).unwrap();
        let solution = solver.solve();
        assert_eq!(solution.status, super::super::Status::Optimal);
        assert!((solution.objective + 192.).abs() < 1e-6);
    }

    #[test]
    fn failed_trial_charges_only_the_remaining_sweeps() {
        let opts = Settings {
            iteration_limit: 10,
            ..Settings::default()
        };

        let mut used = 8;
        assert!(solve(&blocks(2.), &opts, Instant::now(), &mut used).is_none());
        assert_eq!(used, 10);
    }
}
