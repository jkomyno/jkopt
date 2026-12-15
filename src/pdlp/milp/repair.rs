//! Sparse local search for a first integer point when no basis is available.
//! Only checked points leave the search. Scores never enter the proof.

use super::{Incumbent, Problem, candidate, certificate::row_residual};

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    lo: &[f64],
    hi: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();
    let a = p.constraints();

    if ids.len() != n
        || !(2..=512).contains(&n)
        || a.nnz() > 50_000
        || p.num_rows() > 4096
        || stop()
    {
        return None;
    }
    let mut x = Vec::with_capacity(n);

    for (&l, &h) in lo.iter().zip(hi) {
        if l.ceil() > h.floor() {
            return None;
        }
        x.push(0f64.clamp(l.ceil(), h.floor()));
    }

    let cols = a.transpose();
    let b = p.row_bounds();
    let violation = |i: usize, v: f64| (v - b.upper()[i]).max(b.lower()[i] - v).max(0.);

    let mut activity = vec![0.; p.num_rows()];
    let mut penalty: Vec<_> = (0..p.num_rows())
        .map(|i| 1. / a.row(i).1.iter().fold(1f64, |m, v| m.max(v.abs())))
        .collect();

    let mut tabu = vec![0; n];
    let mut best = None;
    let steps = 2048.min(4_000_000 / (a.nnz() + n + p.num_rows()));

    for step in 0..steps {
        if stop() {
            break;
        }

        a.mul_vec(&x, &mut activity);

        let mut feasible = true;

        for (i, &v) in activity.iter().enumerate() {
            if violation(i, v) > 0. {
                penalty[i] *= 1.05;
                feasible = false;
            }
        }
        if feasible {
            let Some(point) = candidate(p, x.clone(), ids, 0.) else {
                break;
            };
            best = Some(point);
        }

        let mut chosen = None;
        let mut score = (f64::INFINITY, f64::INFINITY);

        for (j, &v) in x.iter().enumerate() {
            let (rows, weights) = cols.row(j);

            for d in [-1., 1.] {
                if v + d < lo[j] || v + d > hi[j] || (v + d).abs() > (1u64 << 53) as f64 {
                    continue;
                }
                let cost = p.sense().sign() * p.objective()[j] * d;

                if feasible && cost >= 0. {
                    continue;
                }

                let mut change = 0.;

                for (&i, &w) in rows.iter().zip(weights) {
                    let i = i as usize;
                    let r = activity[i];
                    change += penalty[i] * (violation(i, r + d * w) - violation(i, r));
                }
                if feasible && change > 0. {
                    continue;
                }
                if !feasible && tabu[j] > step && change >= 0. {
                    continue;
                }

                if (change, cost) < score {
                    score = (change, cost);
                    chosen = Some((j, d));
                }
            }
        }
        let Some((j, d)) = chosen else {
            break;
        };
        x[j] += d;
        tabu[j] = step + 5;
    }
    best
}

// A scaled LP can return the nearest float to a tight continuous
// endpoint on the wrong side. Move toward feasibility in original
// units. Only a full candidate check can accept the adjusted point.
pub(super) fn continuous(
    p: &Problem,
    ids: &[usize],
    mut x: Vec<f64>,
    tolerance: f64,
) -> Option<Incumbent> {
    let mut integer = vec![false; p.num_vars()];

    for &j in ids {
        integer[j] = true;
        x[j] = x[j].round();
    }

    let vars = p.var_bounds();
    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        let residual = row_residual(p, rows, i, &x);

        if residual == 0. {
            continue;
        }

        let (cols, values) = p.constraints().row(i);
        let (&j, &a) = cols
            .iter()
            .zip(values)
            .filter(|&(&j, &a)| {
                let j = j as usize;
                !integer[j]
                    && a != 0.
                    && if (a > 0.) == (residual > 0.) {
                        x[j] > vars.lower()[j]
                    } else {
                        x[j] < vars.upper()[j]
                    }
            })
            .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))?;

        let j = j as usize;
        let delta = -residual / a;

        if !delta.is_finite() || delta.abs() > tolerance * x[j].abs().max(1.) {
            return None;
        }
        x[j] += delta;

        if row_residual(p, rows, i, &x) * residual.signum() > 0. {
            x[j] = if delta.is_sign_positive() {
                x[j].next_up()
            } else {
                x[j].next_down()
            };
        }
        x[j] = x[j].clamp(vars.lower()[j], vars.upper()[j]);
    }

    candidate(p, x, ids, tolerance)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    #[test]
    fn positive_cost_cutoff_bounds_a_cover_with_mixed_signs() {
        // 2x - y >= 3.5, 2y - x >= 3.5 has no finite upper bounds.
        let p = Problem::minimize(
            vec![1., 2.],
            Csr::from_triplets(2, 2, [(0, 0, 2.), (0, 1, -1.), (1, 0, -1.), (1, 1, 2.)]).unwrap(),
            Bounds::at_least(vec![3.5; 2]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_offset(-100.)
        .unwrap();

        let ids = [0, 1];
        let b = p.var_bounds();
        assert!(trial(&p, &ids, b.lower(), b.upper(), || true).is_none());
        let r = solve_milp(&p, &ids, Settings::default(), 100).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().objective, -88.);
    }

    #[test]
    fn aggregate_prices_bound_a_nonnegative_region_with_no_individual_caps() {
        // 2x-y <= 3, 2y-x <= 3 imply x+y <= 6.
        let p = Problem::maximize(
            vec![1.; 2],
            Csr::from_triplets(2, 2, [(0, 0, 2.), (0, 1, -1.), (1, 0, -1.), (1, 1, 2.)]).unwrap(),
            Bounds::at_most(vec![3.; 2]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let r = solve_milp(&p, &[0, 1], Settings::default(), 100).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().objective, 6.);
    }
}
