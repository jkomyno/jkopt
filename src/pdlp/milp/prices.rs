//! Row prices for finished and interrupted relaxations.
//! Only the independent box minimum is used for pruning.

use super::{Bounds, Problem, certificate};

// Normalize to minimization. A wrong-sign price on a one-sided row
// would give an infinite endpoint in the independent box minimum.
pub(super) fn project(p: &Problem, prices: &mut [f64]) {
    let rows = p.row_bounds();

    for (i, y) in prices.iter_mut().enumerate() {
        *y *= p.sense().sign();

        if (*y > 0. && !rows.lower()[i].is_finite()) || (*y < 0. && !rows.upper()[i].is_finite()) {
            *y = 0.;
        }
    }
}

pub(super) fn trial(p: &Problem, vars: &Bounds, stop: impl Fn() -> bool) -> Option<f64> {
    let a = p.constraints();

    if p.num_vars() < 128
        || p.num_vars() > 150_000
        || p.num_rows() > 150_000
        || a.nnz() > 750_000
        || stop()
    {
        return None;
    }
    let mut prices = vec![0.; p.num_rows()];
    let bound = certificate::lower_bound(p, vars, &prices);
    let mut reduced: Vec<_> = p.objective().iter().map(|c| p.sense().sign() * c).collect();
    let mut breaks = Vec::new();
    let rows = p.row_bounds();
    let mut changed = false;

    for (i, y) in prices.iter_mut().enumerate() {
        if i % 128 == 0 && stop() {
            break;
        }
        let (js, vs) = a.row(i);

        if js.is_empty() || js.len() > 4096 {
            continue;
        }

        for (sign, rhs) in [(1., rows.lower()[i]), (-1., -rows.upper()[i])] {
            if !rhs.is_finite() {
                continue;
            }
            // Orient the row as v*x >= rhs. As its price grows, each
            // variable switches endpoints at reduced[j]/v. At a tie use
            // the endpoint maximizing activity (right derivative).
            let mut deficit = rhs;

            breaks.clear();

            for (&j, &coef) in js.iter().zip(vs) {
                let j = j as usize;
                let (lo, hi) = (vars.lower()[j], vars.upper()[j]);
                let v = sign * coef;
                let price = reduced[j] / v;

                if price > 0. && lo < hi {
                    breaks.push((price, v.abs() * (hi - lo)));
                }
                let x = if (price > 0.) == (v > 0.) { lo } else { hi };
                deficit -= v * x;
            }
            if deficit <= 0. || !deficit.is_finite() {
                continue;
            }

            breaks.sort_unstable_by(|x, y| x.0.total_cmp(&y.0));

            for &(price, gain) in &breaks {
                deficit -= gain;

                if deficit <= 0. && price.is_finite() {
                    *y = sign * price;

                    for (&j, &coef) in js.iter().zip(vs) {
                        reduced[j as usize] -= *y * coef;
                    }

                    changed = true;
                    break;
                }
            }

            break;
        }
    }

    if !changed || stop() {
        return bound;
    }

    let improved = certificate::lower_bound(p, vars, &prices);

    match (bound, improved) {
        (Some(b), Some(c)) => Some(b.max(c)),
        _ => bound.or(improved),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    #[test]
    fn priced_rows_bound_both_objective_senses_with_signed_boxes() {
        let mut state = 11_u64;
        let mut draw = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 32) % 11) as f64 - 5.
        };

        let mut raised = 0;

        for k in 0..128 {
            let build = if k % 2 == 0 {
                Problem::minimize
            } else {
                Problem::maximize
            };

            let a = Csr::from_triplets(5, 128, (0..30).map(|i| (i / 6, i % 6, draw()))).unwrap();
            let mut costs = vec![0.; 128];

            for c in &mut costs[..6] {
                *c = draw();
            }

            let p = build(
                costs,
                a,
                Bounds::new(vec![-4.; 5], vec![5.; 5]).unwrap(),
                Bounds::new(vec![-1.; 128], vec![1.; 128]).unwrap(),
            )
            .unwrap()
            .with_offset(-2.)
            .unwrap();
            let vars = p.var_bounds();
            let lower = trial(&p, vars, || false).unwrap();
            let cheap = certificate::lower_bound(&p, vars, &[0.; 5]).unwrap();
            assert!(lower >= cheap);
            raised += usize::from(lower > cheap + 1e-8);
            let mut x = vec![0.; 128];

            for mut mask in 0..729 {
                for v in &mut x[..6] {
                    *v = (mask % 3) as f64 - 1.;
                    mask /= 3;
                }

                if (0..5).all(|i| (-4. ..=5.).contains(&p.constraints().row_dot(i, &x))) {
                    assert!(lower <= p.sense().sign() * p.objective_value(&x) + 1e-9);
                }
            }
        }
        assert!(raised > 64);
    }
}
