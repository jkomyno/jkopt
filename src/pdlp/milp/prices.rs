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

// If every priced variable is integer, c'x is a multiple of the gcd.
// Recompute the dual minimum without the offset, rounding outwards after
// each fused operation. A one-ulp overestimate must never cross a multiple.
fn objective_cut(p: &Problem, vars: &Bounds, y: &[f64], step: i64) -> Option<f64> {
    let sign = p.sense().sign();
    let mut reduced: Vec<_> = p.objective().iter().map(|&c| [sign * c; 2]).collect();
    let mut lower = 0.;

    for (i, &price) in y.iter().enumerate() {
        if price == 0. {
            continue;
        }

        let rows = p.row_bounds();
        let rhs = if price > 0. {
            rows.lower()[i]
        } else {
            rows.upper()[i]
        };
        lower = price.mul_add(rhs, lower).next_down();
        let (cols, values) = p.constraints().row(i);

        for (&j, &a) in cols.iter().zip(values) {
            let [l, h] = &mut reduced[j as usize];
            *l = (-price).mul_add(a, *l).next_down();
            *h = (-price).mul_add(a, *h).next_up();
        }
    }

    for (j, [l, h]) in reduced.into_iter().enumerate() {
        if !l.is_finite() || !h.is_finite() {
            return None;
        }
        if l == 0. && h == 0. {
            continue;
        }

        let at = |x: f64| {
            let cost = if x < 0. { h } else { l };

            if cost == 0. {
                lower
            } else {
                cost.mul_add(x, lower).next_down()
            }
        };
        let a = at(vars.lower()[j]);
        let b = at(vars.upper()[j]);

        if a.is_nan() || b.is_nan() {
            return None;
        }
        lower = a.min(b);
    }

    if !lower.is_finite() || lower.abs() > (1_u64 << 51) as f64 {
        return None;
    }

    let rhs = lower.ceil() as i64;
    let multiple = (-(-rhs).div_euclid(step) * step) as f64;
    let offset = sign * p.offset();
    let cut = multiple + offset;

    if offset.fract() == 0. && offset.abs() <= (1_u64 << 51) as f64 {
        Some(cut)
    } else {
        Some(cut.next_down())
    }
}

pub(super) fn bound(p: &Problem, vars: &Bounds, y: &[f64], step: Option<i64>) -> Option<f64> {
    let b = certificate::lower_bound(p, vars, y)?;

    if let Some(step) = step
        && (b - p.sense().sign() * p.offset()) % step as f64 != 0.
        && let Some(cut) = objective_cut(p, vars, y, step)
    {
        return Some(b.max(cut));
    }
    Some(b)
}

pub(super) fn trial(
    p: &Problem,
    vars: &Bounds,
    step: Option<i64>,
    stop: impl Fn() -> bool,
) -> Option<f64> {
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
    let initial = certificate::lower_bound(p, vars, &prices);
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
        return initial;
    }

    let improved = bound(p, vars, &prices, step);

    match (initial, improved) {
        (Some(b), Some(c)) => Some(b.max(c)),
        _ => initial.or(improved),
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
            let lower = trial(&p, vars, None, || false).unwrap();
            let rounded = trial(&p, vars, Some(1), || false).unwrap();
            assert!(rounded >= lower);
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
                    assert!(rounded <= p.sense().sign() * p.objective_value(&x) + 1e-9);
                }
            }
        }
        assert!(raised > 64);
    }
}
