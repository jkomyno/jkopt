//! A near dependency can force the load to zero even when a nonzero
//! load passes the residual check. Search for short row combinations
//! with two weights, then check the dependence by integer arithmetic.

use super::{Newton, Point, Problem, System, kkt};
use crate::scalar::Dot;

pub(super) fn fixed_load(
    p: &Problem,
    sys: &System,
    newton: &mut Newton,
    v: &mut [f64],
    mut charge: impl FnMut() -> Option<()>,
) -> Option<(Point, kkt::Kkt)> {
    // Inverse iteration on the regularized initial system attenuates
    // components outside the common null space of Bᵀ and Fᵀ.
    let m = sys.rows.len();

    for (i, vi) in v[..m].iter_mut().enumerate() {
        *vi = (i % 7) as f64 - 3.;
    }
    for _ in 0..4 {
        charge()?;

        v[m..].fill(0.);
        newton.solve(v);
    }

    let v = &mut v[..m];
    let peak = v.iter().fold(0_f64, |a, x| a.max(x.abs()));
    let minimum = v
        .iter()
        .map(|x| x.abs())
        .filter(|&x| x > peak / 4096.)
        .fold(f64::INFINITY, f64::min);
    let largest = (peak / minimum).round();

    if !peak.is_normal() || !(2.0..=4096.0).contains(&largest) {
        return None;
    }

    for x in v.iter_mut() {
        let t = *x / peak * largest;
        *x = t.round();

        if !t.is_finite() || (t - *x).abs() > 0.1 {
            return None;
        }
    }

    let (alpha, beta) = isolate(p, sys, v, largest)?;
    let mut point = Point::zero(p);

    for ball in &sys.balls {
        point.x[ball.head] = ball.radius;
    }

    // Round the shared factor before distributing it. Leave enough
    // significand bits for multiplication by the integer weights.
    let grid = 2_f64.powi((42. - alpha.abs().log2().floor()).clamp(-1000., 1000.) as i32);
    let alpha = (alpha * grid).round() / grid;

    for ((&i, &k), scale) in sys.rows.iter().zip(v.iter()).zip(&sys.balance_scale) {
        let correction = if k.abs() == largest {
            beta * k.signum()
        } else {
            0.
        };
        point.y[i] = (alpha * k + correction) * scale;
    }

    let mut check = kkt::evaluate(p, &point.x, &point.y, &mut kkt::Products::default());

    // Huge prices can hide stationarity error in the ordinary transpose
    // product. Require the compensated residual as well.
    let mut sums = vec![Dot::default(); p.num_vars()];
    sums[sys.target].accumulate(-1., sys.cost);

    for &i in &sys.rows {
        let (js, values) = p.constraints().row(i);

        for (&j, &a) in js.iter().zip(values) {
            sums[j as usize].accumulate(a, point.y[i]);
        }
    }

    let error = sums
        .into_iter()
        .map(|s| s.value().powi(2))
        .sum::<f64>()
        .sqrt()
        / check.dual_scale;

    if !error.is_finite() || error > check.dual {
        check.dual = error;
    }
    Some((point, check))
}

// k is the proposed integer combination. A second combination h uses
// only its extreme entries, with unit weight and the same sign. If the
// two products are proportional except at the load, their difference
// isolates that variable in the homogeneous equations.
fn isolate(p: &Problem, sys: &System, weights: &[f64], largest: f64) -> Option<(f64, f64)> {
    const GRID: f64 = (1u64 << 54) as f64;
    let mut cols = vec![[0_i128; 2]; p.num_vars()];

    for ((&i, &weight), &scale) in sys.rows.iter().zip(weights).zip(&sys.balance_scale) {
        let k = weight as i128;
        let h = if weight.abs() == largest {
            k.signum()
        } else {
            0
        };

        let (js, values) = p.constraints().row(i);

        for (&j, &a) in js.iter().zip(values) {
            // Scaling is by powers of two. Reject any lost bits and any
            // coefficient that cannot be represented on this grid.
            let value = a * scale * GRID;

            if value.abs() > 2. * GRID || value.fract() != 0. || value / GRID / scale != a {
                return None;
            }

            // At most 400k rows with |k| <= 4096 and |value| <= 2^55.
            let c = &mut cols[j as usize];
            c[0] += k * value as i128;
            c[1] += h * value as i128;
        }
    }

    let [a, b] = cols[sys.target];
    cols[sys.target] = [0; 2];
    let &[c, d] = cols.iter().find(|row| row[1] != 0)?;
    let det = a.checked_mul(d)?.checked_sub(b.checked_mul(c)?)?;

    if det == 0 {
        return None;
    }

    for [u, w] in cols {
        if u.checked_mul(d)? != w.checked_mul(c)? {
            return None;
        }
    }

    let factor = sys.cost * GRID / det as f64;
    Some((factor * d as f64, -factor * c as f64))
}
