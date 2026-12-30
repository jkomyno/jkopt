//! Divide all margins and effective capacities by a common unit.
//! For any fixed lane choices the rescaled problem is an integral
//! bipartite flow. Some optimum is therefore on this coarser grid,
//! even if individual shipments may be continuous. Price a whole
//! grid unit before looking for a common monetary unit.

use super::{Lane, N, small};
use crate::pdlp::{milp::integral::gcd, rounding::product};

pub(super) fn exact_product(a: f64, b: f64) -> Option<f64> {
    let (lo, hi) = product(a, b);
    (lo == hi && lo.is_finite()).then_some(lo)
}

// Only accept exact multiples. The power-of-two conversion and
// every resulting integer quotient are exact in binary64.
fn step(values: impl Iterator<Item = f64>) -> Option<f64> {
    const SCALE: f64 = (1 << 20) as f64;
    let mut unit = 0;

    for v in values {
        let q = v.abs() * SCALE;

        if q > (1u64 << 50) as f64 || q.fract() != 0. {
            return None;
        }
        unit = gcd(unit, q as i64);
    }
    Some(if unit == 0 { 1. } else { unit as f64 / SCALE })
}

pub(super) fn normalize(lanes: &mut [Lane], margins: &mut [f64]) -> Option<(f64, f64)> {
    if margins.iter().all(|&q| q < N as f64 && q.fract() == 0.)
        && lanes.iter().all(|e| {
            e.cap.fract() == 0. && small(e.setup).is_some() && small(e.rate.abs()).is_some()
        })
    {
        return Some((1., 1.));
    }

    let volume = step(margins.iter().copied().chain(lanes.iter().map(|e| e.cap)))?;

    for q in margins {
        *q /= volume;
    }

    for e in &mut *lanes {
        e.cap /= volume;
        e.rate = exact_product(e.rate, volume)?;
    }

    let currency = step(lanes.iter().flat_map(|e| [e.setup, e.rate]))?;

    for e in lanes {
        e.rate /= currency;
        e.setup /= currency;
    }

    Some((volume, currency))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scaling_never_rounds_a_margin_capacity_or_price() {
        assert_eq!(step([0., 6.75, 9., 11.25].into_iter()), Some(2.25));
        assert_eq!(step([0., 6.75, 9., 11.25, 1.].into_iter()), Some(0.25));
        assert_eq!(step([0., 0.].into_iter()), Some(1.));

        for q in [0.1, 0.125_f64.next_down(), f64::from_bits(1), f64::INFINITY] {
            assert!(step([q].into_iter()).is_none());
        }

        assert!(exact_product(0.1, 3.).is_none());
        assert!(exact_product(f64::from_bits(1), 0.5).is_none());
    }
}
