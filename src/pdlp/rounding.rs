//! Directed arithmetic for valid inequalities, indicator bounds and conic certificates.

// Error-free transformations are exact only well above the subnormal range.
const TINY: f64 = 1e-250;

// A rounded result r with the sign of its rounding error encloses the
// exact value in at most one ulp. A NaN error yields a NaN enclosure.
fn enclose(r: f64, error: f64) -> (f64, f64) {
    if error == 0. {
        (r, r)
    } else if error > 0. {
        (r, r.next_up())
    } else if error < 0. {
        (r.next_down(), r)
    } else {
        (f64::NAN, f64::NAN)
    }
}

// The rounded sum and its exact remainder when the sum is finite.
pub(super) fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    (s, (a - (s - v)) + (b - v))
}

pub(super) fn sum(a: f64, b: f64) -> (f64, f64) {
    let (s, error) = two_sum(a, b);
    enclose(s, error)
}

pub(super) fn product(a: f64, b: f64) -> (f64, f64) {
    if a == 0. || b == 0. {
        return (0., 0.);
    }
    let p = a * b;

    if p.abs() < TINY {
        return (p.next_down(), p.next_up());
    }
    enclose(p, a.mul_add(b, -p))
}

// The remainder a - q b of a rounded quotient is exact and has the sign
// of the error times the sign of b.
pub(super) fn quotient(a: f64, b: f64) -> (f64, f64) {
    if a == 0. {
        return (0., 0.);
    }
    let q = a / b;

    if q.abs() < TINY || a.abs() < TINY {
        return (q.next_down(), q.next_up());
    }
    enclose(q, (-q).mul_add(b, a) * b.signum())
}

/// Resolve a dot product cheaply when both ends of a bound on its
/// compensation round to the same binary64 value.
#[derive(Clone, Copy, Default)]
pub(super) struct FilteredDot {
    pub(super) dot: crate::scalar::Dot,
    pub(super) remainders: f64,
}

impl FilteredDot {
    pub(super) fn from_terms(terms: impl IntoIterator<Item = [f64; 2]>) -> Self {
        let mut dot = Self::default();

        for [a, b] in terms {
            dot.add(a, b);
        }
        dot
    }

    #[inline]
    pub(super) fn add(&mut self, a: f64, b: f64) {
        if (a * b).abs() < TINY && a != 0. && b != 0. {
            self.remainders = f64::INFINITY;
            return;
        }
        self.remainders += self.dot.add_product(a, b);
    }

    // Two products per coordinate (price and tail), two residuals per
    // product. Allow another factor of two for summing the magnitudes
    // and carrying reduced-cost errors into the final dot product.
    pub(super) fn factor(size: usize) -> f64 {
        8. * f64::EPSILON * (size + 1) as f64
    }

    pub(super) fn rounded(self, size: usize) -> Option<f64> {
        if self.remainders == 0. {
            return Some(self.dot.value());
        }

        let radius = Self::factor(size) * self.remainders;
        let lo = self.dot.sum + sum(self.dot.error, -radius).0;
        let hi = self.dot.sum + sum(self.dot.error, radius).1;

        (lo == hi && lo != 0.).then_some(lo)
    }
}

/// Match the exact accumulator when rounding a sum of products.
/// If compensation cannot settle the final bit, replay the terms.
#[inline]
pub(super) fn rounded_pairs(terms: impl Iterator<Item = [f64; 2]> + Clone) -> f64 {
    let mut dot = FilteredDot::default();
    let mut size = 0;

    for [a, b] in terms.clone() {
        if a != 0. && b != 0. {
            dot.add(a, b);
            size += 1;
        }
    }

    dot.rounded(size)
        .unwrap_or_else(|| crate::scalar::products::rounded_dot(terms))
}

#[cfg(test)]
mod tests {
    use super::rounded_pairs;
    use crate::scalar::products::rounded_dot;

    #[test]
    fn filtered_pairs_match_exact_bits_through_cancellation_and_extreme_scales() {
        let tiny = f64::from_bits(1);
        let half = f64::EPSILON / 2.;
        let compare = |v: &[[f64; 2]]| {
            let terms = v.iter().copied();
            assert_eq!(
                rounded_pairs(terms.clone()).to_bits(),
                rounded_dot(terms).to_bits(),
                "{v:?}"
            );
        };

        for s in [-1., 1.] {
            for y in [half.next_down(), half, half.next_up()] {
                compare(&[[s, 1.], [s, y]]);
            }

            compare(&[[s * tiny, 0.5], [0., -1.]]);
            compare(&[[s * f64::MAX, 2.], [-s * f64::MAX, 1.]]);
            compare(&[[s * 1e250, 1e250], [-s * 1e250, 1e250], [s * tiny, 0.75]]);
        }

        let mut state = 0x61362c04297f2a0d_u64;
        let mut draw = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            f64::from_bits(state & !(1 << 52))
        };

        for i in 0..4096 {
            let mut terms: [[f64; 2]; 8] = std::array::from_fn(|_| [draw(), draw()]);

            if i % 2 == 0 {
                terms[6] = [-terms[0][0], terms[0][1]];
            }
            compare(&terms);
        }
    }
}
