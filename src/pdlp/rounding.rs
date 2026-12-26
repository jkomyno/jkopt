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

pub(super) fn sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    enclose(s, (a - (s - v)) + (b - v))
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
