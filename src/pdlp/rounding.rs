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
