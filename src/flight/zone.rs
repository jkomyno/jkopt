use std::cmp::Ordering;

use super::{Disc, Error, difference, finite};
use crate::trajectory::{Dual, Terms};

/// One circular exclusion zone with linearly interpolated centre and radius.
/// Supply a separate track for every disc in a union.
///
/// ```
/// use jkopt::flight::{Disc, Zone, Error};
/// let crossing = Zone {
///     samples: [-1., 1.].map(|x| Disc { center: [x, 0.], radius: 0.2 }).into(),
/// };
/// crossing.validate(1)?;
/// crossing.check_start([0., 0.])?;
/// assert_eq!(crossing.check_interval(0, [0., 0.], [0., 0.]), Err(Error::Unsafe));
/// # Ok::<(), Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct Zone {
    /// The observed disc followed by one forecast disc per control interval.
    /// Two successive zero radii leave that interval unrestricted.
    pub samples: Vec<Disc>,
}

fn valid(disc: &Disc) -> bool {
    let squared = disc.radius * disc.radius;
    finite(disc.center)
        && disc.radius >= 0.
        && squared.is_finite()
        && (disc.radius == 0. || squared > 0.)
}

// A finite binary64 value is a signed integer times 2^-1074. The integer
// has at most 2098 bits, with at most 53 significant bits. All products in
// one comparison have the same degree, so their common scale cancels.
fn product_sum_sign<const K: usize>(terms: impl Iterator<Item = [f64; K]>) -> Ordering {
    const { assert!(K == 2 || K == 4) };
    // Two more words cover the carry from a quadratic number of terms.
    const WORDS: usize = (4 * 2098_usize).div_ceil(64) + 2;
    let mut positive = [0_u64; WORDS];
    let mut negative = [0_u64; WORDS];

    'term: for factors in terms {
        let mut product = [0_u64; K];
        product[0] = 1;
        let mut shift = 0;
        let mut subtract = false;

        for (i, factor) in factors.into_iter().enumerate() {
            if factor == 0. {
                continue 'term;
            }
            let bits = factor.to_bits();
            let exponent = ((bits >> 52) & 0x7ff) as usize;
            let significand = bits & ((1 << 52) - 1) | (u64::from(exponent != 0) << 52);
            shift += exponent.saturating_sub(1);
            subtract ^= factor.is_sign_negative();

            let mut carry = 0;

            for digit in &mut product[..=i] {
                let v = u128::from(*digit) * u128::from(significand) + carry;
                *digit = v as u64;
                carry = v >> 64;
            }
        }

        let sum = if subtract {
            &mut negative
        } else {
            &mut positive
        };

        let mut start = shift / 64;
        let mut carry = 0;

        for digit in product {
            let v = u128::from(sum[start]) + (u128::from(digit) << (shift % 64)) + carry;
            sum[start] = v as u64;
            carry = v >> 64;
            start += 1;
        }
        while carry != 0 {
            let v = u128::from(sum[start]) + carry;
            sum[start] = v as u64;
            carry = v >> 64;
            start += 1;
        }
    }

    positive.iter().rev().cmp(negative.iter().rev())
}

pub(super) fn compare_radius<const N: usize>(offset: [f64; N], radius: f64) -> Option<Ordering> {
    if N == 0 || !radius.is_finite() || radius < 0. || !offset.iter().all(|v| v.is_finite()) {
        return None;
    }

    if offset.iter().any(|v| v.abs() > radius) {
        return Some(Ordering::Greater);
    }

    Some(product_sum_sign(
        offset
            .into_iter()
            .map(|x| [x, x])
            .chain([[-radius, radius]]),
    ))
}

fn outside<const N: usize>(offset: [f64; N], radius: f64) -> bool {
    compare_radius(offset, radius).is_some_and(Ordering::is_ge)
}

impl Zone {
    /// Check the observation and the entire forecast before solving.
    ///
    /// # Errors
    ///
    /// Requires a positive horizon, exactly one more sample than intervals,
    /// finite centres and nonnegative radii whose squares are representable.
    pub fn validate(&self, horizon: usize) -> Result<(), Error> {
        if horizon == 0
            || self.samples.len().checked_sub(1) != Some(horizon)
            || !self.samples.iter().all(valid)
        {
            return Err(Error::Invalid("zone forecast"));
        }
        Ok(())
    }

    /// Check only the observation. The agent can move during the next interval.
    ///
    /// # Errors
    ///
    /// Rejects a missing or invalid observation and any position inside its disc.
    pub fn check_start(&self, position: [f64; 2]) -> Result<(), Error> {
        let start = self
            .samples
            .first()
            .filter(|d| valid(d))
            .ok_or(Error::Invalid("zone start"))?;

        if !outside(difference(position, start.center), start.radius) {
            return Err(Error::Unsafe);
        }
        Ok(())
    }

    fn pair(&self, stage: usize) -> Option<&[Disc; 2]> {
        self.samples
            .get(stage..)?
            .first_chunk::<2>()
            .filter(|pair| pair.iter().all(valid))
    }

    /// Check the entire relative chord against the changing radius.
    /// Stage zero runs from the observation to the first prediction.
    /// Tangency is allowed.
    ///
    /// # Errors
    ///
    /// Rejects a missing or malformed sample pair, nonfinite motion, or
    /// any part of the chord inside the interpolated disc.
    pub fn check_interval(
        &self,
        stage: usize,
        start: [f64; 2],
        end: [f64; 2],
    ) -> Result<(), Error> {
        let [first, last] = self.pair(stage).ok_or(Error::Invalid("zone interval"))?;
        let a = difference(start, first.center);
        let b = difference(end, last.center);

        if !clears_chord(a, b, first.radius, last.radius) {
            return Err(Error::Unsafe);
        }
        Ok(())
    }

    /// Append the middle and end Bernstein bounds for a trajectory stage.
    /// Check the initial observation with [`Self::check_start`]. The previous
    /// endpoint supplies the first bound at every later stage.
    ///
    /// The nonnegative margin is in squared metres. Missing samples, invalid
    /// discs or invalid margins cause the model evaluation to fail.
    ///
    /// ```
    /// use jkopt::{flight::{Disc, Zone}, trajectory::{Dual, Terms}};
    /// let zone = Zone { samples: vec![Disc { center: [0., 2.], radius: 1. }; 2] };
    /// let mut terms = Terms::default();
    /// zone.check_start([0., 0.])?;
    /// zone.constrain_interval(0, [0., 0.].map(Dual::from), [1., 0.].map(Dual::from), 1e-6, &mut terms);
    /// # Ok::<(), jkopt::flight::Error>(())
    /// ```
    pub fn constrain_interval(
        &self,
        stage: usize,
        start: [Dual; 2],
        end: [Dual; 2],
        margin: f64,
        terms: &mut Terms,
    ) {
        let Some([first, last]) = self.pair(stage) else {
            terms.cost(f64::NAN.into());
            return;
        };
        let r = first.radius;
        let s = last.radius;

        if margin < 0. || !(r.max(s).powi(2) + margin).is_finite() {
            terms.cost(f64::NAN.into());
            return;
        }
        if r == 0. && s == 0. {
            return;
        }

        let a = [start[0] - first.center[0], start[1] - first.center[1]];
        let b = [end[0] - last.center[0], end[1] - last.center[1]];
        terms.guarded(
            "obstacle",
            a[0] * b[0] + a[1] * b[1],
            r * s,
            f64::INFINITY,
            [margin, 0.],
        );

        if s > 0. {
            terms.guarded(
                "obstacle",
                b[0] * b[0] + b[1] * b[1],
                s * s,
                f64::INFINITY,
                [margin, 0.],
            );
        }
    }
}

/// Check a relative chord against a linearly changing exclusion radius.
/// Pass the agent position minus the centre at the start and end, with
/// the respective radii. Tangency passes. The check returns false for
/// zero dimensions, negative radii, or nonfinite data.
///
/// ```
/// use jkopt::flight::clears_chord;
/// assert!(!clears_chord([-1., 0., 0.], [1., 0., 0.], 0.1, 0.2));
/// assert!(clears_chord([-1., 0., 1.], [1., 0., 1.], 0.1, 0.2));
/// ```
pub fn clears_chord<const N: usize>(a: [f64; N], b: [f64; N], r: f64, s: f64) -> bool {
    if !outside(a, r) || !outside(b, s) {
        return false;
    }
    if r == 0. && s == 0. {
        return true;
    }

    // Squared distance minus squared radius has coefficients A = |a|² - r²,
    // B = a·b - rs and C = |b|² - s². With A,C nonnegative it stays
    // nonnegative exactly when B >= 0 or AC >= B².
    let pairs = a
        .iter()
        .zip(&b)
        .map(|(&x, &y)| (x, y, 1.))
        .chain([(r, s, -1.)]);

    if product_sum_sign(pairs.clone().map(|(x, y, sign)| [sign * x, y])).is_ge() {
        return true;
    }

    let terms = pairs.clone().flat_map(|(x, y, p)| {
        pairs
            .clone()
            .flat_map(move |(u, v, q)| [[p * x, x, q * v, v], [-p * x, y, q * u, v]])
    });

    product_sum_sign(terms).is_ge()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_dimensional_clearance_uses_the_magnitude_on_either_side() {
        assert!(clears_chord([-7.], [-3.], 1., 3.));
        assert!(clears_chord([7.], [3.], 1., 3.));
        assert!(!clears_chord([-7.], [3.], 1., 3.));
        assert!(!clears_chord([], [], 0., 0.));
    }

    #[test]
    fn spatial_clearance_distinguishes_tangency_from_an_adjacent_radius() {
        for (p, r) in [([3., 12., 4.], 13.), ([2., 6., 3.], 7.)] {
            assert!(clears_chord(p, p, r, r));
            assert!(!clears_chord(p, p, r.next_up(), r.next_up()));
        }
    }

    #[test]
    fn growth_can_cause_contact_after_the_closest_approach_to_the_centre() {
        assert!(!clears_chord([-1., 0.52], [1., 0.52], 0.1, 0.9));
        assert!(!clears_chord([1., 0.52], [-1., 0.52], 0.9, 0.1));
        assert!(clears_chord([-1., 0.6], [1., 0.6], 0.1, 0.9));
        assert!(clears_chord([0., 0.], [1., 0.], 0., 1.));
        assert!(!clears_chord([0., 0.], [1., 0.], 0., 1.01));
    }

    #[test]
    fn an_interior_tangent_is_clear_at_several_scales() {
        assert!(clears_chord([248., -113.], [-232., 143.], 17., 17.));
        assert!(clears_chord([-84., 31., -22.], [84., -1., 38.], 17., 17.));

        let unit = 2_f64.powi(25) + 1.;
        let a = [unit, 7. * unit];
        let b = [7. * unit - 3., -unit + 4.];
        assert!(clears_chord(a, b, 5. * unit, 5. * unit));

        let r = 31_f64.next_up();
        assert!(!clears_chord([31., -31., 31.], [-31., 31., 31.], r, r));

        let r = 41_f64.next_up();
        assert!(!clears_chord([23., 23., 25.], [23., 25., 23.], r, r));

        for r in [0.1, 0.4] {
            assert!(clears_chord([-0.1, 0.1], [0.1, r], 0.1, r));
            assert!(!clears_chord([-0.1, 0.1], [0.1, r], 0.1, r.next_up()));
        }

        for d in [f64::from_bits(1), 1e-150, 1., 1e150, f64::MAX] {
            assert!(clears_chord([-d, d], [d, d], d, d));
            assert!(!clears_chord([-d, 0.], [d, 0.], d, d));
        }
    }

    #[test]
    fn growth_at_a_tangent_can_cause_immediate_contact() {
        for x in [0.2, 0.7] {
            assert!(clears_chord([0., 0.1], [x, 0.1], 0.1, 0.1));
            assert!(!clears_chord([0., 0.1], [x, 0.1], 0.1, 0.1_f64.next_up()));
        }
    }

    #[test]
    fn a_tiny_third_component_exceeds_an_otherwise_tight_link() {
        let q = 1.75 + 2_f64.powi(-25);
        let link = crate::flight::Link {
            agents: [0, 1],
            range: 5. * q,
        };
        assert!(link.in_range([3. * q, 4. * q, 0.]));
        assert!(!link.in_range([3. * q, 4. * q, 1e-18]));
        assert!(!link.in_range([]));
        assert!(!link.in_range([f64::NAN]));
        assert!(!link.in_range([f64::INFINITY]));
    }

    #[test]
    fn collinear_endpoints_still_cross_a_small_disc() {
        for (scale, radius) in [(1., 1e-16), (2_f64.powi(50), 1.)] {
            let a = [22. * scale, 15. * scale];
            let b = a.map(|x| -x);
            assert!(!clears_chord(a, b, radius, radius));
            assert!(!clears_chord(b, a, radius, radius));
        }
    }

    #[test]
    fn replay_agrees_with_exact_integer_quadratic_minima() {
        let cases: Vec<_> = (-3_i64..=3)
            .flat_map(|x| (-3_i64..=3).flat_map(move |y| (0..4).map(move |r| (x, y, r))))
            .collect();

        for &(x, y, r) in &cases {
            for &(u, v, s) in &cases {
                let c = x * x + y * y - r * r;
                let b = x * (u - x) + y * (v - y) - r * (s - r);
                let a = (u - x).pow(2) + (v - y).pow(2) - (s - r).pow(2);
                let ok = c >= 0 && a + 2 * b + c >= 0 && (b >= 0 || a + b <= 0 || a * c >= b * b);
                let checked = clears_chord(
                    [x as f64, y as f64],
                    [u as f64, v as f64],
                    r as f64,
                    s as f64,
                );
                assert_eq!(checked, ok, "({x},{y},{r}) to ({u},{v},{s})");
            }
        }
    }
}
