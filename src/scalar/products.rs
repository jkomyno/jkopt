//! Exact sums of products of finite binary64 inputs.

use core::cmp::Ordering;

// A finite binary64 value is a signed integer times 2^-1074. The integer
// has at most 2098 bits, with at most 53 significant bits. All products in
// one comparison have the same degree, so their common scale cancels.
fn accumulate<const K: usize, const WORDS: usize>(
    terms: impl Iterator<Item = [f64; K]>,
) -> ([u64; WORDS], [u64; WORDS]) {
    const { assert!(K >= 2 && K <= 4) };

    // Two more words cover the carry from a quadratic number of terms.
    const { assert!(WORDS >= (K * 2098).div_ceil(64) + 2) };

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

    (positive, negative)
}

pub(crate) fn product_sum_sign<const K: usize>(terms: impl Iterator<Item = [f64; K]>) -> Ordering {
    const WORDS: usize = (4 * 2098_usize).div_ceil(64) + 2;
    let (positive, negative) = accumulate::<K, WORDS>(terms);
    positive.iter().rev().cmp(negative.iter().rev())
}

/// Round the exact sum of double or triple products once, with ties to even.
pub(crate) fn rounded_dot<const K: usize>(terms: impl Iterator<Item = [f64; K]>) -> f64 {
    const WORDS: usize = (3 * 2098_usize).div_ceil(64) + 2;
    let (mut magnitude, mut other) = accumulate::<K, WORDS>(terms);
    let negative = magnitude.iter().rev().cmp(other.iter().rev()).is_lt();

    if negative {
        core::mem::swap(&mut magnitude, &mut other);
    }

    let mut borrow = false;

    for (a, b) in magnitude.iter_mut().zip(other) {
        (*a, borrow) = a.borrowing_sub(b, borrow);
    }

    let Some(top) = magnitude.iter().rposition(|&word| word != 0) else {
        return 0.;
    };

    // The accumulator unit is 2^(-1074 K). Drop enough low bits to leave
    // 53 significant bits, or to reach the smallest binary64 unit.
    let highest = 64 * top + 63 - magnitude[top].leading_zeros() as usize;
    let unit = 1074 * (K - 1);
    let shift = highest.saturating_sub(52).max(unit);
    let sign = u64::from(negative) << 63;
    let exponent = shift - unit;

    if exponent >= 2046 {
        return f64::from_bits(sign | f64::INFINITY.to_bits());
    }

    let word = shift / 64;
    let pair = u128::from(magnitude[word]) | (u128::from(magnitude[word + 1]) << 64);
    let significand = (pair >> (shift % 64)) as u64;
    let guard = (shift - 1) / 64;
    let half = 1 << ((shift - 1) % 64);
    let sticky = magnitude[guard] & (half - 1) != 0 || magnitude[..guard].iter().any(|&v| v != 0);
    let up = magnitude[guard] & half != 0 && (sticky || significand & 1 != 0);

    // The leading significand bit supplies the normal exponent's last
    // unit. Addition also propagates a rounding carry into the exponent.
    let bits = ((exponent as u64) << 52) + significand + u64::from(up);
    f64::from_bits(sign | bits)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_products_round_once_at_binary64_boundaries() {
        let tiny = f64::from_bits(1);
        let half = f64::EPSILON / 2.;
        let dot = |v: [[f64; 2]; 2]| rounded_dot(v.into_iter());
        assert_eq!(dot([[1., 1.], [1., half]]), 1.);
        assert_eq!(dot([[1., 1.], [1., half.next_up()]]), 1_f64.next_up());
        assert_eq!(dot([[1., 1.], [1., -half / 2.]]), 1.);
        assert_eq!(dot([[-tiny, 0.5], [tiny, -tiny]]), -tiny);
        assert_eq!(dot([[tiny, 0.5], [tiny, 1.]]), 2. * tiny);
        assert_eq!(dot([[tiny, 0.5], [0., 0.]]), 0.);
        assert_eq!(
            dot([[f64::MIN_POSITIVE, 1.], [-tiny, 0.5]]),
            f64::MIN_POSITIVE
        );
        assert_eq!(dot([[f64::MAX, 2.], [-f64::MAX, 1.]]), f64::MAX);
        assert_eq!(dot([[f64::MAX, 1.], [2_f64.powi(970), 1.]]), f64::INFINITY);
        assert_eq!(dot([[-f64::MAX, f64::MAX], [0., 0.]]), f64::NEG_INFINITY);
    }
}
