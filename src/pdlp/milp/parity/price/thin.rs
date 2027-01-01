//! Minimize over a free bit whenever all its charges are determined
//! by one output and two differences. This covers any three charges
//! and four whose masks cancel. The result is a price on at most
//! three differences, so the term list never grows.

use super::{Term, bits};

// Saturating counts across every input at once. Prefer one or two
// votes since these shrink both the input set and the term list.
pub(super) fn pivot(terms: &[Term]) -> Option<u64> {
    let (mut one, mut two, mut three, mut four, mut five) = (0, 0, 0, 0, 0);

    for &(mask, _) in terms {
        five |= four & mask;
        four |= three & mask;
        three |= two & mask;
        two |= one & mask;
        one |= mask;
    }
    let light = one & !three;
    let easy = if light != 0 { light } else { one & !four };
    if easy != 0 {
        return Some(easy.isolate_lowest_one());
    }

    bits(four & !five).map(|i| 1 << i).find(|&bit| {
        terms
            .iter()
            .filter(|t| t.0 & bit != 0)
            .fold(0, |x, t| x ^ t.0)
            == 0
    })
}

#[derive(Clone, Copy, Default)]
struct Rule {
    bit: u64,
    base: u64,
    y: u64,
    z: u64,
    high: [bool; 4],
}

impl Rule {
    fn restore(self, x: u64) -> u64 {
        let parity = |m: u64| (x & m).count_ones() & 1;
        let i = parity(self.y) + 2 * parity(self.z);
        if self.high[i as usize] != (parity(self.base) != 0) {
            x | self.bit
        } else {
            x
        }
    }
}

// Any new difference may coincide with a previous charge.
fn add(terms: &mut Vec<Term>, mask: u64, weight: i64) {
    if mask == 0 || weight == 0 {
        return;
    }

    if let Some(k) = terms.iter().position(|t| t.0 == mask) {
        terms[k].1 += weight;

        if terms[k].1 == 0 {
            terms.swap_remove(k);
        }
    } else {
        terms.push((mask, weight));
    }
}

fn eliminate(terms: &mut Vec<Term>, bit: u64, fixed: &mut i64) -> Rule {
    let mut group = [(0, 0); 4];
    let mut n = 0;
    let mut i = 0;
    while i < terms.len() {
        if terms[i].0 & bit == 0 {
            i += 1;
            continue;
        }
        group[n] = terms.swap_remove(i);
        n += 1;
    }

    // Fix y and z. When the base output is zero the other outputs
    // are y, z and y XOR z. Toggling the pivot complements all four.
    // Missing outputs carry no cost.
    let [(base, a), (m, b), (r, c), (_, d)] = group;
    let y = if n >= 2 { base ^ m } else { 0 };
    let z = if n >= 3 { base ^ r } else { 0 };
    let total = a + b + c + d;
    let low = [0, b + d, c + d, b + c];
    let high = low.map(|v| total - v < v);
    let [f00, f10, f01, f11] = low.map(|v| v.min(total - v));

    // Fit the four minima by a constant and weights on y, z and
    // their disagreement. All prices are doubled. For a live bit,
    // the sum of its incident prices is even (toggle it at zero).
    // Both alternatives thus have the same parity at each corner.
    let first = (f10 + f11 - f01 - f00) / 2;
    *fixed += f00;
    add(terms, y, first);
    add(terms, z, f11 - f00 - first);
    add(terms, y ^ z, f10 - f00 - first);
    Rule {
        bit,
        base,
        y,
        z,
        high,
    }
}

pub(super) fn minimize(
    terms: &mut Vec<Term>,
    first: u64,
    stop: &impl Fn() -> bool,
) -> Option<(u64, i64)> {
    // At most 4096 charges of magnitude <= 10^9. If the sum of
    // magnitudes removed is M, the four minima span at most M/2
    // since each is the smaller of two complementary sums. The
    // new absolute weights sum to twice the largest deviation from
    // the four-corner mean, hence at most M. Even 64 accumulated
    // constants and the doubled prices fit i64.
    let mut history = [Rule::default(); 64];
    let mut fixed = 0;
    let mut n = 0;

    for (_, price) in terms.iter_mut() {
        *price *= 2;
    }

    let mut next = Some(first);
    while let Some(bit) = next {
        if stop() {
            return None;
        }

        history[n] = eliminate(terms, bit, &mut fixed);
        n += 1;
        next = pivot(terms);
    }

    let (mut x, cost) = super::independent(terms, stop)?;

    for rule in history[..n].iter().rev() {
        x = rule.restore(x);
    }

    debug_assert_eq!((cost + fixed) % 2, 0);

    Some((x, (cost + fixed) / 2))
}

#[cfg(test)]
mod tests {
    use super::{super::tests::cost, eliminate, pivot};

    #[test]
    fn four_votes_require_a_dependent_corner_and_reconstruct_every_assignment() {
        let independent = [17, 18, 20, 24, 1, 2, 4, 8, 3, 5, 6, 9, 10, 12].map(|m| (m, 1));
        assert_eq!(pivot(&independent), None);
        let high = 1u64 << 63;
        for code in 0..7_i64.pow(4) {
            let weights = std::array::from_fn::<_, 4, _>(|i| code / 7i64.pow(i as u32) % 7 - 3);
            if weights.contains(&0) {
                continue;
            }
            let [a, b, c, d] = weights;
            let original = [
                (high | 1, a),
                (high | 2, b),
                (high | 4, c),
                (high | 7, d),
                (3, 3),
                (5, -1),
                (6, -2),
                (1, 1),
                (2, -2),
                (4, 3),
            ];
            let mut live = original.map(|(m, w)| (m, 2 * w)).to_vec();
            // The other bits occur five times. The high bit has
            // a dependent fourth corner.
            assert_eq!(pivot(&live), Some(high));
            let mut fixed = 0;
            let rule = eliminate(&mut live, high, &mut fixed);
            for x in 0..8 {
                let expected = cost(&original, x).min(cost(&original, x | high));
                assert_eq!(cost(&original, rule.restore(x)), expected);
                assert_eq!(cost(&live, x) + fixed, 2 * expected);
            }
        }
    }

    #[test]
    fn eliminate_three_votes_matches_every_possible_local_preference() {
        // Include negative charges, ties, dominant votes and a
        // triangle with half-unit edge prices.
        for a in -4..=4 {
            for b in -4..=4 {
                for c in -4..=4 {
                    if a == 0 && b == 0 && c == 0 {
                        continue;
                    }
                    // Charge the three remaining bits as well to
                    // exercise cancellations and duplicate masks.
                    let original = [(9, a), (10, b), (12, c), (3, -1), (5, 2), (6, -3)];
                    let mut live: Vec<_> = original
                        .iter()
                        .filter(|t| t.1 != 0)
                        .map(|&(m, w)| (m, 2 * w))
                        .collect();

                    let mut fixed = 0;
                    let rule = eliminate(&mut live, 8, &mut fixed);

                    for x in 0..8 {
                        let expected = cost(&original, x).min(cost(&original, x + 8));
                        assert_eq!(cost(&original, rule.restore(x)), expected);
                        assert_eq!(cost(&live, x) + fixed, 2 * expected);
                    }
                }
            }
        }
    }
}
