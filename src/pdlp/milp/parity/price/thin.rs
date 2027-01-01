//! Eliminate a bit that affects at most three charges. Given all
//! other bits, each charge votes for a preferred value. Either one
//! charge dominates the others or an ordinary majority is optimal.
//! The price of disagreement is again a sum of parity charges, even
//! when the original votes depend on many of the remaining bits.

use super::Term;

// Saturating counts across every input at once. Prefer one or two
// votes since these shrink both the input set and the term list.
pub(super) fn pivot(terms: &[Term]) -> Option<u64> {
    let (mut one, mut two, mut three, mut four) = (0, 0, 0, 0);

    for &(mask, _) in terms {
        four |= three & mask;
        three |= two & mask;
        two |= one & mask;
        one |= mask;
    }
    let light = one & !three;
    let bits = if light != 0 { light } else { one & !four };

    (bits != 0).then_some(bits.isolate_lowest_one())
}

#[derive(Clone, Copy, Default)]
struct Rule {
    bit: u64,
    votes: [u64; 3],
}

impl Rule {
    fn restore(self, x: u64) -> u64 {
        // The eliminated slot stores each vote's phase.
        let z = x | self.bit;
        let [a, b, c] = self.votes.map(|m| (z & m).count_ones() & 1);

        if a + b + c >= 2 { z } else { x }
    }
}

// Combine an edge with any existing charge. At most three new
// edges replace the three removed terms. No growth is needed.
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
    let mut group = [(0, 0); 3];
    let mut n = 0;
    let mut i = 0;

    while i < terms.len() {
        if terms[i].0 & bit == 0 {
            i += 1;
            continue;
        }
        let (mask, price) = terms.swap_remove(i);
        *fixed += price.min(0);
        let vote = if price < 0 { mask } else { mask ^ bit };
        group[n] = (vote, price.abs());
        n += 1;
    }

    let first = (1..n).fold(
        0,
        |best, j| if group[j].1 > group[best].1 { j } else { best },
    );
    group.swap(0, first);
    let votes = group.map(|t| t.0);
    let [a, b, c] = group.map(|t| t.1);
    // If a dominates, pay b and c for disagreements with a.
    // Otherwise an isolated voter pays its own price, so the two
    // incident edge weights at each voter must sum to that price.
    // All charges are doubled. Flipping the bit changes the doubled
    // value by an even integer for every remaining assignment, so
    // a+b+c stays even after earlier eliminations.
    let dominates = a >= b + c;
    let shared = if dominates { 0 } else { (b + c - a) / 2 };

    for (i, j, w) in [(0, 1, b - shared), (0, 2, c - shared), (1, 2, shared)] {
        let pair = votes[i] ^ votes[j];
        let price = if pair & bit != 0 {
            *fixed += w;
            -w
        } else {
            w
        };
        add(terms, pair & !bit, price);
    }

    Rule {
        bit,
        votes: if dominates { [votes[0]; 3] } else { votes },
    }
}

pub(super) fn minimize(
    terms: &mut Vec<Term>,
    first: u64,
    stop: &impl Fn() -> bool,
) -> Option<(u64, i64)> {
    // At most 4096 charges of magnitude <= 10^9. The sum of
    // magnitudes never increases in one elimination. Even 64
    // accumulated constants and the doubled prices fit i64.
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
    use super::{super::tests::cost, eliminate};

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
