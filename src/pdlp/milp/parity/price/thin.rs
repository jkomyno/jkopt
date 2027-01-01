//! Minimize over a free bit when its charges share at most four
//! independent differences. A table over those differences gives
//! both the next prices and the value of the bit to restore.

use super::{Term, bits, transform};

const WIDTH: usize = 4;
const CELLS: usize = 1 << WIDTH;
const SCALE: i64 = CELLS as i64 / 2;

#[derive(Clone, Copy, Default)]
struct Rule {
    bit: u64,
    base: u64,
    axes: [u64; WIDTH],
    high: u16,
}

impl Rule {
    fn restore(self, x: u64) -> u64 {
        let parity = |m: u64| (x & m).count_ones() & 1;
        let mut i = 0;

        for (k, m) in self.axes.iter().enumerate() {
            i |= parity(*m) << k;
        }
        if (self.high >> i) & 1 != parity(self.base) as u16 {
            x | self.bit
        } else {
            x
        }
    }
}

struct Group {
    rule: Rule,
    masks: [u64; CELLS],
    prices: [i64; CELLS],
    len: usize,
    count: usize,
}

impl Group {
    fn gather(terms: &[Term], bit: u64) -> Option<Self> {
        let mut selected = terms.iter().copied().filter(|t| t.0 & bit != 0);
        let (base, first) = selected.next()?;
        let mut group = Self {
            rule: Rule {
                bit,
                base,
                ..Rule::default()
            },
            masks: [0; CELLS],
            prices: [0; CELLS],
            len: 1,
            count: 1,
        };
        group.prices[0] = first;

        for (mask, price) in selected {
            let change = mask ^ base;
            let n = group.len;
            let j = if let Some(j) = group.masks[..n].iter().position(|&w| w == change) {
                j
            } else {
                // Add one independent difference. Every pattern on
                // the axes is attainable without touching the pivot.
                if n == CELLS {
                    return None;
                }
                group.rule.axes[n.trailing_zeros() as usize] = change;

                for i in 0..n {
                    group.masks[n + i] = group.masks[i] ^ change;
                }

                group.len *= 2;

                n
            };
            group.prices[j] = price;
            group.count += 1;
        }

        Some(group)
    }

    fn eliminate(mut self, terms: &mut Vec<Term>, fixed: &mut i64) -> Rule {
        let prices = &mut self.prices[..self.len];
        transform(prices);

        // D is cost(base=1) - cost(base=0) at each corner.
        // T = D[0] is the sum of incident weights. The cheaper
        // alternative costs (T - |D|)/2, with constant min(0,T).
        *fixed += prices[0].min(0);

        for (i, d) in prices.iter_mut().enumerate() {
            if *d < 0 {
                self.rule.high |= 1 << i;
                *d = -*d;
            }
        }

        // Every total price is a multiple of SCALE, so D is too.
        // Replacing D by |D| changes each entry by a multiple of
        // 2*SCALE. Transforming twice multiplies by the table length,
        // which divides 2*SCALE. Thus every division below is exact.
        transform(prices);
        terms.retain(|t| t.0 & self.rule.bit == 0);

        for (i, &v) in prices.iter().enumerate().skip(1) {
            debug_assert_eq!(v % self.len as i64, 0);
            add(terms, self.masks[i], v / self.len as i64);
        }

        self.rule
    }
}

// Saturating counts prioritize the pivots that cannot grow the list.
// On a closed strip, prefer continuing next to the last pivot.
fn pivot(terms: &[Term], near: u64, work: &mut usize, stop: &impl Fn() -> bool) -> Option<Group> {
    let (mut one, mut two, mut three, mut four) = (0, 0, 0, 0);

    for &(mask, _) in terms {
        four |= three & mask;
        three |= two & mask;
        two |= one & mask;
        one |= mask;
    }
    for light in [one & !three, one & !four] {
        if light != 0 {
            return Group::gather(terms, light.isolate_lowest_one());
        }
    }

    let mut best: Option<Group> = None;

    for i in bits(near & four).chain(bits(four & !near)) {
        let Some(left) = work.checked_sub(terms.len()) else {
            break;
        };
        *work = left;

        if stop() {
            return None;
        }

        if let Some(group) = Group::gather(terms, 1 << i) {
            if group.len <= group.count {
                return Some(group);
            }

            if best
                .as_ref()
                .is_none_or(|b| group.len - group.count < b.len - b.count)
            {
                best = Some(group);
            }
        }
    }

    best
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
        // A closing cycle can create a handful of new terms.
        // Leave space for the local table without doubling the
        // allocation holding every other part of the objective.
        if terms.len() == terms.capacity() {
            terms.reserve_exact(CELLS);
        }
        terms.push((mask, weight));
    }
}

pub(super) fn minimize(terms: &mut Vec<Term>, stop: &impl Fn() -> bool) -> Option<(u64, i64)> {
    // At most 4096 charges of magnitude <= 10^9. The minimized
    // cost is still in the original range on every assignment.
    // Each nonconstant coefficient is a difference of conditional
    // means, so its scaled magnitude is at most 2*4096*10^9*8.
    // Even the sum of 4096 + 64*15 such prices fits in i64.
    let mut history = [Rule::default(); 64];
    let mut fixed = 0;
    let mut n = 0;
    let mut near = 0;
    let mut work = 1_000_000;

    for t in terms.iter_mut() {
        t.1 *= SCALE;
    }

    while let Some(group) = pivot(terms, near, &mut work, stop) {
        if stop() {
            return None;
        }

        let rule = group.eliminate(terms, &mut fixed);
        near = rule.axes.iter().fold(0, |m, &a| m | a);
        history[n] = rule;
        n += 1;
    }

    if stop() {
        return None;
    }
    let (mut x, cost) = super::independent(terms, stop)?;

    for rule in history[..n].iter().rev() {
        x = rule.restore(x);
    }

    debug_assert_eq!((cost + fixed) % SCALE, 0);

    Some((x, (cost + fixed) / SCALE))
}

#[cfg(test)]
mod tests {
    use super::{super::tests::cost, Group, SCALE};

    #[test]
    fn the_fourth_charge_may_or_may_not_add_an_axis() {
        let independent = [17, 18, 20, 24, 1, 2, 4, 8, 3, 5, 6, 9, 10, 12].map(|m| (m, 1));
        assert_eq!(Group::gather(&independent, 16).unwrap().len, 8);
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
            let mut live = original.map(|(m, w)| (m, SCALE * w)).to_vec();
            // The other bits occur five times. The high bit has
            // a dependent fourth corner.
            assert_eq!(Group::gather(&live, high).unwrap().len, 4);
            let mut fixed = 0;
            let rule = Group::gather(&live, high)
                .unwrap()
                .eliminate(&mut live, &mut fixed);

            for x in 0..8 {
                let expected = cost(&original, x).min(cost(&original, x | high));
                assert_eq!(cost(&original, rule.restore(x)), expected);
                assert_eq!(cost(&live, x) + fixed, SCALE * expected);
            }
        }
    }

    #[test]
    fn all_sixteen_corners_agree_after_reusing_shared_coordinates() {
        let pivot = 1u64 << 63;
        let mut draw = crate::pdlp::milp::random_index(149581);
        let change = [17, 34, 52, 24];

        for trial in 0..192 {
            let base = pivot | draw(64) as u64;
            let mut original = Vec::new();

            for mask in 0..16u64 {
                let difference = super::bits(mask).fold(0, |v, i| v ^ change[i]);
                let charge = (if draw(2) == 0 { -1 } else { 1 }) * (1 + draw(1_000_000_000) as i64);
                original.push((base ^ difference, charge));

                if mask > 0 && draw(3) == 0 {
                    original.push((difference, -charge));
                }
            }

            let mut live = original
                .iter()
                .map(|&(m, w)| (m, SCALE * w))
                .collect::<Vec<_>>();
            let group = Group::gather(&live, pivot).unwrap();
            assert_eq!(group.len, 16);
            let mut fixed = 0;
            let rule = group.eliminate(&mut live, &mut fixed);

            for x in 0..64 {
                let expected = cost(&original, x).min(cost(&original, x | pivot));
                assert_eq!(cost(&original, rule.restore(x)), expected);
                assert_eq!(cost(&live, x) + fixed, SCALE * expected, "{trial} {x}");
            }

            original.push((base ^ 32, 7));
            assert!(Group::gather(&original, pivot).is_none());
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
                        .map(|&(m, w)| (m, SCALE * w))
                        .collect();

                    let mut fixed = 0;
                    let rule = Group::gather(&live, 8)
                        .unwrap()
                        .eliminate(&mut live, &mut fixed);

                    for x in 0..8 {
                        let expected = cost(&original, x).min(cost(&original, x + 8));
                        assert_eq!(cost(&original, rule.restore(x)), expected);
                        assert_eq!(cost(&live, x) + fixed, SCALE * expected);
                    }
                }
            }
        }
    }
}
