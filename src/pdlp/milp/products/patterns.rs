//! Reuse the two budget tests across all loss intersections. Each left
//! pattern stores one bit for each compatible right pattern. At a new
//! price, visit left patterns from cheapest to dearest. The first match
//! for a right pattern is its cheapest admissible partner.

use super::Budget;
use crate::pdlp::rounding::sum;

const HALF: usize = u128::BITS as usize;

pub(super) struct Patterns {
    links: [u128; HALF],
    reachable: u128,
}

// Downward rounding can admit extra patterns. This only relaxes the
// bound, and the original rows still check every proposed point.
fn activity(columns: &[[f64; 2]]) -> [[f64; 2]; HALF] {
    let mut table = [[0.; 2]; HALF];

    for (j, &column) in columns.iter().enumerate() {
        let bit = 1 << j;

        for mask in 0..bit {
            table[mask | bit] = std::array::from_fn(|r| sum(table[mask][r], column[r]).0);
        }
    }

    table
}

fn totals(prices: &[[f64; 2]]) -> [f64; HALF] {
    let mut costs = [0.; HALF];

    for (j, &[off, on]) in prices.iter().enumerate() {
        let bit = 1 << j;

        for mask in 0..bit {
            costs[mask | bit] = (costs[mask] + on).next_down();
            costs[mask] = (costs[mask] + off).next_down();
        }
    }
    costs
}

impl Patterns {
    pub(super) fn read(rows: &Budget) -> Option<Self> {
        let n = rows.columns.len();

        if n > 14 {
            return None;
        }
        let (a, b) = rows.columns.split_at(n / 2);
        let left = activity(a);
        let right = activity(b);
        let mut links = [0; HALF];
        let mut reachable = 0;

        for (i, x) in left[..1 << a.len()].iter().enumerate() {
            for (j, y) in right[..1 << b.len()].iter().enumerate() {
                if (0..2).all(|r| sum(x[r], y[r]).0 <= rows.upper[r]) {
                    links[i] |= 1_u128 << j;
                }
            }

            reachable |= links[i];
        }

        (reachable != 0).then_some(Self { links, reachable })
    }

    pub(super) fn minimize(&self, cost: &[[f64; 2]]) -> (f64, u128) {
        let mid = cost.len() / 2;
        let left = totals(&cost[..mid]);
        let right = totals(&cost[mid..]);
        let mut order = [0_u8; HALF];
        let order = &mut order[..1 << mid];

        for (i, k) in order.iter_mut().enumerate() {
            *k = i as u8;
        }

        order.sort_unstable_by(|&a, &b| left[a as usize].total_cmp(&left[b as usize]));

        let mut pending = self.reachable;
        let mut best = (f64::INFINITY, 0);

        for &i in order.iter() {
            let i = usize::from(i);
            let mut partners = self.links[i] & pending;
            pending ^= partners;

            while partners != 0 {
                let j = partners.trailing_zeros() as usize;
                let value = (left[i] + right[j]).next_down();

                if value < best.0 {
                    best = (value, i as u128 | ((j as u128) << mid));
                }

                partners &= partners - 1;
            }

            if pending == 0 {
                break;
            }
        }
        best
    }
}

#[cfg(test)]
mod tests {
    use super::{Budget, Patterns};

    #[test]
    fn intersecting_signed_budgets_match_full_enumeration() {
        let mut seed = 619537_u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((seed >> 32) % 23) as f64 - 11.
        };

        for n in 9..=14 {
            let rows = Budget {
                columns: (0..n).map(|_| [next(), next()]).collect(),
                upper: [3., 6.],
            };
            let patterns = Patterns::read(&rows).unwrap();

            for _ in 0..5 {
                let cost: Vec<_> = (0..n).map(|_| [next(), next()]).collect();
                let (lower, mask) = patterns.minimize(&cost);
                let mut best = f64::INFINITY;
                let mut chosen = None;

                for m in 0..1_u128 << n {
                    let mut activity = [0., 0.];
                    let mut value = 0.;

                    for (i, (&column, pair)) in rows.columns.iter().zip(&cost).enumerate() {
                        let yes = m >> i & 1 != 0;

                        if yes {
                            activity[0] += column[0];
                            activity[1] += column[1];
                        }
                        value += pair[usize::from(yes)];
                    }

                    if (0..2).all(|j| activity[j] <= rows.upper[j]) {
                        best = best.min(value);

                        if mask == m {
                            chosen = Some(value);
                        }
                    }
                }
                assert_eq!(chosen, Some(best));
                assert!(lower <= best && best - lower < 1e-10);
            }
        }
    }

    #[test]
    fn all_partner_bits_are_available_at_the_size_limit() {
        let mut rows = Budget {
            columns: vec![[1., -1.]; 14],
            upper: [14., -14.],
        };
        let prices = Patterns::read(&rows).unwrap();
        assert_eq!(prices.minimize(&[[0., 1.]; 14]).1, (1 << 14) - 1);
        rows.upper[0] = 13.;
        assert!(Patterns::read(&rows).is_none());
        rows.columns.push([1., -1.]);
        assert!(Patterns::read(&rows).is_none());
    }
}
