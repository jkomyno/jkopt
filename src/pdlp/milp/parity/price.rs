//! Minimize an integer cost paid on affine parity outputs. A basis
//! of the priced outputs can be far smaller than the input set.
//! Connected components in that basis have independent choices.
//! For each component a short Walsh transform scores many choices
//! simultaneously. Larger components reuse the same scratch block.

use super::super::bits;

mod thin;

type Term = (u64, i64);

struct Basis {
    row: [u64; 64],
    code: [u64; 64],
}

impl Basis {
    // Each new independent term is a coordinate in its own right.
    // The reduced row remembers which earlier terms canceled its
    // lower bits. Dependent terms return their unique expansion.
    fn insert(&mut self, mut mask: u64) -> u64 {
        let mut code = 0;

        while mask != 0 {
            let i = mask.trailing_zeros() as usize;

            if self.row[i] == 0 {
                self.row[i] = mask;
                self.code[i] = code ^ (1 << i);
                return 1 << i;
            }
            mask ^= self.row[i];
            code ^= self.code[i];
        }
        code
    }

    fn recover(&self, choice: u64) -> u64 {
        let mut x = 0;

        for i in (0..64).rev() {
            let odd = ((self.row[i] & x) ^ (self.code[i] & choice)).count_ones() & 1;
            x |= u64::from(odd) << i;
        }
        x
    }
}

fn components(terms: &[Term]) -> [u64; 64] {
    let mut group = [0; 64];

    for &(mask, _) in terms {
        let j = mask.trailing_zeros() as usize;

        if mask & !group[j] != 0 {
            let union = bits(mask).fold(mask, |v, i| v | group[i]);

            for i in bits(union) {
                group[i] = union;
            }
        }
    }

    group
}

// Pairing the two coefficients of each bit produces their sum for
// bit zero and difference for bit one. Each entry then equals
// sum(c) - 2*cost. All butterflies combine disjoint sets of terms,
// so the sum of absolute input costs bounds every intermediate.
fn transform(values: &mut [i64]) {
    let mut half = 1;

    while half < values.len() {
        for block in values.chunks_exact_mut(2 * half) {
            let (low, high) = block.split_at_mut(half);

            for (a, b) in low.iter_mut().zip(high) {
                (*a, *b) = (*a + *b, *a - *b);
            }
        }
        half *= 2;
    }
}

fn price(
    width: u32,
    terms: &[Term],
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<(u64, i64)> {
    const BLOCK: u32 = 7;
    let low = width.min(BLOCK);
    let len = 1 << low;
    let blocks = 1_usize.checked_shl(width - low)?;
    let per_block = terms.len() + (low as usize + 1) * len;
    *work = work.checked_sub(per_block.checked_mul(blocks)?)?;

    let mut table = [0_i64; 1 << BLOCK];
    let values = &mut table[..len];
    let mut best = i64::MIN;
    let mut answer = 0;

    for block in 0..blocks {
        if stop() {
            return None;
        }

        let prefix = (block as u64) << low;

        values.fill(0);

        for &(mask, c) in terms {
            let even = (mask & prefix).count_ones() & 1 == 0;
            values[mask as usize & (len - 1)] += if even { c } else { -c };
        }
        transform(values);

        for (i, &v) in values.iter().enumerate() {
            if v > best {
                best = v;
                answer = prefix | i as u64;
            }
        }
    }

    let sum = terms.iter().map(|t| t.1).sum::<i64>();

    Some((answer, (sum - best) / 2))
}

pub(super) fn minimize(mut terms: Vec<Term>, stop: impl Fn() -> bool) -> Option<(u64, i64)> {
    if stop() {
        return None;
    }

    // Cancel equal and opposite charges before building components.
    terms.sort_unstable_by_key(|t| t.0);
    terms.dedup_by(|later, first| {
        if later.0 != first.0 {
            return false;
        }

        first.1 += later.1;
        true
    });
    terms.retain(|&(m, c)| m != 0 && c != 0);

    if terms.len() > 12 {
        return thin::minimize(&mut terms, &stop);
    }
    independent(&mut terms, &stop)
}

fn independent(terms: &mut [Term], stop: &impl Fn() -> bool) -> Option<(u64, i64)> {
    let mut basis = Basis {
        row: [0; 64],
        code: [0; 64],
    };

    let mut preferred = 0;

    for (m, c) in terms.iter_mut() {
        *m = basis.insert(*m);

        if m.is_power_of_two() && *c < 0 {
            preferred |= *m;
        }
    }

    if terms
        .iter()
        .all(|&(m, c)| ((m & preferred).count_ones() & 1 != 0) == (c < 0))
    {
        let cost = terms.iter().map(|t| t.1.min(0)).sum();
        return Some((basis.recover(preferred), cost));
    }

    let mut work = 4_000_000;
    let mut choice = 0;
    let mut cost = 0;
    let mut pending = terms;

    for (i, group) in components(pending).into_iter().enumerate() {
        if group.trailing_zeros() as usize != i {
            continue;
        }

        // Partition in place. The selected prefix is no longer
        // needed when the next component is priced.
        let mut map = [0_u64; 64];

        for (k, j) in bits(group).enumerate() {
            map[j] = 1 << k;
        }

        let mut end = 0;

        for k in 0..pending.len() {
            let mask = pending[k].0;

            if mask & group != 0 {
                pending[k].0 = bits(mask).fold(0, |v, j| v | map[j]);
                pending.swap(k, end);
                end += 1;
            }
        }
        let (part, rest) = pending.split_at_mut(end);
        pending = rest;
        let (value, price) = price(group.count_ones(), part, &mut work, stop)?;
        cost += price;

        for j in bits(group) {
            if value & map[j] != 0 {
                choice |= 1 << j;
            }
        }
    }

    Some((basis.recover(choice), cost))
}

#[cfg(test)]
mod tests {
    use super::super::super::random_index;
    use super::*;

    pub(super) fn cost(terms: &[Term], bits: u64) -> i64 {
        terms
            .iter()
            .map(|&(mask, c)| i64::from((mask & bits).count_ones() & 1) * c)
            .sum()
    }

    #[test]
    fn block_transform_matches_exhaustive_inputs_after_a_change_of_basis() {
        let mut draw = random_index(7329761);

        for trial in 0..256 {
            let width = 2 + trial % 10;
            let mut rows = [0; 11];

            for (i, row) in rows[..width].iter_mut().enumerate() {
                // Each original bit has a private pivot and a shared
                // tail. Every low assignment is still attainable.
                *row = 1 << i | ((draw(1 << 16) as u64) << 48);
            }

            let mut terms = Vec::new();

            for _ in 0..4 * width {
                let mask = draw(1 << width) as u64;
                let price = draw(57) as i64 - 28;
                let woven = bits(mask).fold(0, |v, i| v ^ rows[i]);
                terms.push((woven, price));

                if draw(5) == 0 {
                    terms.push((woven, -price));
                }
            }

            let expected = (0..1 << width).map(|x| cost(&terms, x)).min().unwrap();
            let (x, lower) = minimize(terms.clone(), || false).unwrap();
            assert_eq!(lower, expected, "trial {trial}");
            assert_eq!(cost(&terms, x), expected);
        }
    }

    #[test]
    fn dependent_inputs_split_even_if_every_mask_shares_the_high_bit() {
        let mut terms = Vec::new();
        let top = 1 << 63;

        for i in 0..31 {
            let left = top | 1 << (2 * i);
            let right = top | 1 << (2 * i + 1);
            terms.extend([(left, -7), (right, -5), (left ^ right, -8)]);
        }

        let (x, price) = minimize(terms.clone(), || false).unwrap();
        assert_eq!(price, -15 * 31);
        assert_eq!(price, cost(&terms, x));
    }

    #[test]
    fn long_weighted_cycles_match_two_state_dynamic_programming() {
        let mut draw = random_index(412357);

        for n in 19..=64 {
            let mut terms = Vec::new();

            for j in 0..n {
                let v = 1_u64 << j;
                let next = 1_u64 << ((j + 1) % n);
                terms.extend([(v, draw(29) as i64 - 14), (v | next, draw(33) as i64 - 16)]);
            }

            let mut best = i64::MAX;

            for first in 0..=1 {
                let mut dp = [i64::MAX / 2; 2];
                dp[first] = terms[0].1 * first as i64;

                for i in 1..n {
                    let edge = terms[2 * i - 1].1;
                    dp = [
                        dp[0].min(dp[1] + edge),
                        dp[1].min(dp[0] + edge) + terms[2 * i].1,
                    ];
                }
                best = best.min(dp[first].min(dp[1 - first] + terms.last().unwrap().1));
            }

            let (x, v) = minimize(terms.clone(), || false).unwrap();
            assert_eq!(v, best);
            assert_eq!(cost(&terms, x), best);
        }
    }

    #[test]
    fn a_global_charge_on_a_ring_folds_without_a_full_transform() {
        let terms = (0..24)
            .flat_map(|j| [(1 << j, 1), ((1 << j) | (1 << ((j + 1) % 24)), 1)])
            .chain([((1 << 24) - 1, -1)])
            .collect::<Vec<_>>();
        let (x, v) = minimize(terms.clone(), || false).unwrap();
        assert_eq!(v, 0);
        assert_eq!(cost(&terms, x), v);
    }

    #[test]
    fn stop_and_work_limits_do_not_return_a_partial_minimum() {
        let terms = (0..24)
            .flat_map(|j| (0..=j).map(move |k| ((1 << j) | (1 << k), 1)))
            .chain([((1 << 24) - 1, -1)])
            .collect::<Vec<_>>();
        assert!(minimize(terms, || false).is_none());
        let mut terms: Vec<_> = (0..12).map(|j| (1 << j, 1)).collect();
        terms.push(((1 << 12) - 1, -1));

        let visits = std::cell::Cell::new(0);
        let stop = || {
            visits.set(visits.get() + 1);
            visits.get() >= 4
        };
        assert!(minimize(terms, stop).is_none());
        assert_eq!(visits.get(), 4);
    }
}
