//! Small assignments allow unrestricted bin sizes. For each bin
//! extend the best assignment of a subset by any nonempty complement.
//! Descending masks leave all strict subsets at the previous stage.

use super::{Bin, SCALE};

pub(super) const JOBS: usize = 12;
const INF: i64 = i64::MAX / 2;

// One changed job per step updates every subset charge in linear
// time in the table size. Loads round down and capacity rounds up.
fn costs(bin: &Bin, prices: &mut [i64]) {
    prices.fill(0);
    for r in &bin.resources {
        let cap = (r.capacity * SCALE).ceil() as i64;
        let mut weights = [0; JOBS];
        for (i, &w) in r.weight.iter().enumerate() {
            weights[i] = (w * SCALE) as i64;
        }
        let mut load = 0;
        let mut mask = 0;
        for step in 1..prices.len() {
            let j = step.trailing_zeros() as usize;
            mask ^= 1 << j;
            load += if mask & (1 << j) == 0 {
                -weights[j]
            } else {
                weights[j]
            };
            prices[mask] += (load - cap).max(0);
        }
    }
}

// Twelve jobs and at most eight resources per bin give total cost
// below 12 * 8 * 10^5 * 2^20. Four bits record each destination.
pub(super) fn solve(bins: &[Bin], stop: &impl Fn() -> bool) -> Option<(i64, [u64; JOBS])> {
    let n = bins[0].column.len();
    let size = 1_usize << n;
    let mut states = vec![(INF, 0_u64); size];
    let mut price = vec![0; size];
    states[0] = (0, 0);
    for (b, bin) in bins.iter().enumerate() {
        if stop() {
            return None;
        }
        costs(bin, &mut price);
        let later = bins.len() - b - 1;
        for mask in (0..size).rev() {
            if mask.is_multiple_of(128) && stop() {
                return None;
            }
            let used = mask.count_ones() as usize;
            if used <= b || n - used < later || (later == 0 && used < n) {
                states[mask].0 = INF;
                continue;
            }

            let mut best = INF;
            let mut chosen = 0;
            let mut take = mask;
            while take != 0 {
                let score = states[mask ^ take].0 + price[take];
                if score < best {
                    best = score;
                    chosen = take;
                    if best == 0 {
                        break;
                    }
                }
                take = (take - 1) & mask;
            }
            let mut path = states[mask ^ chosen].1;
            while chosen != 0 {
                let job = chosen.trailing_zeros();
                chosen &= chosen - 1;
                path |= (b as u64) << (4 * job);
            }
            states[mask] = (best, path);
        }
    }
    let (price, path) = states[size - 1];
    let mut assigned = [0; JOBS];
    for j in 0..n {
        let b = (path >> (4 * j)) & 15;
        assigned[b as usize] |= 1_u64 << j;
    }
    (price < INF).then_some((price, assigned))
}

#[cfg(test)]
mod tests {
    use super::super::Resource;
    use super::*;

    #[test]
    fn filling_a_bin_can_require_more_than_two_slots() {
        let bins = [[1., 1., 1., 1., 8.], [8., 8., 8., 8., 1.]]
            .into_iter()
            .enumerate()
            .map(|(i, w)| Bin {
                column: (0..5).collect(),
                resources: vec![Resource {
                    slack: 0,
                    capacity: if i == 0 { 4. } else { 1. },
                    weight: w.to_vec(),
                }],
            })
            .collect::<Vec<_>>();
        let (price, assigned) = solve(&bins, &|| false).unwrap();
        assert_eq!(price, 0);
        assert_eq!(assigned[..2], [15, 16]);
        assert!(solve(&bins, &|| true).is_none());
    }
}
