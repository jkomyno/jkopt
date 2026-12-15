//! Price overlapping cliques, then try to exclude every profit strictly
//! above the incumbent. Interrupted subtrees give no global bound.

use super::{Packing, SCALE, Set};
use std::collections::BTreeSet;

const MAX_PRICE: i64 = 1_000_000 * SCALE;

struct Cliques {
    adjacent: Vec<Vec<bool>>,
    seen: BTreeSet<Vec<usize>>,
}

impl Cliques {
    fn new(sets: &[Set], n: usize) -> Self {
        let mut rows = vec![Vec::new(); n];

        for (j, s) in sets.iter().enumerate() {
            for &r in &s.resources {
                rows[r].push(j);
            }
        }
        let mut adjacent = vec![vec![false; sets.len()]; sets.len()];

        for row in rows {
            for &i in &row {
                for &j in &row {
                    adjacent[i][j] = true;
                }
            }
        }
        Self {
            adjacent,
            seen: BTreeSet::new(),
        }
    }

    // Frequencies only choose which cuts to add. Pairwise conflicts
    // certify that each clique consumes at most one unit.
    fn separate(&mut self, sets: &mut [Set], freq: &[usize], prices: &mut Vec<i64>) {
        let mut active: Vec<_> = (0..sets.len()).filter(|&j| freq[j] > 0).collect();
        active.sort_by_key(|&j| std::cmp::Reverse(freq[j]));
        active.truncate(512);

        let mut cuts = Vec::new();

        for &i in &active {
            let mut clique = vec![i];
            let mut total = freq[i];

            for &j in &active {
                if j != i && clique.iter().all(|&h| self.adjacent[j][h]) {
                    clique.push(j);
                    total += freq[j];

                    if clique.len() == 128 {
                        break;
                    }
                }
            }

            if total > 128 {
                clique.sort_unstable();

                if !self.seen.contains(&clique) {
                    cuts.push((total, clique));
                }
            }
        }

        cuts.sort_unstable_by(|a, b| b.cmp(a));

        for (_, clique) in cuts
            .into_iter()
            .filter(|(_, c)| self.seen.insert(c.clone()))
            .take(40)
        {
            for j in clique {
                sets[j].resources.push(prices.len());
            }
            prices.push(0);
        }
    }
}

#[derive(Default)]
struct Relaxation {
    order: Vec<(i64, usize)>,
    usage: Vec<i64>,
}

impl Relaxation {
    // For at most 4096 original columns and 2560 extra cliques,
    // even the sum of all capped prices fits in 41 bits.
    fn price(
        &mut self,
        sets: &[Set],
        cols: &[usize],
        k: usize,
        prices: &[i64],
        freq: &mut [usize],
    ) -> i64 {
        self.order.clear();

        for &j in cols {
            let set = &sets[j];
            let cost: i64 = set.resources.iter().map(|&r| prices[r]).sum();
            self.order.push((set.profit * SCALE - cost, j));
        }

        if self.order.len() > k {
            self.order.select_nth_unstable_by(k, |a, b| b.cmp(a));
        }

        let mut bound = prices.iter().sum::<i64>();
        self.usage.resize(prices.len(), 0);
        self.usage.fill(0);

        for &(v, j) in self.order.iter().take(k) {
            if v > 0 {
                bound += v;
                freq[j] += 1;

                for &r in &sets[j].resources {
                    self.usage[r] += 1;
                }
            }
        }
        bound
    }
}

pub(super) fn strengthen(
    mut model: Packing,
    n: usize,
    best: i64,
    upper: &mut i64,
    step: &mut impl FnMut() -> bool,
) {
    if n > 4096 || model.limit > 64 || *upper <= best {
        return;
    }

    model.sets.retain(|s| s.profit > 0);
    let sets = &mut model.sets;

    if sets.len() > 2048 || sets.iter().map(|s| s.resources.len()).sum::<usize>() > 50_000 {
        return;
    }

    let mut prices = vec![0; n];

    let mut gradient = vec![0i64; n];

    let mut freq = vec![0; sets.len()];
    let mut graph = Cliques::new(sets, n);
    let mut lp = Relaxation::default();
    let cols: Vec<_> = (0..sets.len()).collect();

    for round in 1..=8192 {
        if !step() {
            return;
        }

        let bound = lp.price(sets, &cols, model.limit, &prices, &mut freq);
        *upper = (*upper).min(bound / SCALE);

        if *upper <= best {
            return;
        }

        gradient.resize(prices.len(), 0);

        let mut norm = 0;

        for ((g, &u), &p) in gradient.iter_mut().zip(&lp.usage).zip(&prices) {
            *g = (*g * 7) / 8 + 16 * (u - 1);

            if p == 0 && *g < 0 {
                *g = 0;
            }
            norm += *g * *g;
        }

        let alpha = 10 * (bound - best * SCALE) / (1 + round / 1024);

        for (p, &g) in prices.iter_mut().zip(&gradient) {
            *p = (*p + (alpha * g) / norm.max(1)).clamp(0, MAX_PRICE);
        }

        if round % 128 == 0 {
            graph.separate(sets, &freq, &mut prices);
            freq.fill(0);
        }
    }

    let mut remaining = 2_000_000usize;

    if exclude(sets, cols, model.limit, best + 1, prices, 0, &mut || {
        remaining = remaining.saturating_sub(1);
        remaining > 0 && step()
    })
    .is_some()
    {
        *upper = best;
    }
}

// Some(()) means no disjoint selection of at most k remaining sets
// reaches goal. Limits and an achievable goal both defer to the MILP.
pub(super) fn exclude(
    sets: &[Set],
    mut cols: Vec<usize>,
    k: usize,
    goal: i64,
    mut prices: Vec<i64>,
    depth: usize,
    step: &mut impl FnMut() -> bool,
) -> Option<()> {
    if goal <= 0 || depth >= 96 {
        return None;
    }

    if k == 0 || cols.is_empty() {
        return Some(());
    }

    let mut used = vec![false; prices.len()];

    for &j in &cols {
        for &r in &sets[j].resources {
            used[r] = true;
        }
    }

    for (p, &present) in prices.iter_mut().zip(&used) {
        if !present {
            *p = 0;
        }
    }

    let mut upper = i64::MAX;
    let mut best_prices = prices.clone();

    let mut freq = vec![0; sets.len()];
    let mut lp = Relaxation::default();

    for round in 0..16 {
        if !step() {
            return None;
        }

        let bound = lp.price(sets, &cols, k, &prices, &mut freq);

        if bound < goal * SCALE {
            return Some(());
        }
        if bound < upper {
            upper = bound;
            best_prices.copy_from_slice(&prices);
        }

        // Forcing a set below the top k displaces at least the
        // (k+1)st surplus. Zero is safe when fewer than k are positive.
        if round % 5 == 0 {
            let cutoff = lp.order.get(k).map_or(0, |v| v.0.max(0));
            cols.clear();

            for &(v, j) in &lp.order {
                if bound + v - cutoff >= goal * SCALE {
                    cols.push(j);
                }
            }
            if cols.is_empty() {
                return Some(());
            }
        }

        let norm: i64 = lp
            .usage
            .iter()
            .zip(&prices)
            .filter(|&(u, p)| *u > 0 || *p > 0)
            .map(|(&u, _)| (u - 1).pow(2))
            .sum();

        if norm == 0 {
            return None;
        }
        let alpha = ((bound - goal * SCALE) / norm / (1 + round / 4)).max(1);

        for (p, &u) in prices.iter_mut().zip(&lp.usage) {
            *p = (*p + alpha * (u - 1)).clamp(0, MAX_PRICE);
        }
    }

    let pick = *cols.iter().max_by_key(|&&j| (freq[j], sets[j].profit))?;
    let mut child = best_prices.clone();

    used.fill(false);

    for &r in &sets[pick].resources {
        used[r] = true;
        child[r] = 0;
    }

    cols.retain(|&j| j != pick);
    let compatible = cols
        .iter()
        .copied()
        .filter(|&j| sets[j].resources.iter().all(|&r| !used[r]))
        .collect();
    exclude(
        sets,
        compatible,
        k - 1,
        goal - sets[pick].profit,
        child,
        depth + 1,
        step,
    )?;

    exclude(sets, cols, k, goal, best_prices, depth + 1, step)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cycle(n: usize) -> Packing {
        Packing {
            sets: (0..n)
                .map(|j| Set {
                    column: n + j,
                    profit: 10,
                    resources: vec![j, (j + 1) % n],
                })
                .collect(),
            limit: n - 1,
        }
    }

    #[test]
    fn interrupted_cycle_subtrees_cannot_certify_the_incumbent() {
        // Five edges have a fractional packing of 2.5 and integral maximum 2.
        for (best, limit) in [(20, 8193), (10, 10000), (20, 10000)] {
            let mut upper = 40;
            let mut count = 0;
            strengthen(cycle(5), 10, best, &mut upper, &mut || {
                count += 1;
                count <= limit
            });
            assert!(upper >= 20);

            if limit == 8193 {
                assert!(upper > 20);
                assert_eq!(count, limit + 1);
            } else if best == 20 {
                assert_eq!(upper, 20);
            }
        }
    }

    #[test]
    fn a_triangle_adds_one_price_for_three_pairwise_conflicts() {
        let mut model = cycle(3);
        let mut prices = vec![0; 6];
        let mut graph = Cliques::new(&model.sets, 6);
        graph.separate(&mut model.sets, &[64; 3], &mut prices);
        assert_eq!(prices.len(), 7);
        assert!(model.sets.iter().all(|s| s.resources.contains(&6)));
        let mut upper = 20;
        strengthen(cycle(3), 6, 10, &mut upper, &mut || true);
        assert_eq!(upper, 10);
    }
}
