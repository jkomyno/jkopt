//! Minimum weight cover of small sets of choices. Each demand is a
//! bit mask and at least one of its members must be selected. Bounds,
//! exclusions and forced selections require no per-branch allocation.

use super::super::wide_bits;

pub(in crate::pdlp::milp) const WIDTH: usize = u128::BITS as usize;
pub(in crate::pdlp::milp) const LIMIT: usize = 1024;

struct Search<'a> {
    rows: &'a [u128],
    cost: &'a [u32],
    best: u64,
    selection: u128,
    work: usize,
}

impl Search<'_> {
    fn visit(
        &mut self,
        mut yes: u128,
        no: u128,
        mut bill: u64,
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        if bill >= self.best {
            return Some(());
        }
        self.work = self.work.checked_sub(self.rows.len() + self.cost.len())?;

        if stop() {
            return None;
        }

        // Fix last choices first. Each choice can pay only once,
        // even when it satisfies several of these demands.
        for &row in self.rows {
            if row & yes != 0 {
                continue;
            }
            let free = row & !no;

            if free == 0 {
                return Some(());
            }
            if free.is_power_of_two() {
                yes |= free;
                bill += u64::from(self.cost[free.trailing_zeros() as usize]);

                if bill >= self.best {
                    return Some(());
                }
            }
        }

        // A price charged to a demand consumes that much budget
        // from every remaining way to satisfy it. Both the bill
        // and this lower bound are at most 128 times u32::MAX.
        let mut left = [0; WIDTH];
        left[..self.cost.len()].copy_from_slice(self.cost);

        let mut count = [0u16; WIDTH];
        let mut lower = bill;
        let mut active = 0;

        for &row in self.rows {
            if row & yes != 0 {
                continue;
            }
            let free = row & !no;
            active |= free;
            let price = wide_bits(free).map(|j| left[j]).min()?;
            lower += u64::from(price);

            if lower >= self.best {
                return Some(());
            }

            for j in wide_bits(free) {
                left[j] -= price;
                count[j] += 1;
            }
        }

        let Some(j) =
            wide_bits(active).max_by_key(|&j| (count[j], std::cmp::Reverse(self.cost[j])))
        else {
            self.best = bill;
            self.selection = yes;
            return Some(());
        };

        // Branch on the choice affecting the most demands. Try to
        // omit it first if its cost has not been fully accounted for.
        let bit = 1 << j;
        let first = left[j] == 0;

        for take in [first, !first] {
            if take {
                self.visit(yes | bit, no, bill + u64::from(self.cost[j]), stop)?;
            } else {
                self.visit(yes, no | bit, bill, stop)?;
            }
        }
        Some(())
    }
}

pub(in crate::pdlp::milp) fn minimum(
    cost: &[u32],
    rows: &[u128],
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<u128> {
    if cost.is_empty() || cost.len() > WIDTH || rows.len() > LIMIT {
        return None;
    }
    let full = u128::MAX >> (WIDTH - cost.len());

    if rows.iter().any(|&r| r == 0 || r & !full != 0) {
        return None;
    }
    let mut search = Search {
        cost,
        rows,
        best: u64::MAX,
        selection: 0,
        work: *work,
    };
    search.visit(0, 0, 0, stop)?;
    *work = search.work;

    Some(search.selection)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weighted_masks_agree_with_every_subset_on_small_covers() {
        let mut seed = 17u32;
        let mut draw = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed >> 8
        };

        for n in 2..=10 {
            let full = (1 << n) - 1;

            for _ in 0..24 {
                let cost: Vec<_> = (0..n).map(|_| draw() % 23).collect();
                let rows: Vec<_> = (0..15)
                    .map(|_| (u128::from(draw()) & full).max(1))
                    .collect();

                let price = |mask| wide_bits(mask).map(|j| cost[j]).sum::<u32>();
                let feasible = |mask: &u128| rows.iter().all(|r| r & mask != 0);
                let opt = (0..=full).filter(feasible).map(price).min().unwrap();
                let x = minimum(&cost, &rows, &mut (1 << 20), &|| false).unwrap();
                assert!(feasible(&x));
                assert_eq!(price(x), opt);
            }
        }
    }

    #[test]
    fn forced_purchases_cross_word_boundaries_and_partial_searches_defer() {
        let cost = [u32::MAX; WIDTH];
        let top = 1 << 127;
        let rows = [1, top | 1, top, (1 << 63) | (1 << 64)];
        let mut budget = cost.len();
        assert_eq!(minimum(&cost, &[], &mut budget, &|| false), Some(0));
        assert_eq!(budget, 0);
        assert!(minimum(&cost, &rows, &mut budget, &|| false).is_none());
        let x = minimum(&cost, &rows, &mut (1 << 20), &|| false).unwrap();
        assert_eq!(x.count_ones(), 3);
        assert!(rows.iter().all(|r| r & x != 0));
        assert!(minimum(&cost, &rows, &mut (1 << 20), &|| true).is_none());
        assert!(minimum(&cost[..9], &rows, &mut (1 << 20), &|| false).is_none());
        assert!(minimum(&cost, &[0], &mut (1 << 20), &|| false).is_none());
    }
}
