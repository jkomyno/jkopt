//! A pair assignment paying the dual bound can use only patterns
//! near each bin minimum. Match those patterns to the jobs first.
//! This is a primal search. Missing a pattern cannot certify a bound.

use super::Costs;

struct Search<'a> {
    cost: &'a Costs,
    price: &'a [i64],
    minimum: [i64; 64],
    available: [u8; 64],
    partners: &'a mut [u64],
    work: usize,
}

fn charge(table: &[i64], price: &[i64], i: usize, j: usize) -> i64 {
    table[i * (price.len() + 1) + j] - price[i] - if i == j { 0 } else { price[j] }
}

impl Search<'_> {
    fn assign(
        &mut self,
        open: u64,
        bins: usize,
        room: i64,
        slots: &mut [usize],
        stop: &impl Fn() -> bool,
    ) -> bool {
        if open == 0 {
            return bins == 0;
        }
        let count = open.count_ones() as usize;
        let n = self.price.len();
        let size = self.cost.profiles.len();

        if self.work < count * size || stop() {
            self.work = 0;
            return false;
        }
        self.work -= count * size;

        // A singleton consumes one of the spare slots. A pair
        // consumes one of the jobs in excess of the remaining bins.
        let allowed = |i: usize| {
            let same = 1_u64 << i;

            if count == bins {
                same
            } else if count == 2 * bins {
                open ^ same
            } else {
                open
            }
        };

        // Branch on the job with the fewest remaining placements.
        let mut jobs = open;
        // Each remaining copy needs a distinct job. A job can only
        // fill a singleton or pair if some open pattern contains it.
        let mut support = [0u64; 64];
        let mut singles = 0u64;
        let mut doubles = 0u64;
        let mut least = u32::MAX;
        let mut first = 0;

        while jobs != 0 {
            let i = jobs.trailing_zeros() as usize;
            jobs &= jobs - 1;
            let mut degree = 0;
            let filter = allowed(i);

            for k in 0..size {
                if self.available[k] != 0 {
                    let visible = self.partners[i * size + k] & filter;
                    degree += visible.count_ones();
                    support[k] |= visible;
                    singles |= visible & (1 << i);
                    doubles |= visible & !(1 << i);
                }
            }
            if degree == 0 {
                return false;
            }

            if degree < least {
                first = i;
                least = degree;
            }
        }

        if (singles.count_ones() as usize) < 2 * bins - count
            || (doubles.count_ones() as usize) < 2 * (count - bins)
        {
            return false;
        }

        if support[..size]
            .iter()
            .zip(&self.available)
            .any(|(&jobs, &need)| jobs.count_ones() < u32::from(need))
        {
            return false;
        }

        for k in 0..size {
            if self.available[k] == 0 {
                continue;
            }
            let mut second = self.partners[first * size + k] & allowed(first);

            while second != 0 {
                let j = second.trailing_zeros() as usize;
                second &= second - 1;
                let penalty =
                    charge(&self.cost.profiles[k].table, self.price, first, j) - self.minimum[k];

                if penalty > room {
                    continue;
                }

                let rest = open & !((1_u64 << first) | (1_u64 << j));
                self.available[k] -= 1;
                let rank = self.available[k] as usize;

                if self.assign(rest, bins - 1, room - penalty, slots, stop) {
                    let index = self
                        .cost
                        .owner
                        .iter()
                        .enumerate()
                        .filter(|&(_, &owner)| owner == k)
                        .nth(rank)
                        .unwrap()
                        .0;
                    slots[2 * index] = first;
                    slots[2 * index + 1] = if first == j { n } else { j };
                    return true;
                }
                self.available[k] += 1;

                if self.work == 0 {
                    return false;
                }
            }
        }
        false
    }
}

pub(super) fn find(
    cost: &Costs,
    price: &[i64],
    room: i64,
    partners: &mut Vec<u64>,
    stop: &impl Fn() -> bool,
) -> Option<[usize; 128]> {
    let n = price.len();
    let size = cost.profiles.len();

    // The masks depend on the prices, but their shape is fixed
    // across all attempts on this assignment.
    partners.clear();
    partners.resize(n * size, 0);
    let mut search = Search {
        cost,
        price,
        minimum: [i64::MAX; 64],
        available: [0; 64],
        partners,
        work: 4_194_304,
    };

    for (k, profile) in cost.profiles.iter().enumerate() {
        if stop() {
            return None;
        }

        search.available[k] = profile.copies as u8;
        let value = |i, j| charge(&profile.table, price, i, j);
        let mut best = i64::MAX;

        for i in 0..n {
            for j in 0..=i {
                best = best.min(value(i, j));
            }
        }
        search.minimum[k] = best;

        for i in 0..n {
            for j in 0..=i {
                if value(i, j) - best <= room {
                    search.partners[i * size + k] |= 1_u64 << j;
                    search.partners[j * size + k] |= 1_u64 << i;
                }
            }
        }
    }

    let mut slots = [n; 128];
    let jobs = u64::MAX >> (64 - n);
    search
        .assign(jobs, cost.owner.len(), room, &mut slots, stop)
        .then_some(slots)
}
