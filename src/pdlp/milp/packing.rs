//! Meet in the middle for binary packing with a weighted unused-capacity
//! objective. Each equality has one nonnegative unit slack of its own.

pub(super) mod balance;

use super::{Incumbent, Problem, candidate};

const ROWS: usize = 8;

#[derive(Clone, Copy, Default)]
struct Subset {
    mask: u32,
    used: [u16; ROWS],
    profit: u64,
}

impl Subset {
    // Every entry of self fits on its own. Unused rows are zero,
    // so the compiler can compare all eight capacities together.
    fn fits(&self, other: &Self, capacity: &[u16; ROWS]) -> bool {
        let mut fits = true;

        for ((used, add), &limit) in self.used.into_iter().zip(other.used).zip(capacity) {
            fits &= add <= limit - used;
        }
        fits
    }
}

fn enumerate(
    items: &[Subset],
    capacity: &[u16; ROWS],
    expired: &impl Fn() -> bool,
) -> Option<Vec<Subset>> {
    let mut list = Vec::with_capacity(1 << items.len());
    list.push(Subset::default());

    for item in items {
        if expired() {
            return None;
        }

        for k in 0..list.len() {
            let mut sum = list[k];

            if !sum.fits(item, capacity) {
                continue;
            }

            for (a, b) in sum.used.iter_mut().zip(item.used) {
                *a += b;
            }

            sum.mask |= item.mask;
            sum.profit += item.profit;
            list.push(sum);
        }
    }

    Some(list)
}

fn weight(v: f64) -> Option<u16> {
    (v.fract() == 0. && (0.0..=65535.).contains(&v)).then_some(v as u16)
}

pub(super) fn solve(
    problem: &Problem,
    integers: &[usize],
    expired: impl Fn() -> bool,
) -> Option<Incumbent> {
    let m = problem.num_rows();
    let n = integers.len();
    let vars = problem.var_bounds();
    let rows = problem.row_bounds();

    if !(1..=ROWS).contains(&m)
        || !(1..=32).contains(&n)
        || problem.num_vars() != m + n
        || problem.sense() != crate::Sense::Minimize
        || vars.lower().iter().any(|&v| v != 0.)
    {
        return None;
    }
    let mut index = vec![None; n + m];

    let mut items = vec![Subset::default(); n];

    for (k, &j) in integers.iter().enumerate() {
        if index[j].replace(k).is_some() || vars.upper()[j] != 1. || problem.objective()[j] != 0. {
            return None;
        }
        items[k].mask = 1 << k;
    }

    let mut capacity = [0; ROWS];
    let mut slack = Vec::with_capacity(m);
    let mut ceiling = 0_u64;

    for i in 0..m {
        if rows.lower()[i] != rows.upper()[i] {
            return None;
        }
        capacity[i] = weight(rows.lower()[i])?;
        let (cols, values) = problem.constraints().row(i);
        let mut free = None;

        for (&j, &v) in cols.iter().zip(values) {
            let j = j as usize;

            if let Some(k) = index[j] {
                items[k].used[i] = weight(v)?;
            } else if v != 1.
                || free.replace(j).is_some()
                || slack.contains(&j)
                || vars.upper()[j] < rows.upper()[i]
            {
                return None;
            }
        }
        let j = free?;
        slack.push(j);
        let price = u64::from(weight(problem.objective()[j])?);
        ceiling += price * u64::from(capacity[i]);

        for item in &mut items {
            item.profit += price * u64::from(item.used[i]);
        }
    }

    let (a, b) = items.split_at(n / 2);
    let left = enumerate(a, &capacity, &expired)?;
    let mut right = enumerate(b, &capacity, &expired)?;
    right.sort_unstable_by_key(|r| core::cmp::Reverse(r.profit));
    let mut best = 0;
    let mut mask = 0;
    let mut work = 0;

    for (k, l) in left.iter().enumerate() {
        if k % 256 == 0 && expired() {
            return None;
        }

        // A feasible pair cannot consume more than the weighted capacity.
        // Sorted profits also let us stop at the first compatible subset.
        let start = right.partition_point(|r| l.profit + r.profit > ceiling);

        for r in &right[start..] {
            if l.profit + r.profit <= best {
                break;
            }

            work += 1;

            if work > 4_000_000 {
                return None;
            }

            if l.fits(r, &capacity) {
                best = l.profit + r.profit;
                mask = l.mask | r.mask;
                break;
            }
        }

        if best == ceiling {
            break;
        }
    }

    let mut x = vec![0.; m + n];

    for (k, &j) in integers.iter().enumerate() {
        x[j] = f64::from((mask >> k) & 1);
    }
    for (i, &j) in slack.iter().enumerate() {
        x[j] = rows.upper()[i] - problem.constraints().row_dot(i, &x);
    }
    let point = candidate(problem, x, integers, 0.)?;
    (point.objective == problem.offset() + (ceiling - best) as f64).then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn both_halves_fit_separately_but_overflow_the_last_row_together() {
        let cap = f64::from(u16::MAX);

        for m in 1..=ROWS {
            let mut entries = Vec::new();

            for i in 0..m {
                entries.push((i, i + 2, 1.));
                entries.push((i, 0, if i + 1 == m { cap } else { 1. }));
                entries.push((i, 1, 1.));
            }
            let mut prices = vec![1.; m + 2];
            prices[0..2].fill(0.);
            let mut upper = vec![cap; m + 2];
            upper[0..2].fill(1.);
            let problem = Problem::minimize(
                prices,
                Csr::from_triplets(m, m + 2, entries).unwrap(),
                Bounds::equal_to(vec![cap; m]).unwrap(),
                Bounds::new(vec![0.; m + 2], upper).unwrap(),
            )
            .unwrap();

            for ids in [[0, 1], [1, 0]] {
                let point = solve(&problem, &ids, || false).unwrap();
                assert_eq!(&point.x[..2], &[1., 0.]);
                assert_eq!(point.objective, (m - 1) as f64 * (cap - 1.));
            }
        }
    }
}
