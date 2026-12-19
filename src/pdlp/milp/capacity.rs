//! Exact independent binary knapsacks. Work in units of the row gcd and
//! retain one decision bit per item and capacity for reconstruction.

use super::{Incumbent, Problem, binary, candidate};

const CELLS: usize = 8 << 20;
const MAX_CAPACITY: usize = 65535;

struct Item {
    column: usize,
    weight: usize,
    gain: i64,
}

fn fill(items: &[Item], capacity: usize, x: &mut [f64], expired: &impl Fn() -> bool) -> Option<()> {
    let width = capacity + 1;
    let mut best = vec![0_i64; width];

    let mut chosen = vec![0_u64; (width * items.len()).div_ceil(64)];
    let total = items
        .iter()
        .try_fold(0usize, |sum, item| sum.checked_add(item.weight))?;

    let mut suffix = total;
    let mut prefix = 0usize;

    for (i, item) in items.iter().enumerate() {
        if expired() {
            return None;
        }

        // A state at capacity k can contribute to the final answer only
        // if the remaining items could consume capacity - k. Above the
        // prefix weight, every processed item already fits.
        suffix -= item.weight;
        let lo = capacity.saturating_sub(suffix).max(item.weight);
        let hi = (prefix + item.weight).min(capacity);
        let full = best[prefix];
        best[prefix + 1..hi + 1].fill(full);
        prefix = hi;

        // Descending capacity makes the right-hand side the previous
        // item's value, so no solution can use this item twice.
        for k in (lo..=hi).rev() {
            let value = best[k - item.weight] + item.gain;

            if value > best[k] {
                best[k] = value;
                let bit = i * width + k;
                chosen[bit / 64] |= 1 << (bit % 64);
            }
        }
    }

    let mut remaining = capacity;
    let mut prefix = total;

    for (i, item) in items.iter().enumerate().rev() {
        // All gains are positive. Once the budget covers the whole
        // prefix, no decision bits above its total weight are needed.
        remaining = remaining.min(prefix);
        prefix -= item.weight;
        let bit = i * width + remaining;

        if chosen[bit / 64] & (1 << (bit % 64)) != 0 {
            x[item.column] = 1. - x[item.column];
            remaining -= item.weight;
        }
    }
    Some(())
}

pub(super) fn solve(p: &Problem, ids: &[usize], expired: impl Fn() -> bool) -> Option<Incumbent> {
    let a = p.constraints();
    // binary() limits the column count to 2^17. Coefficients through
    // 2^32 keep every activity and profit sum exactly representable.
    let small = |v: f64| v.fract() == 0. && v.abs() <= 4294967296.;

    if p.num_rows() == 0
        || a.nnz() > p.num_vars()
        || !binary(p, ids)
        || !small(p.offset())
        || !p.objective().iter().copied().all(small)
    {
        return None;
    }
    if let Some(point) = crate::pdlp::quota::solve(p, &expired) {
        return candidate(p, point.x, ids, 0.);
    }
    let sign = p.sense().sign();
    let mut x: Vec<_> = p
        .objective()
        .iter()
        .map(|c| f64::from(sign * c < 0.))
        .collect();

    let mut seen = vec![false; x.len()];
    let mut budget = CELLS;
    let mut items = Vec::new();

    for i in 0..p.num_rows() {
        if expired() {
            return None;
        }

        let bounds = p.row_bounds();
        let (side, limit) = match (bounds.lower()[i], bounds.upper()[i]) {
            (f64::NEG_INFINITY, hi) => (1., hi),
            (lo, f64::INFINITY) => (-1., -lo),
            _ => return None,
        };

        if limit.abs() > (1_u64 << 50) as f64 {
            return None;
        }
        let mut capacity = limit.floor() as i64;
        let (js, vs) = a.row(i);
        let mut gcd = 0usize;

        items.clear();

        for (&j, &v) in js.iter().zip(vs) {
            let j = j as usize;

            if std::mem::replace(&mut seen[j], true) || !small(v) {
                return None;
            }
            let weight = (side * v) as i64;

            if weight == 0 {
                continue;
            }
            // Complement a negative item, starting at the minimum load.
            x[j] = f64::from(weight < 0);
            capacity -= weight.min(0);
            let gain = (sign * p.objective()[j] * (2. * x[j] - 1.)) as i64;

            if gain <= 0 {
                continue;
            }

            let weight = usize::try_from(weight.unsigned_abs()).ok()?;
            let mut b = weight;

            while b != 0 {
                (gcd, b) = (b, gcd % b);
            }

            items.push(Item {
                column: j,
                weight,
                gain,
            });
        }
        if capacity < 0 {
            return None;
        }

        if items.is_empty() {
            continue;
        }
        for item in &mut items {
            item.weight /= gcd;
        }

        let capacity = usize::try_from(capacity / (gcd as i64)).ok()?;

        if items.iter().map(|item| item.weight as u64).sum::<u64>() <= capacity as u64 {
            for item in &items {
                x[item.column] = 1. - x[item.column];
            }

            continue;
        }
        if capacity > MAX_CAPACITY {
            return None;
        }
        budget = budget.checked_sub((capacity + 1).checked_mul(items.len())?)?;
        fill(&items, capacity, &mut x, &expired)?;
    }

    candidate(p, x, ids, 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn reachable_interval_reconstructs_the_optimum_at_every_capacity() {
        // In particular, skipping a heavy last item can leave a budget
        // larger than the total weight of the preceding items.
        let items: Vec<_> = [(3, 7), (8, 2), (1, 3), (4, 5), (7, 11), (32, 1)]
            .into_iter()
            .enumerate()
            .map(|(column, (weight, gain))| Item {
                column,
                weight,
                gain,
            })
            .collect();

        for capacity in 0..=55 {
            let mut point = vec![0.; items.len()];
            fill(&items, capacity, &mut point, &|| false).unwrap();
            let score = |mask: usize| {
                let mut weight = 0;
                let mut value = 0;

                for item in &items {
                    if mask & (1 << item.column) != 0 {
                        weight += item.weight;
                        value += item.gain;
                    }
                }
                (weight <= capacity).then_some(value)
            };
            let best = (0..1 << items.len()).filter_map(score).max();
            let selected = point
                .iter()
                .enumerate()
                .fold(0, |mask, (j, &x)| mask | ((x as usize) << j));
            assert_eq!(score(selected), best);
        }
    }

    #[test]
    fn recovers_signed_disjoint_choices_and_a_free_item() {
        // Each row is independent. The negative sign in the second row
        // forces a complement, and a non-integral side rounds inward.
        let rows = Csr::from_triplets(
            2,
            7,
            [
                (0, 0, 8.),
                (0, 1, 6.),
                (0, 2, 6.),
                (1, 3, -10.),
                (1, 4, 8.),
                (1, 5, -6.),
            ],
        )
        .unwrap();

        let bounds = Bounds::new(vec![f64::NEG_INFINITY, -3.5], vec![12.5, f64::INFINITY]).unwrap();
        let costs = [7., 5., 5., 6., -3., 4., 2.];
        let ids = [6, 2, 3, 1, 0, 4, 5];

        for sign in [-1., 1.] {
            let build = if sign < 0. {
                Problem::minimize
            } else {
                Problem::maximize
            };

            let p = build(
                costs.iter().map(|v| sign * v).collect(),
                rows.clone(),
                bounds.clone(),
                Bounds::new(vec![0.; 7], vec![1.; 7]).unwrap(),
            )
            .unwrap()
            .with_offset(5.)
            .unwrap();
            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(point.x, [0., 1., 1., 1., 1., 0., 1.]);
            assert_eq!(point.objective, 5. + 15. * sign);
            assert!(solve(&p, &ids, || true).is_none());
        }
    }

    #[test]
    fn shared_columns_rule_out_independent_optimization() {
        let p = Problem::maximize(
            vec![1.; 4],
            Csr::from_triplets(2, 4, [(0, 0, 1.), (0, 1, 1.), (1, 0, 2.), (1, 2, 1.)]).unwrap(),
            Bounds::at_most(vec![1., 1.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();
        assert!(solve(&p, &[0, 1, 2, 3], || false).is_none());
    }
}
