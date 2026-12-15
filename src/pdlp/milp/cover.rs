//! A nonnegative price on a capacity row pays for all rewards
//! it covers. Pay uncovered rewards individually using their unit
//! bounds. Only the rounded integer certificate affects the search.

use super::Problem;

fn certify(rows: &[Vec<usize>], caps: &[usize], prices: &[f64], profit: &[i64], peak: i64) -> i64 {
    // Capacity sums never exceed the number of entries. With at most
    // 1,000,000 entries, 100,000 rewards and prices up to 10,000, both
    // the cover cost and the deficits fit in i64 at this scale.
    const UNIT: i64 = 1 << 24;
    let mut deficit = profit.iter().map(|v| v * UNIT).collect::<Vec<_>>();
    let mut cost = 0;

    for ((row, &cap), &v) in rows.iter().zip(caps).zip(prices) {
        let weight = (v.clamp(0., peak as f64) * UNIT as f64).round() as i64;
        cost += weight * cap as i64;

        for &j in row {
            deficit[j] -= weight;
        }
    }

    cost += deficit.iter().map(|&d| d.max(0)).sum::<i64>();
    cost / UNIT
}

pub(super) fn upper(
    rows: &[Vec<usize>],
    caps: &[usize],
    profit: &[i64],
    lower: i64,
    step: &mut impl FnMut() -> bool,
) -> i64 {
    let peak = profit.iter().copied().max().unwrap_or(0);
    let mut best = profit.iter().sum::<i64>();
    let n = profit.len();
    let mut count = vec![0; n];

    for row in rows {
        for &j in row {
            count[j] += 1;
        }
    }

    // Charge each column's squared change to its incident rows by
    // Cauchy-Schwarz. A dense row need not slow down all other prices.
    let lips = rows
        .iter()
        .map(|r| r.iter().map(|&j| count[j]).sum::<i32>() as f64)
        .collect::<Vec<_>>();

    if rows.is_empty() {
        return best;
    }
    let mut y = vec![0.; rows.len()];
    let mut prices = y.clone();

    let mut slack = vec![0.; n];
    let base = profit.iter().map(|&v| v as f64).collect::<Vec<_>>();

    // Accelerated projected gradient on the cost of capacity prices
    // plus smoothed positive parts of the singleton deficits.
    let decay = if peak == 1 { 2 } else { 3 };

    for t in 0..2000 {
        if !step() {
            break;
        }

        let mu = 0.4 * peak as f64 / (1. + (t / 100) as f64).powi(decay);

        slack.copy_from_slice(&base);

        for (r, &v) in rows.iter().zip(&y) {
            for &j in r {
                slack[j] -= v;
            }
        }

        for v in &mut slack {
            *v = (*v / mu).clamp(0., 1.);
        }

        for ((((r, v), q), &cap), &scale) in rows
            .iter()
            .zip(&mut y)
            .zip(&mut prices)
            .zip(caps)
            .zip(&lips)
        {
            let b =
                (*v + mu / scale * (r.iter().map(|&i| slack[i]).sum::<f64>() - cap as f64)).max(0.);
            *v = b + (b - *q) * (t as f64 / (t + 3) as f64);
            *q = b;
        }

        if t % 50 == 49 {
            best = best.min(certify(rows, caps, &prices, profit, peak));

            if best <= lower {
                break;
            }
        }
    }

    best
}

// Buy unit demand at the marginal cost of meeting it, ignoring
// capacities. Cheap units can now have negative reduced costs.
// Bound those discounts together with the original rewards.
pub(super) fn demand(p: &Problem, ids: &[usize], step: &mut impl FnMut() -> bool) -> Option<f64> {
    let a = p.constraints();
    let b = p.row_bounds();
    let vars = p.var_bounds();
    let sign = p.sense().sign();

    if p.num_vars() > 100_000
        || p.num_rows() > 100_000
        || a.nnz() > 500_000
        || p.offset().abs() > (1_u64 << 51) as f64
        || p.offset().fract() != 0.
        || !p.objective().iter().any(|v| sign * v < 0.)
        || !p.objective().iter().any(|v| sign * v > 0.)
        || p.objective()
            .iter()
            .any(|v| v.abs() > 10000. || v.fract() != 0.)
        || vars.lower().iter().any(|&l| l < 0.)
    {
        return None;
    }
    let mut binary = vec![false; p.num_vars()];

    for &j in ids {
        binary[j] = vars.upper()[j] <= 1.;
    }

    let mut reduced: Vec<_> = p.objective().iter().map(|v| (v * sign) as i64).collect();
    let mut base = (p.offset() * sign) as i64;

    for i in 0..p.num_rows() {
        let l = b.lower()[i];

        if !(1.0..=10_000.).contains(&l) || l.fract() != 0. {
            continue;
        }

        let (cols, values) = a.row(i);

        if cols.is_empty() || values.iter().any(|&v| v != 1.) {
            continue;
        }

        let mut ceiling = i64::MAX;

        let mut peak = 0;

        for &j in cols {
            let j = j as usize;

            if binary[j] {
                peak = peak.max(reduced[j]);
            } else {
                ceiling = ceiling.min(reduced[j]);
            }
        }
        // Subtract price * (sum x - l). The ceiling keeps every
        // nonbinary reduced cost nonnegative. For equalities the
        // upper side also enters the cover, so start above the
        // largest binary cost and let capacity prices offset it.
        let price = ceiling.min(if b.upper()[i] == l {
            peak + peak / 2
        } else {
            peak
        });

        if price <= 0 {
            continue;
        }
        base += price * l as i64;

        for &j in cols {
            reduced[j as usize] -= price;
        }
    }
    let mut index = vec![usize::MAX; p.num_vars()];
    let mut profit = Vec::new();

    for (j, c) in reduced.into_iter().enumerate() {
        if c < 0 {
            if !binary[j] || c < -10_000 {
                return None;
            }
            index[j] = profit.len();
            profit.push(-c);
        }
    }
    if profit.is_empty() {
        return None;
    }

    // If z <= x, substitute x = z + (x - z). The residual is
    // nonnegative and is binary whenever x is binary. Give z both
    // the reward and the resource consumption of the required x.
    let mut trigger = vec![usize::MAX; p.num_vars()];

    let mut gate = vec![false; p.num_vars()];

    for i in 0..p.num_rows() {
        let (cols, v) = a.row(i);

        if cols.len() != 2 || v[0].abs() != 1. || v[1] != -v[0] {
            continue;
        }
        let k = if b.lower()[i] >= 0. {
            usize::from(v[0] < 0.)
        } else if b.upper()[i] <= 0. {
            usize::from(v[0] > 0.)
        } else {
            continue;
        };

        let x = cols[k] as usize;
        let z = cols[1 - k] as usize;

        if index[z] == usize::MAX || gate[x] || trigger[x] != usize::MAX || trigger[z] != usize::MAX
        {
            continue;
        }
        let credit = profit.get(index[x]).copied().unwrap_or(0);

        if profit[index[z]] + credit <= 10_000 {
            profit[index[z]] += credit;
            gate[z] = true;
            trigger[x] = index[z];
        }
    }

    let mut rows = Vec::new();
    let mut caps = Vec::new();

    for i in 0..p.num_rows() {
        let u = b.upper()[i];
        let (cols, values) = a.row(i);

        if !(0.0..cols.len() as f64).contains(&u) || values.iter().any(|&v| v != 1.) {
            continue;
        }

        // Repeated indices are deliberate. A trigger can consume
        // several seats in one row, one for each required column.
        let row = cols
            .iter()
            .flat_map(|&j| [index[j as usize], trigger[j as usize]])
            .filter(|&k| k != usize::MAX)
            .collect::<Vec<_>>();

        if row.len() > u as usize {
            rows.push(row);
            caps.push(u as usize);
        }
    }

    if rows.is_empty() {
        return None;
    }

    let unit = profit.iter().copied().fold(0, super::integral::gcd);

    for v in &mut profit {
        *v /= unit;
    }

    Some((base - unit * upper(&rows, &caps, &profit, 0, step)) as f64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn capacities_include_required_assignments_and_their_residual_rewards() {
        // Taking either reward requires a seat. Seat zero also has
        // its own discount, which must be counted at most once.
        for flip in [-1., 1.] {
            let a = Csr::from_triplets(
                4,
                5,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 0, 1.),
                    (1, 1, 1.),
                    (2, 0, flip),
                    (2, 3, -flip),
                    (3, 1, -flip),
                    (3, 4, flip),
                ],
            )
            .unwrap();

            let mut lo = vec![2., 0., f64::NEG_INFINITY, f64::NEG_INFINITY];
            let mut hi = vec![f64::INFINITY, 1., f64::INFINITY, f64::INFINITY];
            let k = usize::from(flip < 0.);
            lo[2 + k] = 0.;
            hi[3 - k] = 0.;
            let b = Bounds::new(lo, hi).unwrap();
            let vars = Bounds::new(vec![0.; 5], vec![1., 1., 2., 1., 1.]).unwrap();
            let p = Problem::minimize(vec![6., 10., 10., -2., -6.], a, b, vars).unwrap();
            let ids = [0, 1, 3, 4];
            assert_eq!(demand(&p, &ids, &mut || true), Some(14.));
        }
    }

    #[test]
    fn signed_link_prices_never_exclude_the_enumerated_optimum() {
        let mut seed = 87_u32;
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed >> 16
        };

        for _ in 0..128 {
            let mut entries = Vec::new();
            let mut lo = Vec::new();
            let mut hi = Vec::new();

            for j in 0..4 {
                entries.push((0, j, 1.));
                entries.push((1, j, 1.));
            }

            lo.extend([2., 0.]);
            hi.extend([2., 3.]);

            for i in 2..10 {
                let j = next() as usize % 7;
                let k = (j + 1 + next() as usize % 6) % 7;
                entries.extend([(i, j, 1.), (i, k, -1.)]);
                lo.push(0.);
                hi.push(f64::INFINITY);
            }

            let costs = (0..7)
                .map(|j| {
                    if j < 4 {
                        f64::from(1 + next() % 5)
                    } else {
                        -f64::from(1 + next() % 7)
                    }
                })
                .collect();

            let p = Problem::minimize(
                costs,
                Csr::from_triplets(10, 7, entries).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; 7], vec![1.; 7]).unwrap(),
            )
            .unwrap();

            let ids = [0, 1, 2, 3, 4, 5, 6];

            if let Some(bound) = demand(&p, &ids, &mut || true) {
                for mask in 0..128 {
                    let x = ids.iter().map(|j| f64::from((mask >> j) & 1)).collect();

                    if let Some(point) = super::super::candidate(&p, x, &ids, 0.) {
                        assert!(bound <= point.objective);
                    }
                }
            }
        }
    }

    #[test]
    fn price_demand_and_round_overlapping_discounts_to_their_common_unit() {
        // Two units cost at least 16. Each pair of rewards competes
        // for one slot. The fractional cover costs 1.5 reward units.
        let a = Csr::from_triplets(
            4,
            6,
            [
                (0, 0, 1.),
                (0, 1, 1.),
                (0, 2, 1.),
                (1, 3, 1.),
                (1, 4, 1.),
                (2, 4, 1.),
                (2, 5, 1.),
                (3, 3, 1.),
                (3, 5, 1.),
            ],
        )
        .unwrap();

        let b = Bounds::new(vec![2., 0., 0., 0.], vec![f64::INFINITY, 1.5, 1.5, 1.5]).unwrap();
        let vars = Bounds::new(vec![0.; 6], vec![1., 1., f64::INFINITY, 1., 1., 1.]).unwrap();
        let p = Problem::maximize(vec![-8., -8., -20., 5., 5., 5.], a, b, vars)
            .unwrap()
            .with_offset(3.)
            .unwrap();

        let ids = [0, 1, 3, 4, 5];
        assert_eq!(demand(&p, &ids, &mut || true), Some(8.));
        assert_eq!(demand(&p, &ids, &mut || false), Some(-2.));
        assert_eq!(demand(&p, &ids[..4], &mut || true), None);
    }

    #[test]
    fn partial_weighted_covers_bound_all_feasible_subsets() {
        let mut seed = 17u32;
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed >> 16
        };

        for _ in 0..128 {
            let profit = (0..8)
                .map(|_| 1 + i64::from(next() % 17))
                .collect::<Vec<_>>();

            let rows = (0..6)
                .map(|_| (0..8).filter(|_| next() % 3 != 0).collect::<Vec<_>>())
                .filter(|r| !r.is_empty())
                .collect::<Vec<_>>();
            let caps = rows
                .iter()
                .map(|row| next() as usize % row.len())
                .collect::<Vec<_>>();

            let exact = (0..256)
                .filter(|mask| {
                    rows.iter()
                        .zip(&caps)
                        .all(|(r, &cap)| r.iter().filter(|&&j| mask & (1 << j) != 0).count() <= cap)
                })
                .map(|mask| {
                    profit
                        .iter()
                        .enumerate()
                        .filter(|(j, _)| mask & (1 << j) != 0)
                        .map(|(_, v)| v)
                        .sum::<i64>()
                })
                .max()
                .unwrap();

            let mut steps = next() % 256;
            let bound = upper(&rows, &caps, &profit, 0, &mut || {
                steps = steps.saturating_sub(1);
                steps != 0
            });
            assert!(bound >= exact);
        }
    }

    #[test]
    fn singleton_residuals_complete_partial_and_rounded_covers() {
        let unit_cover =
            |r: &[Vec<usize>], y: &[f64], n| certify(r, &vec![1; r.len()], y, &vec![1; n], 1);

        let rows = vec![vec![0, 1], vec![1, 2], vec![0, 2]];
        assert_eq!(unit_cover(&rows, &[0.5; 3], 3), 1);
        assert_eq!(unit_cover(&rows, &[f64::NAN, -1., 0.], 3), 3);
        assert_eq!(unit_cover(&rows, &[1., 0., 0.], 4), 3);
    }
}
