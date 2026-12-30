//! Bound a sum of unit rewards by counting attainable thresholds.
//! One binary switch setting forces a continuous reward to be
//! nonpositive. Another row restricts the opposite setting.
//! Ignore all other restrictions until checking the maximizing point.

use super::{Incumbent, Problem, candidate, rounding::sum};

// Round each contribution to the threshold slack upward. Multiplying
// by a power of two is exact in this range. At most 24 groups and one
// constant contribute, so every partial sum fits in i64.
fn upper(value: f64) -> Option<i64> {
    let scaled = value * (1_u64 << 44) as f64;
    (scaled.abs() <= (1_u64 << 57) as f64).then(|| scaled.ceil() as i64)
}

struct Search<'a> {
    groups: Vec<&'a [u32]>,
    index: &'a [usize],
    weights: &'a [i64],
    shift: u32,
    requirements: Vec<i16>,
    available: Vec<i16>,
    best: usize,
    selected: Vec<usize>,
    achieved: Vec<bool>,
}

impl Search<'_> {
    // Shifting both operands of v >= -w to their high bits can
    // introduce ties but cannot lose a hit. For the last group, screen
    // every choice at once across rewards. Only potential improvements
    // need a second comparison at the full precision.
    fn finish(&mut self, group: &[u32], path: &[usize], slack: &[i64]) {
        for (high, &v) in self.available.iter_mut().zip(slack) {
            *high = (v >> self.shift) as i16;
        }
        let m = slack.len();

        for (&j, required) in group.iter().zip(self.requirements.chunks_exact(m)) {
            // The input cap limits this sum to 8192 unit rewards.
            let count: u16 = self
                .available
                .iter()
                .zip(required)
                .map(|(a, b)| u16::from(a >= b))
                .sum();

            if count as usize <= self.best {
                continue;
            }

            let start = self.index[j as usize] * m;
            let weights = &self.weights[start..start + m];
            let scores = || slack.iter().zip(weights).map(|(v, w)| v + w >= 0);
            let exact = scores().map(usize::from).sum();

            if exact > self.best {
                self.best = exact;
                self.selected.clear();
                self.selected.extend_from_slice(path);
                self.selected.push(j as usize);
                self.achieved.clear();
                self.achieved.extend(scores());
            }
        }
    }

    fn visit(
        &mut self,
        path: &mut Vec<usize>,
        slack: &mut [i64],
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        let depth = path.len();

        if stop() {
            return None;
        }

        let group = self.groups[depth];

        if depth + 1 == self.groups.len() {
            self.finish(group, path, slack);
            return Some(());
        }

        for &j in group {
            let j = j as usize;
            path.push(j);
            let start = self.index[j] * slack.len();
            let weights = &self.weights[start..start + slack.len()];

            for (v, w) in slack.iter_mut().zip(weights) {
                *v += w;
            }
            self.visit(path, slack, stop)?;

            for (v, w) in slack.iter_mut().zip(weights) {
                *v -= w;
            }

            path.pop();
        }
        Some(())
    }
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();

    if ids.is_empty() || ids.len() == n || n > 8192 || p.constraints().nnz() > 500_000 || stop() {
        return None;
    }

    let vars = p.var_bounds();
    let unit = -p.sense().sign();
    let priced = || p.objective().iter().enumerate().filter(|(_, c)| **c != 0.);
    let mut costs = priced();
    let (first, cost) = costs.next()?;

    if *cost != unit {
        return None;
    }

    // Some inputs price each reward directly. A single price may
    // instead denote their sum, including an unbounded total column.
    let mut total = costs.next().is_none().then_some(first);
    let mut rewards = Vec::new();

    if total.is_none() {
        for (j, &price) in priced() {
            if price != unit || vars.upper()[j] != 1. {
                return None;
            }
            rewards.push(j);
        }
    }

    let mut binary = vec![false; n];

    for &j in ids {
        binary[j] = vars.lower()[j] == 0. && vars.upper()[j] == 1.;
    }

    let rows = p.row_bounds();
    let a = p.constraints();

    // Only group members contribute to a threshold. Number them densely
    // and keep one contiguous row for each of the actual alternatives.
    let mut index = vec![usize::MAX; n];
    let mut choices = 0;
    let mut groups = Vec::new();
    let mut combinations = 1usize;

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, values) = a.row(i);

        if let Some(total) = total
            && rows.lower()[i] == 0.
            && rows.upper()[i] == 0.
            && let Ok(k) = cols.binary_search(&(total as u32))
            && values[k].abs() == 1.
            && rewards.is_empty()
        {
            rewards.reserve(cols.len() - 1);

            for (&j, &v) in cols.iter().zip(values) {
                let j = j as usize;

                if j != total {
                    if v != -values[k] || vars.upper()[j] != 1. {
                        return None;
                    }
                    rewards.push(j);
                }
            }
        } else if rows.lower()[i] == 1.
            && rows.upper()[i] == 1.
            && cols.len() >= 2
            && values.iter().all(|&v| v == 1.)
            && cols
                .iter()
                .all(|&j| binary[j as usize] && index[j as usize] == usize::MAX)
        {
            for &j in cols {
                index[j as usize] = choices;
                choices += 1;
            }
            combinations = combinations.checked_mul(cols.len())?;
            groups.push(cols);
        }
    }

    if rewards.is_empty() && vars.upper()[first] == 1. {
        total = None;
        rewards.push(first);
    }
    let m = rewards.len();

    if m == 0
        || groups.is_empty()
        || groups.len() > 24
        || combinations.checked_mul(m)? > 128_000_000
        || n * m > 2_000_000
    {
        return None;
    }

    let columns = a.transpose();
    let mut gates = Vec::with_capacity(m);
    let mut slack = Vec::with_capacity(m);

    let mut weights = vec![0; choices * m];

    for (k, &reward) in rewards.iter().enumerate() {
        if stop() {
            return None;
        }

        let (gate, enabled) = columns.row(reward).0.iter().find_map(|&r| {
            let i = r as usize;
            let (cols, v) = a.row(i);

            if cols.len() != 2 {
                return None;
            }
            let other = usize::from(cols[0] as usize == reward);
            let j = cols[other] as usize;

            if !binary[j] || v[1 - other] == 0. {
                return None;
            }
            // Orient the row as a*t + b*z <= h, a > 0. For b > 0
            // and h = b, z must be zero to earn a positive reward.
            // For b < 0 and h = 0 it must be one.
            let (b, h) = if v[1 - other] > 0. {
                (v[other], rows.upper()[i])
            } else {
                (-v[other], -rows.lower()[i])
            };

            if b > 0. && h == b {
                Some((j, false))
            } else if b < 0. && h == 0. {
                Some((j, true))
            } else {
                None
            }
        })?;
        gates.push((gate, enabled));

        // Substitute the required bit into a second inequality.
        // Round its remaining capacity up for the optimistic count.
        let (i, factor, rhs, price) = columns.row(gate).0.iter().find_map(|&r| {
            let i = r as usize;
            let (cols, v) = a.row(i);
            let k = cols.binary_search(&(gate as u32)).ok()?;
            let (factor, rhs) = if (v[k] > 0.) == enabled {
                (1., rows.upper()[i])
            } else {
                (-1., -rows.lower()[i])
            };

            (v[k] != 0.
                && rhs.is_finite()
                && cols
                    .iter()
                    .all(|&j| j as usize == gate || index[j as usize] != usize::MAX))
            .then_some((i, factor, rhs, v[k]))
        })?;
        let (cols, values) = a.row(i);
        let rhs = if enabled {
            sum(rhs, -factor * price).1
        } else {
            rhs
        };
        slack.push(upper(rhs)?);

        for (&j, &v) in cols.iter().zip(values) {
            if j as usize != gate {
                weights[index[j as usize] * m + k] = upper(-factor * v)?;
            }
        }
    }

    let depth = groups.len();
    // At most one coefficient per group plus the constant. Every
    // magnitude is at most 2^57 and there are at most 25 terms.
    let max = slack
        .iter()
        .chain(&weights)
        .map(|v| v.unsigned_abs())
        .max()?;

    let size = max * (depth as u64 + 1);
    let shift = (u64::BITS - (i16::BITS - 1)).saturating_sub(size.leading_zeros());
    let last = groups.last()?;
    let requirements = weights[(choices - last.len()) * m..]
        .iter()
        .map(|w| ((-w) >> shift) as i16)
        .collect();

    let mut search = Search {
        groups,
        index: &index,
        weights: &weights,
        shift,
        available: vec![0; m],
        requirements,
        best: 0,
        selected: Vec::with_capacity(depth),
        achieved: Vec::with_capacity(m),
    };
    search.visit(&mut Vec::with_capacity(depth), &mut slack, &stop)?;

    if search.selected.is_empty() || stop() {
        return None;
    }

    let mut x = vec![0.; n];

    for j in search.selected {
        x[j] = 1.;
    }
    for ((reward, (gate, enabled)), hit) in rewards.into_iter().zip(gates).zip(search.achieved) {
        x[reward] = f64::from(hit);
        x[gate] = f64::from(hit == enabled);
    }

    if let Some(j) = total {
        x[j] = search.best as f64;
    } else if priced().map(|(j, _)| x[j]).sum::<f64>() != search.best as f64 {
        return None;
    }

    candidate(p, x, ids, 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    // Two choices out of three alternatives each, with one switch
    // and one continuous reward for each threshold.
    fn instance(weights: &[[f64; 6]], target: f64) -> Problem {
        with_gates(weights, target, 0)
    }

    fn with_gates(weights: &[[f64; 6]], target: f64, flip: u32) -> Problem {
        let m = weights.len();
        let total = 6 + 2 * m;
        let n = total + 1;

        let mut entries = vec![(0, total, -1.)];

        for j in 0..6 {
            entries.push((1 + j / 3, j, 1.));
        }

        let mut lo = vec![0., 1., 1.];
        let mut hi = lo.clone();

        for (i, row) in weights.iter().enumerate() {
            let gate = 6 + i;
            let reward = gate + m;
            let r = lo.len();
            let side = if i % 2 == 0 { 1. } else { -1. };
            let flipped = flip & (1 << i) != 0;
            let coefficient = if flipped { -8. } else { 8. };
            let threshold = if flipped { target - 8. } else { target };

            entries.extend([
                (0, reward, 1.),
                (r, reward, 1.),
                (r, gate, coefficient),
                (r + 1, gate, -coefficient * side),
            ]);

            for (j, &a) in row.iter().enumerate() {
                entries.push((r + 1, j, -side * a));
            }

            lo.extend([
                f64::NEG_INFINITY,
                if side > 0. {
                    f64::NEG_INFINITY
                } else {
                    threshold
                },
            ]);
            hi.extend([
                if flipped { 0. } else { 8. },
                if side > 0. { -threshold } else { f64::INFINITY },
            ]);
        }

        let mut objective = vec![0.; n];
        objective[total] = 1.;

        let mut bounds = vec![1.; n];
        bounds[total] = m as f64;

        Problem::maximize(
            objective,
            Csr::from_triplets(lo.len(), n, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; n], bounds).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn reward_bound_matches_direct_enumeration() {
        let ids: Vec<_> = (0..11).collect();
        let mut seed = 13u32;

        for case in 0..512 {
            let weights: [[f64; 6]; 5] = std::array::from_fn(|_| {
                std::array::from_fn(|_| {
                    seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                    f64::from(seed >> 29) - 3.
                })
            });
            let p = with_gates(&weights, 1., if case < 256 { 0 } else { case % 32 });
            let best = (0..3)
                .flat_map(|i| (3..6).map(move |j| (i, j)))
                .map(|(i, j)| weights.iter().filter(|w| w[i] + w[j] >= 1.).count())
                .max()
                .unwrap();

            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(point.objective, best as f64);
            assert_eq!(point.violation, 0.);

            let direct = direct(p, &ids);
            let priced = solve(&direct, &ids, || false).unwrap();
            assert_eq!(priced.objective, best as f64);
            assert_eq!(priced.violation, 0.);
        }
    }

    fn direct(mut p: Problem, ids: &[usize]) -> Problem {
        let mut lower = p.var_bounds().lower().to_vec();
        let mut upper = p.var_bounds().upper().to_vec();
        *lower.last_mut().unwrap() = f64::NEG_INFINITY;
        *upper.last_mut().unwrap() = f64::INFINITY;
        p.set_var_bounds(Bounds::new(lower, upper).unwrap())
            .unwrap();

        super::super::reduce::project(&p, ids, || false)
            .unwrap()
            .problem
    }

    #[test]
    fn direct_rewards_require_the_same_unit_value_and_upper_bound() {
        let ids = (0..8).collect::<Vec<_>>();
        let mut p = direct(instance(&[[1.; 6]; 2], 1.), &ids);
        let mut costs = p.objective().to_vec();
        costs[9] = 1.0_f64.next_up();
        p.set_objective(costs.clone()).unwrap();
        assert!(solve(&p, &ids, || false).is_none());
        costs[9] = 1.;
        p.set_objective(costs).unwrap();
        let mut upper = p.var_bounds().upper().to_vec();
        upper[8] = 1.0_f64.next_up();
        p.set_var_bounds(Bounds::new(vec![0.; p.num_vars()], upper).unwrap())
            .unwrap();
        assert!(solve(&p, &ids, || false).is_none());
    }

    #[test]
    fn tied_high_bits_do_not_replace_a_better_count() {
        let almost = 1. - 2.0_f64.powi(-37);
        let ids = (0..8).collect::<Vec<_>>();
        let p = instance(
            &[
                [8192., -8192., 1., 0., 0., 0.],
                [0., 0., 0., almost, 1., almost],
            ],
            1.,
        );
        let hit = solve(&p, &ids, || false).unwrap();
        assert_eq!(hit.objective, 2.);
        assert_eq!(hit.x[4], 1.);
        assert_eq!(hit.violation, 0.);
    }

    #[test]
    fn an_optimistic_count_requires_a_matching_witness() {
        let weights = [[0.5; 6]];
        let p = instance(&weights, 1.);
        let ids = [0, 1, 2, 3, 4, 5, 6];
        assert_eq!(solve(&p, &ids, || false).unwrap().objective, 1.);
        let single = direct(p.clone(), &ids);
        assert_eq!(solve(&single, &ids, || false).unwrap().objective, 1.);
        assert!(solve(&p, &ids[..6], || false).is_none());
        assert!(solve(&p, &ids, || true).is_none());
        let p = instance(&weights, 1.0_f64.next_up());
        assert!(solve(&p, &ids, || false).is_none());
    }
}
