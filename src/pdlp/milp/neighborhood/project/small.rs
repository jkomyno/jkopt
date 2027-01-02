//! Enumerate independent groups of alternative starts. Keep projected
//! upper bounds and delay prices, then check the resulting lower bound
//! against a feasible plan in the original model.

use super::super::{Incumbent, candidate, owned_group, visit_quotas};
use super::{Elimination, Pricing, Problem, components, update};

// Each substitution uses a unit pivot. Check this limit again on
// every resulting offset and coefficient before reusing it. Even
// 20,000 products of two such integers plus the original side fit
// below 2^53. The resource price calculation has a separate limit.
pub(super) const MAX: f64 = 524_288.;
pub(super) const ENUMERATE: usize = 16_384;

fn small(v: f64) -> bool {
    v.abs() <= MAX && v.fract() == 0.
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let sign = p.sense().sign();

    if ids.len() < 4
        || ids.len() >= p.num_vars()
        || p.num_vars() > 20_000
        || p.num_rows() > 4096
        || p.constraints().nnz() > 1_000_000
        || !small(p.offset())
        || stop()
        || ids.iter().any(|&j| p.objective()[j] != 0.)
        || p.objective()
            .iter()
            .enumerate()
            .any(|(j, &c)| c != 0. && (sign * c != 1. || p.var_bounds().lower()[j] != 0.))
        || !p.objective().iter().any(|&c| c != 0.)
    {
        return None;
    }

    // The exact reader never reorders options. Borrow each sorted
    // input row and defer owning its members until expansion is needed.
    let mut slots = [&[][..]; super::calendar::N];
    let mut rest = Vec::new();
    let mut length = 0;
    let mut covered = 0;
    visit_quotas(p, ids, |count, cols| {
        if count != 1 {
            return None;
        }

        if let Some(slot) = slots.get_mut(length) {
            *slot = cols;
            length += 1;
        } else {
            rest.push(cols);
        }

        covered += cols.len();
        Some(())
    })?;

    let groups = &slots[..length];

    if covered != ids.len() || p.constraints().values().iter().any(|&a| !small(a)) {
        return None;
    }

    for bounds in [p.row_bounds(), p.var_bounds()] {
        if bounds
            .lower()
            .iter()
            .chain(bounds.upper())
            .any(|&v| v.is_finite() && !small(v))
        {
            return None;
        }
    }
    let elimination = Elimination::new(p, ids, true, &stop)?;

    if rest.is_empty()
        && let Some(schedule) = super::calendar::balances::read(p, groups, &elimination, &stop)
    {
        let mut x = vec![0.; p.num_vars()];
        let best = schedule.solve(&mut x, &elimination.rows, &stop)?;
        return checked(p, ids, x, best, &stop);
    }
    let (mut rows, columns) = elimination.expand(p, &stop)?;
    let groups = groups
        .iter()
        .chain(&rest)
        .map(|cols| owned_group(1, cols))
        .collect::<Vec<_>>();
    let prices = Pricing::read(p, &groups, &columns, &rows, &stop)?;
    let parts = components(&groups, &columns, rows.len());
    let mut budget = 1usize << 24;

    let mut x = vec![0_f64; p.num_vars()];

    let mut loads = vec![0.; rows.len()];
    let mut touched = Vec::new();
    let mut current = Vec::new();
    let mut chosen = Vec::new();
    let mut optimum = 0.;

    // Disjoint components add their minimum costs, or share the
    // maximum of their minimum peaks. Early exit abandons the proof.
    for part in parts {
        let count = part
            .iter()
            .fold(1usize, |n, &k| n.saturating_mul(groups[k].1.len()));

        if stop() {
            return None;
        }

        let mut best = f64::INFINITY;
        let cases = if count > ENUMERATE {
            (chosen, best) =
                super::calendar::choose(&part, &groups, &columns, &rows, &prices, &stop)?;
            0
        } else {
            budget = budget.checked_sub(count)?;
            count
        };

        'plans: for mut plan in 0..cases {
            if plan.is_multiple_of(256) && stop() {
                return None;
            }

            for i in touched.drain(..) {
                loads[i] = 0.;
            }

            current.clear();

            let mut cost: f64 = 0.;

            for &k in &part {
                let choices = &groups[k].1;
                let j = choices[plan % choices.len()];
                plan /= choices.len();
                cost = prices.combine(cost, prices.cost[j]);

                if cost >= best {
                    continue 'plans;
                }

                let (rs, vs) = columns.row(j);
                budget = budget.checked_sub(rs.len() + 1)?;

                for (&i, &a) in rs.iter().zip(vs) {
                    let i = i as usize;

                    // Every projected coefficient is nonnegative. More
                    // choices cannot undo an overload in this plan.
                    if loads[i] == 0. {
                        touched.push(i);
                    }
                    loads[i] += a;

                    if loads[i] > rows[i].hi {
                        continue 'plans;
                    }
                }

                current.push(j);
            }
            best = cost;
            chosen.clone_from(&current);

            if best == 0. {
                break;
            }
        }
        if !best.is_finite() {
            return None;
        }
        optimum = prices.combine(optimum, best);

        for (&k, &j) in part.iter().zip(&chosen) {
            x[j] = 1.;
            update(&columns, &mut rows, j, 1.);
            let (y, _) = rows[prices.starts[k]].price?;
            x[y] = x[y].max(prices.cost[j]);
        }
    }

    for row in rows {
        x[row.variable] = row.offset + row.value;
    }

    checked(p, ids, x, optimum, &stop)
}

fn checked(
    p: &Problem,
    ids: &[usize],
    x: Vec<f64>,
    optimum: f64,
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let sign = p.sense().sign();

    if stop() || x.iter().any(|&v| !small(v)) {
        return None;
    }
    let point = candidate(p, x, ids, 0.)?;
    (sign * (point.objective - p.offset()) == optimum && !stop()).then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn shifts(jobs: usize, maximize: bool, peak: bool, forbid: bool, start: f64) -> Problem {
        // Each pair shares one early slot. The possible postponements
        // cost two and three. Jobs in other pairs never overlap.
        let n = jobs * 4 + jobs / 2;
        let m = jobs * 3 + jobs / 2 + 1;
        let mut a = Vec::new();

        let mut lo = vec![0.; m];

        let mut hi = vec![0.; m];

        let mut upper = vec![5.; n];

        let mut cost = vec![0.; n];

        for k in 0..jobs {
            let j = 2 * k;
            let s = jobs * 2 + k;
            let y = jobs * 3 + if peak { 0 } else { k };
            let t = 3 * k;
            let r = jobs * 3 + k / 2;
            upper[j] = 1.;
            upper[j + 1] = 1.;
            cost[y] = if maximize { -1. } else { 1. };
            lo[t] = 1.;
            hi[t] = 1.;
            let sign = if k % 2 == 0 { 1. } else { -1. };
            lo[t + 2] = if sign > 0. { -1. } else { f64::NEG_INFINITY };
            hi[t + 2] = if sign > 0. { f64::INFINITY } else { 1. };
            a.extend([
                (t, j, 1.),
                (t, j + 1, 1.),
                (t + 1, s, 1.),
                (t + 1, j, -1.),
                (t + 1, j + 1, -start - (k % 2) as f64),
                (t + 2, y, sign),
                (t + 2, s, -sign),
                (r, j, 1.),
            ]);

            if k % 2 == 0 {
                let slot = jobs * 4 + k / 2;
                a.push((r, slot, -1.));
                upper[slot] = 1.;
            }
        }
        // An omitted inequality can exclude the cheapest plan.
        a.push((m - 1, 1, 1.));
        hi[m - 1] = if forbid { 0. } else { 1. };
        let build = if maximize {
            Problem::maximize
        } else {
            Problem::minimize
        };

        build(
            cost,
            Csr::from_triplets(m, n, a).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; n], upper).unwrap(),
        )
        .unwrap()
        .with_offset(9.)
        .unwrap()
    }

    #[test]
    fn separate_shifts_share_a_peak_or_add_private_delays() {
        let ids = (0..80).collect::<Vec<_>>();

        for maximize in [false, true] {
            for peak in [false, true] {
                let p = shifts(40, maximize, peak, false, 3.);
                let point = solve(&p, &ids, || false).unwrap();
                let delay = if peak { 2. } else { 40. };
                assert_eq!(point.objective, 9. + p.sense().sign() * delay);
                assert_eq!(point.violation, 0.);
            }
        }
    }

    #[test]
    fn separate_groups_can_outnumber_the_jobs_in_one_calendar() {
        let ids = (0..136).collect::<Vec<_>>();
        let p = shifts(68, false, false, false, 3.);
        let answer = solve(&p, &ids, || false).unwrap();
        assert_eq!(answer.objective, 77.);
        assert_eq!(answer.violation, 0.);
    }

    #[test]
    fn abandon_partial_or_unattainable_bounds() {
        let ids = [0, 1, 2, 3];
        let p = shifts(2, false, false, false, 3.);
        assert!(solve(&p, &ids, || true).is_none());
        assert!(solve(&p, &ids[..3], || false).is_none());

        for v in [2.5, MAX + 1., -2.] {
            assert!(solve(&shifts(2, false, false, false, v), &ids, || false).is_none());
        }

        assert!(solve(&shifts(2, false, false, true, 3.), &ids, || false).is_none());
    }
}
