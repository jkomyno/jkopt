//! Price shipments with a fixed charge for each lane in use. The two
//! margins constrain the same flow. Side constraints and the objective
//! are checked on the original model before a shipment becomes a hint.

use super::super::{Incumbent, Problem, binary_mask, candidate};
use super::{exact_ratio, gate_bound, small};
use crate::Sense;

mod proof;

pub(in crate::pdlp::milp) use proof::solve as optimize;

struct Lane {
    ends: [usize; 2],
    flow: usize,
    switch: usize,
    rate: f64,
    setup: f64,
    cap: f64,
    // Unit price assuming the largest possible load on this lane.
    unit: f64,
}

impl Lane {
    fn load(&self, left: &[f64]) -> f64 {
        let [u, v] = self.ends;
        left[u].min(left[v])
    }

    fn send(&self, left: &mut [f64], x: &mut [f64]) {
        let [u, v] = self.ends;
        let q = self.load(left);
        x[self.flow] = q;
        left[u] -= q;
        left[v] -= q;
    }
}

// Vogel's approximation, weighting the gap between each endpoint's
// two cheapest rates by the load at stake. Lanes are sorted by rate.
fn allocate(
    lanes: &[Lane],
    left: &mut [f64],
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let mut options = vec![[None; 2]; left.len()];

    while left.iter().any(|&q| q != 0.) {
        if stop() {
            return None;
        }

        options.fill([None; 2]);

        for a in lanes.iter().filter(|a| a.load(left) > 0.) {
            for i in a.ends {
                let choices = &mut options[i];
                let k = usize::from(choices[0].is_some());
                choices[k].get_or_insert(a);
            }
        }

        let (_, lane) = options
            .iter()
            .filter_map(|&[first, second]| {
                let a = first?;
                let penalty = second.map_or(f64::INFINITY, |b| a.load(left) * (b.unit - a.unit));
                Some((penalty, a))
            })
            .max_by(|a, b| {
                a.0.total_cmp(&b.0)
                    .then_with(|| b.1.unit.total_cmp(&a.1.unit))
            })?;
        lane.send(left, x);
    }
    Some(())
}

// Shift shipments around a four-cycle. Each move preserves all margins
// and empties at least one of the two lanes that give up flow.
fn exchange(
    lanes: &[Lane],
    at: &[Option<&Lane>],
    n: usize,
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) {
    let mut active = Vec::new();

    for _ in 0..n {
        if stop() {
            break;
        }

        active.clear();
        active.extend(lanes.iter().filter(|a| x[a.flow] > 0.));

        let mut gain = 0.;
        let mut best = None;

        for (i, &a) in active.iter().enumerate() {
            let [u, v] = a.ends;

            for &b in &active[..i] {
                let [r, s] = b.ends;

                if [r, s].contains(&u) || [r, s].contains(&v) {
                    continue;
                }

                let q = x[a.flow].min(x[b.flow]);
                let saving = |t: &Lane| q * t.rate + if q == x[t.flow] { t.setup } else { 0. };
                let expense = |t: &Lane| q * t.rate + if x[t.flow] == 0. { t.setup } else { 0. };

                for (j, k) in [(r, s), (s, r)] {
                    let (Some(c), Some(d)) = (at[u * n + j], at[v * n + k]) else {
                        continue;
                    };
                    let delta = saving(a) + saving(b) - expense(c) - expense(d);

                    if delta > gain {
                        best = Some((a, b, c, d, q));
                        gain = delta;
                    }
                }
            }
        }

        let Some((a, b, c, d, q)) = best else { break };
        x[a.flow] -= q;
        x[b.flow] -= q;
        x[c.flow] += q;
        x[d.flow] += q;
    }
}

fn read(p: &Problem, ids: &[usize]) -> Option<(Vec<Lane>, Vec<f64>)> {
    let m = p.num_vars();

    if !(4..=4096).contains(&ids.len())
        || !(2 * ids.len()..=3 * ids.len()).contains(&m)
        || p.num_rows() < ids.len() + 4
        || p.num_rows() > 16384
        || p.constraints().nnz() > 131072
        || p.sense() != Sense::Minimize
        || p.var_bounds().lower().iter().any(|&v| v != 0.)
    {
        return None;
    }
    // Each lane needs two distinct margins. Count them before
    // building any per-column tables, even for the greedy trial.
    let rows = p.row_bounds();
    let count = rows
        .lower()
        .iter()
        .zip(rows.upper())
        .filter(|(l, h)| l == h)
        .count();

    if !(2..=128).contains(&count) {
        return None;
    }

    let binary = binary_mask(p.var_bounds(), ids)?;
    let mut amounts = Vec::with_capacity(count);

    let mut ends = vec![[None; 2]; m];

    let mut links = vec![None; m];

    for i in 0..p.num_rows() {
        if rows.lower()[i] == rows.upper()[i] {
            let margin = amounts.len() as u8;
            let (cols, values) = p.constraints().row(i);
            let weight = *values.first()?;
            let amount = exact_ratio(rows.lower()[i], weight)?;

            if amount < 0. || !amount.is_finite() {
                return None;
            }
            amounts.push(amount);

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;

                if binary[j] || a != weight {
                    return None;
                }
                let pair = &mut ends[j];
                let end = usize::from(pair[0].is_some());

                if pair[end].replace(margin).is_some() {
                    return None;
                }
            }
        } else if let Some((flow, switch, cap)) = gate_bound(p, i, |j| binary[j]) {
            links[flow] = Some((switch, cap));
        }
    }

    let mut lanes = Vec::with_capacity(ids.len());

    let mut used = vec![false; m];

    // Fixing a closed lane in presolve can leave its flow without a
    // switch. Leave unlinked flows at zero and check the whole point.
    for (flow, link) in links.into_iter().enumerate() {
        if let Some((switch, cap)) = link {
            let [u, v] = ends[flow];
            let (u, v) = (usize::from(u?), usize::from(v?));
            let (rate, setup) = (p.objective()[flow], p.objective()[switch]);
            // No exchange can exceed either endpoint's total.
            let load = amounts[u].min(amounts[v]);

            if setup < 0. || std::mem::replace(&mut used[switch], true) {
                return None;
            }
            lanes.push(Lane {
                ends: [u, v],
                flow,
                switch,
                rate,
                setup,
                cap: cap.min(load),
                unit: rate + setup / load.max(1.),
            });
        }
    }

    Some((lanes, amounts))
}

pub(in crate::pdlp::milp) fn shipments(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if stop() {
        return None;
    }

    let (mut lanes, amounts) = read(p, ids)?;

    if lanes.len() != ids.len() {
        return None;
    }

    // The greedy exchanges assume no lane-specific limit can bind.
    if amounts.iter().any(|&v| small(v).is_none()) || lanes.iter().any(|a| a.cap < a.load(&amounts))
    {
        return None;
    }
    let n = amounts.len();
    let mut at = vec![None; n * n];
    lanes.sort_by(|a, b| a.unit.total_cmp(&b.unit));

    // Retain the cheapest parallel lane for each potential swap.
    for a in &lanes {
        let [u, v] = a.ends;
        at[u * n + v].get_or_insert(a);
        at[v * n + u].get_or_insert(a);
    }

    let plan = |by_penalty| {
        if stop() {
            return None;
        }

        let mut x = vec![0.; p.num_vars()];
        let mut left = amounts.clone();

        if by_penalty {
            allocate(&lanes, &mut left, &mut x, &stop)?;
        } else {
            for a in &lanes {
                a.send(&mut left, &mut x);
            }

            if left.iter().any(|&q| q != 0.) {
                return None;
            }
        }

        exchange(&lanes, &at, n, &mut x, &stop);

        for a in &lanes {
            if x[a.flow] > 0. {
                x[a.switch] = 1.;
            }
        }
        candidate(p, x, ids, tolerance)
    };

    [false, true]
        .into_iter()
        .filter_map(plan)
        .min_by(|a, b| a.objective.total_cmp(&b.objective))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn shipping(block: bool, cap: f64) -> Problem {
        let mut entries = Vec::new();
        let mut lower = vec![2.; 4];
        let mut upper = lower.clone();

        for j in 0..4 {
            let sign = if j % 2 == 0 { -1. } else { 1. };
            entries.extend([
                (j / 2, j, 1.),
                (2 + j % 2, j, 1.),
                (4 + j, j, sign),
                (4 + j, 4 + j, -sign * cap),
            ]);
            lower.push(if sign > 0. { f64::NEG_INFINITY } else { 0. });
            upper.push(if sign > 0. { 0. } else { f64::INFINITY });
        }

        if block {
            entries.push((8, 5, 1.));
            lower.push(f64::NEG_INFINITY);
            upper.push(0.);
        }

        Problem::minimize(
            vec![0., 1., 1., 25., 1., 1., 1., 1.],
            Csr::from_triplets(lower.len(), 8, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; 8], vec![2., 2., 2., 2., 1., 1., 1., 1.]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn rerouting_releases_both_setup_charges() {
        // Greedy fills the diagonal at cost 52. A swap closes both
        // diagonal lanes and opens the cheaper off-diagonal pair.
        let p = shipping(false, 2.);
        let ids = [6, 4, 5, 7];
        let point = shipments(&p, &ids, 0., || false).unwrap();
        assert_eq!(point.x, [0., 2., 2., 0., 0., 1., 1., 0.]);
        assert_eq!(point.objective, 6.);
        assert_eq!(point.violation, 0.);
        assert!(shipments(&p, &ids, 0., || true).is_none());
    }

    #[test]
    fn a_removed_switch_leaves_its_flow_at_zero() {
        // Three suppliers have one unit each. The first lane has
        // lost its switch in presolve and cannot serve buyer zero.
        let mut entries = Vec::new();

        for j in 0..6 {
            entries.extend([(j / 2, j, 1.), (3 + j % 2, j, 1.)]);

            if j != 0 {
                entries.extend([(4 + j, j, 1.), (4 + j, 5 + j, -1.)]);
            }
        }

        let mut lo = vec![1., 1., 1., 1., 2.];
        let mut hi = lo.clone();
        lo.resize(10, f64::NEG_INFINITY);
        hi.resize(10, 0.);
        let p = Problem::minimize(
            vec![0., 1., 1., 10., 10., 1., 1., 1., 1., 1., 1.],
            Csr::from_triplets(10, 11, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 11], vec![1.; 11]).unwrap(),
        )
        .unwrap();

        let point = shipments(&p, &[6, 7, 8, 9, 10], 0., || false).unwrap();
        assert_eq!(&point.x[..6], &[0., 1., 1., 0., 0., 1.]);
        assert_eq!(point.objective, 6.);
    }

    #[test]
    fn a_side_constraint_can_reject_the_improved_route() {
        let ids = [4, 5, 6, 7];
        assert!(shipments(&shipping(true, 2.), &ids, 1e-8, || false).is_none());
        assert!(shipments(&shipping(false, 1.), &ids, 1e-8, || false).is_none());
    }
}
