//! Infer a pooled supply limit by adding rows along stock balances.
//! A negative stock term may be discarded only when canceled by a
//! positive term. Every included delivery has coefficient one.

use super::super::integral::Signs;
use super::{
    Problem, Stage,
    read::{NONE, small},
};

#[derive(Default, Clone, Copy)]
struct Total {
    supply: i64,
    demand: i64,
    missing: bool,
}

pub(super) fn select(
    p: &Problem,
    position: &[usize],
    stages: &mut [Stage],
    integer: &[bool],
    stop: &impl Fn() -> bool,
) -> Option<i64> {
    let n = p.num_vars();
    let cost = p.objective();
    let rows = p.row_bounds();
    let a = p.constraints();
    let is_flow = |j: usize| position[j] != NONE && cost[j] == 0.;
    let mut group = Signs::new(n);

    let mut net = vec![0_i32; n];
    let mut right = Vec::new();

    // Prefer exact balances with both stocks to copies missing the
    // ending inventory. Do not count a delivery in two supply rows.
    for equality in [true, false] {
        for i in 0..p.num_rows() {
            if i.is_multiple_of(256) && stop() {
                return None;
            }
            if (rows.lower()[i] == rows.upper()[i]) != equality {
                continue;
            }
            let (cols, values) = a.row(i);
            let Some(at) = cols.iter().position(|&j| is_flow(j as usize)) else {
                continue;
            };
            let sign = values[at];
            let pivot = cols[at] as usize;

            if net[pivot] != 0 || sign.abs() != 1. {
                continue;
            }
            let Some(rhs) = small(if sign > 0. {
                rows.upper()[i]
            } else {
                -rows.lower()[i]
            }) else {
                continue;
            };

            if !cols.iter().zip(values).all(|(&j, &v)| {
                let j = j as usize;
                !integer[j]
                    && cost[j] == 0.
                    && v.abs() == 1.
                    && (!is_flow(j) || (v == sign && net[j] == 0))
            }) {
                continue;
            }
            for (&j, &v) in cols.iter().zip(values) {
                let j = j as usize;
                net[j] += if v == sign { 1 } else { -1 };
                group.join(pivot, j, false);
            }

            right.push((pivot, rhs));
        }
    }

    if right.is_empty() {
        return Some(0);
    }

    let mut total = vec![Total::default(); n];

    for (j, amount) in right {
        total[group.root(j).0].supply += amount;
    }

    // Only charge periods for which every delivery alternative
    // draws from the same complete pool.
    let mut source = vec![NONE; stages.len()];

    for (j, &v) in net.iter().enumerate() {
        if v < 0 {
            total[group.root(j).0].missing = true;
        }

        if !is_flow(j) {
            continue;
        }
        let key = &mut source[position[j]];
        let pool = group.root(j).0;

        if v != 1 || (*key != NONE && *key != pool) {
            *key = n;
        } else {
            *key = pool;
        }
    }

    for (s, &pool) in stages.iter().zip(&source) {
        if let Some(t) = total.get_mut(pool) {
            t.demand += s.demand;
        }
    }

    let limited = |t: &Total| !t.missing && t.demand > t.supply;

    for (s, &pool) in stages.iter_mut().zip(&source) {
        s.charged = total.get(pool).is_some_and(limited);
    }

    Some(total.iter().filter(|t| limited(t)).map(|t| t.supply).sum())
}
