//! Recover period balances by differencing nested production totals.
//! Each prefix has one new production variable and one distinct inventory.
//! Row order and the order of the columns within a prefix are immaterial.

use super::{Flow, INF, Problem, Stage, gate, small};

pub(super) fn read(p: &Problem, integers: &[usize], expired: impl Fn() -> bool) -> Option<Flow> {
    let n = integers.len();
    let m = p.num_vars();
    let a = p.constraints();
    let vars = p.var_bounds();
    let rows = p.row_bounds();

    if !(2..=1024).contains(&n)
        || !(3 * n..=3 * n + 16).contains(&m)
        || !(2 * n..=3 * n + 16).contains(&p.num_rows())
        || a.nnz() < n * (n + 1) / 2 + 3 * n
        || a.nnz() > n * (n + 1) / 2 + 4 * n + 16 * m + 16
        || p.sense() != crate::Sense::Minimize
        || vars.lower().iter().any(|&v| v != 0.)
    {
        return None;
    }
    let mut binary = vec![false; m];

    for &j in integers {
        if binary[j] || vars.upper()[j] != 1. {
            return None;
        }
        binary[j] = true;
    }

    let mut known = vec![false; m];

    let mut switches = vec![None; m];
    let mut equations = Vec::new();

    for i in 0..p.num_rows() {
        if i.is_multiple_of(32) && expired() {
            return None;
        }

        let (col, val) = a.row(i);

        if rows.lower()[i] == rows.upper()[i] {
            let mut output = None;

            for (&j, &v) in col.iter().zip(val) {
                if v == -1. && output.is_none() {
                    output = Some(j as usize);
                } else {
                    small(v)?;
                }
            }
            equations.push((i, output?));
        } else if val == [1.]
            && rows.lower()[i] <= 0.
            && rows.upper()[i] >= vars.upper()[col[0] as usize]
        {
            continue;
        } else {
            let (x, y, cap) = gate(p, i, &binary)?;

            if known[y] || switches[x].replace((y, cap)).is_some() {
                return None;
            }
            known[y] = true;
        }
    }

    let mut prefixes = vec![None; n];
    let mut bills = Vec::new();

    for (k, (i, s)) in equations.into_iter().enumerate() {
        if k.is_multiple_of(32) && expired() {
            return None;
        }

        if binary[s] || switches[s].is_some() {
            return None;
        }

        let (col, val) = a.row(i);

        if col.len() >= 2
            && col
                .iter()
                .zip(val)
                .all(|(&j, &v)| j as usize == s || (v == 1. && switches[j as usize].is_some()))
        {
            if prefixes.get_mut(col.len() - 2)?.replace((i, s)).is_some() {
                return None;
            }
        } else if rows.lower()[i] == 0. {
            bills.push((i, s));
        } else {
            return None;
        }
    }

    let mut stages = Vec::with_capacity(n);
    let mut previous = 0;
    let mut width = 1;

    for (k, prefix) in prefixes.into_iter().enumerate() {
        if k.is_multiple_of(32) && expired() {
            return None;
        }

        let (i, s) = prefix?;
        let mut added = a
            .row(i)
            .0
            .iter()
            .map(|&j| j as usize)
            .filter(|&j| j != s && !known[j]);
        let x = added.next()?;

        if added.next().is_some() || known[s] {
            return None;
        }
        known[s] = true;
        known[x] = true;
        let (y, cap) = switches[x]?;
        let total = small(rows.lower()[i])?;
        let demand = total.checked_sub(previous)?;
        previous = total;

        // A terminal surplus can be removed from the latest positive
        // production, lowering every subsequent stock by the same amount.
        // Repeat until the surplus is gone. All charges are nonnegative.
        let limit = if stages.len() + 1 == n {
            0
        } else {
            small(vars.upper()[s])?
        };
        width = width.max(limit as usize + 1);
        stages.push(Stage {
            produce: x,
            switch: y,
            stock: Some(s),
            data: [demand, cap, 0, 0, 0, limit],
        });
    }

    if width * n > 4_194_304 || bills.len() != m - 3 * n {
        return None;
    }
    let (prices, totals) = costs(p, bills, known)?;
    let mut maximum = 0_u64;

    for stage in &mut stages {
        let fixed = prices[stage.switch];
        let unit = prices[stage.produce];
        let hold = prices[stage.stock?];
        stage.data[2..5].copy_from_slice(&[fixed, unit, hold]);
        maximum += u64::from(fixed)
            + u64::from(unit) * u64::from(stage.data[1])
            + u64::from(hold) * u64::from(stage.data[5]);

        if maximum >= u64::from(INF) {
            return None;
        }
    }

    Some(Flow {
        stages,
        starts: vec![0, n],
        width,
        totals,
    })
}

type Totals = Vec<(usize, usize)>;

// Expand nonnegative accounting equalities in reverse dependency order.
// A positive effective price on each total bounds every intermediate
// value by the same integer cost limit as the final objective.
fn costs(p: &Problem, mut bills: Totals, mut known: Vec<bool>) -> Option<(Vec<u32>, Totals)> {
    let mut prices = p
        .objective()
        .iter()
        .map(|&v| small(v))
        .collect::<Option<Vec<_>>>()?;

    let mut totals = Vec::with_capacity(bills.len());

    while !bills.is_empty() {
        let k = bills.iter().position(|&(i, s)| {
            p.constraints()
                .row(i)
                .0
                .iter()
                .all(|&j| j as usize == s || known[j as usize])
        })?;
        let (i, s) = bills.swap_remove(k);

        if known[s] || p.var_bounds().upper()[s] != f64::INFINITY {
            return None;
        }
        known[s] = true;
        totals.push((i, s));
    }

    if known.contains(&false) {
        return None;
    }

    for &(i, s) in totals.iter().rev() {
        let rate = prices[s];

        if rate == 0 {
            return None;
        }

        let (col, val) = p.constraints().row(i);

        for (&j, &v) in col.iter().zip(val) {
            let j = j as usize;

            if j != s {
                let next = prices[j].checked_add(small(v)?.checked_mul(rate)?)?;

                if next > 65535 {
                    return None;
                }
                prices[j] = next;
            }
        }
    }
    Some((prices, totals))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn plan(change: &str) -> Problem {
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut row = |l, h, terms: &[(usize, f64)]| {
            for &(j, v) in terms {
                entries.push((lo.len(), j, v));
            }
            lo.push(l);
            hi.push(h);
        };

        let inf = f64::INFINITY;
        let d = if change == "decrease" { 1. } else { 3. };
        let pair = if change == "broken" { 0 } else { 2 };
        row(d, d, &[(pair, 1.), (1, 1.), (7, -1.)]);
        row(-inf, 0., &[(2, 1.), (5, -9.)]);
        row(0., 0., &[(9, 1.), (6, 1.), (7, 1.), (8, 1.), (10, -1.)]);
        row(4., 4., &[(0, 1.), (1, 1.), (2, 1.), (6, -1.)]);
        row(-inf, 0., &[(1, 1.), (4, -9.)]);
        row(2., 2., &[(2, 1.), (8, -1.)]);
        row(0., 0., &[(3, 8.), (4, 8.), (5, 8.), (9, -1.)]);
        row(-inf, 0., &[(0, 1.), (3, -9.)]);
        row(0., if change == "side" { 1. } else { inf }, &[(8, 1.)]);
        let mut upper = vec![4., 4., 4., 1., 1., 1., 4., 4., 4., inf, inf];

        if change == "bill" {
            upper[10] = 8.;
        }

        let mut c = vec![0.; 11];
        c[10] = if change == "negative" { -1. } else { 1. };

        Problem::minimize(
            c,
            Csr::from_triplets(lo.len(), 11, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 11], upper).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn reversed_horizon_recovers_prices_and_terminal_inventory() {
        let p = plan("base");
        let flow = read(&p, &[3, 4, 5], || false).unwrap();
        let table = flow.cpu(|| false).unwrap();
        let mut x = vec![0.; 11];
        assert_eq!(flow.point(&p, &table, &mut x, || false), Some(11));
        assert_eq!(x, [0., 0., 4., 0., 0., 1., 0., 1., 2., 8., 11.]);
        assert!(super::super::candidate(&p, x, &[3, 4, 5], 0.).is_some());
        assert!(flow.cpu(|| true).is_none());
    }

    #[test]
    fn cancellation_during_reconstruction_never_publishes_an_optimum() {
        use super::super::{Device, MilpSolution, MilpStatus};
        use std::{cell::Cell, time::Duration};

        let p = plan("base");
        let ids = [3, 4, 5];
        assert!(read(&p, &ids, || true).is_none());
        let flow = read(&p, &ids, || false).unwrap();
        let table = flow.cpu(|| false).unwrap();

        let mut x = vec![0.; p.num_vars()];
        let visits = Cell::new(0);
        let aborted = flow.point(&p, &table, &mut x, || {
            visits.set(visits.get() + 1);
            visits.get() >= 2
        });
        assert!(aborted.is_none());
        assert_eq!(visits.get(), 2);

        let run = |limit| {
            let mut answer = MilpSolution::presolve(MilpStatus::Infeasible, Duration::ZERO);
            let steps = Cell::new(0);
            flow.solve(&p, &ids, &mut answer, Device::Cpu, || {
                steps.set(steps.get() + 1);
                steps.get() >= limit
            })
            .unwrap();
            (steps.get(), answer)
        };
        let (last, complete) = run(usize::MAX);
        assert_eq!(complete.status, MilpStatus::Optimal);

        for at in 1..=last {
            let (_, limited) = run(at);
            assert_eq!(limited.status, MilpStatus::TimeLimit);
            assert!(limited.incumbent.is_none() && limited.best_bound.is_none());
        }
    }

    #[test]
    fn requires_nested_prefixes_and_unrestricted_totals() {
        for change in ["broken", "decrease", "side", "bill", "negative"] {
            assert!(
                read(&plan(change), &[3, 4, 5], || false).is_none(),
                "{change}"
            );
        }
    }
}
