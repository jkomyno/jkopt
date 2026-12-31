//! Recover period balances by differencing nested production totals.
//! Each prefix has one new production variable and one distinct inventory.
//! Row order and the order of the columns within a prefix are immaterial.

use super::{Currency, Flow, Gates, Problem, Role, Stage, gates, small};

// Each prefix has one inventory with the opposite sign. Once rows
// are in length order, it must also have exactly one new product.
// Only an equality with zero RHS could be an accounting row, so
// other prefixes need to be read just once, in order.
fn prefix(
    row: (&[u32], &[f64]),
    role: &[Role],
    known: Option<&[bool]>,
) -> Option<(usize, usize, f64)> {
    let (col, val) = row;
    let sign = if role[*col.first()? as usize] == Role::Other {
        -val[0]
    } else {
        val[0]
    };

    if sign.abs() != 1. {
        return None;
    }

    let (mut stock, mut product) = (None, None);

    for (&j, &v) in col.iter().zip(val) {
        let j = j as usize;

        match role[j] {
            Role::Product(..) if v == sign => {
                if known.is_none_or(|used| !used[j]) {
                    if product.is_some() && known.is_some() {
                        return None;
                    }
                    product = Some(j);
                }
            }
            Role::Other if v == -sign && stock.is_none() => stock = Some(j),
            _ => return None,
        }
    }

    Some((stock?, product?, sign))
}

pub(super) fn read(p: &Problem, integers: &[usize], expired: impl Fn() -> bool) -> Option<Flow> {
    let n = integers.len();
    let m = p.num_vars();
    let a = p.constraints();
    let vars = p.var_bounds();
    let rows = p.row_bounds();

    if !(2..=1024).contains(&n)
        || !(3 * n..=3 * n + 16).contains(&m)
        || !(2 * n..=3 * n + 16).contains(&p.num_rows())
        || a.nnz() < n * (n + 1) / 2 + 2 * n
        || a.nnz() > n * (n + 1) / 2 + 4 * n + 16 * m + 16
        || p.sense() != crate::Sense::Minimize
        || vars.lower().iter().any(|&v| v != 0.)
    {
        return None;
    }
    let Gates {
        used: mut known,
        role,
    } = gates(p, integers, &expired)?;

    let mut prefixes = vec![None; n];
    let mut bills = [0; 16];
    let mut size = 0;

    for i in 0..p.num_rows() {
        if i.is_multiple_of(32) && expired() {
            return None;
        }
        if rows.lower()[i] != rows.upper()[i] {
            continue;
        }

        let row = a.row(i);

        if rows.lower()[i] == 0. && size < m - 3 * n && prefix(row, &role, None).is_none() {
            bills[size] = i;
            size += 1;
        } else if prefixes
            .get_mut(row.0.len().checked_sub(2)?)?
            .replace(i as u16)
            .is_some()
        {
            return None;
        }
    }

    let mut stages = Vec::with_capacity(n);
    let mut previous = 0;
    let mut width = 1;

    for (k, index) in prefixes.into_iter().enumerate() {
        if k.is_multiple_of(32) && expired() {
            return None;
        }

        let i = usize::from(index?);
        let (s, x, sign) = prefix(a.row(i), &role, Some(&known))?;
        let total = small(sign * rows.lower()[i])?;

        if known[s] {
            return None;
        }
        known[s] = true;
        known[x] = true;
        let Role::Product(y, cap) = role[x] else {
            return None;
        };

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
            produce: x as u16,
            switch: y,
            stock: Some(s as u16),
            data: [demand, u32::from(cap), 0, 0, 0, limit],
        });
    }

    if width * n > 4_194_304 || size != m - 3 * n {
        return None;
    }

    // The gate map is dead before allocating the expanded bill prices.
    drop(role);

    let mut prices = Currency::new(p)?;
    let totals = if size == 0 {
        prices.costs(&mut stages, p)?;
        Vec::new()
    } else {
        let (rates, totals) = costs(p, &mut bills[..size], known, prices.tick)?;
        prices.path(&mut stages, |j| i64::from(rates[j]))?;
        totals
    };

    if !Flow::fits(&stages) {
        return None;
    }

    Some(Flow {
        prices,
        stages,
        starts: vec![0, n],
        width,
        totals,
    })
}

type Totals = Vec<(usize, usize)>;

// Select the totals in evaluation order. The original columns all
// lie in [0, 65535] in the recovered plan. For each bill, bound its
// largest value and the absolute cost contributed by its direct price.
// Reuse the column-to-bill lookup to expand signed prices afterwards.
fn costs(
    p: &Problem,
    mut bills: &mut [usize],
    mut known: Vec<bool>,
    tick: f64,
) -> Option<(Vec<i32>, Totals)> {
    let mut prices = vec![0i32; p.num_vars()];
    let mut limits = [u64::from(u16::MAX); 17];
    let mut totals = Vec::with_capacity(bills.len());

    while !bills.is_empty() {
        // A bill is ready once only its output is still unknown.
        // Store the position within the row to retain the output sign.
        let (k, pos) = bills.iter().enumerate().find_map(|(k, &i)| {
            let mut unknown = p
                .constraints()
                .row(i)
                .0
                .iter()
                .enumerate()
                .filter(|&(_, &j)| !known[j as usize]);
            let (pos, _) = unknown.next()?;
            unknown.next().is_none().then_some((k, pos))
        })?;

        let i = bills[k];
        let (last, rest) = bills.split_last_mut()?;

        if k < rest.len() {
            rest[k] = *last;
        }
        bills = rest;
        let (cols, values) = p.constraints().row(i);
        let s = cols[pos] as usize;

        if values[pos].abs() != 1. || p.var_bounds().upper()[s] != f64::INFINITY {
            return None;
        }

        let mut upper = 0u64;

        for (&j, &v) in cols.iter().zip(values) {
            if j as usize != s {
                let units = small(-values[pos] * v)?;
                upper = upper.checked_add(
                    u64::from(units).checked_mul(limits[prices[j as usize] as usize])?,
                )?;
            }
        }
        if upper >= 1 << 52 {
            return None;
        }

        known[s] = true;
        totals.push((i, pos));
        prices[s] = totals.len() as i32;
        limits[totals.len()] = upper;
    }

    if known.contains(&false) {
        return None;
    }

    let mut budget = 1u64 << 52;

    for (column, &rate) in prices.iter_mut().zip(p.objective()) {
        let value = (rate / tick) as i32;
        budget = budget
            .checked_sub(u64::from(value.unsigned_abs()).checked_mul(limits[*column as usize])?)?;

        *column = value;
    }
    for &(i, pos) in totals.iter().rev() {
        let (col, val) = p.constraints().row(i);
        let s = col[pos] as usize;
        let sign = -val[pos];
        let rate = prices[s];

        for (&j, &v) in col.iter().zip(val) {
            let j = j as usize;

            if j != s {
                let units = (sign * v) as i32;
                prices[j] = prices[j].checked_add(units.checked_mul(rate)?)?;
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
        signed_plan(change, 0)
    }

    fn signed_plan(change: &str, mask: u32) -> Problem {
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut row = |l: f64, h: f64, terms: &[(usize, f64)]| {
            let reverse = mask & (1 << lo.len()) != 0;

            for &(j, v) in terms {
                entries.push((lo.len(), j, if reverse { -v } else { v }));
            }
            lo.push(if reverse { -h } else { l });
            hi.push(if reverse { -l } else { h });
        };

        let inf = f64::INFINITY;
        let d = if change == "decrease" { 1. } else { 3. };
        let pair = if change == "broken" { 0 } else { 2 };
        let stock = if change == "same-stock" { 8 } else { 7 };
        let weight = if change == "sign" { -1. } else { 1. };
        row(d, d, &[(pair, 1.), (1, weight), (stock, -1.)]);
        row(-inf, 0., &[(2, 1.), (5, -9.)]);
        row(0., 0., &[(9, 1.), (6, 1.), (7, 1.), (8, 1.), (10, -1.)]);
        row(4., 4., &[(0, 1.), (1, 1.), (2, 1.), (6, -1.)]);
        row(-inf, 0., &[(1, 1.), (4, -9.)]);
        row(2., 2., &[(2, 1.), (8, -1.)]);

        let fee = if change == "credit" { -8. } else { 8. };
        let rate = if change == "half" { -2. } else { -1. };
        row(0., 0., &[(3, fee), (4, 8.), (5, 8.), (9, rate)]);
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
    fn bill_rates_check_both_product_and_sum_at_the_price_limit() {
        let mut p = plan("base");

        // Bill 9 charges only setups. Bill 10 also charges a unit
        // holding price, which must still fit in sixteen bits.
        for (bill, rate, fee) in [
            (10, 8191., 7.),
            (10, 8191., 8.),
            (10, 8192., 0.),
            (10, 65535., 0.),
            (10, 65536., 0.),
            (9, 1_048_575., 8.),
            (9, 1_048_575., 9.),
            (9, 1_048_576., 0.),
            (9, 1_048_577., 0.),
        ] {
            let mut prices = vec![0.; 11];
            prices[bill] = rate;
            prices[3] = fee;
            p.set_objective(prices).unwrap();
            let flow = read(&p, &[3, 4, 5], || false);
            let fixed = rate * 8. + fee;

            if fixed > 8_388_608. || bill == 10 && rate > 65535. {
                assert!(flow.is_none());
                continue;
            }

            let flow = flow.unwrap();
            assert_eq!(f64::from(flow.stages[2].data[2]), fixed);
            let table = flow.cpu(|| false).unwrap();
            let mut x = [0.; 11];
            let cost = flow.point(&p, &table, &mut x, || false).unwrap();
            let expected = if bill == 10 { 11. } else { 8. } * rate;
            assert_eq!(f64::from(cost), expected);
            assert_eq!(p.objective_value(&x), expected);
        }
    }

    #[test]
    fn production_and_cost_equations_have_independent_signs() {
        for mask in 0..512 {
            let p = signed_plan("base", mask);
            let flow = read(&p, &[3, 4, 5], || false).unwrap_or_else(|| panic!("mask {mask}"));
            let table = flow.cpu(|| false).unwrap();
            let mut x = vec![0.; 11];
            assert_eq!(flow.point(&p, &table, &mut x, || false), Some(11));
            assert_eq!(x, [0., 0., 4., 0., 0., 1., 0., 1., 2., 8., 11.]);
            assert!(super::super::candidate(&p, x, &[3, 4, 5], 0.).is_some());
        }

        for change in [
            "broken",
            "decrease",
            "side",
            "bill",
            "negative",
            "credit",
            "half",
            "same-stock",
            "sign",
        ] {
            let p = signed_plan(change, u32::MAX);
            assert!(read(&p, &[3, 4, 5], || false).is_none(), "{change}");
        }
    }

    #[test]
    fn signed_prefixes_and_repriced_totals_preserve_the_plan() {
        for mask in 0..512 {
            let p = signed_plan("base", mask);
            // Shift both accounting rows and all three production
            // prefixes. One sign leaves the final bill unpriced.
            let shifted =
                crate::pdlp::milp::units::reprice(&p, |i| [-2.5, 0., 1., 0.125, 0., 3.25, -0.5][i]);

            let ids = [3, 4, 5];
            let flow = read(&shifted, &ids, || false).unwrap_or_else(|| panic!("mask {mask}"));
            let table = flow.cpu(|| false).unwrap();
            let mut x = vec![0.; 11];
            let amount = flow.point(&shifted, &table, &mut x, || false).unwrap();
            assert_eq!(flow.prices.value(i64::from(amount)), 11.);
            assert_eq!(shifted.objective_value(&x), 11.);
            assert_eq!(p.objective_value(&x), 11.);
            assert_eq!(x, [0., 0., 4., 0., 0., 1., 0., 1., 2., 8., 11.]);
            assert!(super::super::candidate(&shifted, x, &ids, 0.).is_some());
        }
    }

    #[test]
    fn reject_discounted_terminal_overproduction_and_unsafe_bills() {
        let p = plan("base");
        let mut shifted = crate::pdlp::milp::units::reprice(&p, |i| -(i as f64) * 0.125);
        let mut c = shifted.objective().to_vec();
        c[6] -= 2.;
        shifted.set_objective(c).unwrap();
        assert!(read(&shifted, &[3, 4, 5], || false).is_none());

        for case in ["credit", "half", "bill", "negative", "broken"] {
            let shifted = crate::pdlp::milp::units::reprice(&plan(case), |i| i as f64 - 2.5);
            assert!(read(&shifted, &[3, 4, 5], || false).is_none(), "{case}");
        }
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
