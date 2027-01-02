use super::{Model, Outcome, Stock, counts, dominates, trial};
use crate::{Bounds, Csr, Problem};

const DAYS: usize = 3;

fn demand(day: usize) -> [usize; 3] {
    [[7, 5, 3], [10, 4, 6], [14, 8, 6]][day]
}

fn budget(seed: usize, day: usize) -> usize {
    6 + (seed * (1 + day) + 3 * day) % 17
}

// Each class has a purchase, two active ages, two sale columns,
// a setup bit and a shortage. Units retire after the second age.
fn fixture(seed: usize, inverted: bool) -> Problem {
    with_outputs(seed, inverted, [[4, 4], [3, 3]])
}

fn with_outputs(seed: usize, inverted: bool, output: [[usize; 2]; 2]) -> Problem {
    with_first_charge(seed, inverted, output, 1.)
}

fn with_first_charge(seed: usize, inverted: bool, output: [[usize; 2]; 2], first: f64) -> Problem {
    let n = 14 * DAYS + 4;
    let mut cost = vec![0.; n];

    let mut upper = vec![2.; n];
    let mut entries = Vec::new();
    let mut lo = Vec::new();
    let mut hi = Vec::new();
    let mut row = |l, h, terms: Vec<(usize, f64)>| {
        let r = lo.len();
        lo.push(l);
        hi.push(h);
        entries.extend(terms.into_iter().map(|(j, v)| (r, j, v)));
    };

    for t in 0..DAYS {
        let [total, a, b] = demand(t);
        let mut load = Vec::new();
        let mut bill = Vec::new();

        for (g, [fresh, worn]) in output.into_iter().enumerate() {
            let buy = 14 * t + 7 * g;
            let young = buy + 1;
            let old = buy + 2;
            let sale = buy + 3;
            let exit = buy + 4;
            let flag = buy + 5;
            let lack = buy + 6;
            upper[flag] = 1.;
            upper[lack] = if g == 0 { 18. } else { b as f64 };
            cost[lack] = if g == 0 { 3. } else { 1. };
            row(0., 0., vec![(young, 1.), (buy, -1.)]);
            row(f64::NEG_INFINITY, 0., vec![(buy, 1.), (flag, -2.)]);

            if t == 0 {
                row(1., 1., vec![(old, 1.), (sale, 1.)]);
            } else {
                row(0., 0., vec![(old, 1.), (sale, 1.), (young - 14, -1.)]);
                row(0., 0., vec![(old - 14, 1.), (exit, -1.)]);
                bill.push((exit, if inverted { -9. } else { g as f64 - 2. }));
            }

            if t + 1 == DAYS {
                for (i, col) in [young, old].into_iter().enumerate() {
                    let terms = vec![(col, 1.), (14 * DAYS + 2 * g + i, -1.)];
                    row(0., 0., terms.clone());

                    if i == 1 {
                        row(0., 0., terms);
                    }
                }
            }

            let group = vec![(young, fresh as f64), (old, worn as f64), (lack, 1.)];
            load.extend_from_slice(&group);

            if g == 0 {
                row(a as f64, f64::INFINITY, group);
            } else {
                row(f64::NEG_INFINITY, b as f64, group);
            }
            let purchase = if g == 0 { 8. } else { 5. };
            bill.extend([
                (buy, purchase - first),
                (young, first),
                (old, 2.),
                (sale, g as f64 - 4.),
                (flag, 2. - g as f64),
            ]);
        }

        row(total as f64, f64::INFINITY, load);
        row(f64::NEG_INFINITY, budget(seed, t) as f64, bill);
    }

    Problem::minimize(
        cost,
        Csr::from_triplets(lo.len(), n, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; n], upper).unwrap(),
    )
    .unwrap()
}

fn enumerate(
    seed: usize,
    t: usize,
    [a, old_a, b, old_b]: [usize; 4],
    output: [[usize; 2]; 2],
) -> usize {
    if t == DAYS {
        return 0;
    }
    let [total, minimum, maximum] = demand(t);
    let mut best = usize::MAX;

    for sell_a in 0..=a {
        for sell_b in 0..=b {
            let left = a - sell_a;
            let right = b - sell_b;
            let cash = budget(seed, t) + 4 * sell_a + 3 * sell_b + 2 * old_a + old_b;

            for x in 0..=2 {
                for y in 0..=2 {
                    let spend = 8 * x
                        + 5 * y
                        + 2 * (left + right)
                        + 2 * usize::from(x > 0)
                        + usize::from(y > 0);

                    if spend > cash {
                        continue;
                    }

                    let first = output[0][0] * x + output[0][1] * left;
                    let second = output[1][0] * y + output[1][1] * right;
                    let Some(fee) = (second..=maximum)
                        .map(|service| {
                            let missing = minimum
                                .max(total.saturating_sub(service))
                                .saturating_sub(first);
                            3 * missing + service - second
                        })
                        .min()
                    else {
                        continue;
                    };
                    best = best.min(fee + enumerate(seed, t + 1, [x, left, y, right], output));
                }
            }
        }
    }

    best
}

#[test]
fn replacing_a_unit_respects_setup_resale_and_both_demands() {
    let mut positive = 0;

    for output in [[[4, 4], [3, 3]], [[5, 2], [6, 2]], [[2, 6], [1, 4]]] {
        for seed in 0..17 {
            let p = with_outputs(seed, false, output);
            let ids = (0..p.num_vars()).rev().collect::<Vec<_>>();
            let expected = enumerate(seed, 0, [1, 0, 1, 0], output) as f64;
            positive += usize::from(expected > 0.);
            let Some(Outcome::Schedule(point, bound)) = trial(&p, &ids, 1e-9, |_| false, || {})
            else {
                panic!("expected a schedule");
            };
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, expected);
            assert_eq!(bound, expected);
        }
    }
    assert!(positive > 0);
}

#[test]
fn the_purchase_can_pay_any_part_of_first_use() {
    // All three bills charge 8 and 5 for new stock. A first-use
    // charge may exceed maintenance or include a rebate.
    let output = [[4, 4], [3, 3]];

    for seed in 0..17 {
        let expected = enumerate(seed, 0, [1, 0, 1, 0], output) as f64;

        for first in [4.75, 3., -0.5] {
            let p = with_first_charge(seed, false, output, first);
            let ids = (0..p.num_vars()).collect::<Vec<_>>();
            let Some(Outcome::Schedule(point, bound)) = trial(&p, &ids, 1e-9, |_| false, || {})
            else {
                panic!("expected a schedule for seed {seed} and charge {first}");
            };
            assert_eq!(point.violation, 0.);
            assert_eq!((point.objective, bound), (expected, expected));
        }
    }
}

#[test]
fn period_prices_keep_exact_sums_and_round_inexact_sums_down() {
    use crate::scalar::products::product_sum_sign;
    let p = fixture(1, false);
    let ids = (0..p.num_vars()).collect::<Vec<_>>();
    let mut m = Model::read(&p, &ids).unwrap();
    let period = &mut m.periods[0];

    for price in [0.125, 1., 0.1, 0.3, f64::from_bits(3), f64::MAX / 8.] {
        period.classes[0].rate = price;
        period.classes[1].rate = price;

        for prior in [0., 1., 0.1, 2.0_f64.powi(53)] {
            for units in 1..=7 {
                let v = period.charge(7 - units, 0, prior).unwrap();
                assert!(v >= prior && v.is_finite());
                let n = f64::from(units);
                assert!(!product_sum_sign([[prior, 1.], [n, price], [-v, 1.]].into_iter()).is_lt());

                if (price == 0.125 || price == 1.) && (prior == 0. || prior == 1.) {
                    assert_eq!(v, prior + n * price);
                }
            }
        }
    }
}

#[test]
fn required_resales_can_pay_a_negative_opening_budget() {
    // Add three units to the opening stock. They must be resold for
    // four each. Deduct those receipts from the available cash.
    for seed in 0..6 {
        let mut p = fixture(seed, false);
        let mut lo = p.row_bounds().lower().to_vec();
        let mut hi = p.row_bounds().upper().to_vec();
        let mut lower = p.var_bounds().lower().to_vec();
        let mut upper = p.var_bounds().upper().to_vec();
        upper[2] = 1.;
        lower[3] = 3.;
        upper[3] = 4.;

        for r in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(r);

            if let Ok(i) = cols.binary_search(&3) {
                lo[r] += a[i] * 3.;
                hi[r] += a[i] * 3.;
            }
        }
        p.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
        p.set_var_bounds(Bounds::new(lower, upper).unwrap())
            .unwrap();
        let ids = (0..p.num_vars()).collect::<Vec<_>>();
        let expected = enumerate(seed, 0, [1, 0, 1, 0], [[4, 4], [3, 3]]) as f64;
        let Some(Outcome::Schedule(point, bound)) = trial(&p, &ids, 1e-9, |_| false, || {}) else {
            panic!("expected opening credits to be included")
        };
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, expected);
        assert_eq!(bound, expected);
    }
}

#[test]
fn a_new_stock_of_one_is_distinct_from_its_setup_flag() {
    let p = fixture(5, false);
    let mut a = p.constraints().clone();
    assert_eq!(a.row(0).0, &[0, 1]);

    for v in a.row_mut(0).1 {
        *v = -*v;
    }

    let mut upper = p.var_bounds().upper().to_vec();
    upper[1] = 1.;
    let q = Problem::minimize(
        p.objective().to_vec(),
        a,
        p.row_bounds().clone(),
        Bounds::new(p.var_bounds().lower().to_vec(), upper).unwrap(),
    )
    .unwrap();
    let ids = (0..q.num_vars()).collect::<Vec<_>>();
    let model = Model::read(&q, &ids).unwrap();
    let group = &model.periods[0].classes[0];
    assert_eq!(group.active[0], 1);
    assert_eq!(group.setup, Some(5));
}

#[test]
fn a_more_valuable_older_unit_prevents_age_dominance() {
    let p = fixture(3, true);
    let ids = (0..p.num_vars()).collect::<Vec<_>>();
    assert!(Model::read(&p, &ids).is_none());
}

#[test]
fn cancellation_during_one_period_does_not_certify_an_incomplete_search() {
    let p = fixture(2, false);
    let ids = (0..p.num_vars()).collect::<Vec<_>>();
    let probes = std::cell::Cell::new(0);
    let stop = |_| {
        probes.set(probes.get() + 1);
        probes.get() > 1
    };
    assert!(trial(&p, &ids, 1e-8, stop, || panic!("no complete point")).is_none());
    assert!(probes.get() > 1);
}

#[test]
fn cumulative_counts_compare_all_ages_without_carrying_across_classes() {
    let cumulative = |s| counts(s, [true; 2]);
    let mut one = Stock::default();
    let mut two = one;
    one[0][0] = 127;
    two[0][7] = 127;
    assert!(dominates(cumulative(one), cumulative(two)));
    assert!(!dominates(cumulative(two), cumulative(one)));
    // Where a higher output might breach a cap, a younger
    // unit cannot stand in for one of another age.
    assert!(!dominates(counts(one, [false; 2]), counts(two, [false; 2])));
    two[1][0] = 1;
    assert!(!dominates(cumulative(one), cumulative(two)));
}

#[test]
fn retirement_steps_do_not_alias_other_ages_or_the_capped_class() {
    let p = fixture(1, false);
    let ids = (0..p.num_vars()).collect::<Vec<_>>();
    let mut model = Model::read(&p, &ids).unwrap();
    let period = &mut model.periods[1];
    let mut old = super::Label {
        stock: Stock::default(),
        counts: 0,
        cost: 0.,
        parent: 0,
    };

    // Two ages, three and eleven units, and two inventories of
    // the capped class. The second row crosses a page boundary.
    period.classes[0].life = 3;
    old.stock[0][..2].copy_from_slice(&[3, 11]);
    let mut cash = super::Cash::new(period, std::slice::from_ref(&old));
    let mut stock = Stock::default();

    for b in 0..=1 {
        stock[1][1] = b;

        for i in 0..=3 {
            stock[0][1] = i;

            for j in 0..=11 {
                stock[0][2] = j;
                let key = cash.key(&stock).unwrap();
                let entry = cash.entry(&stock, Some(key)).unwrap();
                assert_eq!(*entry, i64::MIN);
                *entry = i64::from(j);

                if j > 0 {
                    let mut sold = stock;
                    sold[0][2] -= 1;
                    let after = key - cash.stride[2];
                    assert_eq!(cash.key(&sold), Some(after));
                    assert_eq!(*cash.entry(&sold, Some(after)).unwrap(), i64::from(j - 1));
                }
            }
        }
    }

    // Too many possible combinations for one row.
    period.classes[0].life = 8;
    old.stock[0][..7].fill(12);
    let mut cash = super::Cash::new(period, &[old]);
    assert!(cash.key(&stock).is_none());
    *cash.entry(&stock, None).unwrap() = 25;
    stock[0][1] -= 1;
    assert_eq!(*cash.entry(&stock, None).unwrap(), i64::MIN);
}

#[test]
fn interruption_keeps_only_a_checked_point_and_a_full_prefix_bound() {
    let mut interrupted = 0;

    for seed in 0..17 {
        let p = fixture(seed, false);
        let ids = (0..p.num_vars()).collect::<Vec<_>>();
        let model = Model::read(&p, &ids).unwrap();
        let calls = std::cell::Cell::new(0);
        let observed = std::cell::Cell::new(false);
        let stop = |incumbent| {
            assert_eq!(incumbent, calls.get() > 0);

            if calls.get() > 0 {
                observed.set(true);
            }
            calls.get() > 0
        };
        let Some(Outcome::Schedule(point, lower)) = super::search(
            &p,
            &ids,
            1e-9,
            &model,
            stop,
            || calls.set(calls.get() + 1),
            1,
        ) else {
            panic!("expected an incumbent");
        };

        let exact = enumerate(seed, 0, [1, 0, 1, 0], [[4, 4], [3, 3]]) as f64;
        assert_eq!(calls.get(), 1);
        assert!(lower <= exact);
        assert!(point.objective >= exact);
        assert_eq!(point.violation, 0.);
        interrupted += usize::from(observed.get() && point.objective > lower);
    }
    assert!(interrupted > 0);
}

#[test]
fn rejected_purchases_still_count_toward_cancellation() {
    let p = fixture(1, false);
    let ids = (0..p.num_vars()).collect::<Vec<_>>();
    let mut model = Model::read(&p, &ids).unwrap();
    let period = &mut model.periods[0];
    period.classes[0].allowance = 0;
    period.classes[0].limit = 0;
    period.minimum = 1;
    let mut frontier = super::Frontier {
        period,
        labels: Vec::new(),
        best: super::Cash::default(),
        work: 16383,
        stop: || true,
    };
    assert!(frontier.buy(0, 0., 0, Stock::default()).is_none());
    assert!(frontier.labels.is_empty());
}

#[test]
fn an_empty_complete_period_proves_infeasibility_but_a_cutoff_does_not() {
    for allowance in [7., 8.] {
        let mut p = fixture(2, false);
        let ids = (0..p.num_vars()).collect::<Vec<_>>();
        let mut upper = p.var_bounds().upper().to_vec();

        // No new first-class stock can survive until the last day.
        upper[14] = 0.;
        upper[28] = 0.;
        upper[28 + 6] = allowance;
        p.set_var_bounds(Bounds::new(vec![0.; p.num_vars()], upper).unwrap())
            .unwrap();

        let probes = std::cell::Cell::new(0);
        let stop = |_| {
            probes.set(probes.get() + 1);
            probes.get() == DAYS
        };
        assert!(trial(&p, &ids, 0., stop, || panic!("incomplete")).is_none());

        let result = crate::solve_milp(&p, &ids, crate::Settings::default(), 1).unwrap();

        if allowance < 8. {
            assert!(matches!(
                trial(&p, &ids, 0., |_| false, || {}),
                Some(Outcome::Infeasible)
            ));
            assert_eq!(result.status, crate::MilpStatus::Infeasible);
            assert_eq!(result.nodes, 0);
            assert!(result.incumbent.is_none());
        } else {
            assert_eq!(result.incumbent.unwrap().violation, 0.);
        }
    }
}

#[test]
fn keep_only_the_opening_credit_that_would_round_the_budget() {
    for width in [1., 2., 9.] {
        selective_credit(width);
    }
}

fn selective_credit(width: f64) {
    // At a zero balance, moving the paid switch costs 3 * 0.1. Of
    // the two opening credits (1 and 9 times that unit), only moving
    // the first alone leaves a representable balance, -2 * 0.1.
    let p = fixture(0, false);
    let mut a = p.constraints().clone();
    let mut hi = p.row_bounds().upper().to_vec();
    let mut lower = p.var_bounds().lower().to_vec();
    let mut upper = p.var_bounds().upper().to_vec();

    for (j, start) in [(3, 1.), (5, 3.), (10, 9.)] {
        lower[j] = start;
        upper[j] = start + if j == 5 { 1. } else { width };
    }

    for (r, side) in hi.iter_mut().enumerate() {
        let (ix, values) = a.row_mut(r);

        if ix.len() > 3 && ix.contains(&5) {
            *side = 0.;

            for (&j, v) in ix.iter().zip(values) {
                if j == 5 {
                    *v = 0.1;
                } else if j == 3 || j == 10 {
                    *v = -0.1;
                }
            }
        }
    }
    let p = Problem::minimize(
        p.objective().to_vec(),
        a,
        Bounds::new(p.row_bounds().lower().to_vec(), hi).unwrap(),
        Bounds::new(lower, upper).unwrap(),
    )
    .unwrap();
    let ids = (0..p.num_vars()).collect::<Vec<_>>();
    let flags = super::orientations(&p, &ids, &|| false)
        .unwrap()
        .map(|q| q.map(|(reverse, _)| reverse))
        .collect::<Vec<_>>();
    assert_eq!(flags[3], Some(false));
    assert_eq!(flags[5], Some(false));
    assert_eq!(flags[10], None);
    assert!(super::orientations(&p, &ids, &|| true).is_none());
}

#[test]
fn reverse_a_setup_without_rounding_the_mandatory_sale_credit() {
    // The setup z = 2 - x and the compulsory sale y appear together
    // in the first budget. The term -0.1 x - 0.2 y <= 0.2 admits the
    // exact reversal, but translating y first would require 3 * 0.2.
    for seed in [2, 6, 9] {
        let p = fixture(seed, false);
        let mut a = p.constraints().clone();
        let mut lo = p.row_bounds().lower().to_vec();
        let mut hi = p.row_bounds().upper().to_vec();
        let mut lower = p.var_bounds().lower().to_vec();
        let mut upper = p.var_bounds().upper().to_vec();
        upper[2] = 1.;
        lower[3] = 1.;
        upper[3] = 3.;
        lower[5] = 1.;
        upper[5] = 2.;

        for r in 0..p.num_rows() {
            let (cols, vs) = a.row_mut(r);

            if cols == [2, 3] {
                lo[r] = 2.;
                hi[r] = 2.;
            } else if cols == [0, 5] {
                vs[1] = 2.;
                hi[r] = 4.;
            } else if cols.contains(&5) {
                hi[r] = 0.2;

                for (&j, v) in cols.iter().zip(vs) {
                    if j == 3 {
                        *v = -0.2;
                    }

                    if j == 5 {
                        *v = -0.1;
                    }
                }
            }
        }

        let p = Problem::minimize(
            p.objective().to_vec(),
            a,
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(lower, upper).unwrap(),
        )
        .unwrap();

        // Even selling all three assets cannot fund a purchase.
        // Class B has to sell. Class A can keep at most one unit.
        let expected = (0..=1)
            .map(|keep| {
                3 * (5 - 4 * keep) + 2 + enumerate(seed, 1, [0, keep, 0, 0], [[4, 4], [3, 3]])
            })
            .min()
            .unwrap();

        let ids = (0..p.num_vars()).collect::<Vec<_>>();
        let r = crate::solve_milp(&p, &ids, crate::Settings::default(), 1).unwrap();
        assert_eq!(r.status, crate::MilpStatus::Optimal);
        assert_eq!(r.best_bound, Some(expected as f64));
        assert_eq!(r.incumbent.unwrap().violation, 0.);
        assert_eq!((r.nodes, r.iterations), (0, 0));
    }
}

#[test]
fn translated_purchases_preserve_the_exact_opening_credit() {
    // A one-ulp increase in sale credit cannot fund a unit of integer
    // spending. On negative coordinates it is the larger coefficient
    // that gives the buyer more credit. Reversing the coordinate
    // change must preserve the purchase range and the stock equation.
    for (seed, sale) in (3..17).flat_map(|seed| [3., -5., -9.].map(|sale| (seed, sale))) {
        let p = fixture(seed, false);
        let mut a = p.constraints().clone();
        let mut lo = p.row_bounds().lower().to_vec();
        let mut hi = p.row_bounds().upper().to_vec();
        let mut lower = p.var_bounds().lower().to_vec();
        let mut upper = p.var_bounds().upper().to_vec();
        lower[0] = -7.;
        upper[0] = -5.;
        upper[2] = 1.;
        lower[3] = sale;
        upper[3] = sale + 2.;

        for r in 0..p.num_rows() {
            let (cols, vs) = a.row_mut(r);

            for (&j, v) in cols.iter().zip(vs) {
                let delta = match j {
                    0 => -7.,
                    3 => sale,
                    _ => continue,
                };
                lo[r] += *v * delta;
                hi[r] += *v * delta;

                if j == 3 && *v < 0. {
                    *v = if sale > 0. {
                        v.next_down()
                    } else {
                        v.next_up()
                    };
                }
            }
        }
        let p = Problem::minimize(
            p.objective().to_vec(),
            a,
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(lower, upper).unwrap(),
        )
        .unwrap();
        let ids = (0..p.num_vars()).rev().collect::<Vec<_>>();

        if sale < 0. {
            let orientation = super::orientations(&p, &ids, &|| false)
                .unwrap()
                .nth(3)
                .unwrap();
            assert!(
                matches!(orientation, Some((false, 1..=127))),
                "seed {seed} sale {sale} {orientation:?}"
            );
        }

        let expected = enumerate(seed, 0, [1, 0, 1, 0], [[4, 4], [3, 3]]) as f64;
        let result = crate::solve_milp(&p, &ids, crate::Settings::default(), 1).unwrap();
        assert_eq!(
            result.status,
            crate::MilpStatus::Optimal,
            "seed {seed} sale {sale} {result:?}"
        );
        assert_eq!(result.nodes, 0);
        assert_eq!(result.best_bound, Some(expected));
        let point = result.incumbent.unwrap();
        assert_eq!(point.x[2] + point.x[3], 1. + sale);
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, expected);
    }
}

#[test]
fn inventory_signs_follow_the_same_flows_in_either_coordinate_system() {
    let source = fixture(3, false);
    let n = source.num_vars();
    let ids = (0..n).collect::<Vec<_>>();
    let mut draw = crate::pdlp::milp::random_index(52451);

    for _ in 0..128 {
        let mut a = source.constraints().clone();

        let mut seen = vec![false; n];

        for &j in a.col_idx() {
            seen[j as usize] = true;
        }

        let reversed = seen
            .into_iter()
            .map(|used| used && draw(2) != 0)
            .collect::<Vec<_>>();

        let mut lo = source.row_bounds().lower().to_vec();
        let mut hi = source.row_bounds().upper().to_vec();

        for r in 0..lo.len() {
            let (cols, vs) = a.row_mut(r);

            for (&j, v) in cols.iter().zip(vs.iter_mut()) {
                if reversed[j as usize] {
                    lo[r] -= *v;
                    hi[r] -= *v;
                    *v = -*v;
                }
            }

            if draw(2) != 0 {
                (lo[r], hi[r]) = (-hi[r], -lo[r]);

                for v in vs {
                    *v = -*v;
                }
            }
        }

        let mut c = source.objective().to_vec();
        let mut offset = 0.;

        for j in 0..n {
            if reversed[j] {
                offset += c[j];
                c[j] = -c[j];
            }
        }

        let p = Problem::minimize(
            c,
            a,
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap()
        .with_offset(offset)
        .unwrap();
        let flags = super::orientations(&p, &ids, &|| false).unwrap();
        assert!(flags.eq(reversed.into_iter().map(|reverse| Some((reverse, 0)))));
    }
}

#[test]
fn visiting_out_of_order_preserves_cash_across_chunks() {
    let mut prices = super::Prices::default();
    let n = 1 << 20;
    prices.extend(n);
    let slot = |i: usize| (i * 193 + 7) % n;

    for i in 0..n {
        let key = slot(i);
        let entry = prices.entry(key);
        assert_eq!(*entry, i64::MIN);
        *entry = i as i64;
    }

    for i in (0..n).rev() {
        assert_eq!(*prices.entry(slot(i)), i as i64);
    }
}

#[test]
fn each_resale_vector_is_reached_once_per_parent_or_dominated() {
    let p = fixture(1, false);
    let ids = (0..p.num_vars()).collect::<Vec<_>>();
    let mut model = Model::read(&p, &ids).unwrap();
    let period = &mut model.periods[0];
    period.classes[0].life = 4;
    let prices = [3, 5, 17];
    period.classes[0].keep[1..4].copy_from_slice(&prices);
    let mut frontier = super::Frontier {
        period,
        labels: Vec::new(),
        best: super::Cash::default(),
        work: 0,
        stop: || false,
    };

    let mut expected = std::collections::HashMap::<Stock, i64>::new();
    let mut draw = crate::pdlp::milp::random_index(152163);

    for parent in 0..96 {
        // With negative cash throughout, the only work is visiting
        // resale vectors. Vary opening cash to exercise dominance
        // by competing parents in several overlapping boxes.
        let counts: [u8; 3] = std::array::from_fn(|_| (1 + draw(5)) as u8);
        let cash = -800 + draw(400) as i64;
        let mut stock = Stock::default();
        stock[0][1..4].copy_from_slice(&counts);

        let before = frontier.work;
        frontier
            .retain(parent, parent as f64, cash, &mut stock, None, 1)
            .unwrap();
        assert_eq!(stock[0][1..4], counts);
        let size = counts
            .map(|x| usize::from(x) + 1)
            .into_iter()
            .product::<usize>();
        assert!(frontier.work - before <= size);

        for mut word in 0..size {
            let mut value = cash;

            for (j, &n) in counts.iter().enumerate() {
                let k = word % (usize::from(n) + 1);
                word /= usize::from(n) + 1;
                stock[0][j + 1] = k as u8;
                value += prices[j] * (i64::from(n) - k as i64);
            }
            let price = expected.entry(stock).or_insert(i64::MIN);
            *price = (*price).max(value);
        }
        assert_eq!(frontier.best.sparse, expected);
    }
}
