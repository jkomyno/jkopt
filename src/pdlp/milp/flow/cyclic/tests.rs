use super::*;
use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

// Both periods draw from the same supplier. Buying the entire unit in
// period two covers the first half-unit of demand after wraparound.
fn example(billed: bool, maximize: bool) -> Problem {
    scaled_bill(billed, maximize, 1.)
}

fn scaled_bill(billed: bool, maximize: bool, unit: f64) -> Problem {
    let mut terms = vec![
        (0, 0, 1.),
        (0, 2, 1.),
        (0, 3, -1.),
        (1, 1, -1.),
        (1, 3, -1.),
        (1, 2, 1.),
        (2, 0, 1.),
        (2, 2, 1.),
        (3, 1, 1.),
        (3, 3, 1.),
        (4, 0, 1.),
        (4, 4, -1.),
        (5, 1, -1.),
        (5, 5, 1.),
        (6, 0, 1.),
        (6, 1, 1.),
        (6, 6, -1.),
        (7, 1, 1.),
        (7, 5, -2.),
    ];

    let z = f64::NEG_INFINITY;
    let mut lower = vec![0.5, -0.5, z, z, z, 0., z, z];
    let mut upper = vec![0.5, -0.5, 1., 1., 0., f64::INFINITY, 0., 0.];
    let mut costs = vec![6., 2., 0., 0., 1., 1., 7.];

    if billed {
        for (j, a) in costs.iter_mut().enumerate() {
            if *a != 0. {
                terms.push((8, j, unit * std::mem::take(a)));
            }
        }
        terms.push((8, 7, -unit));
        lower.push(0.);
        upper.push(0.);
        costs.push(1.);
    }
    let n = costs.len();
    let mut hi = vec![f64::INFINITY; n];
    hi[4..7].fill(1.);
    let vars = Bounds::new(vec![0.; n], hi).unwrap();
    let rows = Bounds::new(lower, upper).unwrap();
    let a = Csr::from_triplets(rows.len(), n, terms).unwrap();

    if maximize {
        Problem::maximize(costs.into_iter().map(|x| -x).collect(), a, rows, vars)
    } else {
        Problem::minimize(costs, a, rows, vars)
    }
    .unwrap()
    .with_offset(0.125)
    .unwrap()
}

#[test]
fn charge_shared_and_repeated_gates_once() {
    for billed in [false, true] {
        for maximize in [false, true] {
            let p = example(billed, maximize);
            let result = solve_milp(&p, &[6, 4, 5], Settings::default(), 1).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(result.nodes, 0);
            assert_eq!(
                result.best_bound,
                Some(if maximize { -9.875 } else { 10.125 })
            );
            let point = result.incumbent.unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(&point.x[..7], &[0., 1., 0.5, 0., 0., 1., 1.]);
        }
    }
}

#[test]
fn rescaled_bill_and_direct_prices_can_share_an_order() {
    for maximize in [false, true] {
        for unit in [-3., 0.125, 1., 5., 8.] {
            let p = scaled_bill(true, maximize, unit);

            for weight in [-2., 0., 1., 4.] {
                let trial =
                    crate::pdlp::milp::units::reprice(&p, |i| if i == 8 { weight } else { -1. });
                let solved = solve(&trial, &[4, 5, 6], 1e-8, || false).unwrap();
                assert_eq!(solved.x[7], 10.);
                assert_eq!(solved.violation, 0.);
                assert_eq!(solved.objective, p.objective_value(&solved.x));
                assert_eq!(solved.objective, if maximize { -9.875 } else { 10.125 });
            }
        }
    }
}

#[test]
fn cancel_a_bill_denominator_before_pricing_either_sense() {
    for maximize in [false, true] {
        let p = example(true, maximize);

        for unit in [-7., -3., 3., 5., 7.] {
            let mut a = p.constraints().clone();
            let (cols, terms) = a.row_mut(8);
            assert_eq!(cols.last(), Some(&7));
            *terms.last_mut().unwrap() = -unit;
            let mut q = p.with_linear_rows(a, p.row_bounds().clone()).unwrap();
            let mut c = p.objective().to_vec();
            c[7] *= unit;
            q.set_objective(c.clone()).unwrap();

            if unit < 0. {
                q.set_var_interval(7, f64::NEG_INFINITY, f64::INFINITY)
                    .unwrap();
            }

            let point = solve(&q, &[4, 5, 6], 1e-8, || false).unwrap();
            assert_eq!(point.x[7], 10. / unit);
            assert_eq!(point.objective, if maximize { -9.875 } else { 10.125 });
            assert_eq!(point.objective, q.objective_value(&point.x));

            if unit.abs() == 3. {
                // Rounded totals still have to pass the caller's row test.
                assert!(solve(&q, &[4, 5, 6], 0., || false).is_none());
            }

            c[7] = c[7].next_up();
            q.set_objective(c).unwrap();
            assert!(Inventory::read(&q, &[4, 5, 6], &|| false).is_none());
        }
    }
}

#[test]
fn keep_a_bill_product_with_more_than_53_bits_on_the_price_grid() {
    let ids = [4, 5, 6];

    for maximize in [false, true] {
        let mut p = example(true, maximize);
        let mut cost = p.objective().to_vec();
        let price = 1f64.next_up();
        cost[7] = p.sense().sign() * price;
        p.set_objective(cost).unwrap();
        let model = Inventory::read(&p, &ids, &|| false).unwrap();
        let unit = read::scaled(price, PRICE, 80).unwrap();
        assert_ne!(6 * unit, read::scaled(6. * price, PRICE, 80).unwrap());
        assert_eq!(model.rates[0], 6 * unit);
        assert_eq!(model.rates[6], 7 * unit);
        let point = solve(&p, &ids, 0., || false).unwrap();
        assert_eq!(point.x[7], 10.);
        assert_eq!(point.objective, p.objective_value(&point.x));
    }
}

#[test]
fn bill_products_match_integer_arithmetic_for_both_signs() {
    // The factors are exactly representable. Their products often
    // lose low bits in a single floating-point multiplication.
    for i in 1..=1024_i128 {
        let a = (1_i128 << 52) + i * 19;
        let b = i * 7 - 3456;
        let price = b as f64 / 256.;
        let ratio = a as f64 / (1_u64 << 52) as f64;
        assert_eq!(read::bill_rate(price, ratio), Some(a * b));
        assert_eq!(read::bill_rate(price, -ratio), Some(-a * b));
    }
}

#[test]
fn reject_rounded_bill_ratios_and_products_outside_the_price_grid() {
    let inexact = scaled_bill(true, false, 1f64.next_up());
    assert!(Inventory::read(&inexact, &[4, 5, 6], &|| false).is_none());
    let adjacent = 1f64.next_up();
    assert!(read::scaled(adjacent * adjacent, PRICE, 80).is_some());
    assert_eq!(read::bill_rate(adjacent, adjacent), None);
    assert_eq!(read::bill_rate(1. / PRICE, 0.5), None);
    assert_eq!(read::bill_rate(1. / PRICE, f64::from_bits(1)), None);
    assert_eq!(read::bill_rate(1., 1_048_576.), Some(1 << 80));
    assert_eq!(read::bill_rate(adjacent, 1_048_576.), None);
    assert_eq!(read::bill_rate(0., f64::MAX), Some(0));
}

#[test]
fn an_invalid_lift_or_interruption_falls_back_to_search() {
    let mut p = example(true, false);
    let ids = [4, 5, 6];
    assert!(solve(&p, &ids, 1e-8, || true).is_none());
    let mut hi = p.row_bounds().upper().to_vec();
    // One ulp below the required purchase is still a violation.
    hi[7] = -1.0_f64.next_up();
    p.set_row_bounds(Bounds::new(p.row_bounds().lower().to_vec(), hi).unwrap())
        .unwrap();
    assert!(solve(&p, &ids, 1e-8, || false).is_none());
}

// Exhaustively visit every integer stock level and all prior levels,
// including transitions that the prefix minimum never needs to examine.
fn dense(cycle: &[Period], rates: &[i128], mask: usize) -> i128 {
    let mut best = INF;

    for start in 0..=8 {
        let mut costs = [INF; 9];
        costs[start] = 0;

        for p in cycle {
            let mut next = [INF; 9];

            for (s, &cost) in costs.iter().enumerate() {
                if cost == INF {
                    continue;
                }

                for (t, total) in next.iter_mut().enumerate() {
                    let volume = t + p.demand as usize;

                    if volume > p.capacity as usize || volume < s {
                        continue;
                    }
                    let order = volume - s;

                    if order > 0
                        && (p.required & mask as u16 != p.required || p.excluded & mask as u16 != 0)
                    {
                        continue;
                    }
                    let charge = if order > 0 { p.setup } else { 0 };
                    *total = (*total).min(
                        cost + charge + rates[p.order] * order as i128 + rates[p.stock] * s as i128,
                    );
                }
            }
            costs = next;
        }

        best = best.min(costs[start]);
    }

    best
}

#[test]
fn a_smaller_future_tank_can_be_full_without_an_order() {
    let cycle = [(2, 2), (7, 7), (5, 2), (2, 1)].map(|(capacity, demand)| Span {
        capacity,
        demand,
        ..Span::default()
    });

    // Ordering four units at stage 2 leaves two for stage 3. Its
    // capacity binds even though its demand is only one.
    let mut buffer = [0; MAX_LEVELS];
    let len = levels(&cycle, 3, &mut buffer);
    assert_eq!(buffer[..len], [0, 1, 2, 3]);
}

#[test]
fn sparse_levels_match_all_stock_transitions() {
    check_levels(false);
}

#[test]
fn signed_rates_preserve_which_stock_levels_are_reachable() {
    check_levels(true);
}

fn check_levels(signed: bool) {
    let mut draw = crate::pdlp::milp::random_index(801373);

    for seed in 0..2048 {
        let n = 2 + draw(5);
        let cycle: Vec<_> = (0..n)
            .map(|i| {
                let capacity = 2 + draw(7);
                Period {
                    order: i,
                    stock: i + n,
                    capacity: capacity as u32,
                    demand: (1 + draw(capacity)) as u32,
                    setup: draw(11) as i128,
                    required: draw(4) as u16,
                    excluded: if seed < 1024 { 0 } else { draw(4) as u16 },
                }
            })
            .collect();

        let rates = (0..2 * n)
            .map(|_| {
                if signed {
                    draw(29) as i128 - 14
                } else {
                    draw(9) as i128
                }
            })
            .collect::<Vec<_>>();

        for mask in 0..4 {
            let expected = dense(&cycle, &rates, mask);
            let mut flat = Vec::new();
            let actual = price_cycle(&cycle, &rates, mask, &|| false, None, &mut flat);
            assert_eq!(actual, Some(expected), "seed {seed}, mask {mask}");
            let mut x = vec![-1.; 2 * n];
            let recovered = price_cycle(&cycle, &rates, mask, &|| false, Some(&mut x), &mut flat);
            assert_eq!(recovered, actual);

            if expected == INF {
                continue;
            }

            let mut cost = 0;

            for (i, p) in cycle.iter().enumerate() {
                let order = x[p.order] * QUANTITY;
                let stock = x[p.stock] * QUANTITY;
                let end = x[cycle[(i + 1) % n].stock] * QUANTITY;
                assert!(order >= 0. && stock >= 0. && order + stock <= f64::from(p.capacity));
                assert_eq!(order + stock, end + f64::from(p.demand));

                if order > 0. {
                    assert_eq!(p.required & mask as u16, p.required);
                    assert_eq!(p.excluded & mask as u16, 0);
                    cost += p.setup;
                }
                cost += rates[p.order] * (order as i128) + rates[p.stock] * (stock as i128);
            }
            assert_eq!(cost, expected);
        }
    }
}

#[test]
fn balance_price_transfers_preserve_both_objective_directions() {
    for maximize in [false, true] {
        let p = example(false, maximize);

        for weight in [-16., -0.125, 1., 16.] {
            let trial =
                crate::pdlp::milp::units::reprice(&p, |i| if i == 0 { weight } else { -3. });
            let point = solve(&trial, &[4, 5, 6], 1e-8, || false).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, if maximize { -9.875 } else { 10.125 });
            assert_eq!(p.objective_value(&point.x), point.objective);
        }
    }
}

#[test]
fn negative_opening_charges_still_need_a_general_search() {
    let mut p = example(false, false);
    let mut c = p.objective().to_vec();
    c[4] = -1.;
    p.set_objective(c).unwrap();
    assert!(solve(&p, &[4, 5, 6], 1e-8, || false).is_none());
}

#[test]
fn demand_and_price_must_scale_without_rounding() {
    let mut p = example(false, false);
    let mut lo = p.row_bounds().lower().to_vec();
    let mut hi = p.row_bounds().upper().to_vec();
    lo[0] = 0.5_f64.next_up();
    hi[0] = lo[0];
    p.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
    assert!(solve(&p, &[6, 4, 5], 1e-8, || false).is_none());
    assert_eq!(read::scaled(2.94, PRICE, 80).unwrap() as f64 / PRICE, 2.94);
    assert_eq!(read::scaled(1e-30, PRICE, 80), None);
    assert_eq!(read::scaled(f64::MAX, PRICE, 80), None);
}

#[test]
fn shared_fees_partition_the_table_across_overlapping_cycles() {
    let cycle = |a, b| {
        [a, b]
            .into_iter()
            .map(|required| Period {
                demand: 1,
                capacity: 2,
                required,
                ..Period::default()
            })
            .collect()
    };
    let mut model = Inventory {
        cycles: vec![cycle(1, 4), cycle(4, 2)],
        fees: vec![2, 3, 4, 1],
        rates: vec![0],
        switches: vec![],
        bills: vec![],
        work: 0,
    };

    // The shared supplier can serve both cycles. Supplier 8 is unused.
    assert_eq!(model.minimum(&|| false, &mut Vec::new()), Some((4, 4)));
    model.fees[2] = 6;
    assert_eq!(model.minimum(&|| false, &mut Vec::new()), Some((3, 5)));
    model.cycles.push(cycle(8, 8));
    assert_eq!(model.minimum(&|| false, &mut Vec::new()), Some((11, 6)));
    assert_eq!(model.minimum(&|| true, &mut Vec::new()), None);
}

#[test]
fn rotations_preserve_all_charges_and_count_infeasible_choices_once() {
    let cycle = |shift: usize| {
        let mut periods: Vec<_> = (0..4)
            .map(|k| Period {
                order: k,
                stock: k + 4,
                demand: 1,
                capacity: 1,
                setup: k as i128,
                required: 1,
                excluded: 0,
            })
            .collect();

        periods.rotate_left(shift);
        periods
    };

    let mut model = Inventory {
        cycles: (0..20).map(|k| cycle(k % 4)).collect(),
        fees: vec![7],
        rates: vec![1, 2, 3, 4, 0, 0, 0, 0, 7],
        switches: vec![],
        bills: vec![],
        work: 0,
    };

    // With no storage every purchase pays its price and setup. The
    // empty supplier mask is infeasible on all 20 copies.
    let price = |m: &Inventory| m.minimum(&|| false, &mut Vec::new());
    assert_eq!(price(&model), Some((1, 327)));
    assert!(model.identical(&model.cycles[0], &model.cycles[3]));
    model.cycles[3][1].order = 8;
    assert!(!model.identical(&model.cycles[0], &model.cycles[3]));
    assert_eq!(price(&model), Some((1, 333)));
    model.cycles[3][1].order = 0;
    model.cycles[3][1].required = 2;
    model.fees.push(3);
    assert!(!model.identical(&model.cycles[0], &model.cycles[3]));
    assert_eq!(price(&model), Some((3, 330)));
}

// Without a shared limit, replenishing every period avoids all storage.
// If just one of the three switches can be active, a single purchase
// leaves two units, then one, to cover the next two demands.
fn rotating_limit(sign: f64, limit: f64) -> Problem {
    let mut entries = Vec::new();
    let mut lo = vec![f64::NEG_INFINITY; 10];
    let mut hi = vec![0.; 10];

    for i in 0..3 {
        entries.extend([
            (i, i, 1.),
            (i, 3 + i, 1.),
            (i, 3 + (i + 1) % 3, -1.),
            (3 + i, i, 1.),
            (3 + i, 3 + i, 1.),
            (6 + i, i, 1.),
            (6 + i, 6 + i, -3.),
            (9, 6 + i, sign * [2., 3., 2.][i]),
        ]);
        lo[i] = 1.;
        hi[i] = 1.;
        hi[3 + i] = 3.;
    }
    if sign > 0. {
        hi[9] = limit;
    } else {
        lo[9] = -limit;
        hi[9] = f64::INFINITY;
    }

    let mut caps = vec![f64::INFINITY; 9];
    caps[6..].fill(1.);

    Problem::minimize(
        vec![0., 0., 0., 4., 4., 4., 1., 1., 1.],
        Csr::from_triplets(10, 9, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; 9], caps).unwrap(),
    )
    .unwrap()
}

#[test]
fn separate_a_violated_choice_without_discarding_an_allowed_pair() {
    for sign in [-1., 1.] {
        let solve_one = |rhs| solve(&rotating_limit(sign, rhs), &[7, 8, 6], 1e-8, || false);
        assert_eq!(solve_one(7.).unwrap().objective, 3.);
        let point = solve_one(3.).unwrap();
        assert_eq!(point.objective, 13.);
        assert_eq!(point.x[6..].iter().sum::<f64>(), 1.);

        // At four, a pair with charges two each still fits. Restricting
        // this to one switch could certify a suboptimal solution.
        assert!(solve_one(4.).is_none());
    }
}
