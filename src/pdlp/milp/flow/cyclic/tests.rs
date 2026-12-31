use super::*;
use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

// Both periods draw from the same supplier. Buying the entire unit in
// period two covers the first half-unit of demand after wraparound.
fn example(billed: bool, maximize: bool) -> Problem {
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
                terms.push((8, j, std::mem::take(a)));
            }
        }
        terms.push((8, 7, -1.));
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

                    if order > 0 && p.required & mask != p.required {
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
    let mut draw = crate::pdlp::milp::random_index(801373);

    for seed in 0..1024 {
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
                    required: draw(4),
                }
            })
            .collect();

        let rates = (0..2 * n).map(|_| draw(9) as i128).collect::<Vec<_>>();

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
                    assert_eq!(p.required & mask, p.required);
                    cost += p.setup;
                }
                cost += rates[p.order] * (order as i128) + rates[p.stock] * (stock as i128);
            }
            assert_eq!(cost, expected);
        }
    }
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
