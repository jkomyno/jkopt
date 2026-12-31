use super::super::super::{
    stock,
    tests::{line, value},
};
use super::*;

#[test]
fn negative_marginal_holding_can_force_a_change_of_source() {
    // Both items prefer early production. Only one can be stocked.
    let m = line(vec![5004, 5001], 2, |j, t| {
        let unit = if t == 0 { 0 } else { 4 + 8 * j as u32 };
        (
            [
                if t == 0 { 1 } else { 5000 },
                5001,
                1,
                unit,
                1,
                if t == 0 { 5000 } else { 0 },
            ],
            1,
        )
    });

    let mut x = [0.; 12];
    let mut lower = 0;
    let mut charged = 0;
    let cost = improve(&m, &mut lower, None, &mut x, || {
        charged += 1;
        charged < 16
    });
    assert_eq!(cost, Some(25003));
    assert_eq!(value(&m, &x), 25003);
    assert_eq!(lower, 25003);
    assert_eq!(x[0], 1.);
    assert_eq!(x[6], 5001.);
    assert!((1..16).contains(&charged));
    let prior = x;
    assert_eq!(improve(&m, &mut lower, cost, &mut x, || false), None);
    assert_eq!(x, prior);
}

#[test]
fn interrupted_and_complete_prices_bound_every_joint_stock_optimum() {
    let mut seed = 773833u32;
    let mut draw = |range| {
        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (seed >> 8) % range
    };

    let (mut verified, mut strict, mut attained) = (0, 0, 0);

    for _ in 0..1024 {
        let n = 2 + draw(5) as usize;
        let m = 2 + draw(2) as usize;
        let capacity = (0..n).map(|_| 6 + draw(7)).collect();
        let model = line(capacity, m, |_, t| {
            (
                [
                    draw(4),
                    1 + draw(6),
                    draw(13),
                    draw(9),
                    draw(6),
                    if t + 1 == n { 0 } else { draw(4) },
                ],
                draw(3),
            )
        });

        let mut x = vec![0.; 3 * model.lots.len()];
        let Some(exact) = stock::solve(&model, &mut x, &|| false) else {
            continue;
        };
        let exact = exact as i64;

        let mut priced_bound = 0;

        x.fill(-1.);
        let witness = support(&model, &vec![0; n], &mut priced_bound, &mut x, &|| false);
        assert!(super::super::rounded(priced_bound) <= exact);

        if witness {
            assert_eq!(super::super::rounded(priced_bound), exact);
            assert_eq!(value(&model, &x), exact);
        } else {
            assert!(x.iter().all(|&v| v == -1.));
        }

        for mut budget in [0, 1, 3, 200] {
            let mut lower = 0;

            x.fill(-1.);
            let cost = improve(&model, &mut lower, None, &mut x, || {
                if budget == 0 {
                    return false;
                }
                budget -= 1;
                true
            });
            assert!(lower <= exact);
            verified += 1;
            strict += usize::from(lower < exact);

            if let Some(cost) = cost {
                assert_eq!(value(&model, &x), cost);
                assert!(cost >= exact);
                attained += usize::from(cost == lower);
            } else {
                assert!(x.iter().all(|&v| v == -1.));
            }
        }
    }
    assert!(verified > 1000 && strict > 500 && attained > 20);
}

#[test]
fn fine_tolls_support_maximum_demand_and_holding_intervals() {
    let k = LIMIT;
    let m = line(vec![k; PERIODS], PRODUCTS, |j, t| {
        let d = if t == j { k } else { 0 };
        ([d, k, k, k, k, k], 0)
    });

    let cost = i64::from(k) * i64::from(k + 1) * PRODUCTS as i64;
    let mut p = [0.; PERIODS];
    p[..PRODUCTS].fill(f64::from(k));
    assert_eq!(verify(&m, &p), cost);
    p.fill(f64::MAX);
    assert!(verify(&m, &p) <= cost);
    p.fill(-1.);
    assert_eq!(verify(&m, &p), cost);
}

#[test]
fn successive_price_limits_keep_the_two_most_valuable_early_orders() {
    // All four products compete for two early slots. A product cleared
    // on one direction can become the bottleneck after the next pivot.
    for units in [[4, 6, 9, 10], [10, 9, 6, 4], [9, 4, 10, 6]] {
        let model = line(vec![6008, 6002], 4, |j, t| {
            let unit = if t == 0 { 0 } else { units[j] };
            (
                [
                    if t == 0 { 1 } else { 3000 },
                    3001,
                    1,
                    unit,
                    1,
                    if t == 0 { 3000 } else { 0 },
                ],
                1,
            )
        });

        let mut lower = 0;
        let mut x = [0.; 24];
        let mut fuel = 64;
        let cost = improve(&model, &mut lower, None, &mut x, || {
            fuel -= 1;
            fuel > 0
        });
        assert_eq!(cost, Some(36006));
        assert_eq!(lower, 36006);
        assert_eq!(value(&model, &x), lower);

        for (j, unit) in units.iter().enumerate() {
            assert_eq!(x[6 * j + 2], if *unit > 6 { 3000. } else { 0. });
        }
    }
}

#[test]
fn separate_price_changes_miss_a_shared_order() {
    // At unit scale, date one must serve two units of each item.
    // A buys its last two units on date three. B fills date two,
    // carrying its last unit. This costs 5+5 for A and 14+16 for B.
    // Prices (4,0,2) support both plans, and the priced dates are full.
    let items = [
        [[2, 3, 1, 0], [0, 7, 4, 2], [2, 1, 2, 1]],
        [[2, 6, 4, 2], [2, 5, 3, 2], [1, 4, 0, 0]],
    ];

    for units in [3000, 4201, 10000] {
        for (rate, reverse) in [(1, false), (1, true), (31, false)] {
            let mut model = line(vec![4 * units, 3 * units, 2 * units], 2, |j, t| {
                let j = if reverse { 1 - j } else { j };
                let [d, fee, unit, hold] = items[j][t];
                let limit = if j == 0 { 4 * units } else { 5 * units };
                (
                    [
                        d * units,
                        limit,
                        fee * units * rate,
                        unit * rate,
                        hold * rate,
                        limit,
                    ],
                    0,
                )
            });
            model.tighten().unwrap();

            let cost = 40 * i64::from(units * rate);
            let mut x = [-1.; 18];
            let mut lower = 0;
            let calls = std::cell::Cell::new(0);
            let stopped = support(&model, &[0; 3], &mut lower, &mut x, &|| {
                let n = calls.get();
                calls.set(n + 1);
                n == 1
            });
            assert!(!stopped && lower <= cost * SCALE);
            assert_eq!(x, [-1.; 18]);

            assert!(support(&model, &[0; 3], &mut lower, &mut x, &|| false));
            assert_eq!(super::super::rounded(lower), cost);
            assert_eq!(value(&model, &x), cost);

            if units > 4096 {
                assert!(super::super::super::repair::clipped(&model));
                assert_eq!(
                    super::super::lower(&model, &mut [0; 3], &mut x, &|| false),
                    (cost, true)
                );
                assert_eq!(value(&model, &x), cost);
            }
        }
    }
}

#[test]
fn closed_dates_avoid_a_sequence_of_prices_at_idle_setups() {
    for n in [2, 17, PERIODS] {
        let mut capacity = vec![0; n];
        capacity[n - 1] = 6;
        let mut model = line(capacity, 2, |_, t| {
            let d = if t + 1 == n { 2 } else { 0 };
            ([d, 2, 1, 7 * d, 0, 2], 1)
        });
        model.tighten().unwrap();
        let mut x = vec![-1.; 6 * n];
        let mut lower = 0;
        let seen = std::cell::Cell::new(false);
        // Only one joint price vector. All earlier dates would
        // supply the final demand more cheaply if they were open.
        assert!(support(&model, &vec![0; n], &mut lower, &mut x, &|| seen
            .replace(true)));
        assert_eq!(lower, 58 * SCALE);
        assert_eq!(value(&model, &x), 58);
    }
}

#[test]
fn matching_a_scarce_date_can_require_backtracking_over_an_earlier_skip() {
    // Any product may be made early at the same adjusted price.
    // Only the 70-unit product fills the line. The two 40-unit
    // products together overload it and either alone wastes capacity.
    for time in [0, 3] {
        for demands in [[70, 40, 40], [40, 70, 40], [40, 40, 70]] {
            let model = line(vec![70 + time, 180], 3, |j, t| {
                let now = t as u32;
                ([now * demands[j], 70, 1 + now * time, now, 0, 70], time)
            });

            let cost = i64::from(83 + 2 * time);
            let mut x = [-1.; 18];
            let mut amounts = [0; 6];

            for price in [SCALE, SCALE - 1] {
                let gap = (SCALE - price) * i64::from(80 + 2 * time);
                let mut run = |budget, visits, interrupt, x: &mut [f64]| {
                    ties::balance(
                        &model,
                        &[price, 0],
                        &mut amounts,
                        (cost, budget),
                        x,
                        &|| interrupt,
                        visits,
                    )
                };
                x.fill(-1.);
                assert_eq!(run(gap, 128, true, &mut x), ties::Outcome::Interrupted);
                assert_eq!(run(gap, 1, false, &mut x), ties::Outcome::Miss);

                if gap > 0 {
                    assert_eq!(run(gap - 1, 128, false, &mut x), ties::Outcome::Miss);
                }
                assert_eq!(x, [-1.; 18]);
                assert_eq!(run(gap, 128, false, &mut x), ties::Outcome::Found);
                assert_eq!(value(&model, &x), cost);

                for (j, &d) in demands.iter().enumerate() {
                    assert_eq!(x[6 * j], if d == 70 { 70. } else { 0. });
                }
            }
        }
    }
}

#[test]
fn interrupt_matching_after_the_first_complete_date() {
    // All singletons are affordable. Cancel inside the search once
    // it has committed more than one date, including tied branches.
    let model = line(vec![PRODUCTS as u32; PERIODS], PRODUCTS, |_, _| {
        ([1, PERIODS as u32, 0, 0, 0, PERIODS as u32], 0)
    });

    let calls = std::cell::Cell::new(0);

    let mut x = vec![-1.; 3 * model.lots.len()];
    let status = ties::balance(
        &model,
        &[0; PERIODS],
        &mut vec![0; model.lots.len()],
        (0, 0),
        &mut x,
        &|| {
            let i = calls.get();
            calls.set(i + 1);
            i == PRODUCTS + 1
        },
        1 << 16,
    );
    assert_eq!(status, ties::Outcome::Interrupted);
    assert!(x.iter().all(|&v| v == -1.));
}

#[test]
fn projected_prices_cannot_override_a_private_production_limit() {
    // With no private limits, supplying both dates at the first
    // setup is free. The first order is limited to one unit here.
    let model = line(vec![4, 4], 2, |_, t| ([1, 1, 0, 5 * t as u32, 0, 2], 0));
    let mut x = [-1.; 12];
    let mut bound = 0;
    assert!(!support(&model, &[0; 2], &mut bound, &mut x, &|| false));
    assert_eq!(x, [-1.; 12]);
    assert_eq!(bound, 0);
}

#[test]
fn suffix_prices_match_every_order_arc_including_tied_setups() {
    let mut seed = 732091_u32;
    let mut draw = |range| {
        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (seed >> 8) % range
    };

    for n in 2..=PERIODS {
        for k in 0..16 {
            let model = line(vec![65535; n], 1, |_, t| {
                let d = match k {
                    0 => 0,
                    1 => {
                        if t + 1 == n {
                            65535
                        } else {
                            0
                        }
                    }
                    _ => draw(65535 / n as u32 + 1),
                };

                let rate = |x| {
                    if k < 2 {
                        65535
                    } else if k < 5 {
                        0
                    } else {
                        x
                    }
                };
                (
                    [
                        d,
                        65535,
                        rate(draw(1 << 23)),
                        rate(draw(65536)),
                        rate(draw(65536)),
                        65535,
                    ],
                    rate(draw(65536)),
                )
            });

            let path = &model.lots;

            for scale in [SCALE, FINE] {
                let mut tolls = [0; PERIODS];

                for v in &mut tolls[..n] {
                    *v = match k {
                        0 | 1 => 65535 * scale,
                        2 => 0,
                        3 => scale,
                        _ => i64::from(draw(65535)) * scale + i64::from(draw(scale as u32)),
                    };
                }

                let expected = cheapest(path, |t, line| {
                    line.cost * (scale / SCALE) + tolls[t] * line.load
                });

                let mut tail = [i64::MAX; PERIODS + 1];
                tail[n] = 0;

                for t in (0..n).rev() {
                    orders(path, t, |u, line| {
                        let cost = line.cost * (scale / SCALE) + tolls[t] * line.load;
                        tail[t] = tail[t].min(cost + tail[u]);
                    });
                }
                assert_eq!(
                    suffixes(path, &tolls, scale, |t, v| assert_eq!(v, tail[t])),
                    expected,
                    "n={n} k={k} scale={scale}"
                );
            }
        }
    }
}
