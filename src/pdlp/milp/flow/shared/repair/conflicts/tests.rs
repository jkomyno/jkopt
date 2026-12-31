use super::super::super::{
    stock,
    tests::{line, value},
};
use super::*;
use std::cell::Cell;

fn direct(model: &Model) -> Plan {
    let n = model.capacity.len();
    let mut plan = Plan {
        load: [0; PERIODS],
        amounts: Vec::new(),
    };

    for (i, lot) in model.lots.iter().enumerate() {
        let q = lot.stage.data[0] as u16;
        plan.amounts.push(q);
        plan.load[i % n] += usage(lot, q);
    }
    plan
}

#[test]
fn closing_an_order_also_frees_setup_time() {
    // Five units of overload across three orders. Each has only one
    // unit of production, so dropping the setup has to count as well.
    let m = line(vec![5, 10], 3, |j, t| {
        ([t as u32, 1, 2, 0, j as u32 + 1, 1 - t as u32], 4)
    });
    let mut work = Scratch::new(&m);
    let mut x = [0.; 18];
    let mut bound = 0;
    assert!(improve(
        (&mut work, &mut direct(&m)),
        &m,
        &[0; 2],
        &[2, 1, 0],
        &mut bound,
        &mut x,
        &|| false
    ));
    assert_eq!(bound, 7);
    assert_eq!(value(&m, &x), 7);
    assert_eq!(x[0], 1.);
}

#[test]
fn a_truncated_inventory_is_never_an_exact_branch() {
    let m = line(vec![5, 4], 2, |_, t| {
        ([1, 4, 8, 2, 1, if t == 0 { 10 } else { 0 }], 0)
    });
    let mut work = Scratch::new(&m);
    work.rows.truncate(2);

    let mut x = [-1.; 12];
    let mut bound = 0;
    assert!(!improve(
        (&mut work, &mut direct(&m)),
        &m,
        &[0; 2],
        &[0, 1],
        &mut bound,
        &mut x,
        &|| false
    ));
    assert_eq!(x, [-1.; 12]);
    assert_eq!(bound, 0);
}

#[test]
fn conflict_partitions_match_joint_inventory_even_when_orders_must_grow() {
    let mut seed = 617_043u32;
    let mut draw = |range| {
        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (seed >> 8) % range
    };

    let (mut verified, mut infeasible_start, mut better) = (0, 0, 0);

    for _ in 0..768 {
        let n = 2 + draw(4) as usize;
        let items = 2 + draw(2) as usize;
        let capacity = (0..n).map(|_| 3 + draw(10)).collect();
        let m = line(capacity, items, |_, t| {
            let data = [
                draw(3),
                2 + draw(4),
                draw(16),
                draw(8),
                draw(6),
                if t + 1 == n { 0 } else { draw(4) },
            ];
            (data, draw(4))
        });

        let mut x = vec![0.; 3 * items * n];
        let Some(cost) = stock::solve(&m, &mut x, &|| false) else {
            continue;
        };
        let cost = cost as i64;
        verified += 1;
        assert_eq!(value(&m, &x), cost);
        let mut work = Scratch::new(&m);
        let mut order: Vec<_> = (0..items).collect();

        let prices: Vec<_> = (0..n).map(|t| (t + items) as i64 * 5 * SCALE + 1).collect();

        for tolls in [&[0; PERIODS][..n], &prices, &[65535 * SCALE; PERIODS][..n]] {
            for _ in 0..2 {
                order.reverse();

                for until in [0, 2, 6, usize::MAX] {
                    let mut plan = direct(&m);
                    let mut lower = 0;
                    let initial = plan.feasible(&m);

                    if initial {
                        plan.write(&m, &mut x);
                    } else {
                        x.fill(-1.);
                    }
                    let original = x.clone();
                    let calls = Cell::new(0);
                    let found = improve(
                        (&mut work, &mut plan),
                        &m,
                        tolls,
                        &order,
                        &mut lower,
                        &mut x,
                        &|| {
                            let i = calls.get();
                            calls.set(i + 1);
                            i >= until
                        },
                    );
                    assert!(lower <= cost);

                    if !found {
                        assert_eq!(original, x);
                    }

                    if found || initial {
                        assert!(value(&m, &x) >= cost);
                    }

                    if until == usize::MAX {
                        assert_eq!(lower, cost);
                        assert_eq!(value(&m, &x), cost);
                        infeasible_start += usize::from(!initial);
                        better += usize::from(found && initial);
                    }
                }
            }
        }
    }
    assert!(verified > 200 && infeasible_start > 60 && better > 120);
}

#[test]
fn unused_priced_time_can_require_opening_an_order() {
    // At this toll both products choose the earlier date. The real
    // optimum opens one of the late orders, consuming three slots
    // including the setup. Leaving the expensive product early costs 2.
    let m = line(vec![2, 4], 2, |j, t| {
        (
            [
                t as u32,
                1,
                0,
                if t == 0 { j as u32 + 1 } else { 0 },
                0,
                1 - t as u32,
            ],
            2 * t as u32,
        )
    });

    let tolls = [100 * SCALE, 10 * SCALE];
    assert_eq!(bottleneck(&m, &tolls), (1, 5 * SCALE));
    let mut work = Scratch::new(&m);
    let mut x = [0.; 12];
    let mut lower = 0;
    assert!(improve(
        (&mut work, &mut direct(&m)),
        &m,
        &tolls,
        &[0, 1],
        &mut lower,
        &mut x,
        &|| false
    ));
    assert_eq!(lower, 1);
    assert_eq!(value(&m, &x), 1);
}

#[test]
fn a_load_split_partitions_quantities_even_across_the_setup_jump() {
    for setup in [0, 1, 4, 65535] {
        let m = line(vec![8, 8], 2, |_, _| ([0, 5, 0, 0, 0, 0], setup));
        let lot = &m.lots[0];

        for lo in 0..=5 {
            let range = Range { lo, hi: 5 };

            for q in lo..=5 {
                for step in [1, 2, 4, 6, 65536] {
                    for increase in [false, true] {
                        let changes = |z| {
                            if increase {
                                usage(lot, z) >= usage(lot, q) + step
                            } else {
                                usage(lot, z) + step <= usage(lot, q)
                            }
                        };

                        let split = range.split(lot, q, step, increase);
                        assert_eq!(split.is_some(), (lo..=5).any(changes));

                        if let Some((branch, rest)) = split {
                            for z in 0..=6 {
                                let inside = (lo..=5).contains(&z);
                                assert_eq!(
                                    (branch.lo..=branch.hi).contains(&z),
                                    inside && changes(z)
                                );
                                assert_eq!((rest.lo..=rest.hi).contains(&z), inside && !changes(z));
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn the_line_price_scales_with_possible_overload_in_any_units() {
    for unit in [1, 3, 2000] {
        let mut m = line(vec![4 * unit, 4 * unit], 3, |_, t| {
            let limit = if t == 0 { 3 * unit } else { 2 * unit };
            ([unit, limit, 0, 1, 1, unit], 0)
        });

        let prices = [SCALE, 5 * SCALE];
        // Period one can exceed capacity by two units. Give it half
        // the price. With six units of excess the price is capped.
        assert_eq!(bottleneck(&m, &prices), (1, 5 * SCALE / 2));
        m.capacity[1] = 2 * unit;
        assert_eq!(bottleneck(&m, &prices), (1, 5 * SCALE));
        m.capacity[1] = 6 * unit;
        assert_eq!(bottleneck(&m, &prices), (0, SCALE));
    }
}
