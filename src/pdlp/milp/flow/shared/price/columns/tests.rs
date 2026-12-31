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
