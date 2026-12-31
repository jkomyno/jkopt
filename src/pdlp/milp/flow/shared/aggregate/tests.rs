use super::super::{
    stock,
    tests::{line, value},
};
use super::*;

#[test]
fn carrying_across_two_short_dates_can_use_different_products() {
    let m = line(vec![6000, 3550, 3900], 2, |j, t| {
        let hold = [[1, 4, 0], [4, 2, 0]][j][t];
        ([2000, 6000, 5, 0, hold, if t == 2 { 0 } else { 4096 }], 0)
    });

    let mut x = [0.; 18];
    let expected = 6 * 5 + 550 + 2 * 100;
    assert_eq!(solve(&m, &mut x, &|| false), Some(expected));
    assert_eq!(value(&m, &x), expected);
    assert_eq!(x[0], 2550.);
    assert_eq!(x[3], 1450.);
    assert_eq!(x[12], 2100.);
    assert_eq!(solve(&m, &mut x, &|| true), None);
}

#[test]
fn production_limits_reserve_stock_before_pricing_any_excess() {
    let m = line(vec![9, 3], 2, |j, t| {
        let limit = if j == 0 && t == 1 { 1 } else { 8 };
        (
            [
                3,
                limit,
                1,
                1,
                if j == 0 { 4 } else { 2 },
                if t == 0 { 4 } else { 0 },
            ],
            0,
        )
    });

    let mut x = [0.; 12];
    let expected = 12 + 4 + 2 * 4 + 2;
    assert_eq!(solve(&m, &mut x, &|| false), Some(expected));
    assert_eq!(value(&m, &x), expected);
    assert_eq!(x[0], 5.);
    assert_eq!(x[6], 4.);
}

#[test]
fn closure_charges_can_be_negative_and_include_every_product() {
    let m = line(
        vec![3 * PRODUCTS as u32, PRODUCTS as u32],
        PRODUCTS,
        |_, t| ([1, 2, 10, 0, 1, if t == 0 { 1 } else { 0 }], 0),
    );

    let mut x = vec![0.; m.lots.len() * 3];
    let expected = PRODUCTS as i64 * 11;
    assert_eq!(solve(&m, &mut x, &|| false), Some(expected));
    assert_eq!(value(&m, &x), expected);
}

#[test]
fn an_unattainable_aggregate_bound_cannot_export_a_plan() {
    // The cheaper item has room for inventory but its earlier
    // production limit cannot supply the extra units.
    let m = line(vec![6, 3], 2, |j, t| {
        let limit = if j == 0 && t == 0 { 2 } else { 4 };
        (
            [2, limit, 0, 0, 1 + j as u32, if t == 0 { 2 } else { 0 }],
            0,
        )
    });

    let mut x = [-1.; 12];
    assert_eq!(solve(&m, &mut x, &|| false), None);
    assert_eq!(x, [-1.; 12]);
}

#[test]
fn aggregate_cost_is_a_bound_on_every_joint_stock_optimum() {
    let mut seed = 959587u32;
    let mut draw = |range| {
        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (seed >> 8) % range
    };

    let (mut verified, mut strict, mut attained) = (0, 0, 0);

    for _ in 0..2048 {
        let n = 2 + draw(5) as usize;
        let m = 2 + draw(2) as usize;
        let capacity = (0..n).map(|_| 5 + draw(9)).collect();
        let model = line(capacity, m, |_, t| {
            (
                [
                    draw(4),
                    1 + draw(6),
                    draw(13),
                    draw(4),
                    3 + draw(6),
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

        let mut days = vec![Date::EMPTY; n];

        let mut orders = vec![0; model.lots.len()];
        let base = reserve(&model, &mut days, &mut orders).unwrap();
        let (price, _) = intervals(&days, &|| false).unwrap();
        assert!(base + price <= exact);
        verified += 1;
        strict += usize::from(base + price < exact);
        x.fill(-1.);

        if let Some(result) = solve(&model, &mut x, &|| false) {
            assert_eq!(value(&model, &x), exact);
            assert_eq!(result, exact);
            attained += 1;
        } else {
            assert!(x.iter().all(|&v| v == -1.));
        }
    }
    assert!(verified > 500 && strict > 50 && attained > 100);
}
