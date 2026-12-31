use super::super::{
    stock,
    tests::{line, value},
};
use super::*;

#[test]
fn closing_the_previous_period_forces_two_holding_charges() {
    let m = line(vec![3, 3, 4], 2, |j, t| {
        let d = [[1, 0, 4], [1, 3, 1]][j][t];
        let fee = if j == 0 && t == 1 { 15 } else { 0 };
        let hold = if j == 0 { [2, 1, 0][t] } else { 5 };
        ([d, 5, fee, 0, hold, if t == 2 { 0 } else { 5 }], 0)
    });
    let rows = Prices::new(&m, &[0; 3]).unwrap();
    let result = path::run(&m, &rows, 64, HIGH, true, &|| false).unwrap();
    assert_eq!(result.lower, 3);
    let mut x = vec![0.; 18];
    let masks = result.plan.unwrap();
    assert_eq!(plan::improve(&m, &masks, HIGH, &mut x, &|| false), Some(3));
    assert_eq!(value(&m, &x), 3);
    assert_eq!(x[0], 2.);
    assert_eq!(x[6], 3.);
    let original = x.clone();
    assert_eq!(plan::improve(&m, &masks, 3, &mut x, &|| false), None);
    assert_eq!(original, x);
}

#[test]
fn delayed_production_and_interruption_leave_other_searches_available() {
    let mut m = line(vec![3, 2], 2, |_, t| ([1, 4, 0, t as u32, 0, 1], 0));
    assert!(Prices::new(&m, &[0; 2]).is_none());
    m.lots[0].stage.data[4] = 1;
    m.lots[2].stage.data[4] = 1;
    let rows = Prices::new(&m, &[0; 2]).unwrap();
    assert!(path::run(&m, &rows, 1, HIGH, true, &|| true).is_none());
    let mut x = [0.; 12];
    assert!(!improve(&m, &[0; 2], &mut 0, None, &mut x, &|| true));
    assert_eq!(x, [0.; 12]);
}

#[test]
fn every_pruned_bound_respects_independent_inventory_enumeration() {
    let mut seed = 413_771u32;
    let mut draw = |range| {
        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (seed >> 8) % range
    };

    let (mut checked, mut plans, mut strict) = (0, 0, 0);

    for _ in 0..512 {
        let n = 2 + draw(4) as usize;
        let items = 2 + draw(2) as usize;
        let capacity = (0..n).map(|_| 3 + draw(8)).collect();
        let m = line(capacity, items, |_, t| {
            let data = [
                draw(3),
                2 + draw(5),
                draw(13),
                draw(4),
                3 + draw(5),
                if t + 1 == n { 0 } else { draw(4) },
            ];
            (data, draw(3))
        });

        let mut x = vec![0.; 3 * items * n];
        let Some(cost) = stock::solve(&m, &mut x, &|| false) else {
            continue;
        };
        let cost = cost as i64;
        checked += 1;
        assert_eq!(value(&m, &x), cost);
        let prices: Vec<_> = (0..n).map(|_| i64::from(draw(9 * SCALE as u32))).collect();
        let rows = Prices::new(&m, &prices).unwrap();
        let wider = path::run(&m, &rows, 1024, HIGH, false, &|| false).unwrap();
        assert!(wider.lower <= cost);

        for width in [8, 256] {
            for upper in [cost, cost + 1] {
                if let Some(proof) = path::run(&m, &rows, width, upper, false, &|| false) {
                    assert!(proof.lower <= cost);
                }
            }
        }

        for width in [1, 3, 32] {
            for upper in [HIGH, cost + 1] {
                let proof = path::run(&m, &rows, width, upper, true, &|| false).unwrap();
                assert!(proof.lower <= cost);
                assert!(proof.lower <= proof.relaxed_upper);
                assert!(wider.lower <= proof.relaxed_upper);
                strict += usize::from(proof.lower < cost);

                if let Some(plan) = proof.plan
                    && let Some(total) = plan::improve(&m, &plan, upper, &mut x, &|| false)
                {
                    assert_eq!(value(&m, &x), total);
                    assert!(total >= cost && total < upper);
                    plans += 1;
                }
            }
        }

        let mut lower = 0;

        if improve(&m, &prices, &mut lower, None, &mut x, &|| false) {
            assert!(value(&m, &x) >= cost);
        }
        assert!(lower <= cost);
    }
    assert!(checked > 100 && strict > 100 && plans > 100);
}

#[test]
fn the_first_line_has_to_defer_one_setup() {
    // Both items independently prefer to make three units for 12.
    // The line fits only four, so one must spend 20 on two setups.
    let m = line(vec![4, 2], 2, |_, t| {
        ([1 + t as u32, 3, 10, 0, 1, if t == 0 { 2 } else { 0 }], 0)
    });
    let prices = Prices::new(&m, &[0, 0]).unwrap();
    assert_eq!(prices.head, 8 * SCALE);
    assert_eq!(prices.base, 32 * SCALE);
    let mut x = [0.; 12];
    let mut lower = 0;
    assert!(improve(&m, &[0, 0], &mut lower, None, &mut x, &|| false));
    assert_eq!(lower, 32);
    assert_eq!(value(&m, &x), 32);
}

#[test]
fn one_period_cannot_borrow_room_from_a_later_date() {
    let m = line(vec![2, 1, 10], 2, |_, t| ([[1, 1, 0][t], 3, 1, 0, 1, 3], 0));
    let prices = Prices::new(&m, &[SCALE; 3]).unwrap();
    assert!(path::run(&m, &prices, 64, HIGH, true, &|| false).is_none());
    let mut x = [2.; 18];
    let mut lower = 0;
    assert!(!improve(&m, &[SCALE; 3], &mut lower, None, &mut x, &|| {
        false
    }));
    assert_eq!(x, [2.; 18]);
}

#[test]
fn large_prices_and_long_holding_intervals_do_not_overflow() {
    let k = u32::from(u16::MAX);
    let m = line(vec![k; PERIODS], ITEMS, |j, t| {
        let d = if j == t { k } else { 0 };
        ([d, k, k, k, k, k], 0)
    });

    let mut tolls = [0; PERIODS];
    tolls[..ITEMS].fill(i64::from(k) * SCALE);
    let prices = Prices::new(&m, &tolls).unwrap();
    let value = i64::from(k) * i64::from(k + 1) * ITEMS as i64;
    let result = path::run(&m, &prices, 1, value + 1, false, &|| false).unwrap();
    assert_eq!(result.lower, value);
}

#[test]
fn the_stack_distinguishes_exhaustion_from_a_cheaper_path_or_an_interruption() {
    // Sixty-four subsets can make the second order early at the same
    // cost. A tiny stack must fall back to merging the shared suffixes.
    let m = line(vec![12, 12], 6, |_, t| ([1, 2, 0, 1, 0, 1 - t as u32], 0));
    let prices = Prices::new(&m, &[0; 2]).unwrap();
    let run = |width, upper, stop| path::run(&m, &prices, width, upper, false, &|| stop);
    assert_eq!(run(512, 12, false).unwrap().lower, 12);
    assert!(run(512, 13, false).is_none());
    assert_eq!(run(8, 13, false).unwrap().lower, 12);
    assert!(run(512, 12, true).is_none());
}
