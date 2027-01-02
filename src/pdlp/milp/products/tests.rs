use super::{Budget, model, trial};
use crate::{Bounds, Csr, Problem};
use std::cell::Cell;

fn example(weight: f64, upper: f64) -> Problem {
    with_limit(weight, upper, None)
}

fn with_limit(weight: f64, upper: f64, extra: Option<([f64; 2], f64, f64)>) -> Problem {
    // At b0 = 1, b1 = 0 the two losses are 5 - d and 1 + d
    // with d = u - v. Otherwise the first loss can be 10.
    let mut bounds = Vec::new();
    let mut entries = Vec::new();
    let mut add = |terms: &[(usize, f64)], lo, hi| {
        let row = bounds.len();
        bounds.push((lo, hi));
        entries.extend(terms.iter().map(|&(j, a)| (row, j, a)));
    };

    let inf = f64::INFINITY;

    // u, v, t, s0, s1, b0*u, b1*u, b0*v, b1*v, b0, b1
    for j in 0..2 {
        for i in 0..2 {
            let z = 5 + 2 * j + i;
            let b = 9 + i;
            add(&[(z, 1.), (b, -5.)], -inf, 0.);
            add(&[(z, 1.), (j, -1.)], -inf, 0.);
            add(&[(z, -1.), (j, 1.), (b, 5.)], -inf, upper);
        }
    }

    add(&[(2, 1.), (3, 1.), (9, 5.), (5, 1.), (7, -1.)], 10., inf);
    add(
        &[(2, 1.), (4, 1.), (0, -1.), (1, 1.), (6, -1.), (8, 1.)],
        1.,
        inf,
    );
    add(&[(9, weight), (10, 1.)], 1., inf);

    if let Some(([a, b], lo, hi)) = extra {
        add(&[(9, a), (10, b)], lo, hi);
    }

    add(&[(9, 1.), (10, 1.)], -inf, 1.);
    let mut caps = vec![inf; 11];
    caps[9..].fill(1.);
    let mut cost = vec![0.; 11];
    cost[2..5].fill(1.);

    let (lo, hi): (Vec<_>, Vec<_>) = bounds.into_iter().unzip();

    Problem::minimize(
        cost,
        Csr::from_triplets(lo.len(), 11, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; 11], caps).unwrap(),
    )
    .unwrap()
}

#[test]
fn parallel_budgets_leave_room_for_the_opposite_limit() {
    let inf = f64::INFINITY;

    // The first limit is 1.5 x + y >= 1. The repeated limit can
    // be stronger or weaker and may have the opposite orientation.
    for (extra, row, side) in [
        (([4.5, 3.], 2., inf), [-1.5, -1.], -1.),
        (([-4.5, -3.], -inf, -4.), [-4.5, -3.], -4.),
        (([0.75, 0.5], 0.5, inf), [-1.5, -1.], -1.),
    ] {
        let p = with_limit(1.5, 5., Some(extra));
        let m = model::read(&p, &[9, 10], || false).unwrap();
        assert_eq!(m.budget.columns, [[row[0], 1.], [row[1], 1.]]);
        assert_eq!(m.budget.upper, [side, 1.]);
        let (pt, bound) = trial(&p, &[9, 10], 1e-8, || false, || {}).unwrap();
        assert!(bound.unwrap() <= 3.);
        assert!((3.0..=3.000001).contains(&pt.objective));
        assert_eq!(pt.violation, 0.);
    }

    let next = 3_f64.next_up();
    let p = with_limit(1.5, 5., Some(([4.5, next], 3., inf)));
    let m = model::read(&p, &[9, 10], || false).unwrap();
    assert_eq!(m.budget.columns, [[-1.5, -4.5], [-1., -next]]);
}

#[test]
fn product_trial_brackets_a_loss_crossing_and_returns_original_units() {
    for weight in [1., 2.] {
        let p = example(weight, 5.);
        let ids = [9, 10];
        let mut first = 0;
        let (pt, bound) = trial(&p, &ids, 1e-8, || false, || first += 1).unwrap();
        assert_eq!(first, 1);
        assert!(bound.unwrap() <= 3.);
        assert!((3.0..=3.000001).contains(&pt.objective), "{:?}", pt.x);
        assert_eq!(pt.violation, 0.);
        assert_eq!(&pt.x[9..], &[1., 0.]);
        assert_eq!(
            (pt.x[5], pt.x[6], pt.x[7], pt.x[8]),
            (pt.x[0], 0., pt.x[1], 0.)
        );
    }
}

fn scaled(units: [f64; 2], facets: [f64; 3], change: f64) -> Problem {
    let p = example(1., 5.);
    let mut lo = p.row_bounds().lower().to_vec();
    let mut hi = p.row_bounds().upper().to_vec();
    let mut data = Vec::new();

    for r in 0..p.num_rows() {
        let scale = match r {
            0..=11 => facets[r % 3],
            12..=13 => units[r - 12],
            _ => 1.,
        };

        let (cols, values) = p.constraints().row(r);

        for (&j, &a) in cols.iter().zip(values) {
            let v = if r == 12 && j == 9 { change } else { scale * a };
            data.push((r, j as usize, v));
        }

        lo[r] *= scale;
        hi[r] *= scale;

        if scale < 0. {
            std::mem::swap(&mut lo[r], &mut hi[r]);
        }
    }
    let a = Csr::from_triplets(p.num_rows(), p.num_vars(), data).unwrap();
    p.with_linear_rows(a, Bounds::new(lo, hi).unwrap()).unwrap()
}

#[test]
fn loss_floors_follow_the_signed_slack_units() {
    for units in [[-7., 0.25], [8., -3.], [-2., -4.]] {
        let p = scaled(units, [1.; 3], 5. * units[0]);
        let (pt, bound) = trial(&p, &[9, 10], 1e-8, || false, || {}).unwrap();
        assert_eq!(pt.violation, 0.);
        assert!((3.0..=3.000001).contains(&pt.objective));
        assert!(bound.unwrap() <= 3.);
    }

    let p = scaled([3., 1.], [1.; 3], 15_f64.next_up());
    assert!(model::read(&p, &[9, 10], || false).is_none());
}

#[test]
fn product_rows_can_have_independent_units() {
    for facets in [[7., 0.25, 8.], [0.0625, 5., 3.], [13., 11., 17.]] {
        let p = scaled([-7., 3.], facets, -35.);
        let (pt, bound) = trial(&p, &[9, 10], 1e-8, || false, || {}).unwrap();
        assert_eq!(pt.violation, 0.);
        assert!((3.0..=3.000001).contains(&pt.objective));
        assert!(bound.unwrap() <= 3.);
    }
}

#[test]
fn product_equalities_need_all_three_facets() {
    assert!(model::read(&example(1., 5.), &[9, 10], || false).is_some());
    assert!(model::read(&example(1., 5_f64.next_up()), &[9, 10], || false).is_none());
    assert!(model::read(&example(1., 5.), &[9], || false).is_none());
}

#[test]
fn an_interrupted_product_pass_cannot_claim_unvisited_regions() {
    let p = example(1., 5.);

    for limit in 0..16 {
        let checks = Cell::new(0);
        let stop = || {
            checks.set(checks.get() + 1);
            checks.get() > limit
        };

        if let Some((point, lower)) = trial(&p, &[9, 10], 1e-8, stop, || {}) {
            assert!(lower.is_none_or(|b| b <= 3.));
            assert!(point.objective >= 3. && point.violation == 0.);
        }
    }
}

#[test]
fn priced_switches_bound_every_feasible_assignment() {
    let mut state = 0x34232618_u64;
    let mut sample = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) % 23) as f64 - 11.
    };

    for n in 2..=10 {
        for _ in 0..18 {
            let columns = (0..n).map(|_| [sample(), sample()]).collect();
            let cost: Vec<_> = (0..n).map(|_| [sample() / 8., sample() / 8.]).collect();
            let budget = Budget {
                columns,
                upper: [sample().abs(), sample().abs()],
            };
            let (bound, chosen) = budget.minimize(&cost, &|| false).unwrap();
            let mut optimum = f64::INFINITY;

            for mask in 0..1_u128 << n {
                let mut value = 0.;
                let mut slack = budget.upper;

                for (i, pair) in cost.iter().enumerate() {
                    let on = mask & (1 << i) != 0;
                    value += pair[usize::from(on)];

                    if on {
                        for (v, w) in slack.iter_mut().zip(budget.columns[i]) {
                            *v -= w;
                        }
                    }
                }

                if slack.into_iter().all(|v| v >= 0.) {
                    optimum = optimum.min(value);
                }
            }

            assert!(chosen.is_some());
            assert!(bound <= optimum && optimum - bound < 1e-10);
        }
    }
}

#[test]
fn the_highest_priced_switch_bit_survives_the_work_buffers() {
    let n = super::MAX_SWITCHES;
    let budget = Budget {
        columns: vec![[1., 0.]; n],
        upper: [1., 0.],
    };

    let mut cost = vec![[0., 3.]; n];
    cost[0][1] = -2.;
    cost[n - 1][1] = -7.;
    let (bound, chosen) = budget.minimize(&cost, &|| false).unwrap();
    assert_eq!(chosen, Some(1u128 << (n - 1)));
    assert!(bound <= -7. && bound > -7.00000000001);
    assert!(budget.minimize(&cost, &|| true).is_none());
}

#[test]
fn repeated_incomplete_products_allow_cancellation_during_recognition() {
    // All candidate gates and shared upper bounds touch z. There is
    // no third row that forces z = x when the switch is on.
    let m = 2048;
    let entries = (0..m).flat_map(|i| {
        let other = if i < m / 3 { 2 } else { 1 };
        [(i, 0, 1.), (i, other, -1.)]
    });

    let p = Problem::minimize(
        vec![0., 1., 0.],
        Csr::from_triplets(m, 3, entries).unwrap(),
        Bounds::at_most(vec![0.; m]).unwrap(),
        Bounds::new(vec![0.; 3], vec![8., 8., 1.]).unwrap(),
    )
    .unwrap();

    let calls = Cell::new(0);
    let stopped = || {
        calls.set(calls.get() + 1);
        calls.get() >= 3
    };
    assert!(trial(&p, &[2], 1e-8, stopped, || panic!("incomplete facets")).is_none());
    assert_eq!(calls.get(), 3);
    assert!(trial(&p, &[2], 1e-8, || false, || panic!("incomplete facets")).is_none());
}
