use super::super::super::{Instant, MilpSolution, MilpStatus, Settings, candidate};
use super::*;
use crate::Bounds;
use std::time::Duration;

const RHS: f64 = 448_000_000.;
const TOL: f64 = 1e-8;

// z + N b - a y = -2^-24, y = x. The optimum has b=1, x=0.
// No binary64 z meets the row there when y is rounded to zero.
const N: f64 = 1_073_741_824.;

fn total_model(sign: f64, a: f64, link: f64) -> Problem {
    let build = if sign > 0. {
        Problem::minimize
    } else {
        Problem::maximize
    };
    build(
        vec![sign, 0., 0., 0.],
        Csr::from_triplets(
            2,
            4,
            [
                (0, 0, 1.),
                (0, 2, -a),
                (0, 3, N),
                (1, 1, -link),
                (1, 2, link),
            ],
        )
        .unwrap(),
        Bounds::equal_to(vec![-2f64.powi(-24), 0.]).unwrap(),
        Bounds::new(
            vec![f64::NEG_INFINITY, 0., f64::NEG_INFINITY, 0.],
            vec![f64::INFINITY, 1., f64::INFINITY, 1.],
        )
        .unwrap(),
    )
    .unwrap()
}

#[test]
fn an_unpriced_copy_can_absorb_the_rounding_of_a_large_price() {
    for sign in [1., -1.] {
        let p = total_model(sign, 1_048_576., 1.);
        let original = vec![-N, 0., 0., 1.];
        assert!(candidate(&p, original.clone(), &[1, 3], TOL).is_none());
        let point = balance(&p, &[3, 1], &mut original.clone(), TOL).unwrap();
        assert_eq!(point.x, [-N, 0., 2f64.powi(-44), 1.]);
        assert_eq!(point.objective, -sign * N);
        assert!(point.violation <= TOL);
        assert!(candidate(&p, point.x, &[1, 3], TOL).is_some());
        // A discrete copy, zero tolerance or an incompatible second row
        // must never turn the proposal into an accepted point.
        let mut x = original.clone();
        assert!(balance(&p, &[1, 2, 3], &mut x, TOL).is_none());
        assert!(balance(&p, &[1, 3], &mut x, 0.).is_none());
        assert!(balance(&total_model(sign, 1., 1.), &[1, 3], &mut x, TOL).is_none());
        assert!(
            balance(
                &total_model(sign, 1_048_576., 1_048_576.),
                &[1, 3],
                &mut x,
                TOL
            )
            .is_none()
        );
        assert_eq!(x, original);
    }
}

#[test]
fn undoing_both_maps_exposes_the_free_coordinate_without_changing_the_bound() {
    use crate::solve_milp;
    for sign in [1., -1.] {
        let p = total_model(sign, 1_048_576., 1.);
        let ids = [3, 1];
        let answer = solve_milp(
            &p,
            &ids,
            Settings {
                tolerance: TOL,
                ..Default::default()
            },
            1,
        )
        .unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal, "{answer:?}");
        assert_eq!(answer.best_bound, Some(-sign * N));
        let point = answer.incumbent.unwrap();
        assert_eq!(point.objective, -sign * N);
        assert_eq!(point.x, [-N, 0., 2f64.powi(-44), 1.]);
        assert!(candidate(&p, point.x, &ids, TOL).is_some());

        let q = total_model(sign, 1_048_576., 1_048_576.);
        let failed = solve_milp(
            &q,
            &ids,
            Settings {
                tolerance: TOL,
                ..Default::default()
            },
            1,
        )
        .unwrap();
        assert_eq!(failed.status, MilpStatus::NumericalError, "{failed:?}");
        assert!(failed.incumbent.is_none());
    }
}

fn adjacent(price: f64) -> (Problem, Vec<f64>) {
    let p = Problem::minimize(
        vec![price, 0.],
        Csr::from_triplets(2, 2, [(0, 0, 22_400.), (0, 1, 3.), (1, 0, 1.)]).unwrap(),
        Bounds::new(
            vec![RHS + 22_400. * 600., 500.],
            vec![RHS + 22_400. * 600., 700.],
        )
        .unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap();
    (p, vec![600., RHS / 3.])
}

#[test]
fn a_shared_float_can_recover_an_unrepresentable_private_quotient() {
    let (p, x) = adjacent(0.);
    assert!(candidate(&p, x.clone(), &[], TOL).is_none());
    let fixed = repair(&p, &[], x.clone(), TOL, || false).unwrap();
    assert!(fixed.violation <= TOL);
    assert_ne!(fixed.x[0], x[0]);
    assert!((fixed.x[0] - x[0]).abs() <= TOL);
    assert_eq!(fixed.objective, 0.);
    assert!(candidate(&p, fixed.x, &[], TOL).is_some());
}

#[test]
fn shared_move_preserves_two_interior_slacks() {
    let rhs = RHS + 22_400. * 600.;
    let p = Problem::minimize(
        vec![0.; 3],
        Csr::from_triplets(
            2,
            3,
            [(0, 0, 22_400.), (0, 1, 3.), (1, 0, -22_400.), (1, 2, -3.)],
        )
        .unwrap(),
        Bounds::equal_to(vec![rhs, -rhs]).unwrap(),
        Bounds::new(vec![0.; 3], vec![700., RHS, RHS]).unwrap(),
    )
    .unwrap();

    let x = vec![600., RHS / 3., RHS / 3.];
    let lift = Lift::new(&p, &[], TOL);
    assert!(lift.free_slack(0, &x) && lift.free_slack(1, &x));
    assert!(!lift.free_slack(0, &[600., 0., 1.]));
    assert!(!lift.free_slack(1, &[600., 1., RHS]));
    assert!(candidate(&p, x.clone(), &[], TOL).is_none());
    let fixed = repair(&p, &[], x, TOL, || false).unwrap();
    assert_ne!(fixed.x[0], 600.);
    assert!(candidate(&p, fixed.x, &[], TOL).is_some());
}

#[test]
fn respect_prices_integrality_and_interruption() {
    let (priced, x) = adjacent(1.);
    assert!(repair(&priced, &[], x.clone(), TOL, || false).is_none());
    let (p, _) = adjacent(0.);
    assert!(repair(&p, &[0], x.clone(), TOL, || false).is_none());
    assert!(repair(&p, &[], x.clone(), 0., || false).is_none());
    assert!(repair(&p, &[], x.clone(), TOL, || true).is_none());
    assert!(repair(&p, &[], vec![f64::INFINITY, 0.], TOL, || false).is_none());
    let calls = std::cell::Cell::new(0);
    assert!(
        repair(&p, &[], x, TOL, || {
            calls.set(calls.get() + 1);
            calls.get() > 2
        })
        .is_none()
    );
    assert!(calls.get() > 2);
}

#[test]
fn shared_slots_end_before_integral_and_private_columns() {
    let n = DIM + 3;
    let mut prices = vec![0.; n];
    prices[DIM + 1] = 1.;

    let mut hi = vec![1.; n];
    hi[DIM + 2] = 2.;
    let p = Problem::minimize(
        prices,
        Csr::from_triplets(n, n, (0..n).map(|i| (i, i, 1.))).unwrap(),
        Bounds::at_most(vec![1.; n]).unwrap(),
        Bounds::new(vec![0.; n], hi).unwrap(),
    )
    .unwrap();
    let lift = Lift::new(&p, &[DIM, DIM + 1, DIM + 2], TOL);
    assert_eq!(lift.shared.len(), DIM);
    assert_eq!(usize::from(lift.slot[DIM - 1]), DIM - 1);
    assert_eq!(&lift.slot[DIM..], &[SWITCH, NO_SLOT, NO_SLOT]);
    let ids = [DIM + 1, DIM + 2];
    let mut over = Lift::new(&p, &ids, TOL);
    assert!(over.wide);
    assert!(over.compact(&ids).is_none());
}

#[test]
fn a_private_slack_after_the_shared_columns_can_still_be_completed() {
    // All but the last column occur in two equations. The private
    // column needs a correction after rounding 1/5 in a large term.
    let m = DIM + 1;
    let mut x = vec![0.; m + 1];
    x[0] = 0.2;
    x[m] = 1.;
    let price = {
        let mut c = vec![0.; m + 1];
        c[0] = 5.;
        c
    };

    let terms = (0..m)
        .flat_map(|j| [(0, j, if j == 0 { 5. * N } else { 1. }), (1, j, 1.)])
        .chain([(0, m, 1.)]);

    let p = Problem::minimize(
        price,
        Csr::from_triplets(2, m + 1, terms).unwrap(),
        Bounds::equal_to(vec![N + 1., 0.2]).unwrap(),
        Bounds::nonnegative(m + 1),
    )
    .unwrap();

    assert!(candidate(&p, x.clone(), &[], TOL).is_none());
    let point = repair(&p, &[], x.clone(), TOL, || false).unwrap();
    assert_eq!(&point.x[..m], &x[..m]);
    assert_eq!(point.objective, 1.);
    assert!(candidate(&p, point.x, &[], TOL).is_some());
    assert!(repair(&p, &[m], x, TOL, || false).is_none());
}

#[test]
fn an_integer_link_frees_a_direction_and_a_free_copy_shares_the_row_budget() {
    // All but the first coordinate could require a search direction.
    // The integer fixes the second one. The third is a free copy
    // whose error is amplified eightfold in a row of three terms.
    let n = DIM + 2;
    let mut lo = vec![0.; n];

    let mut hi = vec![1.; n];
    lo[2] = f64::NEG_INFINITY;
    hi[2] = f64::INFINITY;
    let terms = [
        (0, 0, -1.),
        (0, 1, 2.),
        (1, 1, 1.),
        (1, 2, 8.),
        (1, 3, 1.),
        (2, 2, 1.),
        (2, 3, -1.),
    ]
    .into_iter()
    .chain((4..n).map(|j| (3, j, 1.)));

    let p = Problem::minimize(
        vec![0.; n],
        Csr::from_triplets(4, n, terms).unwrap(),
        Bounds::new(
            vec![0., f64::NEG_INFINITY, 0., f64::NEG_INFINITY],
            vec![0., 9., 0., 8.],
        )
        .unwrap(),
        Bounds::new(lo, hi).unwrap(),
    )
    .unwrap();
    let mut lift = Lift::new(&p, &[0], TOL);
    assert!(lift.wide);
    lift.compact(&[0]).unwrap();
    assert_eq!(lift.shared.len(), DIM);
    assert_eq!(&lift.slot[..3], &[SWITCH, LINK, 0]);
    assert_eq!(lift.tolerance(2), TOL / 24.);
    assert_eq!(lift.tolerance(1), TOL);
}

#[test]
fn a_linked_third_moves_one_step_to_complete_a_large_private_sum() {
    // At the nearest float to one third, no binary64 slack leaves
    // less than 2^-26 in the sum. Either neighboring third works.
    let n = DIM + 3;
    let size = 2f64.powi(28);

    let mut lo = vec![0.; n];

    let mut hi = vec![1.; n];
    lo[1] = f64::NEG_INFINITY;
    hi[1] = f64::INFINITY;
    hi[2] = size;
    let terms = [(0, 0, -1.), (0, 1, 3.), (1, 1, size), (1, 2, 1.)]
        .into_iter()
        .chain((3..n).map(|j| (2, j, 1.)));

    let p = Problem::minimize(
        vec![0.; n],
        Csr::from_triplets(3, n, terms).unwrap(),
        Bounds::new(vec![0., size, 0.], vec![0., size, 1.]).unwrap(),
        Bounds::new(lo, hi).unwrap(),
    )
    .unwrap();

    let mut x = vec![0.; n];
    x[0] = 1.;
    x[1] = 1. / 3.;
    x[2] = size - x[1] * size;
    assert!(candidate(&p, x.clone(), &[0], TOL).is_none());
    let point = repair(&p, &[0], x.clone(), TOL, || false).unwrap();
    assert_eq!(point.x[0], 1.);
    assert_eq!((point.x[1] - x[1]).abs(), spacing(x[1]));
    assert!(candidate(&p, point.x, &[0], TOL).is_some());
}

#[test]
fn exchanging_two_shifted_switches_can_avoid_a_coarse_slack() {
    let p = Problem::minimize(
        vec![0.; 3],
        Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 2, 3.), (1, 0, -1.), (1, 1, -1.)]).unwrap(),
        Bounds::equal_to(vec![RHS - 3., -4.]).unwrap(),
        Bounds::new(vec![-3., 6., 0.], vec![-2., 7., f64::INFINITY]).unwrap(),
    )
    .unwrap();

    let x = vec![-3., 7., RHS / 3.];
    let ids = [1, 0];
    assert!(candidate(&p, x.clone(), &ids, TOL).is_none());
    let fixed = repair(&p, &ids, x, TOL, || false).unwrap();
    assert_eq!(fixed.x, [-2., 6., (RHS - 1.) / 3.]);
    assert_eq!(fixed.violation, 0.);
}

#[test]
fn repair_only_recovers_a_proved_price_and_never_promotes_a_limit() {
    let (p, x) = adjacent(0.);
    let project = |status, objective| {
        let mut answer = MilpSolution::presolve(status, Duration::ZERO);
        answer.best_bound = Some(objective);
        answer.incumbent = Some(Incumbent {
            x: vec![x[0]],
            objective,
            violation: 0.,
        });
        answer.postsolve_projection(
            Instant::now(),
            Duration::ZERO,
            &p,
            &[],
            &Settings {
                tolerance: TOL,
                ..Default::default()
            },
            |_, _| x.clone(),
        )
    };
    let answer = project(MilpStatus::Optimal, 0.);
    assert_eq!(answer.status, MilpStatus::Optimal);
    assert_eq!(answer.best_bound, Some(0.));
    assert_eq!(answer.incumbent.unwrap().objective, 0.);

    for failed in [
        project(MilpStatus::Optimal, 1.),
        project(MilpStatus::NodeLimit, 0.),
    ] {
        assert_eq!(failed.status, MilpStatus::NumericalError);
        assert!(failed.incumbent.is_none());
        assert!(failed.gap.is_none());
    }
}

#[test]
fn an_equal_cost_exchange_can_free_a_tight_shared_coordinate() {
    // At x=5, u=1, v=0 the controlled inequality is tight. Changing
    // both switches preserves their sum and opens five units of room.
    let p = Problem::minimize(
        vec![0.; 3],
        Csr::from_triplets(
            3,
            3,
            [(0, 0, 1.), (0, 1, -5.), (1, 1, 1.), (1, 2, 1.), (2, 0, 1.)],
        )
        .unwrap(),
        Bounds::new(vec![0., 1., 0.], vec![f64::INFINITY, 1., 10.]).unwrap(),
        Bounds::new(vec![0.; 3], vec![10., 1., 1.]).unwrap(),
    )
    .unwrap();

    let mut x = vec![5., 1., 0.];
    let ids = [1, 2];
    let lift = Lift::new(&p, &ids, TOL);
    lift.exchange(&mut x, &mut Vec::new(), &|| false);
    assert_eq!(x, [5., 0., 1.]);
    assert!(candidate(&p, x, &ids, 0.).is_some());
}

// Four shared columns and fourteen private slacks. Different odd
// divisors leave different rounding errors at the same scale.
#[test]
fn coupled_coarse_slacks_need_a_joint_move() {
    let rows = [
        [0, -5, 0, 0, 9, 1],
        [2, 0, -6, 5, 5, 3],
        [-11, 0, 0, 0, 7, 4],
        [0, -8, 5, 10, 11, 1],
        [0, 0, 0, -3, 11, 8],
        [-4, -4, 0, -2, 11, 0],
        [11, 7, -9, 6, 5, 2],
        [0, -3, 2, 5, 5, 0],
        [-9, 11, 7, 0, 7, 6],
        [6, 0, 6, 7, 7, 3],
        [-10, 5, 10, 4, 5, 1],
        [0, -4, -8, -9, 7, 3],
        [-3, 8, -9, -5, 7, 6],
        [-8, 10, -2, -5, 11, 7],
    ];

    let mut x = vec![384., 768., 768., 384.];
    let mut coeffs = Vec::new();
    let mut rhs = Vec::new();

    for (i, row) in rows.iter().enumerate() {
        let a = f64::from(row[4]);
        let slack = a * 100_000_000. + f64::from(row[5]);
        let mut side = slack;

        for (j, &v) in row[..4].iter().enumerate() {
            if v != 0 {
                let v = 512. * f64::from(v);
                coeffs.push((i, j, v));
                side += v * x[j];
            }
        }
        coeffs.push((i, x.len(), a));
        x.push(slack / a);
        rhs.push(side);
    }

    let p = Problem::minimize(
        vec![0.; x.len()],
        Csr::from_triplets(rows.len(), x.len(), coeffs).unwrap(),
        Bounds::equal_to(rhs).unwrap(),
        Bounds::nonnegative(x.len()),
    )
    .unwrap();
    assert!(candidate(&p, x.clone(), &[], TOL).is_none());
    let fixed = repair(&p, &[], x.clone(), TOL, || false).unwrap();
    assert!(
        fixed.x[..4]
            .iter()
            .zip(&x)
            .all(|(&v, &w)| (v - w).abs() <= TOL)
    );
    assert!(candidate(&p, fixed.x, &[], TOL).is_some());
}

// A nonnegative slack at zero exposes the original one-sided row.
// A positive interior slack can absorb the row displacement.
#[test]
fn polishing_reserves_room_only_on_exposed_sides() {
    let p = Problem::minimize(
        vec![0.; 3],
        Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 2, 1.)]).unwrap(),
        Bounds::equal_to(vec![4096., RHS]).unwrap(),
        Bounds::nonnegative(3),
    )
    .unwrap();
    let mut lift = Lift::new(&p, &[], TOL);
    lift.goal = Goal::Polish;
    assert!((0.5 * TOL..0.51 * TOL).contains(&lift.margin(0, TOL)));
    assert_eq!(lift.margin(1, TOL), TOL);
    let mut x = vec![4096. + 0.875 * TOL, 0., RHS - 4096.];
    assert!(candidate(&p, x.clone(), &[], TOL).is_some());
    assert!(!lift.has_margin(&x));
    x[0] = 4096. - TOL;
    lift.set_slack(0, &mut x);
    assert!(lift.has_margin(&x));
    let fixed = moves::Probes::default()
        .probe(
            &lift,
            vec![4096. + 0.875 * TOL, 0., RHS - 4096.],
            &[],
            0.,
            &|| false,
        )
        .unwrap();
    assert!(lift.has_margin(&fixed.x));
    assert!(candidate(&p, fixed.x, &[], TOL).is_some());
}
