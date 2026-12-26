//! LP certificates must survive an independent check in the input units.

use jkopt::{Bounds, Certificate, Csr, Precision, Problem, Settings, Solver, Status};

fn settings(precision: Precision) -> Settings {
    Settings {
        iteration_limit: 20_000,
        precision,
        ..Settings::default()
    }
}

#[test]
fn presolve_lifts_a_chain_of_bounds_and_rechecks_updates() {
    // x >= 3, y >= 2x, y <= 5.
    let model = Problem::minimize(
        vec![0.0; 2],
        Csr::from_triplets(2, 2, [(0, 0, 1.0), (1, 0, -2.0), (1, 1, 1.0)]).unwrap(),
        Bounds::at_least(vec![3.0, 0.0]).unwrap(),
        Bounds::at_most(vec![f64::INFINITY, 5.0]).unwrap(),
    )
    .unwrap();
    let mut solver = Solver::new(&model, settings(Precision::F64)).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Infeasible);
    assert_eq!(result.iterations, 0);
    let cert = result.certificate.unwrap();
    assert!(cert.verify(&model));
    let Certificate::Infeasible { ref y } = cert else {
        panic!("expected a separating ray")
    };
    assert!(y[1] > 0.0 && y[0] == 2.0 * y[1]);
    solver
        .set_row_bounds(Bounds::at_least(vec![2.0, 0.0]).unwrap())
        .unwrap();
    assert!(!cert.verify(solver.problem()));
    let next = solver.solve();
    assert_eq!(next.status, Status::Optimal);
    assert!(next.certificate.is_none());
}

#[test]
fn inconsistent_parallel_rows_yield_a_farkas_ray_in_both_precisions() {
    let model = Problem::maximize(
        vec![0.0; 2],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, -1.), (1, 0, 1.), (1, 1, -1.)]).unwrap(),
        Bounds::equal_to(vec![1., -1.]).unwrap(),
        Bounds::free(2),
    )
    .unwrap();

    for precision in [Precision::F32, Precision::F64] {
        let solution = Solver::new(&model, settings(precision)).unwrap().solve();
        assert_eq!(solution.status, Status::Infeasible);
        assert!(solution.iterations > 0);
        let cert = solution.certificate.unwrap();
        assert!(cert.verify(&model));
        let Certificate::Infeasible { y } = cert else {
            panic!("expected a separating ray")
        };
        assert!(y[0] > 0.0 && y[0] == -y[1]);
    }
}

#[test]
fn recession_needs_both_a_feasible_point_and_an_improving_direction() {
    let model = Problem::maximize(
        vec![1.0, 0.0],
        Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, -1.0)]).unwrap(),
        Bounds::equal_to(vec![0.0]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap()
    .with_offset(42.0)
    .unwrap();

    for precision in [Precision::F32, Precision::F64] {
        let mut solver = Solver::new(&model, settings(precision)).unwrap();
        let solution = solver.solve();
        assert_eq!(solution.status, Status::Unbounded);
        let cert = solution.certificate.unwrap();
        assert!(cert.verify(&model));
        let Certificate::Unbounded {
            ref direction,
            ref feasible,
        } = cert
        else {
            panic!("expected a recession ray")
        };
        assert!(direction[0] > 0.0 && direction[0] == direction[1]);
        assert!(feasible[0] >= 0.0 && feasible[0] == feasible[1]);
        solver
            .set_var_bounds(Bounds::new(vec![0.0; 2], vec![2.0; 2]).unwrap())
            .unwrap();
        assert!(!cert.verify(solver.problem()));
        assert_eq!(solver.solve().status, Status::Optimal);
    }

    for (feasible, direction) in [
        (vec![1., 0.], vec![1., 1.]),
        (vec![0., 0.], vec![1., 0.]),
        (vec![0., 0.], vec![0., 0.]),
        (vec![], vec![1., 1.]),
    ] {
        assert!(
            !Certificate::Unbounded {
                feasible,
                direction
            }
            .verify(&model)
        );
    }
}

#[test]
fn tiny_prices_on_infinite_bounds_still_matter() {
    let model = Problem::minimize(
        vec![0.0],
        Csr::from_triplets(1, 1, [(0, 0, 1e-15)]).unwrap(),
        Bounds::at_least(vec![1.0]).unwrap(),
        Bounds::nonnegative(1),
    )
    .unwrap();

    for y in [
        vec![],
        vec![1.0],
        vec![0.0],
        vec![-1.0],
        vec![f64::NAN],
        vec![f64::INFINITY],
    ] {
        assert!(!Certificate::Infeasible { y }.verify(&model));
    }
}

#[test]
fn empty_columns_follow_the_current_objective_and_bounds() {
    let model = Problem::minimize(
        vec![2.0],
        Csr::from_triplets(0, 1, []).unwrap(),
        Bounds::free(0),
        Bounds::new(vec![-3.], vec![4.]).unwrap(),
    )
    .unwrap();
    let mut solver = Solver::new(&model, settings(Precision::F64)).unwrap();
    let result = solver.solve();
    assert_eq!((result.iterations, result.objective), (0, -6.));
    solver.set_objective(vec![-1.]).unwrap();
    assert_eq!(solver.solve().x, [4.]);
    solver.set_var_bounds(Bounds::nonnegative(1)).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Unbounded);
    assert!(result.certificate.unwrap().verify(solver.problem()));
}

#[cfg(feature = "direct")]
#[test]
fn direct_lp_checks_the_same_certificates() {
    let model = Problem::minimize(
        vec![-1.0],
        Csr::from_triplets(1, 1, [(0, 0, 1.0)]).unwrap(),
        Bounds::at_most(vec![-1.0]).unwrap(),
        Bounds::nonnegative(1),
    )
    .unwrap();
    let mut solver = Solver::new_direct(&model, settings(Precision::F64)).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Infeasible);
    assert!(result.certificate.unwrap().verify(&model));
    solver.set_row_bounds(Bounds::free(1)).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Unbounded);
    assert!(result.certificate.unwrap().verify(solver.problem()));
}

#[test]
fn cancellation_must_not_hide_a_nonzero_coefficient() {
    // The middle term is lost in a naive product with [1, 1, 1].
    let a = Csr::from_triplets(
        3,
        2,
        [
            (0, 0, 1e16),
            (0, 1, -1e16),
            (1, 0, 1.0),
            (2, 0, -1e16),
            (2, 1, 1e16),
        ],
    )
    .unwrap();

    let feasible = Problem::minimize(
        vec![0.; 2],
        a.clone(),
        Bounds::at_least(vec![0., 1., 0.]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap();
    assert!(!Certificate::Infeasible { y: vec![1.; 3] }.verify(&feasible));
    let bounded = Problem::maximize(
        vec![0., 1., 0.],
        a.transpose(),
        Bounds::at_most(vec![0.; 2]).unwrap(),
        Bounds::nonnegative(3),
    )
    .unwrap();
    assert!(
        !Certificate::Unbounded {
            feasible: vec![0.; 3],
            direction: vec![1.; 3]
        }
        .verify(&bounded)
    );
}

#[test]
fn residual_beyond_compensated_precision_rejects_both_parts_of_a_half_line() {
    let small = 2_f64.powi(-60);
    let model = Problem::minimize(
        vec![0., 0., 0., 0., 0., -1.],
        Csr::from_triplets(
            1,
            6,
            [
                (0, 0, 1.),
                (0, 1, small),
                (0, 2, small),
                (0, 3, -1.),
                (0, 4, -small),
            ],
        )
        .unwrap(),
        Bounds::equal_to(vec![0.]).unwrap(),
        Bounds::nonnegative(6),
    )
    .unwrap();

    let valid = vec![1., 1., 0., 1., 1., 1.];
    let mut invalid = valid.clone();
    invalid[2] = small;
    let verifies = |feasible, direction| {
        Certificate::Unbounded {
            feasible,
            direction,
        }
        .verify(&model)
    };

    assert!(verifies(valid.clone(), valid.clone()));
    assert!(!verifies(invalid.clone(), valid.clone()));
    assert!(!verifies(valid, invalid));
}

#[test]
fn underflow_does_not_make_a_direction_feasible() {
    let bounded = Problem::minimize(
        vec![-1.0],
        Csr::from_triplets(1, 1, [(0, 0, 1e-200)]).unwrap(),
        Bounds::at_most(vec![0.0]).unwrap(),
        Bounds::nonnegative(1),
    )
    .unwrap();
    assert!(
        !Certificate::Unbounded {
            feasible: vec![0.0],
            direction: vec![1e-200]
        }
        .verify(&bounded)
    );
}

#[test]
fn a_small_price_needs_a_bound_implied_by_the_current_rows() {
    // Subtracting the last two rows gives epsilon * x >= 1.
    let model = |upper| {
        Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(
                3,
                3,
                [
                    (0, 0, 1.),
                    (1, 0, 1. + f64::EPSILON),
                    (1, 1, 1.),
                    (1, 2, 1.),
                    (2, 0, 1.),
                    (2, 1, 1.),
                    (2, 2, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, 1., f64::NEG_INFINITY],
                vec![upper, f64::INFINITY, 0.],
            )
            .unwrap(),
            Bounds::free(3),
        )
        .unwrap()
    };

    let proof = Certificate::Infeasible {
        y: vec![0., 1., -1.],
    };
    assert!(proof.verify(&model(10.)));
    assert!(!proof.verify(&model(f64::INFINITY)));
}
