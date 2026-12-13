//! Public QP and affine cone contracts.

use jkopt::{
    Bounds, Csr, Precision, Problem, ProblemError, SecondOrderCone, Settings, Solver, Status,
};

fn settings(precision: Precision) -> Settings {
    Settings {
        precision,
        tolerance: 1e-8,
        iteration_limit: 100_000,
        ..Settings::default()
    }
}

#[test]
fn bounded_quadratic_agrees_across_precisions_and_objective_senses() {
    for precision in [Precision::F32, Precision::F64] {
        check_quadratic(settings(precision));
    }
}

#[cfg(feature = "wgpu")]
#[test]
fn smooth_steps_on_gpu_match_the_bounded_optimum() {
    check_quadratic(Settings {
        device: jkopt::Device::Wgpu,
        ..settings(Precision::F32)
    });
}

fn check_quadratic(options: Settings) {
    for sign in [1.0, -1.0] {
        let constructor = if sign > 0.0 {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let problem = constructor(
            vec![-5.0 * sign, -5.0 * sign],
            Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)]).unwrap(),
            Bounds::at_most(vec![2.0]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_quadratic(
            Csr::from_triplets(
                2,
                2,
                [
                    (0, 0, 2.0 * sign),
                    (0, 1, sign),
                    (1, 0, sign),
                    (1, 1, 2.0 * sign),
                ],
            )
            .unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new(&problem, options.clone()).unwrap();
        let answer = solver.solve();
        assert_eq!(answer.status, Status::Optimal, "{answer:?}");
        assert!(answer.x.iter().all(|x| (x - 1.0).abs() < 1e-6));
        assert!((answer.y[0] + 2.0 * sign).abs() < 1e-6);
        assert!((answer.objective + 7.0 * sign).abs() < 1e-6);
        assert!((answer.objective - problem.objective_value(&answer.x)).abs() < 1e-12);
        assert_eq!(solver.solve().iterations, 0);
        solver.set_objective(vec![-2.0 * sign, -sign]).unwrap();
        let updated = solver.solve();
        assert_eq!(updated.status, Status::Optimal, "{updated:?}");
        assert!((updated.x[0] - 1.0).abs() < 1e-6);
        assert!(updated.x[1].abs() < 1e-6);
    }
}

#[test]
fn affine_cone_checks_primal_and_dual_in_original_units() {
    let problem = Problem::minimize(
        vec![-1.0],
        Csr::from_triplets(3, 1, [(1, 0, 1.0)]).unwrap(),
        Bounds::free(3),
        Bounds::free(1),
    )
    .unwrap()
    .with_cones(vec![
        SecondOrderCone::new(0, vec![1.0, 0.25, 0.75]).unwrap(),
    ])
    .unwrap()
    .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 0.5)]).unwrap())
    .unwrap();

    let optimum = (1.0_f64 - 0.75_f64.powi(2)).sqrt() - 0.25;

    for precision in [Precision::F32, Precision::F64] {
        let mut solver = Solver::new(&problem, settings(precision)).unwrap();
        let answer = solver.solve();
        assert_eq!(answer.status, Status::Optimal, "{answer:?}");
        assert!((answer.x[0] - optimum).abs() < 1e-6);
        assert!(answer.y[0] >= answer.y[1].hypot(answer.y[2]) - 1e-7);
        assert!((answer.objective - answer.dual_objective).abs() < 1e-7);
        assert!(matches!(
            solver.set_row_bounds(Bounds::at_most(vec![1.0, 1.0, 1.0]).unwrap()),
            Err(ProblemError::InvalidCone { first_row: 0 })
        ));
        assert_eq!(solver.solve().iterations, 0);
    }
}

#[test]
fn overlapping_and_out_of_range_cones_are_rejected() {
    let problem = Problem::minimize(
        vec![1.0],
        Csr::from_triplets(4, 1, []).unwrap(),
        Bounds::free(4),
        Bounds::free(1),
    )
    .unwrap();

    let block = SecondOrderCone::new(0, vec![0.0; 3]).unwrap();
    let overlapping = SecondOrderCone::new(2, vec![0.0; 2]).unwrap();
    let out_of_range = SecondOrderCone::new(3, vec![0.0; 2]).unwrap();
    assert!(
        problem
            .clone()
            .with_cones(vec![overlapping, block])
            .is_err()
    );
    assert!(problem.with_cones(vec![out_of_range]).is_err());
}

#[test]
fn large_cone_values_cannot_hide_an_infeasible_point() {
    let problem = |entries, offset| {
        Problem::minimize(
            vec![0.0],
            Csr::from_triplets(2, 1, entries).unwrap(),
            Bounds::free(2),
            Bounds::free(1),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(0, offset).unwrap()])
        .unwrap()
    };

    let options = Settings {
        iteration_limit: 0,
        ..Settings::default()
    };

    let big_offset = problem(vec![(1, 0, 100.0)], vec![0.0, 1.5e154]);
    let answer = Solver::new(&big_offset, options.clone()).unwrap().solve();
    assert_eq!(answer.status, Status::IterationLimit);
    assert!((answer.residuals.primal - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-14);

    let big_activity = problem(vec![(0, 0, 1e150), (1, 0, 2e150)], vec![0.0; 2]);
    let mut solver = Solver::new(&big_activity, options).unwrap();
    solver.warm_start(&[1e160], &[0.0; 2]).unwrap();
    assert_eq!(solver.solve().status, Status::NumericalError);
}

#[test]
fn quadratic_dual_residual_uses_original_stationarity_scale() {
    let problem = Problem::minimize(
        vec![0.0],
        Csr::from_triplets(1, 1, [(0, 0, 1.0)]).unwrap(),
        Bounds::equal_to(vec![10.0]).unwrap(),
        Bounds::free(1),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 1.0)]).unwrap())
    .unwrap();

    let options = Settings {
        iteration_limit: 0,
        ..Settings::default()
    };
    let mut solver = Solver::new(&problem, options).unwrap();
    solver.warm_start(&[10.0], &[9.0]).unwrap();
    let answer = solver.solve();
    assert_eq!(answer.status, Status::IterationLimit);
    assert!((answer.residuals.dual - 1.0 / 11.0).abs() < 1e-14);
}

#[cfg(feature = "direct")]
#[test]
fn direct_session_reuses_the_returned_maximization_point_after_updates() {
    let problem = Problem::maximize(
        vec![4.0],
        Csr::from_triplets(1, 1, [(0, 0, 1.0)]).unwrap(),
        Bounds::at_most(vec![1.0]).unwrap(),
        Bounds::free(1),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, -2.0)]).unwrap())
    .unwrap();
    let mut solver = Solver::new_direct(&problem, settings(Precision::F64)).unwrap();
    let initial = solver.solve();
    assert_eq!(initial.status, Status::Optimal);
    assert!((initial.y[0] - 2.0).abs() < 1e-6);
    assert_eq!(solver.solve().iterations, 0);

    solver.set_objective(vec![3.0]).unwrap();
    solver
        .set_row_bounds(Bounds::at_most(vec![2.0]).unwrap())
        .unwrap();
    let updated = solver.solve();
    assert_eq!(updated.status, Status::Optimal);
    assert!((updated.x[0] - 1.5).abs() < 1e-6);
    assert!(updated.y[0].abs() < 1e-6);
    assert_eq!(solver.solve().iterations, 0);
}
