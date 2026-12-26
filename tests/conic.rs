//! Public QP and affine cone contracts.

#[path = "conic/displacement.rs"]
mod displacement;
#[path = "conic/ellipsoid_separation.rs"]
mod ellipsoid_separation;
#[path = "conic/gpu_projection.rs"]
mod gpu_projection;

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

        solver
            .set_row_bounds(Bounds::new(vec![3.0], vec![4.0]).unwrap())
            .unwrap();
        solver
            .set_var_bounds(Bounds::new(vec![0.25, 0.5], vec![1.25, 2.5]).unwrap())
            .unwrap();
        let bounded = solver.solve();
        assert_eq!(bounded.status, Status::Optimal, "{bounded:?}");
        assert!((bounded.x[0] - 1.25).abs() < 1e-6);
        assert!((bounded.x[1] - 1.75).abs() < 1e-6);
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
fn cone_far_from_balance_converges_and_follows_new_bounds() {
    check_rebalance(settings(Precision::F64));
}

#[cfg(feature = "wgpu")]
#[test]
fn gpu_cone_rebalances_and_follows_new_bounds() {
    check_rebalance(Settings {
        device: jkopt::Device::Wgpu,
        ..settings(Precision::F32)
    });
}

fn check_rebalance(options: Settings) {
    // t ≥ ‖(s, w)‖ with rows that fix t − s = 2e-3 and w = 1, so
    // (t − s)(t + s) ≥ 1 and the least t + s is 500. At the optimum t + s and
    // t − s differ by a factor of 2.5e5, as in the CBLIB sched models.
    let inf = f64::INFINITY;
    let problem = |lower: Vec<f64>| {
        Problem::minimize(
            vec![1.0, 1.0, 0.0],
            Csr::from_triplets(
                5,
                3,
                [
                    (0, 0, 1.0),
                    (0, 1, -1.0),
                    (1, 0, 1.0),
                    (2, 1, 1.0),
                    (3, 2, 1.0),
                    (4, 2, 1.0),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![2e-3, -inf, -inf, -inf, 1.0],
                vec![2e-3, inf, inf, inf, 1.0],
            )
            .unwrap(),
            Bounds::new(lower, vec![inf; 3]).unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(1, vec![0.0; 3]).unwrap()])
        .unwrap()
    };

    let options = Settings {
        iteration_limit: 20_000,
        ..options
    };
    let mut solver = Solver::new(&problem(vec![-inf; 3]), options).unwrap();
    let answer = solver.solve();
    assert_eq!(answer.status, Status::Optimal, "{answer:?}");
    assert!((answer.x[0] - 250.001).abs() < 1e-4, "{answer:?}");
    assert!((answer.x[1] - 249.999).abs() < 1e-4, "{answer:?}");
    assert!((answer.objective - answer.dual_objective).abs() < 1e-6);

    // Bounding s below by 300 leaves the cone slack. The resumed session must
    // stop treating s as free.
    solver
        .set_var_bounds(Bounds::new(vec![-inf, 300.0, -inf], vec![inf; 3]).unwrap())
        .unwrap();
    let bounded = solver.solve();
    assert_eq!(bounded.status, Status::Optimal, "{bounded:?}");
    assert!((bounded.x[0] - 300.002).abs() < 1e-4, "{bounded:?}");
    assert!((bounded.x[1] - 300.0).abs() < 1e-4, "{bounded:?}");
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
fn a_large_inactive_cone_cannot_mask_a_violated_block() {
    let problem = Problem::minimize(
        vec![0.0],
        Csr::from_triplets(4, 1, [(1, 0, 1.0)]).unwrap(),
        Bounds::free(4),
        Bounds::free(1),
    )
    .unwrap()
    .with_cones(vec![
        SecondOrderCone::new(0, vec![0.0, 1.0]).unwrap(),
        SecondOrderCone::new(2, vec![1e12, 0.0]).unwrap(),
    ])
    .unwrap();

    for precision in [Precision::F32, Precision::F64] {
        let options = Settings {
            iteration_limit: 0,
            ..settings(precision)
        };
        let initial = Solver::new(&problem, options).unwrap().solve();
        assert_eq!(initial.status, Status::IterationLimit, "{initial:?}");
        assert!(initial.residuals.primal > 0.3);

        let answer = Solver::new(&problem, settings(precision)).unwrap().solve();
        assert_eq!(answer.status, Status::Optimal, "{answer:?}");
        assert!((answer.x[0] + 1.0).abs() < 3e-8);
    }
}

#[test]
fn a_remote_row_cannot_mask_a_quadratic_constraint_violation() {
    let problem = Problem::minimize(
        vec![0.0],
        Csr::from_triplets(2, 1, [(0, 0, 1.0), (1, 0, 1.0)]).unwrap(),
        Bounds::at_most(vec![-1.0, 1e12]).unwrap(),
        Bounds::free(1),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 1.0)]).unwrap())
    .unwrap();

    let options = Settings {
        iteration_limit: 0,
        ..Settings::default()
    };
    let initial = Solver::new(&problem, options).unwrap().solve();
    assert_eq!(initial.status, Status::IterationLimit, "{initial:?}");
    assert_eq!(initial.residuals.primal, 0.5);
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

#[cfg(feature = "wgpu")]
#[test]
fn batched_gpu_cones_with_box_rows_and_changing_costs() {
    check_cones(jkopt::Device::Wgpu, Precision::F32);
}

#[cfg(feature = "cuda")]
#[test]
#[ignore = "requires an NVIDIA GPU"]
fn cuda_quadratics_and_mixed_cone_batches() {
    for precision in [Precision::F32, Precision::F64] {
        check_quadratic(Settings {
            device: jkopt::Device::Cuda,
            ..settings(precision)
        });
        check_cones(jkopt::Device::Cuda, precision);
        check_long_cones(jkopt::Device::Cuda, precision);
    }
}

#[cfg(any(feature = "wgpu", feature = "cuda"))]
fn check_cones(device: jkopt::Device, precision: Precision) {
    // Each independent cone imposes |x + offset| <= radius, with a
    // third coordinate to exercise nontrivial tail norms. A separate row
    // limits x from above. Vary both the branch and the cone placement.
    let count = 137;
    let mut entries = Vec::new();
    let mut cones = Vec::new();

    let mut upper = vec![f64::INFINITY; count * 4];
    let mut expected = Vec::new();

    for i in 0..count {
        let row = 4 * i;
        let offset = f64::from(u32::try_from(i % 9).unwrap()) / 20.0;
        entries.extend([(row, i, 1.0), (row + 2, i, 1.0)]);
        upper[row] = 0.5;
        cones.push(SecondOrderCone::new(row + 1, vec![1.0, offset, 0.6]).unwrap());
        expected.push(((0.8 - offset).min(0.5), -0.8 - offset));
    }

    let linear = Problem::minimize(
        vec![-1.0; count],
        Csr::from_triplets(count * 4, count, entries).unwrap(),
        Bounds::at_most(upper).unwrap(),
        Bounds::free(count),
    )
    .unwrap()
    .with_cones(cones)
    .unwrap();
    let smooth = linear
        .clone()
        .with_quadratic(Csr::from_triplets(count, count, (0..count).map(|i| (i, i, 0.25))).unwrap())
        .unwrap();

    for problem in [linear, smooth] {
        let mut solver = Solver::new(
            &problem,
            Settings {
                device,
                iteration_limit: 5000,
                ..settings(precision)
            },
        )
        .unwrap();

        for sign in [-1.0, 1.0, -1e4, 1e4] {
            solver.set_objective(vec![sign; count]).unwrap();
            let solution = solver.solve();
            assert_eq!(
                solution.status,
                Status::Optimal,
                "cost {sign}, {:?}",
                solution.residuals
            );

            for (i, (&x, &(hi, lo))) in solution.x.iter().zip(&expected).enumerate() {
                let target = if sign < 0.0 { hi } else { lo };
                assert!((x - target).abs() < 1e-6, "block {i}, {x} vs {target}");
            }
        }
    }
}

#[cfg(feature = "direct")]
#[test]
fn stiff_quadratic_tracks_changed_equalities() {
    let problem = Problem::minimize(
        vec![0.0; 2],
        Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)]).unwrap(),
        Bounds::equal_to(vec![3.0]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, 1e4), (1, 1, 2e4)]).unwrap())
    .unwrap();
    let mut solver = Solver::new_direct(&problem, settings(Precision::F64)).unwrap();

    for total in [3.0, 6.0, 1.0] {
        solver
            .set_row_bounds(Bounds::equal_to(vec![total]).unwrap())
            .unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!((result.x[0] - 2.0 * total / 3.0).abs() < 1e-6);
        assert!((result.x[1] - total / 3.0).abs() < 1e-6);
    }
}

#[cfg(feature = "wgpu")]
#[test]
fn gpu_long_cones_mix_with_scalar_rows_and_partial_groups() {
    check_long_cones(jkopt::Device::Wgpu, Precision::F32);
}

#[cfg(any(feature = "wgpu", feature = "cuda"))]
fn check_long_cones(device: jkopt::Device, precision: Precision) {
    // The optimum for each head is the norm of its constant tail. Include
    // a partial last workgroup, an all-zero tail and a short cone.
    let mut cones = Vec::new();
    let mut entries = vec![(0, 0, 1.)];
    let mut expected = Vec::new();
    let mut row = 1;

    for (col, len) in [1031, 3, 2048, 4099].into_iter().enumerate() {
        let mut offset = vec![0.; len + 1];

        if col != 2 {
            for (i, value) in offset[1..].iter_mut().enumerate() {
                *value = if i % 5 == 0 { -0.125 } else { 0.25 };
            }
        }

        expected.push(offset.iter().map(|x| x * x).sum::<f64>().sqrt());
        cones.push(SecondOrderCone::new(row, offset).unwrap());
        entries.push((row, col, 1.));
        row += len + 1;
    }
    let mut upper = vec![f64::INFINITY; row];
    upper[0] = 20.;
    let p = Problem::minimize(
        vec![1.; 4],
        Csr::from_triplets(row, 4, entries).unwrap(),
        Bounds::at_most(upper).unwrap(),
        Bounds::free(4),
    )
    .unwrap()
    .with_cones(cones)
    .unwrap();

    let mut solver = Solver::new(
        &p,
        Settings {
            device,
            precision,
            tolerance: 1e-5,
            iteration_limit: 2048,
            ..Settings::default()
        },
    )
    .unwrap();

    for price in [1., 0.25] {
        solver.set_objective(vec![price; 4]).unwrap();
        let answer = solver.solve();
        assert_eq!(answer.status, Status::Optimal, "{:?}", answer.residuals);
        for (&x, &target) in answer.x.iter().zip(&expected) {
            assert!((x - target).abs() <= 1e-3, "{x} vs {target}");
        }
    }
}

#[cfg(feature = "direct")]
#[test]
fn small_second_differences_do_not_certify_a_concave_fit() {
    // The unconstrained fit has perfect stationarity and gap. Its 2047
    // violations together have norm below 1e-4. The nearest convex fit
    // to a symmetric concave parabola is its constant mean.
    let n = 2049;
    let target: Vec<_> = (0..n)
        .map(|i| 1. - (i as f64 / 1024. - 1.).powi(2))
        .collect();

    let expected = target.iter().sum::<f64>() / n as f64;
    let rows = (0..n - 2).flat_map(|i| [(i, i, 1.), (i, i + 1, -2.), (i, i + 2, 1.)]);
    let p = Problem::minimize(
        target.iter().map(|v| -v).collect(),
        Csr::from_triplets(n - 2, n, rows).unwrap(),
        Bounds::at_least(vec![0.; n - 2]).unwrap(),
        Bounds::free(n),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|i| (i, i, 1.))).unwrap())
    .unwrap();

    let mut solver = Solver::new_direct(
        &p,
        Settings {
            tolerance: 1e-4,
            iteration_limit: 512,
            ..Settings::default()
        },
    )
    .unwrap();
    solver.warm_start(&target, &vec![0.; n - 2]).unwrap();
    let fit = solver.solve();
    assert_eq!(fit.status, Status::Optimal);
    assert!(fit.iterations > 0);
    assert!(fit.x.iter().all(|&x| (x - expected).abs() < 1e-3));
    assert_eq!(solver.solve().iterations, 0);
}

#[cfg(feature = "direct")]
#[test]
fn weighted_convex_regression_recovers_multiple_linear_segments() {
    // Construct weighted least squares from a known primal-dual pair.
    let n = 33;
    let x: Vec<_> = (0..n)
        .map(|i| (i as f64 - 8.).abs() + 0.5 * (i as f64 - 20.).abs())
        .collect();

    let weights: Vec<_> = (0..n).map(|i| 1. + (i % 4) as f64).collect();
    let mut cost: Vec<_> = weights.iter().zip(&x).map(|(q, v)| -q * v).collect();

    for i in 1..n - 1 {
        if i != 8 && i != 20 {
            cost[i - 1] += 1.;
            cost[i] -= 2.;
            cost[i + 1] += 1.;
        }
    }

    let rows = (0..n - 2).flat_map(|i| [(i, i, 1.), (i, i + 1, -2.), (i, i + 2, 1.)]);
    let p = Problem::minimize(
        cost.clone(),
        Csr::from_triplets(n - 2, n, rows).unwrap(),
        Bounds::at_least(vec![0.; n - 2]).unwrap(),
        Bounds::free(n),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|i| (i, i, weights[i]))).unwrap())
    .unwrap();

    let mut solver = Solver::new_direct(
        &p,
        Settings {
            tolerance: 1e-9,
            iteration_limit: 32,
            ..Settings::default()
        },
    )
    .unwrap();

    for scale in [1., 2.] {
        solver
            .set_objective(cost.iter().map(|c| c * scale).collect())
            .unwrap();
        let fit = solver.solve();
        assert_eq!(fit.status, Status::Optimal);
        assert!(
            fit.x
                .iter()
                .zip(&x)
                .all(|(v, w)| (v - scale * w).abs() < 1e-8)
        );
    }
}

#[test]
fn family_constructors_check_the_model_before_device_setup() {
    use jkopt::SettingsError;

    let lp = Problem::minimize(
        vec![-1.],
        Csr::from_triplets(2, 1, [(1, 0, 1.)]).unwrap(),
        Bounds::free(2),
        Bounds::new(vec![0.], vec![2.]).unwrap(),
    )
    .unwrap();
    let qp = lp
        .clone()
        .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap())
        .unwrap();
    let cone = qp
        .clone()
        .with_cones(vec![SecondOrderCone::new(0, vec![1., 0.]).unwrap()])
        .unwrap();

    let options = settings(Precision::F32);

    for result in [
        Solver::new_lp(&qp, options.clone()),
        Solver::new_lp(&cone, options.clone()),
        Solver::new_qp(&lp, options.clone()),
        Solver::new_qp(&cone, options.clone()),
        Solver::new_socp(&qp, options.clone()),
    ] {
        assert!(matches!(result, Err(SettingsError::ProblemMismatch)));
    }

    for (mut solver, expected) in [
        (Solver::new_lp(&lp, options.clone()).unwrap(), 2.),
        (Solver::new_qp(&qp, options.clone()).unwrap(), 1.),
        (Solver::new_socp(&cone, options).unwrap(), 1.),
    ] {
        let solution = solver.solve();
        assert_eq!(solution.status, Status::Optimal);
        assert!((solution.x[0] - expected).abs() < 1e-6);
    }
}

// min t + v/4 + 7, with u + v >= demand, (t + 1, u) in K,
// 0 <= v <= 1 and t <= 2. At demand 3 the optimum is (1, 2, 1).
fn mixed_cone(demand: f64, maximize: bool) -> Problem {
    let a = Csr::from_triplets(
        4,
        3,
        [(0, 1, 1.), (0, 2, 1.), (1, 0, 1.), (2, 1, 1.), (3, 0, 1.)],
    )
    .unwrap();

    let inf = f64::INFINITY;
    let rows = Bounds::new(vec![demand, -inf, -inf, -inf], vec![inf, inf, inf, 2.]).unwrap();
    let vars = Bounds::new(vec![-inf, -inf, 0.], vec![inf, inf, 1.]).unwrap();

    if maximize {
        Problem::maximize(vec![-1., 0., -0.25], a, rows, vars)
    } else {
        Problem::minimize(vec![1., 0., 0.25], a, rows, vars)
    }
    .unwrap()
    .with_offset(7.)
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(1, vec![1., 0.]).unwrap()])
    .unwrap()
}

#[test]
fn conic_bounds_replay_in_original_units_for_both_senses() {
    for maximize in [false, true] {
        let p = mixed_cone(3., maximize);
        let result = Solver::new(&p, settings(Precision::F64)).unwrap().solve();
        assert_eq!(result.status, Status::Optimal);
        let proof = jkopt::SocpCertificate::recover(&p, &result.x, &result.y, 1e-6).unwrap();
        let value = if maximize { 5.75 } else { 8.25 };
        let (lo, hi) = proof.verify(&p, 1e-6).unwrap();
        assert!(lo <= value && hi >= value);

        for tolerance in [f64::NAN, -1., f64::INFINITY] {
            assert!(proof.verify(&p, tolerance).is_none());
        }

        for (index, bad) in [(0, 3.), (1, 0.), (2, 2.), (2, f64::NAN)] {
            let mut corrupted = proof.clone();
            corrupted.x[index] = bad;
            assert!(corrupted.verify(&p, 10.).is_none());
        }

        let mut bad_price = proof.clone();
        bad_price.y[1] = 0.;
        assert!(bad_price.verify(&p, 1e-6).is_none());
        bad_price.y.clear();
        assert!(bad_price.verify(&p, 1e-6).is_none());
        assert!(proof.verify(&mixed_cone(4., maximize), 1e-6).is_none());
    }
}

#[test]
fn only_a_verified_ray_establishes_conic_infeasibility() {
    let p = mixed_cone(5., false);
    let limited = Settings {
        iteration_limit: 0,
        ..settings(Precision::F64)
    };
    let stopped = Solver::new(&p, limited).unwrap().solve();
    assert_eq!(stopped.status, Status::IterationLimit);
    assert!(stopped.certificate.is_none());
    let result = Solver::new(&p, settings(Precision::F64)).unwrap().solve();
    assert_eq!(result.status, Status::Infeasible, "{result:?}");
    let proof = result.certificate.unwrap();
    assert!(proof.verify(&p));
    assert!(!proof.verify(&mixed_cone(4., false)));

    let valid = jkopt::Certificate::Infeasible {
        y: vec![1., 1., -1., -1.],
    };
    assert!(valid.verify(&p));

    for y in [
        vec![1., 1., -1., -1.0_f64.next_up()],
        vec![1., 0., -1., 0.],
        vec![f64::NAN; 4],
        vec![],
    ] {
        assert!(!jkopt::Certificate::Infeasible { y }.verify(&p));
    }
}

#[test]
fn conic_replay_rejects_sub_ulp_violations_and_overflow() {
    let model = |tail| {
        Problem::minimize(
            vec![0.],
            Csr::from_triplets(3, 1, [(1, 0, 1.)]).unwrap(),
            Bounds::free(3),
            Bounds::free(1),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(0, vec![1., 0., tail]).unwrap()])
        .unwrap()
    };

    let mut proof = jkopt::SocpCertificate {
        x: vec![1.],
        y: vec![0.; 3],
    };
    assert_eq!(proof.verify(&model(0.), 0.), Some((0., 0.)));

    for tail in [1e-10, f64::MIN_POSITIVE, f64::MAX] {
        assert!(proof.verify(&model(tail), 1.).is_none());
    }

    proof.x.clear();
    assert!(proof.verify(&model(0.), 0.).is_none());
}

#[cfg(feature = "hooks")]
#[test]
fn hook_tracks_original_cone_coordinates() {
    let p = Problem::minimize(
        vec![1.],
        Csr::from_triplets(2, 1, [(0, 0, 1.)]).unwrap(),
        Bounds::free(2),
        Bounds::free(1),
    )
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, vec![1., 5.]).unwrap()])
    .unwrap();

    let options = settings(Precision::F64);
    let plain = Solver::new(&p, options.clone()).unwrap().solve();
    let mut trace = Vec::new();
    let result = Solver::new(&p, options)
        .unwrap()
        .solve_with_hook(|_, x| {
            trace.push(x[0]);
            true
        })
        .unwrap();
    assert_eq!(trace.len() as u64, plain.iterations);
    assert_eq!(trace.last(), Some(&plain.x[0]));
    assert_eq!(result.x, plain.x);
}

#[test]
fn diagonal_box_prices_survive_extreme_scales_and_edits() {
    let q = Csr::from_triplets(2, 2, [(0, 0, 1e-20), (1, 1, 1e155)]).unwrap();
    let p = Problem::minimize(
        vec![-1e-8, -1e155],
        Csr::from_triplets(0, 2, []).unwrap(),
        Bounds::free(0),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(q)
    .unwrap();

    for (limit, time, status) in [
        (0, None, Status::IterationLimit),
        (10, Some(std::time::Duration::ZERO), Status::TimeLimit),
    ] {
        let settings = Settings {
            iteration_limit: limit,
            time_limit: time,
            ..Settings::default()
        };
        let mut solver = Solver::new_qp(&p, settings).unwrap();
        solver.set_objective(vec![-1e-8, 0.]).unwrap();
        assert_eq!(solver.solve().status, status);
    }

    let mut solver = Solver::new_qp(&p, Settings::default()).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert!((result.x[0] - 1e12).abs() < 1e-3);
    assert_eq!(result.x[1], 1.);
    solver.set_objective(vec![-1e-8, 0.]).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert!((result.objective + 5000.).abs() < 1e-10);
    assert_eq!(solver.solve().iterations, 0);
}

#[test]
fn only_flat_coordinates_can_support_a_quadratic_box_ray() {
    let p = Problem::maximize(
        vec![1., 1e-8],
        Csr::from_triplets(0, 2, []).unwrap(),
        Bounds::free(0),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, -1.)]).unwrap())
    .unwrap();
    let result = Solver::new_qp(&p, Settings::default()).unwrap().solve();
    assert_eq!(result.status, Status::Unbounded);
    assert!(result.certificate.unwrap().verify(&p));
    let invalid = jkopt::Certificate::Unbounded {
        feasible: vec![0.; 2],
        direction: vec![1., 0.],
    };
    assert!(!invalid.verify(&p));
}

#[cfg(feature = "direct")]
#[test]
fn independent_quadratic_budgets_recover_prices_across_linear_jumps() {
    let n = 30;
    let a = Csr::from_triplets(n / 3, n, (0..n).map(|j| (j / 3, j, [1., -2., 1.][j % 3]))).unwrap();
    let q = Csr::from_triplets(n, n, (0..n).map(|j| (j, j, [1., 2., 0.][j % 3]))).unwrap();
    let p = Problem::minimize(
        [0., 0., 2.].repeat(n / 3),
        a,
        Bounds::at_least(vec![6.; n / 3]).unwrap(),
        Bounds::new([0., -3., 0.].repeat(n / 3), [1., 0., 2.].repeat(n / 3)).unwrap(),
    )
    .unwrap()
    .with_quadratic(q)
    .unwrap();

    let mut solver = Solver::new_auto(&p, settings(Precision::F64)).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.x, [1., -2., 1.].repeat(n / 3));
    assert_eq!(result.y, vec![2.; n / 3]);
    solver
        .set_row_bounds(Bounds::at_least(vec![8.; n / 3]).unwrap())
        .unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.x, [1., -2.5, 2.].repeat(n / 3));
    assert_eq!(result.y, vec![2.5; n / 3]);
}

#[test]
fn flat_quadratic_rays_must_respect_the_original_rows() {
    let make = |j| {
        Problem::minimize(
            vec![-1e-10, 1.],
            Csr::from_triplets(1, 2, [(0, j, 1.)]).unwrap(),
            Bounds::at_most(vec![2.]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(2, 2, [(1, 1, 1.)]).unwrap())
        .unwrap()
    };
    let p = make(1);
    let result = Solver::new_qp(&p, Settings::default()).unwrap().solve();
    assert_eq!(result.status, Status::Unbounded);
    let proof = result.certificate.unwrap();
    assert!(proof.verify(&p));
    assert!(!proof.verify(&make(0)));
}

fn cone_at_start(p: &Problem, x: &[f64], y: &[f64]) -> jkopt::Solution {
    let mut solver = Solver::new(
        p,
        Settings {
            iteration_limit: 0,
            ..settings(Precision::F64)
        },
    )
    .unwrap();
    solver.warm_start(x, y).unwrap();
    solver.solve()
}

#[test]
fn rounded_affine_coordinates_cannot_conceal_a_unit_cone_violation() {
    for (row, delta) in [(0, -1.), (1, 1.)] {
        let p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 0, 1.), (row, 1, delta)]).unwrap(),
            Bounds::free(2),
            Bounds::free(2),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(0, vec![0.; 2]).unwrap()])
        .unwrap();
        let r = cone_at_start(&p, &[1e16, 1.], &[0.; 2]);
        assert_eq!(
            r.status,
            Status::IterationLimit,
            "row={row}, residual={:?}",
            r.residuals
        );
        assert!((r.residuals.primal - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15);
    }
}

#[test]
fn a_large_cost_elsewhere_cannot_validate_an_invalid_cone_price() {
    // min -x + 1e12 z, with (x, 0) in K, x <= 2 and z >= 0.
    // The true optimum is -2. A negative cone head falsely supports zero.
    let p = Problem::minimize(
        vec![-1., 1e12],
        Csr::from_triplets(2, 2, [(0, 0, 1.)]).unwrap(),
        Bounds::free(2),
        Bounds::new(vec![f64::NEG_INFINITY, 0.], vec![2., f64::INFINITY]).unwrap(),
    )
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, vec![0.; 2]).unwrap()])
    .unwrap();
    let r = cone_at_start(&p, &[0.; 2], &[-1., 0.]);
    assert_eq!(r.status, Status::IterationLimit, "{:?}", r.residuals);
    assert!(r.residuals.dual >= 0.5);
    assert_eq!(
        cone_at_start(&p, &[2., 0.], &[0.; 2]).status,
        Status::Optimal
    );
}

#[test]
fn shifted_ellipsoid_with_active_bounds_solves_in_a_short_budget() {
    let n = 8192;
    let a: Vec<_> = (0..n)
        .map(|j| (if j % 2 == 0 { 1. } else { -1. }) * 2f64.powi((j % 31) as i32 - 15))
        .collect();

    let mut offset = vec![0.25; n + 1];
    // In cone coordinates the maximizer has half its entries at their
    // cap 1/2 and the other half equal to one, with a common dual price.
    offset[0] = (0.625 * n as f64).sqrt();
    let cap: Vec<_> = a
        .iter()
        .map(|&v| if v > 0. { 0.25 / v } else { f64::INFINITY })
        .collect();

    let p = Problem::maximize(
        a.clone(),
        Csr::from_triplets(n + 1, n, a.iter().enumerate().map(|(i, &v)| (i + 1, i, v))).unwrap(),
        Bounds::free(n + 1),
        Bounds::at_most(cap).unwrap(),
    )
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, offset).unwrap()])
    .unwrap();

    let mut solver = Solver::new_socp(
        &p,
        Settings {
            iteration_limit: 128,
            tolerance: 1e-10,
            ..settings(Precision::F64)
        },
    )
    .unwrap();
    let r = solver.solve();
    assert_eq!(
        r.status,
        Status::Optimal,
        "objective={} residual={:?} steps={}",
        r.objective,
        r.residuals,
        r.iterations
    );
    assert!((r.objective - 0.5 * n as f64).abs() < 1e-8);
    assert!(
        r.x.iter()
            .zip(&a)
            .all(|(x, a)| (a * x - if *a > 0. { 0.25 } else { 0.75 }).abs() < 1e-10)
    );
    assert_eq!(solver.solve().iterations, 0);

    // Cap every coordinate so the entire ball constraint goes slack,
    // then reverse the objective and let all axes move again.
    let lo = a
        .iter()
        .map(|&v| if v < 0. { 0.25 / v } else { f64::NEG_INFINITY })
        .collect();
    solver
        .set_var_bounds(Bounds::new(lo, p.var_bounds().upper().to_vec()).unwrap())
        .unwrap();
    let slack = solver.solve();
    assert_eq!(slack.status, Status::Optimal);
    assert_eq!(slack.objective, 0.25 * n as f64);
    assert!(slack.y.iter().all(|v| *v == 0.));
    solver
        .set_objective(a.iter().map(|v| -v).collect())
        .unwrap();
    let reversed = solver.solve();
    assert_eq!(reversed.status, Status::Optimal);
    assert!((reversed.objective / n as f64 - 0.25 - 0.625_f64.sqrt()).abs() < 1e-10);
}

#[test]
fn shared_ellipsoid_coordinates_still_use_the_general_solver() {
    let p = Problem::maximize(
        vec![1., 0.],
        Csr::from_triplets(3, 2, [(1, 0, 1.), (2, 0, 1.)]).unwrap(),
        Bounds::free(3),
        Bounds::free(2),
    )
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, vec![1., 0., 0.]).unwrap()])
    .unwrap();
    let r = Solver::new_socp(&p, settings(Precision::F64))
        .unwrap()
        .solve();
    assert_eq!(r.status, Status::Optimal);
    assert!((r.objective - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-7);
}

#[cfg(feature = "direct")]
#[test]
fn sparse_minimax_restores_affine_copies_and_transposed_prices() {
    // min max(|u - 1|, |v + 3|) subject to u = v. The two norms
    // are both 2 at u = v = -1 and split the head price equally.
    let solve = |cost: Vec<f64>,
                 entries: Vec<(usize, usize, f64)>,
                 mut rhs: Vec<f64>,
                 offsets: [f64; 2]| {
        let n = cost.len();
        let m = rhs.len();
        let mut upper = rhs.clone();
        upper.resize(m + 4, f64::INFINITY);
        rhs.resize(m + 4, f64::NEG_INFINITY);
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(m + 4, n, entries).unwrap(),
            Bounds::new(rhs, upper).unwrap(),
            Bounds::free(n),
        )
        .unwrap()
        .with_cones(
            offsets
                .iter()
                .enumerate()
                .map(|(i, &b)| SecondOrderCone::new(m + 2 * i, vec![0., b]).unwrap())
                .collect(),
        )
        .unwrap();

        let mut solver = Solver::new_socp(
            &p,
            Settings {
                iteration_limit: 256,
                tolerance: 1e-9,
                ..Default::default()
            },
        )
        .unwrap();
        let r = solver.solve();
        assert_eq!(r.status, Status::Optimal, "{r:?}");
        assert_eq!(solver.solve().iterations, 0);

        r
    };
    let affine = solve(
        vec![1., 0., 0.],
        vec![
            (0, 1, 1.),
            (0, 2, -1.),
            (1, 0, 1.),
            (2, 1, 1.),
            (3, 0, 1.),
            (4, 2, 1.),
        ],
        vec![0.],
        [-1., 3.],
    );

    let lifted = solve(
        vec![1., 0., 0., 0., 0., 0.],
        vec![
            (0, 1, 1.),
            (0, 2, -1.),
            (1, 1, -1.),
            (1, 3, 1.),
            (2, 2, -1.),
            (2, 4, 1.),
            (3, 0, -1.),
            (3, 5, 1.),
            (4, 0, 1.),
            (5, 3, 1.),
            (6, 5, 1.),
            (7, 4, 1.),
        ],
        vec![0., -1., 3., 0.],
        [0.; 2],
    );

    for r in [&affine, &lifted] {
        assert!((r.objective - 2.).abs() < 1e-8);
        assert!((r.x[1] + 1.).abs() < 1e-8 && (r.x[2] + 1.).abs() < 1e-8);

        for (&v, expected) in r.y[r.y.len() - 4..].iter().zip([0.5, 0.5, 0.5, -0.5]) {
            assert!((v - expected).abs() < 1e-8);
        }
    }

    let mut entries = vec![
        (0, 1, -1.),
        (0, 3, -1.),
        (1, 0, -1.),
        (1, 2, -1.),
        (2, 0, 1.),
        (2, 4, -1.),
    ];

    for j in 0..4 {
        entries.extend([(3 + j, 1 + j, -1.), (3 + j, 5 + j, 1.), (7 + j, 5 + j, 1.)]);
    }

    let dual = solve(
        vec![0., 0., -1., 0., 3., 0., 0., 0., 0.],
        entries,
        vec![-1., 0., 0., 0., 0., 0., 0.],
        [0.; 2],
    );
    assert!((dual.objective + affine.objective).abs() < 1e-8);

    for (&x, &y) in affine.x.iter().zip(&dual.y) {
        assert!((x - y).abs() < 1e-8);
    }
}

#[cfg(feature = "direct")]
#[test]
fn scaled_minimax_uses_all_tail_coordinates_and_respects_new_bounds() {
    // At u = 2/scale the two norms are sqrt(1 + 4 + 4 + 16) = 5.
    let scale = 4096.;
    let p = Problem::maximize(
        vec![-1., 0.],
        Csr::from_triplets(
            10,
            2,
            [(0, 0, 1.), (1, 1, scale), (5, 0, 1.), (6, 1, scale)],
        )
        .unwrap(),
        Bounds::free(10),
        Bounds::free(2),
    )
    .unwrap()
    .with_cones(vec![
        SecondOrderCone::new(0, vec![0., -1., 2., -2., 4.]).unwrap(),
        SecondOrderCone::new(5, vec![0., -3., 2., -2., 4.]).unwrap(),
    ])
    .unwrap();

    let mut solver = Solver::new_socp(
        &p,
        Settings {
            iteration_limit: 256,
            tolerance: 1e-8,
            ..Default::default()
        },
    )
    .unwrap();
    let r = solver.solve();
    assert_eq!(r.status, Status::Optimal, "{r:?}");
    assert!((r.objective + 5.).abs() < 1e-7);
    assert!((scale * r.x[1] - 2.).abs() < 1e-7, "{r:?}");
    assert!((r.y[0] + 0.5).abs() < 1e-7);
    // A bound that excludes the old optimum must bypass this reduction.
    solver
        .set_var_bounds(Bounds::new(vec![f64::NEG_INFINITY, 0.], vec![f64::INFINITY, 0.]).unwrap())
        .unwrap();
    let fixed = solver.solve();
    assert_eq!(fixed.status, Status::Optimal, "{fixed:?}");
    assert!((fixed.objective + 33_f64.sqrt()).abs() < 1e-6);
}

#[cfg(feature = "direct")]
#[test]
fn scaled_affine_cones_with_shared_variables_and_interleaved_rows() {
    // At u = 2 both heads equal t and both tails are (v,w).
    // Weighting their supporting planes by 8/13 and 5/13 cancels u,
    // giving t >= (3v + 4w)/5 >= 5. Also u + q = 3 and r <= 7.
    for (a, b) in [(1., 1.), (1e-3, 1e3), (1e3, 1e-3)] {
        for sign in [1., -1.] {
            let build = if sign > 0. {
                Problem::minimize
            } else {
                Problem::maximize
            };

            let mut lo = vec![f64::NEG_INFINITY; 8];
            let mut hi = vec![f64::INFINITY; 8];
            lo[3] = -12.;
            hi[3] = -8.;
            lo[7] = 3.;
            hi[7] = 3.;
            let p = build(
                vec![sign, 2. * sign, 0., 0., 2. * sign, -sign],
                Csr::from_triplets(
                    8,
                    6,
                    [
                        (0, 0, a),
                        (0, 1, a),
                        (1, 2, a),
                        (2, 3, a),
                        (3, 3, -2.),
                        (4, 0, b),
                        (4, 1, -b),
                        (5, 1, b),
                        (5, 2, b),
                        (6, 3, b),
                        (7, 1, 1.),
                        (7, 4, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(
                    vec![f64::NEG_INFINITY, -5., 3., -10., -10., 0.],
                    vec![f64::INFINITY, 5., 7., 10., 10., 7.],
                )
                .unwrap(),
            )
            .unwrap()
            .with_cones(vec![
                SecondOrderCone::new(0, vec![-2. * a, 0., 0.]).unwrap(),
                SecondOrderCone::new(4, vec![2. * b, -2. * b, 0.]).unwrap(),
            ])
            .unwrap();

            let mut solver = Solver::new_socp(
                &p,
                Settings {
                    iteration_limit: 64,
                    tolerance: 1e-9,
                    ..Settings::default()
                },
            )
            .unwrap();
            let r = solver.solve();
            assert_eq!(r.status, Status::Optimal, "{r:?}");
            assert!((r.objective - 4. * sign).abs() < 1e-7);
            assert!((r.dual_objective - 4. * sign).abs() < 1e-7);
            assert!((a * r.y[0] - sign * 8. / 13.).abs() < 1e-5);
            assert!((b * r.y[4] - sign * 5. / 13.).abs() < 1e-5);
            assert!((r.y[3] + sign * 0.4).abs() < 1e-5);
            assert!((r.y[7] - sign * 2.).abs() < 1e-7);
            assert_eq!(solver.solve().iterations, 0);

            // Reflect w and tighten the cap on r. The opposite side of
            // the ranged row must now carry the price.
            let mut rows = p.row_bounds().lower().to_vec();
            let mut upper = p.row_bounds().upper().to_vec();
            rows[3] = 8.;
            upper[3] = 12.;
            solver
                .set_row_bounds(Bounds::new(rows, upper).unwrap())
                .unwrap();

            let mut caps = p.var_bounds().upper().to_vec();
            caps[5] = 6.;
            solver
                .set_var_bounds(Bounds::new(p.var_bounds().lower().to_vec(), caps).unwrap())
                .unwrap();
            let edited = solver.solve();
            assert_eq!(edited.status, Status::Optimal, "{edited:?}");
            assert!((edited.objective - 5. * sign).abs() < 1e-7);
            assert!((edited.y[3] - sign * 0.4).abs() < 1e-5);
        }
    }
}

#[cfg(feature = "direct")]
#[test]
fn sparse_coupled_affine_cones_with_a_shared_balance_and_bound_edits() {
    // At fixed sum(x), convexity gives the minimum at uniform x.
    // The cone heads are t_i + 1 and the tails are
    // (0.75 x_i + 0.25 x_{i+1}, 4). Each block uses its own units.
    let n = 160;
    let m = 1 + 3 * n;
    let mut entries = Vec::new();
    let mut cones = Vec::new();

    let mut cost = vec![0.; 2 * n];

    let mut lo = vec![f64::NEG_INFINITY; 2 * n];

    let mut hi = vec![f64::INFINITY; 2 * n];

    for i in 0..n {
        let scale = [0.01, 1., 100.][i % 3];
        let k = 1 + 3 * i;
        entries.extend([
            (0, i, 1.),
            (k, n + i, scale),
            (k + 1, i, 0.75 * scale),
            (k + 1, (i + 1) % n, 0.25 * scale),
        ]);
        cones.push(SecondOrderCone::new(k, vec![scale, 0., 4. * scale]).unwrap());
        cost[n + i] = -1.;
        lo[i] = -6.;
        hi[i] = 6.;
    }

    let balance = |mean: f64| {
        let mut lower = vec![f64::NEG_INFINITY; m];

        let mut upper = vec![f64::INFINITY; m];
        lower[0] = mean * n as f64;
        upper[0] = lower[0];
        Bounds::new(lower, upper).unwrap()
    };
    let p = Problem::maximize(
        cost,
        Csr::from_triplets(m, 2 * n, entries).unwrap(),
        balance(3.),
        Bounds::new(lo, hi).unwrap(),
    )
    .unwrap()
    .with_cones(cones)
    .unwrap();

    let mut solver = Solver::new_socp(
        &p,
        Settings {
            iteration_limit: 128,
            tolerance: 1e-8,
            ..Settings::default()
        },
    )
    .unwrap();

    for mean in [3., -3.] {
        solver.set_row_bounds(balance(mean)).unwrap();
        let r = solver.solve();
        assert_eq!(r.status, Status::Optimal, "{:?}", r.residuals);
        assert!((r.objective + 4. * n as f64).abs() < 2e-5);
        assert!((r.y[0] + mean / 5.).abs() < 1e-4);

        for i in 0..n {
            assert!((r.y[1 + 3 * i] * [0.01, 1., 100.][i % 3] + 1.).abs() < 1e-6);
        }

        assert_eq!(solver.solve().iterations, 0);
    }
}
