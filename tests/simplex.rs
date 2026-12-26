//! Original-unit checks on reusable simplex bases and terminal witnesses.

use jkopt::{
    BasisStatus, Bounds, Csr, Precision, Problem, Settings, SettingsError, Solver, Status,
};
use std::time::Duration;

fn settings() -> Settings {
    Settings {
        tolerance: 1e-9,
        iteration_limit: 5000,
        ..Settings::default()
    }
}

fn packing() -> Problem {
    // The unique maximum is (2, 2) at the intersection of the two rows.
    Problem::maximize(
        vec![3., 2.],
        Csr::from_triplets(2, 2, [(0, 0, 2.), (0, 1, 1.), (1, 0, 1.), (1, 1, 2.)]).unwrap(),
        Bounds::at_most(vec![6., 6.]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap()
    .with_offset(-2.)
    .unwrap()
}

#[test]
fn reuses_basic_columns_for_row_edits_then_repairs_a_branch_and_reprices() {
    let mut solver = Solver::new_simplex(&packing(), settings()).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.objective, 8.);
    assert_eq!(
        solver.basis().unwrap(),
        (&[BasisStatus::Basic; 2][..], &[BasisStatus::Upper; 2][..])
    );
    assert_eq!(solver.solve().iterations, 0);
    solver
        .set_row_bounds(Bounds::at_most(vec![9., 6.]).unwrap())
        .unwrap();
    let edited = solver.solve();
    assert_eq!((edited.status, edited.iterations), (Status::Optimal, 0));
    assert_eq!(edited.x, [4., 1.]);

    for upper in [1., 4., 0., f64::INFINITY, 2.] {
        solver
            .set_var_bounds(Bounds::new(vec![0., 0.], vec![upper, f64::INFINITY]).unwrap())
            .unwrap();
        let reoptimized = solver.solve();
        let fresh = Solver::new_simplex(solver.problem(), settings())
            .unwrap()
            .solve();
        assert_eq!(reoptimized.status, Status::Optimal);
        assert!((reoptimized.objective - fresh.objective).abs() < 1e-10);

        if upper == 1. {
            assert_eq!(reoptimized.iterations, 1);
            assert_eq!(reoptimized.x, [1., 2.5]);
        }
    }

    solver.set_objective(vec![-3., 2.]).unwrap();
    let repriced = solver.solve();
    assert_eq!(repriced.status, Status::Optimal);
    assert_eq!(repriced.x, [0., 3.]);
    assert_eq!(repriced.y, [0., 1.]);
    assert_eq!(repriced.dual_objective, 4.);
}

#[test]
fn a_failed_branch_and_an_unbounded_edit_both_return_checkable_rays() {
    // 2x - y = 4 with unrestricted x and y in [0,2].
    let lp = Problem::maximize(
        vec![1., 0.],
        Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, -1.)]).unwrap(),
        Bounds::equal_to(vec![4.]).unwrap(),
        Bounds::new(vec![f64::NEG_INFINITY, 0.], vec![f64::INFINITY, 2.]).unwrap(),
    )
    .unwrap();
    let mut solver = Solver::new_simplex(&lp, settings()).unwrap();
    let first = solver.solve();
    assert_eq!(first.status, Status::Optimal);
    assert_eq!(first.x, [3., 2.]);
    solver
        .set_var_bounds(Bounds::new(vec![0., 0.], vec![1., 2.]).unwrap())
        .unwrap();
    let branch = solver.solve();
    assert_eq!(branch.status, Status::Infeasible);
    assert!(branch.certificate.unwrap().verify(solver.problem()));
    solver.set_var_bounds(Bounds::nonnegative(2)).unwrap();
    let open = solver.solve();
    assert_eq!(open.status, Status::Unbounded);
    assert!(open.certificate.unwrap().verify(solver.problem()));
    solver.set_var_bounds(lp.var_bounds().clone()).unwrap();
    assert_eq!(solver.solve().x, first.x);
}

#[test]
fn handles_bound_flips_and_updates_that_remove_or_add_endpoints() {
    let lp = Problem::minimize(
        vec![1., -2.],
        Csr::from_triplets(0, 2, []).unwrap(),
        Bounds::free(0),
        Bounds::new(vec![-3., 0.], vec![0., 2.]).unwrap(),
    )
    .unwrap();
    let mut solver = Solver::new_simplex(&lp, settings()).unwrap();
    solver.warm_start(&[-3., 2.], &[]).unwrap();
    let first = solver.solve();
    assert_eq!((first.objective, first.iterations), (-7., 0));
    solver.set_objective(vec![-1., 2.]).unwrap();
    let reversed = solver.solve();
    assert_eq!((reversed.objective, reversed.iterations), (0., 2));
    solver.set_var_bounds(Bounds::free(2)).unwrap();
    assert_eq!(solver.solve().status, Status::Unbounded);
    solver
        .set_var_bounds(Bounds::equal_to(vec![5., 4.]).unwrap())
        .unwrap();
    assert_eq!(solver.solve().objective, 3.);
}

#[test]
fn dual_ratio_test_crosses_boxed_variables_and_respects_the_budget() {
    // The first two breakpoints can each cover one unit of the deficit.
    // The third column covers the last half unit and enters the basis.
    let lp = Problem::minimize(
        vec![1., 2., 3., 4.],
        Csr::from_triplets(1, 4, (0..4).map(|j| (0, j, 1.))).unwrap(),
        Bounds::at_least(vec![2.5]).unwrap(),
        Bounds::new(vec![0.; 4], vec![1., 1., 2., 3.]).unwrap(),
    )
    .unwrap();

    for iteration_limit in [1, 2, 3] {
        let mut solver = Solver::new_simplex(
            &lp,
            Settings {
                iteration_limit,
                ..settings()
            },
        )
        .unwrap();
        let mut result = solver.solve();
        assert_eq!(result.iterations, iteration_limit);

        if iteration_limit < 3 {
            assert_eq!(result.status, Status::IterationLimit);
            assert_eq!(
                solver.basis().unwrap().0[iteration_limit as usize - 1],
                BasisStatus::Basic
            );

            for _ in iteration_limit..3 {
                result = solver.solve();
            }
        }
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.x, [1., 1., 0.5, 0.]);
        assert_eq!(result.y, [3.]);
        assert_eq!(solver.solve().iterations, 0);
    }
}

#[test]
fn dual_ties_reach_a_planted_vertex_within_the_pivot_budget() {
    // All costs vanish. Each equality counts how many of its eight
    // columns are selected by the known solution x[j] = (j % 3 == 0).
    let n = 250;
    let m = 3 * n / 4;
    let mut entries = Vec::new();

    let mut rhs = vec![0.; m];
    let mut seed = 3_u64;

    for (i, b) in rhs.iter_mut().enumerate() {
        let start = entries.len();

        while entries.len() < start + 8 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let j = (seed >> 32) as usize % n;

            if !entries[start..].contains(&(i, j, 1.)) {
                entries.push((i, j, 1.));
                *b += f64::from(j.is_multiple_of(3));
            }
        }
    }

    let lp = Problem::minimize(
        vec![0.; n],
        Csr::from_triplets(m, n, entries).unwrap(),
        Bounds::equal_to(rhs).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap();

    let mut interrupted = Solver::new_simplex(
        &lp,
        Settings {
            iteration_limit: 192,
            tolerance: 1e-8,
            ..settings()
        },
    )
    .unwrap();
    let partial = interrupted.solve();
    assert_eq!(partial.status, Status::IterationLimit);
    assert_eq!(partial.y, vec![0.; m]);

    let mut solver = Solver::new_simplex(
        &lp,
        Settings {
            iteration_limit: 1000,
            tolerance: 1e-8,
            ..settings()
        },
    )
    .unwrap();
    let solution = solver.solve();
    assert_eq!(solution.status, Status::Optimal);
    assert_eq!(solution.objective, 0.);
    assert_eq!(solution.y, vec![0.; m]);

    for i in 0..m {
        let (cols, _) = lp.constraints().row(i);
        let sum = cols.iter().map(|&j| solution.x[j as usize]).sum::<f64>();
        assert!((sum - lp.row_bounds().lower()[i]).abs() < 1e-7);
    }
}

#[test]
fn productive_zero_price_pivots_finish_in_one_pass_or_after_restart() {
    // Every row has a free choice at zero cost and a slightly dearer
    // substitute. Temporary tie breaking can reverse that order.
    let rows = 320;
    let lp = Problem::minimize(
        (0..rows).flat_map(|_| [0., 1e-7]).collect(),
        Csr::from_triplets(
            rows,
            2 * rows,
            (0..rows).flat_map(|i| [(i, 2 * i, 1.), (i, 2 * i + 1, 1.)]),
        )
        .unwrap(),
        Bounds::at_least(vec![1.; rows]).unwrap(),
        Bounds::nonnegative(2 * rows),
    )
    .unwrap();

    for iteration_limit in [160, 320] {
        let mut solver = Solver::new_simplex(
            &lp,
            Settings {
                iteration_limit,
                ..settings()
            },
        )
        .unwrap();
        let mut result = solver.solve();

        if iteration_limit == 160 {
            assert_eq!(result.status, Status::IterationLimit);
            assert_eq!(result.iterations, iteration_limit);
            assert!(result.y.iter().all(|&v| v == 0. || v == 1e-7));

            for _ in 0..4 {
                result = solver.solve();

                if result.status == Status::Optimal {
                    break;
                }
            }
        }
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.objective, 0.);
        assert_eq!(result.y, vec![0.; rows]);
        assert!(
            result
                .x
                .as_chunks::<2>()
                .0
                .iter()
                .all(|&pair| pair == [1., 0.])
        );
        assert_eq!(solver.solve().iterations, 0);
    }
}

#[test]
fn dual_initialization_restores_original_bounds_before_returning() {
    // The objective points to infinity on the box. The equality bounds y.
    // Pricing must pick y over x to finish within one pivot.
    let lp = Problem::maximize(
        vec![0., 1.],
        Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
        Bounds::equal_to(vec![4.]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap();

    let mut solver = Solver::new_simplex(
        &lp,
        Settings {
            iteration_limit: 1,
            ..settings()
        },
    )
    .unwrap();
    let first = solver.solve();
    assert_eq!((first.status, first.iterations), (Status::Optimal, 1));
    assert_eq!(first.x, [0., 4.]);
    assert_eq!(first.y, [1.]);
    solver
        .set_row_bounds(Bounds::equal_to(vec![7.]).unwrap())
        .unwrap();
    let next = solver.solve();
    assert_eq!((next.status, next.iterations), (Status::Optimal, 0));
    assert_eq!(next.x, [0., 7.]);

    let mut open = Solver::new_simplex(&lp, settings()).unwrap();
    open.set_row_bounds(Bounds::at_least(vec![2.]).unwrap())
        .unwrap();
    let result = open.solve();
    assert_eq!(result.status, Status::Unbounded);
    assert!(result.certificate.unwrap().verify(open.problem()));
}

#[test]
fn a_pivot_budget_can_be_resumed_and_a_zero_time_budget_stops() {
    let mut solver = Solver::new_simplex(
        &packing(),
        Settings {
            iteration_limit: 1,
            ..settings()
        },
    )
    .unwrap();
    let first = solver.solve();
    assert_eq!(
        (first.status, first.iterations),
        (Status::IterationLimit, 1)
    );
    assert_eq!(solver.solve().status, Status::Optimal);
    let mut stopped = Solver::new_simplex(
        &packing(),
        Settings {
            time_limit: Some(Duration::ZERO),
            ..settings()
        },
    )
    .unwrap();
    assert_eq!(stopped.solve().status, Status::TimeLimit);
}

#[test]
fn degenerate_cycling_example_terminates_at_a_vertex() {
    // Beale's example has a cycle under largest-reduced-cost pivoting.
    let a = Csr::from_triplets(
        3,
        4,
        [
            (0, 0, 0.5),
            (0, 1, -5.5),
            (0, 2, -2.5),
            (0, 3, 9.),
            (1, 0, 0.5),
            (1, 1, -1.5),
            (1, 2, -0.5),
            (1, 3, 1.),
            (2, 0, 1.),
        ],
    )
    .unwrap();

    let lp = Problem::maximize(
        vec![10., -57., -9., -24.],
        a,
        Bounds::at_most(vec![0., 0., 1.]).unwrap(),
        Bounds::nonnegative(4),
    )
    .unwrap();
    let solution = Solver::new_simplex(&lp, settings()).unwrap().solve();
    assert_eq!(solution.status, Status::Optimal);
    assert!((solution.objective - 1.).abs() < 1e-10);
}

#[test]
fn rejects_unsupported_models_and_settings() {
    let qp = packing()
        .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, -1.)]).unwrap())
        .unwrap();
    assert!(matches!(
        Solver::new_simplex(&qp, settings()),
        Err(SettingsError::UnsupportedSimplexProblem)
    ));
    assert!(matches!(
        Solver::new_simplex(
            &packing(),
            Settings {
                precision: Precision::F32,
                ..settings()
            }
        ),
        Err(SettingsError::UnsupportedSimplexProblem)
    ));
    assert!(
        Solver::new(&packing(), settings())
            .unwrap()
            .basis()
            .is_none()
    );
}

#[test]
fn unrestricted_zero_cost_variable_moves_to_a_vertex_when_one_exists() {
    let lp = Problem::minimize(
        vec![0.],
        Csr::from_triplets(1, 1, [(0, 0, 2.)]).unwrap(),
        Bounds::new(vec![-2.], vec![2.]).unwrap(),
        Bounds::free(1),
    )
    .unwrap();
    let mut solver = Solver::new_simplex(&lp, settings()).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.x[0].abs(), 1.);
    assert_eq!(solver.basis().unwrap().0, [BasisStatus::Basic]);
}

#[test]
fn strict_repricing_respects_the_remaining_budget_and_finds_an_open_ray() {
    // The second reduced cost is smaller than the initial pricing epsilon.
    // At (1, 0) the gap still exceeds the requested 1e-9 tolerance.
    let lp = Problem::minimize(
        vec![-1., -6e-9],
        Csr::from_triplets(0, 2, []).unwrap(),
        Bounds::free(0),
        Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
    )
    .unwrap();

    let mut solver = Solver::new_simplex(
        &lp,
        Settings {
            iteration_limit: 1,
            ..settings()
        },
    )
    .unwrap();
    let first = solver.solve();
    assert_eq!(
        (first.status, first.iterations),
        (Status::IterationLimit, 1)
    );
    assert_eq!(first.x, [1., 0.]);
    assert!(first.residuals.gap > settings().tolerance);
    let next = solver.solve();
    assert_eq!((next.status, next.iterations), (Status::Optimal, 1));
    assert_eq!(next.x, [1., 1.]);

    solver
        .set_var_bounds(Bounds::new(vec![0.; 2], vec![1., f64::INFINITY]).unwrap())
        .unwrap();
    let open = solver.solve();
    assert_eq!(open.status, Status::Unbounded);
    assert!(open.certificate.unwrap().verify(solver.problem()));
}

#[test]
fn a_large_unrelated_cost_cannot_hide_a_small_improving_ray() {
    // The normalized dual residual at zero passes 1e-9, but the first
    // variable has an improving direction larger than that tolerance.
    let lp = Problem::minimize(
        vec![-6e-9, 1e4],
        Csr::from_triplets(0, 2, []).unwrap(),
        Bounds::free(0),
        Bounds::nonnegative(2),
    )
    .unwrap();
    let result = Solver::new_simplex(&lp, settings()).unwrap().solve();
    assert_eq!(result.status, Status::Unbounded);
    assert!(result.certificate.unwrap().verify(&lp));
}

#[test]
fn a_small_objective_still_exposes_an_improving_half_line() {
    let lp = Problem::minimize(
        vec![-1e-12],
        Csr::from_triplets(0, 1, []).unwrap(),
        Bounds::free(0),
        Bounds::nonnegative(1),
    )
    .unwrap();
    let result = Solver::new_simplex(&lp, settings()).unwrap().solve();
    assert_eq!(result.status, Status::Unbounded);
    assert!(result.certificate.unwrap().verify(&lp));
}

#[test]
fn refactors_and_reuses_a_sparse_basis_larger_than_the_old_table_limit() {
    // Even the identity block alone would need 72 MB as a dense matrix.
    // Each pair of variables has a unique solution at two active bounds.
    let (m, n) = (3000, 240);
    // Use asymmetric blocks so an accidental transposed solve changes
    // both the primal values and the row prices.
    let entries = (0..n).step_by(2).flat_map(|i| {
        [
            (i, i, 1.),
            (i, i + 1, 2.),
            (i + 1, i, 3.),
            (i + 1, i + 1, 1.),
        ]
    });

    let lp = Problem::maximize(
        [4., 3.].repeat(n / 2),
        Csr::from_triplets(m, n, entries).unwrap(),
        Bounds::at_most([3., 4.].repeat(m / 2)).unwrap(),
        Bounds::nonnegative(n),
    )
    .unwrap();
    let mut solver = Solver::new_simplex(&lp, settings()).unwrap();
    let first = solver.solve();
    assert_eq!(first.status, Status::Optimal);
    assert!(first.iterations >= n as u64);
    assert!(first.x.iter().all(|&x| (x - 1.).abs() < 1e-10));
    assert!(first.y[..n].iter().all(|&y| (y - 1.).abs() < 1e-10));
    solver
        .set_row_bounds(Bounds::at_most([6., 8.].repeat(m / 2)).unwrap())
        .unwrap();
    solver.set_objective([8., 6.].repeat(n / 2)).unwrap();
    let next = solver.solve();
    assert_eq!((next.status, next.iterations), (Status::Optimal, 0));
    assert!(next.x.iter().all(|&x| (x - 2.).abs() < 1e-10));
    assert!(next.y[..n].iter().all(|&y| (y - 2.).abs() < 1e-10));
    assert!(next.y[n..].iter().all(|&y| y == 0.));
}

#[test]
fn auto_keeps_a_small_lp_basis_after_edits_and_honors_limits() {
    let mut solver = Solver::new_auto(
        &packing(),
        Settings {
            iteration_limit: 1,
            ..settings()
        },
    )
    .unwrap();
    let first = solver.solve();
    assert_eq!(
        (first.status, first.iterations),
        (Status::IterationLimit, 1)
    );
    assert_eq!(solver.solve().status, Status::Optimal);
    assert!(solver.basis().is_some());
    solver
        .set_row_bounds(Bounds::at_most(vec![9., 6.]).unwrap())
        .unwrap();
    let next = solver.solve();
    assert_eq!(next.iterations, 0);
    assert_eq!(next.x, [4., 1.]);
    assert!(matches!(
        Solver::new_auto(
            &packing(),
            Settings {
                precision: Precision::F32,
                ..settings()
            }
        ),
        Err(SettingsError::UnsupportedSimplexProblem)
    ));
}

#[cfg(feature = "direct")]
#[test]
fn auto_solves_a_wide_lp_and_rechecks_its_warm_start_after_edits() {
    // Independent rows with a unique most profitable column in each.
    let m = 512;
    let n = m * 9;
    let lp = Problem::maximize(
        (0..n).map(|j| if j % 9 == 0 { 2. } else { 1. }).collect(),
        Csr::from_triplets(m, n, (0..n).map(|j| (j / 9, j, 1.))).unwrap(),
        Bounds::at_most(vec![3.; m]).unwrap(),
        Bounds::nonnegative(n),
    )
    .unwrap()
    .with_offset(7.)
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    assert!(solver.basis().is_none());
    let first = solver.solve();
    assert_eq!(first.status, Status::Optimal);
    assert!((first.objective - 3079.).abs() < 1e-5);
    assert!(first.y.iter().all(|v| (v - 2.).abs() < 1e-6));
    assert_eq!(solver.solve().iterations, 0);
    solver
        .set_row_bounds(Bounds::at_most(vec![1.; m]).unwrap())
        .unwrap();
    let next = solver.solve();
    assert_eq!(next.status, Status::Optimal);
    assert!((next.objective - 1031.).abs() < 1e-5);
}

#[cfg(feature = "direct")]
#[test]
fn auto_postsolves_equalities_and_rebuilds_after_a_bound_edit() {
    // x = 1 + z. The upper bound on z initially implies the box on x.
    let m = 512;
    let mut lp = Problem::maximize(
        [vec![2.; m], vec![-1.; m]].concat(),
        Csr::from_triplets(m, 2 * m, (0..m).flat_map(|i| [(i, i, 1.), (i, i + m, -1.)])).unwrap(),
        Bounds::equal_to(vec![1.; m]).unwrap(),
        Bounds::new(vec![0.; 2 * m], [vec![5.; m], vec![2.; m]].concat()).unwrap(),
    )
    .unwrap()
    .with_offset(-3.)
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let first = solver.solve();
    assert_eq!(first.status, Status::Optimal);
    assert!(solver.basis().is_none());
    assert!(first.iterations > 0 && first.iterations <= 96);
    assert!((first.objective - 2045.).abs() < 1e-5);
    assert!((first.dual_objective - first.objective).abs() < 1e-5);
    assert!(first.y.iter().all(|v| (v - 2.).abs() < 1e-7));
    assert_eq!(solver.solve().iterations, 0);

    // Tightening x makes the substitution invalid.
    let bounds = Bounds::new(vec![0.; 2 * m], vec![2.; 2 * m]).unwrap();
    solver.set_var_bounds(bounds.clone()).unwrap();
    let next = solver.solve();
    assert_eq!(next.status, Status::Optimal);
    assert!((next.objective - 1533.).abs() < 1e-5);
    assert!(next.x[..m].iter().all(|v| (v - 2.).abs() < 1e-7));
    lp.set_var_bounds(bounds).unwrap();
    assert_eq!(next.objective, lp.objective_value(&next.x));
}

#[cfg(feature = "direct")]
#[test]
fn auto_recovers_an_original_certificate_when_the_reduced_lp_is_infeasible() {
    // The first equation is inconsistent. Every remaining x_i = z_i
    // can be substituted out before the interior attempt.
    let m = 512;
    let mut rhs = vec![0.; m];
    rhs[0] = -1.;
    let lp = Problem::minimize(
        vec![1.; 2 * m],
        Csr::from_triplets(
            m,
            2 * m,
            (0..m).flat_map(|i| [(i, i, 1.), (i, i + m, if i == 0 { 1. } else { -1. })]),
        )
        .unwrap(),
        Bounds::equal_to(rhs).unwrap(),
        Bounds::nonnegative(2 * m),
    )
    .unwrap();

    let mut solver = Solver::new_auto(
        &lp,
        Settings {
            iteration_limit: 128,
            ..settings()
        },
    )
    .unwrap();
    let result = solver.solve();
    assert!(result.iterations > 0 && result.iterations <= 128);
    assert_eq!(result.status, Status::Infeasible);
    assert!(result.certificate.unwrap().verify(&lp));
    assert!(solver.basis().is_some());
}

#[test]
fn assignment_reassigns_a_greedy_match_and_restores_scaled_prices() {
    // Interleave the two sides and reverse one row's sign. Assigning the
    // first worker to job 1 leaves no profitable edge for the second.
    let lp = Problem::maximize(
        vec![9., 8., 7., 0.],
        Csr::from_triplets(
            4,
            4,
            [
                (0, 0, -2.),
                (0, 1, -2.),
                (1, 0, 3.),
                (1, 2, 3.),
                (2, 2, 0.5),
                (2, 3, 0.5),
                (3, 1, 4.),
                (3, 3, 4.),
            ],
        )
        .unwrap(),
        Bounds::equal_to(vec![-2., 3., 0.5, 4.]).unwrap(),
        Bounds::nonnegative(4),
    )
    .unwrap()
    .with_offset(1.)
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let sol = solver.solve();
    assert_eq!(sol.status, Status::Optimal);
    assert_eq!(
        (sol.iterations, sol.objective, sol.dual_objective),
        (2, 16., 16.)
    );
    assert_eq!(sol.x, [0., 1., 1., 0.]);
    assert!(solver.basis().is_none());
    assert_eq!(solver.solve().iterations, 0);
    solver.set_objective(vec![9., 8., 7., 9.]).unwrap();
    assert_eq!(solver.solve().x, [1., 0., 0., 1.]);
    // A fractional upper bound invalidates integral matching.
    solver
        .set_var_bounds(Bounds::new(vec![0.; 4], vec![0.5, 1., 1., 1.]).unwrap())
        .unwrap();
    let next = solver.solve();
    assert_eq!(next.status, Status::Optimal);
    assert_eq!(next.x, [0.5; 4]);
    assert!(solver.basis().is_some());
}

#[test]
fn assignment_improves_a_free_endpoint_through_an_occupied_job() {
    // Workers 0 and 2 both prefer job 0 after subtracting job minima.
    // Moving worker 0 to job 1 costs less than sending worker 2 there.
    check_assignment(
        vec![1., 6., 9., 9., 4., 1., 1., 9., 10.],
        8.,
        [0., 1., 0., 0., 0., 1., 1., 0., 0.],
    );
}

#[test]
fn assignment_repairs_collisions_after_rounding_signed_job_prices() {
    // Two workers prefer the same job. A later cheaper edge must also
    // invalidate any free edge retained at a higher price.
    check_assignment(
        vec![8., -10., 7., 7., -8., 5., 10., -10., 9.],
        3.,
        [1., 0., 0., 0., 0., 1., 0., 1., 0.],
    );
}

fn check_assignment(costs: Vec<f64>, optimum: f64, expected: [f64; 9]) {
    let entries = (0..9).flat_map(|j| [(j / 3, j, 1.), (3 + j % 3, j, 1.)]);
    let lp = Problem::minimize(
        costs,
        Csr::from_triplets(6, 9, entries).unwrap(),
        Bounds::equal_to(vec![1.; 6]).unwrap(),
        Bounds::nonnegative(9),
    )
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let sol = solver.solve();
    assert_eq!(sol.status, Status::Optimal);
    assert_eq!((sol.objective, sol.dual_objective), (optimum, optimum));
    assert_eq!(sol.x, expected);
    assert!(solver.basis().is_none());
}

#[test]
fn assignment_cost_updates_and_bound_changes_match_fresh_solves() {
    let entries = (0..16).flat_map(|j| [(j / 4, j, 1.), (4 + j % 4, j, 1.)]);
    let costs = |offset| {
        (0..16)
            .map(|j| {
                if (j / 4 + offset) % 4 == j % 4 {
                    0.
                } else {
                    1.
                }
            })
            .collect()
    };
    let lp = Problem::minimize(
        costs(0),
        Csr::from_triplets(8, 16, entries).unwrap(),
        Bounds::equal_to(vec![1.; 8]).unwrap(),
        Bounds::nonnegative(16),
    )
    .unwrap();

    for edit_rows in [false, true] {
        let mut solver = Solver::new_auto(&lp, settings()).unwrap();

        for offset in 0..4 {
            solver.set_objective(costs(offset)).unwrap();
            let result = solver.solve();
            assert_eq!(result.status, Status::Optimal);
            assert_eq!(result.objective, 0.);

            for i in 0..4 {
                assert_eq!(result.x[4 * i + (i + offset) % 4], 1.);
            }
        }

        if edit_rows {
            solver
                .set_row_bounds(Bounds::equal_to(vec![2.; 8]).unwrap())
                .unwrap();
        } else {
            solver
                .set_var_bounds(Bounds::new(vec![0.; 16], vec![0.5; 16]).unwrap())
                .unwrap();
        }

        let result = solver.solve();
        let fresh = Solver::new_auto(solver.problem(), settings())
            .unwrap()
            .solve();
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.objective, if edit_rows { 0. } else { 2. });
        assert_eq!(result.objective, fresh.objective);
        assert_eq!(result.dual_objective, fresh.dual_objective);
        assert!(result.residuals.primal <= settings().tolerance);
    }
}

#[test]
fn odd_cycles_require_fractional_assignments() {
    let lp = Problem::minimize(
        vec![1.; 6],
        Csr::from_triplets(
            6,
            6,
            (0..6).flat_map(|j| [(j, j, 1.), (3 * (j / 3) + (j + 1) % 3, j, 1.)]),
        )
        .unwrap(),
        Bounds::equal_to(vec![1.; 6]).unwrap(),
        Bounds::nonnegative(6),
    )
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let sol = solver.solve();
    assert_eq!(sol.status, Status::Optimal);
    assert_eq!(sol.x, [0.5; 6]);
    assert!(solver.basis().is_some());
}

#[test]
fn packing_redistributes_tied_activities_and_handles_new_capacities() {
    // Both first-row activities are tight at prices (1, 2). Sharing
    // equally would consume 5 units of the second resource, which has 2.
    let lp = Problem::maximize(
        vec![3., 1., 8.],
        Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 2, 4.)]).unwrap(),
        Bounds::at_most(vec![10., 2.]).unwrap(),
        Bounds::nonnegative(3),
    )
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert!(solver.basis().is_none());
    assert!(result.x[0].abs() < 1e-12);
    assert!((result.y[0] - 1.).abs() < 1e-12 && (result.y[1] - 2.).abs() < 1e-12);
    assert!((result.objective - 14.).abs() < 1e-12);
    solver
        .set_row_bounds(Bounds::at_most(vec![10., 10.]).unwrap())
        .unwrap();
    let next = solver.solve();
    assert_eq!(next.status, Status::Optimal);
    assert!((next.objective - 30.).abs() < 1e-12);
    assert!(solver.basis().is_none());
}

#[test]
fn packing_rechecks_prices_before_reusing_them_after_edits() {
    let lp = Problem::maximize(
        vec![1.5, 1.],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 0, 0.5), (1, 1, 1.)]).unwrap(),
        Bounds::at_most(vec![2., 4.]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let first = solver.solve();
    assert_eq!(first.status, Status::Optimal);
    solver
        .set_row_bounds(Bounds::at_most(vec![4., 7.]).unwrap())
        .unwrap();
    let repaired = solver.solve();
    assert_eq!(repaired.status, Status::Optimal);
    assert_eq!(repaired.x, [4., 5.]);
    assert_eq!(repaired.y, first.y);
    assert!(repaired.iterations < first.iterations);
    solver.set_objective(vec![2.5, 1.]).unwrap();
    let repriced = solver.solve();
    assert_eq!(repriced.status, Status::Optimal);
    assert_eq!(repriced.y, [2., 1.]);
    assert_eq!(repriced.objective, 15.);
}

#[test]
fn packing_falls_back_when_the_optimal_face_leaves_capacity_unused() {
    // Activity 0 needs more of resource 1 than is available at full
    // utilization of resource 0. Prices for fully occupied rows fail.
    let lp = Problem::minimize(
        vec![-4., -1.],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 0, 1.), (1, 1, 2.)]).unwrap(),
        Bounds::at_most(vec![8., 1.]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.x, [1., 0.]);
    assert!(solver.basis().is_some());
}

#[test]
fn assignment_distinguishes_a_singleton_job_from_a_fixed_supply() {
    // x0 is the only edge to job 0. It precedes the supply column x3
    // in the reversed balance equation -2 x0 - 2 x1 + 2 x3 = 0.
    let lp = Problem::minimize(
        vec![8., 7., 5., 4.],
        Csr::from_triplets(
            5,
            4,
            [
                (0, 0, -2.),
                (0, 1, -2.),
                (0, 3, 2.),
                (1, 0, 3.),
                (2, 1, 1.),
                (2, 2, 1.),
                (3, 2, 1.),
                (4, 3, 0.5),
            ],
        )
        .unwrap(),
        Bounds::equal_to(vec![0., 3., 1., 1., 0.5]).unwrap(),
        Bounds::nonnegative(4),
    )
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.iterations, 2);
    assert_eq!(result.x, [1., 0., 1., 1.]);
    assert_eq!((result.objective, result.dual_objective), (17., 17.));
    assert_eq!(2. * result.y[0] + 0.5 * result.y[4], 4.);
    assert!(solver.basis().is_none());
}

#[cfg(feature = "direct")]
#[test]
fn wide_interior_solve_handles_nonzero_lower_bounds() {
    // Every column consumes seven units across four rows. Summing
    // capacities bounds total production by 2m. Only the first m
    // activities earn seven, so the others should stay at 1/8.
    let m = 128;
    let n = 4 * m;
    let terms =
        (0..n).flat_map(|j| (0..4).map(move |k| ((j + k) % m, j, if k == 0 { 4. } else { 1. })));

    let lp = Problem::maximize(
        [vec![7.; m], vec![6.; 3 * m]].concat(),
        Csr::from_triplets(m, n, terms).unwrap(),
        Bounds::at_most(vec![14.; m]).unwrap(),
        Bounds::new(vec![0.125; n], vec![f64::INFINITY; n]).unwrap(),
    )
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let sol = solver.solve();
    assert_eq!(sol.status, Status::Optimal);
    assert!(solver.basis().is_none());
    assert!((sol.objective - (14. - 3. / 8.) * m as f64).abs() < 1e-6);
    assert!(sol.x[m..].iter().all(|x| (x - 0.125).abs() < 1e-8));
}

#[test]
fn unit_box_objective_face_is_checked_again_after_edits() {
    let lp = Problem::minimize(
        vec![1., 0., 0., 0., 0.],
        Csr::from_triplets(
            3,
            5,
            [
                (0, 0, 1.),
                (0, 1, 1.),
                (1, 2, 1.),
                (1, 3, 1.),
                (1, 4, 1.),
                (2, 2, 1.),
            ],
        )
        .unwrap(),
        Bounds::new(vec![1., 1., 0.25], vec![1., 1., 1.]).unwrap(),
        Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
    )
    .unwrap();
    let mut solver = Solver::new_auto(&lp, settings()).unwrap();
    let r = solver.solve();
    assert_eq!(r.status, Status::Optimal);
    assert_eq!(r.x, [0., 1., 1. / 3., 1. / 3., 1. / 3.]);
    assert_eq!(r.iterations, 0);
    assert!(solver.basis().is_none());
    solver
        .set_row_bounds(Bounds::new(vec![1., 1., 0.75], vec![1., 1., 1.]).unwrap())
        .unwrap();
    let r = solver.solve();
    assert_eq!(r.status, Status::Optimal);
    assert!(r.x[2] >= 0.75);
    assert!(solver.basis().is_some());
}

#[test]
fn crossover_selects_independent_rows_and_keeps_a_reusable_basis() {
    let lp = Problem::maximize(
        vec![1., -1.],
        Csr::from_triplets(
            3,
            2,
            [
                (0, 0, 1.),
                (0, 1, 1.),
                (1, 0, 2.),
                (1, 1, 2. + 1e-13),
                (2, 0, 1.),
                (2, 1, -1.),
            ],
        )
        .unwrap(),
        Bounds::equal_to(vec![1., 2. + 0.75e-13, -0.5]).unwrap(),
        Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
    )
    .unwrap();
    let mut s = Solver::new(&lp, settings()).unwrap();
    s.warm_start(&[0.25 + 1e-8, 0.75], &[1., 0.9, 0.]).unwrap();

    let invalid = Settings {
        precision: Precision::F32,
        ..settings()
    };
    assert_eq!(
        s.crossover(invalid),
        Err(SettingsError::UnsupportedSimplexProblem)
    );
    assert!(s.basis().is_none());
    s.crossover(settings()).unwrap();
    assert_eq!(s.basis().unwrap().0, &[BasisStatus::Basic; 2]);
    let r = s.solve();
    assert_eq!((r.status, r.iterations), (Status::Optimal, 0));
    assert!((r.objective + 0.5).abs() < 1e-10);
    s.set_objective(vec![2., 1.]).unwrap();
    s.crossover(settings()).unwrap();
    let r = s.solve();
    assert_eq!((r.status, r.iterations), (Status::Optimal, 0));
    assert!((r.objective - 1.25).abs() < 1e-10);
}

#[test]
fn pdhg_crossover_recomputes_untrusted_prices_and_repairs_infeasibility() {
    let p = Problem::minimize(
        vec![1.],
        Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
        Bounds::at_least(vec![0.25]).unwrap(),
        Bounds::new(vec![0.], vec![1.]).unwrap(),
    )
    .unwrap();

    for start in [false, true] {
        let mut s = Solver::new(&p, settings()).unwrap();

        if start {
            s.warm_start(&[0.9], &[-1e6]).unwrap();
        } else {
            assert_eq!(s.solve().status, Status::Optimal);
        }

        s.crossover(settings()).unwrap();
        let r = s.solve();
        assert_eq!(r.status, Status::Optimal);
        assert_eq!(r.x, [0.25]);
        assert_eq!(r.y, [1.]);

        if !start {
            assert_eq!(r.iterations, 0);
        }
    }
}

#[test]
fn crossover_push_hits_an_inactive_row_before_the_box() {
    let p = Problem::minimize(
        vec![0., 0.],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.)]).unwrap(),
        Bounds::new(vec![1., 0.25], vec![1., 0.75]).unwrap(),
        Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
    )
    .unwrap();
    let mut s = Solver::new(&p, settings()).unwrap();
    s.warm_start(&[0.5, 0.5], &[0., 0.]).unwrap();
    s.crossover(settings()).unwrap();
    assert_eq!(s.basis().unwrap().0, &[BasisStatus::Basic; 2]);
    let r = s.solve();
    assert_eq!((r.status, r.iterations), (Status::Optimal, 0));
    assert_eq!(r.x[0] + r.x[1], 1.);
    assert!([0.25, 0.75].contains(&r.x[0]));
    s.set_row_bounds(Bounds::new(vec![1., 0.375], vec![1., 0.625]).unwrap())
        .unwrap();
    let r = s.solve();
    assert_eq!((r.status, r.iterations), (Status::Optimal, 0));
    assert!([0.375, 0.625].contains(&r.x[0]));
}

#[test]
fn large_interior_uses_the_ordinary_basis() {
    let n = 257;
    let p = Problem::minimize(
        vec![1.; n],
        Csr::from_triplets(1, n, (0..n).map(|j| (0, j, 1.))).unwrap(),
        Bounds::equal_to(vec![128.5]).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap();
    let mut s = Solver::new(&p, settings()).unwrap();
    s.warm_start(&vec![0.5; n], &[1.]).unwrap();
    s.crossover(settings()).unwrap();

    let mut cold = Solver::new_simplex(&p, settings()).unwrap();
    assert_eq!(s.basis(), cold.basis());
    let r = s.solve();
    assert_eq!(r.status, Status::Optimal);
    assert_eq!(r.objective, cold.solve().objective);
}

#[test]
fn column_pushes_cross_a_large_fractional_face_and_obey_the_limit() {
    let n = 320;
    let p = Problem::minimize(
        vec![0.; n],
        Csr::from_triplets(n / 2, n, (0..n).map(|j| (j / 2, j, 1.))).unwrap(),
        Bounds::equal_to(vec![1.; n / 2]).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap();

    for limit in [10, 1000] {
        let mut s = Solver::new_auto(&p, settings()).unwrap();
        assert_eq!(s.solve().x, vec![0.5; n]);
        let count = s
            .crossover(Settings {
                iteration_limit: limit,
                ..settings()
            })
            .unwrap();

        if limit < n as u64 {
            assert_eq!(count, 0);
            assert!(
                s.basis()
                    .unwrap()
                    .1
                    .iter()
                    .all(|&b| b == BasisStatus::Basic)
            );
        } else {
            assert_eq!(count, n as u64);
            let r = s.solve();
            assert_eq!((r.status, r.iterations), (Status::Optimal, 0));
            assert!(
                r.x.as_chunks::<2>()
                    .0
                    .iter()
                    .all(|&v| v == [0., 1.] || v == [1., 0.])
            );
        }
    }
}

#[test]
fn noisy_blocker_does_not_reverse_a_column_push() {
    let n = 257;
    let mut cost = vec![0.; n];
    cost[0] = -1.;
    let p = Problem::minimize(
        cost,
        Csr::from_triplets(2, n, [(0, 0, 1e-6), (0, 1, 1.), (1, 1, 1.)]).unwrap(),
        Bounds::new(vec![0., 0.49999896], vec![0.49999991, 1.]).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap();

    let mut x = vec![0.5; n];
    x[0] = 0.01;
    let mut s = Solver::new(&p, settings()).unwrap();
    s.warm_start(&x, &[0.; 2]).unwrap();
    assert_eq!(s.crossover(settings()).unwrap(), n as u64);
    // Row zero is already violated by 1e-7. Moving x[0] backwards
    // by 0.1 would make row one block x[1] before x[0] reaches one.
    assert_eq!(s.basis().unwrap().0[0], BasisStatus::Upper);
    let r = s.solve();
    assert_eq!(r.status, Status::Optimal);
    assert!((r.objective + 0.95).abs() < 1e-9);
}

#[test]
fn noisy_crossover_agrees_with_vertex_enumeration() {
    // Include a known feasible point, duplicate normals, narrow faces,
    // and irrelevant dual hints. Enumerate every pair of bounding lines.
    let mut seed = 7129_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % 11) as f64 - 5.
    };

    for trial in 0..400 {
        let mut rows = vec![(1., 0., 1.), (-1., 0., 0.), (0., 1., 1.), (0., -1., 0.)];

        for _ in 0..4 {
            let (a, b) = (next(), next());
            rows.push((a, b, (a + b) * 0.5 + 0.125 * next().max(0.)));
        }
        let (a, b, c) = rows[4];
        rows.push((a * 1024., b * 1024., c * 1024.));

        let cost = [next(), next()];
        let mut best = f64::INFINITY;

        for &(u, v, h) in &rows {
            for &(w, z, k) in &rows {
                let det = u * z - v * w;

                if det == 0. {
                    continue;
                }
                let x = (h * z - v * k) / det;
                let y = (u * k - h * w) / det;

                if rows.iter().all(|&(a, b, c)| a * x + b * y <= c + 1e-10) {
                    best = best.min(cost[0] * x + cost[1] * y);
                }
            }
        }

        let build = if trial % 2 == 0 {
            Problem::minimize
        } else {
            Problem::maximize
        };
        let sign = if trial % 2 == 0 { 1. } else { -1. };
        let p = build(
            cost.map(|v| sign * v).to_vec(),
            Csr::from_triplets(
                rows.len(),
                2,
                rows.iter()
                    .enumerate()
                    .flat_map(|(i, &(a, b, _))| [(i, 0, a), (i, 1, b)]),
            )
            .unwrap(),
            Bounds::at_most(rows.iter().map(|r| r.2).collect()).unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();
        let mut s = Solver::new(&p, settings()).unwrap();
        let noise = if trial % 3 == 0 { 0.2 } else { 1e-8 };
        s.warm_start(&[0.5 + next() * noise, 0.5 + next() * noise], &[next(); 9])
            .unwrap();
        s.crossover(settings()).unwrap();
        let r = s.solve();
        assert_eq!(r.status, Status::Optimal, "{trial}: {r:?}");
        assert!(
            (sign * r.objective - best).abs() < 1e-7,
            "{trial}: {r:?} vs {best}"
        );
    }
}

#[test]
fn sparse_dual_pivots_match_dense_after_flips_and_refactors() {
    // Pad an identical LP with redundant rows. One column touches enough
    // rows to force dense forward solves between indexed solves.
    let solve = |m, padding| {
        let groups = 140;
        let active = 3 * groups;
        let n = active + padding;
        let mut entries = (0..active).map(|j| (j / 3, j, 1.)).collect::<Vec<_>>();
        // A broad row forces dense pricing between sparse pivots.
        // Fix the padding at zero so every model has the same solution.
        entries.extend((active..n).map(|j| (25, j, 1.)));
        let mut upper = vec![1.; active];
        upper.resize(n, 0.);
        entries.extend((groups..groups + 160).map(|i| (i, 211, 1.)));
        let mut b = vec![-1.; m];

        for (i, v) in b[..groups].iter_mut().enumerate() {
            *v = if i % 2 == 0 { 1.5 } else { 0.5 };
        }

        let mut costs = [1., 2., 3.].repeat(groups);
        costs.resize(n, 1.);
        let p = Problem::minimize(
            costs,
            Csr::from_triplets(m, n, entries).unwrap(),
            Bounds::at_least(b).unwrap(),
            Bounds::new(vec![0.; n], upper).unwrap(),
        )
        .unwrap();
        let mut s = Solver::new_simplex(&p, settings()).unwrap();
        let r = s.solve();
        assert_eq!(r.status, Status::Optimal);
        assert_eq!(r.objective, 175.);

        (
            r.iterations,
            r.x[..active].to_vec(),
            r.y[..groups].to_vec(),
            s.basis().unwrap().0[..active].to_vec(),
        )
    };
    let dense = solve(512, 0);
    assert_eq!(solve(2048, 0), dense);
    // Extra columns trigger indexed pricing with a short dense basis.
    assert_eq!(solve(512, 4097), dense);
}

#[test]
fn boxed_dual_flips_cross_multiple_pricing_blocks_in_order() {
    let n = 257;
    // A single violated row needs more than the first two pricing blocks.
    // Reverse cost order to separate scan order from breakpoint order.
    let p = Problem::minimize(
        (1..=n).rev().map(|v| v as f64).collect(),
        Csr::from_triplets(1, n, (0..n).map(|j| (0, j, 1.))).unwrap(),
        Bounds::at_least(vec![130.5]).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap();

    for budget in [32, 33, 96, 97, 130, 131] {
        let mut opts = settings();
        opts.iteration_limit = budget;
        let mut solver = Solver::new_simplex(&p, opts).unwrap();
        let result = solver.solve();
        assert_eq!(result.iterations, budget);

        if budget == 131 {
            assert_eq!(result.status, Status::Optimal);
            assert_eq!(result.x[n - 131], 0.5);
            assert!(result.x[n - 130..].iter().all(|&v| v == 1.));
        } else {
            assert_eq!(result.status, Status::IterationLimit);
        }
    }
}

#[test]
fn rounded_vertices_and_rays_still_certify_unbounded_lps() {
    // min x + y with 3x + 2y <= -1 and -x + 4y <= 2 recedes along (-4, -1).
    // The simplex stops at x = -2 with one ulp of roundoff, which leaves
    // the second row violated in exact arithmetic.
    let roundoff = Problem::minimize(
        vec![1., 1.],
        Csr::from_triplets(2, 2, [(0, 0, 3.), (0, 1, 2.), (1, 0, -1.), (1, 1, 4.)]).unwrap(),
        Bounds::at_most(vec![-1., 2.]).unwrap(),
        Bounds::free(2),
    )
    .unwrap();

    // max 1.5z - 3x with -x + 3y - z <= -7 and 3x - y + 2z <= 5 recedes
    // along (-5, 1, 8), tangent to both rows. The vertex (0, -9/5, 8/5)
    // and the unit ray (-1, 0.2, 1.6) have no exact f64 values.
    let rational = Problem::maximize(
        vec![-3., 0., 1.5],
        Csr::from_triplets(
            2,
            3,
            [
                (0, 0, -1.),
                (0, 1, 3.),
                (0, 2, -1.),
                (1, 0, 3.),
                (1, 1, -1.),
                (1, 2, 2.),
            ],
        )
        .unwrap(),
        Bounds::at_most(vec![-7., 5.]).unwrap(),
        Bounds::new(
            vec![f64::NEG_INFINITY, f64::NEG_INFINITY, -3.],
            vec![f64::INFINITY; 3],
        )
        .unwrap(),
    )
    .unwrap();

    for lp in [roundoff, rational] {
        let result = Solver::new_simplex(&lp, settings()).unwrap().solve();
        assert_eq!(result.status, Status::Unbounded);
        assert!(result.certificate.is_some_and(|ray| ray.verify(&lp)));
    }
}

#[test]
fn a_large_row_scale_cannot_hide_a_big_m_violation() {
    // x <= 1e9 y with x + z <= 7. Scaling the first row by 2^-30 shrinks
    // the violation of x = 7, y = 0 below the scaled stopping test.
    // The optimum keeps the row: x = 7 needs y = 7e-9.
    let lp = Problem::minimize(
        vec![-1., 1., 0.],
        Csr::from_triplets(2, 3, [(0, 0, -1.), (0, 1, 1e9), (1, 0, 1.), (1, 2, 1.)]).unwrap(),
        Bounds::new(vec![0., f64::NEG_INFINITY], vec![f64::INFINITY, 7.]).unwrap(),
        Bounds::new(vec![0.; 3], vec![f64::INFINITY, 1., 1.]).unwrap(),
    )
    .unwrap();

    let mut opts = settings();
    opts.tolerance = 1e-8;
    let result = Solver::new_simplex(&lp, opts).unwrap().solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.x[0], 7.);
    assert!((1e9 * result.x[1] - result.x[0]).abs() <= 1e-7);
}

#[test]
fn a_stalled_tighter_reprice_is_judged_in_original_units() {
    // Fixing w = 1 in y + w <= 1 forces y = 0 and x = 0 exactly. Within
    // the tolerance, y = 7e-9 still admits x = 7. The tighter reprice
    // cannot pivot that violation out, nor certify infeasibility.
    let lp = Problem::minimize(
        vec![-1., 1., 0., 0.],
        Csr::from_triplets(
            3,
            4,
            [
                (0, 0, -1.),
                (0, 1, 1e9),
                (1, 0, 1.),
                (1, 2, 1.),
                (2, 1, 1.),
                (2, 3, 1.),
            ],
        )
        .unwrap(),
        Bounds::new(
            vec![0., f64::NEG_INFINITY, f64::NEG_INFINITY],
            vec![f64::INFINITY, 7., 1.],
        )
        .unwrap(),
        Bounds::new(vec![0., 0., 0., 1.], vec![f64::INFINITY, 1., 1., 1.]).unwrap(),
    )
    .unwrap();

    let mut opts = settings();
    opts.tolerance = 1e-8;
    let result = Solver::new_simplex(&lp, opts).unwrap().solve();
    assert_eq!(result.status, Status::Optimal);
    assert!(result.residuals.primal <= 1e-8);
    let x = &result.x;
    assert!(1e9 * x[1] - x[0] >= -1e-7 && x[1] + x[3] <= 1. + 1e-7);
    // The exact optimum is zero. A tolerance point cannot raise the bound.
    assert!(result.dual_objective <= 0.);
}

#[test]
fn a_violation_below_the_tolerance_is_judged_without_a_certificate() {
    // x + y >= 1000 and x + y <= 1000 - 3e-8. The Farkas ray (1, -1) shows
    // a gap of 3e-8, too small next to its magnitude of 2000 to certify.
    // Relative to the bounds, x = (1000, 0) is within the tolerance.
    let lp = |upper: f64| {
        Problem::minimize(
            vec![1., 2.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 1.)]).unwrap(),
            Bounds::new(vec![1000., f64::NEG_INFINITY], vec![f64::INFINITY, upper]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap()
    };

    let mut opts = settings();
    opts.tolerance = 1e-8;
    let result = Solver::new_simplex(&lp(999.999_999_97), opts.clone())
        .unwrap()
        .solve();
    assert_eq!(result.status, Status::Optimal);
    assert!(result.residuals.primal <= 1e-8);
    assert!((result.objective - 1000.).abs() <= 1e-6);

    let infeasible = lp(999.);
    let result = Solver::new_simplex(&infeasible, opts).unwrap().solve();
    assert_eq!(result.status, Status::Infeasible);
    assert!(result.certificate.unwrap().verify(&infeasible));
}

#[test]
fn a_large_tableau_entry_cannot_hide_the_column_that_repairs_a_row() {
    // min w with 1e10 x - 2w <= -1, 1e6 y - z + 3w = 0 and 1e6 z >= 0,
    // so w = 0.5 is optimal. After scaling and one pivot, the only column
    // that can repair the violated row has an entry far below 1e-8 times
    // the row's largest one. It is unbounded, so the row proves nothing.
    let lp = Problem::minimize(
        vec![0., 0., 0., 1.],
        Csr::from_triplets(
            3,
            4,
            [
                (0, 0, 1e10),
                (0, 3, -2.),
                (1, 1, 1e6),
                (1, 2, -1.),
                (1, 3, 3.),
                (2, 2, 1e6),
            ],
        )
        .unwrap(),
        Bounds::new(
            vec![f64::NEG_INFINITY, 0., 0.],
            vec![-1., 0., f64::INFINITY],
        )
        .unwrap(),
        Bounds::nonnegative(4),
    )
    .unwrap();

    let mut opts = settings();
    opts.tolerance = 1e-8;
    let result = Solver::new_simplex(&lp, opts).unwrap().solve();
    assert_eq!(result.status, Status::Optimal);
    assert!(result.residuals.primal <= 1e-8);
    assert!((result.objective - 0.5).abs() <= 1e-9);
}

#[test]
fn a_bound_violation_cannot_stand_in_for_a_row() {
    // Reduced from a random LP. The optimum is 2 at x = (0, 1, 1). Keeping
    // x2 at zero needs x0 = -1 / 7e9, a bound violation near 1e-10 that
    // satisfies the first row and gives objective 1. At x0 = 0 that row
    // misses by 1.
    let lp = Problem::minimize(
        vec![0., 1., 1.],
        Csr::from_triplets(2, 3, [(0, 0, -7e9), (1, 0, 1.), (1, 1, 1.), (0, 2, 1.)]).unwrap(),
        Bounds::equal_to(vec![1., 1.]).unwrap(),
        Bounds::nonnegative(3),
    )
    .unwrap();

    let mut opts = settings();
    opts.tolerance = 1e-8;
    let result = Solver::new_simplex(&lp, opts).unwrap().solve();
    assert_eq!(result.status, Status::Optimal, "{result:?}");
    assert!((result.objective - 2.).abs() <= 3e-8, "{result:?}");
}

#[test]
fn a_row_with_a_zero_bound_cannot_borrow_tolerance_from_large_bounds() {
    // A random LP. Row r3 missed its zero bound by 1.4e-5, about the size of
    // its own terms but 1e-9 next to the bound 1e4 of r1, and the reported
    // objective was 56.0521. The exact optimum prices r3 at 890.6 and is
    // 2197795596829559 / 39201169559000.
    let lp = jkopt::parse_mps(
        r"NAME L863
ROWS
 N obj
 L r0
 L r1
 L r2
 G r3
 G r4
COLUMNS
 x0 obj 5.0
 x0 r0 -700.0
 x0 r1 -15.0
 x0 r2 3.0
 x0 r3 -1.5e-06
 x1 obj 5.0
 x1 r0 15000.0
 x1 r1 0.1
 x1 r4 2.0
 x2 obj 2.0
 x2 r0 3.0
 x2 r3 -100000.0
 x3 obj 1000.0
 x3 r1 1000.0
 x3 r2 -15000000.0
 x3 r3 1.0
 x3 r4 -0.0007
 x4 obj 0.5
 x4 r1 -2.0
 x4 r2 3.0
 x4 r4 -300.0
 x5 obj 0.5
 x5 r0 2.0
 x5 r1 100.0
 x5 r3 3.0
 x5 r4 -100000.0
 x6 obj 5.0
 x6 r2 7000000.0
 x6 r4 1.0
RHS
 rhs r0 3.0
 rhs r1 10000.0
 rhs r2 0.0
 rhs r3 0.0
 rhs r4 1.0
BOUNDS
 UP bnd x1 10000.0
 UP bnd x3 10000.0
 UP bnd x4 10.0
 UP bnd x5 10000.0
ENDATA
",
    )
    .unwrap()
    .problem;

    let mut opts = settings();
    opts.tolerance = 1e-8;
    let result = Solver::new_simplex(&lp, opts).unwrap().solve();
    assert_eq!(result.status, Status::Optimal, "{result:?}");
    let exact = 2_197_795_596_829_559. / 39_201_169_559_000.;
    assert!(
        (result.objective - exact).abs() <= 1e-8 * exact,
        "{result:?}"
    );
}

#[test]
fn rows_with_zero_bounds_cannot_hide_infeasibility_behind_a_large_bound() {
    // A random LP with no feasible point. The equality r0 and the row r1
    // missed their zero bounds by 3.3e-4 and 6.7e-4, which looked like
    // 7e-10 next to the bound 1e6 of r2, and the point was reported optimal.
    let lp = jkopt::parse_mps(
        r"NAME L1886
ROWS
 N obj
 E r0
 G r1
 E r2
 E r3
COLUMNS
 x0 obj 0.5
 x0 r2 300000000.0
 x0 r3 -300000.0
 x1 obj 1.0
 x1 r0 0.003
 x1 r1 -700000.0
 x1 r3 2.0
 x2 obj 1000.0
 x2 r1 2.0
 x2 r3 7.000000000000001e-05
 x3 obj 1000.0
 x3 r0 300000.0
 x3 r1 0.30000000000000004
 x3 r2 3.0
 x4 obj 1.0
 x4 r0 1.0
 x4 r1 -2.0
 x4 r2 3000000000.0
 x4 r3 1.0
 x5 obj 0.5
 x5 r1 1.5
RHS
 rhs r0 0.0
 rhs r1 0.0
 rhs r2 1000000.0
 rhs r3 -1.0
BOUNDS
 UP bnd x0 10000.0
 UP bnd x1 10000.0
 UP bnd x2 570000.0
 UP bnd x4 10000.0
 UP bnd x5 10.0
ENDATA
",
    )
    .unwrap()
    .problem;

    let mut opts = settings();
    opts.tolerance = 1e-8;
    let result = Solver::new_simplex(&lp, opts).unwrap().solve();
    assert_eq!(result.status, Status::Infeasible, "{result:?}");
    assert!(result.certificate.unwrap().verify(&lp));
}

#[test]
fn reprices_when_scaling_or_clamping_hides_an_active_constraint() {
    for (cost, matrix, upper, optimum) in [
        // Two nearly parallel rows meet at (3, 8). Cancellation in the
        // dual objective must not bias the accepted primal point.
        (
            [3., -1.],
            [-64., -402653184., -96., 1610612736.],
            [-3221225664., 12884901600.],
            1.,
        ),
        // The only dual repair is smaller than the normal pivot cutoff.
        (
            [-6., -3.],
            [536870912., 3221225472., -1610612736., -6.],
            [18253611008., -16106127381.],
            -72.,
        ),
        // The first row forces both variables to stay at zero.
        (
            [-6., -9.],
            [2., 50331648., 2147483648., 8192.],
            [0., 4.],
            0.,
        ),
        // A sub-epsilon negative x changes the second row after clamping.
        (
            [4., 5.],
            [201326592., -6., -536870912., -134217728.],
            [-12., -268435449.],
            10.,
        ),
        (
            [9., -3.],
            [-4., -32768., -1073741824., 33554432.],
            [-327692., -2885681143.],
            -3.,
        ),
        (
            [-5., -5.],
            [2097152., 1610612736., 67108864., -196608.],
            [14680064., 469762055.],
            -35.,
        ),
    ] {
        let coefficients = matrix
            .into_iter()
            .enumerate()
            .map(|(i, a)| (i / 2, i % 2, a));

        let problem = Problem::minimize(
            cost.to_vec(),
            Csr::from_triplets(2, 2, coefficients).unwrap(),
            Bounds::at_most(upper.to_vec()).unwrap(),
            Bounds::new(vec![0.; 2], vec![10.; 2]).unwrap(),
        )
        .unwrap();

        let mut solver = Solver::new_simplex(
            &problem,
            Settings {
                tolerance: 1e-8,
                ..settings()
            },
        )
        .unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!((result.objective - optimum).abs() < 1e-10);
        let warm = solver.solve();
        assert_eq!(warm.status, Status::Optimal);
        assert_eq!(warm.iterations, 0);
        assert!((warm.objective - optimum).abs() < 1e-10);
    }
}

#[test]
fn retains_reduced_cost_roundoff_through_endpoint_pricing() {
    // Reduced from seed 447374. The row price -7/3 and the optimal y
    // coordinate 2/3 both round, while the two dual terms exceed 7e10.
    let p = Problem::minimize(
        vec![4., 7.],
        Csr::from_triplets(1, 2, [(0, 0, -3_221_225_472.), (0, 1, -3.)]).unwrap(),
        Bounds::at_most(vec![-32_212_254_722.]).unwrap(),
        Bounds::new(vec![0.; 2], vec![10.; 2]).unwrap(),
    )
    .unwrap();

    let solution = Solver::new_simplex(&p, settings()).unwrap().solve();
    assert_eq!(solution.status, Status::Optimal, "{solution:?}");
    assert!((solution.objective - 134. / 3.).abs() < 1e-13);
    assert!((solution.dual_objective - 134. / 3.).abs() < 1e-13);
}

#[test]
fn recovers_scaled_vertices_and_bounds_after_cancellation() {
    for (seed, cost, rows, point) in [
        // A stale basic activity caused a retry to leave an exact solution.
        (
            329673,
            [0., 1.],
            [
                (262_144., -1_536., 2_351_616.),
                (-2., -4_194_304., -20_971_538.),
                (32., -3_221_225_472., -16_106_127_072.),
                (-3_221_225_472., 1_024., -28_991_024_126.),
                (-384., 2_048., 6_784.),
            ],
            [9., 5.],
        ),
        // A rounded update blocked the row until the basis was rebuilt.
        (
            801767,
            [0., 8.],
            [
                (-536_870_912., 2., -5_368_709_110.),
                (-3_072., -1_048_576., -5_273_600.),
                (4_194_304., -32., 41_942_883.),
                (-12_288., 24., -122_751.),
                (-32., -1_073_741_824., -5_368_709_432.),
            ],
            [10., 5.],
        ),
        // The ordinary row product rounded to its bound with zero gap.
        (
            777889,
            [8., -4.],
            [
                (786_432., 4_096., 7_118_848.),
                (65_536., 3_145_728., 32_047_104.),
                (1_048_576., 25_165_824., 261_095_425.),
                (-12., -402_653_184., -4_026_531_943.),
                (64., 8_192., 82_496.),
            ],
            [103. / 12., 10.],
        ),
        // A small reduced cost still matters on a bounded column.
        (
            813828,
            [-1., 0.],
            [
                (524_288., 1., 2_621_444.),
                (805_306_368., -3., 4_026_531_828.),
                (-3., 8., 22.),
                (-32., 805_306_368., 3_221_225_322.),
                (536_870_912., 512., 2_684_356_617.),
            ],
            [5., 4.],
        ),
        // The symmetric gap alone accepted a feasible but suboptimal
        // PDHG point. The box check can resolve the remaining gap.
        (
            157,
            [6., -2.],
            [
                (-6_144., -128., -12_288.),
                (-67_108_864., -8., -134_217_728.),
                (-256., 24., -512.),
                (-1_610_612_736., 25_165_824., -3_221_225_466.),
                (4_096., -4_194_304., 8_202.),
            ],
            [2.9375, 10.],
        ),
        // The violated row has a much smaller endpoint than the largest row.
        (
            103985,
            [2., -4.],
            [
                (-262_144., 1., -2_621_435.),
                (-1_073_741_824., -3_072., -10_737_433_600.),
                (16_384., 805_306_368., 4_026_695_683.),
                (-6_144., 2., -61_421.),
                (-196_608., 16., -1_965_997.),
            ],
            [10., 5.],
        ),
        // A fresh solve of the near-parallel basis must not undo the last exchange.
        (
            788437,
            [7., -2.],
            [
                (-805_306_368., -2., -4_026_531_854.),
                (67_108_864., 3., 335_544_341.),
                (-1_610_612_736., 3_072., -8_053_042_170.),
                (-12., 1_073_741_824., 7_516_192_718.),
                (96., 4., 517.),
            ],
            [5., 7.],
        ),
        // Rounding the gap above capacity used to block the last pivot.
        (
            832906,
            [4., -7.],
            [
                (-16., -3_221_225_472., -32_212_254_880.),
                (805_306_368., -1_536., 8_053_048_320.),
                (1_024., -64., 9_604.),
                (4_194_304., 768., 41_950_728.),
                (201_326_592., -50_331_648., 1_509_949_447.),
            ],
            [10., 10.],
        ),
        // The active row has a small right-hand side but a large coefficient.
        (
            795810,
            [7., -7.],
            [
                (-3_072., -64., 0.),
                (524_288., 4., 0.),
                (2_048., 402_653_184., 4.),
                (12., 1_073_741_824., 2.),
                (32., -49_152., 8.),
            ],
            [0., 0.],
        ),
        // A better point used to be rejected because its dual value
        // rounded away from the exact zero objective.
        (
            76570,
            [4., -3.],
            [
                (536_870_912., -8., 3_221_225_408.),
                (-50_331_648., 16., -301_989_760.),
                (67_108_864., -100_663_296., -402_653_178.),
                (-1_073_741_824., -25_165_824., -6_643_777_534.),
                (-1_610_612_736., 2., -9_663_676_397.),
            ],
            [6., 8.],
        ),
        // Oracle seed 16037
        (
            16037,
            [-9.0, -8.0],
            [
                (-1_610_612_736., 2., -16_106_127_358.),
                (12_582_912., -98_304., 125_730_816.),
                (100_663_296., 8_388_608., 1_015_021_574.),
                (67_108_864., 16_384., 671_105_026.),
                (-1_048_576., 524_288., -9_961_469.),
            ],
            [10.0, 1.0],
        ),
        // Oracle seed 20985
        (
            20985,
            [-8.0, 8.0],
            [
                (-50_331_648., -12., -402_653_244.),
                (-3_221_225_472., 256., -25_769_802_496.),
                (-1_073_741_824., -134_217_728., -9_261_023_226.),
                (4_194_304., -24., 33_554_318.),
                (3_221_225_472., -2., 25_769_803_766.),
            ],
            [8.0, 5.0],
        ),
        // Oracle seed 21254
        (
            21254,
            [6.0, 8.0],
            [
                (8., 2_147_483_648., 8_589_934_672.),
                (-6., -393_216., -1_572_924.),
                (24., -262_144., -1_048_327.),
                (-33_554_432., -3_072., -335_556_601.),
                (-1_536., 268_435_456., 1_073_726_472.),
            ],
            [10.0, 4.0],
        ),
        // Oracle seed 26752. The two large dual terms lose the low bits
        // of the bound even with the exact primal and dual vertices.
        (
            26752,
            [-7., 9.],
            [
                (-8., 805_306_368., 5_637_144_496.),
                (8_388_608., -1., 83_886_073.),
                (-8_192., 32., -81_687.),
                (8., 134_217_728., 939_524_179.),
                (-2_147_483_648., 128., -21_474_835_575.),
            ],
            [10_737_418_231. / 1_073_741_824., 887. / 128.],
        ),
    ] {
        let entries = rows
            .iter()
            .enumerate()
            .flat_map(|(i, &(a, b, _))| [(i, 0, a), (i, 1, b)]);

        let p = Problem::minimize(
            cost.to_vec(),
            Csr::from_triplets(rows.len(), 2, entries).unwrap(),
            Bounds::at_most(rows.map(|(_, _, rhs)| rhs).to_vec()).unwrap(),
            Bounds::new(vec![0.; 2], vec![10.; 2]).unwrap(),
        )
        .unwrap();

        let mut solver = Solver::new_simplex(
            &p,
            Settings {
                tolerance: 1e-8,
                ..settings()
            },
        )
        .unwrap();

        for pass in 0..2 {
            let result = solver.solve();
            assert_eq!(result.status, Status::Optimal, "{result:?}");
            assert_eq!(result.x, point, "{result:?}");
            assert_eq!(result.objective, cost[0] * point[0] + cost[1] * point[1]);

            if pass == 1 {
                assert_eq!(result.iterations, 0, "seed {seed}");
            }
        }

        // A small relative KKT residual on the same rows can fool PDHG
        // independently of the simplex pricing decision.
        if !matches!(seed, 157 | 16037 | 20985 | 21254 | 103985 | 795810) {
            continue;
        }

        for precision in [Precision::F32, Precision::F64] {
            let session = |iteration_limit| {
                Solver::new(
                    &p,
                    Settings {
                        tolerance: 1e-8,
                        iteration_limit,
                        precision,
                        ..settings()
                    },
                )
                .unwrap()
            };
            let mut first_order = session(100_000);
            let result = first_order.solve();
            assert_eq!(result.status, Status::Optimal, "{result:?}");
            assert_eq!(result.x, point, "{result:?}");
            assert_eq!(first_order.solve().iterations, 0);

            // A partial optional simplex run must still return the first
            // accepted PDHG point and charge the attempted pivots.
            // The direct feature finishes before reaching this boundary.
            #[cfg(not(feature = "direct"))]
            if seed == 157 {
                let before = session(730).solve();
                let after = session(731).solve();
                assert_eq!(before.status, Status::Optimal);
                assert_eq!(after.status, Status::Optimal);
                assert_eq!(before.iterations, 730);
                assert_eq!(after.iterations, 731);
                assert_eq!(after.x, before.x);
                assert_eq!(after.y, before.y);
                assert_eq!(after.residuals, before.residuals);
            }
        }
    }
}

#[test]
fn scaled_lp_check_respects_limits_and_keeps_the_maximization_center() {
    let lp = Problem::maximize(
        vec![1.],
        Csr::from_triplets(1, 1, [(0, 0, 1e9)]).unwrap(),
        Bounds::at_most(vec![1e9]).unwrap(),
        Bounds::nonnegative(1),
    )
    .unwrap();

    for (limit, time, expected) in [
        (0, None, Status::IterationLimit),
        (10, Some(Duration::ZERO), Status::TimeLimit),
        (10, None, Status::Optimal),
    ] {
        let mut solver = Solver::new(
            &lp,
            Settings {
                iteration_limit: limit,
                time_limit: time,
                tolerance: 1e-8,
                ..settings()
            },
        )
        .unwrap();

        let x = [1. + 1e-9];
        solver.warm_start(&x, &[1e-9]).unwrap();
        let answer = solver.solve();
        assert_eq!(answer.status, expected, "{answer:?}");
        assert!(answer.iterations <= limit);

        if expected == Status::Optimal {
            assert_eq!(answer.x, [1.]);
            assert!(answer.iterations > 0);
            let warm = solver.solve();
            assert_eq!(warm.status, Status::Optimal);
            assert_eq!(warm.iterations, 0);
        } else {
            assert_eq!(answer.x, x);
        }
    }
}

#[test]
fn the_origin_does_not_hide_improving_open_columns() {
    for bounded in [false, true] {
        let mut entries = vec![(0, 1, 1.)];

        if bounded {
            entries.push((0, 0, 1.));
        }

        let p = Problem::minimize(
            vec![-1e-10, 1.],
            Csr::from_triplets(1, 2, entries).unwrap(),
            Bounds::at_most(vec![1e15]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();

        for build in [Solver::new, Solver::new_simplex, Solver::new_auto] {
            let result = build(&p, Settings::default()).unwrap().solve();

            if bounded {
                assert_eq!(result.status, Status::Optimal);
                assert_eq!(result.objective, -1e5);
            } else {
                assert_eq!(result.status, Status::Unbounded);
                assert!(result.certificate.unwrap().verify(&p));
            }
        }
    }
}

#[test]
fn a_small_row_side_can_force_a_large_cost_or_prove_infeasibility() {
    let mut p = Problem::minimize(
        vec![1e12, 1.],
        Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, -1.)]).unwrap(),
        Bounds::at_least(vec![1e-10]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap();
    let result = Solver::new_simplex(&p, settings()).unwrap().solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.objective, 100.);
    p.set_var_bounds(Bounds::equal_to(vec![0.; 2]).unwrap())
        .unwrap();
    let result = Solver::new_simplex(&p, settings()).unwrap().solve();
    assert_eq!(result.status, Status::Infeasible);
    assert!(result.certificate.unwrap().verify(&p));
}

#[test]
fn a_small_limiting_coefficient_blocks_an_improving_ray() {
    let p = Problem::minimize(
        vec![-1., 1.],
        Csr::from_triplets(2, 2, [(0, 0, 1e-10), (0, 1, 1.), (1, 0, 1.)]).unwrap(),
        Bounds::new(vec![f64::NEG_INFINITY, 0.], vec![1., f64::INFINITY]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap();
    let result = Solver::new_simplex(&p, settings()).unwrap().solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.objective, -1e10);
}

#[test]
fn independent_weighted_rows_recover_fractional_prices_after_edits() {
    let a = Csr::from_triplets(2, 4, [(0, 0, 2.), (0, 1, -3.), (1, 2, 4.)]).unwrap();
    let p = Problem::maximize(
        vec![4., -3., -2., 1.],
        a,
        Bounds::new(vec![-2., 1.], vec![3., 5.]).unwrap(),
        Bounds::new(vec![0., -2., 0., 0.], vec![2.; 4]).unwrap(),
    )
    .unwrap();
    let mut solver = Solver::new_auto(&p, settings()).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.x[0], 2.);
    assert!((result.x[1] - 1. / 3.).abs() < 1e-14);
    assert_eq!(result.y, [1., -0.5]);
    assert_eq!(result.objective, 8.5);
    assert_eq!(solver.solve().iterations, 0);
    solver
        .set_row_bounds(Bounds::equal_to(vec![7., 4.]).unwrap())
        .unwrap();
    let result = solver.solve();
    assert_eq!(result.x, [2., -1., 1., 2.]);
    assert_eq!(result.objective, 11.);
    solver
        .set_row_bounds(Bounds::equal_to(vec![12., 4.]).unwrap())
        .unwrap();
    assert_eq!(solver.solve().status, Status::Infeasible);
}

#[test]
fn a_large_box_endpoint_preserves_the_active_capacity() {
    let p = Problem::minimize(
        vec![-1., 0.],
        Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
        Bounds::at_most(vec![1e4]).unwrap(),
        Bounds::new(vec![0., 1.], vec![1e22, 1.]).unwrap(),
    )
    .unwrap()
    .with_offset(-1e15)
    .unwrap();
    let result = Solver::new_auto(&p, settings()).unwrap().solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.x, [9999., 1.]);
}

#[test]
fn translating_an_unrelated_column_preserves_an_improving_ray() {
    let p = Problem::minimize(
        vec![-1e-10, 1.],
        Csr::from_triplets(1, 2, [(0, 1, 1.)]).unwrap(),
        Bounds::at_most(vec![2.]).unwrap(),
        Bounds::new(vec![0., 1.], vec![f64::INFINITY; 2]).unwrap(),
    )
    .unwrap();

    for build in [Solver::new, Solver::new_simplex, Solver::new_auto] {
        let result = build(&p, settings()).unwrap().solve();
        assert_eq!(result.status, Status::Unbounded);
        assert!(result.certificate.unwrap().verify(&p));
    }
}

#[test]
fn independent_balances_bound_open_columns_with_either_sign() {
    let n = 256;
    let a = Csr::from_triplets(
        n,
        3 * n,
        (0..n).flat_map(|i| {
            let s = if i % 2 == 0 { 1. } else { -1. };
            [(i, 3 * i, -s), (i, 3 * i + 1, 2. * s), (i, 3 * i + 2, s)]
        }),
    )
    .unwrap();

    let rhs = (0..n)
        .map(|i| if i % 2 == 0 { 10. } else { -10. })
        .collect();

    let lp = Problem::maximize(
        [-5., 6., 2.].repeat(n),
        a,
        Bounds::equal_to(rhs).unwrap(),
        Bounds::nonnegative(3 * n),
    )
    .unwrap();

    let mut solver = Solver::new_auto(
        &lp,
        Settings {
            iteration_limit: 128,
            ..settings()
        },
    )
    .unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.objective, 30. * n as f64);
    assert_eq!(result.dual_objective, result.objective);
    assert_eq!(result.x, [0., 5., 0.].repeat(n));
}
