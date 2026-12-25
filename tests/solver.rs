//! Behavior of the solver session, exercised through the public interface.

use std::time::Duration;

use jkopt::{Bounds, Csr, Device, Precision, Problem, Settings, SettingsError, Solver, Status};

/// A small deterministic generator, so the tests need no dependency.
struct Random(u64);

impl Random {
    /// A value in `[0, 1)`.
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// A value in `[low, high)`.
    fn range(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * self.unit()
    }

    fn below(&mut self, bound: usize) -> usize {
        (self.unit() * bound as f64) as usize
    }
}

/// Builds a random linear program around a planted optimal primal-dual pair
/// and returns it with its optimal objective value.
///
/// Every variable sits at its lower bound, at its upper bound, or strictly
/// between them, with a reduced cost of the matching sign; every row is an
/// equality, active on one side with a multiplier of the matching sign, or
/// inactive. The pair then satisfies the optimality conditions exactly.
fn planted(seed: u64, rows: usize, cols: usize) -> (Problem, f64) {
    let mut random = Random(seed);
    let mut entries = Vec::new();

    for row in 0..rows {
        for _ in 0..3 {
            entries.push((row, random.below(cols), random.range(-1.0, 1.0)));
        }
    }
    for col in 0..cols {
        entries.push((col % rows, col, random.range(0.5, 1.5)));
    }
    let a = Csr::from_triplets(rows, cols, entries).unwrap();

    let mut x = vec![0.0; cols];

    let mut objective = vec![0.0; cols];
    let (mut var_lower, mut var_upper) = (vec![0.0; cols], vec![0.0; cols]);

    for col in 0..cols {
        x[col] = random.range(-2.0, 2.0);
        (var_lower[col], var_upper[col], objective[col]) = match random.below(4) {
            0 => (x[col], f64::INFINITY, random.range(0.1, 1.0)),
            1 => (
                x[col],
                x[col] + random.range(1.0, 2.0),
                random.range(0.1, 1.0),
            ),
            2 => (f64::NEG_INFINITY, x[col], -random.range(0.1, 1.0)),
            _ => (x[col] - 1.0, x[col] + 1.0, 0.0),
        };
    }

    let mut activity = vec![0.0; rows];
    a.mul_vec(&x, &mut activity);
    let mut y = vec![0.0; rows];
    let (mut row_lower, mut row_upper) = (vec![0.0; rows], vec![0.0; rows]);

    for row in 0..rows {
        (row_lower[row], row_upper[row], y[row]) = match random.below(4) {
            0 => (activity[row], activity[row], random.range(-1.0, 1.0)),
            1 => (activity[row], f64::INFINITY, random.range(0.1, 1.0)),
            2 => (f64::NEG_INFINITY, activity[row], -random.range(0.1, 1.0)),
            _ => (activity[row] - 1.0, activity[row] + 1.0, 0.0),
        };
    }

    // c = Aᵀy + reduced costs.
    let mut aty = vec![0.0; cols];
    a.transpose().mul_vec(&y, &mut aty);

    for (cost, aty) in objective.iter_mut().zip(&aty) {
        *cost += aty;
    }

    let optimum = objective.iter().zip(&x).map(|(c, x)| c * x).sum();
    let problem = Problem::minimize(
        objective,
        a,
        Bounds::new(row_lower, row_upper).unwrap(),
        Bounds::new(var_lower, var_upper).unwrap(),
    )
    .unwrap();
    (problem, optimum)
}

fn settings(precision: Precision, tolerance: f64) -> Settings {
    Settings {
        precision,
        tolerance,
        time_limit: Some(Duration::from_secs(60)),
        ..Settings::default()
    }
}

#[test]
fn unrelated_large_rhs_cannot_make_the_origin_optimal() {
    let p = Problem::minimize(
        vec![1., 0.],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap(),
        Bounds::new(vec![1., f64::NEG_INFINITY], vec![f64::INFINITY, 1e12]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap();

    let solution = Solver::new(
        &p,
        Settings {
            iteration_limit: 4096,
            ..settings(Precision::F64, 1e-8)
        },
    )
    .unwrap()
    .solve();
    assert_eq!(solution.status, Status::Optimal, "{solution:?}");
    assert!((solution.objective - 1.).abs() < 1e-7, "{solution:?}");
}

#[test]
fn planted_optimum_is_recovered_in_both_precisions() {
    for seed in 1..=6 {
        let (problem, optimum) = planted(seed, 20, 30);

        for precision in [Precision::F32, Precision::F64] {
            let solution = Solver::new(&problem, settings(precision, 1e-6))
                .unwrap()
                .solve();
            assert_eq!(solution.status, Status::Optimal, "seed {seed}, {precision}");
            let worst = solution
                .residuals
                .primal
                .max(solution.residuals.dual)
                .max(solution.residuals.gap);
            assert!(worst <= 1e-6, "seed {seed}, {precision}: residual {worst}");
            let error = (solution.objective - optimum).abs() / (1.0 + optimum.abs());
            assert!(
                error <= 1e-4,
                "seed {seed}, {precision}: objective error {error}"
            );
        }
    }
}

#[test]
fn single_precision_iteration_reaches_double_precision_residuals() {
    let (problem, optimum) = planted(7, 40, 60);
    let solution = Solver::new(&problem, settings(Precision::F32, 1e-10))
        .unwrap()
        .solve();
    assert_eq!(solution.status, Status::Optimal);
    assert!((solution.objective - optimum).abs() <= 1e-8 * (1.0 + optimum.abs()));
}

#[test]
fn mixed_precision_does_not_change_the_requested_device() {
    let (p, _) = planted(2, 4, 6);
    let precision = Precision::Mixed;
    assert_eq!(precision.to_string(), "mixed");

    for device in [Device::Cpu, Device::CpuGrid { rows: 1, cols: 1 }] {
        let options = Settings {
            device,
            precision,
            ..Settings::default()
        };
        assert_eq!(
            Solver::new(&p, options).unwrap_err(),
            SettingsError::PrecisionUnsupported { device, precision }
        );
    }

    for (device, enabled) in [
        (Device::Wgpu, cfg!(feature = "wgpu")),
        (Device::Cuda, cfg!(feature = "cuda")),
    ] {
        if !enabled {
            let options = Settings {
                device,
                precision,
                ..Settings::default()
            };
            assert_eq!(
                Solver::new(&p, options).unwrap_err(),
                SettingsError::DeviceUnavailable { device }
            );
        }
    }
}

#[test]
fn single_step_sessions_can_move_past_an_initial_residual_increase() {
    let p = Problem::minimize(
        vec![100.],
        Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
        Bounds::at_least(vec![1.]).unwrap(),
        Bounds::nonnegative(1),
    )
    .unwrap();

    let mut solver = Solver::new(
        &p,
        Settings {
            iteration_limit: 1,
            ..settings(Precision::F32, 1e-8)
        },
    )
    .unwrap();
    let first = solver.solve();
    assert_eq!(first.status, Status::IterationLimit);
    assert_eq!(first.y, [0.]);
    let second = solver.solve();
    assert!(second.y[0] > 0., "{second:?}");
}

#[test]
fn single_precision_returns_the_lowest_residual_at_a_limit() {
    let p = Problem::maximize(
        vec![1., 2.],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 2.), (1, 1, 1.)]).unwrap(),
        Bounds::at_most(vec![3., 4.]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap();

    let options = |iteration_limit| Settings {
        iteration_limit,
        check_every: 1,
        ..settings(Precision::F32, 1e-12)
    };
    let earlier = Solver::new(&p, options(14)).unwrap().solve();
    let mut solver = Solver::new(&p, options(15)).unwrap();
    let limited = solver.solve();

    assert_eq!(
        (limited.status, limited.iterations),
        (Status::IterationLimit, 15)
    );
    assert_eq!(earlier.restarts, limited.restarts);
    assert_eq!(earlier.x, limited.x);
    assert_eq!(earlier.y, limited.y);
    assert_eq!(earlier.objective, limited.objective);
    assert_eq!(earlier.dual_objective, limited.dual_objective);
    assert_eq!(earlier.residuals, limited.residuals);
    assert!(limited.residuals.primal < 0.022);
    assert_eq!(p.objective_value(&limited.x), limited.objective);

    let mut regrade = Solver::new(&p, options(0)).unwrap();
    regrade.warm_start(&limited.x, &limited.y).unwrap();
    let checked = regrade.solve();
    assert_eq!(checked.residuals, limited.residuals);
    assert_eq!(checked.dual_objective, limited.dual_objective);

    #[cfg(feature = "hooks")]
    {
        let control = jkopt::Control::new();
        let mut session = Solver::new(
            &p,
            Settings {
                control: Some(control.clone()),
                ..options(32)
            },
        )
        .unwrap();
        let stopped = session
            .solve_with_hook(|step, _| {
                if step == 15 {
                    control.cancel();
                }
                true
            })
            .unwrap();
        assert_eq!(
            (stopped.status, stopped.iterations),
            (Status::Interrupted, 15)
        );
        assert_eq!(stopped.x, earlier.x);
        assert_eq!(stopped.y, earlier.y);
        assert_eq!(stopped.residuals, earlier.residuals);
    }

    solver.set_objective(vec![-1., -2.]).unwrap();
    let changed = solver.solve();
    assert_eq!(changed.objective, -changed.x[0] - 2. * changed.x[1]);
    assert!(changed.objective > -1.);
}

#[test]
fn maximizing_mirrors_minimizing_the_negated_objective() {
    let (problem, optimum) = planted(3, 20, 30);
    let negated = Problem::maximize(
        problem.objective().iter().map(|c| -c).collect(),
        problem.constraints().clone(),
        problem.row_bounds().clone(),
        problem.var_bounds().clone(),
    )
    .unwrap();

    let min = Solver::new(&problem, settings(Precision::F64, 1e-8))
        .unwrap()
        .solve();

    let max = Solver::new(&negated, settings(Precision::F64, 1e-8))
        .unwrap()
        .solve();
    assert_eq!(max.status, Status::Optimal);
    assert!((max.objective + optimum).abs() <= 1e-6 * (1.0 + optimum.abs()));
    assert_eq!(max.iterations, min.iterations);

    for (max_y, min_y) in max.y.iter().zip(&min.y) {
        assert_eq!(*max_y, -min_y);
    }
}

#[test]
fn solving_an_optimal_point_again_takes_no_iterations() {
    let (problem, _) = planted(4, 20, 30);
    let mut solver = Solver::new(&problem, settings(Precision::F64, 1e-6)).unwrap();
    let first = solver.solve();
    assert!(first.iterations > 0);
    let second = solver.solve();
    assert_eq!(second.status, Status::Optimal);
    assert_eq!(second.iterations, 0);
    assert_eq!(second.x, first.x);
}

#[test]
fn a_small_data_change_is_cheaper_from_the_previous_solution() {
    let (problem, _) = planted(5, 40, 60);
    let mut session = Solver::new(&problem, settings(Precision::F64, 1e-6)).unwrap();
    session.solve();

    // The planted pair is strictly complementary, so a small change of the
    // objective keeps the problem bounded.
    let mut random = Random(99);
    let nudged: Vec<f64> = problem
        .objective()
        .iter()
        .map(|c| c + 1e-3 * random.range(-1.0, 1.0))
        .collect();
    session.set_objective(nudged.clone()).unwrap();
    let warm = session.solve();

    let mut changed = problem.clone();
    changed.set_objective(nudged).unwrap();
    let cold = Solver::new(&changed, settings(Precision::F64, 1e-6))
        .unwrap()
        .solve();

    assert_eq!(cold.status, Status::Optimal);
    assert_eq!(warm.status, Status::Optimal);
    assert!((warm.objective - cold.objective).abs() <= 1e-4 * (1.0 + cold.objective.abs()));
    assert!(
        warm.iterations < cold.iterations,
        "warm {} vs cold {}",
        warm.iterations,
        cold.iterations
    );
}

#[test]
fn an_explicit_warm_start_at_the_solution_is_accepted_as_optimal() {
    let (problem, _) = planted(6, 20, 30);
    let solved = Solver::new(&problem, settings(Precision::F64, 1e-6))
        .unwrap()
        .solve();

    let mut fresh = Solver::new(&problem, settings(Precision::F64, 1e-6)).unwrap();
    fresh.warm_start(&solved.x, &solved.y).unwrap();
    assert_eq!(fresh.solve().iterations, 0);
    assert!(fresh.warm_start(&solved.x[1..], &solved.y).is_err());
    let mut undefined = solved.y.clone();
    undefined[0] = f64::NAN;
    assert!(fresh.warm_start(&solved.x, &undefined).is_err());
}

#[test]
fn limits_stop_the_solve_with_the_point_reached_so_far() {
    let (problem, _) = planted(2, 20, 30);
    let limited = Settings {
        iteration_limit: 10,
        ..settings(Precision::F64, 1e-9)
    };
    let mut solver = Solver::new(&problem, limited).unwrap();
    let solution = solver.solve();
    assert_eq!(solution.status, Status::IterationLimit);
    assert_eq!(solution.iterations, 10);
    assert!(solution.x.iter().all(|x| x.is_finite()));

    // A limit of one step returns the point after that step, not the start.
    let at = |iteration_limit| {
        let settings = Settings {
            iteration_limit,
            ..settings(Precision::F64, 1e-9)
        };
        Solver::new(&problem, settings).unwrap().solve()
    };
    let (start, one) = (at(0), at(1));
    assert_eq!((start.iterations, one.iterations), (0, 1));
    assert_ne!(start.x, one.x);

    let no_time = Settings {
        time_limit: Some(Duration::ZERO),
        ..settings(Precision::F64, 1e-9)
    };
    let solution = Solver::new(&problem, no_time).unwrap().solve();
    assert_eq!(solution.status, Status::TimeLimit);
    assert_eq!(solution.iterations, 0);
}

#[test]
fn invalid_settings_are_rejected() {
    let (problem, _) = planted(1, 5, 8);

    for (tolerance, check_every, setting) in [
        (0.0, 64, "tolerance"),
        (f64::NAN, 64, "tolerance"),
        (f64::INFINITY, 64, "tolerance"),
        (1e-4, 0, "check_every"),
    ] {
        let settings = Settings {
            tolerance,
            check_every,
            ..Settings::default()
        };
        assert_eq!(
            Solver::new(&problem, settings).unwrap_err(),
            SettingsError::NotPositive { setting }
        );
    }
}

#[test]
fn sessions_can_move_between_threads() {
    let (problem, _) = planted(1, 5, 8);
    let mut solver = Solver::new(&problem, Settings::default()).unwrap();
    let solution = std::thread::spawn(move || solver.solve()).join().unwrap();
    assert_eq!(solution.status, Status::Optimal);
}

#[test]
fn zero_threads_are_rejected() {
    let (problem, _) = planted(1, 5, 8);
    let settings = Settings {
        threads: 0,
        ..Settings::default()
    };
    assert_eq!(
        Solver::new(&problem, settings).unwrap_err(),
        SettingsError::NotPositive { setting: "threads" }
    );
}

#[cfg(not(feature = "threads"))]
#[test]
fn threads_this_build_lacks_are_rejected() {
    let (problem, _) = planted(1, 5, 8);
    let settings = Settings {
        threads: 2,
        ..Settings::default()
    };
    assert_eq!(
        Solver::new(&problem, settings).unwrap_err(),
        SettingsError::ThreadsUnavailable
    );
}

#[cfg(feature = "threads")]
#[test]
fn planted_optimum_is_recovered_on_several_threads() {
    for precision in [Precision::F32, Precision::F64] {
        let (problem, optimum) = planted(2, 40, 60);
        let several = Settings {
            threads: 4,
            ..settings(precision, 1e-6)
        };
        let solution = Solver::new(&problem, several).unwrap().solve();
        assert_eq!(solution.status, Status::Optimal, "{precision}");
        let error = (solution.objective - optimum).abs() / (1.0 + optimum.abs());
        assert!(error <= 1e-4, "{precision}: objective error {error}");
    }
}

#[test]
fn a_device_this_build_lacks_is_rejected() {
    let (problem, _) = planted(1, 5, 8);
    let lacking = [
        #[cfg(not(feature = "wgpu"))]
        Device::Wgpu,
        #[cfg(not(feature = "cuda"))]
        Device::Cuda,
    ];

    for device in lacking {
        let settings = Settings {
            device,
            ..Settings::default()
        };
        assert_eq!(
            Solver::new(&problem, settings).unwrap_err(),
            SettingsError::DeviceUnavailable { device }
        );
    }
}

fn assignment(n: usize) -> Problem {
    let entries = (0..n * n).flat_map(|j| [(j / n, j, 1.), (n + j % n, j, 1.)]);
    Problem::minimize(
        vec![1.; n * n],
        Csr::from_triplets(2 * n, n * n, entries).unwrap(),
        Bounds::equal_to(vec![1.; 2 * n]).unwrap(),
        Bounds::nonnegative(n * n),
    )
    .unwrap()
}

#[test]
fn assignment_checks_the_initial_point_before_accepting_or_saving_it() {
    let n = 8;
    let tol = 1e-6;
    let mut p = assignment(n);

    let mut exact = vec![0.; n * n];

    for i in 0..n {
        exact[i * n + i] = 1.;
    }

    p.set_objective(exact.iter().map(|x| 2. - x).collect())
        .unwrap();
    let solve = |x: &[f64]| {
        let options = Settings {
            iteration_limit: 0,
            ..settings(Precision::F32, tol)
        };
        let mut solver = Solver::new(&p, options).unwrap();
        solver.warm_start(x, &vec![0.5; 2 * n]).unwrap();
        solver.solve()
    };

    assert_eq!(solve(&exact).status, Status::Optimal);
    // Two rows miss by twice the tolerance. Both relative measures pass.
    let mut unbalanced = exact.clone();
    unbalanced[0] += 2. * tol;
    let limited = solve(&unbalanced);
    assert_eq!(limited.status, Status::IterationLimit);
    assert_eq!(limited.iterations, 0);
    assert_eq!(limited.x, unbalanced);

    // Every row is exact but a symmetric relative gap masks the cost excess.
    let mut expensive = exact;

    for i in 0..n {
        expensive[i * n + i] -= 1.5 * tol;
        expensive[i * n + (i + 1) % n] = 1.5 * tol;
    }
    assert_eq!(solve(&expensive).status, Status::IterationLimit);
}

#[test]
fn assignment_recognition_follows_bound_updates_and_preserves_fractional_optima() {
    let n = 4;
    let mut p = assignment(n);
    p.set_objective(vec![0.; n * n]).unwrap();
    let options = Settings {
        iteration_limit: 0,
        ..settings(Precision::F32, 1e-6)
    };
    let mut solver = Solver::new(&p, options).unwrap();

    let mut point = vec![0.25; n * n];
    point[0] += 2e-6;
    solver.warm_start(&point, &[0.; 8]).unwrap();
    assert_eq!(solver.solve().status, Status::IterationLimit);

    solver
        .set_row_bounds(Bounds::equal_to(vec![2.; 8]).unwrap())
        .unwrap();
    solver.warm_start(&[0.5; 16], &[0.; 8]).unwrap();
    assert_eq!(solver.solve().status, Status::Optimal);

    solver.set_row_bounds(p.row_bounds().clone()).unwrap();
    solver.warm_start(&point, &[0.; 8]).unwrap();
    assert_eq!(solver.solve().status, Status::IterationLimit);
    solver.warm_start(&[0.25; 16], &[0.; 8]).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert_eq!(result.x, [0.25; 16]);
}

#[test]
fn assignment_prices_unbounded_columns_at_a_warm_start() {
    // At the identity permutation the prices exactly match its cost.
    // The cheaper cyclic shift leaves small negative reduced costs that
    // are absent from the reported dual objective (no upper bounds).
    let n = 8;
    let tol = 1e-6;
    let mut p = assignment(n);

    let mut costs = vec![2.; n * n];

    let mut x = vec![0.; n * n];

    for i in 0..n {
        x[i * n + i] = 1.;
        costs[i * n + i] = 1.;
        costs[i * n + (i + 1) % n] = 1. - 1.5 * tol;
    }
    p.set_objective(costs).unwrap();

    let options = Settings {
        iteration_limit: 0,
        ..settings(Precision::F32, tol)
    };
    let mut solver = Solver::new(&p, options).unwrap();
    solver.warm_start(&x, &vec![0.5; 2 * n]).unwrap();
    assert_eq!(solver.solve().status, Status::IterationLimit);
}

fn check_assignment_updates(device: Device) {
    let n = 32;
    let mut p = assignment(n);

    for tol in [1e-4, 1e-6] {
        let mut random = Random(8129);
        let options = Settings {
            device,
            ..settings(Precision::F32, tol)
        };
        let mut session = Solver::new_lp(&p, options.clone()).unwrap();

        for round in 0..5 {
            let costs = (0..n * n)
                .map(|j| {
                    if j % n == (j / n + round) % n {
                        1.
                    } else {
                        1.25 + random.unit()
                    }
                })
                .collect::<Vec<_>>();
            p.set_objective(costs.clone()).unwrap();
            session.set_objective(costs).unwrap();

            let mut cold = Solver::new_lp(&p, options.clone()).unwrap();

            for solver in [&mut cold, &mut session] {
                let s = solver.solve();
                assert_eq!(s.status, Status::Optimal);
                assert!(s.x.iter().all(|&x| x >= 0.));
                for i in 0..2 * n {
                    let sum = p.constraints().row_dot(i, &s.x);
                    assert!(
                        (sum - 1.).abs() <= tol,
                        "{device:?} round {round} row {i}: {sum} at {tol}"
                    );
                }

                let cost: f64 = p.objective().iter().zip(&s.x).map(|(c, x)| c * x).sum();
                assert!((cost / n as f64 - 1.).abs() <= tol, "{cost} at {tol}");
                let again = solver.solve();
                assert_eq!(again.status, Status::Optimal);
                assert_eq!(again.iterations, 0);
                assert_eq!(again.x, s.x);
            }
        }
    }
}

fn check_scaled_assignments(device: Device) {
    // All six permutations are cheap to enumerate. Mixed signs, tied
    // objectives and scaled rows exercise cases without planted minima.
    let scale = [2., -0.5, 1., -4., 0.25, 1.];
    let entries = (0..9).flat_map(|j| {
        let (i, k) = (j / 3, 3 + j % 3);
        [(i, j, scale[i]), (k, j, scale[k])]
    });

    let p = Problem::maximize(
        vec![0.; 9],
        Csr::from_triplets(6, 9, entries).unwrap(),
        Bounds::equal_to(scale.to_vec()).unwrap(),
        Bounds::nonnegative(9),
    )
    .unwrap();

    let tolerance = 1e-6;
    let mut solver = Solver::new(
        &p,
        Settings {
            device,
            iteration_limit: 20_000,
            ..settings(Precision::F32, tolerance)
        },
    )
    .unwrap();

    let mut random = Random(48951);

    for round in 0..1_000 {
        let costs: Vec<_> = (0..9)
            .map(|_| (random.below(17) as f64 - 8.) / 4.)
            .collect();

        let best = [
            [0, 4, 8],
            [0, 5, 7],
            [1, 3, 8],
            [1, 5, 6],
            [2, 3, 7],
            [2, 4, 6],
        ]
        .map(|[a, b, c]| costs[a] + costs[b] + costs[c])
        .into_iter()
        .fold(f64::NEG_INFINITY, f64::max);
        solver.set_objective(costs.clone()).unwrap();
        let s = solver.solve();
        assert_eq!(s.status, Status::Optimal, "round {round}");
        for (i, &b) in scale.iter().enumerate() {
            assert!((p.constraints().row_dot(i, &s.x) / b - 1.).abs() <= tolerance);
        }

        let value: f64 = costs.iter().zip(&s.x).map(|(c, x)| c * x).sum();
        assert!(
            (value - best).abs() <= tolerance * best.abs().max(1.),
            "round {round}: {value} vs {best}"
        );
    }
}

#[test]
fn assignment_updates_on_cpu() {
    check_assignment_updates(Device::Cpu);

    check_scaled_assignments(Device::Cpu);
}

#[cfg(feature = "wgpu")]
#[test]
fn assignment_updates_on_wgpu() {
    check_assignment_updates(Device::Wgpu);

    check_scaled_assignments(Device::Wgpu);
}

/// These need a GPU, so they only run with `cargo test --features wgpu`.
#[cfg(feature = "wgpu")]
mod wgpu {
    use super::*;

    fn on_gpu(tolerance: f64) -> Settings {
        Settings {
            device: Device::Wgpu,
            ..settings(Precision::F32, tolerance)
        }
    }

    #[test]
    fn planted_optimum_is_recovered_on_the_gpu() {
        for seed in 1..=3 {
            let (problem, optimum) = planted(seed, 40, 60);
            let solution = Solver::new(&problem, on_gpu(1e-6)).unwrap().solve();
            assert_eq!(solution.status, Status::Optimal, "seed {seed}");
            let error = (solution.objective - optimum).abs() / (1.0 + optimum.abs());
            assert!(error <= 1e-5, "seed {seed}: objective error {error}");
        }
    }

    /// The correction design must survive the device's arithmetic, which is
    /// free to reassociate and contract in ways the host is not.
    #[test]
    fn single_precision_on_the_gpu_reaches_double_precision_residuals() {
        let (problem, _) = planted(7, 30, 45);
        let solution = Solver::new(&problem, on_gpu(1e-10)).unwrap().solve();
        assert_eq!(solution.status, Status::Optimal);
        let residuals = solution.residuals;
        assert!(residuals.primal.max(residuals.dual).max(residuals.gap) <= 1e-10);
    }

    #[test]
    fn a_warm_start_on_the_gpu_takes_no_iterations_at_an_optimum() {
        let (problem, _) = planted(3, 20, 30);
        let mut solver = Solver::new(&problem, on_gpu(1e-6)).unwrap();
        let first = solver.solve();
        let again = solver.solve();
        assert_eq!(first.status, Status::Optimal);
        assert_eq!(again.iterations, 0);
        assert_eq!(again.x, first.x);
    }
}

#[cfg(feature = "direct")]
#[test]
fn a_short_gap_refinement_keeps_the_verified_point_at_the_limit() {
    let (problem, _) = planted(5, 4, 6);
    let solve = |iteration_limit| {
        let settings = Settings {
            iteration_limit,
            check_every: 4,
            ..settings(Precision::F64, 0.01)
        };
        Solver::new(&problem, settings).unwrap().solve()
    };
    // At step 24 the reported gap passes, but the gap relative to
    // the larger objective is still over 1%. Allow one extra step.
    let first = solve(24);
    let limited = solve(25);
    assert_eq!(first.status, Status::Optimal);
    assert_eq!(limited.status, Status::Optimal);
    assert_eq!(limited.iterations, 25);
    assert_eq!(limited.x, first.x);
    assert_eq!(limited.y, first.y);
    assert_eq!(limited.objective, first.objective);
    assert_eq!(limited.residuals, first.residuals);
}

/// One step of a receding-horizon walk like the LIPMWALK models. Jerks over a
/// 16-step horizon keep a linear inverted pendulum's zero-moment point within
/// 3 cm of the stance foot, which moves 20 cm every eight steps.
#[cfg(feature = "direct")]
fn walking_step(step: usize) -> Problem {
    const HORIZON: usize = 16;
    const DT: f64 = 0.1;
    const HEIGHT_OVER_GRAVITY: f64 = 0.085;
    let advance = |s: [f64; 3], jerk: f64| {
        [
            s[0] + DT * s[1] + DT * DT / 2. * s[2] + DT.powi(3) / 6. * jerk,
            s[1] + DT * s[2] + DT * DT / 2. * jerk,
            s[2] + DT * jerk,
        ]
    };

    let zmp = |s: [f64; 3]| s[0] - HEIGHT_OVER_GRAVITY * s[2];
    let foot = |time: usize| 0.2 * (time / 8) as f64;
    // The zero-moment point without input and after one unit of jerk.
    let (mut free, mut impulse) = (vec![], vec![]);
    let (mut state, mut pulse) = ([0.025 * step as f64, 0.25, 0.], advance([0.; 3], 1.));

    for _ in 0..HORIZON {
        state = advance(state, 0.);
        free.push(zmp(state));
        impulse.push(zmp(pulse));
        pulse = advance(pulse, 0.);
    }

    let (mut hessian, mut entries, mut cost) = (vec![], vec![], vec![0.; HORIZON]);
    let (mut lower, mut upper) = (vec![], vec![]);

    for i in 0..HORIZON {
        let time = step + i + 1;
        // The weight moves to the next foot on every eighth step.
        let margin = if time % 8 == 7 { 100. } else { 0.03 };
        lower.push(foot(time) - margin - free[i]);
        upper.push(foot(time) + margin - free[i]);

        for j in 0..HORIZON {
            let overlap: f64 = (i.max(j)..HORIZON)
                .map(|k| impulse[k - i] * impulse[k - j])
                .sum();
            hessian.push((i, j, overlap + if i == j { 1e-3 } else { 0. }));

            if j <= i {
                entries.push((i, j, impulse[i - j]));
            }

            if j >= i {
                cost[i] += impulse[j - i] * (free[j] - foot(step + j + 1));
            }
        }
    }

    Problem::minimize(
        cost,
        Csr::from_triplets(HORIZON, HORIZON, entries).unwrap(),
        Bounds::new(lower, upper).unwrap(),
        Bounds::free(HORIZON),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(HORIZON, HORIZON, hessian).unwrap())
    .unwrap()
}

#[cfg(feature = "direct")]
#[test]
fn a_direct_session_follows_a_receding_horizon_no_slower_than_fresh_solves() {
    let settings = Settings {
        iteration_limit: 100_000,
        ..Settings::default()
    };
    let mut session = Solver::new_direct(&walking_step(0), settings.clone()).unwrap();
    assert_eq!(session.solve().status, Status::Optimal);
    let (mut warm, mut cold) = (0, 0);

    for step in 1..=8 {
        let problem = walking_step(step);
        session.set_objective(problem.objective().to_vec()).unwrap();
        session
            .set_row_bounds(problem.row_bounds().clone())
            .unwrap();
        let updated = session.solve();
        let fresh = Solver::new_direct(&problem, settings.clone())
            .unwrap()
            .solve();
        assert_eq!(updated.status, Status::Optimal, "step {step}");
        assert_eq!(fresh.status, Status::Optimal, "step {step}");
        let difference = (updated.objective - fresh.objective).abs();
        assert!(
            difference <= 1e-3 * (1. + fresh.objective.abs()),
            "step {step}"
        );
        warm += updated.iterations;
        cold += fresh.iterations;
    }
    // With a fixed penalty, the unshifted previous plan was a worse start.
    assert!(warm <= cold, "warm {warm} iterations, cold {cold}");
}

/// GOULDQP2 from the Maros–Mészáros set: `points` values, each in its own
/// interval of a geometric grid, the widths `w` between neighbors, and the
/// objective `½ Σ (wᵢ₊₁ − wᵢ)²`. Its optimum is near 1.8e-4.
#[cfg(feature = "direct")]
fn gould_qp2(points: usize) -> Problem {
    let grid = |i: usize| 1. + 1.01_f64.powi(i as i32);
    let widths = points - 1;
    let cols = points + widths;
    let mut lower: Vec<_> = (0..points).map(grid).collect();
    let mut upper: Vec<_> = (1..=points).map(grid).collect();
    let (mut entries, mut hessian) = (vec![], vec![]);

    for i in 0..widths {
        let width = grid(i + 1) - grid(i);
        let end = i == 0 || i + 1 == widths;

        lower.push(0.804 * width);
        upper.push(1.206 * width);
        entries.extend([(i, i, 1.), (i, i + 1, -1.), (i, points + i, 1.)]);
        hessian.push((points + i, points + i, if end { 1. } else { 2. }));

        if i + 1 < widths {
            hessian.extend([
                (points + i, points + i + 1, -1.),
                (points + i + 1, points + i, -1.),
            ]);
        }
    }

    Problem::minimize(
        vec![0.; cols],
        Csr::from_triplets(widths, cols, entries).unwrap(),
        Bounds::equal_to(vec![0.; widths]).unwrap(),
        Bounds::new(lower, upper).unwrap(),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(cols, cols, hessian).unwrap())
    .unwrap()
}

/// A QP shaped like PRIMALC1 and PRIMALC5 from the Maros–Mészáros set:
/// maximize a margin `t` less `½‖w‖²` subject to dense rows
/// `t + aᵢᵀw <= bᵢ` with coefficients up to 800 and bounds up to 3.2e6.
/// The margin and six in seven weights are nonnegative, the rest free.
#[cfg(feature = "direct")]
fn margin_qp(seed: u64) -> Problem {
    let (rows, cols, scale) = (9, 61, 800.0);
    let mut random = Random(seed);
    let (mut entries, mut upper) = (vec![], vec![]);

    for row in 0..rows {
        entries.push((row, 0, 1.0));

        for col in 1..cols {
            entries.push((row, col, (random.range(-0.3, 1.0) * scale).round()));
        }
        upper.push(random.unit().powi(4) * scale * scale * 5.0);
    }

    let lower = (0..cols)
        .map(|col| {
            if col > 0 && col % 7 == 0 {
                f64::NEG_INFINITY
            } else {
                0.0
            }
        })
        .collect();

    let mut objective = vec![0.0; cols];
    objective[0] = -1.0;

    Problem::minimize(
        objective,
        Csr::from_triplets(rows, cols, entries).unwrap(),
        Bounds::at_most(upper).unwrap(),
        Bounds::new(lower, vec![f64::INFINITY; cols]).unwrap(),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(cols, cols, (1..cols).map(|col| (col, col, 1.0))).unwrap())
    .unwrap()
}

#[cfg(feature = "direct")]
#[test]
fn a_direct_qp_solve_stops_near_its_optimum() {
    // With the signed gap the solve stopped 4.6e-3 from the optimum at the
    // default tolerance: the margin's reduced cost, which points at its
    // infinite upper bound, times the margin cancelled the gap terms of the
    // weights' bounds. The optimum is Clarabel's at a 1e-10 gap.
    let optimum = -316_200.425_028;
    let solution = Solver::new_direct(&margin_qp(1), Settings::default())
        .unwrap()
        .solve();
    assert_eq!(solution.status, Status::Optimal);
    let error = (solution.objective - optimum).abs() / optimum.abs();
    assert!(error <= 1e-3, "relative objective error {error:e}");
}

#[cfg(feature = "direct")]
#[test]
fn a_direct_solve_with_only_its_gap_open_keeps_a_useful_penalty() {
    // After 64 iterations the primal and dual residuals pass and only the gap
    // is open. Next to its tiny terms the dual residual looked large, so the
    // OSQP rule cut the penalty 33,000-fold and broke the primal side. A
    // fixed setup penalty takes 320 iterations here. Allow half as many again.
    let settings = Settings {
        iteration_limit: 480,
        ..Settings::default()
    };
    let solution = Solver::new_direct(&gould_qp2(350), settings)
        .unwrap()
        .solve();
    let (iterations, residuals) = (solution.iterations, solution.residuals);
    assert_eq!(
        solution.status,
        Status::Optimal,
        "{residuals:?} after {iterations} iterations"
    );
    assert!((solution.objective - 1.8427e-4).abs() <= 1e-4);
}

#[test]
fn simplex_recovers_planted_optima_and_matching_row_prices() {
    for seed in 1..=32 {
        let (problem, optimum) = planted(seed, 20, 30);
        let mut solver = Solver::new_simplex(
            &problem,
            Settings {
                iteration_limit: 2000,
                ..settings(Precision::F64, 1e-9)
            },
        )
        .unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal, "seed {seed}");
        assert!((result.objective - optimum).abs() < 1e-8, "seed {seed}");
        assert!(
            (result.dual_objective - optimum).abs() < 1e-8,
            "seed {seed}"
        );
        assert_eq!(solver.solve().iterations, 0);
    }
}

#[test]
fn cancellation_cannot_hide_a_profitable_move() {
    let p = Problem::minimize(
        vec![1e16, -1., -1e16],
        Csr::from_triplets(1, 3, [(0, 1, 1.)]).unwrap(),
        Bounds::at_most(vec![1.]).unwrap(),
        Bounds::new(vec![1., 0., 1.], vec![1.; 3]).unwrap(),
    )
    .unwrap();

    assert_eq!(p.objective_value(&[1.; 3]), -1.);
    let solve = |iteration_limit| {
        Solver::new(
            &p,
            Settings {
                iteration_limit,
                ..Settings::default()
            },
        )
        .unwrap()
        .solve()
    };
    let start = solve(0);
    assert_eq!(start.status, Status::IterationLimit);
    assert_eq!(start.dual_objective, -1.);
    let result = solve(10000);
    assert_eq!(result.status, Status::Optimal, "{result:?}");
    assert_eq!(result.x, vec![1.; 3]);
    assert_eq!(result.objective, -1.);
}

#[cfg(feature = "direct")]
#[test]
fn compact_walking_updates_meet_tight_tolerance_within_a_control_step() {
    let options = Settings {
        tolerance: 1e-10,
        iteration_limit: 64,
        ..Settings::default()
    };
    let mut solver = Solver::new_auto(&walking_step(0), options).unwrap();

    for step in 0..=8 {
        let p = walking_step(step);
        solver.set_objective(p.objective().to_vec()).unwrap();
        solver.set_row_bounds(p.row_bounds().clone()).unwrap();
        let r = solver.solve();
        assert_eq!(r.status, Status::Optimal, "step {step}: {r:?}");
        assert!(
            r.residuals
                .primal
                .max(r.residuals.dual)
                .max(r.residuals.gap)
                <= 1e-10
        );
        assert_eq!(solver.solve().iterations, 0);
    }
}

#[cfg(feature = "hooks")]
#[test]
fn hooks_observe_each_projected_step_without_changing_restarts() {
    let (p, _) = planted(2, 20, 30);

    for precision in [Precision::F32, Precision::F64] {
        let options = Settings {
            iteration_limit: 37,
            check_every: 8,
            threads: if cfg!(feature = "threads") { 3 } else { 1 },
            ..settings(precision, 1e-9)
        };

        let solve = |limit| {
            Solver::new(
                &p,
                Settings {
                    iteration_limit: limit,
                    ..options.clone()
                },
            )
            .unwrap()
            .solve()
        };
        let plain = solve(37);
        let mut trace = vec![];
        let caller = std::thread::current().id();
        let observed = Solver::new(&p, options.clone())
            .unwrap()
            .solve_with_hook(|step, x| {
                assert_eq!(std::thread::current().id(), caller);
                assert_eq!(step, trace.len() as u64 + 1);
                trace.push(x.to_vec());
                true
            })
            .unwrap();
        assert_eq!(observed.iterations, 37);
        assert_eq!(trace.len(), 37);
        assert_eq!(
            (observed.status, observed.restarts, observed.x, observed.y),
            (plain.status, plain.restarts, plain.x, plain.y)
        );

        for (i, x) in trace.iter().enumerate() {
            let limit = i as u64 + 1;
            let limited = solve(limit);

            if precision == Precision::F64 {
                assert_eq!(*x, limited.x);
                continue;
            }

            // The final projected step is observable even when the
            // single-precision solve returns an earlier checkpoint.
            let mut prefix = Solver::new(
                &p,
                Settings {
                    iteration_limit: limit,
                    ..options.clone()
                },
            )
            .unwrap();

            let mut seen = 0;
            let reported = prefix
                .solve_with_hook(|step, value| {
                    assert_eq!(step, seen as u64 + 1);
                    assert_eq!(trace[seen], value);
                    seen += 1;
                    true
                })
                .unwrap();

            assert_eq!(seen, i + 1);
            assert_eq!(reported.x, limited.x);
            assert_eq!(reported.y, limited.y);
            assert!(trace[..=i].contains(&limited.x) || limited.x.iter().all(|&v| v == 0.));
        }

        let mut session = Solver::new(&p, options).unwrap();
        let stopped = session.solve_with_hook(|step, _| step != 3).unwrap();
        assert_eq!(
            (stopped.status, stopped.iterations),
            (Status::Interrupted, 3)
        );
        assert_ne!(session.solve().status, Status::Interrupted);
    }
}

#[cfg(feature = "hooks")]
#[test]
fn warm_optimum_emits_no_steps_and_simplex_rejects_hooks() {
    let p = Problem::minimize(
        vec![1.],
        Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
        Bounds::at_least(vec![0.]).unwrap(),
        Bounds::nonnegative(1),
    )
    .unwrap();
    let mut solver = Solver::new(&p, Settings::default()).unwrap();
    assert_eq!(
        solver
            .solve_with_hook(|_, _| panic!("no step"))
            .unwrap()
            .iterations,
        0
    );
    let mut simplex = Solver::new_simplex(&p, Settings::default()).unwrap();
    assert_eq!(
        simplex.solve_with_hook(|_, _| true).unwrap_err(),
        SettingsError::UnsupportedHook
    );
}

#[test]
fn scaled_permuted_lower_rows_recover_both_prices_and_coordinates() {
    let n = 512;
    let scale = |i: usize| 2f64.powi((i % 31) as i32 - 15);
    let entries = (0..n).flat_map(|i| {
        let j = (i * 17) % n;
        let s = scale(i);
        [(i, j, 2. * s), (i, j ^ 1, -s)]
    });

    let p = Problem::maximize(
        vec![-1.; n],
        Csr::from_triplets(n, n, entries).unwrap(),
        Bounds::at_least((0..n).map(scale).collect()).unwrap(),
        Bounds::free(n),
    )
    .unwrap();

    let mut solver = Solver::new_lp(
        &p,
        Settings {
            tolerance: 1e-10,
            ..Default::default()
        },
    )
    .unwrap();
    let r = solver.solve();
    assert_eq!(r.status, Status::Optimal);
    assert!(r.x.iter().all(|x| (x - 1.).abs() < 1e-10));
    assert!(
        r.y.iter()
            .enumerate()
            .all(|(i, y)| (y * scale(i) + 1.).abs() < 1e-10)
    );
    assert_eq!(solver.solve().iterations, 0);

    // Flip the cost. The previous all-active candidate now has the wrong
    // price signs and the LP is unbounded.
    solver.set_objective(vec![1.; n]).unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Unbounded);
}

#[test]
fn inverse_of_a_long_difference_operator_recovers_the_interior() {
    let n = 2048;
    let h = (0..n).flat_map(|i| {
        let mut row = vec![(i, i, 2.)];

        if i > 0 {
            row.push((i, i - 1, -1.));
        }
        if i + 1 < n {
            row.push((i, i + 1, -1.));
        }
        row
    });

    let mut c = vec![0.; n];
    c[0] = -1.;
    c[n - 1] = -1.;
    let p = Problem::minimize(
        c,
        Csr::from_triplets(0, n, []).unwrap(),
        Bounds::free(0),
        Bounds::free(n),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(n, n, h).unwrap())
    .unwrap();

    let mut solver = Solver::new_qp(
        &p,
        Settings {
            tolerance: 1e-10,
            iteration_limit: 256,
            ..Default::default()
        },
    )
    .unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal);
    assert!(result.x.iter().all(|x| (x - 1.).abs() < 1e-10));
    assert_eq!(solver.solve().iterations, 0);
    solver
        .set_var_bounds(Bounds::new(vec![0.; n], vec![0.; n]).unwrap())
        .unwrap();
    let fixed = solver.solve();
    assert_eq!(fixed.status, Status::Optimal);
    assert!(fixed.x.iter().all(|x| x.abs() < 1e-10));
}

fn quadratic_options() -> Settings {
    Settings {
        iteration_limit: 2048,
        tolerance: 1e-8,
        ..Settings::default()
    }
}

fn quadratic_solvers(p: &Problem) -> Vec<Solver> {
    vec![
        Solver::new(p, quadratic_options()).unwrap(),
        Solver::new_qp(p, quadratic_options()).unwrap(),
        #[cfg(feature = "direct")]
        Solver::new_direct(p, quadratic_options()).unwrap(),
    ]
}

#[test]
fn quadratic_conflicts_have_replayable_separators() {
    let q = Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap();
    let conflict = Problem::minimize(
        vec![1., 2.],
        Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
        Bounds::at_least(vec![4.]).unwrap(),
        Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
    )
    .unwrap()
    .with_quadratic(q.clone())
    .unwrap();

    // Bound propagation cannot tighten either free variable in these parallel rows.
    let parallel = Problem::minimize(
        vec![0.; 2],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 1.)]).unwrap(),
        Bounds::equal_to(vec![1., 2.]).unwrap(),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(q)
    .unwrap();

    for mut p in [conflict, parallel] {
        for mut solver in quadratic_solvers(&p) {
            let result = solver.solve();
            assert_eq!(result.status, Status::Infeasible, "{result:?}");
            let proof = result.certificate.unwrap();
            assert!(proof.verify(&p));
            let original = p.row_bounds().clone();
            p.set_row_bounds(Bounds::equal_to(vec![1.; p.num_rows()]).unwrap())
                .unwrap();
            assert!(!proof.verify(&p));
            p.set_row_bounds(original).unwrap();
        }
    }
}

fn coupled_pair(diagonal: f64, cost: Vec<f64>) -> Problem {
    Problem::minimize(
        cost,
        Csr::from_triplets(0, 2, []).unwrap(),
        Bounds::free(0),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(
        Csr::from_triplets(
            2,
            2,
            [(0, 0, 1.), (1, 1, diagonal), (0, 1, -1.), (1, 0, -1.)],
        )
        .unwrap(),
    )
    .unwrap()
}

#[test]
fn quadratic_null_rays_require_exact_cancellation() {
    // The drift [1,1] is flat for the quadratic (x-y)^2/2.
    for cost in [vec![-1., -1.], vec![-1., 0.]] {
        let p = coupled_pair(1., cost.clone());
        let curved = coupled_pair(1_f64.next_up(), cost);

        for mut solver in quadratic_solvers(&p) {
            let result = solver.solve();
            assert_eq!(result.status, Status::Unbounded, "{result:?}");
            let proof = result.certificate.unwrap();
            assert!(proof.verify(&p));
            assert!(!proof.verify(&curved));
        }

        let linear_only = jkopt::Certificate::RationalUnbounded {
            numerators: vec![0; 2],
            denominator: 1,
            direction: vec![1, 0],
        };
        assert!(!linear_only.verify(&p));
        let almost = jkopt::Certificate::Unbounded {
            feasible: vec![0.; 2],
            direction: vec![1., 1_f64.next_up()],
        };
        assert!(!almost.verify(&p));
    }
}

#[test]
fn quadratic_coupled_small_system_recovers_weak_direction() {
    let p = coupled_pair(1.0001, vec![-1., -1.]);
    let result = Solver::new_qp(&p, quadratic_options()).unwrap().solve();
    assert_eq!(result.status, Status::Optimal, "{result:?}");
    let y = 2. / (1.0001 - 1.);
    assert!(
        (result.x[0] - (y + 1.)).abs() < 1e-8 && (result.x[1] - y).abs() < 1e-8,
        "{result:?}"
    );
}

#[test]
fn quadratic_offset_or_units_do_not_hide_the_active_budget() {
    // The last pair has a nonzero objective loss that, when normalized
    // by the common offset, rounds all the way to zero.
    for (offset, scale) in [(1e15, 1.), (0., 1e-10), (1e300, 1e-40)] {
        let p = Problem::minimize(
            vec![-scale, -4. * scale],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![3.]).unwrap(),
            Bounds::new(vec![0.; 2], vec![3.; 2]).unwrap(),
        )
        .unwrap()
        .with_offset(offset)
        .unwrap()
        .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, scale), (1, 1, scale)]).unwrap())
        .unwrap();
        let mut solver = Solver::new_qp(&p, quadratic_options()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!(
            result.x[0].abs() < 1e-9 && (result.x[1] - 3.).abs() < 1e-9,
            "{result:?}"
        );
        assert_eq!(solver.solve().iterations, 0);
        solver.warm_start(&[1., 2.], &[0.]).unwrap();
        let repriced = solver.solve();
        assert_eq!(repriced.status, Status::Optimal);
        assert_eq!(repriced.x, result.x);
        solver.set_objective(vec![-4. * scale, -scale]).unwrap();
        let result = solver.solve();
        assert!(
            (result.x[0] - 3.).abs() < 1e-9 && result.x[1].abs() < 1e-9,
            "{result:?}"
        );
    }
}

#[test]
fn quadratic_budget_prices_survive_extreme_row_scaling() {
    for scale in [1e-180, 1e180] {
        let p = Problem::minimize(
            vec![-1., -2.],
            Csr::from_triplets(1, 2, [(0, 0, scale), (0, 1, scale)]).unwrap(),
            Bounds::equal_to(vec![scale]).unwrap(),
            Bounds::free(2),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap())
        .unwrap();
        let r = Solver::new_qp(&p, quadratic_options()).unwrap().solve();
        assert_eq!(r.status, Status::Optimal, "{r:?}");
        assert!(
            r.x[0].abs() < 1e-9 && (r.x[1] - 1.).abs() < 1e-9 && (scale * r.y[0] + 1.).abs() < 1e-9,
            "{r:?}"
        );
    }
}

#[test]
fn tiny_lp_row_edits_reprice_a_previously_inactive_bound() {
    for scale in [1e-12, 1e-180, 1e180] {
        let p = Problem::minimize(
            vec![-1.],
            Csr::from_triplets(1, 1, [(0, 0, scale)]).unwrap(),
            Bounds::at_most(vec![7. * scale]).unwrap(),
            Bounds::new(vec![0.], vec![5.]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_lp(&p, Settings::default()).unwrap();
        assert_eq!(solver.solve().x, [5.]);
        solver
            .set_row_bounds(Bounds::at_most(vec![2. * scale]).unwrap())
            .unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.x, [2.]);
        assert!((scale * result.y[0] + 1.).abs() < 1e-12);
        assert_eq!(solver.solve().iterations, 0);
    }
}

#[cfg(all(feature = "hooks", not(feature = "direct")))]
#[test]
fn deferred_quadratic_pricing_validates_settings_and_keeps_pdhg_hooks() {
    let p = Problem::minimize(
        vec![-1., -2.],
        Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
        Bounds::equal_to(vec![1.]).unwrap(),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap())
    .unwrap();
    let invalid = Settings {
        check_every: 0,
        ..quadratic_options()
    };
    assert!(matches!(
        Solver::new_qp(&p, invalid),
        Err(SettingsError::NotPositive {
            setting: "check_every"
        })
    ));
    let mut solver = Solver::new_qp(&p, quadratic_options()).unwrap();
    let result = solver.solve_with_hook(|step, _| step != 3).unwrap();
    assert_eq!((result.status, result.iterations), (Status::Interrupted, 3));
    assert_eq!(solver.solve().status, Status::Optimal);
}
