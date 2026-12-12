//! Polishing an ill-conditioned LP within a fixed iteration budget.

#![cfg(feature = "direct")]

use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};

#[test]
fn nearly_parallel_rows_recover_both_primal_and_dual_values() {
    let a =
        Csr::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 1.05)]).unwrap();

    let problem = Problem::maximize(
        vec![1.0, 0.90],
        a,
        Bounds::new(vec![3.0, 3.10], vec![3.0, 3.10]).unwrap(),
        Bounds::free(2),
    )
    .unwrap();

    let settings = Settings {
        iteration_limit: 1024,
        tolerance: 1e-5,
        ..Settings::default()
    };
    let solution = Solver::new(&problem, settings).unwrap().solve();
    assert_eq!(solution.status, Status::Optimal, "{solution:?}");
    assert!((solution.x[0] - 1.0).abs() < 1e-3, "{solution:?}");
    assert!((solution.x[1] - 2.0).abs() < 1e-3);
    assert!((solution.y[0] - 3.0).abs() < 1e-3);
    assert!((solution.y[1] + 2.0).abs() < 1e-3);
}

#[test]
fn zero_rhs_rows_with_a_large_fixed_variable_keep_their_original_units() {
    // Maximize x with x + y = z, x <= 2y and z fixed.
    let a = Csr::from_triplets(
        2,
        3,
        [(0, 0, 1.), (0, 1, 1.), (0, 2, -1.), (1, 0, 1.), (1, 1, -2.)],
    )
    .unwrap();

    let problem = Problem::maximize(
        vec![1., 0., 0.],
        a,
        Bounds::new(vec![0., f64::NEG_INFINITY], vec![0., 0.]).unwrap(),
        Bounds::new(vec![0., 0., 3e6], vec![f64::INFINITY, f64::INFINITY, 3e6]).unwrap(),
    )
    .unwrap();

    let mut solver = Solver::new(
        &problem,
        Settings {
            iteration_limit: 2048,
            ..Settings::default()
        },
    )
    .unwrap();
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal, "{result:?}");
    assert!((result.objective - 2e6).abs() < 2.0);
    assert!((result.x[0] + result.x[1] - result.x[2]).abs() <= 1e-4);
}
