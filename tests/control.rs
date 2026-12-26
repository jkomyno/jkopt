//! Cancel solves and read their progress through a shared handle.

use std::time::Duration;

use jkopt::{
    Bounds, Control, Csr, LayerError, MilpStatus, Problem, QuadraticLayer, Settings, SettingsError,
    Solver, Status, solve_milp,
};

/// minimize −x − 2y  subject to  x + y ≤ 4,  x + 3y ≤ 6,  x, y ≥ 0
fn lp() -> Problem {
    let entries = [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 3.)];
    Problem::minimize(
        vec![-1., -2.],
        Csr::from_triplets(2, 2, entries).unwrap(),
        Bounds::at_most(vec![4., 6.]).unwrap(),
        Bounds::nonnegative(2),
    )
    .unwrap()
}

/// Split several weighted markets evenly. Deviations cost one per unit, and
/// the relaxation bound stays at zero, so a tree search runs for a long time.
fn market_split(rows: usize, cols: usize) -> (Problem, Vec<usize>) {
    let mut seed = 7_u64;
    let mut entries = vec![];
    let mut halves = vec![];

    for i in 0..rows {
        let mut total = 0;

        for j in 0..cols {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let weight = (seed >> 33) % 100;
            total += weight;
            entries.push((i, j, weight as f64));
        }
        entries.push((i, cols + 2 * i, 1.));
        entries.push((i, cols + 2 * i + 1, -1.));
        halves.push((total / 2) as f64);
    }
    let vars = cols + 2 * rows;
    let cost = (0..vars).map(|j| if j < cols { 0. } else { 1. }).collect();
    let upper = (0..vars)
        .map(|j| if j < cols { 1. } else { f64::INFINITY })
        .collect();

    let problem = Problem::minimize(
        cost,
        Csr::from_triplets(rows, vars, entries).unwrap(),
        Bounds::equal_to(halves).unwrap(),
        Bounds::new(vec![0.; vars], upper).unwrap(),
    )
    .unwrap();

    (problem, (0..cols).collect())
}

fn controlled(control: &Control) -> Settings {
    Settings {
        control: Some(control.clone()),
        ..Settings::default()
    }
}

#[test]
fn every_continuous_method_stops_and_resumes() {
    type Build = fn(&Problem, Settings) -> Result<Solver, SettingsError>;
    let problem = lp();
    let methods: &[Build] = &[
        Solver::new,
        Solver::new_simplex,
        Solver::new_auto,
        #[cfg(feature = "direct")]
        Solver::new_direct,
    ];

    for build in methods {
        let expected = build(&problem, Settings::default()).unwrap().solve();
        let control = Control::new();
        let mut solver = build(&problem, controlled(&control)).unwrap();
        control.cancel();
        assert!(control.is_cancelled());
        let stopped = solver.solve();
        assert_eq!(stopped.status, Status::Interrupted);
        assert_eq!(stopped.iterations, 0);

        control.reset();

        let solution = solver.solve();
        assert_eq!(solution.status, Status::Optimal);
        assert_eq!(solution.iterations, expected.iterations);
        assert_eq!(solution.x, expected.x);
        assert_eq!(control.progress().iterations, solution.iterations);
    }
}

#[test]
fn another_thread_stops_a_search_and_sees_its_progress() {
    let (problem, integers) = market_split(5, 40);
    let control = Control::new();
    let settings = Settings {
        // Only reached if cancellation fails.
        time_limit: Some(Duration::from_secs(120)),
        ..controlled(&control)
    };

    let search =
        std::thread::spawn(move || solve_milp(&problem, &integers, settings, u64::MAX).unwrap());

    while control.progress().nodes < 50 && !search.is_finished() {
        std::thread::sleep(Duration::from_millis(1));
    }
    let seen = control.progress();
    control.cancel();

    let result = search.join().unwrap();
    assert_eq!(result.status, MilpStatus::Interrupted);
    assert!(result.solve_time < Duration::from_secs(60));
    assert!(result.nodes >= seen.nodes);

    let last = control.progress();
    assert_eq!(last.nodes, result.nodes);
    assert_eq!(last.iterations, result.iterations);
    assert_eq!(last.best_bound, result.best_bound);
    assert_eq!(last.incumbent, result.incumbent.map(|p| p.objective));

    // The incumbent only improves after the snapshot.
    if let (Some(before), Some(after)) = (seen.incumbent, last.incumbent) {
        assert!(after <= before);
    }
}

#[test]
fn gap_times_include_presolve_and_reset_between_solves() {
    let problem = Problem::minimize(
        vec![1.],
        Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
        Bounds::at_least(vec![0.25]).unwrap(),
        Bounds::new(vec![0.], vec![1.]).unwrap(),
    )
    .unwrap();

    let control = Control::new();
    let answer = solve_milp(&problem, &[0], controlled(&control), 10).unwrap();
    assert_eq!(answer.status, MilpStatus::Optimal);

    let times = control.progress().gap_times;

    for time in times {
        let time = time.expect("a proof reaches every gap target");
        assert!(time >= answer.first_incumbent_time.unwrap());
        assert!(time <= answer.solve_time);
    }

    control.cancel();
    let stopped = solve_milp(&problem, &[0], controlled(&control), 10).unwrap();
    assert_eq!(stopped.status, MilpStatus::Interrupted);
    assert_eq!(control.progress().gap_times, [None; 4]);
}

#[test]
fn watching_a_search_does_not_change_it() {
    let (problem, integers) = market_split(2, 12);
    let plain = solve_milp(&problem, &integers, Settings::default(), 500).unwrap();
    let control = Control::new();
    let watched = solve_milp(&problem, &integers, controlled(&control), 500).unwrap();
    assert_eq!(watched.status, plain.status);
    assert_eq!(watched.nodes, plain.nodes);
    assert_eq!(watched.iterations, plain.iterations);
    assert_eq!(watched.best_bound, plain.best_bound);
    let work = control.progress();
    assert!(work.tree_lps > 0 && work.tree_lps <= watched.nodes);
    assert!(work.tree_lp_time + work.mir_time <= watched.solve_time);
    assert!(work.root_bound.is_some());
    assert!(work.strengthened_bound >= work.root_bound);
    assert!(work.mir_rounds <= work.tree_lps);

    control.cancel();
    let stopped = solve_milp(&problem, &integers, controlled(&control), 500).unwrap();
    assert_eq!(stopped.status, MilpStatus::Interrupted);
    assert_eq!(control.progress().nodes, 0);
    assert_eq!(control.progress().tree_lps, 0);
    assert_eq!(control.progress().root_bound, None);
}

#[test]
fn a_cancelled_layer_returns_no_solution() {
    let control = Control::new();
    let a = Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap();
    let mut layer = QuadraticLayer::new(a, vec![1.; 2], vec![0.], controlled(&control)).unwrap();
    control.cancel();
    assert_eq!(
        layer.forward(&[-2., 0.], &[1.]).unwrap_err(),
        LayerError::Interrupted
    );
    control.reset();
    assert!(layer.forward(&[-2., 0.], &[1.]).is_ok());
}
