//! Reoptimization across related MILPs in original column order.

use super::one;
use jkopt::{
    Bounds, Csr, Indicator, MilpError, MilpStatus, MilpWarmState, Problem, Settings, solve_milp,
};

#[test]
fn older_incumbents_survive_rhs_changes_and_are_repriced_without_a_bound() {
    let mut state = MilpWarmState::new();

    for (rhs, optimum) in [(5., 2.), (7., 3.)] {
        let r = state
            .solve(&one(rhs), &[0], Settings::default(), 100)
            .unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().objective, optimum);
    }
    assert_eq!(state.pool_len(), 2);

    let mut p = one(5.).with_offset(-3.).unwrap();
    p.set_objective(vec![2.]).unwrap();
    let r = state.solve(&p, &[0, 0], Settings::default(), 0).unwrap();
    assert_eq!(state.seed_objective(), Some(1.));
    assert_eq!(r.incumbent.unwrap().x, [2.]);
    assert_eq!((r.status, r.nodes), (MilpStatus::NodeLimit, 0));
    assert_eq!((r.best_bound, r.gap), (None, None));

    p.set_var_bounds(Bounds::new(vec![0.], vec![2. - 1e-10]).unwrap())
        .unwrap();
    let r = state.solve(&p, &[0], Settings::default(), 0).unwrap();
    assert!(r.incumbent.is_none());
    assert_eq!(state.seed_objective(), None);
}

#[test]
fn choose_the_best_repriced_point_among_eight_distinct_incumbents() {
    let mut p = Problem::maximize(
        vec![0.; 10],
        Csr::from_triplets(1, 10, (0..10).map(|j| (0, j, 1.))).unwrap(),
        Bounds::equal_to(vec![1.]).unwrap(),
        Bounds::new(vec![0.; 10], vec![1.; 10]).unwrap(),
    )
    .unwrap();

    let mut state = MilpWarmState::new();
    let ids = (0..10).collect::<Vec<_>>();

    for j in 0..10 {
        let mut cost = vec![0.; 10];
        cost[j] = 1.;
        p.set_objective(cost).unwrap();
        let r = state.solve(&p, &ids, Settings::default(), 100).unwrap();
        assert_eq!(r.incumbent.unwrap().x[j], 1.);
        assert_eq!(state.pool_len(), (j + 1).min(8));
    }

    p.set_objective((0..10).map(|j| 10. - f64::from(j)).collect())
        .unwrap();
    let point = state
        .solve(&p, &ids, Settings::default(), 0)
        .unwrap()
        .incumbent
        .unwrap();
    assert_eq!(point.x[2], 1.);
    assert_eq!(state.seed_objective(), Some(8.));
    assert_eq!(state.pool_len(), 8);
}

#[test]
fn changed_column_domains_matrix_or_sense_start_fresh() {
    let mut state = MilpWarmState::default();
    let p = one(4.);
    let lp = state.solve(&p, &[], Settings::default(), 100).unwrap();
    assert_eq!(lp.incumbent.unwrap().x, [2.]);
    assert_eq!(state.pool_len(), 1);
    let integer = state.solve(&p, &[0], Settings::default(), 0).unwrap();
    assert!(integer.incumbent.is_none());
    assert_eq!(state.similarity(), None);
    assert_eq!(state.pool_len(), 0);

    // Both models still admit x = 2.
    let changed = Problem::maximize(
        vec![1.],
        Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
        p.row_bounds().clone(),
        p.var_bounds().clone(),
    )
    .unwrap();

    let opposite = Problem::minimize(
        vec![1.],
        p.constraints().clone(),
        p.row_bounds().clone(),
        p.var_bounds().clone(),
    )
    .unwrap();

    for other in [changed, opposite] {
        state.solve(&p, &[0], Settings::default(), 100).unwrap();
        let r = state.solve(&other, &[0], Settings::default(), 0).unwrap();
        assert!(r.incumbent.is_none());
        assert_eq!(state.similarity(), None);
        assert_eq!(state.pool_len(), 0);
    }
}

#[test]
fn indicator_errors_preserve_the_pool_and_changed_switches_invalidate_it() {
    let p = Problem::maximize(
        vec![1., 0.],
        Csr::from_triplets(1, 2, [(0, 0, 1.)]).unwrap(),
        Bounds::free(1),
        Bounds::new(vec![0.; 2], vec![1e16, 1.]).unwrap(),
    )
    .unwrap();

    let cap = Indicator {
        row: 0,
        column: 1,
        value: true,
        lower: f64::NEG_INFINITY,
        upper: 1.,
    };

    let mut state = MilpWarmState::new();
    let solve = |state: &mut MilpWarmState, gate, limit| {
        state.solve_with_indicators(&p, &[1], &[gate], Settings::default(), limit)
    };

    // Rounding the big-M coefficient requires an internal complement column.
    let first = solve(&mut state, cap, 100).unwrap().incumbent.unwrap();
    assert_eq!(first.x, [1e16, 0.]);
    assert_eq!(
        solve(&mut state, Indicator { row: 1, ..cap }, 0).unwrap_err(),
        MilpError::InvalidIndicator(0)
    );

    let relaxed = Indicator { upper: 1e16, ..cap };
    let flipped = Indicator {
        value: false,
        ..relaxed
    };

    for (current, limit, changed) in [(cap, 0, relaxed), (relaxed, 100, flipped)] {
        let point = solve(&mut state, current, limit)
            .unwrap()
            .incumbent
            .unwrap();
        assert_eq!(point.x[0], first.x[0]);
        let fresh = solve(&mut state, changed, 0).unwrap();
        assert!(fresh.incumbent.is_none());
        assert_eq!(state.similarity(), None);
        assert_eq!(state.pool_len(), 0);
    }
}

const N: usize = 16;

pub(super) fn cost_panel() -> Problem {
    let costs = (0..N).map(|j| (10 + 13 * j % 29) as f64).collect();
    let entries = (0..3 * N).map(|k| (k / N, k % N, (5 + (k * k + 17 * k) % 29) as f64));
    Problem::maximize(
        costs,
        Csr::from_triplets(3, N, entries).unwrap(),
        Bounds::at_most(vec![150., 140., 145.]).unwrap(),
        Bounds::new(vec![0.; N], vec![1.; N]).unwrap(),
    )
    .unwrap()
}

pub(super) fn feasible(p: &Problem, x: &[f64]) -> bool {
    x.iter().all(|&v| v == 0. || v == 1.)
        && (0..3).all(|i| p.constraints().row_dot(i, x) <= p.row_bounds().upper()[i])
}

pub(super) fn choices(p: &Problem) -> Vec<[f64; N]> {
    (0..1_u32 << N)
        .map(|mask| std::array::from_fn::<_, N, _>(|j| f64::from((mask >> j) & 1)))
        .filter(|x| feasible(p, x))
        .collect()
}

#[test]
fn strict_similarity_gate_controls_branching_history_independently_of_the_pool() {
    let mut state = MilpWarmState::new();
    assert_eq!(state.similarity_threshold(), 0.8);

    for threshold in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.01, 1.01] {
        assert_eq!(
            state.set_similarity_threshold(threshold),
            Err(MilpError::InvalidSimilarityThreshold)
        );
        assert_eq!(state.similarity_threshold(), 0.8);
    }

    let mut p = cost_panel();
    let mut costs = p.objective().to_vec();
    costs[0] = 45. - costs[0];
    p.set_objective(costs).unwrap();

    let ids = (0..N).collect::<Vec<_>>();
    let first = state.solve(&p, &ids, Settings::default(), 4000).unwrap();
    assert_eq!(first.status, MilpStatus::Optimal);
    let optimum = first.incumbent.unwrap().objective;
    assert_eq!(state.reused_columns(), 0);
    assert_eq!(state.similarity(), None);

    for threshold in [1., 0.8] {
        state.set_similarity_threshold(threshold).unwrap();
        let r = state.solve(&p, &ids, Settings::default(), 4000).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(state.seed_objective(), Some(optimum));
        assert!((state.similarity().unwrap() - 1.).abs() < 1e-12);
        assert_eq!(state.reused_columns() > 0, threshold < 1.);
    }

    p.set_objective(p.objective().iter().map(|c| -c).collect())
        .unwrap();
    let opposite = state.solve(&p, &ids, Settings::default(), 4000).unwrap();
    assert_eq!(opposite.incumbent.unwrap().objective, 0.);
    assert!((state.similarity().unwrap() + 1.).abs() < 1e-12);
    assert_eq!(state.seed_objective(), Some(-optimum));
    assert_eq!(state.reused_columns(), 0);

    p.set_objective(vec![0.; N]).unwrap();
    state.solve(&p, &ids, Settings::default(), 0).unwrap();
    assert_eq!(state.similarity(), None);
    assert_eq!(state.reused_columns(), 0);
    assert_eq!(state.seed_objective(), Some(0.));
}

#[test]
fn drifting_costs_preserve_enumerated_optima_and_reduce_total_nodes() {
    let mut p = cost_panel();
    let mut costs = p.objective().to_vec();
    let ids = (0..N).collect::<Vec<_>>();
    let choices = choices(&p);
    let settings = Settings {
        tolerance: 1e-8,
        ..Settings::default()
    };

    let mut state = MilpWarmState::default();
    let (mut cold_nodes, mut warm_nodes) = (0, 0);

    for j in 0..N {
        costs[j] = 45. - costs[j];
        p.set_objective(costs.clone()).unwrap();
        let best = choices
            .iter()
            .map(|x| p.objective_value(x))
            .fold(0., f64::max);

        let cold = solve_milp(&p, &ids, settings.clone(), 4000).unwrap();
        let warm = state.solve(&p, &ids, settings.clone(), 4000).unwrap();
        cold_nodes += cold.nodes;
        warm_nodes += warm.nodes;

        for r in [cold, warm] {
            assert_eq!(r.status, MilpStatus::Optimal, "step {j}");
            assert_eq!(r.best_bound, Some(best), "step {j}");
            assert_eq!(r.gap, Some(0.));
            let point = r.incumbent.unwrap();
            assert!(feasible(&p, &point.x));
            assert_eq!(point.objective, best);
            assert_eq!(p.objective_value(&point.x), best);
        }
    }
    assert!(
        warm_nodes < cold_nodes,
        "{warm_nodes} vs {cold_nodes} nodes"
    );
}

fn cancellation() -> (Problem, Vec<f64>) {
    let a = 2_f64.powi(120);
    let b = 2_f64.powi(60);
    let row = vec![a, b, 1., -b, -a];
    let entries = row.iter().enumerate().map(|(j, &v)| (0, j, v));
    let p = Problem::minimize(
        vec![1.; 5],
        Csr::from_triplets(1, 5, entries).unwrap(),
        Bounds::free(1),
        Bounds::equal_to(vec![1.; 5]).unwrap(),
    )
    .unwrap();

    (p, row)
}

#[test]
fn tightening_a_row_rejects_a_unit_hidden_by_cancellation() {
    let (mut p, _) = cancellation();
    let mut state = MilpWarmState::new();
    let ids = [0, 1, 2, 3, 4];
    state.solve(&p, &ids, Settings::default(), 100).unwrap();
    assert_eq!(state.pool_len(), 1);
    p.set_row_bounds(Bounds::at_most(vec![0.]).unwrap())
        .unwrap();
    let answer = state.solve(&p, &ids, Settings::default(), 0).unwrap();
    assert!(answer.incumbent.is_none());
    assert_eq!(state.pool_len(), 0);
}

#[test]
fn an_active_indicator_rejects_the_same_cancellation() {
    let (p, _) = cancellation();
    let gate = Indicator {
        row: 0,
        column: 0,
        value: true,
        lower: f64::NEG_INFINITY,
        upper: 0.,
    };
    let result = jkopt::solve_milp_with_indicators_and_hint(
        &p,
        &[0],
        &[gate],
        Settings::default(),
        0,
        Some(&[1.; 5]),
    );
    assert_eq!(result.unwrap_err(), MilpError::InvalidHint);
}

#[test]
fn rounding_a_slack_to_zero_cannot_make_a_hint_feasible() {
    let tiny = f64::from_bits(1);

    for (a, sides) in [
        (tiny, Bounds::at_most(vec![0.])),
        (-tiny, Bounds::at_least(vec![0.])),
    ] {
        let p = Problem::minimize(
            vec![0., 1.],
            Csr::from_triplets(1, 2, [(0, 0, a)]).unwrap(),
            sides.unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();

        let solve =
            |v| jkopt::solve_milp_with_hint(&p, &[1], Settings::default(), 0, Some(&[v, 0.]));
        assert_eq!(solve(0.5).unwrap_err(), MilpError::InvalidHint);
        assert_eq!(solve(0.).unwrap().incumbent.unwrap().x, [0., 0.]);
    }
}

#[test]
fn repricing_recovers_a_unit_hidden_by_cancellation() {
    let (mut p, costs) = cancellation();
    let mut state = MilpWarmState::new();
    let ids = [0, 1, 2, 3, 4];
    state.solve(&p, &ids, Settings::default(), 100).unwrap();
    p.set_objective(costs).unwrap();
    let answer = state.solve(&p, &ids, Settings::default(), 0).unwrap();
    assert_eq!(answer.incumbent.unwrap().objective, 1.);
    assert_eq!(state.seed_objective(), Some(1.));

    let cold = solve_milp(&p, &ids, Settings::default(), 100).unwrap();
    let warm = state.solve(&p, &ids, Settings::default(), 100).unwrap();

    for answer in [cold, warm] {
        assert_eq!(answer.status, MilpStatus::Optimal);
        assert_eq!(answer.incumbent.unwrap().objective, 1.);
        assert_eq!(answer.best_bound, Some(1.));
    }
}

#[test]
fn fixing_a_binary_starts_new_branching_costs_but_retains_a_valid_seed() {
    let mut p = cost_panel();
    let mut costs = p.objective().to_vec();
    costs[0] = 45. - costs[0];
    p.set_objective(costs).unwrap();

    let ids = (0..N).collect::<Vec<_>>();
    let mut state = MilpWarmState::new();
    let answer = state.solve(&p, &ids, Settings::default(), 4000).unwrap();
    let point = answer.incumbent.unwrap();
    let j = point.x.iter().position(|&x| x == 0.).unwrap();
    let mut hi = vec![1.; N];
    hi[j] = 0.;
    p.set_var_bounds(Bounds::new(vec![0.; N], hi).unwrap())
        .unwrap();
    let answer = state.solve(&p, &ids, Settings::default(), 4000).unwrap();
    assert_eq!(answer.status, MilpStatus::Optimal);
    assert_eq!(state.seed_objective(), Some(point.objective));
    assert_eq!(state.reused_columns(), 0);
}

#[test]
fn a_rejected_point_cannot_return_as_a_solver_candidate() {
    let (mut p, _) = cancellation();
    let mut state = MilpWarmState::new();
    state.solve(&p, &[0], Settings::default(), 100).unwrap();
    p.set_row_bounds(Bounds::at_most(vec![0.]).unwrap())
        .unwrap();
    let cold = solve_milp(&p, &[0], Settings::default(), 100).unwrap();
    let warm = state.solve(&p, &[0], Settings::default(), 100).unwrap();
    assert_eq!(state.seed_objective(), None);

    for answer in [cold, warm] {
        assert!(answer.incumbent.is_none(), "{answer:?}");
        assert_ne!(answer.status, MilpStatus::Optimal);
    }
}

#[test]
fn a_box_price_cannot_prune_an_improvement_hidden_by_cancellation() {
    let a = 2_f64.powi(120);
    let b = 2_f64.powi(60);

    for priced in [false, true] {
        let j = if priced { 0 } else { 5 };
        let mut lo = vec![1.; 6];
        let mut hi = vec![1.; 6];
        lo[j] = 0.;
        hi[j] = if priced { 2. } else { 1. };
        let mut costs = vec![0.; 6];
        costs[j] = -1.;
        let mut p = Problem::minimize(
            costs,
            Csr::from_triplets(1, 6, [(0, j, 1.)]).unwrap(),
            if priced {
                Bounds::at_least(vec![1.]).unwrap()
            } else {
                Bounds::free(1)
            },
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap();

        let mut state = MilpWarmState::new();
        state.solve(&p, &[j], Settings::default(), 100).unwrap();
        p.set_objective(if priced {
            vec![1., a, b, -2., -b, -a]
        } else {
            vec![a, b, -1., -b, -a, 1.]
        })
        .unwrap();
        let cold = solve_milp(&p, &[j], Settings::default(), 100).unwrap();
        let warm = state.solve(&p, &[j], Settings::default(), 100).unwrap();
        assert_eq!(state.seed_objective(), Some(0.));

        for answer in [warm, cold] {
            assert_eq!(answer.best_bound, Some(-1.), "priced={priced}, {answer:?}");
            assert_eq!(answer.status, MilpStatus::Optimal);
            assert_eq!(answer.incumbent.unwrap().objective, -1.);
        }
    }
}
