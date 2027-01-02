//! Mixed-integer search and independent enumeration checks.

use jkopt::{
    Bounds, Csr, Indicator, MilpError, MilpStatus, Problem, Settings, parse_mps, solve_milp,
    solve_milp_with_hint, solve_milp_with_indicators, solve_milp_with_indicators_and_hint,
};
use std::time::Duration;

#[path = "milp/warm.rs"]
mod warm;

fn one(capacity: f64) -> Problem {
    Problem::maximize(
        vec![1.],
        Csr::from_triplets(1, 1, [(0, 0, 2.)]).unwrap(),
        Bounds::at_most(vec![capacity]).unwrap(),
        Bounds::new(vec![0.], vec![4.]).unwrap(),
    )
    .unwrap()
}

#[test]
fn distant_box_edges_keep_fractional_points_near_zero_representable() {
    let p = Problem::minimize(
        vec![1., 0.],
        Csr::from_triplets(1, 2, [(0, 0, 3.)]).unwrap(),
        Bounds::equal_to(vec![1.]).unwrap(),
        Bounds::new(vec![-1e15, 0.], vec![f64::INFINITY, 1.]).unwrap(),
    )
    .unwrap();
    let result = solve_milp(&p, &[1], Settings::default(), 32).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal, "{result:?}");
    assert!((result.incumbent.unwrap().x[0] - 1. / 3.).abs() < 1e-8);
}

#[test]
fn restored_fractional_costs_remain_on_the_feasible_side_of_the_bound() {
    for maximize in [false, true] {
        for price in [1., -1.] {
            let build = if maximize {
                Problem::maximize
            } else {
                Problem::minimize
            };

            let p = build(
                vec![price, 0.],
                Csr::from_triplets(1, 2, [(0, 0, 10.)]).unwrap(),
                Bounds::equal_to(vec![91.]).unwrap(),
                Bounds::new(vec![9., 0.], vec![f64::INFINITY, 1.]).unwrap(),
            )
            .unwrap()
            .with_offset(-9. * price)
            .unwrap();
            let result = solve_milp(&p, &[1], Settings::default(), 32).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal, "{result:?}");
            let bound = result.best_bound.unwrap();
            let point = result.incumbent.unwrap();
            let sign = if maximize { -1. } else { 1. };
            assert_eq!(
                point.x[0],
                if price * sign > 0. {
                    9.1_f64.next_up()
                } else {
                    9.1
                }
            );
            assert_eq!(point.objective, price * (point.x[0] - 9.));
            assert!(sign * (point.objective - bound) >= 0.);
            assert!(sign * (bound - price * 0.1) <= 0.);
            assert_eq!(result.gap, Some((point.objective - bound).abs()));
        }
    }
}

#[test]
fn hints_must_be_complete_finite_and_feasible_before_rounding() {
    let p = one(5.);

    for x in [
        &[][..],
        &[1., 0.],
        &[f64::NAN],
        &[f64::INFINITY],
        &[-1.],
        &[2. + 1e-10],
        &[3.],
    ] {
        assert_eq!(
            solve_milp_with_hint(&p, &[0], Settings::default(), 0, Some(x)).unwrap_err(),
            MilpError::InvalidHint,
            "{x:?}",
        );
    }

    assert_eq!(
        solve_milp_with_hint(&p, &[1], Settings::default(), 0, Some(&[1.])).unwrap_err(),
        MilpError::InvalidColumn(1)
    );
    let mut p = one(5.);
    p.set_objective(vec![f64::MAX]).unwrap();
    assert_eq!(
        solve_milp_with_hint(&p, &[0], Settings::default(), 0, Some(&[2.])).unwrap_err(),
        MilpError::InvalidHint
    );
    let p = one(4. - 1e-10);
    assert_eq!(
        solve_milp_with_hint(&p, &[0], Settings::default(), 100, Some(&[2.])).unwrap_err(),
        MilpError::InvalidHint
    );
}

#[test]
fn hints_survive_limits_without_proving_a_bound() {
    let p = one(5.).with_offset(-3.).unwrap();

    for (status, nodes, iterations, time) in [
        (MilpStatus::NodeLimit, 0, 100, None),
        (MilpStatus::IterationLimit, 100, 0, None),
        (MilpStatus::TimeLimit, 100, 100, Some(Duration::ZERO)),
        (MilpStatus::Interrupted, 100, 100, None),
    ] {
        let control = jkopt::Control::new();

        if status == MilpStatus::Interrupted {
            control.cancel();
        }
        let settings = Settings {
            control: Some(control.clone()),
            iteration_limit: iterations,
            time_limit: time,
            ..Settings::default()
        };
        let r = solve_milp_with_hint(&p, &[0, 0], settings, nodes, Some(&[1.])).unwrap();
        assert_eq!(r.status, status);
        assert_eq!((r.nodes, r.iterations), (0, 0));
        assert_eq!((r.best_bound, r.gap), (None, None));
        assert_eq!(r.incumbent.unwrap().objective, -2.);
        assert!(r.first_incumbent_time.unwrap() <= r.solve_time);
        assert_eq!(control.progress().incumbent, Some(-2.));
    }
}

#[test]
fn hints_keep_the_independent_root_bound_and_can_be_improved() {
    for sign in [1., -1.] {
        let build = if sign > 0. {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let p = build(
            vec![-sign, 0.125 * sign],
            Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![5.5]).unwrap(),
            Bounds::new(vec![0., 0.], vec![4., 1.]).unwrap(),
        )
        .unwrap();

        let solve = |limit| {
            solve_milp_with_hint(&p, &[0], Settings::default(), limit, Some(&[2., 0.5])).unwrap()
        };

        let parent = solve_milp_with_hint(
            &p,
            &[0],
            Settings {
                iteration_limit: 2,
                ..Settings::default()
            },
            1,
            Some(&[2., 0.5]),
        )
        .unwrap();
        assert_eq!(parent.best_bound, Some(-2.75 * sign));
        assert_eq!(parent.incumbent.unwrap().x, [2., 0.5]);
        assert_eq!(parent.gap, Some((2.75 - 1.9375) / 1.9375));

        let root = solve(1);
        assert_eq!(root.best_bound, Some(-2. * sign));
        let cost = sign * root.incumbent.unwrap().objective;
        assert!((-2.0..=-1.9375).contains(&cost));
        assert_eq!(root.gap, Some((cost + 2.) / cost.abs()));
        let full = solve(100);
        assert_eq!(full.status, MilpStatus::Optimal);
        assert_eq!(full.incumbent.unwrap().x, [2., 0.]);
        assert_eq!(full.gap, Some(0.));
    }
}

#[test]
fn indicator_hints_use_original_columns_and_active_rows() {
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

    let solve = |x: &[f64], limit| {
        solve_milp_with_indicators_and_hint(&p, &[1], &[cap], Settings::default(), limit, Some(x))
    };
    assert_eq!(solve(&[2., 1.], 0).unwrap_err(), MilpError::InvalidHint);
    assert_eq!(solve(&[1., 1., 0.], 0).unwrap_err(), MilpError::InvalidHint);
    let invalid = solve_milp_with_indicators_and_hint(
        &p,
        &[1, 2],
        &[cap],
        Settings::default(),
        0,
        Some(&[1., 1.]),
    );
    assert_eq!(invalid.unwrap_err(), MilpError::InvalidColumn(2));
    let invalid = solve_milp_with_indicators_and_hint(
        &p,
        &[1],
        &[Indicator { row: 1, ..cap }],
        Settings::default(),
        0,
        Some(&[1., 1.]),
    );
    assert_eq!(invalid.unwrap_err(), MilpError::InvalidIndicator(0));

    for x in [[1., 1.], [2., 0.]] {
        let stopped = solve(&x, 0).unwrap();
        assert_eq!(stopped.status, MilpStatus::NodeLimit);
        assert_eq!(stopped.incumbent.unwrap().x, x);
        let full = solve(&x, 100).unwrap();
        assert_eq!(full.status, MilpStatus::Optimal);
        assert_eq!(full.incumbent.unwrap().x, [1e16, 0.]);
    }
}

#[test]
fn hints_follow_one_cost_change_per_solve() {
    use std::time::Instant;

    const N: usize = 16;
    let ids = (0..N).collect::<Vec<_>>();
    let mut p = warm::cost_panel();
    let mut costs = p.objective().to_vec();

    let choices = warm::choices(&p);

    let seed = |limit| {
        solve_milp(
            &p,
            &ids,
            Settings {
                tolerance: 1e-8,
                ..Settings::default()
            },
            limit,
        )
        .unwrap()
        .incumbent
        .unwrap()
        .x
    };
    let mut limited = seed(8);
    let mut proven = seed(4000);

    println!(
        "step\tmode\tlimit\tprior_limit\tstatus\tnodes\tus\tlp_us\tmir_us\tgap\tprior_cost\tcost\tbound\toptimum"
    );

    for j in 0..N {
        costs[j] = 45. - costs[j];
        p.set_objective(costs.clone()).unwrap();
        let best = choices
            .iter()
            .map(|x| p.objective_value(x))
            .fold(0., f64::max);

        let prior_limited = limited.clone();
        let prior_proven = proven.clone();

        for (limit, prior_limit, previous) in [
            (8, 8, &prior_limited),
            (8, 4000, &prior_proven),
            (4000, 4000, &prior_proven),
        ] {
            let prior_cost = p.objective_value(previous);

            for hinted in [j % 2 == 0, j % 2 != 0] {
                let control = jkopt::Control::new();
                let settings = Settings {
                    tolerance: 1e-8,
                    control: Some(control.clone()),
                    ..Settings::default()
                };

                let start = Instant::now();
                let result = if hinted {
                    solve_milp_with_hint(&p, &ids, settings, limit, Some(previous))
                } else {
                    solve_milp(&p, &ids, settings, limit)
                }
                .unwrap();

                let elapsed = start.elapsed();
                let progress = control.progress();
                let mode = if hinted { "hint" } else { "cold" };
                let point = result.incumbent.as_ref().unwrap();
                let bound = result.best_bound.unwrap();
                let gap = result.gap.unwrap();
                println!(
                    "{j}\t{mode}\t{limit}\t{prior_limit}\t{:?}\t{}\t{}\t{}\t{}\t{gap}\t{prior_cost}\t{}\t{bound}\t{best}",
                    result.status,
                    result.nodes,
                    elapsed.as_micros(),
                    progress.tree_lp_time.as_micros(),
                    progress.mir_time.as_micros(),
                    point.objective,
                );
                assert!(result.nodes <= limit);
                assert_eq!(progress.best_bound, Some(bound));
                assert_eq!(progress.incumbent, Some(point.objective));
                assert!(bound >= best - 1e-8);
                assert!(warm::feasible(&p, &point.x));
                assert_eq!(point.objective, p.objective_value(&point.x));
                assert!(point.objective <= best);
                let expected = (bound - point.objective).abs() / point.objective.abs().max(1.);
                assert!((gap - expected).abs() < 1e-12);

                if hinted {
                    assert!(point.objective >= prior_cost);
                }

                if result.status == MilpStatus::Optimal {
                    assert_eq!(point.objective, best);
                    assert!(gap <= 1e-8);
                } else {
                    assert_eq!((limit, result.status), (8, MilpStatus::NodeLimit));
                }

                if limit == prior_limit && hinted {
                    let history = if limit == 8 {
                        &mut limited
                    } else {
                        &mut proven
                    };
                    *history = result.incumbent.unwrap().x;
                }
            }
        }
    }
}

#[test]
fn a_finite_leaf_needs_a_certified_bound_even_after_the_tree_is_empty() {
    // Minimize x - y + z + w with a(x - y) ≥ 1, 2z + w ≥ 1 and
    // binary z. Either integer choice costs at least 1 + 1/a. A price
    // rounded on either side of 1/a loses accuracy on the wide box.
    for a in [5., 3.12123456789] {
        let p = Problem::minimize(
            vec![1., -1., 1., 1.],
            Csr::from_triplets(2, 4, [(0, 0, a), (0, 1, -a), (1, 2, 2.), (1, 3, 1.)]).unwrap(),
            Bounds::new(vec![1.; 2], vec![f64::INFINITY; 2]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1e13, 1e13, 1., 1.]).unwrap(),
        )
        .unwrap();

        let solution = solve_milp(
            &p,
            &[2],
            Settings {
                tolerance: 1e-8,
                ..Settings::default()
            },
            100,
        )
        .unwrap();

        let optimum = 1. + 1. / a;
        assert!((solution.incumbent.unwrap().objective - optimum).abs() < 1e-8);
        assert!(solution.best_bound.unwrap() <= optimum + 1e-12);

        if a == 5. {
            assert_eq!(solution.status, MilpStatus::Optimal);
            assert!(solution.gap.unwrap() <= 1e-8);
        } else {
            assert_eq!(solution.status, MilpStatus::NumericalError);
            assert!(solution.gap.unwrap() > 1e-8);
        }
    }
}

#[test]
fn fixed_indicators_preserve_small_bounds_even_with_no_finite_big_m() {
    for (z, cap, optimum) in [(1., 1e16, 1.), (1., f64::INFINITY, 1.), (0., 5., 5.)] {
        let problem = Problem::maximize(
            vec![1., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 1.)]).unwrap(),
            Bounds::free(1),
            Bounds::new(vec![0., z], vec![cap, z]).unwrap(),
        )
        .unwrap();

        let gate = Indicator {
            row: 0,
            column: 1,
            value: true,
            lower: f64::NEG_INFINITY,
            upper: 1.,
        };
        let result =
            solve_milp_with_indicators(&problem, &[1], &[gate], Settings::default(), 100).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.incumbent.unwrap().x, [optimum, z]);
    }
}

#[test]
fn indicator_rows_hold_only_while_their_binary_takes_its_value() {
    // Maximize 2x + 3y − v − 3z. x ≤ 2 holds while z = 0, y − x = −1 and
    // v − x = 0 while w = 1, and y ≤ 3 + 7w always. The optimum turns both
    // switches on: x = 10, y = 9, v = 10, value 34. Ignoring the indicators
    // gives 50, enforcing them always gives 5, and dropping the binding
    // side of either equation gives 37 or 44.
    let text = |x_bound: &str| {
        format!(
            "NAME switches
OBJSENSE
    MAX
ROWS
 N obj
 L capx
 E tie
 E copy
 L room
COLUMNS
    x obj 2 capx 1
    x tie -1 copy -1
    y obj 3 tie 1
    y room 1
    v obj -1 copy 1
    m 'MARKER' 'INTORG'
    z obj -3
    w room -7
    m 'MARKER' 'INTEND'
RHS
    rhs capx 2 tie -1
    rhs room 3
BOUNDS
{x_bound}
 UP bnd y 10
 UP bnd v 10
INDICATORS
 IF capx z 0
 IF tie w 1
 IF copy w 1
ENDATA
"
        )
    };
    let model = parse_mps(&text(" UP bnd x 10")).unwrap();
    let solve = |indicators: &[Indicator]| {
        solve_milp_with_indicators(
            &model.problem,
            &model.integer_columns,
            indicators,
            Settings::default(),
            1000,
        )
    };
    let result = solve(&model.indicators).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    let point = result.incumbent.unwrap();
    let expected = [10., 9., 10., 1., 1.];
    assert!(
        point
            .x
            .iter()
            .zip(expected)
            .all(|(x, e)| (x - e).abs() < 1e-9)
    );
    assert!((point.objective - 34.).abs() < 1e-9);
    assert!(point.violation < 1e-9);

    let continuous = Indicator {
        column: 0,
        ..model.indicators[0]
    };
    assert_eq!(
        solve(&[continuous]).unwrap_err(),
        MilpError::InvalidIndicator(0)
    );

    let unbounded = parse_mps(&text("")).unwrap();
    assert_eq!(
        solve_milp_with_indicators(
            &unbounded.problem,
            &unbounded.integer_columns,
            &unbounded.indicators,
            Settings::default(),
            1000,
        )
        .unwrap_err(),
        MilpError::UnboundedIndicator(0)
    );
}

#[test]
fn unfinished_prices_can_fall_back_to_the_cost_of_the_box() {
    // At the first pivot the reduced cost of the open slack can
    // price infinity. The box still guarantees a finite lower bound.
    let p = Problem::minimize(
        vec![0., 1., 1.],
        Csr::from_triplets(2, 3, [(0, 1, 4.), (0, 2, 5.), (1, 0, 1.), (1, 1, 1.)]).unwrap(),
        Bounds::at_least(vec![4., 1.]).unwrap(),
        Bounds::new(vec![0.; 3], vec![1., 1., f64::INFINITY]).unwrap(),
    )
    .unwrap();

    let settings = Settings {
        iteration_limit: 1,
        tolerance: 1e-8,
        ..Settings::default()
    };
    let stopped = solve_milp(&p, &[0, 1], settings, 64).unwrap();
    assert_eq!(stopped.status, MilpStatus::IterationLimit);
    assert_eq!(stopped.iterations, 1);
    assert_eq!(stopped.best_bound, Some(0.));
    assert_eq!(stopped.gap, Some(0.8));
    assert!(stopped.first_incumbent_time.unwrap() <= stopped.solve_time);
    let point = stopped.incumbent.unwrap();
    assert_eq!(point.x, [1., 0., 0.8]);
    assert_eq!(point.objective, 0.8);
    assert_eq!(point.violation, 0.);
}

#[test]
fn limits_keep_the_parent_bound_and_only_feasible_incumbents() {
    // A continuous slack keeps the LP fractional after integer row cuts.
    let mixed = |floor, cap| {
        Problem::maximize(
            vec![1., -0.125],
            Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, 1.)]).unwrap(),
            Bounds::new(vec![floor], vec![cap]).unwrap(),
            Bounds::new(vec![0., 0.], vec![4., 1.]).unwrap(),
        )
        .unwrap()
    };
    let p = mixed(f64::NEG_INFINITY, 4.5);
    let solve = |settings, nodes| solve_milp(&p, &[0], settings, nodes).unwrap();
    let limited = || Settings {
        iteration_limit: 2,
        ..Settings::default()
    };
    let root = solve(limited(), 1);
    assert_eq!(root.status, MilpStatus::NodeLimit);
    assert!(root.first_incumbent_time.unwrap() <= root.solve_time);
    assert_eq!(root.incumbent.unwrap().x, [2., 0.]);
    assert_eq!(root.best_bound, Some(2.25));
    assert_eq!(root.gap, Some(0.125));
    // Rounding 2.75 to 3 violates the row. Repairing x cannot tighten
    // the upper bound supplied by the LP.
    let other = solve_milp(&mixed(f64::NEG_INFINITY, 5.5), &[0], limited(), 1).unwrap();
    assert_eq!(other.status, MilpStatus::NodeLimit);
    assert_eq!(other.incumbent.unwrap().x, [2., 0.]);
    assert!(other.first_incumbent_time.unwrap() <= other.solve_time);
    assert_eq!(other.best_bound, Some(2.75));
    assert_eq!(other.gap, Some(0.375));

    // At x=2 even the largest slack falls short of the lower side.
    let impossible = mixed(5.25, 5.5);
    let empty = solve_milp(&impossible, &[0], limited(), 1).unwrap();
    assert_eq!(empty.status, MilpStatus::NodeLimit);
    assert!(empty.incumbent.is_none());
    assert_eq!(empty.first_incumbent_time, None);
    assert_eq!(empty.best_bound, Some(2.75));
    assert_eq!(empty.gap, None);

    // One pivot and two independent price checks close both versions
    // of the feasible problem. The integer-infeasible version still
    // needs a search even though the same check improves its bound.
    for cap in [4.5, 5.5] {
        let response = solve_milp(
            &mixed(f64::NEG_INFINITY, cap),
            &[0],
            Settings {
                iteration_limit: 3,
                ..Settings::default()
            },
            1,
        )
        .unwrap();
        assert_eq!(response.status, MilpStatus::Optimal);
        assert_eq!((response.nodes, response.iterations), (1, 3));
        assert_eq!(response.best_bound, Some(2.));
        assert_eq!(response.gap, Some(0.));
        assert_eq!(response.incumbent.unwrap().x, [2., 0.]);
    }

    let tighter = solve_milp(&impossible, &[0], Settings::default(), 1).unwrap();
    assert_eq!(tighter.status, MilpStatus::NodeLimit);
    assert!(tighter.incumbent.is_none());
    assert_eq!(tighter.best_bound, Some(2.5));
    assert_eq!(tighter.gap, None);
    assert_eq!(
        solve_milp(&impossible, &[0], Settings::default(), 100)
            .unwrap()
            .status,
        MilpStatus::Infeasible
    );

    let time = solve(
        Settings {
            time_limit: Some(Duration::ZERO),
            ..Settings::default()
        },
        5,
    );
    assert_eq!(time.status, MilpStatus::TimeLimit);
    assert_eq!(time.nodes, 0);
    let stopped = solve(
        Settings {
            iteration_limit: 1,
            ..Settings::default()
        },
        5,
    );
    assert_eq!(stopped.status, MilpStatus::IterationLimit);
    assert_eq!(stopped.iterations, 1);
}

#[test]
fn fractional_bounds_mixed_variables_and_offset() {
    let mut p = Problem::minimize(
        vec![3., 1.],
        Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, 1.)]).unwrap(),
        Bounds::at_least(vec![2.5]).unwrap(),
        Bounds::new(vec![-1.8, 0.], vec![2., 2.]).unwrap(),
    )
    .unwrap()
    .with_offset(-12.)
    .unwrap();

    let solve = |p: &Problem| solve_milp(p, &[0], Settings::default(), 30).unwrap();
    let answer = solve(&p);
    assert_eq!(answer.status, MilpStatus::Optimal);
    assert_eq!(answer.incumbent.unwrap().x, [1., 0.5]);
    assert_eq!(answer.best_bound, Some(-8.5));
    p.set_var_bounds(Bounds::new(vec![0.1, 0.], vec![0.9, 2.]).unwrap())
        .unwrap();
    assert_eq!(solve(&p).status, MilpStatus::Infeasible);
}

#[test]
fn unbounded_relaxation_does_not_prove_milp_unbounded() {
    let mut p = Problem::minimize(
        vec![0., -1.],
        Csr::from_triplets(1, 2, [(0, 0, 1.)]).unwrap(),
        Bounds::at_least(vec![0.5]).unwrap(),
        Bounds::new(vec![0., 0.], vec![1., f64::INFINITY]).unwrap(),
    )
    .unwrap();

    // Propagation rounds the lower bound of x outward, below the row.
    for ids in [&[0][..], &[1]] {
        let r = solve_milp(&p, ids, Settings::default(), 20).unwrap();
        assert_eq!(r.status, MilpStatus::UnboundedRelaxation);
    }

    assert_eq!(
        solve_milp(&p, &[2], Settings::default(), 20).unwrap_err(),
        MilpError::InvalidColumn(2)
    );
    let huge = (1_u64 << 60) as f64;
    p.set_var_bounds(Bounds::new(vec![0., 0.], vec![1., huge]).unwrap())
        .unwrap();
    assert_eq!(
        solve_milp(&p, &[1], Settings::default(), 20).unwrap_err(),
        MilpError::InvalidDomain(1)
    );
}

#[test]
fn free_integers_branch_to_the_enumerated_optimum() {
    // The triangle 3x+2y <= -1, -x+4y <= 2, -2x-5y <= 9 holds six integer
    // points. Each row has two free columns, so propagation finds no bound.
    // Both LP minima are fractional: x+y at (-46/13, -5/13) and y-x at
    // (13/11, -25/11). Enumeration gives unique integer minimizers.
    let a = Csr::from_triplets(
        3,
        2,
        [
            (0, 0, 3.),
            (0, 1, 2.),
            (1, 0, -1.),
            (1, 1, 4.),
            (2, 0, -2.),
            (2, 1, -5.),
        ],
    )
    .unwrap();

    for (cost, x) in [([1., 1.], [-2., -1.]), ([-1., 1.], [1., -2.])] {
        let p = Problem::minimize(
            cost.to_vec(),
            a.clone(),
            Bounds::at_most(vec![-1., 2., 9.]).unwrap(),
            Bounds::free(2),
        )
        .unwrap();
        let r = solve_milp(&p, &[0, 1], Settings::default(), 100).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert!(r.best_bound.unwrap() <= -3.);
        let point = r.incumbent.unwrap();
        assert_eq!(point.x, x);
        assert_eq!(point.objective, -3.);
    }

    // The row x-y <= 0.5 holds along the integer ray (1, 1).
    let open = Problem::minimize(
        vec![-1., -1.],
        Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, -1.)]).unwrap(),
        Bounds::at_most(vec![0.5]).unwrap(),
        Bounds::free(2),
    )
    .unwrap();
    let r = solve_milp(&open, &[0, 1], Settings::default(), 100).unwrap();
    assert_eq!(r.status, MilpStatus::UnboundedRelaxation);
}

#[test]
fn objective_sublevel_prices_a_free_continuous_column() {
    // Adding b times the first row to the second eliminates t.
    // Either binary choice costs at least one for z + w.
    let a = 1.123456789;
    let b = 0.890123456;
    let p = Problem::minimize(
        vec![1., 0., 1., 1.],
        Csr::from_triplets(
            3,
            4,
            [
                (0, 0, a),
                (0, 1, 1.),
                (1, 0, 1.),
                (1, 1, -b),
                (2, 2, 2.),
                (2, 3, 1.),
            ],
        )
        .unwrap(),
        Bounds::at_least(vec![1.; 3]).unwrap(),
        Bounds::new(
            vec![0., f64::NEG_INFINITY, 0., 0.],
            vec![f64::INFINITY, f64::INFINITY, 1., 1.],
        )
        .unwrap(),
    )
    .unwrap()
    .with_offset(-3.)
    .unwrap();

    let options = Settings {
        tolerance: 1e-9,
        ..Settings::default()
    };
    let solution = solve_milp(&p, &[2], options, 100).unwrap();
    let optimum = -2. + (1. + b) / (1. + a * b);

    assert_eq!(solution.status, MilpStatus::Optimal, "{solution:?}");
    assert!(solution.best_bound.unwrap() <= optimum + 1e-12);
    assert!((solution.incumbent.unwrap().objective - optimum).abs() < 1e-9);
}

#[test]
fn prices_with_a_small_denominator_bound_free_columns() {
    // max 5y with x + y <= 6 and 2x - y >= -0.5 over free x and y. The
    // optimal row prices 10/3 and -5/3 have no f64 values that cancel
    // the costs of the free columns exactly.
    let p = Problem::maximize(
        vec![0., 5.],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 2.), (1, 1, -1.)]).unwrap(),
        Bounds::new(vec![f64::NEG_INFINITY, -0.5], vec![6., f64::INFINITY]).unwrap(),
        Bounds::free(2),
    )
    .unwrap();

    // The relaxation peaks at (11/6, 25/6), the integers at (2, 4).
    let lp = solve_milp(&p, &[], Settings::default(), 10).unwrap();
    assert_eq!(lp.status, MilpStatus::Optimal);
    let bound = lp.best_bound.unwrap();
    assert!((125. / 6. ..=125. / 6. + 1e-12).contains(&bound));
    let r = solve_milp(&p, &[0, 1], Settings::default(), 10).unwrap();
    assert_eq!(r.status, MilpStatus::Optimal);
    assert_eq!(r.incumbent.unwrap().x, [2., 4.]);
    assert_eq!(r.best_bound, Some(20.));
}

#[test]
fn propagation_proves_infeasibility_through_a_rounded_multiplier() {
    // 3x - y >= 1 with y in [0, 1] forces x >= 1/3, but 2x + y <= 0 forces
    // x <= 0. The proof weighs the first row by 2/3 and x is free.
    let p = Problem::minimize(
        vec![1., 1.],
        Csr::from_triplets(2, 2, [(0, 0, 3.), (0, 1, -1.), (1, 0, 2.), (1, 1, 1.)]).unwrap(),
        Bounds::new(vec![1., f64::NEG_INFINITY], vec![f64::INFINITY, 0.]).unwrap(),
        Bounds::new(vec![f64::NEG_INFINITY, 0.], vec![f64::INFINITY, 1.]).unwrap(),
    )
    .unwrap();

    let r = solve_milp(&p, &[0], Settings::default(), 10).unwrap();
    assert_eq!(r.status, MilpStatus::Infeasible);
}

#[test]
fn inferred_domain_and_integer_infeasibility() {
    let mut p = one(5.);
    p.set_var_bounds(Bounds::nonnegative(1)).unwrap();
    let r = solve_milp(&p, &[0], Settings::default(), 10).unwrap();
    assert_eq!(r.incumbent.unwrap().x, [2.]);
    p.set_var_bounds(Bounds::new(vec![0.], vec![4.]).unwrap())
        .unwrap();
    p.set_row_bounds(Bounds::equal_to(vec![5.]).unwrap())
        .unwrap();
    let r = solve_milp(&p, &[0], Settings::default(), 10).unwrap();
    assert_eq!(r.status, MilpStatus::Infeasible);
    assert_eq!(r.nodes, 0);
}

#[test]
fn seeded_binary_models_match_exhaustive_enumeration() {
    let mut state = 32768u64;
    let mut sample = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) % 11) as f64
    };

    // Seven columns use ordinary branching. Nine enable strong probes.
    for seed in 0..240 {
        let n = if seed < 120 { 7 } else { 9 };
        let ids = (0..n).collect::<Vec<_>>();
        // Pad the last eight cases to exercise sibling basis restores.
        let width = if seed >= 232 { 2048 } else { n };
        let mut costs = (0..n).map(|_| sample() - 3.).collect::<Vec<_>>();
        costs.resize(width, 0.);
        let weights = (0..3 * n)
            .map(|k| (k / n, k % n, sample()))
            .collect::<Vec<_>>();
        let a = Csr::from_triplets(3, width, weights).unwrap();
        let p = Problem::maximize(
            costs,
            a,
            Bounds::at_most(vec![14., 17., 16.]).unwrap(),
            Bounds::new(vec![0.; width], vec![1.; width]).unwrap(),
        )
        .unwrap();

        let mut best = 0.0_f64;

        for mask in 0..(1 << n) {
            let mut x = (0..n).map(|j| ((mask >> j) & 1) as f64).collect::<Vec<_>>();
            x.resize(width, 0.);

            if (0..3).all(|i| p.constraints().row_dot(i, &x) <= p.row_bounds().upper()[i]) {
                best = best.max(p.objective_value(&x));
            }
        }

        let limited = solve_milp(&p, &ids, Settings::default(), 8).unwrap();
        assert!(
            limited.best_bound.is_none_or(|b| b >= best - 1e-8),
            "case {seed}"
        );
        let r = solve_milp(
            &p,
            &ids,
            Settings {
                tolerance: 1e-10,
                ..Default::default()
            },
            1200,
        )
        .unwrap();
        assert_eq!(r.status, MilpStatus::Optimal, "case {seed} {r:?}");
        assert_eq!(r.incumbent.as_ref().unwrap().objective, best, "case {seed}");
        assert!(r.gap.unwrap() < 1e-9, "case {seed} {r:?}");
    }
}

#[test]
fn a_larger_node_budget_tightens_the_bound_of_an_unfinished_search() {
    // Depth-first backtracking kept the root's second child open until the
    // first subtree was exhausted, so quadrupling the node budget from 40 to
    // 160 left the bound unchanged on 4 of these 32 knapsacks. Probe solves
    // count as nodes and bounds round to whole numbers, so after root cuts
    // one model spends nodes 30 to 120 clearing open nodes tied at its bound.
    let mut state = 7u64;
    let mut sample = |m: u64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 33) % m) as f64
    };

    let n = 20;
    let ids = (0..n).collect::<Vec<_>>();

    for seed in 0..32 {
        let costs = (0..n).map(|_| 10. + sample(30)).collect::<Vec<_>>();
        let weights = (0..3 * n)
            .map(|k| (k / n, k % n, 5. + sample(25)))
            .collect::<Vec<_>>();

        let capacity = (0..3)
            .map(|i| {
                let total: f64 = weights.iter().filter(|w| w.0 == i).map(|w| w.2).sum();
                (total / 2.).floor()
            })
            .collect();

        let p = Problem::maximize(
            costs,
            Csr::from_triplets(3, n, weights).unwrap(),
            Bounds::at_most(capacity).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap();

        // Visit every subset in Gray code order, flipping one item per step.
        let mut x = vec![0.; n];
        let mut best = 0.0_f64;

        for step in 1..1_u32 << n {
            let j = step.trailing_zeros() as usize;
            x[j] = 1. - x[j];

            if (0..3).all(|i| p.constraints().row_dot(i, &x) <= p.row_bounds().upper()[i]) {
                best = best.max(p.objective_value(&x));
            }
        }

        let early = solve_milp(&p, &ids, Settings::default(), 40).unwrap();
        let later = solve_milp(&p, &ids, Settings::default(), 160).unwrap();
        let (early_bound, later_bound) = (early.best_bound.unwrap(), later.best_bound.unwrap());
        assert!(early_bound >= best && later_bound >= best, "seed {seed}");

        if later.status == MilpStatus::Optimal {
            assert_eq!(later.incumbent.unwrap().objective, best, "seed {seed}");
        } else {
            assert!(later_bound < early_bound, "seed {seed}: {later:?}");
        }
    }
}

#[test]
fn propagation_distinguishes_timeout_from_conflict() {
    let mut p = one(-1.);
    p.set_var_bounds(Bounds::nonnegative(1)).unwrap();

    let settings = Settings {
        time_limit: Some(Duration::ZERO),
        ..Settings::default()
    };
    assert_eq!(
        solve_milp(&p, &[0], settings, 1).unwrap().status,
        MilpStatus::TimeLimit
    );
    assert_eq!(
        solve_milp(&p, &[0], Settings::default(), 1).unwrap().status,
        MilpStatus::Infeasible
    );
}

#[test]
fn tiny_rows_cannot_authorize_infeasible_rounding() {
    let p = Problem::maximize(
        vec![1.],
        Csr::from_triplets(1, 1, [(0, 0, 1e-7)]).unwrap(),
        Bounds::at_most(vec![9.5e-8]).unwrap(),
        Bounds::new(vec![0.], vec![1.]).unwrap(),
    )
    .unwrap();
    let result = solve_milp(&p, &[0], Settings::default(), 10).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().x, [0.]);
}

#[test]
fn an_implied_zero_bound_stays_exact() {
    // Minimize x − z for a free x with the row x ≥ 0 and a binary z.
    // Propagation implies x ≥ 0. Stepping that exact zero outward gave
    // the subnormal bound −1e-323, whose products the feasibility check
    // cannot evaluate, so the search stopped without a point.
    let p = Problem::minimize(
        vec![1., -1.],
        Csr::from_triplets(1, 2, [(0, 0, 1.)]).unwrap(),
        Bounds::at_least(vec![0.]).unwrap(),
        Bounds::new(vec![f64::NEG_INFINITY, 0.], vec![f64::INFINITY, 1.]).unwrap(),
    )
    .unwrap();
    let result = solve_milp(&p, &[1], Settings::default(), 10).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().x, [0., 1.]);
    assert_eq!(result.best_bound, Some(-1.));
}

#[test]
fn objective_survives_cancellation() {
    let p = Problem::minimize(
        vec![1e16, 1., -1e16],
        Csr::from_triplets(0, 3, []).unwrap(),
        Bounds::free(0),
        Bounds::equal_to(vec![1.; 3]).unwrap(),
    )
    .unwrap();
    let r = solve_milp(&p, &[0], Settings::default(), 5).unwrap();
    assert_eq!(r.status, MilpStatus::Optimal);
    assert_eq!(r.incumbent.unwrap().objective, 1.);
    assert_eq!(r.best_bound, Some(1.));
}

#[test]
fn parity_pivots_cross_machine_words_and_detect_conflicts() {
    // x0 + x65 - 2y = 0, x65 + x129 - 2z = 0, x0 + x129 - 2w = 1.
    let mut p = Problem::minimize(
        vec![0.; 133],
        Csr::from_triplets(
            3,
            133,
            [
                (0, 0, 1.),
                (0, 65, 1.),
                (0, 130, -2.),
                (1, 65, 1.),
                (1, 129, 1.),
                (1, 131, -2.),
                (2, 0, 1.),
                (2, 129, 1.),
                (2, 132, -2.),
            ],
        )
        .unwrap(),
        Bounds::equal_to(vec![0., 0., 1.]).unwrap(),
        Bounds::new(vec![0.; 133], vec![1.; 133]).unwrap(),
    )
    .unwrap();

    let ints = [0, 65, 129, 130, 131, 132];
    let r = solve_milp(&p, &ints, Settings::default(), 1).unwrap();
    assert_eq!(r.status, MilpStatus::Infeasible);
    assert_eq!(r.nodes, 0);
    p.set_row_bounds(Bounds::equal_to(vec![0.; 3]).unwrap())
        .unwrap();
    assert_eq!(
        solve_milp(&p, &ints, Settings::default(), 1)
            .unwrap()
            .status,
        MilpStatus::Optimal
    );
}

#[test]
fn wide_parity_cycles_close_before_the_first_lp() {
    // Each edge equates its endpoints modulo two. Changing one RHS
    // reverses just that relation, contradicting the path around the ring.
    let n = 1024;
    let entries = (0..n).flat_map(|i| [(i, i, 3.), (i, (i + 1) % n, 3.), (i, n + i, -6.)]);

    let mut rhs = vec![0.; n];
    rhs[0] = 3.;
    let mut p = Problem::minimize(
        vec![0.; 2 * n],
        Csr::from_triplets(n, 2 * n, entries).unwrap(),
        Bounds::equal_to(rhs.clone()).unwrap(),
        Bounds::new(vec![0.; 2 * n], vec![1.; 2 * n]).unwrap(),
    )
    .unwrap();

    let ids = (0..2 * n).collect::<Vec<_>>();
    let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Infeasible);
    assert_eq!(result.nodes, 0);

    rhs[0] = 0.;
    p.set_row_bounds(Bounds::equal_to(rhs).unwrap()).unwrap();
    let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().violation, 0.);
}

#[test]
fn disjunctions_and_negative_row_rounding_keep_all_valid_values() {
    let p = Problem::maximize(
        vec![1., 0.],
        Csr::from_triplets(2, 2, [(0, 0, 0.25), (0, 1, -1.), (1, 0, 6.)]).unwrap(),
        Bounds::new(vec![0., -55.], vec![0., -7.]).unwrap(),
        Bounds::new(vec![-12., -3.], vec![8., 2.]).unwrap(),
    )
    .unwrap();
    let r = solve_milp(&p, &[0, 1], Settings::default(), 3).unwrap();
    assert_eq!(r.status, MilpStatus::Optimal);
    assert_eq!(r.incumbent.unwrap().x, [-4., -1.]);
}

#[test]
fn opposing_row_scales_keep_the_same_integer_optimum() {
    for k in [-60, 0, 60] {
        let a = 2_f64.powi(k);
        let p = Problem::maximize(
            vec![2., 3.],
            Csr::from_triplets(
                2,
                2,
                [(0, 0, a), (0, 1, a), (1, 0, -2. / a), (1, 1, 1. / a)],
            )
            .unwrap(),
            Bounds::at_most(vec![a, 2. / a]).unwrap(),
            Bounds::new(vec![0., 0.], vec![1., 1.]).unwrap(),
        )
        .unwrap()
        .with_offset(7.)
        .unwrap();
        let r = solve_milp(&p, &[0, 1], Settings::default(), 4).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().objective, 10.);
    }
}

#[test]
fn weighted_capacity_pairs_match_exhaustive_search() {
    for seed in 1..60 {
        let mut entries = vec![(0, 0, 1.), (1, 1, 1.)];

        for j in 0..9 {
            entries.push((0, j + 2, ((seed * j + 2 * j * j) % 17) as f64));
            entries.push((1, j + 2, ((seed * seed + j * j + 1) % 13) as f64));
        }
        let a = Csr::from_triplets(2, 11, entries).unwrap();
        let mut costs = vec![0.; 11];
        costs[0] = 2.;
        costs[1] = 3.;
        let mut hi = vec![1.; 11];
        hi[..2].fill(f64::INFINITY);
        let p = Problem::minimize(
            costs,
            a,
            Bounds::equal_to(vec![29., 17.]).unwrap(),
            Bounds::new(vec![0.; 11], hi).unwrap(),
        )
        .unwrap();

        let mut best = f64::INFINITY;

        for mask in 0..512 {
            let mut x = [0.; 11];

            for j in 0..9 {
                x[j + 2] = ((mask >> j) & 1) as f64;
            }
            x[0] = 29. - p.constraints().row_dot(0, &x);
            x[1] = 17. - p.constraints().row_dot(1, &x);

            if x[0] >= 0. && x[1] >= 0. {
                best = best.min(p.objective_value(&x));
            }
        }

        let r = solve_milp(&p, &[2, 3, 4, 5, 6, 7, 8, 9, 10], Settings::default(), 1).unwrap();
        assert_eq!(r.nodes, 0);
        assert_eq!(r.status, MilpStatus::Optimal);
        assert_eq!(r.incumbent.unwrap().objective, best);
    }
}

#[test]
fn signed_integer_rows_preserve_the_enumerated_optimum_and_bound() {
    let mut state = 501u64;
    let mut sample = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) % 9) as f64 - 4.
    };

    for seed in 0..200 {
        let cost = (0..4).map(|_| sample()).collect::<Vec<_>>();
        let entries = (0..12)
            .map(|k| (k / 4, k % 4, sample() * if k < 4 { 1. } else { 2. }))
            .collect::<Vec<_>>();

        let rhs = sample();
        let rows = Bounds::new(
            vec![rhs, sample() - 4.5, -5.5],
            vec![rhs, sample() + 4.5, 5.5],
        )
        .unwrap();

        let p = Problem::minimize(
            cost,
            Csr::from_triplets(3, 4, entries).unwrap(),
            rows,
            Bounds::new(vec![-1.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();

        let mut optimum = f64::INFINITY;

        for mut choice in 0..81 {
            let x = [(); 4].map(|()| {
                let digit = choice % 3;
                choice /= 3;
                digit as f64 - 1.
            });

            if (0..3).all(|i| {
                let v = p.constraints().row_dot(i, &x);
                v >= p.row_bounds().lower()[i] && v <= p.row_bounds().upper()[i]
            }) {
                optimum = optimum.min(p.objective_value(&x));
            }
        }

        for limit in [1, 200] {
            let r = solve_milp(&p, &[0, 1, 2, 3], Settings::default(), limit).unwrap();
            assert!(
                r.best_bound.is_none_or(|b| b <= optimum + 1e-7),
                "{seed}: {r:?}"
            );
            assert!(
                r.incumbent
                    .as_ref()
                    .is_none_or(|pt| pt.objective >= optimum)
            );

            match r.status {
                MilpStatus::Optimal => assert_eq!(r.incumbent.unwrap().objective, optimum),
                MilpStatus::Infeasible => assert!(optimum.is_infinite()),
                MilpStatus::NodeLimit if limit == 1 => {}
                _ => panic!("case {seed}: {r:?}"),
            }
        }
    }
}

#[test]
fn one_sided_prices_do_not_discard_a_finite_bound() {
    // Seed 54 of the scaling sweep has a tiny positive multiplier on an upper row.
    let a = [
        [-3, -6, 0, 7, 6, -2, -5, 2, -2],
        [1, -3, -1, 1, 2, 1, 5, 0, 0],
        [-1, -5, 1, 7, -6, -2, -5, 4, -2],
        [5, -1, 0, -2, -6, -2, 3, 1, -2],
    ];
    let entries = a.iter().enumerate().flat_map(|(i, row)| {
        row.iter()
            .enumerate()
            .map(move |(j, &v)| (i, j, f64::from(v)))
    });

    let mut lower = vec![f64::NEG_INFINITY; 4];
    lower[0] = -1.;
    let p = Problem::minimize(
        vec![-1., -3., -2., 4., -3., -9., 3., 14., 1.],
        Csr::from_triplets(4, 9, entries).unwrap(),
        Bounds::new(lower, vec![-1., 11., -10., -4.]).unwrap(),
        Bounds::new(vec![0.; 9], vec![1.; 9]).unwrap(),
    )
    .unwrap();
    let r = solve_milp(&p, &[0, 1, 2, 3, 4, 5, 6, 7, 8], Settings::default(), 2048).unwrap();
    assert_eq!(r.status, MilpStatus::Optimal);
    assert_eq!(r.incumbent.unwrap().objective, -14.);
    assert!(r.gap.unwrap() < 1e-8);
}

#[test]
fn mandatory_integer_cost_is_signed_in_the_reported_root_bound() {
    // At least one supplier must open. The LP can pay for a tenth of
    // one supplier, and the continuous demand has its own cost.
    for sign in [1., -1.] {
        let build = if sign == 1. {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let p = build(
            vec![sign * 7., sign * 8., sign * 0.25],
            Csr::from_triplets(2, 3, [(0, 0, 10.), (0, 1, 10.), (0, 2, -1.), (1, 2, 1.)]).unwrap(),
            Bounds::at_least(vec![0., 1.]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        let limited = solve_milp(&p, &[0, 1], Settings::default(), 1).unwrap();
        assert!((7.24999..=7.25).contains(&(sign * limited.best_bound.unwrap())));
        let hinted =
            solve_milp_with_hint(&p, &[0, 1], Settings::default(), 1, Some(&[1., 0., 1.])).unwrap();
        assert_eq!(hinted.status, MilpStatus::Optimal);
        assert_eq!(hinted.incumbent.unwrap().objective, sign * 7.25);
    }
}

#[test]
fn excluding_the_zero_cost_face_only_raises_the_integer_bound() {
    // With z=0 both x+y=1 and x=y are required. Both values of a
    // binary x fail, but the continuous relaxation admits (1/2,1/2,0).
    for sign in [1., -1.] {
        let build = if sign == 1. {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let p = build(
            vec![0., 0., sign * 0.25],
            Csr::from_triplets(
                4,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 0, -1.),
                    (1, 1, -1.),
                    (1, 2, 1.),
                    (2, 0, 1.),
                    (2, 1, -1.),
                    (2, 2, 1.),
                    (3, 0, -1.),
                    (3, 1, 1.),
                    (3, 2, 1.),
                ],
            )
            .unwrap(),
            Bounds::at_least(vec![1., -1., 0., 0.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();
        let limited = solve_milp(&p, &[0, 1, 2], Settings::default(), 1).unwrap();
        assert_eq!(limited.best_bound, Some(sign * 0.25));
        let solved = solve_milp(&p, &[0, 1, 2], Settings::default(), 100).unwrap();
        assert_eq!(solved.status, MilpStatus::Optimal);
        assert_eq!(solved.incumbent.unwrap().objective, sign * 0.25);
        let mixed = solve_milp(&p, &[2, 2, 2], Settings::default(), 100).unwrap();
        assert_eq!(mixed.status, MilpStatus::Optimal);
        assert_eq!(mixed.incumbent.unwrap().objective, 0.);
    }
}

#[test]
fn crossover_seeds_a_fractional_root_without_fixing_its_children() {
    // With z=0 the three equalities force all three coordinates to 1/2.
    // A paid switch permits the zero vector on the other coordinates.
    let p = Problem::minimize(
        vec![0., 0., 0., 1.],
        Csr::from_triplets(
            6,
            4,
            [
                (0, 0, 1.),
                (0, 1, 1.),
                (0, 3, 1.),
                (1, 1, 1.),
                (1, 2, 1.),
                (1, 3, 1.),
                (2, 2, 1.),
                (2, 0, 1.),
                (2, 3, 1.),
                (3, 0, 1.),
                (3, 1, 1.),
                (3, 3, -1.),
                (4, 1, 1.),
                (4, 2, 1.),
                (4, 3, -1.),
                (5, 2, 1.),
                (5, 0, 1.),
                (5, 3, -1.),
            ],
        )
        .unwrap(),
        Bounds::new(
            vec![1., 1., 1., -1., -1., -1.],
            vec![3., 3., 3., 1., 1., 1.],
        )
        .unwrap(),
        Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
    )
    .unwrap();

    let solve = |model: &Problem, limit| {
        solve_milp(model, &[0, 1, 2, 3], Settings::default(), limit).unwrap()
    };
    let root = solve(&p, 1);
    assert_eq!(root.status, MilpStatus::Optimal);
    assert_eq!(root.iterations, 0);
    assert_eq!(root.best_bound, Some(1.));
    assert_eq!(root.gap, Some(0.));
    let point = root.incumbent.unwrap();
    assert_eq!(point.x[3], 1.);
    assert_eq!(point.objective, 1.);
    assert_eq!(point.violation, 0.);

    // Price the other coordinates, so flipping the switch alone no
    // longer settles the integer objective.
    let mut priced = p;
    priced.set_objective(vec![1., 1., 1., 5.]).unwrap();
    let first = solve(&priced, 1);
    assert_eq!(first.status, MilpStatus::NodeLimit, "{first:?}");
    assert_eq!(first.nodes, 1);
    assert!(first.best_bound.unwrap() < 5., "{first:?}");
    let full = solve(&priced, 100);
    assert_eq!(full.status, MilpStatus::Optimal);
    assert_eq!(full.incumbent.unwrap().x, [0., 0., 0., 1.]);
}

fn binary_totals(distinct: bool) -> Problem {
    // The five extra rows repeat box bounds when testing the branch path.
    // Otherwise the constraints only use x0 + x1 and x2 + ... + x5.
    let (rows, cap) = if distinct { (5, 1.) } else { (0, 0.) };
    Problem::minimize(
        vec![0.; 6],
        Csr::from_triplets(
            7,
            6,
            (0..6)
                .map(|j| (0, j, 1.))
                .chain([(1, 0, 1.), (1, 1, 1.)])
                .chain((0..rows).map(|j| (2 + j, j, 1.))),
        )
        .unwrap(),
        Bounds::new(
            vec![3., 1., 0., 0., 0., 0., 0.],
            vec![3., 2., cap, cap, cap, cap, cap],
        )
        .unwrap(),
        Bounds::new(vec![0.; 6], vec![1.; 6]).unwrap(),
    )
    .unwrap()
    .with_offset(-7.)
    .unwrap()
}

#[test]
fn an_interrupted_root_can_give_a_point_without_settling_its_bound() {
    // x - y <= 1.25, x integral. The first pivot rounds to (1,0).
    // Optimizing the continuous purchase y later makes (2,0.75) cheaper.
    let p = Problem::minimize(
        vec![-3., 1.],
        Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, -2.)]).unwrap(),
        Bounds::at_most(vec![2.5]).unwrap(),
        Bounds::new(vec![0.; 2], vec![2., 3.]).unwrap(),
    )
    .unwrap();

    let solve = |iteration_limit| {
        solve_milp(
            &p,
            &[0],
            Settings {
                iteration_limit,
                tolerance: 1e-8,
                ..Settings::default()
            },
            100,
        )
        .unwrap()
    };
    let limited = solve(1);
    assert_eq!(limited.status, MilpStatus::IterationLimit);
    assert_eq!(limited.iterations, 1);
    let point = limited.incumbent.unwrap();
    assert_eq!(point.x, [1., 0.]);
    assert_eq!(point.objective, -3.);
    assert_eq!(point.violation, 0.);
    let full = solve(100);
    assert_eq!(full.status, MilpStatus::Optimal);
    let best = full.incumbent.unwrap();
    assert_eq!(best.objective, -5.25);
    assert!(limited.best_bound.unwrap() <= best.objective);
}

#[test]
fn aggregate_identical_integer_columns_before_branching() {
    let p = binary_totals(false);
    let root = solve_milp(&p, &[0, 1, 2, 3, 4, 5], Settings::default(), 1).unwrap();
    assert_eq!(root.status, MilpStatus::Optimal);
    assert!(root.nodes <= 1);
    assert_eq!(root.best_bound, Some(-7.));
    let point = root.incumbent.unwrap();
    assert_eq!(point.violation, 0.);
    assert_eq!(point.objective, -7.);
    assert_eq!(point.x.iter().sum::<f64>(), 3.);
    assert!(point.x[0] + point.x[1] >= 1.);
}

#[test]
fn feasibility_projection_charges_sweeps_and_keeps_branch_bounds() {
    // The midpoint satisfies all rows. Fixing the last bit to one leaves
    // 2/5 on the first five bits, violating x0 + x1 >= 1.
    let p = binary_totals(true);

    let solve = |nodes, iteration_limit| {
        solve_milp(
            &p,
            &[0, 1, 2, 3, 4, 5],
            Settings {
                iteration_limit,
                ..Settings::default()
            },
            nodes,
        )
        .unwrap()
    };
    let root = solve(1, 100);
    assert_eq!((root.status, root.iterations), (MilpStatus::NodeLimit, 0));
    let child = solve(2, 100);
    assert_eq!((child.status, child.nodes), (MilpStatus::Optimal, 2));
    assert!(child.iterations > 1 && child.iterations <= 32);
    assert_eq!(child.best_bound, Some(-7.));

    for budget in 1..=5 {
        let limited = solve(2, budget);
        assert!(limited.iterations <= budget);
        assert!(matches!(
            limited.status,
            MilpStatus::IterationLimit | MilpStatus::NodeLimit
        ));
    }

    let point = child.incumbent.unwrap();
    assert_eq!(point.x[5], 1.);
    assert_eq!(point.objective, -7.);
    assert_eq!(point.x.iter().sum::<f64>(), 3.);
    assert!(point.x[0] + point.x[1] >= 1.);
}

#[test]
fn constant_objective_search_matches_binary_enumeration() {
    let mut seed = 143_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % 6) as usize
    };

    let mut feasible = 0;

    for trial in 0..256 {
        let mut rows = vec![];
        let mut lower = vec![];
        let mut upper = vec![];

        for i in 0..8 {
            let j = next();
            let k = (j + 1 + next() % 5) % 6;
            rows.extend([(i, j, 1.), (i, k, 1.)]);

            let kind = next();
            lower.push(if kind == 0 { 0. } else { 1. });
            upper.push(if kind == 1 { 2. } else { 1. });
        }

        let p = Problem::maximize(
            vec![0.; 6],
            Csr::from_triplets(8, 6, rows).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; 6], vec![1.; 6]).unwrap(),
        )
        .unwrap();

        let valid = |x: &[f64]| {
            (0..8).all(|i| {
                let v = p.constraints().row_dot(i, x);
                (p.row_bounds().lower()[i]..=p.row_bounds().upper()[i]).contains(&v)
            })
        };

        let possible =
            (0..64).any(|m| valid(&std::array::from_fn::<_, 6, _>(|j| f64::from((m >> j) & 1))));

        let r = solve_milp(&p, &[0, 1, 2, 3, 4, 5], Settings::default(), 200).unwrap();

        if possible {
            feasible += 1;
            assert_eq!(r.status, MilpStatus::Optimal, "{trial}");
            let x = r.incumbent.unwrap().x;
            assert!(valid(&x) && x.iter().all(|&v| v == 0. || v == 1.));
        } else {
            assert_eq!(r.status, MilpStatus::Infeasible, "{trial}");
            assert!(r.incumbent.is_none());
        }
    }
    assert!((1..256).contains(&feasible));
}

#[test]
fn a_dive_can_supply_an_incumbent_before_the_lp_finishes() {
    let solve = |upper, iteration_limit| {
        let p = Problem::minimize(
            vec![1., 2., 3., 4., 5.],
            Csr::from_triplets(
                3,
                5,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 0, 1.),
                    (1, 3, -1.),
                    (2, 1, 1.),
                    (2, 4, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![2., 0., 0.], vec![2., 0., 0.]).unwrap(),
            Bounds::new(vec![0.; 5], vec![1., 1., 1., upper, upper]).unwrap(),
        )
        .unwrap();

        solve_milp(
            &p,
            &[0, 1, 2, 3, 4],
            Settings {
                iteration_limit,
                ..Settings::default()
            },
            100,
        )
        .unwrap()
    };
    let bounded = solve(2., 1);
    assert_eq!(bounded.status, MilpStatus::Optimal);
    assert_eq!((bounded.nodes, bounded.iterations), (0, 0));
    assert_eq!(bounded.incumbent.unwrap().objective, 8.);

    // Wide domains on the duplicate columns leave the equality
    // constraints unchanged and exercise the dive before the LP ends.
    let limited = solve(1024., 1);
    assert_eq!(limited.status, MilpStatus::IterationLimit);
    assert_eq!(limited.iterations, 1);
    assert_eq!(limited.best_bound, Some(2.));
    assert_eq!(limited.incumbent.unwrap().x, [1., 1., 0., 1., 1.]);
    assert!(limited.first_incumbent_time.unwrap() <= limited.solve_time);
    let full = solve(1024., 100);
    assert_eq!(full.status, MilpStatus::Optimal);
    assert_eq!(full.incumbent.unwrap().objective, 8.);
}

#[test]
fn signed_unit_dives_never_exclude_a_better_integer_point() {
    let mut seed = 873_u64;
    let mut sample = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i32 & 7
    };

    let mut improved = 0;

    for trial in 0..256 {
        // Either buy the linked pair, or select two independent bits.
        let mut rows = vec![[1.; 6], [1., 1., -1., 0., 0., 0.]];
        let mut rhs = vec![2., 0.];

        for _ in 0..3 {
            rows.push(std::array::from_fn(|_| f64::from(sample() % 3 - 1)));
            rhs.push(f64::from(sample() % 4 - 1));
        }

        let cost = (0..6).map(|_| f64::from(sample() - 3)).collect();
        let make = if trial % 2 == 0 {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let p = make(
            cost,
            Csr::from_triplets(
                5,
                6,
                rows.iter()
                    .enumerate()
                    .flat_map(|(i, row)| row.iter().enumerate().map(move |(j, &v)| (i, j, v))),
            )
            .unwrap(),
            Bounds::new(vec![2., 0., -3., -3., -3.], rhs.clone()).unwrap(),
            Bounds::new(vec![0.; 6], vec![1.; 6]).unwrap(),
        )
        .unwrap();
        let sign = p.sense().sign();
        let mut best = f64::INFINITY;

        for mask in 0_u32..64 {
            if mask.count_ones() != 2 {
                continue;
            }

            let x = std::array::from_fn::<_, 6, _>(|j| f64::from((mask >> j) & 1));

            if x[0] + x[1] == x[2]
                && rows
                    .iter()
                    .zip(&rhs)
                    .all(|(row, &h)| row.iter().zip(x).map(|(a, b)| a * b).sum::<f64>() <= h)
            {
                best = best.min(sign * p.objective_value(&x));
            }
        }

        let solve = |iteration_limit| {
            solve_milp(
                &p,
                &[0, 1, 2, 3, 4, 5],
                Settings {
                    iteration_limit,
                    ..Settings::default()
                },
                200,
            )
            .unwrap()
        };
        let early = solve(1);

        if let Some(point) = early.incumbent {
            assert!(sign * point.objective >= best && point.violation == 0.);

            if sign * point.objective > best {
                improved += 1;
            }
        }

        let r = solve(1000);

        if best.is_finite() {
            assert_eq!(r.status, MilpStatus::Optimal, "{trial}");
            assert_eq!(sign * r.incumbent.unwrap().objective, best, "{trial}");
        } else {
            assert_eq!(r.status, MilpStatus::Infeasible, "{trial}");
            assert!(r.incumbent.is_none());
        }
    }
    assert!(improved > 0);
}

#[test]
fn roster_exchanges_preserve_cover_and_recheck_private_constraints() {
    // Two of three workers cover each day. The dive fills the first two
    // workers every day. Each third shift incurs one unit of overtime.
    for locked in [false, true] {
        let mut entries = vec![];
        let mut lo = vec![2.; 3];
        let mut hi = lo.clone();

        for w in 0..3 {
            for d in 0..3 {
                let j = 3 * w + d;
                entries.extend([(d, j, 1.), (3 + j, j, 1.), (12 + w, j, 1.)]);
                lo.push(f64::NEG_INFINITY);
                hi.push(1.);
            }
        }
        for w in 0..3 {
            entries.push((12 + w, 9 + w, -1.));
            lo.push(f64::NEG_INFINITY);
            hi.push(2.);
        }
        if locked {
            // The surrogate ignores this row. No exchange is feasible.
            entries.extend([(15, 6, 1.), (15, 7, 1.), (15, 8, 1.)]);
            lo.push(f64::NEG_INFINITY);
            hi.push(0.);
        }

        // A repeated row still requires only one overtime payment.
        let i = lo.len();
        entries.extend([(i, 0, 1.), (i, 1, 1.), (i, 2, 1.), (i, 9, -1.)]);
        lo.push(f64::NEG_INFINITY);
        hi.push(2.);

        let mut c = vec![0.; 9];
        c.extend([1.; 3]);
        let p = Problem::minimize(
            c,
            Csr::from_triplets(lo.len(), 12, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 12], vec![1.; 12]).unwrap(),
        )
        .unwrap()
        .with_offset(7.)
        .unwrap();

        let result = solve_milp(
            &p,
            &(0..12).collect::<Vec<_>>(),
            Settings {
                iteration_limit: 1,
                ..Settings::default()
            },
            1,
        )
        .unwrap();
        let point = result.incumbent.unwrap();
        assert_eq!(point.objective, if locked { 9. } else { 7. });
        assert_eq!(point.violation, 0.);

        for d in 0..3 {
            assert_eq!(point.x[d] + point.x[3 + d] + point.x[6 + d], 2.);
        }
    }
}

#[test]
fn pricing_requires_proof_that_adjacent_intervals_cannot_split() {
    // Two workers are needed on both of the first two days. Each maximal
    // two-day run costs three. Without a join row the two free singletons
    // can be used instead and that cost cannot be assumed.
    for (join, triangle, expected) in [(true, false, 6.), (false, false, 0.), (true, true, 1.)] {
        // With three workers, the free plans are a full run or each
        // worker's own singleton. A half mix covers two workers daily.
        // The six shifts cannot be a sum of three odd counts, so at
        // least one unit must be paid. Two full runs and one rest attain it.
        let workers = if triangle { 3 } else { 2 };

        let mut lo = vec![2., 2., if triangle { 2. } else { 0. }];
        let mut hi = lo.clone();
        let mut entries = vec![];

        let mut costs = vec![0.; 3 * workers];

        for j in 0..3 * workers {
            entries.extend([(j % 3, j, 1.), (3 + j, j, 1.)]);
            lo.push(f64::NEG_INFINITY);
            hi.push(1.);
        }

        for w in 0..workers {
            for rest in [false, true] {
                let mut runs = vec![];

                for start in 0..3 {
                    for end in start + 1..=3 {
                        runs.push((start, end, costs.len()));
                        costs.push(if triangle {
                            if rest {
                                f64::from(end - start == 3)
                            } else {
                                f64::from(end - start != 3 && !(start == w && end == w + 1))
                            }
                        } else if !rest && start == 0 && end == 2 {
                            3.
                        } else {
                            0.
                        });
                    }
                }
                for d in 0..3 {
                    let i = lo.len();
                    entries.push((i, w * 3 + d, 1.));

                    for &(s, e, j) in &runs {
                        if s <= d && d < e {
                            entries.push((i, j, if rest { 1. } else { -1. }));
                        }
                    }

                    lo.push(f64::from(rest));
                    hi.push(f64::from(rest));

                    if d > 0 && (join || rest || d != 1) {
                        for &(s, e, j) in &runs {
                            if s == d || e == d {
                                entries.push((lo.len(), j, 1.));
                            }
                        }
                        lo.push(f64::NEG_INFINITY);
                        hi.push(1.);
                    }
                }
            }
        }

        let n = costs.len();
        let p = Problem::minimize(
            costs,
            Csr::from_triplets(lo.len(), n, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap();

        let result = solve_milp(
            &p,
            &(0..n).collect::<Vec<_>>(),
            Settings {
                iteration_limit: 1,
                ..Settings::default()
            },
            1,
        )
        .unwrap();
        assert_eq!(result.best_bound, Some(expected));

        if join {
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(result.incumbent.unwrap().objective, expected);
            assert_eq!(result.iterations, 0);
        }
    }
}

#[test]
fn partition_pricing_closes_a_fractional_triangle_at_the_root() {
    // Three free pairs admit the fractional half solution. A partition
    // must pay for at least one singleton.
    let p = Problem::minimize(
        vec![0., 0., 0., 2., 1., 3.],
        Csr::from_triplets(
            3,
            6,
            [
                (0, 0, 1.),
                (1, 0, 1.),
                (0, 1, 1.),
                (2, 1, 1.),
                (1, 2, 1.),
                (2, 2, 1.),
                (0, 3, 1.),
                (1, 4, 1.),
                (2, 5, 1.),
            ],
        )
        .unwrap(),
        Bounds::equal_to(vec![1.; 3]).unwrap(),
        Bounds::new(vec![0.; 6], vec![1.; 6]).unwrap(),
    )
    .unwrap();
    let result = solve_milp(&p, &[0, 1, 2, 3, 4, 5], Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.nodes, 1);
    assert_eq!(result.best_bound, Some(1.));
    assert_eq!(result.incumbent.unwrap().objective, 1.);
}

#[test]
fn interval_partition_is_an_incumbent_even_when_the_lp_stops_early() {
    // Two adjacent pairs cost 7. Interleaved pairs cost 2 and are
    // invisible to a shortest path over row boundaries.
    let p = Problem::minimize(
        vec![4., 3., 1., 1., 12.],
        Csr::from_triplets(
            4,
            5,
            [
                (0, 0, 1.),
                (1, 0, 1.),
                (2, 1, 1.),
                (3, 1, 1.),
                (0, 2, 1.),
                (2, 2, 1.),
                (1, 3, 1.),
                (3, 3, 1.),
                (0, 4, 1.),
                (1, 4, 1.),
                (2, 4, 1.),
                (3, 4, 1.),
            ],
        )
        .unwrap(),
        Bounds::equal_to(vec![1.; 4]).unwrap(),
        Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
    )
    .unwrap();

    let cols = [0, 1, 2, 3, 4];
    let limited = solve_milp(
        &p,
        &cols,
        Settings {
            iteration_limit: 1,
            ..Default::default()
        },
        10,
    )
    .unwrap();
    assert_eq!(limited.status, MilpStatus::IterationLimit);
    assert_eq!(limited.incumbent.unwrap().objective, 7.);
    assert!(limited.best_bound.unwrap() <= 2.);
    let result = solve_milp(&p, &cols, Settings::default(), 10).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().objective, 2.);
}

#[test]
fn large_partition_drops_redundant_rows_and_retains_branch_bounds() {
    // Repeat a fractional triangle, adding columns to supersets of
    // its rows. Those additional columns must all be zero.
    let m = 132;
    let n = m + 6;
    let mut entries = Vec::new();

    for i in 0..m {
        let k = i % 3;
        entries.extend([(i, k, 1.), (i, (k + 1) % 3, 1.), (i, k + 3, 1.)]);

        if i >= 3 {
            entries.push((i, i + 3, 1.));
        }
    }
    // Keep all columns incident while leaving cheap singleton alternatives.
    for i in 0..m {
        entries.push((i, n - 3 + i % 3, 1.));
    }

    let mut costs = vec![8.; n];
    costs[..6].copy_from_slice(&[0., 0., 0., 4., 2., 3.]);
    let p = Problem::minimize(
        costs,
        Csr::from_triplets(m, n, entries).unwrap(),
        Bounds::equal_to(vec![1.; m]).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap();
    let result = solve_milp(&p, &(0..n).collect::<Vec<_>>(), Settings::default(), 100).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    let point = result.incumbent.unwrap();
    assert_eq!(point.objective, 2.);
    assert!(point.x[6..].iter().all(|&x| x == 0.));
    assert_eq!(result.best_bound, Some(2.));
}

// Independent odd cycles need one paid singleton each. Repeat the
// equalities to exercise compression. The tiny objective offset keeps
// the fixed-point pricing shortcut from closing the model.
fn partition_cycles(size: usize) -> Problem {
    let groups = 9;
    let repeats = 5;
    let m = groups * size * repeats;
    let n = m + groups * size;
    let mut entries = Vec::new();

    let mut costs = vec![5.; n];

    for i in 0..m {
        let group = i / (repeats * size);
        let k = (i / repeats) % size;
        let base = group * 2 * size;
        costs[base..base + size].fill(0.);
        costs[base + size..base + 2 * size].fill(1.);
        entries.extend([
            (i, base + k, 1.),
            (i, base + (k + 1) % size, 1.),
            (i, base + k + size, 1.),
        ]);

        if i % repeats != 0 {
            entries.push((i, groups * 2 * size + i - 1 - i / repeats, 1.));
        }
    }

    Problem::minimize(
        costs,
        Csr::from_triplets(m, n, entries).unwrap(),
        Bounds::equal_to(vec![1.; m]).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap()
    .with_offset(1e-30)
    .unwrap()
}

#[test]
fn partition_cuts_close_nine_triangles_in_one_reoptimization() {
    let p = partition_cycles(3);
    let integers = (0..p.num_vars()).collect::<Vec<_>>();
    let solve = |budget| solve_milp(&p, &integers, Settings::default(), budget).unwrap();
    let root = solve(1);
    assert_eq!(root.status, MilpStatus::NodeLimit);
    // The fractional bound just below one now rounds to the first paid singleton.
    assert_eq!(root.best_bound, Some(1.));
    let interrupted = solve_milp(
        &p,
        &integers,
        Settings {
            iteration_limit: root.iterations + 1,
            ..Settings::default()
        },
        2,
    )
    .unwrap();
    assert_eq!(interrupted.status, MilpStatus::IterationLimit);
    assert_eq!(interrupted.iterations, root.iterations + 1);
    assert_eq!(interrupted.best_bound, Some(1.));

    let result = solve(2);
    assert_eq!(result.nodes, 2);
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().objective, 9.);
    assert_eq!(result.best_bound, Some(9.));
}

#[test]
fn five_row_cuts_close_independent_pentagons_before_branching() {
    let p = partition_cycles(5);
    let integers = (0..p.num_vars()).collect::<Vec<_>>();
    let result = solve_milp(&p, &integers, Settings::default(), 2).unwrap();
    assert_eq!(result.nodes, 2);
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().objective, 9.);
    assert_eq!(result.best_bound, Some(9.));
}

#[test]
fn partition_queue_keeps_all_sibling_bounds_through_the_depth_first_fallback() {
    // Seven-cycles survive both the three- and five-row cuts.
    let p = partition_cycles(7);
    let n = p.num_vars();
    let integers = (0..n).collect::<Vec<_>>();
    let mut previous = 0.;

    for budget in [1, 3, 31, 258, 10000] {
        let result = solve_milp(&p, &integers, Settings::default(), budget).unwrap();
        let bound = result.best_bound.unwrap();
        assert!(
            bound >= previous && bound <= 9.,
            "{budget} nodes, {previous} to {bound}"
        );
        previous = bound;
        assert_eq!(result.incumbent.unwrap().objective, 9.);

        if budget < 10000 {
            assert_eq!(result.status, MilpStatus::NodeLimit);
            assert_eq!(result.nodes, budget);
        } else {
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(bound, 9.);
        }
    }
}

#[test]
fn partition_with_side_constraints_matches_enumerated_cycle_covers() {
    // Seven edge columns and seven singletons on an odd cycle. Pad with
    // forced singletons so the wide partition path runs. Interleave a
    // weighted capacity row and a cardinality equality with the unit rows.
    let n = 136;
    let integers: Vec<_> = (0..n).collect();

    for seed in 0..12 {
        let mut entries = Vec::new();

        let mut costs = vec![0.; n];
        let mut lower = vec![1.; 131];
        let mut upper = lower.clone();
        let sign = if seed % 2 == 0 { 1. } else { -1. };
        let weight = |j: usize| ((seed * 17 + j * 5) % 9 + 1) as f64;
        let capacity = (5 + seed) as f64;
        lower[0] = f64::NEG_INFINITY;
        upper[0] = capacity;
        lower[8] = 4.;
        upper[8] = 4.;

        for i in 0..7 {
            entries.extend([
                (0, i, weight(i)),
                (1 + i, i, 1.),
                (1 + i, (i + 1) % 7, 1.),
                (1 + i, 7 + i, 1.),
                (8, i, 1.),
                (8, 7 + i, 1.),
            ]);
            costs[7 + i] = sign * (i + 1) as f64;
        }
        for j in 14..n {
            entries.push((j - 5, j, 1.));
        }

        let build = if sign > 0. {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let p = build(
            costs,
            Csr::from_triplets(131, n, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap()
        .with_offset(13.)
        .unwrap();

        let optimum = (0u32..128)
            .filter(|mask| mask.count_ones() == 3)
            .filter_map(|mask| {
                let chosen = |j: usize| mask & (1 << j) != 0;

                if (0..7).any(|i| chosen(i) && chosen((i + 1) % 7))
                    || (0..7).filter(|&j| chosen(j)).map(weight).sum::<f64>() > capacity
                {
                    return None;
                }

                (0..7)
                    .find(|&i| !chosen(i) && !chosen((i + 1) % 7))
                    .map(|i| (i + 1) as f64)
            })
            .min_by(f64::total_cmp);

        for budget in [1, 3, 128] {
            let result = solve_milp(&p, &integers, Settings::default(), budget).unwrap();

            if let Some(cost) = optimum {
                let expected = 13. + sign * cost;
                assert!(sign * (result.best_bound.unwrap() - expected) <= 1e-8);

                if result.status == MilpStatus::NodeLimit && budget < 128 {
                    continue;
                }
                assert_eq!(result.status, MilpStatus::Optimal, "seed {seed}");
                assert_eq!(result.incumbent.unwrap().objective, expected);
            } else if budget == 128 {
                assert_eq!(result.status, MilpStatus::Infeasible, "seed {seed}");
            }
        }
    }
}

#[test]
fn interrupted_root_certifies_only_the_rows_already_priced() {
    for (sign, build) in [
        (1., Problem::minimize as fn(_, _, _, _) -> _),
        (-1., Problem::maximize),
    ] {
        let solve = |cap| {
            let problem = build(
                vec![sign; 3],
                Csr::from_triplets(3, 3, (0..3).map(|j| (j, j, 0.5))).unwrap(),
                Bounds::at_least(vec![0.25; 3]).unwrap(),
                Bounds::new(vec![0.; 3], vec![1., cap, cap]).unwrap(),
            )
            .unwrap();

            solve_milp(
                &problem,
                &[0],
                Settings {
                    iteration_limit: 1,
                    ..Default::default()
                },
                1,
            )
            .unwrap()
        };

        // Unit capacities let cover pricing prove the optimum in presolve.
        let solved = solve(1.);
        assert_eq!(solved.status, MilpStatus::Optimal);
        assert_eq!((solved.nodes, solved.iterations), (0, 0));
        assert_eq!(solved.best_bound, Some(sign * 2.));
        let point = solved.incumbent.unwrap();
        assert_eq!(point.objective, sign * 2.);
        assert_eq!(point.x, [1., 0.5, 0.5]);

        // The larger continuous capacities keep this on the LP path.
        let stopped = solve(2.);
        assert_eq!(stopped.status, MilpStatus::IterationLimit);
        assert_eq!(stopped.best_bound, Some(sign * 0.5));
    }
}

#[test]
fn continuous_invoice_preserves_the_order_size_multiple() {
    // At most 2.5 lots fit. The total is a continuous variable, but
    // each whole lot adds exactly five to the invoice.
    for (sign, build) in [
        (1., Problem::maximize as fn(_, _, _, _) -> _),
        (-1., Problem::minimize),
    ] {
        let p = build(
            vec![0., 0., sign],
            Csr::from_triplets(2, 3, [(0, 0, 5.), (0, 2, -1.), (1, 0, 2.), (1, 1, 1.)]).unwrap(),
            Bounds::new(vec![0., f64::NEG_INFINITY], vec![0., 5.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![4., 1., 20.]).unwrap(),
        )
        .unwrap()
        .with_offset(-0.25)
        .unwrap();

        let answer =
            solve_milp_with_hint(&p, &[0], Settings::default(), 1, Some(&[2., 0., 10.])).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal, "{answer:?}");
        assert_eq!(answer.best_bound, Some(10. * sign - 0.25));
    }
}

#[test]
fn objective_cut_uses_cost_gcd_and_excludes_the_offset() {
    // A continuous slack prevents row rounding. The LP maximizes at
    // x=2.25, but the objective before the offset must be a multiple of 6.
    let p = Problem::maximize(
        vec![6., 0.],
        Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, 1.)]).unwrap(),
        Bounds::at_most(vec![4.5]).unwrap(),
        Bounds::new(vec![0., 0.], vec![4., 1.]).unwrap(),
    )
    .unwrap()
    .with_offset(-17.)
    .unwrap();
    let result = solve_milp(&p, &[0], Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.best_bound, Some(-5.));
    assert_eq!(result.incumbent.unwrap().objective, -5.);
}

#[test]
fn dyadic_prices_round_the_root_bound_before_adding_the_offset() {
    // The LP can buy 10/3 units. Integer purchases top out at three.
    for sign in [1., -1.] {
        let build = if sign == 1. {
            Problem::maximize
        } else {
            Problem::minimize
        };

        let p = build(
            vec![1.25 * sign; 2],
            Csr::from_triplets(2, 2, [(0, 0, 2.), (0, 1, 1.), (1, 0, 1.), (1, 1, 2.)]).unwrap(),
            Bounds::at_most(vec![5.; 2]).unwrap(),
            Bounds::new(vec![0.; 2], vec![3.; 2]).unwrap(),
        )
        .unwrap()
        .with_offset(-0.125)
        .unwrap();
        let result =
            solve_milp_with_hint(&p, &[0, 1], Settings::default(), 1, Some(&[2., 1.])).unwrap();

        let expected = 3.75 * sign - 0.125;
        assert_eq!(result.status, MilpStatus::Optimal, "{result:?}");
        assert_eq!(result.incumbent.unwrap().objective, expected);
        assert_eq!(result.best_bound, Some(expected));
    }
}

#[test]
fn the_open_siblings_share_the_price_grid_at_a_node_limit() {
    // The last two items earn the optimal profit of 48. After two nodes
    // the weakest LP still allows 62.4. All profits are multiples of six,
    // so the unfinished search can already exclude a profit above 60.
    for (sign, build) in [
        (1., Problem::minimize as fn(_, _, _, _) -> _),
        (-1., Problem::maximize),
    ] {
        let rows = [[9., 8., 10., 1.], [3., 8., 3., 1.]];
        let entries = rows
            .into_iter()
            .enumerate()
            .flat_map(|(i, row)| row.into_iter().enumerate().map(move |(j, v)| (i, j, v)));

        let p = build(
            [3., 10., 4., 4.].map(|v| -6. * sign * v).to_vec(),
            Csr::from_triplets(2, 4, entries).unwrap(),
            Bounds::at_most(vec![14., 7.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap()
        .with_offset(0.125)
        .unwrap();
        let capped = solve_milp(&p, &[0, 1, 2, 3], Settings::default(), 2).unwrap();
        let lower = sign * (capped.best_bound.unwrap() - 0.125);
        assert!((-60.0..=-48.0).contains(&lower), "{capped:?}");

        let full = solve_milp(&p, &[0, 1, 2, 3], Settings::default(), 64).unwrap();
        assert_eq!(full.status, MilpStatus::Optimal, "{full:?}");
        assert_eq!(full.best_bound, Some(0.125 - 48. * sign));
    }
}

#[test]
fn continuous_quantities_cannot_be_rounded_to_the_price_grid() {
    // At 1.25 per unit the continuous column can supply the last half.
    let p = Problem::maximize(
        vec![1.25; 2],
        Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
        Bounds::at_most(vec![2.5]).unwrap(),
        Bounds::new(vec![0.; 2], vec![3.; 2]).unwrap(),
    )
    .unwrap();
    let result = solve_milp(&p, &[0], Settings::default(), 8).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal, "{result:?}");
    assert_eq!(result.incumbent.unwrap().objective, 3.125);
    assert_eq!(result.best_bound, Some(3.125));
}

// The LP earns 5 at 5/3 jobs. Whole jobs earn multiples of 3 after
// buying the cheapest feasible overtime from the available shifts.
fn one_node_overtime(costs: &[f64], limits: &[f64]) {
    let n = costs.len();
    let mut hint = vec![0.; n];
    hint[0] = 1.;

    for (sign, build) in [
        (1., Problem::minimize as fn(_, _, _, _) -> _),
        (-1., Problem::maximize),
    ] {
        let row = (0..n).map(|j| (0, j, if j == 0 { 3. } else { -1. }));
        let p = build(
            costs.iter().map(|c| sign * c).collect(),
            Csr::from_triplets(1, n, row).unwrap(),
            Bounds::at_most(vec![5.]).unwrap(),
            Bounds::new(vec![0.; n], limits.to_vec()).unwrap(),
        )
        .unwrap()
        .with_offset(0.125)
        .unwrap();

        let result = solve_milp_with_hint(&p, &[0], Settings::default(), 1, Some(&hint)).unwrap();
        let optimum = 0.125 - 3. * sign;
        assert_eq!(result.status, MilpStatus::Optimal, "{result:?}");
        assert_eq!(result.incumbent.unwrap().objective, optimum);
        assert!((result.best_bound.unwrap() - optimum).abs() <= 1e-12);
    }
}

#[test]
fn continuous_overtime_has_an_integral_cheapest_endpoint_for_each_job_count() {
    one_node_overtime(&[-3., 6.], &[5., 10.]);
}

#[test]
fn a_global_price_bound_can_prove_the_last_allowed_node() {
    one_node_overtime(&[-3., 6., 9.], &[5., 4., 6.]);
}

#[test]
fn an_exactly_priced_slack_needs_no_finite_cap() {
    // At x + z = 2.5 the first row prices the unbounded overtime column at
    // its exact unit cost. The unpriced slack keeps the second row continuous.
    let p = Problem::minimize(
        vec![-2., -2., 1., 0.],
        Csr::from_triplets(
            2,
            4,
            [
                (0, 0, 1.),
                (0, 1, 1.),
                (0, 2, -1.),
                (1, 0, 2.),
                (1, 1, 2.),
                (1, 3, 1.),
            ],
        )
        .unwrap(),
        Bounds::at_most(vec![1., 5.]).unwrap(),
        Bounds::new(vec![0.; 4], vec![2., 2., f64::INFINITY, 2.]).unwrap(),
    )
    .unwrap();

    let result =
        solve_milp_with_hint(&p, &[0, 1], Settings::default(), 1, Some(&[2., 0., 1., 0.])).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal, "{result:?}");
    assert_eq!(result.best_bound, Some(-3.));
}

#[test]
fn rounding_counts_in_opposite_directions_covers_both_demands_at_the_root() {
    // The LP buys 4/3 units from each cheap supplier. Rounding both
    // down misses both demands. Buying one extra unit covers them.
    let p = Problem::minimize(
        vec![1., 1., 2., 3., 4., 2., 3., 4.],
        Csr::from_triplets(
            2,
            8,
            [
                (0, 0, 2.),
                (0, 1, 1.),
                (0, 2, 1.),
                (0, 3, 1.),
                (0, 4, 1.),
                (1, 0, 1.),
                (1, 1, 2.),
                (1, 5, 1.),
                (1, 6, 1.),
                (1, 7, 1.),
            ],
        )
        .unwrap(),
        Bounds::at_least(vec![4.; 2]).unwrap(),
        Bounds::new(vec![0.; 8], vec![3.; 8]).unwrap(),
    )
    .unwrap();

    let ids = (0..8).collect::<Vec<_>>();
    let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal, "{result:?}");
    assert!(result.first_incumbent_time.is_some());
    assert_eq!(result.best_bound, Some(3.));
    let point = result.incumbent.unwrap();
    assert_eq!(point.objective, 3.);
    assert_eq!(point.violation, 0.);
}

#[test]
fn an_unused_supplier_can_cover_the_shortfall_after_rounding() {
    // At most one whole unit fits from each of the two cheap suppliers.
    let entries = [(0, 0, 2.), (0, 3, 1.), (1, 1, 2.), (1, 4, 1.)]
        .into_iter()
        .chain((0..8).map(|j| (2, j, 1.)));

    let p = Problem::minimize(
        vec![1., 1., 2., 3., 4., 5., 6., 7.],
        Csr::from_triplets(3, 8, entries).unwrap(),
        Bounds::new(
            vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 3.],
            vec![3., 3., f64::INFINITY],
        )
        .unwrap(),
        Bounds::new(vec![0.; 8], vec![3.; 8]).unwrap(),
    )
    .unwrap();

    let ids = (0..8).collect::<Vec<_>>();
    let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::NodeLimit, "{result:?}");
    assert_eq!(result.best_bound, Some(3.));
    let point = result.incumbent.unwrap();
    assert_eq!(point.objective, 4.);
    assert_eq!(point.violation, 0.);
}

#[test]
fn root_rounding_can_swap_jobs_and_reprice_overtime_in_both_senses() {
    // At least one job must run. The LP takes (2/3, 1/3), but rounding to
    // (1, 0) costs two hours of overtime. Swapping the jobs avoids both.
    for (sign, build) in [
        (1., Problem::minimize as fn(_, _, _, _) -> _),
        (-1., Problem::maximize),
    ] {
        let p = build(
            vec![-21. * sign, -8. * sign, 8. * sign],
            Csr::from_triplets(
                2,
                3,
                [(0, 0, 11.), (0, 1, 5.), (0, 2, -1.), (1, 0, 1.), (1, 1, 1.)],
            )
            .unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY, 1.], vec![9., f64::INFINITY]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1., 1., f64::INFINITY]).unwrap(),
        )
        .unwrap()
        .with_offset(0.125)
        .unwrap();
        let result = solve_milp(&p, &[0, 1], Settings::default(), 1).unwrap();
        let point = result.incumbent.unwrap();
        assert_eq!(point.x, [0., 1., 0.]);
        assert_eq!(point.objective, 0.125 - 8. * sign);
        assert_eq!(point.violation, 0.);
    }
}

#[test]
fn fractional_overtime_endpoints_keep_the_continuous_bound() {
    for (load, coefficient, rhs, slack, floor) in [
        (2., 2., 1., 0., 0.),
        (2., 1., 1.5, 0., 0.),
        (1.5, 1., 1., 0., 0.),
        (2., 1., 1., 0.5, 0.),
        (2., 1., 2., 0., 0.5),
    ] {
        let mut row = vec![(0, 0, load), (0, 1, -coefficient)];

        if slack > 0. {
            row.push((0, 2, -1.));
        }

        let p = Problem::minimize(
            vec![-1., 1., 0.],
            Csr::from_triplets(1, 3, row).unwrap(),
            Bounds::at_most(vec![rhs]).unwrap(),
            Bounds::new(vec![0., floor, 0.], vec![1., 2., slack]).unwrap(),
        )
        .unwrap();

        for budget in [1, 100] {
            let result = solve_milp(&p, &[0], Settings::default(), budget).unwrap();
            assert!(result.best_bound.unwrap() <= -0.5 + 1e-12, "{result:?}");

            if budget == 100 {
                assert_eq!(result.status, MilpStatus::Optimal);
                assert_eq!(result.incumbent.unwrap().objective, -0.5);
            }
        }
    }
}

#[test]
fn root_cuts_prove_a_fixed_charge_node_with_fractional_capacities() {
    // Three arcs with capacity 10.5 meet a demand of 7.25 and cost 10, 11
    // and 12 to open. The relaxation opens the cheapest arc 0.69 for 6.9.
    // Rounding the demand row with each capacity substituted gives
    // y1 + y2 + y3 >= 1, which proves the optimum 10 without branching.
    let p = Problem::minimize(
        vec![0., 0., 0., 10., 11., 12.],
        Csr::from_triplets(
            4,
            6,
            (0..3).flat_map(|k| [(0, k, 1.), (k + 1, k, 1.), (k + 1, k + 3, -10.5)]),
        )
        .unwrap(),
        Bounds::new(
            vec![
                7.25,
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
            ],
            vec![7.25, 0., 0., 0.],
        )
        .unwrap(),
        Bounds::new(
            vec![0.; 6],
            vec![f64::INFINITY, f64::INFINITY, f64::INFINITY, 1., 1., 1.],
        )
        .unwrap(),
    )
    .unwrap();
    let result = solve_milp(&p, &[3, 4, 5], Settings::default(), 4).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert!((result.incumbent.unwrap().objective - 10.).abs() < 1e-9);
}

#[test]
fn a_failed_root_can_recover_in_original_units_within_both_limits() {
    // The last row forces x0 = x1 = x2 = 1. The first then forces x3 = 0.
    let p = Problem::minimize(
        vec![-2., 0., 3., -2.],
        Csr::from_triplets(
            3,
            4,
            [
                (0, 0, 1e5),
                (0, 1, -1e5),
                (0, 2, -3.),
                (0, 3, 2e-5),
                (1, 0, 2e-5),
                (1, 2, 3e-5),
                (1, 3, -1.),
                (2, 0, -1e5),
                (2, 1, -3.),
                (2, 2, -3.),
            ],
        )
        .unwrap(),
        Bounds::at_most(vec![-3., 5e-5, -100006.]).unwrap(),
        Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
    )
    .unwrap();

    let run = |nodes, iteration_limit| {
        solve_milp(
            &p,
            &[0, 1],
            Settings {
                tolerance: 1e-8,
                iteration_limit,
                ..Settings::default()
            },
            nodes,
        )
        .unwrap()
    };
    let first = run(1, 100);
    assert_eq!(first.status, MilpStatus::NodeLimit);
    let limited = run(2, first.iterations + 1);
    assert_eq!(limited.status, MilpStatus::IterationLimit);
    assert_eq!(limited.iterations, first.iterations + 1);
    let result = run(2, 100);
    assert_eq!(result.status, MilpStatus::Optimal);
    let point = result.incumbent.unwrap();
    assert_eq!(point.x, [1., 1., 1., 0.]);
    assert_eq!(point.objective, 1.);
}

#[test]
fn composite_moduli_exclude_integer_boxes_before_the_first_lp() {
    // 5x + 12(y-z) = 7 implies x = -1 mod 12.
    for (lower, expected) in [(0., MilpStatus::Infeasible), (-1., MilpStatus::Optimal)] {
        let p = Problem::minimize(
            vec![1., 0., 0.],
            Csr::from_triplets(1, 3, [(0, 0, 5.), (0, 1, 12.), (0, 2, -12.)]).unwrap(),
            Bounds::equal_to(vec![7.]).unwrap(),
            Bounds::new(vec![lower, 0., 0.], vec![10., 2., 2.]).unwrap(),
        )
        .unwrap();
        let answer = solve_milp(&p, &[0, 1, 2], Settings::default(), 1).unwrap();
        assert_eq!(answer.status, expected);

        if expected == MilpStatus::Infeasible {
            assert_eq!(answer.nodes, 0);
        } else {
            assert_eq!(answer.incumbent.unwrap().objective, -1.);
        }
    }
}

#[test]
fn disjoint_complemented_cliques_close_at_the_root() {
    // Every pair in each group satisfies 2x_i + 2x_j + t >= 3.
    // Since t <= 1, at most one binary per group can be zero.
    for size in [4, 5, 6, 8, 10, 12, 16, 20] {
        let n = 3 * size;
        let mut entries = Vec::new();
        let mut rows = 0;

        for i in 0..n {
            for j in i / size * size..i {
                entries.extend([(rows, i, 0.5), (rows, j, 0.5), (rows, n, 0.25)]);
                rows += 1;
            }
        }
        let mut costs = vec![1.; n + 1];
        costs[n] = 0.;
        let p = Problem::minimize(
            costs,
            Csr::from_triplets(rows, n + 1, entries).unwrap(),
            Bounds::at_least(vec![0.75; rows]).unwrap(),
            Bounds::new(vec![0.; n + 1], vec![1.; n + 1]).unwrap(),
        )
        .unwrap();

        let ids = (0..n).collect::<Vec<_>>();
        let result = solve_milp(&p, &ids, Settings::default(), 2).unwrap();

        assert_eq!(result.status, MilpStatus::Optimal, "size {size}");
        assert_eq!(result.best_bound, Some((n - 3) as f64));
        assert_eq!(result.incumbent.unwrap().objective, (n - 3) as f64);
    }
}

#[test]
fn scaled_continuous_endpoint_must_pass_the_original_row() {
    let scale = 2_f64.powi(50);
    let problem = |lower| {
        Problem::minimize(
            vec![-2., -1.],
            Csr::from_triplets(1, 2, [(0, 0, scale), (0, 1, 3. * scale)]).unwrap(),
            Bounds::new(vec![lower], vec![3. * scale]).unwrap(),
            Bounds::new(vec![0., 0.], vec![1., 2.]).unwrap(),
        )
        .unwrap()
    };

    let solve = |lower, ids: &[usize]| {
        solve_milp(
            &problem(lower),
            ids,
            Settings {
                tolerance: 1e-8,
                ..Settings::default()
            },
            100,
        )
        .unwrap()
    };

    for ids in [&[0][..], &[0, 0], &[0, 0, 0]] {
        let result = solve(f64::NEG_INFINITY, ids);
        assert_eq!(result.status, MilpStatus::Optimal, "{ids:?}");
        let point = result.incumbent.unwrap();
        assert_eq!(point.x, [1., 2. / 3.]);
    }

    // No binary64 y exactly satisfies 3y = 2. The adjacent float
    // satisfying the upper bound fails the lower bound by 0.125.
    let equality = solve(3. * scale, &[0]);
    assert_ne!(equality.status, MilpStatus::Optimal);
    assert_ne!(equality.status, MilpStatus::Infeasible);
    assert!(equality.incumbent.is_none_or(|point| point.x == [0., 1.]));
}

#[test]
fn signed_quotas_support_both_binary_and_continuous_prices() {
    let a = Csr::from_triplets(
        2,
        7,
        [
            (0, 0, 1.),
            (0, 1, -1.),
            (0, 2, 1.),
            (1, 3, 1.),
            (1, 4, 1.),
            (1, 5, -1.),
        ],
    )
    .unwrap();

    let rows = Bounds::new(vec![1., -1.], vec![2., 0.]).unwrap();
    let p = Problem::maximize(
        vec![-5., 2., -2., 4., 7., -3., 9.],
        a,
        rows,
        Bounds::new(vec![0.; 7], vec![1.; 7]).unwrap(),
    )
    .unwrap();
    let binary = solve_milp(&p, &[6, 5, 4, 3, 2, 1, 0], Settings::default(), 1).unwrap();
    assert_eq!(binary.status, MilpStatus::Optimal);
    assert_eq!(binary.best_bound, Some(11.));
    let mut solver = jkopt::Solver::new_auto(&p, Settings::default()).unwrap();
    let r = solver.solve();
    assert_eq!(r.status, jkopt::Status::Optimal);
    assert_eq!((r.objective, r.dual_objective), (11., 11.));
    assert_eq!(r.x, binary.incumbent.unwrap().x);
    assert_eq!(solver.solve().iterations, 0);

    solver
        .set_row_bounds(Bounds::equal_to(vec![0.5, 0.]).unwrap())
        .unwrap();
    let fractional = solver.solve();
    assert_eq!(fractional.status, jkopt::Status::Optimal);
    assert_eq!(fractional.objective, 12.);
}

#[test]
fn unconditional_rows_can_bound_both_sides_of_an_indicator() {
    let a = Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 0, 1.)]).unwrap();
    let rows = Bounds::new(vec![-10., f64::NEG_INFINITY], vec![10., f64::INFINITY]).unwrap();
    let vars = Bounds::new(vec![f64::NEG_INFINITY, 0.], vec![f64::INFINITY, 1.]).unwrap();
    let cap = Indicator {
        row: 1,
        column: 1,
        value: true,
        lower: -1.,
        upper: 1.,
    };

    for (reward, expected) in [(20., 21.), (2., 10.)] {
        let p = Problem::maximize(vec![1., reward], a.clone(), rows.clone(), vars.clone()).unwrap();
        let stopped = Settings {
            time_limit: Some(Duration::ZERO),
            ..Settings::default()
        };
        let limited = solve_milp_with_indicators(&p, &[1], &[cap], stopped, 100).unwrap();
        assert_eq!(limited.status, MilpStatus::TimeLimit);

        let result =
            solve_milp_with_indicators(&p, &[1], &[cap], Settings::default(), 100).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert!((result.incumbent.unwrap().objective - expected).abs() < 1e-10);
    }
}

#[test]
fn integer_weight_separation_preserves_the_small_terms() {
    // At either sign, x ≤ d(1 - z). Only z is discrete. The unit
    // coefficient must survive scaling even when 1 + d rounds to d.
    for d in [1e12, 1e20] {
        for sign in [1., -1.] {
            let rows = if sign > 0. {
                Bounds::at_most(vec![d])
            } else {
                Bounds::at_least(vec![-d])
            };

            let p = Problem::maximize(
                vec![1., 2.],
                Csr::from_triplets(1, 2, [(0, 0, sign), (0, 1, sign * d)]).unwrap(),
                rows.unwrap(),
                Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
            )
            .unwrap();
            let result = solve_milp(&p, &[1], Settings::default(), 10).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal, "d={d} sign={sign}");
            assert_eq!(result.incumbent.unwrap().x, [0., 1.]);
            assert_eq!(result.best_bound, Some(2.));
        }
    }
}

#[test]
fn opposite_terms_can_cancel_even_with_a_continuous_column() {
    // x + d|y-z| ≤ 0 forces x = 0 and y = z. Solving either row
    // without the first term would allow a spurious optimum of 6.
    for d in [1e12, 1e20] {
        let p = Problem::maximize(
            vec![1., 2., 3.],
            Csr::from_triplets(
                2,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, d),
                    (0, 2, -d),
                    (1, 0, 1.),
                    (1, 1, -d),
                    (1, 2, d),
                ],
            )
            .unwrap(),
            Bounds::at_most(vec![0.; 2]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();

        for ids in [&[0, 1, 2][..], &[0, 1]] {
            let result = solve_milp(&p, ids, Settings::default(), 10).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal, "d={d} ids={ids:?}");
            assert_eq!(result.incumbent.unwrap().x, [0., 1., 1.]);
            assert_eq!(result.best_bound, Some(5.));
        }
    }
}

#[test]
fn implied_fixed_switches_need_no_inactive_activity_bound() {
    for active in [false, true] {
        let z = f64::from(active);
        // z ≥ 1/2 or z ≤ 1/2, so the integer switch is fixed.
        let row = if active { -1. } else { 1. };
        let p = Problem::maximize(
            vec![1., 2.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, row)]).unwrap(),
            Bounds::at_most(vec![f64::INFINITY, 0.5 * row]).unwrap(),
            Bounds::new(vec![0.; 2], vec![f64::INFINITY, 1.]).unwrap(),
        )
        .unwrap();

        let gate = Indicator {
            row: 0,
            column: 1,
            value: active,
            lower: f64::NEG_INFINITY,
            upper: 1.,
        };
        let result =
            solve_milp_with_indicators(&p, &[1], &[gate], Settings::default(), 100).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.incumbent.unwrap().x, [1., z]);
    }
}

#[test]
fn indicator_uses_stronger_unconditional_bounds_even_when_box_is_finite() {
    // The box is much looser than the unconditional cap of 2.
    let p = Problem::maximize(
        vec![1., 2.],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 0, 1.)]).unwrap(),
        Bounds::at_most(vec![f64::INFINITY, 2.]).unwrap(),
        Bounds::new(vec![0.; 2], vec![1e16, 1.]).unwrap(),
    )
    .unwrap();

    let gate = Indicator {
        row: 0,
        column: 1,
        value: true,
        lower: f64::NEG_INFINITY,
        upper: 1.,
    };
    let result = solve_milp_with_indicators(&p, &[1], &[gate], Settings::default(), 100).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().x, [1., 1.]);
    assert_eq!(result.best_bound, Some(3.));
}

#[test]
fn indicator_keeps_the_active_rhs_when_big_m_rounds() {
    // A shared switch controls two rows. With z active the best x+y
    // is 4. Rounding M towards the wrong endpoint can return 6 or
    // reject the point even though both caps admit an exact solution.
    let d = 1e16;

    for active in [true, false] {
        for maximize in [true, false] {
            for enforce in [true, false] {
                let cost = if active == enforce { 4. * d } else { -4. * d };
                let sign = if maximize { 1. } else { -1. };
                let build = if maximize {
                    Problem::maximize
                } else {
                    Problem::minimize
                };

                let p = build(
                    vec![sign, sign, cost * sign],
                    Csr::from_triplets(2, 3, [(0, 0, 1.), (1, 1, -1.)]).unwrap(),
                    Bounds::free(2),
                    Bounds::new(vec![0.; 3], vec![d, d, 1.]).unwrap(),
                )
                .unwrap()
                .with_offset(if active == enforce { -cost * sign } else { 0. })
                .unwrap();

                let gates = [
                    Indicator {
                        row: 0,
                        column: 2,
                        value: active,
                        lower: f64::NEG_INFINITY,
                        upper: 1.,
                    },
                    Indicator {
                        row: 1,
                        column: 2,
                        value: active,
                        lower: -3.,
                        upper: f64::INFINITY,
                    },
                ];
                let result =
                    solve_milp_with_indicators(&p, &[2], &gates, Settings::default(), 100).unwrap();
                assert_eq!(result.status, MilpStatus::Optimal);
                let point = result.incumbent.unwrap();
                assert_eq!(point.violation, 0.);
                let z = f64::from(active == enforce);
                assert_eq!(point.x, if enforce { [1., 3., z] } else { [d, d, z] });
                assert_eq!(point.objective, sign * if enforce { 4. } else { 2. * d });
                assert!(result.gap.unwrap() <= 1e-14);
            }
        }
    }
}

// Every k columns must include a purchase, so exactly k-1 can be off.
fn complete_cover(n: usize, k: u32) -> Problem {
    let masks: Vec<_> = (0_u32..1 << n).filter(|v| v.count_ones() == k).collect();
    let rows = masks.len();
    let entries = masks.iter().enumerate().flat_map(|(i, mask)| {
        (0..n)
            .filter(move |&j| mask & (1 << j) != 0)
            .map(move |j| (i, j, 1.))
    });
    Problem::minimize(
        vec![1.; n],
        Csr::from_triplets(rows, n, entries).unwrap(),
        Bounds::new(vec![1.; rows], vec![f64::INFINITY; rows]).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap()
}

#[test]
fn bound_both_sides_of_a_tall_binary_cover_before_diving() {
    // The LP charges 24/4. Fixing two columns in either direction
    // raises the LP cost above seven in every branch.
    let p = complete_cover(24, 4);
    let ids = (0..24).collect::<Vec<_>>();
    let result = solve_milp(&p, &ids, Settings::default(), 7).unwrap();
    assert_eq!(result.status, MilpStatus::NodeLimit);
    assert_eq!(result.nodes, 7);
    let point = result.incumbent.unwrap();
    assert_eq!(point.violation, 0.);
    assert_eq!(point.objective, 21.);
    assert!(result.best_bound.unwrap() >= 8., "{:?}", result.best_bound);
}

#[test]
fn consecutive_integer_choices_recover_the_cover_and_original_hint() {
    let n = 12;
    let mut p = complete_cover(n, 4);
    let lo: Vec<_> = (0..n).map(|j| [-7., 2., 0., 11.][j % 4]).collect();
    let hi: Vec<_> = lo.iter().map(|x| x + 1.).collect();
    let rhs = (0..p.num_rows())
        .map(|i| 1. + p.constraints().row_dot(i, &lo))
        .collect();
    p.set_row_bounds(Bounds::new(rhs, vec![f64::INFINITY; p.num_rows()]).unwrap())
        .unwrap();
    p.set_var_bounds(Bounds::new(lo.clone(), hi.clone()).unwrap())
        .unwrap();
    let prices: Vec<_> = (1..=n).map(|i| i as f64).collect();
    let base: f64 = prices.iter().zip(&lo).map(|(c, x)| c * x).sum();
    p.set_objective(prices).unwrap();
    let p = p.with_offset(0.25 - base).unwrap();

    let ids = (0..n).rev().chain([3, 5]).collect::<Vec<_>>();
    let solve = |cap| solve_milp_with_hint(&p, &ids, Settings::default(), cap, Some(&hi)).unwrap();
    let stopped = solve(0);
    assert_eq!(stopped.status, MilpStatus::NodeLimit);
    assert_eq!(stopped.incumbent.unwrap().x, hi);

    let result = solve(1);
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!((result.nodes, result.iterations), (0, 0));
    assert_eq!(result.best_bound, Some(45.25));
    let point = result.incumbent.unwrap();
    assert_eq!((point.objective, point.violation), (45.25, 0.));
    assert_eq!(point.x[..9], hi[..9]);
    assert_eq!(point.x[9..], lo[9..]);
}

#[test]
fn small_weighted_cover_eliminates_subsets_missing_a_demand() {
    let mut p = complete_cover(16, 5);
    p.set_objective((1..=16).map(f64::from).collect()).unwrap();

    let ids = (0..16).rev().collect::<Vec<_>>();
    let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.nodes, 0);
    // Keep the twelve cheapest sets and omit the four most expensive.
    let point = result.incumbent.unwrap();
    assert_eq!(point.violation, 0.);
    assert_eq!(point.objective, 78.);
    assert_eq!(result.best_bound, Some(78.));
    assert_eq!(point.x[..12], [1.; 12]);
    assert_eq!(point.x[12..], [0.; 4]);
}

#[test]
fn the_cheapest_cover_can_mix_both_parts_of_a_large_subset_mask() {
    // All four-column rows require at least 18 purchases. The three
    // expensive columns straddle the split between packed and indexed bits.
    let mut p = complete_cover(21, 4);
    let mut prices = vec![1.; 21];

    for j in [0, 5, 20] {
        prices[j] = 2.;
    }
    p.set_objective(prices).unwrap();

    let ids = (0..21).collect::<Vec<_>>();
    let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.nodes, 0);
    let point = result.incumbent.unwrap();
    assert_eq!(point.violation, 0.);
    assert_eq!(point.objective, 18.);

    for (j, &v) in point.x.iter().enumerate() {
        assert_eq!(v, f64::from(![0, 5, 20].contains(&j)));
    }
}

#[test]
fn inventory_column_pricing_charges_the_work_and_preserves_the_original_cost() {
    // Two products share a production line on two dates. Making
    // both future orders early is cheaper but exceeds capacity.
    // Equal costs make independent price choices tie. Only one order
    // can move earlier. Each setup uses one slot.
    // For the larger demand the break price is halfway between
    // grid points. The rounding allowance no longer covers the gap.
    for (d, fee, lp) in [(5000., 1., 0), (32768., 4., 1)] {
        let expected = 5. * d + 3. * fee - 17.;
        let mut entries = Vec::new();

        for j in 0..4 {
            entries.push((j, j, -(d + 1.)));
            entries.push((j, j + 4, 1.));
            entries.push((j + 4, j + 4, 1.));
            entries.push((j + 4, 8 + j % 2, if j < 2 { -1. } else { 1. }));
            entries.push((8 + j / 2, j, 1.));
            entries.push((8 + j / 2, j + 4, 1.));
        }

        let p = Problem::minimize(
            vec![fee, fee, fee, fee, 0., 0., 4., 4., 1., 1.],
            Csr::from_triplets(10, 10, entries).unwrap(),
            Bounds::new(
                vec![
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    1.,
                    1.,
                    d,
                    d,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![0., 0., 0., 0., 1., 1., d, d, d + 4., d + 1.],
            )
            .unwrap(),
            Bounds::new(
                vec![0.; 10],
                vec![1., 1., 1., 1., d + 1., d + 1., d + 1., d + 1., d, d],
            )
            .unwrap(),
        )
        .unwrap()
        .with_offset(-17.)
        .unwrap();

        let ids = [0, 1, 2, 3];
        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.nodes, lp);

        if lp == 0 {
            assert_eq!(result.iterations, 0);
        } else {
            assert!(result.iterations > 2);
        }

        assert_eq!(result.best_bound, Some(expected));
        let point = result.incumbent.unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, expected);
        assert!(point.x[8..] == [0., d] || point.x[8..] == [d, 0.]);

        for limit in 0..result.iterations {
            let short = solve_milp(
                &p,
                &ids,
                Settings {
                    iteration_limit: limit,
                    ..Settings::default()
                },
                1,
            )
            .unwrap();
            assert!(short.nodes <= 1 && short.iterations <= limit);
            assert!(short.best_bound.is_none_or(|v| v <= expected));
            assert!(short.incumbent.is_none_or(|v| v.objective >= expected));
        }
    }
}

#[test]
fn capacity_purchases_recover_quantities_and_separate_bills_before_the_first_lp() {
    // Select one item from each pair. The first resource has one
    // free unit, and either size of lot may cover excess demand.
    // The four minimum costs before the offset are 5, 5.5, 3.75, 4.25.
    for scale in [-0.5, 1., 4.] {
        let p = Problem::minimize(
            vec![0., -0.25, 0., 0.5, 0., 0., 0., 1., 1.],
            Csr::from_triplets(
                6,
                9,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (1, 2, 1.),
                    (1, 3, 1.),
                    (2, 0, 3.),
                    (2, 2, 2.),
                    (2, 3, 1.),
                    (2, 4, -2.),
                    (2, 5, -5.),
                    (3, 1, -3.),
                    (3, 3, -2.),
                    (3, 0, -1.),
                    (3, 6, 4.),
                    (4, 4, 2. * scale),
                    (4, 5, 3. * scale),
                    (4, 7, -scale),
                    (5, 6, -2.),
                    (5, 8, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![1., 1., f64::NEG_INFINITY, 0., 0., 0.],
                vec![1., 1., 1., f64::INFINITY, 0., 0.],
            )
            .unwrap(),
            Bounds::new(
                vec![0.; 9],
                vec![1., 1., 1., 1., 3., 1., 2., f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
        )
        .unwrap()
        .with_offset(0.125)
        .unwrap();
        let result = solve_milp(&p, &[6, 1, 5, 2, 3, 0, 4], Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!((result.nodes, result.iterations), (0, 0));
        let point = result.incumbent.unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, 3.875);
        assert_eq!(point.x, [0., 1., 1., 0., 1., 0., 1., 2., 2.]);
    }
}

// Three orders choose between two resources. Serving all three on
// either resource takes six units. A single lot covers at most four.
fn three_orders() -> Vec<(usize, usize, f64)> {
    vec![
        (0, 0, 1.),
        (0, 1, 1.),
        (1, 2, 1.),
        (1, 3, 1.),
        (2, 4, 1.),
        (2, 5, 1.),
        (3, 0, 1.),
        (3, 2, 2.),
        (3, 4, 3.),
        (3, 6, -3.),
        (4, 1, 2.),
        (4, 3, 3.),
        (4, 5, 1.),
        (4, 7, -4.),
    ]
}

#[test]
fn aggregate_cost_exposes_private_bills_before_the_first_lp() {
    for scale in [1., -2.] {
        let mut rows = three_orders();
        rows.extend([
            (5, 8, 1.),
            (5, 9, 1.),
            (5, 10, -scale),
            (6, 6, 2.),
            (6, 8, -1.),
            (7, 7, 3.),
            (7, 9, -1.),
        ]);
        let mut prices = vec![0.; 11];
        prices[10] = scale;
        let mut lo = vec![0.; 11];
        lo[10] = f64::NEG_INFINITY;
        let mut hi = vec![1.; 11];
        hi[6..8].fill(3.);
        hi[8..].fill(f64::INFINITY);
        let p = Problem::minimize(
            prices,
            Csr::from_triplets(8, 11, rows).unwrap(),
            Bounds::new(
                vec![1., 1., 1., f64::NEG_INFINITY, f64::NEG_INFINITY, 0., 0., 0.],
                vec![1., 1., 1., 0., 0., 0., 0., 0.],
            )
            .unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap();
        let result = solve_milp(&p, &[0, 1, 2, 3, 4, 5, 6, 7], Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!((result.nodes, result.iterations), (0, 0));
        assert_eq!(result.best_bound, Some(4.));
        let point = result.incumbent.unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, 4.);
        assert_eq!(&point.x[6..], &[2., 0., 4., 0., 4. / scale]);
    }
}

#[test]
fn merge_capacity_duplicates_after_removing_their_private_slacks() {
    let mut rows = three_orders();
    // Row 5 repeats an order, row 6 repeats a capacity with a slack,
    // and row 7 requires one unit of supply per order across both lots.
    rows.extend([
        (5, 0, 2.),
        (5, 1, 2.),
        (6, 0, 1.),
        (6, 2, 2.),
        (6, 4, 3.),
        (6, 6, -3.),
        (6, 8, 1.),
        (7, 6, 3.),
        (7, 7, 4.),
        (7, 9, -1.),
    ]);
    let p = Problem::minimize(
        vec![0., 0., 0., 0., 0., 0., 2., 3., 0., 0.],
        Csr::from_triplets(8, 10, rows).unwrap(),
        Bounds::new(
            vec![1., 1., 1., f64::NEG_INFINITY, f64::NEG_INFINITY, 2., 0., 3.],
            vec![1., 1., 1., 0., 0., 2., 0., 3.],
        )
        .unwrap(),
        Bounds::new(
            vec![0.; 10],
            vec![1., 1., 1., 1., 1., 1., 3., 3., f64::INFINITY, f64::INFINITY],
        )
        .unwrap(),
    )
    .unwrap();
    let result = solve_milp(&p, &[0, 1, 2, 3, 4, 5, 6, 7], Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!((result.nodes, result.iterations), (0, 0));
    assert_eq!(result.best_bound, Some(4.));
    let point = result.incumbent.unwrap();
    assert_eq!(point.violation, 0.);
    assert_eq!(point.objective, 4.);
    assert_eq!(&point.x[6..], &[2., 0., 0., 3.]);
}
