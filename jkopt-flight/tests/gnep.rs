//! Check moving-horizon game plans against physical motion and feasible unilateral deviations.

use jkopt_flight::gnep::{Controller, Error, Game, Options, Plan, State};

fn fixture<const D: usize>(players: usize) -> (Game<D>, Vec<State<D>>) {
    let mut goals = vec![[0.; D]; players];
    let mut initial = Vec::new();

    for (i, goal) in goals.iter_mut().enumerate() {
        goal[0] = 2. * i as f64;
        let position = [
            goal[0] + [0.4, -0.35, 0.2, -0.5][i],
            0.2 - 0.1 * i as f64,
            -0.15,
        ];

        let velocity = [[0.15, 0.2, -0.12, -0.05][i], -0.06, 0.08];
        initial.push(State {
            position: std::array::from_fn(|d| position[d]),
            velocity: std::array::from_fn(|d| velocity[d]),
        });
    }

    let game = Game {
        goals,
        dt: 1.,
        horizon: 8,
        effort: 0.25,
        alpha: 0.005,
        coupling: 0.12,
        separation: 1.,
        max_control: 1.,
    };
    (game, initial)
}

fn check_plan<const D: usize>(
    game: &Game<D>,
    initial: &[State<D>],
    plan: &Plan<D>,
) -> Result<(), Error> {
    let players = initial.len();
    let report = &plan.report;
    let path = &plan.trajectory;
    assert_eq!(plan.controls.len(), game.horizon);
    assert_eq!(path.states.len(), game.horizon + 1);
    assert_eq!(path.costs.len(), players);
    assert_eq!(report.gains.len(), players);
    assert!(report.rounds > 0 && report.iterations > 0);
    assert!((0.0..1e-6).contains(&report.residual), "{report:?}");
    assert!((0.0..1e-6).contains(&report.saddle_gap), "{report:?}");
    assert!(report.lower <= report.upper);

    let mut states = initial.to_vec();

    let mut costs = vec![0.; players];
    let mut margin = f64::INFINITY;

    for (t, inputs) in plan.controls.iter().enumerate() {
        assert_eq!(inputs.len(), players);
        assert_eq!(path.states[t].len(), players);
        let stages = game.stage_costs(&states, inputs)?;
        assert_eq!(stages.len(), players);

        for pair in states.windows(2) {
            let gap = pair[1].position[0] - pair[0].position[0] - game.separation;
            let relative = pair[1].velocity[0] - pair[0].velocity[0];
            margin = margin.min(gap).min(gap + 0.5 * game.dt * relative);
        }

        for (i, state) in states.iter_mut().enumerate() {
            let mut energy = 0.;

            for (d, &u) in inputs[i].iter().enumerate() {
                assert!(u.abs() <= game.max_control);
                let p = state.position[d];
                let v = state.velocity[d];
                assert!((path.states[t][i].position[d] - p).abs() < 1e-10);
                assert!((path.states[t][i].velocity[d] - v).abs() < 1e-10);
                energy += (p - game.goals[i][d]).powi(2) + v * v + game.effort * u * u;

                let others = inputs
                    .iter()
                    .enumerate()
                    .filter(|&(j, _)| i != j)
                    .map(|(_, input)| input[d])
                    .sum::<f64>();

                let a = u + game.coupling * others / (players - 1) as f64;
                state.velocity[d] += game.dt * a;
                state.position[d] += 0.5 * game.dt * (v + state.velocity[d]);
            }

            assert!((stages[i] - 0.5 * energy).abs() < 1e-10);
            costs[i] += 0.5 * energy;
        }
    }

    let terminal = &path.states[game.horizon];
    assert_eq!(terminal.len(), players);
    let mut error = 0_f64;

    for pair in states.windows(2) {
        margin = margin.min(pair[1].position[0] - pair[0].position[0] - game.separation);
    }

    for (i, state) in states.iter().enumerate() {
        for (d, &goal) in game.goals[i].iter().enumerate() {
            let dp = state.position[d] - goal;
            let v = state.velocity[d];
            error = error.max(dp.abs()).max(v.abs());
            assert!(dp.abs() <= 1e-8 && v.abs() <= 1e-8, "{state:?}");
            assert!((terminal[i].position[d] - state.position[d]).abs() < 1e-10);
            assert!((terminal[i].velocity[d] - v).abs() < 1e-10);
            costs[i] += 0.5 * (dp * dp + v * v);
        }

        assert!((costs[i] - path.costs[i]).abs() < 1e-10);
        assert!((0.0..=report.residual + 1e-12).contains(&report.gains[i]));
    }

    assert!(margin >= -1e-9);
    assert!((margin - path.separation_margin).abs() < 1e-9);
    assert!((error - path.terminal_error).abs() < 1e-10);
    let baseline = game.alpha * costs.iter().sum::<f64>();
    let gain = (1. - game.alpha) * report.gains.iter().sum::<f64>();
    assert!(baseline <= report.upper + 1e-10);
    assert!(report.upper <= baseline + gain + 1e-10);
    Ok(())
}

fn check_switches(game: &Game<2>, initial: &[State<2>], plan: &Plan<2>) -> Result<(), Error> {
    // At dt = 1 the pulse [s, -2s, s] preserves all players' terminal states.
    // The acting player's intermediate positions shift by s/2 and velocities by s and -s.
    let curvature = 2.5 + 6. * game.effort;

    for (i, goal) in game.goals.iter().enumerate() {
        for (t, window) in plan.controls.windows(3).enumerate() {
            let first = plan.trajectory.states[t + 1][i];
            let second = plan.trajectory.states[t + 2][i];

            for (d, &target) in goal.iter().enumerate() {
                let position = 0.5 * (first.position[d] + second.position[d]) - target;
                let effort = window[0][i][d] - 2. * window[1][i][d] + window[2][i][d];
                let slope =
                    position + first.velocity[d] - second.velocity[d] + game.effort * effort;

                for s in [0.05, -slope / curvature] {
                    let mut switched = plan.controls.clone();
                    switched[t][i][d] += s;
                    switched[t + 1][i][d] -= 2. * s;
                    switched[t + 2][i][d] += s;
                    let cost = game.evaluate(initial, &switched)?.costs[i];
                    let gain = -s * (slope + 0.5 * s * curvature);
                    assert!((plan.trajectory.costs[i] - cost - gain).abs() < 1e-12);
                    assert!(gain <= plan.report.gains[i] + 1e-12, "player {i} at {t}");
                }
            }
        }
    }
    Ok(())
}

#[test]
fn two_and_four_players_replan_with_decreasing_value() -> Result<(), Error> {
    for players in [2, 4] {
        let (game, mut states) = fixture::<2>(players);
        let bound = 0.995 * 0.12_f64.powi(2) / 0.76;
        assert!((game.contraction_bound()? - bound).abs() < 1e-12);
        let mut controller = Controller::new(game.clone(), Options::default())?;
        let mut ceiling = f64::INFINITY;

        for _ in 0..4 {
            let plan = controller.step(&states)?;
            check_plan(&game, &states, &plan)?;
            check_switches(&game, &states, &plan)?;
            assert!(plan.report.upper <= ceiling, "{:?}", plan.report);
            let inputs = &plan.controls[0];
            let paid = game.stage_costs(&states, inputs)?.iter().sum::<f64>();
            ceiling = plan.report.lower - game.alpha * paid;
            states = game.advance(&states, inputs)?;
            assert_eq!(states, plan.trajectory.states[1]);
        }
    }
    Ok(())
}

#[test]
fn spatial_replan_uses_the_measurement_after_a_rejected_tick() -> Result<(), Error> {
    let (game, states) = fixture::<3>(2);
    let mut controller = Controller::new(game.clone(), Options::default())?;
    let plan = controller.step(&states)?;
    check_plan(&game, &states, &plan)?;
    let mut next = plan.trajectory.states[1].clone();
    next[1].velocity[2] = f64::NAN;
    assert!(matches!(controller.step(&next), Err(Error::Invalid(_))));
    assert!(matches!(
        controller.step(&next[..1]),
        Err(Error::Invalid(_))
    ));
    next[1].velocity[2] = 0.12;
    check_plan(&game, &next, &controller.step(&next)?)
}

#[test]
fn bounded_inputs_and_clear_samples_alone_do_not_guarantee_feasibility() -> Result<(), Error> {
    let (mut game, mut states) = fixture::<2>(2);
    states[0].position[0] = 0.;
    states[1].position[0] = 1.1;
    states[0].velocity[0] = 0.3;
    states[1].velocity[0] = -0.3;
    let braking = [[-0.75, 0.], [0.75, 0.]];
    // The gap ends at 1.16, but its middle Bernstein coefficient is 0.8.
    assert!(matches!(
        game.advance(&states, &braking),
        Err(Error::Infeasible)
    ));
    let mut controller = Controller::new(game.clone(), Options::default())?;
    assert!(matches!(controller.step(&states), Err(Error::Infeasible)));

    for (state, &goal) in states.iter_mut().zip(&game.goals) {
        state.position = goal;
        state.velocity = [0.; 2];
    }

    game.dt = 0.5;
    let next = game.advance(&states, &[[1., 1.], [0., 0.]])?;
    assert_eq!(next[0].position, [0.125; 2]);
    assert_eq!(next[1].velocity, [0.06; 2]);

    for u in [1.01, -1.01] {
        assert!(matches!(
            game.advance(&states, &[[0., u], [0.; 2]]),
            Err(Error::Infeasible)
        ));
    }

    for u in [f64::INFINITY, f64::NAN] {
        assert!(matches!(
            game.advance(&states, &[[0., u], [0.; 2]]),
            Err(Error::Invalid(_))
        ));
    }

    let mut controls = vec![vec![[0.; 2]; 2]; game.horizon];
    game.evaluate(&states, &controls)?;
    assert!(matches!(
        game.evaluate(&states, &controls[1..]),
        Err(Error::Invalid(_))
    ));
    controls[game.horizon - 2][0][1] = 0.25;

    // Cancel velocity alone, then position alone.
    for last in [-0.25, -0.75] {
        controls[game.horizon - 1][0][1] = last;
        assert!(matches!(
            game.evaluate(&states, &controls),
            Err(Error::Infeasible)
        ));
    }

    states[0].position[1] = f64::MAX;
    assert!(matches!(
        game.stage_costs(&states, &braking),
        Err(Error::Numerical)
    ));
    Ok(())
}

#[test]
fn uncertified_games_and_exhausted_budgets_return_no_plan() -> Result<(), Error> {
    let (game, states) = fixture::<2>(2);

    for horizon in [0, 1, usize::MAX] {
        let invalid = Game {
            horizon,
            ..game.clone()
        };
        assert!(matches!(
            Controller::new(invalid, Options::default()),
            Err(Error::Invalid(_))
        ));
    }

    for alpha in [0., 1., -0.5, f64::NAN] {
        let invalid = Game {
            alpha,
            ..game.clone()
        };
        assert!(matches!(
            Controller::new(invalid, Options::default()),
            Err(Error::Invalid(_))
        ));
    }

    for coupling in [0.45, 0.5, f64::NAN] {
        let invalid = Game {
            coupling,
            ..game.clone()
        };
        assert!(invalid.contraction_bound().is_err());
        assert!(Controller::new(invalid, Options::default()).is_err());
    }

    for options in [
        Options {
            round_limit: 1,
            ..Options::default()
        },
        Options {
            iteration_limit: 1,
            ..Options::default()
        },
    ] {
        let mut controller = Controller::new(game.clone(), options)?;
        assert!(controller.step(&states).is_err(), "{options:?}");
    }

    let invalid = Options {
        tolerance: f64::NAN,
        ..Options::default()
    };
    assert!(Controller::new(game, invalid).is_err());
    Ok(())
}

#[test]
fn unresolved_displacements_cannot_mask_collisions_or_tracking_cost() -> Result<(), Error> {
    let (mut game, mut states) = fixture::<2>(2);
    let far = 2_f64.powi(54);
    game.goals = vec![[far, 0.], [far + 4., 0.]];
    game.separation = 3.;
    game.horizon = 2;

    for (state, &goal) in states.iter_mut().zip(&game.goals) {
        state.position = goal;
        state.velocity = [0.; 2];
    }

    let inputs = vec![vec![[1., 0.], [-1., 0.]], vec![[-1., 0.], [1., 0.]]];
    assert!(matches!(
        game.evaluate(&states, &inputs),
        Err(Error::Numerical)
    ));
    states[0].velocity[0] = 0.8;
    states[1].velocity[0] = -0.8;
    assert!(matches!(
        game.advance(&states, &[[0.; 2]; 2]),
        Err(Error::Numerical)
    ));
    Ok(())
}

#[test]
fn a_translation_cannot_erase_the_cost_of_a_player_deviation() -> Result<(), Error> {
    let (mut game, mut states) = fixture::<2>(2);
    game.coupling = 0.;

    for (state, goal) in states.iter_mut().zip(&mut game.goals) {
        goal[1] = 1e16;
        state.position = *goal;
        state.velocity = [0.; 2];
    }
    states[0].velocity[1] = 0.1;
    let mut controller = Controller::new(game.clone(), Options::default())?;

    match controller.step(&states) {
        Err(Error::Numerical) => Ok(()),
        Ok(plan) => {
            let mut switched = plan.controls.clone();

            for (step, delta) in switched.iter_mut().zip([0.0086337, -0.0172674, 0.0086337]) {
                step[0][1] += delta;
            }
            let cost = game.evaluate(&states, &switched)?.costs[0];
            let gain = plan.trajectory.costs[0] - cost;
            assert!(
                gain <= plan.report.gains[0] + 1e-12,
                "{gain} vs {}",
                plan.report.gains[0]
            );
            Ok(())
        }
        Err(error) => Err(error),
    }
}

#[test]
fn two_steps_leave_no_admissible_deviation() -> Result<(), Error> {
    let (mut game, states) = fixture::<2>(2);
    game.horizon = 2;
    let mut controller = Controller::new(game.clone(), Options::default())?;
    let plan = controller.step(&states)?;
    assert!(plan.report.constrained_check);
    assert!(plan.report.residual < 1e-9);
    assert!(plan.trajectory.terminal_error <= 1e-8);
    assert!(plan.report.upper > game.alpha * plan.trajectory.costs.iter().sum::<f64>() + 0.001);
    Ok(())
}

#[test]
fn rest_costs_nothing_and_a_failed_arrival_does_not_change_the_next_observation()
-> Result<(), Error> {
    let (game, mut states) = closing(3, 1.1, 0.11);
    let mut controller = Controller::new(game.clone(), Options::default())?;
    assert_eq!(controller.step(&states), Err(Error::Infeasible));

    for (state, &goal) in states.iter_mut().zip(&game.goals) {
        state.position = goal;
        state.velocity = [0.; 2];
    }
    let plan = controller.step(&states)?;
    assert_eq!(plan.report.residual, 0.);
    assert_eq!(plan.report.upper, 0.);
    assert_eq!(plan.report.lower, 0.);
    assert_eq!(plan.trajectory.costs, vec![0., 0.]);
    Ok(())
}

#[test]
fn tiny_units_cannot_erase_a_terminal_obligation() -> Result<(), Error> {
    let (mut game, mut states) = fixture::<2>(2);
    game.horizon = 2;
    game.coupling = 0.;
    game.dt = 1e-12;

    for (state, &goal) in states.iter_mut().zip(&game.goals) {
        state.position = goal;
        state.velocity = [0.; 2];
    }
    states[0].velocity[1] = 0.5 * game.dt;
    let mut controller = Controller::new(game.clone(), Options::default())?;

    if let Ok(plan) = controller.step(&states) {
        assert!(
            plan.report.upper >= game.alpha * 0.078125 - 1e-10,
            "{:?}",
            plan.report
        );
        assert!((plan.controls[0][0][1] + 0.75).abs() <= 1e-8);
        assert!((plan.controls[1][0][1] - 0.25).abs() <= 1e-8);
    }
    Ok(())
}

fn closing(horizon: usize, offset: f64, speed: f64) -> (Game, Vec<State>) {
    let (mut game, mut states) = fixture::<2>(2);
    game.horizon = horizon;
    game.max_control = 0.5;
    game.goals[1][0] = 1.005;

    for (i, sign) in [1., -1.].into_iter().enumerate() {
        states[i].position = [game.goals[i][0] - sign * offset, 0.];
        states[i].velocity = [sign * speed, 0.];
    }
    (game, states)
}

#[test]
fn active_control_and_arc_clearance_enclose_the_exact_game_value() -> Result<(), Error> {
    let (game, states) = closing(4, 0.5, 0.62);
    let mut controller = Controller::new(game, Options::default())?;
    let plan = controller.step(&states)?;
    // Reflection symmetry reduces the KKT system to one axis. The first
    // input, third arc midpoint and terminal equalities fix all four inputs.
    let commands = [-0.5, -67. / 352., -3. / 176., 1. / 352.];

    for (&u, row) in commands.iter().zip(&plan.controls) {
        assert!((row[0][0] - u).abs() < 1e-8);
        assert!((row[1][0] + u).abs() < 1e-8);
    }

    let value = 39_966_448_543. / 9_924_710_400_000.;
    let report = plan.report;
    assert!(report.constrained_check);
    assert!((report.lower..=report.upper).contains(&value), "{report:?}");
    assert!((0.0..1e-8).contains(&plan.trajectory.separation_margin));
    Ok(())
}

#[test]
fn a_converged_saddle_can_still_admit_a_profitable_unilateral_change() -> Result<(), Error> {
    let (game, states) = closing(3, 1.25, 0.75);
    let loose = Options {
        tolerance: 1e-5,
        ..Options::default()
    };
    let plan = Controller::new(game.clone(), loose)?.step(&states)?;
    let mut switched = plan.controls.clone();
    let first = plan.trajectory.states[1][0];
    let second = plan.trajectory.states[2][0];
    let slope = 0.5 * (first.position[0] + second.position[0]) + first.velocity[0]
        - second.velocity[0]
        + game.effort * (switched[0][0][0] - 2. * switched[1][0][0] + switched[2][0][0]);

    let s = -slope / (2.5 + 6. * game.effort);

    for (row, change) in switched.iter_mut().zip([s, -2. * s, s]) {
        row[0][0] += change;
    }

    let actual = plan.trajectory.costs[0] - game.evaluate(&states, &switched)?.costs[0];
    assert!(actual > 1e-6 && actual <= plan.report.gains[0] + 1e-12);
    let result = Controller::new(game, Options::default())?.step(&states);
    assert!(
        matches!(result,Err(Error::NotConverged {residual,saddle_gap,..})
       if residual > 1e-6 && saddle_gap < 1e-10)
    );
    Ok(())
}

#[test]
fn spacing_retains_small_offsets_at_large_scales() -> Result<(), Error> {
    let (mut game, mut states) = fixture::<2>(2);
    let far = 2_f64.powi(30);
    game.goals = vec![[-1., 0.], [far, 0.]];
    game.separation = far;

    for (state, &goal) in states.iter_mut().zip(&game.goals) {
        state.position = goal;
        state.velocity = [0.; 2];
    }

    let input = [[0.; 2]; 2];
    states[0].position[0] = 0.;
    game.advance(&states, &input)?;
    states[0].position[0] = 5e-8;
    assert!(matches!(
        game.advance(&states, &input),
        Err(Error::Infeasible)
    ));

    game.dt = 2.;
    game.separation = 1.;
    states[0].position[0] = -1.;
    states[0].velocity[0] = 5e-8;
    states[1].velocity[0] = -far;
    assert!(matches!(
        game.stage_costs(&states, &input),
        Err(Error::Infeasible)
    ));
    Ok(())
}
