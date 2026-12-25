//! Verify grid values against a radial solution, independent rollouts and turn enumeration.

use jkopt_flight::hji::{Game, Grid, Mesh, Player, State, Verdict};
use std::f64::consts::PI;

fn turning() -> (Game, Mesh) {
    (
        Game {
            evader: Player {
                speed: 1.,
                max_turn: 1.,
            },
            pursuer: Player {
                speed: 1.5,
                max_turn: 1.5,
            },
            radius: 1.,
            dt: 0.2,
        },
        Mesh {
            steps: 4,
            spacing: 0.05,
            cells: 100,
            bearings: 8,
            turn_samples: 2,
        },
    )
}

fn observe(distance: f64, evader: f64, pursuer: f64) -> State {
    State {
        offset: [distance, 0.],
        evader,
        pursuer,
    }
}

fn advance(game: Game, state: State, rates: [f64; 2]) -> (State, f64) {
    let evader = state.evader + game.dt * rates[0];
    let pursuer = state.pursuer + game.dt * rates[1];
    let [x, y] = state.offset;
    let dx = game.dt * (game.evader.speed * evader.cos() - game.pursuer.speed * pursuer.cos());
    let dy = game.dt * (game.evader.speed * evader.sin() - game.pursuer.speed * pursuer.sin());
    let squared = dx * dx + dy * dy;
    let u = if squared == 0. {
        0.
    } else {
        (-(x * dx + y * dy) / squared).clamp(0., 1.)
    };

    let closest = (x + u * dx).hypot(y + u * dy);

    (
        State {
            offset: [x + dx, y + dy],
            evader,
            pursuer,
        },
        closest,
    )
}

fn rollout(grid: &Grid, mut state: State, steps: usize) -> f64 {
    let game = grid.game();
    let mut minimum = state.offset[0].hypot(state.offset[1]);

    for t in (1..=steps).rev() {
        let reply = grid.feedback(state, t).unwrap();
        assert!(reply.rates[0].abs() <= game.evader.max_turn);
        assert!(reply.rates[1].abs() <= game.pursuer.max_turn);
        let (actual, closest) = advance(game, state, reply.rates);
        assert!((closest - reply.closest).abs() < 1e-12);

        for (x, y) in actual.offset.into_iter().zip(reply.next.offset) {
            assert!((x - y).abs() < 1e-12);
        }

        for (x, y) in [
            (actual.evader, reply.next.evader),
            (actual.pursuer, reply.next.pursuer),
        ] {
            assert!(((x - y).cos() - 1.).abs() < 1e-12);
        }

        minimum = minimum.min(closest);
        state = actual;
    }

    minimum
}

#[test]
fn full_steering_front_tracks_the_exact_radius_and_closed_loop_play() {
    let game = Game {
        evader: Player {
            speed: 1.,
            max_turn: 32.,
        },
        pursuer: Player {
            speed: 1.5,
            max_turn: 32.,
        },
        radius: 2.03,
        dt: 0.1,
    };

    for cells in [50, 100, 200, 400] {
        let mesh = Mesh {
            steps: 4,
            cells,
            spacing: 8. / cells as f64,
            bearings: 8,
            turn_samples: 16,
        };
        let grid = game.solve(mesh).unwrap();
        assert_eq!(grid.cover_radius(0).unwrap(), game.radius);

        for n in 1..=mesh.steps {
            let time = n as f64 * game.dt;
            let exact = game.radius + (game.pursuer.speed - game.evader.speed) * time;
            let boundary = grid.boundary([1.7, -0.2], n).unwrap();
            let cover = grid.cover_radius(n).unwrap();
            let turn_error = game.pursuer.speed * time * PI / (2 * mesh.turn_samples) as f64;

            assert!((boundary - exact).abs() <= mesh.spacing / 2. + 1e-12);
            assert!(cover >= exact && cover <= exact + mesh.spacing + turn_error + 1e-12);

            for i in 0..=cells {
                let r = i as f64 * mesh.spacing;

                if !(1.9..=2.7).contains(&r) {
                    continue;
                }

                let state = observe(r, 1.7, -0.2);
                let value = grid.feedback(state, n).unwrap().value;
                assert!((value.estimate - (r - exact)).abs() < 1e-12);
                assert!(value.lower <= r - exact + 1e-12 && value.upper >= r - exact - 1e-12);
                // Here both the radial mesh and the analytic front have integer centimetres.
                let start_cm = i * (800 / cells);
                let capture_cm = 203 + 5 * n;
                let minimum = rollout(&grid, state, n);
                assert_eq!(r > boundary, start_cm > capture_cm);

                if start_cm == capture_cm {
                    assert!((minimum - game.radius).abs() < 1e-12);
                } else {
                    assert_eq!(minimum > game.radius, r > boundary);
                }

                match value.verdict() {
                    Verdict::Capture => assert!(start_cm <= capture_cm),
                    Verdict::Escape => assert!(start_cm > capture_cm),
                    Verdict::Unresolved => {}
                }
            }
        }
    }
}

#[test]
fn limited_turns_change_the_boundary_and_the_feedback_reacts_to_both_headings() {
    let (game, mesh) = turning();
    let grid = game.solve(mesh).unwrap();
    let away = grid.boundary([0., 0.], mesh.steps).unwrap();
    let towards = grid.boundary([PI, 0.], mesh.steps).unwrap();
    let cover = grid.cover_radius(mesh.steps).unwrap();

    assert!(towards > away + 1.);
    assert!(towards <= cover);

    for angle in [0., PI] {
        for r in [1.2, 1.8, 2.3, 3.2] {
            let state = observe(r, angle, 0.);
            let boundary = grid.boundary([angle, 0.], mesh.steps).unwrap();
            assert_eq!(
                rollout(&grid, state, mesh.steps) > game.radius,
                r > boundary
            );
        }
    }

    let state = observe(2.4, 0.8, -0.5);
    let first = grid.feedback(state, mesh.steps).unwrap();
    assert!(first.rates[0] < 0. && first.rates[1] > 0.);
    assert!(rollout(&grid, state, mesh.steps) > game.radius);
    let turned = grid.feedback(observe(2.4, 0.8, 0.5), mesh.steps).unwrap();
    assert!(turned.rates[1] < 0.);
    let second = grid.feedback(first.next, 3).unwrap();
    let third = grid.feedback(second.next, 2).unwrap();
    let fourth = grid.feedback(third.next, 1).unwrap();
    assert!(fourth.rates[0].abs() < first.rates[0].abs());
    assert!(fourth.rates[1].abs() < first.rates[1].abs());

    let rot = 2.8_f64;
    let rotated = State {
        offset: [2.4 * rot.cos(), 2.4 * rot.sin()],
        evader: state.evader + rot,
        pursuer: state.pursuer + rot,
    };
    let matched = grid.feedback(rotated, mesh.steps).unwrap();
    assert!((first.value.estimate - matched.value.estimate).abs() < 1e-12);
    assert_eq!(first.rates, matched.rates);
}

fn enumerate(game: Game, state: State, t: usize) -> f64 {
    let mut best = f64::NEG_INFINITY;

    for e in -5..=5 {
        let mut worst = f64::INFINITY;

        for p in -5..=5 {
            let rates = [
                game.evader.max_turn * f64::from(e) / 5.,
                game.pursuer.max_turn * f64::from(p) / 5.,
            ];
            let (next, d) = advance(game, state, rates);
            let payoff = if t == 1 {
                d
            } else {
                d.min(enumerate(game, next, t - 1))
            };
            worst = worst.min(payoff);
        }
        best = best.max(worst);
    }
    best
}

#[test]
fn bounds_enclose_finer_two_step_turn_enumeration() {
    let (game, mut mesh) = turning();
    mesh.steps = 2;
    let grid = game.solve(mesh).unwrap();
    let mut undecided = false;

    for r in [1.1, 1.25, 1.5, 2.1, 3.5] {
        for (a, b) in [(0.01, -0.19), (1.3, 0.51), (2.9, -0.11)] {
            let state = observe(r, a, b);
            let value = grid.feedback(state, 2).unwrap().value;
            let dense = enumerate(game, state, 2) - game.radius;
            assert!(value.lower <= dense && value.upper >= dense);
            undecided |= value.verdict() == Verdict::Unresolved;
        }
    }
    assert!(undecided);
}

#[test]
fn a_head_on_pass_is_captured_between_clear_samples() {
    let player = Player {
        speed: 2.,
        max_turn: 0.,
    };
    let game = Game {
        radius: 0.25,
        dt: 1.,
        evader: player,
        pursuer: player,
    };

    let (_, mut mesh) = turning();
    mesh.steps = 1;
    let grid = game.solve(mesh).unwrap();
    let pass = grid.feedback(observe(2., PI, 0.), 1).unwrap();
    assert!(pass.next.offset[0].abs() > game.radius);
    assert!(pass.closest < 1e-12);
    assert_eq!(pass.value.verdict(), Verdict::Capture);
}

#[test]
fn grid_dimensions_arithmetic_and_observations_are_checked() {
    let (game, mesh) = turning();

    for bad in [
        Mesh { steps: 0, ..mesh },
        Mesh {
            steps: usize::MAX,
            ..mesh
        },
        Mesh {
            cells: usize::MAX,
            ..mesh
        },
        Mesh {
            bearings: 1,
            ..mesh
        },
        Mesh {
            turn_samples: usize::MAX,
            ..mesh
        },
        Mesh {
            bearings: 512,
            ..mesh
        },
        Mesh { cells: 50, ..mesh },
        Mesh {
            spacing: f64::NAN,
            ..mesh
        },
    ] {
        assert!(game.solve(bad).is_err());
    }
    assert!(
        Game {
            radius: -1.,
            ..game
        }
        .solve(mesh)
        .is_err()
    );
    assert!(
        Game {
            dt: f64::INFINITY,
            ..game
        }
        .solve(mesh)
        .is_err()
    );

    let grid = game.solve(Mesh { steps: 1, ..mesh }).unwrap();
    assert!(grid.feedback(observe(3., f64::NAN, 0.), 1).is_err());
    assert!(grid.feedback(observe(f64::INFINITY, 0., 0.), 1).is_err());
    assert!(grid.feedback(observe(1., 0., 0.), 0).is_err());
    assert!(grid.feedback(observe(1., 0., 0.), 2).is_err());
    assert!(grid.cover_radius(2).is_err());
    assert!(grid.boundary([f64::NAN, 0.], 0).is_err());
    assert_eq!(
        grid.feedback(observe(6., 0., 0.), 1)
            .unwrap()
            .value
            .verdict(),
        Verdict::Escape
    );
    assert_eq!(
        grid.feedback(observe(1., 0., 0.), 1)
            .unwrap()
            .value
            .verdict(),
        Verdict::Capture
    );
}

#[test]
fn large_finite_headings_match_cartesian_motion_and_their_reduced_slice() {
    let player = Player {
        speed: 1.,
        max_turn: 0.,
    };
    let game = Game {
        radius: 1.5,
        dt: 1.,
        evader: player,
        pursuer: player,
    };

    let (_, mut mesh) = turning();
    mesh.steps = 1;
    let grid = game.solve(mesh).unwrap();
    let angle = std::f64::consts::TAU * 2_f64.powi(56);
    let state = State {
        offset: [-2., 0.],
        evader: angle,
        pursuer: PI,
    };
    let expected = advance(game, state, [0., 0.]).1;
    let step = grid.feedback(state, 1).unwrap();
    assert!(expected < game.radius);
    assert_eq!(step.value.verdict(), Verdict::Capture);
    assert!((step.closest - expected).abs() < 1e-12);

    let reduced = angle.sin().atan2(angle.cos());
    assert_eq!(
        grid.boundary([angle, PI], 1).unwrap(),
        grid.boundary([reduced, PI], 1).unwrap()
    );
}

#[test]
fn the_outer_grid_node_has_no_interval_beyond_it() {
    let player = Player {
        speed: 0.,
        max_turn: 0.,
    };
    let game = Game {
        radius: 1. - f64::EPSILON,
        dt: 1.,
        evader: player,
        pursuer: player,
    };
    let grid = game
        .solve(Mesh {
            steps: 1,
            cells: 1,
            spacing: 1.,
            bearings: 4,
            turn_samples: 1,
        })
        .unwrap();
    assert_eq!(grid.boundary([0., 0.], 1).unwrap(), 0.5);
    assert_eq!(grid.cover_radius(1).unwrap(), game.radius);
}
