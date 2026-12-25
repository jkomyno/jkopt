//! Evaluate a turning game or compare radial capture with the free-steering limit.

use jkopt_flight::hji::{Game, Mesh, Player, State, Verdict};

fn limit() -> Result<(), Box<dyn std::error::Error>> {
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

    let steps = 4;
    let exact = game.radius + (game.pursuer.speed - game.evader.speed) * game.dt * steps as f64;
    let state = State {
        offset: [2.5, 0.],
        evader: 0.2,
        pursuer: 0.4,
    };

    println!(
        "spacing,cells,analytic,boundary,error,bound,cover,cover_excess,cover_bound,start,verdict,minimum"
    );
    for cells in [50, 100, 200, 400] {
        let spacing = 8. / cells as f64;
        let mesh = Mesh {
            steps,
            spacing,
            cells,
            bearings: 16,
            turn_samples: 16,
        };
        let grid = game.solve(mesh)?;
        let boundary = grid.boundary([state.evader, state.pursuer], steps)?;
        let cover = grid.cover_radius(steps)?;
        let error = (boundary - exact).abs();
        let bound = 0.5 * spacing;
        let excess = cover - exact;
        let cover_bound = spacing
            + game.pursuer.speed * game.dt * steps as f64 * std::f64::consts::PI
                / (2 * mesh.turn_samples) as f64;

        let mut current = state;
        let mut minimum = f64::INFINITY;
        let verdict = grid.feedback(state, steps)?.value.verdict();

        for t in (1..=steps).rev() {
            let action = grid.feedback(current, t)?;
            minimum = minimum.min(action.closest);
            current = action.next;
        }

        println!(
            "{spacing},{cells},{exact},{boundary},{error},{bound},{cover},{excess},{cover_bound},{},{verdict:?},{minimum}",
            state.offset[0]
        );
        assert!(error <= bound + 1e-12 && (0. ..=cover_bound + 1e-12).contains(&excess));
        assert_eq!(verdict, Verdict::Escape);
        assert!(minimum > game.radius);
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args().any(|arg| arg == "--limit") {
        return limit();
    }

    let game = Game {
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
    };

    let mesh = Mesh {
        steps: 4,
        spacing: 0.05,
        cells: 100,
        bearings: 16,
        turn_samples: 2,
    };
    let grid = game.solve(mesh)?;

    if std::env::args().any(|arg| arg == "--boundary") {
        println!("remaining,evader,pursuer,boundary,cover");
        for t in 0..=mesh.steps {
            let cover = grid.cover_radius(t)?;

            for i in 0..mesh.bearings {
                for j in 0..mesh.bearings {
                    let [alpha, beta] = [i, j]
                        .map(|index| std::f64::consts::TAU * index as f64 / mesh.bearings as f64);
                    let r = grid.boundary([alpha, beta], t)?;
                    println!("{t},{alpha},{beta},{r},{cover}");
                }
            }
        }
        return Ok(());
    }

    let mut state = State {
        offset: [2.4, 0.],
        evader: 0.8,
        pursuer: -0.5,
    };

    println!(
        "remaining,dx,dy,alpha,beta,boundary,cover,estimate,lower,upper,verdict,evader_rate,pursuer_rate,closest"
    );
    for t in (1..=mesh.steps).rev() {
        let [x, y] = state.offset;
        let line = y.atan2(x);
        let alpha = state.evader - line;
        let beta = state.pursuer - line;
        let radius = grid.boundary([alpha, beta], t)?;
        let cover = grid.cover_radius(t)?;
        let step = grid.feedback(state, t)?;
        let v = step.value;
        println!(
            "{t},{x},{y},{alpha},{beta},{radius},{cover},{},{},{},{:?},{},{},{}",
            v.estimate,
            v.lower,
            v.upper,
            v.verdict(),
            step.rates[0],
            step.rates[1],
            step.closest
        );
        state = step.next;

        if step.closest <= game.radius {
            break;
        }
    }
    Ok(())
}
