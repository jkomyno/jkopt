//! Verify a static waypoint solve and a separating ray on the host.

#[path = "../../../benchmarks/harnesses/cone_input.rs"]
mod cone_input;
mod plan;

use jkopt::{Precision, Problem, SecondOrderCone, Settings, Solver, Status};
use jkopt_embedded::{Inputs, Mcu, Selection, State, StaticSolver, Stop, Workspace};
use plan::{M, N};

const LIMIT: u32 = 1024;
const EPS: f64 = 1e-4;
const RAY: [f64; M] = [0., 0., 0., 1., -1., 0., 1., 0.];

fn waypoint() -> Problem {
    cone_input::read(include_str!("waypoint.cone")).expect("valid waypoint model")
}

fn blocked(problem: &Problem) -> Problem {
    let mut cones = problem.cones().to_vec();
    cones[2] = SecondOrderCone::new(6, vec![-3., 0.]).unwrap();
    problem.clone().with_cones(cones).unwrap()
}

fn in_cone(values: &[f64], tolerance: f64) -> bool {
    values.iter().all(|v| v.is_finite())
        && values[0] + tolerance >= values[1..].iter().copied().fold(0.0, f64::hypot)
}

// All variables are free and every row belongs to a cone in this fixture.
// For a separating ray Aᵀy must vanish exactly, even on unbounded variables.
fn dual_bound(problem: &Problem, y: &[f64; M], cost: &[f64], tolerance: f64) -> Option<f64> {
    let mut bound = 0.0;

    for cone in problem.cones() {
        let block = &y[cone.rows()];

        if !in_cone(block, tolerance) {
            return None;
        }

        for (price, offset) in block.iter().zip(cone.offset()) {
            bound -= price * offset;
        }
    }

    for (j, c) in cost.iter().enumerate() {
        let mut unit = [0.0; N];
        unit[j] = 1.0;
        let price: f64 = y
            .iter()
            .enumerate()
            .map(|(i, v)| v * problem.constraints().row_dot(i, &unit))
            .sum();

        if !price.is_finite() || (price - c).abs() > tolerance {
            return None;
        }
    }

    bound.is_finite().then_some(bound)
}

fn primal_feasible(problem: &Problem, x: &[f64; N], tolerance: f64) -> bool {
    let mut activity = [0.0; M];

    for cone in problem.cones() {
        for (row, offset) in cone.rows().zip(cone.offset()) {
            activity[row] = problem.constraints().row_dot(row, x) + offset;
        }

        if !in_cone(&activity[cone.rows()], tolerance) {
            return false;
        }
    }

    true
}

fn verified(problem: &Problem, x: &[f64; N], y: &[f64; M]) -> bool {
    primal_feasible(problem, x, EPS)
        && dual_bound(problem, y, problem.objective(), EPS)
            .is_some_and(|bound| (problem.objective_value(x) - bound).abs() <= EPS)
}

// Pair opposite prices on the distance and actuator cones so Aᵀy = c.
// Move inside both unit disks to avoid certifying a rounded boundary price.
fn certificate(y: &[f64; M]) -> [f64; M] {
    let scale = (1.0 - 1e-8) / y[1].hypot(y[2]).max(1.0);
    let u = scale * y[1];
    let v = scale * y[2];
    [1., u, v, 1., -u, -v, 0., 0.]
}

fn separates(problem: &Problem, ray: &[f64; M]) -> bool {
    dual_bound(problem, ray, &[0.; N], 0.).is_some_and(|margin| margin > 0.)
}

fn main() {
    let model = waypoint();
    let settings = Settings {
        precision: Precision::F64,
        tolerance: 1e-9,
        ..Settings::default()
    };
    let reference = Solver::new(&model, settings).unwrap().solve();
    assert_eq!(reference.status, Status::Optimal, "{reference:?}");
    assert!(verified(
        &model,
        reference.x.as_slice().try_into().unwrap(),
        reference.y.as_slice().try_into().unwrap()
    ));

    let mut workspace = Workspace::new();
    let mut state = State::new();
    let kernel = Mcu::<_, _, _, _, _, _, LIMIT>::new(&plan::PLAN, &mut workspace);
    let mut solver = StaticSolver::new(kernel, &mut state, 1e-6).unwrap();
    let mut bounds = None;
    let report = solver.solve(&plan::INPUTS, &mut || 1, |point, _| {
        let x = point.x.map(f64::from);
        let y = point.y.map(f64::from);

        if !verified(&model, &x, &y)
            || !primal_feasible(&model, &x, 0.)
            || !x
                .iter()
                .zip(&reference.x)
                .all(|(a, b)| (a - b).abs() <= EPS)
        {
            return false;
        }

        let witness = certificate(&y);
        let Some(lower) = dual_bound(&model, &witness, model.objective(), 0.) else {
            return false;
        };

        let upper = model.objective_value(&x);

        if !(0.0..=EPS).contains(&(upper - lower)) {
            return false;
        }

        bounds = Some((witness, lower, upper));
        true
    });
    assert_eq!(report.stop, Stop::Converged, "{report:?}");
    let previous = solver.certified().unwrap().x;
    let (witness, lower, upper) = bounds.expect("accepted certificate");
    println!(
        r#"{{"case":"waypoint","x":{previous:?},"reference":{:?},"dual":{witness:?},"lower":{lower},"upper":{upper},"iterations":{},"verified":true}}"#,
        reference.x, report.iterations
    );

    let impossible = blocked(&model);
    let mut offsets = *plan::INPUTS.cone_offset;

    for cone in impossible.cones() {
        for (row, value) in cone.rows().zip(cone.offset()) {
            offsets[row] = *value as f32;
        }
    }

    let inputs = Inputs {
        cone_offset: &offsets,
        ..plan::INPUTS
    };
    let failed = solver.solve(&inputs, &mut || 1, |point, _| {
        verified(
            &impossible,
            &point.x.map(f64::from),
            &point.y.map(f64::from),
        )
    });
    assert_eq!(failed.stop, Stop::IterationLimit, "{failed:?}");
    assert_eq!(failed.iterations, LIMIT);
    assert_eq!(failed.selection, Selection::Previous);
    assert_eq!(solver.certified().unwrap().x, previous);
    assert!(separates(&impossible, &RAY));
    println!(
        r#"{{"case":"blocked","ray":{RAY:?},"iterations":{},"verified":true,"command":null}}"#,
        failed.iterations
    );
}

#[test]
fn verifies_both_cases() {
    main();
}

#[test]
fn rejects_bad_witnesses() {
    let model = waypoint();
    let x = [1.6, 1.2, 3.];
    let mut y = [1., 0.8, 0.6, 1., -0.8, -0.6, 0., 0.];
    assert!(verified(&model, &x, &y));
    assert!(!verified(&model, &[2., 2., 3.], &y));
    assert!(!verified(&model, &[1.6, 1.2, 4.], &y));
    y[1] = -0.8;
    assert!(!verified(&model, &x, &y));
    assert!(!separates(&model, &RAY));
    let mut invalid = RAY;
    invalid[3] = 0.5;
    assert!(!separates(&blocked(&model), &invalid));
    invalid[3] = f64::NAN;
    assert!(!separates(&blocked(&model), &invalid));
    let mut ray = RAY;
    ray[4] = -0.99;
    assert!(!separates(&blocked(&model), &ray));
}
