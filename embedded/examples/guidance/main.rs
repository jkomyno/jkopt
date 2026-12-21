//! Verify a static waypoint solve and a separating ray on the host.

#[path = "../../../benchmarks/harnesses/cone_input.rs"]
mod cone_input;
mod plan;
mod trajectory;

use jkopt::{
    Certificate, Precision, Problem, SecondOrderCone, Settings, SocpCertificate, Solver, Status,
};
use jkopt_embedded::{Inputs, Mcu, Selection, State, StaticSolver, Stop, Workspace};

const LIMIT: u32 = 1024;
const EPS: f64 = 1e-4;

fn waypoint() -> Problem {
    cone_input::read(include_str!("waypoint.cone")).expect("valid waypoint model")
}

fn blocked(problem: &Problem) -> Problem {
    let mut cones = problem.cones().to_vec();
    cones[2] = SecondOrderCone::new(6, vec![-3., 0.]).unwrap();
    problem.clone().with_cones(cones).unwrap()
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("--trajectory") {
        return trajectory::run();
    }

    let model = waypoint();
    let settings = Settings {
        precision: Precision::F64,
        tolerance: 1e-9,
        ..Settings::default()
    };
    let reference = Solver::new(&model, settings.clone()).unwrap().solve();
    assert_eq!(reference.status, Status::Optimal, "{reference:?}");
    let mut workspace = Workspace::new();
    let mut state = State::new();
    let kernel = Mcu::<_, _, _, _, _, _, LIMIT>::new(&plan::PLAN, &mut workspace);
    let mut solver = StaticSolver::new(kernel, &mut state, 1e-6).unwrap();
    let mut bounds = None;
    let report = solver.solve(&plan::INPUTS, &mut || 1, |point, _| {
        let x = point.x.map(f64::from);
        let Some(proof) = SocpCertificate::recover(&model, &x, &point.y.map(f64::from), EPS) else {
            return false;
        };

        // A rounded alternative cannot authorize the original command.
        if proof.x != x
            || !x
                .iter()
                .zip(&reference.x)
                .all(|(a, b)| (a - b).abs() <= EPS)
        {
            return false;
        }

        bounds = proof.verify(&model, EPS).map(|(lo, hi)| (proof.y, lo, hi));
        bounds.is_some()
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
        let x = point.x.map(f64::from);
        SocpCertificate::recover(&impossible, &x, &point.y.map(f64::from), EPS)
            .is_some_and(|proof| proof.x == x)
    });
    assert_eq!(failed.stop, Stop::IterationLimit, "{failed:?}");
    assert_eq!(failed.iterations, LIMIT);
    assert_eq!(failed.selection, Selection::Previous);
    assert_eq!(solver.certified().unwrap().x, previous);
    let result = Solver::new(&impossible, settings).unwrap().solve();
    assert_eq!(result.status, Status::Infeasible, "{result:?}");
    let ray = result.certificate.expect("verified infeasibility");
    assert!(ray.verify(&impossible));
    assert!(!ray.verify(&model));
    let Certificate::Infeasible { y } = ray else {
        panic!("expected separating ray");
    };
    println!(
        r#"{{"case":"blocked","ray":{y:?},"iterations":{},"verified":true,"command":null}}"#,
        failed.iterations
    );
}

#[test]
fn verifies_both_cases() {
    main();
}
