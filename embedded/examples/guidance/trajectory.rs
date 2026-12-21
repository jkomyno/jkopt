//! Host SOCP for a four-second, piecewise-linear flight around a disk.

use jkopt::{Bounds, Csr, Precision, Problem, SecondOrderCone, Settings, Solver, Status};

const SPEED: f64 = 1.5;
const RADIUS: f64 = 0.5;
const GOAL: [f64; 2] = [4., 3.];
const CENTER: [f64; 2] = [2., 1.5];

fn route() -> Problem {
    // Three free (x,y) knots and four segment length epigraphs.
    let mut entries = vec![];
    let mut cones = vec![];

    for i in 0..4 {
        let start = 3 * i;
        entries.push((start, 6 + i, 1.));

        for j in 0..2 {
            if i > 0 {
                entries.push((start + 1 + j, 2 * (i - 1) + j, -1.));
            }
            if i < 3 {
                entries.push((start + 1 + j, 2 * i + j, 1.));
            }
        }

        let [x, y] = if i == 3 { GOAL } else { [0.; 2] };
        cones.push(SecondOrderCone::new(start, vec![0., x, y]).unwrap());
    }

    // Choose a convex corridor above the obstacle. Its unit normal
    // (-0.6, 0.8) is perpendicular to the direct path through the disk.
    let mut lower = vec![f64::NEG_INFINITY; 15];

    for i in 0..3 {
        entries.push((12 + i, 2 * i, -0.6));
        entries.push((12 + i, 2 * i + 1, 0.8));
        lower[12 + i] = RADIUS + 0.15;
    }

    let mut cost = vec![0.; 10];
    cost[6..].fill(1.);
    let mut upper = vec![f64::INFINITY; 10];
    upper[6..].fill(SPEED - 1e-5);

    Problem::minimize(
        cost,
        Csr::from_triplets(15, 10, entries).unwrap(),
        Bounds::new(lower, vec![f64::INFINITY; 15]).unwrap(),
        Bounds::new(vec![f64::NEG_INFINITY; 10], upper).unwrap(),
    )
    .unwrap()
    .with_cones(cones)
    .unwrap()
}

// Independently minimize squared distance over each *closed* segment.
fn segment([x, y]: [f64; 2], [u, v]: [f64; 2]) -> (f64, f64) {
    let (dx, dy) = (u - x, v - y);
    let (a, b) = (CENTER[0] - x, CENTER[1] - y);
    let norm = dx * dx + dy * dy;
    let t = if norm == 0. {
        0.
    } else {
        ((a * dx + b * dy) / norm).clamp(0., 1.)
    };
    (norm.sqrt(), (a - t * dx).hypot(b - t * dy) - RADIUS)
}

pub(super) fn run() {
    let model = route();
    let result = Solver::new(
        &model,
        Settings {
            tolerance: 1e-8,
            precision: Precision::F64,
            ..Settings::default()
        },
    )
    .unwrap()
    .solve();
    assert_eq!(result.status, Status::Optimal);
    let x = &result.x;
    let path = [[0., 0.], [x[0], x[1]], [x[2], x[3]], [x[4], x[5]], GOAL];

    for (i, &[start, end]) in path.array_windows().enumerate() {
        let (speed, clearance) = segment(start, end);
        assert!(speed <= SPEED && clearance >= 0.);
        println!(
            r#"{{"segment":{i},"from":{start:?},"to":{end:?},"speed":{speed},"clearance":{clearance}}}"#
        );
    }
}

#[test]
fn rejects_a_chord_with_safe_endpoints() {
    assert!(segment([1.4, 1.5], [2.6, 1.5]).1 < 0.);
    assert_eq!(segment(CENTER, CENTER), (0., -RADIUS));
    run();
}
