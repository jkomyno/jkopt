//! Host SOCP with constant-acceleration turns on either side of a disk.

use jkopt::{Bounds, Csr, Precision, Problem, SecondOrderCone, Settings, Solver, Status};

const SPEED: f64 = 1.5;
const RADIUS: f64 = 0.5;
const GOAL: [f64; 2] = [4., 3.];
const CENTER: [f64; 2] = [2., 1.5];

// Trim this many seconds from each adjacent straight to round a corner.
const HALF_TURN: f64 = 0.4;
const MAX_ACCEL: f64 = 1.5;

fn route(side: f64) -> Problem {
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

    // Choose a corridor on either side of the obstacle. Its unit normal
    // (-0.6, 0.8) is perpendicular to the direct path through the disk.
    let mut lower = vec![f64::NEG_INFINITY; 15];

    for i in 0..3 {
        entries.push((12 + i, 2 * i, side * -0.6));
        entries.push((12 + i, 2 * i + 1, side * 0.8));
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

fn towards(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    std::array::from_fn(|i| a[i] + HALF_TURN * (b[i] - a[i]))
}

// The quadratic Bezier from a through the knot to b deviates from its
// chord by t(1-t)*(2*knot-a-b). Its derivative is a convex combination
// of the incoming and outgoing velocities. Both are checked on straights.
fn turn(a: [f64; 2], knot: [f64; 2], b: [f64; 2]) -> (f64, f64) {
    let bend = (2. * knot[0] - a[0] - b[0]).hypot(2. * knot[1] - a[1] - b[1]);
    let acceleration = bend / (2. * HALF_TURN * HALF_TURN);
    (acceleration, segment(a, b).1 - bend / 4.)
}

fn fly(side: f64) -> f64 {
    let model = route(side);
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

    let mut time = 0.;

    for (i, &[p, q]) in path.array_windows().enumerate() {
        let start = if i == 0 { p } else { towards(p, q) };
        let end = if i == 3 { q } else { towards(q, p) };
        let duration = if i == 0 || i == 3 {
            1. - HALF_TURN
        } else {
            1. - 2. * HALF_TURN
        };

        let (length, clearance) = segment(start, end);
        let speed = length / duration;
        assert!(speed <= SPEED && clearance >= 0.);
        println!(
            r#"{{"side":{side},"segment":{i},"from":{start:?},"to":{end:?},"duration":{duration},"speed":{speed},"clearance":{clearance}}}"#
        );
        time += duration;

        if let Some(&next) = path.get(i + 2) {
            let exit = towards(q, next);
            let (acceleration, lower) = turn(end, q, exit);
            assert!(acceleration <= MAX_ACCEL && lower >= 0.);
            let duration = 2. * HALF_TURN;
            println!(
                r#"{{"side":{side},"turn":{i},"from":{end:?},"via":{q:?},"to":{exit:?},"duration":{duration},"acceleration":{acceleration},"clearance_lower":{lower}}}"#
            );
            time += duration;
        }
    }
    assert!((time - 4.).abs() < 1e-12);

    result.objective
}

pub(super) fn run() {
    let above = fly(1.);
    let below = fly(-1.);
    assert!((above - below).abs() < 1e-6);
}

#[test]
fn rejects_a_turn_that_cuts_inside_the_obstacle() {
    let a = [1., 2.1];
    let b = [3., 2.1];
    assert!(segment(a, b).1 > 0.);
    let (acceleration, clearance) = turn(a, CENTER, b);
    assert!(clearance < 0. && acceleration > MAX_ACCEL);
}

#[test]
fn rejects_a_chord_with_safe_endpoints() {
    assert!(segment([1.4, 1.5], [2.6, 1.5]).1 < 0.);
    assert_eq!(segment(CENTER, CENTER), (0., -RADIUS));
    run();
}
