//! Exercise GPU cone projections through complete, reusable PDHG sessions.

#![cfg(any(feature = "wgpu", feature = "cuda"))]

use jkopt::{
    Bounds, Csr, Device, Precision, Problem, SecondOrderCone, Settings, Solution, Solver, Status,
};
use std::num::NonZeroUsize;
use std::time::{Duration, Instant};

// A tighter f32 tolerance can activate CPU refinement at the end of a solve.
const TOLERANCE: f64 = 1e-6;
const LIMIT: u64 = 2048;
const BUDGET: Duration = Duration::from_secs(3);

fn problem(sizes: &[usize]) -> Problem {
    let mut entries = Vec::new();
    let mut cones = Vec::new();
    let mut upper = Vec::new();

    for (col, &size) in sizes.iter().enumerate() {
        let row = upper.len();
        entries.extend([(row, col, 1.), (row + 1, col, 1.)]);
        upper.push(1.5);
        upper.resize(row + size + 1, f64::INFINITY);

        let unit = 1. / ((size - 1) as f64).sqrt();

        let mut offset = vec![if col.is_multiple_of(2) {
            -0.0625
        } else {
            0.0625
        }];

        for k in 1..size {
            let weight = [1., -0.5, 0.75, -1., 0.875][(col + k) % 5];
            offset.push(if col % 53 == 13 { 0. } else { unit * weight });
        }
        cones.push(SecondOrderCone::new(row + 1, offset).unwrap());
    }

    Problem::minimize(
        vec![1.; sizes.len()],
        Csr::from_triplets(upper.len(), sizes.len(), entries).unwrap(),
        Bounds::at_most(upper).unwrap(),
        Bounds::free(sizes.len()),
    )
    .unwrap()
    .with_cones(cones)
    .unwrap()
}

fn norm(values: &[f64]) -> f64 {
    values.iter().fold(0., |sum, &v| f64::hypot(sum, v))
}

#[derive(Default)]
struct Check {
    point: f64,
    primal: f64,
    dual: f64,
    complementarity: f64,
    objective: f64,
}

// Each variable has one upper row and one cone (x + a, b). Its lower
// endpoint is ||b|| - a. The sign of its cost selects the exact optimum.
fn check(p: &Problem, solution: &Solution) -> Check {
    let mut error = Check::default();
    let mut primal = 0.;
    let mut dual = 0.;
    let mut optimum = 0.;

    for (j, cone) in p.cones().iter().enumerate() {
        let x = solution.x[j];
        let cost = p.objective()[j];
        let row = cone.rows().start - 1;
        let upper = p.row_bounds().upper()[row];
        let price = solution.y[row];
        let y = &solution.y[cone.rows()];
        let offset = cone.offset();
        let lower = norm(&offset[1..]) - offset[0];
        let best = if cost > 0. { lower } else { upper };
        let shift: f64 = offset.iter().zip(y).map(|(a, b)| a * b).sum();

        primal += cost * x;
        dual += upper * price.min(0.) - shift;
        optimum += cost * best;
        error.point = error.point.max((x - best).abs());
        error.primal = error.primal.max(lower - x).max(x - upper);
        error.dual = error
            .dual
            .max(price)
            .max(norm(&y[1..]) - y[0])
            .max((cost - price - y[0]).abs());

        error.complementarity = error
            .complementarity
            .max((price * (upper - x)).abs())
            .max((x * y[0] + shift).abs());
    }

    error.objective = (primal - optimum)
        .abs()
        .max((solution.objective - primal).abs())
        .max((solution.dual_objective - dual).abs())
        .max((primal - dual).abs())
        / (1. + optimum.abs());
    error
}

fn sessions(device: Device, precision: Precision) {
    let trials = std::env::var("JKOPT_CONE_TRIALS").map_or(1, |s| {
        s.parse::<NonZeroUsize>()
            .expect("positive trial count")
            .get()
    });

    let mut failures = 0;
    let mut mixed = [3, 33, 4, 65, 3, 127, 4, 257, 3, 513, 4, 3, 4].repeat(64);
    mixed.extend([1024, 1025, 4099]);

    println!(
        "\ndevice\tprecision\ttrial\tcase\tcones\trows\tcall\tcost\tupper\ttolerance\titeration_limit\tlimit_ms\tsetup_us\tsolve_us\tstatus\titerations\trestarts\tprimal\tdual\tgap\tpoint_error\tprimal_error\tdual_error\tcomplementarity\tobjective_error\tverified"
    );

    for (name, sizes) in [
        ("small", vec![3, 4, 3]),
        ("uniform", vec![4; 835]),
        ("medium", vec![65; 321]),
        ("mixed", mixed),
    ] {
        let p = problem(&sizes);
        let settings = Settings {
            device,
            precision,
            tolerance: TOLERANCE,
            iteration_limit: LIMIT,
            time_limit: Some(BUDGET),
            ..Settings::default()
        };

        for trial in 0..trials {
            let started = Instant::now();
            let mut solver = Solver::new(&p, settings.clone()).unwrap();
            let setup = started.elapsed().as_micros();

            for (call, (cost, cap)) in [(1., 1.5), (-1., 1.75), (-0.5, 1.25), (0.5, 1.5)]
                .into_iter()
                .enumerate()
            {
                if call > 0 {
                    let mut upper = p.row_bounds().upper().to_vec();

                    for cone in p.cones() {
                        upper[cone.rows().start - 1] = cap;
                    }
                    solver
                        .set_row_bounds(Bounds::at_most(upper).unwrap())
                        .unwrap();
                    solver.set_objective(vec![cost; sizes.len()]).unwrap();
                }

                let started = Instant::now();
                let result = solver.solve();
                let elapsed = started.elapsed();
                let residuals = result.residuals;
                let errors = check(solver.problem(), &result);
                let verified = result.status == Status::Optimal
                    && elapsed <= BUDGET
                    && (1..=LIMIT).contains(&result.iterations)
                    && [residuals.primal, residuals.dual, residuals.gap]
                        .iter()
                        .all(|v| (0.0..=TOLERANCE).contains(v))
                    && result
                        .x
                        .iter()
                        .chain(&result.y)
                        .chain([&result.objective, &result.dual_objective])
                        .all(|v| v.is_finite())
                    && [
                        errors.primal,
                        errors.dual,
                        errors.complementarity,
                        errors.point,
                        errors.objective,
                    ]
                    .iter()
                    .all(|v| (0.0..=1e-4).contains(v));
                failures += usize::from(!verified);
                let setup_us = if call == 0 { setup } else { 0 };

                println!(
                    "{device}\t{precision}\t{trial}\t{name}\t{}\t{}\t{call}\t{cost}\t{cap}\t{TOLERANCE:e}\t{LIMIT}\t{}\t{setup_us}\t{}\t{:?}\t{}\t{}\t{:e}\t{:e}\t{:e}\t{:e}\t{:e}\t{:e}\t{:e}\t{:e}\t{verified}",
                    p.num_vars(),
                    p.num_rows(),
                    BUDGET.as_millis(),
                    elapsed.as_micros(),
                    result.status,
                    result.iterations,
                    result.restarts,
                    residuals.primal,
                    residuals.dual,
                    residuals.gap,
                    errors.point,
                    errors.primal,
                    errors.dual,
                    errors.complementarity,
                    errors.objective
                );
            }
        }
    }
    assert_eq!(failures, 0, "unverified GPU cone solves");
}

#[cfg(feature = "wgpu")]
#[test]
#[ignore = "requires a native wgpu adapter"]
fn wgpu_projection_sessions() {
    sessions(Device::Wgpu, Precision::F32);
}

#[cfg(feature = "cuda")]
#[test]
#[ignore = "requires a CUDA device"]
fn cuda_projection_sessions() {
    for precision in [Precision::F32, Precision::F64, Precision::Mixed] {
        sessions(Device::Cuda, precision);
    }
}
