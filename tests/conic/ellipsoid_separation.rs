//! Separation of two convex hulls, each formed from two ellipsoids.

use jkopt::{
    Bounds, Certificate, Csr, Precision, Problem, SecondOrderCone, Settings, Solver, Status,
};
use std::time::{Duration, Instant};

#[derive(Clone, Copy, Debug)]
enum Frame {
    Axial,
    Rotated,
}

impl Frame {
    // Scale the rotation by 5/4 so every input coefficient remains dyadic.
    fn apply(self, [x, y]: [f64; 2]) -> [f64; 2] {
        match self {
            Self::Axial => [x, y],
            Self::Rotated => [0.75 * x - y, x + 0.75 * y],
        }
    }

    fn problem(self, h: f64) -> Problem {
        let mut entries = Vec::new();
        let mut cones = Vec::new();

        for (i, y) in [-1.5, 0.5, -0.5, 2.5].into_iter().enumerate() {
            let first = 3 * i;
            let side = usize::from(i >= 2);
            let minor = if i < 2 { 0.5 } else { 1. };

            entries.push((side, first, 1.));

            let center = [-1. - h, if i < 2 { y } else { -y }];

            for (j, v) in [center, [1., 0.], [0., minor]].into_iter().enumerate() {
                let [a, b] = self.apply(v);
                entries.extend([
                    (2, first + j, a),
                    (3, first + j, b),
                    (4 + first + j, first + j, 1.),
                ]);
            }

            cones.push(SecondOrderCone::new(4 + first, vec![0.; 3]).unwrap());
        }

        let mut lower = vec![f64::NEG_INFINITY; 16];
        let mut upper = vec![f64::INFINITY; 16];
        lower[..4].copy_from_slice(&[1., 1., 0., 0.]);
        upper[..4].copy_from_slice(&lower[..4]);

        Problem::minimize(
            vec![0.; 12],
            Csr::from_triplets(16, 12, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::free(12),
        )
        .unwrap()
        .with_cones(cones)
        .unwrap()
    }

    // Check the geometric gap in the original frame independently of the model rows.
    fn support_gap(self, h: f64, ray: &[f64]) -> f64 {
        let (u, v) = (ray[2], ray[3]);
        let (x, y) = match self {
            Self::Axial => (u, v),
            Self::Rotated => (0.75 * u + v, -u + 0.75 * v),
        };

        let left = (-1. - h) * x + (-1.5 * y).max(0.5 * y) + x.hypot(0.5 * y);
        let right = (1. + h) * x + (-0.5 * y).min(2.5 * y) - x.hypot(y);
        right - left
    }
}

fn settings() -> Settings {
    Settings {
        precision: Precision::F64,
        tolerance: 1e-8,
        check_every: 1,
        iteration_limit: 4096,
        time_limit: Some(Duration::from_secs(2)),
        ..Settings::default()
    }
}

#[test]
fn disjoint_hulls_return_a_separator_in_the_original_frame() {
    for frame in [Frame::Axial, Frame::Rotated] {
        for h in [0.25, 1. / 16., 1. / 64., 1. / 256.] {
            let p = frame.problem(h);
            let control = jkopt::Control::new();
            let options = Settings {
                control: Some(control.clone()),
                time_limit: None,
                ..settings()
            };
            let limit = options.iteration_limit;
            let result = Solver::new_socp(&p, options).unwrap().solve();
            assert_eq!(
                result.status,
                Status::Infeasible,
                "{frame:?}, h={h}, {result:?}"
            );
            assert!(result.iterations > 0 && result.iterations <= limit);
            assert_eq!(control.progress().iterations, result.iterations);

            let proof = result.certificate.unwrap();
            assert!(proof.verify(&p));
            assert!(!proof.verify(&frame.problem(0.)));
            let Certificate::Infeasible { mut y } = proof else {
                panic!("expected infeasibility prices")
            };
            assert!(frame.support_gap(h, &y) > 0.);
            assert!(y[0] + y[1] > 0.);
            y[4] = -1.;
            assert!(!Certificate::Infeasible { y }.verify(&p));
        }
    }
}

#[test]
fn tangent_and_overlapping_hulls_keep_their_feasible_point() {
    for frame in [Frame::Axial, Frame::Rotated] {
        for h in [0., -0.125] {
            let p = frame.problem(h);
            let r = Solver::new_socp(
                &p,
                Settings {
                    time_limit: None,
                    ..settings()
                },
            )
            .unwrap()
            .solve();
            assert_eq!(r.status, Status::Optimal, "{frame:?}, h={h}, {r:?}");
            assert!(r.certificate.is_none());
            assert!(r.residuals.primal <= settings().tolerance);
        }
    }
}

#[test]
fn a_changed_equality_invalidates_the_separator() {
    let p = Frame::Rotated.problem(0.25);
    let mut solver = Solver::new_socp(&p, settings()).unwrap();
    let proof = solver.solve().certificate.unwrap();
    assert!(proof.verify(&p));
    let mut lower = p.row_bounds().lower().to_vec();
    let mut upper = p.row_bounds().upper().to_vec();
    // Translate the right hull past the half-unit gap. The original
    // weights still have to sum to one on each side.
    let shift = Frame::Rotated.apply([-0.75, 0.]);
    lower[2..4].copy_from_slice(&shift);
    upper[2..4].copy_from_slice(&shift);
    solver
        .set_row_bounds(Bounds::new(lower, upper).unwrap())
        .unwrap();
    assert!(!proof.verify(solver.problem()));
    let result = solver.solve();
    assert_eq!(result.status, Status::Optimal, "{result:?}");
    assert!(result.residuals.primal <= settings().tolerance);
    assert!(result.certificate.is_none());
}

#[test]
fn stopping_before_separation_cannot_emit_a_ray() {
    let p = Frame::Axial.problem(0.125);
    let control = jkopt::Control::new();
    control.cancel();

    for (options, expected) in [
        (
            Settings {
                time_limit: Some(Duration::ZERO),
                ..settings()
            },
            Status::TimeLimit,
        ),
        (
            Settings {
                control: Some(control),
                ..settings()
            },
            Status::Interrupted,
        ),
        (
            Settings {
                iteration_limit: 0,
                ..settings()
            },
            Status::IterationLimit,
        ),
    ] {
        let r = Solver::new_socp(&p, options).unwrap().solve();
        assert_eq!(r.status, expected);
        assert_eq!(r.iterations, 0);
        assert!(r.certificate.is_none());
    }
}

#[test]
#[ignore = "prints matched cold PDHG and automatic SOCP solves"]
fn compare_ellipsoid_separation() {
    let options = settings();
    let limit = options.time_limit.unwrap();

    println!(
        "trial\torder\tmethod\tframe\thalf_gap\titeration_limit\tcheck_every\ttolerance\tlimit_ms\twall_ns\twithin_budget\tstatus\titerations\trestarts\tverified_ray\tsupport_gap\tprices"
    );

    for trial in 0..6 {
        let mut methods = ["pdhg", "auto"];

        if trial % 2 == 1 {
            methods.reverse();
        }

        for h in [0.25, 1. / 16., 1. / 64., 1. / 256., 0., -0.125] {
            for frame in [Frame::Axial, Frame::Rotated] {
                let p = frame.problem(h);

                for (order, method) in methods.into_iter().enumerate() {
                    let start = Instant::now();
                    let mut solver = if method == "pdhg" {
                        Solver::new(&p, options.clone())
                    } else {
                        Solver::new_socp(&p, options.clone())
                    }
                    .unwrap();
                    let r = solver.solve();
                    let elapsed = start.elapsed();

                    let (verified, gap, prices) = match &r.certificate {
                        Some(proof @ Certificate::Infeasible { y }) => {
                            let gap = frame.support_gap(h, y);
                            assert_eq!(r.status, Status::Infeasible);
                            assert!(h > 0. && gap > 0. && proof.verify(&p), "{r:?}");
                            (
                                true,
                                gap,
                                y.iter().map(f64::to_string).collect::<Vec<_>>().join(","),
                            )
                        }
                        None => {
                            assert!(!matches!(r.status, Status::Unbounded | Status::Infeasible));
                            assert!(h <= 0. || r.status != Status::Optimal, "{r:?}");
                            (false, f64::NAN, "NA".to_string())
                        }
                        _ => panic!("a constant objective cannot be unbounded: {r:?}"),
                    };

                    println!(
                        "{trial}\t{order}\t{method}\t{frame:?}\t{h}\t{}\t{}\t{}\t{}\t{}\t{}\t{:?}\t{}\t{}\t{verified}\t{gap}\t{prices}",
                        options.iteration_limit,
                        options.check_every,
                        options.tolerance,
                        limit.as_millis(),
                        elapsed.as_nanos(),
                        elapsed <= limit,
                        r.status,
                        r.iterations,
                        r.restarts,
                    );
                }

                methods.reverse();
            }
        }
    }
}
