//! Original-scale witnesses from the public PDHG solver.

use jkopt::{
    Bounds, Certificate, Csr, Precision, Problem, SecondOrderCone, Settings, Solver, Status,
};

fn laplacian() -> Csr<f64> {
    Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.), (0, 1, -1.), (1, 0, -1.)]).unwrap()
}

fn conflict(right: f64, diagonal: bool) -> Problem {
    let q = if diagonal {
        Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap()
    } else {
        laplacian()
    };
    Problem::minimize(
        vec![0.; 2],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 1.)]).unwrap(),
        Bounds::equal_to(vec![1., right]).unwrap(),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(q)
    .unwrap()
}

fn flat() -> Problem {
    Problem::minimize(
        vec![-1.; 2],
        Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, -1.)]).unwrap(),
        Bounds::equal_to(vec![0.]).unwrap(),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(laplacian())
    .unwrap()
}

fn opposing(scale: f64, distance: f64, quadratic: bool) -> Problem {
    let p = Problem::minimize(
        vec![0.],
        Csr::from_triplets(4, 1, [(1, 0, 1.), (3, 0, scale)]).unwrap(),
        Bounds::free(4),
        Bounds::free(1),
    )
    .unwrap()
    .with_cones(vec![
        SecondOrderCone::new(0, vec![1., -distance]).unwrap(),
        SecondOrderCone::new(2, vec![scale, scale * distance]).unwrap(),
    ])
    .unwrap();

    if quadratic {
        p.with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap())
            .unwrap()
    } else {
        p
    }
}

fn half_line(maximize: bool, upper: f64) -> Problem {
    let bounds = Bounds::at_most(vec![upper]).unwrap();
    let a = Csr::from_triplets(2, 1, [(0, 0, 2.), (1, 0, 1.)]).unwrap();
    let p = if maximize {
        Problem::maximize(vec![1.], a, Bounds::free(2), bounds)
    } else {
        Problem::minimize(vec![-1.], a, Bounds::free(2), bounds)
    };
    p.unwrap()
        .with_cones(vec![SecondOrderCone::new(0, vec![-1., 0.]).unwrap()])
        .unwrap()
}

fn flat_cone() -> Problem {
    Problem::minimize(
        vec![-1.; 2],
        Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap(),
        Bounds::free(2),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(laplacian())
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, vec![0., -1.]).unwrap()])
    .unwrap()
}

fn cases() -> [(&'static str, Problem, Status); 12] {
    use Status::{Infeasible, Optimal, Unbounded};
    [
        ("coupled", conflict(-1., false), Infeasible),
        ("diagonal", conflict(-1., true), Infeasible),
        ("offset", conflict(2., false), Infeasible),
        ("flat", flat(), Unbounded),
        ("opposing", opposing(1., 2., false), Infeasible),
        ("scaled", opposing(8., 2., false), Infeasible),
        ("curved", opposing(1., 2., true), Infeasible),
        ("half_line", half_line(false, f64::INFINITY), Unbounded),
        ("maximize", half_line(true, f64::INFINITY), Unbounded),
        ("flat_cone", flat_cone(), Unbounded),
        ("touching", opposing(1., 1., false), Optimal),
        ("bounded", half_line(false, 3.), Optimal),
    ]
}

fn options(precision: Precision, check_every: u32, iteration_limit: u64) -> Settings {
    Settings {
        precision,
        check_every,
        iteration_limit,
        tolerance: 1e-8,
        ..Settings::default()
    }
}

#[test]
#[ignore = "matched displacement solves with original-coordinate certificates"]
fn displacement_panel() {
    use std::time::Instant;

    fn encode(x: &[f64]) -> String {
        x.iter()
            .map(|v| format!("{:016x}", v.to_bits()))
            .collect::<Vec<_>>()
            .join(",")
    }

    println!(
        "case\tprecision\tcheck_every\tlimit\ttolerance\texpected\tstatus\titerations\trestarts\twall_ns\tverified_ray\tprices\tbase\tdirection"
    );
    for (name, p, expected) in cases() {
        for precision in [Precision::F32, Precision::F64] {
            for check_every in [1, 64] {
                for limit in [2, 32, 4096] {
                    let settings = options(precision, check_every, limit);
                    let tolerance = settings.tolerance;
                    let start = Instant::now();
                    let result = Solver::new(&p, settings).unwrap().solve();
                    let elapsed = start.elapsed().as_nanos();
                    let valid = result
                        .certificate
                        .as_ref()
                        .is_some_and(|ray| ray.verify(&p));

                    let mut prices = "NA".to_string();
                    let mut base = "NA".to_string();
                    let mut direction = "NA".to_string();

                    match result.certificate {
                        Some(Certificate::Infeasible { y }) => prices = encode(&y),
                        Some(Certificate::Unbounded {
                            feasible,
                            direction: d,
                        }) => {
                            base = encode(&feasible);
                            direction = encode(&d);
                        }
                        None => {}
                        _ => panic!("unexpected certificate"),
                    }

                    assert_eq!(
                        matches!(result.status, Status::Infeasible | Status::Unbounded),
                        valid
                    );
                    assert!(
                        result.status == expected || result.status == Status::IterationLimit,
                        "{name} {precision} {:?}",
                        result.status
                    );
                    println!(
                        "{name}\t{precision}\t{check_every}\t{limit}\t{tolerance:e}\t{expected:?}\t{:?}\t{}\t{}\t{elapsed}\t{valid}\t{prices}\t{base}\t{direction}",
                        result.status, result.iterations, result.restarts
                    );
                }
            }
        }
    }
}

#[test]
fn signed_steps_find_rays_before_the_old_restart_check() {
    for (name, p, expected) in cases() {
        for precision in [Precision::F32, Precision::F64] {
            for interval in [1, 64] {
                let mut solver = Solver::new(&p, options(precision, interval, 32)).unwrap();
                let result = solver.solve();
                assert_eq!(
                    result.status, expected,
                    "{name} {precision} {interval} {result:?}"
                );

                if expected == Status::Optimal {
                    assert!(result.certificate.is_none());
                } else {
                    assert!(result.certificate.as_ref().unwrap().verify(&p));
                    assert!(result.iterations <= 32);
                }
            }
        }
    }
}

#[cfg(feature = "wgpu")]
#[test]
fn gpu_restart_drift_checks_the_first_available_prices() {
    for (name, p, expected) in cases() {
        for check_every in [1, 64] {
            let settings = Settings {
                device: jkopt::Device::Wgpu,
                tolerance: 1e-6,
                ..options(Precision::F32, check_every, 32)
            };
            let result = Solver::new(&p, settings).unwrap().solve();
            assert_eq!(result.status, expected, "{name} {check_every} {result:?}");

            if expected == Status::Optimal {
                assert!(result.certificate.is_none());
            } else {
                assert!(result.certificate.as_ref().unwrap().verify(&p));
            }
        }
    }
}

#[test]
fn changed_bounds_and_costs_do_not_reuse_a_certificate() {
    for precision in [Precision::F32, Precision::F64] {
        let options = options(precision, 1, 4096);
        let mut solver = Solver::new(&conflict(-1., false), options.clone()).unwrap();
        let prices = solver.solve().certificate.unwrap();
        solver
            .set_row_bounds(Bounds::equal_to(vec![1., 1.]).unwrap())
            .unwrap();
        assert!(!prices.verify(solver.problem()));
        let feasible = solver.solve();
        assert_eq!(feasible.status, Status::Optimal, "{feasible:?}");
        assert!(feasible.certificate.is_none());
        solver
            .set_row_bounds(Bounds::equal_to(vec![1., 2.]).unwrap())
            .unwrap();
        assert!(solver.solve().certificate.unwrap().verify(solver.problem()));

        let mut cone = Solver::new(&half_line(true, f64::INFINITY), options).unwrap();
        let ray = cone.solve().certificate.unwrap();
        cone.set_var_bounds(Bounds::at_most(vec![3.]).unwrap())
            .unwrap();
        assert!(!ray.verify(cone.problem()));
        let capped = cone.solve();
        assert_eq!(capped.status, Status::Optimal, "{capped:?}");
        assert!((capped.x[0] - 3.).abs() < 1e-6);
        assert!(capped.certificate.is_none());

        cone.set_var_bounds(Bounds::free(1)).unwrap();
        cone.set_objective(vec![-1.]).unwrap();
        assert!(!ray.verify(cone.problem()));
        let reverse = cone.solve();
        assert_eq!(reverse.status, Status::Optimal, "{reverse:?}");
        assert!((reverse.x[0] - 1.).abs() < 1e-6);
        assert!(reverse.certificate.is_none());
    }
}

#[test]
fn an_affine_recession_ray_needs_a_base_and_a_homogeneous_direction() {
    let line = half_line(false, f64::INFINITY).with_offset(1e8).unwrap();
    let ray = |base, d| Certificate::Unbounded {
        feasible: vec![base],
        direction: vec![d],
    };
    assert!(ray(1., 0.125).verify(&line));
    assert!(!ray(1_f64.next_down(), 0.125).verify(&line));
    assert!(!ray(1., -1.).verify(&line));
    assert!(!ray(1., 0.).verify(&line));
    assert!(!ray(1., f64::NAN).verify(&line));
    assert!(!ray(f64::INFINITY, 1.).verify(&line));
    assert!(!ray(1., 0.125).verify(&half_line(false, 1e6)));

    let shrinking = Problem::minimize(
        vec![-1.],
        Csr::from_triplets(2, 1, [(1, 0, 1.)]).unwrap(),
        Bounds::free(2),
        Bounds::free(1),
    )
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, vec![2., 0.]).unwrap()])
    .unwrap();
    // Both endpoints fit. The full half-line leaves the cone.
    assert!(!ray(0., 1.).verify(&shrinking));
    assert!(
        !Certificate::RationalUnbounded {
            numerators: vec![0],
            denominator: 1,
            direction: vec![1],
        }
        .verify(&shrinking)
    );

    let curved = flat_cone();
    let null_ray = |dx, dy| Certificate::Unbounded {
        feasible: vec![1., 1.],
        direction: vec![dx, dy],
    };
    assert!(null_ray(1., 1.).verify(&curved));
    assert!(null_ray(0.1, 0.1).verify(&curved));
    assert!(!null_ray(1_f64.next_up(), 1.).verify(&curved));
    assert!(!null_ray(1_f64.next_down(), 1.).verify(&curved));
    assert!(!ray(1., 1.).verify(&curved));
}

#[test]
fn a_cone_separator_must_balance_every_free_column_and_fit_the_dual_cone() {
    let conflict = opposing(8., 2., true);
    let valid = vec![8., 8., 1., -1.];
    let proof = Certificate::recover_conic_ray(&conflict, &valid).unwrap();
    assert!(proof.verify(&conflict));
    assert!(!proof.verify(&opposing(8., 1., true)));
    assert!(
        jkopt::SocpCertificate {
            x: vec![0.],
            y: valid.clone()
        }
        .verify(&conflict, 10.)
        .is_none()
    );

    for (i, v) in [
        (0, 8_f64.next_down()),
        (1, 8_f64.next_down()),
        (2, -1.),
        (3, f64::NAN),
    ] {
        let mut y = valid.clone();
        y[i] = v;
        assert!(!Certificate::Infeasible { y }.verify(&conflict));
    }

    assert!(!Certificate::Infeasible { y: vec![1., -1.] }.verify(&conflict));
}

#[test]
fn no_displacement_is_available_before_a_measured_step() {
    for p in [flat(), opposing(1., 2., false)] {
        let control = jkopt::Control::new();
        control.cancel();

        for (settings, status) in [
            (options(Precision::F64, 1, 0), Status::IterationLimit),
            (
                Settings {
                    time_limit: Some(std::time::Duration::ZERO),
                    ..options(Precision::F64, 1, 32)
                },
                Status::TimeLimit,
            ),
            (
                Settings {
                    control: Some(control.clone()),
                    ..options(Precision::F64, 1, 32)
                },
                Status::Interrupted,
            ),
        ] {
            let result = Solver::new(&p, settings).unwrap().solve();
            assert_eq!(result.status, status);
            assert!(result.certificate.is_none());
            assert_eq!(result.iterations, 0);
        }
    }
}

#[test]
fn the_separator_must_balance_across_three_exponent_ranges() {
    let a = 2_f64.powi(110);
    let b = 2_f64.powi(56);
    let matrix = Csr::from_triplets(
        5,
        2,
        [
            (0, 0, a),
            (0, 1, -a),
            (1, 0, b),
            (1, 1, -b),
            (2, 0, 1.),
            (3, 0, -b),
            (3, 1, b),
            (4, 0, -a),
            (4, 1, a),
        ],
    )
    .unwrap();

    let feasible = Problem::minimize(
        vec![0.; 2],
        matrix,
        Bounds::equal_to(vec![0., 0., 1., 0., 0.]).unwrap(),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(laplacian())
    .unwrap();
    // x=(1,1) satisfies all five rows. Aᵀy=(1,0), even if both the
    // running sum and a single compensation term lose the unit.
    assert!(!Certificate::Infeasible { y: vec![1.; 5] }.verify(&feasible));
}

#[test]
fn exact_box_cancellation_can_support_a_recession_witness() {
    let p = Problem::minimize(
        vec![-1.; 2],
        Csr::from_triplets(1, 2, [(0, 0, 0.1), (0, 1, -0.1)]).unwrap(),
        Bounds::equal_to(vec![0.]).unwrap(),
        Bounds::free(2),
    )
    .unwrap()
    .with_quadratic(laplacian())
    .unwrap();

    let ray = |x| Certificate::Unbounded {
        feasible: vec![1.1, x],
        direction: vec![1., 1.],
    };
    assert!(ray(1.1).verify(&p));
    assert!(!ray(1.1_f64.next_up()).verify(&p));
}

#[test]
fn scaled_conflicts_use_the_original_free_column_coefficients() {
    for s in [0.1, 1. / 3., 1.75 / 1024., 1536.] {
        let qp = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, s), (1, 1, s)]).unwrap(),
            Bounds::equal_to(vec![1., 2. * s]).unwrap(),
            Bounds::free(2),
        )
        .unwrap()
        .with_quadratic(laplacian())
        .unwrap();

        let socp = opposing(s, 1. + 1. / 1024., false);

        let exact = Certificate::Infeasible {
            y: vec![s, s, 1., -1.],
        };
        assert!(exact.verify(&socp));
        assert!(
            !Certificate::Infeasible {
                y: vec![s.next_down(), s, 1., -1.]
            }
            .verify(&socp)
        );
        assert!(
            Certificate::recover_conic_ray(&socp, &[s, s.next_up(), 1., -1.])
                .unwrap()
                .verify(&socp)
        );

        for precision in [Precision::F32, Precision::F64] {
            for p in [&qp, &socp] {
                let r = Solver::new(p, options(precision, 8, 128)).unwrap().solve();
                assert_eq!(
                    r.status,
                    Status::Infeasible,
                    "{precision}, scale {s}: {r:?}"
                );
                assert!(r.certificate.unwrap().verify(p));
            }
        }
    }
}
