//! Mixed-integer conic regression tests.

use jkopt::{
    Bounds, Control, Csr, Device, MilpError, MilpStatus, MisocpMethod, Precision, Problem,
    SecondOrderCone, Settings, solve_misocp,
};

const METHODS: [MisocpMethod; 2] = [MisocpMethod::OuterApproximation, MisocpMethod::Separated];

fn settings() -> Settings {
    Settings {
        tolerance: 1e-6,
        ..Settings::default()
    }
}

fn column_layouts(p: Problem, integers: std::ops::Range<usize>) -> [(Problem, Vec<usize>); 3] {
    let n = p.num_vars();
    let interleaved: Vec<_> = (0..n).step_by(2).rev().chain((1..n).step_by(2)).collect();
    let reversed: Vec<_> = (0..n).rev().collect();
    let mixed = reorder_columns(&p, integers.clone(), &interleaved);
    let mirror = reorder_columns(&p, integers.clone(), &reversed);

    [(p, integers.collect()), mixed, mirror]
}

fn reorder_columns(
    p: &Problem,
    integers: std::ops::Range<usize>,
    position: &[usize],
) -> (Problem, Vec<usize>) {
    let n = p.num_vars();
    let permute = |values: &[f64]| {
        let mut reordered = vec![0.; n];

        for (&j, &v) in position.iter().zip(values) {
            reordered[j] = v;
        }
        reordered
    };

    let mut entries = Vec::new();

    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);
        entries.extend(
            cols.iter()
                .zip(a)
                .map(|(&j, &v)| (r, position[j as usize], v)),
        );
    }

    let a = Csr::from_triplets(p.num_rows(), n, entries).unwrap();
    let vars = Bounds::new(
        permute(p.var_bounds().lower()),
        permute(p.var_bounds().upper()),
    )
    .unwrap();

    let build = match p.sense() {
        jkopt::Sense::Minimize => Problem::minimize,
        jkopt::Sense::Maximize => Problem::maximize,
    };

    let other = build(permute(p.objective()), a, p.row_bounds().clone(), vars)
        .unwrap()
        .with_cones(p.cones().to_vec())
        .unwrap()
        .with_offset(p.offset())
        .unwrap();

    let ids = integers.map(|j| position[j]).collect();

    (other, ids)
}

fn check_optimum(p: &Problem, ids: &[usize], s: &jkopt::MisocpSolution, optimum: f64) {
    assert_eq!(s.status, MilpStatus::Optimal, "{s:?} vs {optimum}");
    let point = s.incumbent.as_ref().unwrap();
    let bound = s.best_bound.unwrap();
    assert!(point.violation < 1e-8, "{s:?}");
    assert!(ids.iter().all(|&j| point.x[j].fract() == 0.), "{point:?}");
    assert!(
        (p.objective_value(&point.x) - optimum).abs() < 1e-7,
        "{s:?} vs {optimum}"
    );
    assert!(
        (point.objective - optimum).abs() < 1e-7,
        "{s:?} vs {optimum}"
    );
    assert!(
        p.sense().sign() * (optimum - bound) >= -1e-10,
        "{s:?} vs {optimum}"
    );
    assert!(
        (point.objective - bound).abs() <= settings().tolerance * point.objective.abs().max(1.),
        "{s:?}"
    );
}

fn check_outer_approximation(p: Problem, integers: std::ops::Range<usize>, optimum: f64) {
    for (p, ids) in column_layouts(p, integers) {
        for method in [MisocpMethod::Auto, MisocpMethod::OuterApproximation] {
            let options = Settings {
                tolerance: 1e-9,
                ..settings()
            };
            let s = solve_misocp(&p, &ids, options, 1000, method).unwrap();
            check_optimum(&p, &ids, &s, optimum);
            assert!(s.cuts > 0, "{method:?} {s:?}");
        }
    }
}

// Maximize x + y over the disk of radius 2 with x integral.
fn disk() -> Problem {
    Problem::maximize(
        vec![1., 1.],
        Csr::from_triplets(3, 2, [(1, 0, 1.), (2, 1, 1.)]).unwrap(),
        Bounds::free(3),
        Bounds::new(vec![-3.; 2], vec![3.; 2]).unwrap(),
    )
    .unwrap()
    .with_offset(5.)
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, vec![2., 0., 0.]).unwrap()])
    .unwrap()
}

#[test]
fn separates_fractional_circle_and_keeps_original_objective() {
    for method in METHODS {
        let r = solve_misocp(&disk(), &[0, 0], settings(), 1000, method).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal, "{r:?}");
        let p = r.incumbent.unwrap();
        assert_eq!(p.x.len(), 2);
        assert_eq!(p.x[0], 1.);
        assert!((p.objective - (6. + 3_f64.sqrt())).abs() < 2e-6);
        assert!(p.x[0].hypot(p.x[1]) <= 2. + 1e-6);
        assert!(r.best_bound.unwrap() >= p.objective - 1e-7);
        assert!(r.cuts > 0);
    }
}

#[test]
fn infeasible_integer_cone_with_feasible_relaxation() {
    let model = Problem::minimize(
        vec![1.],
        Csr::from_triplets(3, 1, [(1, 0, 1.)]).unwrap(),
        Bounds::free(3),
        Bounds::new(vec![0.], vec![1.]).unwrap(),
    )
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, vec![0.6, -0.5, 0.5]).unwrap()])
    .unwrap();

    for method in METHODS {
        let r = solve_misocp(&model, &[0], settings(), 100, method).unwrap();
        assert_eq!(r.status, MilpStatus::Infeasible, "{r:?}");
        assert!(r.incumbent.is_none());
    }
}

#[test]
fn shared_limits_never_publish_the_box_relaxation() {
    let control = Control::new();

    for (limit, expected) in [(0, MilpStatus::NodeLimit), (1, MilpStatus::NodeLimit)] {
        let r = solve_misocp(
            &disk(),
            &[0],
            Settings {
                control: Some(control.clone()),
                ..settings()
            },
            limit,
            METHODS[0],
        )
        .unwrap();
        assert_eq!(r.status, expected, "{r:?}");
        assert!(r.nodes <= limit);
        assert!(r.incumbent.is_none());
        assert_eq!(control.progress().incumbent, None);
    }

    control.cancel();
    let r = solve_misocp(
        &disk(),
        &[0],
        Settings {
            control: Some(control),
            ..settings()
        },
        100,
        METHODS[0],
    )
    .unwrap();
    assert_eq!(r.status, MilpStatus::Interrupted);
}

#[test]
fn tightening_a_nearly_tangent_cut_preserves_the_checked_budgeted_point() {
    // At x = 1 the cone excess fits 1e-9 but the objective misses
    // 100*sqrt(1 - v²) - 99 by more than 6e-8.
    let v = 3.5e-5_f64;
    let p = Problem::maximize(
        vec![100., 0.],
        Csr::from_triplets(3, 2, [(1, 0, 1.)]).unwrap(),
        Bounds::free(3),
        Bounds::new(vec![0.; 2], vec![2., 1.]).unwrap(),
    )
    .unwrap()
    .with_offset(-99.)
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(0, vec![1., 0., v]).unwrap()])
    .unwrap();

    let optimum = 100. * (1. - v * v).sqrt() - 99.;

    for steps in [4, 100] {
        let options = Settings {
            iteration_limit: steps,
            tolerance: 1e-9,
            ..settings()
        };
        let r = solve_misocp(&p, &[1], options, 2, MisocpMethod::OuterApproximation).unwrap();

        assert!(r.nodes <= 2 && r.iterations <= steps);
        let point = r.incumbent.as_ref().unwrap();
        assert!(point.violation <= 1e-9);
        assert!(r.best_bound.unwrap() >= point.objective - 1e-12);

        if steps == 100 {
            assert_eq!(r.status, MilpStatus::Optimal, "{r:?}");
            assert!((point.objective - optimum).abs() <= 1e-9, "{r:?}");
        }
    }
}

#[test]
fn validates_inputs_and_device() {
    assert!(matches!(
        solve_misocp(&disk(), &[2], settings(), 10, METHODS[0]),
        Err(MilpError::InvalidColumn(2))
    ));
    let bad = Settings {
        device: Device::CpuGrid { rows: 1, cols: 1 },
        precision: Precision::F32,
        ..settings()
    };
    assert!(solve_misocp(&disk(), &[0], bad, 10, METHODS[0]).is_err());
}

#[test]
fn integer_disk_matches_enumeration() {
    for k in 1..=16 {
        let radius = (k as f64 + 0.2).sqrt();
        let p = Problem::minimize(
            vec![-2., -3.],
            Csr::from_triplets(4, 2, [(0, 0, 1.), (0, 1, 1.), (2, 0, 1.), (3, 1, 1.)]).unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY; 4],
                vec![4., f64::INFINITY, f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(vec![-4.; 2], vec![4.; 2]).unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(1, vec![radius, 0., 0.]).unwrap()])
        .unwrap();

        let optimum = (-4..=4)
            .flat_map(|x| (-4..=4).map(move |y| (x, y)))
            .filter(|&(x, y)| x * x + y * y <= k && x + y <= 4)
            .map(|(x, y)| -2 * x - 3 * y)
            .min()
            .unwrap();

        for method in METHODS {
            let r = solve_misocp(&p, &[0, 1], settings(), 1000, method).unwrap();
            assert_eq!(r.status, MilpStatus::Optimal, "k={k} {method:?} {r:?}");
            assert_eq!(r.incumbent.unwrap().objective, optimum as f64);
        }
    }
}

fn check_seed(device: Device) {
    let opts = Settings {
        device,
        precision: Precision::F32,
        ..settings()
    };
    let r = solve_misocp(&disk(), &[0], opts, 1000, METHODS[0]).unwrap();
    assert_eq!(r.status, MilpStatus::Optimal, "{r:?}");
    assert!(r.iterations > 0);
    assert!((r.incumbent.unwrap().objective - (6. + 3_f64.sqrt())).abs() < 2e-6);
}

#[test]
fn mixed_precision_seed_only_proposes_cuts() {
    check_seed(Device::Cpu);
}

#[cfg(feature = "wgpu")]
#[test]
#[ignore = "requires a native wgpu adapter"]
fn wgpu_seed() {
    check_seed(Device::Wgpu);
}

#[cfg(feature = "cuda")]
#[test]
#[ignore = "requires an NVIDIA CUDA device"]
fn cuda_seed() {
    check_seed(Device::Cuda);
}

// min sum x + 8 y, 4 x y >= 4, x integer, x1 + 2 x2 <= 7.
#[test]
fn coupled_reciprocals_recover_an_integer_point() {
    let a = Csr::from_triplets(
        7,
        4,
        [
            (0, 0, 1.),
            (0, 2, 2.),
            (1, 0, 1.),
            (1, 1, 1.),
            (2, 0, 1.),
            (2, 1, -1.),
            (4, 2, 1.),
            (4, 3, 1.),
            (5, 2, 1.),
            (5, 3, -1.),
        ],
    )
    .unwrap();

    let mut upper = vec![f64::INFINITY; 7];
    upper[0] = 7.;
    let cone = |i| SecondOrderCone::new(i, vec![0., 0., 2.]).unwrap();
    let p = Problem::minimize(
        vec![1., 8., 1., 8.],
        a,
        Bounds::at_most(upper).unwrap(),
        Bounds::nonnegative(4),
    )
    .unwrap()
    .with_cones(vec![cone(1), cone(4)])
    .unwrap();
    let r = solve_misocp(&p, &[0, 2], settings(), 1, MisocpMethod::Auto).unwrap();
    assert_eq!(r.status, MilpStatus::Optimal, "{r:?}");
    let pt = r.incumbent.unwrap();
    assert!((pt.objective - 35. / 3.).abs() < 1e-8, "{pt:?}");
    assert!(r.best_bound.unwrap() <= pt.objective);
}

#[test]
fn reciprocal_cost_respects_strict_integer_domain() {
    let a = Csr::from_triplets(
        4,
        2,
        [(0, 0, 1.), (1, 0, 1.), (1, 1, 1.), (2, 0, 1.), (2, 1, -1.)],
    )
    .unwrap();

    let mut upper = vec![f64::INFINITY; 4];
    upper[0] = 2.;
    let p = Problem::minimize(
        vec![2., 1.],
        a,
        Bounds::at_most(upper).unwrap(),
        Bounds::new(vec![1.000000001, 0.], vec![2., f64::INFINITY]).unwrap(),
    )
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(1, vec![0., 0., 2.]).unwrap()])
    .unwrap();
    let r = solve_misocp(&p, &[0], settings(), 100, MisocpMethod::Auto).unwrap();
    assert_eq!(r.status, MilpStatus::Optimal, "{r:?}");
    assert_eq!(r.incumbent.unwrap().x[0], 2.);
}

// Two clients, distinct prices on each route, both fixed and switched
// epigraph scales. The site indices are deliberately reversed at solve time.
fn shipping(fees: &[f64], switched: bool, blocked: bool) -> Problem {
    let n = fees.len();
    let mut c = fees.to_vec();
    c.resize(7 * n, 0.);
    let mut entries = vec![];

    let mut lo = vec![f64::NEG_INFINITY; 12 * n + 2];

    let mut hi = vec![f64::INFINITY; 12 * n + 2];
    let mut cones = Vec::new();

    for i in 0..n {
        hi[i] = 1.;
        entries.push((i, i, 1.));

        for j in 0..2 {
            let k = i * 2 + j;
            let x = n + 3 * k;
            let t = x + 1;
            let h = x + 2;
            c[t] = ((i * 3 + j * 5) % 7 + 1) as f64;
            let demand = n + j;
            entries.push((demand, x, 1.));
            lo[demand] = 1.;
            hi[demand] = 1.;
            let r = n + 2 + 5 * k;
            hi[r] = 0.;
            entries.extend([(r, x, 1.), (r, i, -1.), (r + 1, h, 2.)]);

            if switched {
                entries.push((r + 1, i, -1.));
            }
            hi[r + 1] = if switched { 0. } else { 1. };
            lo[r + 1] = hi[r + 1];
            entries.extend([
                (r + 2, t, 1.),
                (r + 2, h, 1.),
                (r + 3, h, 1.),
                (r + 3, t, -1.),
                (r + 4, x, 1.),
            ]);
            cones.push(SecondOrderCone::new(r + 2, vec![0.; 3]).unwrap());
        }
    }
    if blocked {
        entries.push((11 * n + 2, 0, 1.));
        hi[11 * n + 2] = 0.;
    }
    Problem::minimize(
        c,
        Csr::from_triplets(lo.len(), 7 * n, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::nonnegative(7 * n),
    )
    .unwrap()
    .with_offset(-3.)
    .unwrap()
    .with_cones(cones)
    .unwrap()
}

#[test]
fn quadratic_shipping_matches_every_opening_subset() {
    for n in 2..=8 {
        for trial in 0..8 {
            let fees: Vec<_> = (0..n)
                .map(|i| ((trial + i * 5) % 11) as f64 * 0.16)
                .collect();
            let p = shipping(&fees, trial % 2 == 1, false);
            let mut optimum = f64::INFINITY;

            for set in 1..1 << n {
                let active = || (0..n).filter(|i| set & (1 << i) != 0);
                let mut cost = active().map(|i| fees[i]).sum::<f64>() - 3.;

                for j in 0..2 {
                    cost += 1.
                        / active()
                            .map(|i| 2. / p.objective()[n + 3 * (2 * i + j) + 1])
                            .sum::<f64>();
                }

                optimum = optimum.min(cost);
            }
            let ids: Vec<_> = (0..n).rev().collect();
            let r = solve_misocp(&p, &ids, settings(), 2000, MisocpMethod::Auto).unwrap();
            assert_eq!(r.status, MilpStatus::Optimal, "{n} {trial} {r:?}");
            assert!(r.best_bound.unwrap() <= optimum + 1e-12);
            assert!((r.incumbent.unwrap().objective - optimum).abs() < 1e-10);
        }
    }
}

#[test]
fn shipping_checks_omitted_rows_and_open_nodes() {
    let p = shipping(&[0., 3., 5.], false, true);
    let r = solve_misocp(&p, &[0, 1, 2], settings(), 1, MisocpMethod::Auto).unwrap();
    assert_ne!(r.status, MilpStatus::Optimal);
    assert!(r.incumbent.is_none_or(|pt| pt.x[0] == 0.));
    assert!(r.nodes <= 1);
}

// Binary activations share a denominator d = 1 + x + 2y + 3z.
// Epigraph values bound 1/d, x/d, y/d, z/d respectively.
#[test]
fn shared_denominator_respects_cardinality_and_objective_offset() {
    for cap in [1, 2, 3] {
        let mut cost = vec![0.; 20];
        cost[4..8].copy_from_slice(&[11., 0.25, 1., 2.]);
        let mut entries = vec![
            (0, 0, 1.),
            (0, 1, 1.),
            (0, 2, 1.),
            (1, 3, 1.),
            (1, 0, -1.),
            (1, 1, -2.),
            (1, 2, -3.),
        ];

        let mut lo = vec![0.; 26];
        let mut hi = lo.clone();
        lo[0] = f64::NEG_INFINITY;
        hi[0] = cap as f64;
        lo[1] = 1.;
        hi[1] = 1.;
        let mut cones = vec![];

        for k in 0..4 {
            let j = 8 + 3 * k;
            let r = 2 + 3 * k;
            entries.extend([
                (r, 3, 1.),
                (r, j, -1.),
                (r + 1, 4 + k, 1.),
                (r + 1, j + 1, -1.),
            ]);

            if k == 0 {
                entries.push((r + 2, j + 2, 1.));
                lo[r + 2] = 2.;
                hi[r + 2] = 2.;
            } else {
                entries.extend([(r + 2, j + 2, -1.), (r + 2, k - 1, 2.)]);
            }
            let start = 14 + 3 * k;
            entries.extend([
                (start, j, 1.),
                (start, j + 1, 1.),
                (start + 1, j, 1.),
                (start + 1, j + 1, -1.),
                (start + 2, j + 2, 1.),
            ]);
            lo[start..start + 3].fill(f64::NEG_INFINITY);
            hi[start..start + 3].fill(f64::INFINITY);
            cones.push(SecondOrderCone::new(start, vec![0.; 3]).unwrap());
        }

        let mut upper = vec![f64::INFINITY; 20];
        upper[..3].fill(1.);
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(26, 20, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 20], upper).unwrap(),
        )
        .unwrap()
        .with_offset(-1.)
        .unwrap()
        .with_cones(cones)
        .unwrap();

        let best = (0_u32..8)
            .filter(|s| s.count_ones() <= cap)
            .map(|s| {
                let x = (s & 1) as f64;
                let y = ((s >> 1) & 1) as f64;
                let z = ((s >> 2) & 1) as f64;
                (11. + 0.25 * x + y + 2. * z) / (1. + x + 2. * y + 3. * z) - 1.
            })
            .fold(f64::INFINITY, f64::min);

        let r = solve_misocp(&p, &[2, 0, 1], settings(), 64, MisocpMethod::Auto).unwrap();
        assert_eq!(r.status, MilpStatus::Optimal, "{cap} {r:?}");
        assert!(r.best_bound.unwrap() <= best + 1e-12);
        assert!((r.incumbent.unwrap().objective - best).abs() < 1e-10);
    }
}

#[path = "misocp/portfolio.rs"]
mod portfolio;

#[path = "misocp/service.rs"]
mod service;

#[path = "misocp/dispatch.rs"]
mod dispatch;
