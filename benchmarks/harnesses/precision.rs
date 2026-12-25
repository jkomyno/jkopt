//! Replay matched LP permutations and grade each returned point in original units.

use super::{
    Backend, CpuEngine, Device, Point, Precision, Products, Settings, Solver, Status, kkt,
    unit_sum_accuracy, unit_sums,
};
use crate::{Bounds, Csr, Problem, Sense, parse_mps};
use std::time::Instant;

pub(super) fn variable(key: &str, default: &str) -> String {
    std::env::var(format!("JKOPT_PANEL_{key}")).unwrap_or_else(|_| default.to_owned())
}

pub(super) fn input(name: &str) -> Problem {
    let root = variable("ROOT", ".cache/benchmarks");
    let suite = if name.starts_with("assignment-") {
        "assignment"
    } else {
        "netlib"
    };

    let path = format!("{root}/{suite}/{name}.mps");
    let text =
        std::fs::read_to_string(&path).unwrap_or_else(|err| panic!("{path} failed with {err}"));
    let model = parse_mps(&text).unwrap();
    assert!(
        model.integer_columns.is_empty() && model.indicators.is_empty(),
        "{name}"
    );
    assert!(
        model.problem.quadratic().is_none() && model.problem.cones().is_empty(),
        "{name}"
    );

    model.problem
}

pub(super) fn device() -> Device {
    match variable("DEVICE", "cpu").as_str() {
        "cpu" => Device::Cpu,
        "wgpu" => Device::Wgpu,
        "cuda" => Device::Cuda,
        other => panic!("unknown device {other}"),
    }
}

#[derive(Debug, Clone, Copy)]
enum Mode {
    Native(Precision),
    Reference,
    #[cfg(any(feature = "wgpu", feature = "cuda"))]
    Kernel(Precision),
}

fn modes(device: Device) -> Vec<(&'static str, Mode)> {
    let default = if device == Device::Cpu {
        "f64,f32,reference"
    } else {
        "f64,f32,mixed"
    };
    variable("MODES", default)
        .split(',')
        .map(|mode| match mode {
            "f64" => ("f64", Mode::Native(Precision::F64)),
            "f32" => ("f32", Mode::Native(Precision::F32)),
            "mixed" => ("mixed", Mode::Native(Precision::Mixed)),
            "reference" if device == Device::Cpu => ("reference", Mode::Reference),
            #[cfg(any(feature = "wgpu", feature = "cuda"))]
            "kernel-mixed" if device == Device::Cpu => {
                ("kernel-mixed", Mode::Kernel(Precision::Mixed))
            }
            #[cfg(any(feature = "wgpu", feature = "cuda"))]
            "kernel-f64" if device == Device::Cpu => ("kernel-f64", Mode::Kernel(Precision::F64)),
            #[cfg(any(feature = "wgpu", feature = "cuda"))]
            "kernel-f32" if device == Device::Cpu => ("kernel-f32", Mode::Kernel(Precision::F32)),
            other => panic!("invalid mode {other} for {device}"),
        })
        .collect()
}

// The reference and CubeCL CPU paths are test-only. Their setup includes
// replacing a CPU engine, so compare solve time separately.
fn session(p: &Problem, settings: Settings, mode: Mode) -> Result<Solver, super::SettingsError> {
    if let Mode::Native(precision) = mode {
        return Solver::new(
            p,
            Settings {
                precision,
                ..settings
            },
        );
    }

    let mut solver = Solver::new(p, settings)?;
    let Backend::Pdhg(pdhg) = &mut solver.backend else {
        unreachable!()
    };

    let (_, scaled) =
        super::Scaling::new(p.constraints(), p.row_bounds(), p.objective(), p.cones());
    pdhg.engine = match mode {
        Mode::Native(_) => unreachable!(),
        Mode::Reference => Box::new(CpuEngine::<f64>::new(
            &scaled.cast::<f32>().cast::<f64>(),
            1,
        )?),
        #[cfg(any(feature = "wgpu", feature = "cuda"))]
        Mode::Kernel(precision) => {
            use super::gpu::GpuEngine;

            let client = cubecl::Device::cpu()
                .expect("requires --features wgpu,cubecl/cpu")
                .client();

            solver.settings.precision = precision;

            match precision {
                Precision::F32 => Box::new(GpuEngine::<f32>::new(client, &scaled)),
                Precision::F64 => Box::new(GpuEngine::<f64>::new(client, &scaled)),
                Precision::Mixed => Box::new(GpuEngine::<f64, f32>::new(client, &scaled)),
            }
        }
    };
    Ok(solver)
}

fn permute(p: &Problem, mut seed: u64) -> Problem {
    let mut shuffle = |order: &mut [usize]| {
        for end in (1..order.len()).rev() {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            order.swap(end, (seed >> 32) as usize % (end + 1));
        }
    };

    let mut cols: Vec<_> = (0..p.num_vars()).collect();
    shuffle(&mut cols);
    let mut inverse = vec![0; cols.len()];

    for (new, &old) in cols.iter().enumerate() {
        inverse[old] = new;
    }

    let mut rows: Vec<_> = (0..p.num_rows()).collect();
    let bounds = p.row_bounds();

    for equality in [true, false] {
        let slots: Vec<_> = (0..rows.len())
            .filter(|&i| (bounds.lower()[i] == bounds.upper()[i]) == equality)
            .collect();
        let mut order = slots.clone();
        shuffle(&mut order);

        for (slot, old) in slots.into_iter().zip(order) {
            rows[slot] = old;
        }
    }

    let entries = rows.iter().enumerate().flat_map(|(i, &old)| {
        let (indices, values) = p.constraints().row(old);
        let inverse = &inverse;
        indices
            .iter()
            .zip(values)
            .map(move |(&j, &v)| (i, inverse[j as usize], v))
    });
    let matrix = Csr::from_triplets(rows.len(), cols.len(), entries).unwrap();
    let gather = |v: &[f64], order: &[usize]| order.iter().map(|&j| v[j]).collect::<Vec<_>>();
    let reorder = |b: &Bounds, order: &[usize]| {
        Bounds::new(gather(b.lower(), order), gather(b.upper(), order)).unwrap()
    };

    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let mut result = build(
        gather(p.objective(), &cols),
        matrix,
        reorder(bounds, &rows),
        reorder(p.var_bounds(), &cols),
    )
    .unwrap();
    result.set_offset(p.offset()).unwrap();
    result
}

#[test]
fn permuted_assignments_reach_both_tolerances() {
    check_permutations(Device::Cpu);
}

pub(super) fn check_permutations(device: Device) {
    let modes: &[Mode] = match device {
        Device::Cpu => &[
            Mode::Native(Precision::F32),
            Mode::Native(Precision::F64),
            Mode::Reference,
        ],
        _ => &[Mode::Native(Precision::Mixed)],
    };

    let n: usize = 5;
    let entries = (0..n * n).flat_map(|j| [(j / n, j, 1.), (n + j % n, j, 1.)]);
    let costs = vec![
        0.42, 0.51, 0.65, 0.38, 0.8, 0.5, 0.55, 0.07, 0.84, 0.2, 0.75, 0.54, 0.78, 0.32, 0.24,
        0.75, 0.42, 0.57, 0.62, 0.2, 0.87, 0.98, 0.55, 0.62, 0.39,
    ];

    let assignment = Problem::minimize(
        costs,
        Csr::from_triplets(2 * n, n * n, entries).unwrap(),
        Bounds::equal_to(vec![1.; 2 * n]).unwrap(),
        Bounds::nonnegative(n * n),
    )
    .unwrap();

    for seed in 1..=20 {
        let p = permute(&assignment, seed);

        for tolerance in [1e-6, 1e-8] {
            for &mode in modes {
                let settings = Settings {
                    device,
                    tolerance,
                    iteration_limit: 4096,
                    ..Settings::default()
                };
                let result = session(&p, settings, mode).unwrap().solve();
                assert_eq!(
                    result.status,
                    Status::Optimal,
                    "seed {seed} {tolerance} {mode:?} {:?} {}",
                    result.residuals,
                    result.iterations
                );
                let mut products = Products::default();
                let grade = kkt::evaluate(&p, &result.x, &result.y, &mut products);
                assert!(grade.worst() <= tolerance, "seed {seed}");
                assert!((grade.primal_objective - 1.62).abs() <= 2. * tolerance);
                let point = Point {
                    x: result.x,
                    y: result.y,
                };
                assert!(unit_sum_accuracy(&p, &point, &grade, &products, tolerance));
            }
        }
    }
}

fn measure(p: &Problem, settings: Settings, mode: Mode, sync: &impl Fn()) -> (String, bool) {
    let tolerance = settings.tolerance;

    sync();

    let setup = Instant::now();
    let mut solver = match session(p, settings, mode) {
        Ok(solver) => solver,
        Err(error) => {
            let us = setup.elapsed().as_micros();
            return (
                format!("{error:?}\t{us}\tNA\tNA\tNA\tfalse\tNA\tNA\tNA\tNA\tNA\tfalse\tfalse"),
                false,
            );
        }
    };

    sync();

    let setup_us = setup.elapsed().as_micros();
    let start = Instant::now();
    let result = solver.solve();

    sync();

    let solve_us = start.elapsed().as_micros();

    let mut point = Point {
        x: result.x,
        y: result.y,
    };

    let sign = p.sense().sign();

    for price in &mut point.y {
        *price *= sign;
    }

    let mut products = Products::default();
    let grade = kkt::evaluate(p, &point.x, &point.y, &mut products);
    let worst = grade.worst();
    let objective = sign * grade.primal_objective;
    let finite = point.x.iter().chain(&point.y).all(|v| v.is_finite())
        && objective.is_finite()
        && grade.dual_objective.is_finite()
        && worst.is_finite();

    if finite {
        assert_eq!(result.objective, objective);
        assert_eq!(result.residuals.primal, grade.primal);
        assert_eq!(result.residuals.dual, grade.dual);
        assert_eq!(result.residuals.gap, grade.gap);
    }

    let unit_ok = !unit_sums(p) || unit_sum_accuracy(p, &point, &grade, &products, tolerance);
    let verified = result.status == Status::Optimal && finite && worst <= tolerance && unit_ok;
    assert!(verified || result.status != Status::Optimal);
    let row = format!(
        "{:?}\t{setup_us}\t{solve_us}\t{}\t{}\t{finite}\t{objective}\t{}\t{}\t{}\t{worst}\t{unit_ok}\t{verified}",
        result.status, result.iterations, result.restarts, grade.primal, grade.dual, grade.gap
    );

    (row, verified)
}

#[test]
#[ignore = "requires local Netlib and assignment inputs"]
fn panel() {
    let device = device();
    let modes = modes(device);
    let require = variable("REQUIRE", "false").parse::<bool>().unwrap();
    let mut failures = 0;
    let seeds: u64 = variable("SEEDS", "20").parse().unwrap();
    let trials: usize = variable("TRIALS", "1").parse().unwrap();
    let limit: u64 = variable("LIMIT", "300000").parse().unwrap();
    let tolerances: Vec<f64> = variable("TOLERANCES", "1e-6,1e-8")
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert!(trials > 0 && limit > 0);
    assert!(tolerances.iter().all(|t| t.is_finite() && *t > 0.));

    #[cfg(any(feature = "wgpu", feature = "cuda"))]
    let client = (device != Device::Cpu)
        .then(|| super::block_on(super::gpu::client(device)).ok())
        .flatten();

    let sync = || {
        #[cfg(any(feature = "wgpu", feature = "cuda"))]
        if let Some(client) = &client {
            super::block_on(client.sync()).expect("synchronize benchmark device");
        }
    };

    let settings = |tolerance| Settings {
        device,
        tolerance,
        iteration_limit: limit,
        check_every: 64,
        ..Settings::default()
    };

    println!(
        "precision\tname\tseed\ttolerance\ttrial\tdevice\tmode\tlimit\trows\tcols\tnnz\tstatus\tsetup_us\tsolve_us\titerations\trestarts\tfinite\tobjective\tprimal\tdual\tgap\tworst\tunit_ok\tverified"
    );

    for name in variable("INPUTS", "afiro,sc50a,sc50b,assignment-64").split(',') {
        let p = input(name);
        let (rows, cols, nnz) = (p.num_rows(), p.num_vars(), p.constraints().nnz());

        for &(_, mode) in &modes {
            measure(&p, settings(tolerances[0]), mode, &sync);
        }

        for seed in u64::from(seeds != 0)..=seeds {
            let shuffled = (seed != 0).then(|| permute(&p, seed));
            let problem = shuffled.as_ref().unwrap_or(&p);

            for (index, &tolerance) in tolerances.iter().enumerate() {
                for trial in 1..=trials {
                    let reverse = (seed as usize ^ index ^ trial) & 1 != 0;

                    for i in 0..modes.len() {
                        let (label, mode) = modes[if reverse { modes.len() - 1 - i } else { i }];
                        let (record, verified) = measure(problem, settings(tolerance), mode, &sync);
                        failures += usize::from(!verified);

                        println!(
                            "precision\t{name}\t{seed}\t{tolerance}\t{trial}\t{device}\t{label}\t{limit}\t{rows}\t{cols}\t{nnz}\t{record}"
                        );
                    }
                }
            }
        }
    }

    assert!(!require || failures == 0, "{failures} unverified results");
}

// Sampling forces a device round trip. Keep it out of the timed runs.
#[cfg(all(feature = "hooks", any(feature = "wgpu", feature = "cuda")))]
#[test]
#[ignore = "requires a GPU and local benchmark inputs"]
fn memory() {
    use super::{block_on, gpu};
    use cubecl::MemoryScope;

    let device = device();
    let client = block_on(gpu::client(device)).expect("set JKOPT_PANEL_DEVICE to wgpu or cuda");
    let limit = variable("LIMIT", "512").parse().unwrap();
    let sample = || client.memory_report(MemoryScope::CurrentStream).usage();

    println!(
        "allocator\tname\tdevice\tmode\tstatus\titerations\tbatches\tidle_bytes\tpeak_bytes\tpeak_reserved"
    );

    for name in variable(
        "INPUTS",
        "afiro,sc50a,sc50b,assignment-64,assignment-256,assignment-708",
    )
    .split(',')
    {
        let p = input(name);

        for (label, mode) in modes(device) {
            let settings = Settings {
                device,
                iteration_limit: limit,
                tolerance: 1e-8,
                ..Settings::default()
            };

            block_on(client.sync()).unwrap();

            let idle = sample().bytes_in_use;
            let mut solver = match session(&p, settings, mode) {
                Ok(solver) => solver,
                Err(error) => {
                    println!(
                        "allocator\t{name}\t{device}\t{label}\t{error:?}\tNA\tNA\t{idle}\tNA\tNA"
                    );
                    continue;
                }
            };
            block_on(client.sync()).unwrap();

            let mut batches = 0;
            let mut peak = sample();
            let mut record = || {
                let current = sample();
                peak.bytes_in_use = peak.bytes_in_use.max(current.bytes_in_use);
                peak.bytes_reserved = peak.bytes_reserved.max(current.bytes_reserved);
            };

            let result = solver
                .solve_with_hook(|_, _| {
                    batches += 1;

                    record();
                    true
                })
                .unwrap();
            block_on(client.sync()).unwrap();

            record();
            println!(
                "allocator\t{name}\t{device}\t{label}\t{:?}\t{}\t{batches}\t{idle}\t{}\t{}",
                result.status, result.iterations, peak.bytes_in_use, peak.bytes_reserved
            );
        }
    }
}
