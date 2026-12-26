//! Paired timing of devices on a dense assignment LP.
//!
//! Add `--updates` to compare fresh and reused library sessions on changing
//! costs. One CPU thread uses automatic f64 selection, other requests use f32 PDHG.
//! Supply `--cost-file PATH` from `scripts/assignment_updates.py` for random
//! objectives with independent optima. File parsing is outside the timer.
//! Add `--session-only` to include first use in a single session. The last
//! column then includes the independent check of sums and original costs.
//!
//! Assigning `n` workers to `n` jobs at minimum cost is an LP with `n²`
//! variables, `2n` equality rows and `2n²` nonzeros, so one number scales it
//! to any size. Costs are seeded, and the optimum is integral, which makes
//! the answer easy to sanity-check: each worker gets one job.
//!
//! Devices take turns on the same problem, so drift in machine load hits
//! them alike. `cpu:8` names the CPU on eight threads. Run
//! `cargo bench --bench assignment --features wgpu,threads -- --size 708 --devices cpu,cpu:8,wgpu`.

use jkopt::{Bounds, Csr, Device, Precision, Problem, Settings, Solver, Status};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::time::{Duration, Instant};

/// A small deterministic generator, so costs are the same on every run.
struct Random(u64);

impl Random {
    /// A value in `[0, 1)`.
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        #[allow(clippy::cast_precision_loss)]
        let unit = (self.0 >> 11) as f64 / (1_u64 << 53) as f64;
        unit
    }
}

/// The assignment LP of `size` workers and jobs. Variable `size * w + j`
/// assigns worker `w` to job `j`.
fn assignment(size: usize, seed: u64) -> Problem {
    let mut random = Random(seed);
    let costs = (0..size * size).map(|_| random.unit()).collect();
    let entries = (0..size * size).flat_map(|var| {
        let (worker, job) = (var / size, var % size);
        [(worker, var, 1.0), (size + job, var, 1.0)]
    });
    let constraints = Csr::from_triplets(2 * size, size * size, entries).expect("valid entries");

    Problem::minimize(
        costs,
        constraints,
        Bounds::equal_to(vec![1.0; 2 * size]).expect("finite bounds"),
        Bounds::nonnegative(size * size),
    )
    .expect("consistent dimensions")
}

/// How a participant is named in the output: the CPU with its threads.
fn label(device: Device, threads: usize) -> String {
    match device {
        Device::Cpu => format!("cpu:{threads}"),
        other => other.to_string(),
    }
}

fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}

fn main() -> Result<(), String> {
    let mut size = 708_usize;
    let mut updates = false;
    let mut session_only = false;
    let mut cost_file = None;
    let mut pairs = 3_usize;
    let mut devices = vec![(Device::Cpu, 1)];
    let mut settings = Settings {
        precision: Precision::F32,
        ..Settings::default()
    };
    let mut args = std::env::args().skip(1).filter(|arg| arg != "--bench");

    while let Some(arg) = args.next() {
        if arg == "--updates" {
            updates = true;
            continue;
        }
        if arg == "--session-only" {
            session_only = true;
            continue;
        }

        let value = args.next().ok_or_else(|| format!("{arg} needs a value"))?;
        let bad = |error: &dyn std::fmt::Display| format!("{arg} {value:?}: {error}");

        match arg.as_str() {
            "--size" => size = value.parse().map_err(|e| bad(&e))?,
            "--pairs" => pairs = value.parse().map_err(|e| bad(&e))?,
            "--tolerance" => settings.tolerance = value.parse().map_err(|e| bad(&e))?,
            "--check-every" => settings.check_every = value.parse().map_err(|e| bad(&e))?,
            "--iteration-limit" => settings.iteration_limit = value.parse().map_err(|e| bad(&e))?,
            "--cost-file" => cost_file = Some(value),
            "--devices" => {
                devices = value
                    .split(',')
                    .map(|device| match device.split_once(':') {
                        None if device == "cpu" => Ok((Device::Cpu, 1)),
                        None if device == "wgpu" => Ok((Device::Wgpu, 1)),
                        None if device == "cuda" => Ok((Device::Cuda, 1)),
                        Some(("cpu", threads)) => {
                            Ok((Device::Cpu, threads.parse().map_err(|e| bad(&e))?))
                        }
                        _ => Err(bad(&"expected cpu, cpu:<threads>, wgpu or cuda")),
                    })
                    .collect::<Result<_, _>>()?;
            }
            _ => return Err(format!("unknown option {arg}")),
        }
    }

    if size == 0 || pairs == 0 || devices.is_empty() {
        return Err("size, pairs and devices must not be empty".to_owned());
    }

    if updates {
        let input = cost_file
            .map(File::open)
            .transpose()
            .map_err(|e| e.to_string())?;
        return changed_costs(size, pairs, &devices, settings, input, session_only);
    }

    if session_only {
        return Err("--session-only requires --updates".to_owned());
    }

    if cost_file.is_some() {
        return Err("--cost-file requires --updates".to_owned());
    }

    let problem = assignment(size, 1);
    eprintln!(
        "assignment of {size}: {} variables, {} rows, {} nonzeros, {} at tolerance {:e}",
        problem.num_vars(),
        problem.num_rows(),
        problem.constraints().nnz(),
        settings.precision,
        settings.tolerance,
    );
    println!("round\tdevice\tstatus\titerations\trestarts\tseconds\tms_per_iteration\tobjective");
    let mut seconds = vec![Vec::new(); devices.len()];

    for round in 0..pairs {
        for (&(device, threads), seconds) in devices.iter().zip(&mut seconds) {
            let settings = Settings {
                device,
                threads,
                ..settings.clone()
            };
            // A new session each time: the comparison is between cold solves.
            let mut solver = Solver::new(&problem, settings).map_err(|error| error.to_string())?;
            let solution = solver.solve();
            let elapsed = solution.solve_time.as_secs_f64();
            #[allow(clippy::cast_precision_loss)]
            let per_iteration = 1e3 * elapsed / solution.iterations.max(1) as f64;
            println!(
                "{round}\t{}\t{:?}\t{}\t{}\t{elapsed:.4}\t{per_iteration:.4}\t{:.8e}",
                label(device, threads),
                solution.status,
                solution.iterations,
                solution.restarts,
                solution.objective,
            );
            seconds.push(elapsed);
        }
    }

    let medians: Vec<f64> = seconds.iter_mut().map(|s| median(s)).collect();

    for (&(device, threads), median) in devices.iter().zip(&medians) {
        eprintln!(
            "{}: median {median:.3} s, {:.2} times the first device",
            label(device, threads),
            median / medians[0]
        );
    }
    Ok(())
}

fn read_costs(line: &str, n: usize) -> Result<(Vec<f64>, f64), String> {
    let mut fields = line.split_ascii_whitespace().map(|s| {
        s.parse::<u64>()
            .map_err(|_| "expected unsigned integer costs".to_owned())
    });

    let missing = || "missing scale or optimum".to_owned();
    let scale = fields.next().ok_or_else(missing)??;
    let optimum = fields.next().ok_or_else(missing)??;

    if !matches!(scale, 32 | 65_536) || !(n as u64..=scale * n as u64).contains(&optimum) {
        return Err("invalid scale or optimum".to_owned());
    }

    let mut costs = Vec::with_capacity(n * n);

    for value in fields {
        let v = value?;

        if v == 0 || v > scale || costs.len() >= n * n {
            return Err("cost out of range or too many costs".to_owned());
        }
        costs.push(v as f64 / scale as f64);
    }
    if costs.len() != n * n {
        return Err("incomplete cost matrix".to_owned());
    }

    Ok((costs, optimum as f64 / scale as f64))
}

// Shift a permutation of planted row minima. Since the minimum in every
// row is one and their columns differ, the exact optimum is n. Audit the
// point independently, including all worker and job sums and original costs.
fn changed_costs(
    n: usize,
    rounds: usize,
    devices: &[(Device, usize)],
    settings: Settings,
    input: Option<File>,
    session_only: bool,
) -> Result<(), String> {
    let mut records = input.map(|file| BufReader::new(file).lines());
    let mut problem = assignment(n, 1);
    let mut sessions: Vec<Option<Solver>> = devices.iter().map(|_| None).collect();
    let mut random = Random(8129);

    let extra = if session_only {
        "\taudited_microseconds"
    } else {
        ""
    };

    println!(
        "size\tround\tdevice\tprecision\tmode\tstatus\titerations\tmicroseconds\tviolation\tobjective_error\tchecked{extra}"
    );
    for round in 0..rounds {
        let (cost, optimum) = if let Some(lines) = &mut records {
            let line = lines
                .next()
                .ok_or_else(|| format!("no costs for round {round}"))?
                .map_err(|e| e.to_string())?;
            read_costs(&line, n)?
        } else {
            let cost = (0..n * n)
                .map(|k| {
                    if k % n == (k / n + round) % n {
                        1.
                    } else {
                        1.25 + random.unit()
                    }
                })
                .collect();

            (cost, n as f64)
        };
        problem.set_objective(cost).map_err(|e| e.to_string())?;

        for i in 0..devices.len() {
            let index = (round + i) % devices.len();
            let (device, threads) = devices[index];
            let precision = if device == Device::Cpu && threads == 1 {
                Precision::F64
            } else {
                Precision::F32
            };

            let opts = Settings {
                device,
                threads,
                precision,
                time_limit: Some(Duration::from_secs(3)),
                ..settings.clone()
            };

            for reuse in [round % 2 == 1, round % 2 == 0] {
                if session_only && !reuse {
                    continue;
                }

                let mode = if reuse { "session" } else { "cold" };
                let start = Instant::now();
                let mut fresh = None;
                let slot = if reuse {
                    &mut sessions[index]
                } else {
                    &mut fresh
                };

                if let Some(s) = slot {
                    s.set_objective(problem.objective().to_vec())
                        .map_err(|e| e.to_string())?;
                } else {
                    *slot =
                        Some(Solver::new_lp(&problem, opts.clone()).map_err(|e| e.to_string())?);
                }
                let s = slot.as_mut().expect("session just initialized").solve();
                let elapsed = start.elapsed();
                let micros = elapsed.as_micros();

                let mut sums = vec![0.; 2 * n];
                let mut worst = 0_f64;
                let mut objective = 0.;

                for (j, (&x, &c)) in s.x.iter().zip(problem.objective()).enumerate() {
                    sums[j / n] += x;
                    sums[n + j % n] += x;
                    worst = worst.max(-x);
                    objective += c * x;
                }
                for v in sums {
                    worst = worst.max((v - 1.).abs());
                }

                let error = (objective / optimum - 1.).abs();
                let audited = start.elapsed();
                let checked = s.status == Status::Optimal
                    && elapsed <= Duration::from_secs(3)
                    && (!session_only || audited <= Duration::from_secs(3))
                    && s.x.len() == n * n
                    && error <= settings.tolerance
                    && worst <= settings.tolerance;

                let extra = if session_only {
                    format!("\t{}", audited.as_micros())
                } else {
                    String::new()
                };

                println!(
                    "{n}\t{round}\t{}\t{precision}\t{mode}\t{:?}\t{}\t{micros}\t{worst:e}\t{error:e}\t{checked}{extra}",
                    label(device, threads),
                    s.status,
                    s.iterations
                );
            }
        }
    }
    Ok(())
}
