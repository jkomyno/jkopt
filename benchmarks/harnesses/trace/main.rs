//! Worker for scripts/trace_solvers.py and bench/solve.py. Only repeat solves
//! in the sampling process. An optional previous QP seeds a warm cost and row
//! bound update. `JKOPT_DEVICE`, `JKOPT_PRECISION`, `JKOPT_METHOD` and `JKOPT_THREADS`
//! override the default settings. A final path on relaxation runs saves a
//! sparse witness for independent replay after the solve.

#[path = "../cone_input.rs"]
mod cone_input;
#[path = "../point.rs"]
mod point;

use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use jkopt::{Certificate, Device, Precision, Settings, Solver, Status};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();

    if let [flag, device] = args.as_slice()
        && flag == "--probe"
    {
        match device.as_str() {
            #[cfg(feature = "wgpu")]
            "wgpu" => {
                use cubecl::wgpu::wgpu::DeviceType;
                use cubecl::wgpu::{AutoGraphicsApi, WgpuDevice, WgpuDeviceKind, init_setup};

                let device = WgpuDevice::new(WgpuDeviceKind::DefaultDevice);
                let setup = init_setup::<AutoGraphicsApi>(&device, Default::default());
                let info = setup.adapter.get_info();

                if !matches!(
                    info.device_type,
                    DeviceType::DiscreteGpu | DeviceType::IntegratedGpu | DeviceType::VirtualGpu
                ) {
                    return Err("no hardware GPU".into());
                }

                println!("{:?} {}", info.backend, info.name);
                return Ok(());
            }
            #[cfg(feature = "cuda")]
            "cuda" => {
                let _client = cubecl::Device::cuda(0)
                    .map_err(|_| "CUDA unavailable")?
                    .client();

                println!("CUDA");
                return Ok(());
            }
            _ => return Err("unsupported probe".into()),
        }
    }

    let [kind, path, limit, tolerance, repeat, out, prior @ ..] = args.as_slice() else {
        return Err("expected kind, path, seconds, tolerance, sampling seconds, point".into());
    };

    let text = std::fs::read_to_string(path)?;
    let settings = Settings {
        tolerance: tolerance.parse()?,
        time_limit: Some(Duration::try_from_secs_f64(limit.parse()?)?),
        device: match std::env::var("JKOPT_DEVICE").as_deref() {
            Err(_) | Ok("cpu") => Device::Cpu,
            Ok("wgpu") => Device::Wgpu,
            Ok("cuda") => Device::Cuda,
            Ok(other) => return Err(format!("unknown device {other}").into()),
        },
        precision: match std::env::var("JKOPT_PRECISION").as_deref() {
            Err(_) | Ok("f64") => Precision::F64,
            Ok("f32") => Precision::F32,
            Ok(other) => return Err(format!("unknown precision {other}").into()),
        },
        threads: match std::env::var("JKOPT_THREADS") {
            Ok(value) => value.parse()?,
            Err(_) => 1,
        },
        ..Settings::default()
    };

    let repeat = Duration::try_from_secs_f64(repeat.parse()?)?;
    let out = Path::new(out);
    let mut warm = match prior {
        [] => None,
        [previous] if kind == "qp" => {
            let first = jkopt::parse_qps(&std::fs::read_to_string(previous)?)?;
            let mut session = Solver::new_qp(&first.problem, settings.clone())?;

            if session.solve().status != Status::Optimal {
                return Err("failed to seed warm solve".into());
            }
            Some((session, first.problem))
        }
        [_] if kind == "relaxation" => None,
        _ => return Err("unexpected extra worker arguments".into()),
    };

    let model;
    let cone;
    let problem = match kind.as_str() {
        "socp" => {
            cone = cone_input::read(&text)?;
            model = None;
            &cone
        }
        "lp" | "qp" | "milp" | "relaxation" => {
            let parsed = jkopt::parse_qps(&text)?;

            if matches!(kind.as_str(), "lp" | "qp") && !parsed.integer_columns.is_empty() {
                return Err("unexpected integer columns".into());
            }

            model = Some(parsed);
            &model.as_ref().ok_or("missing model")?.problem
        }
        _ => return Err("unknown problem kind".into()),
    };

    let method = std::env::var("JKOPT_METHOD").unwrap_or_else(|_| "auto".into());
    let mut forward = true;

    // Wall timestamps align samples. All elapsed times use a monotonic clock.
    let epoch = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
    let start = Instant::now();

    loop {
        if kind == "milp" {
            let m = model.as_ref().ok_or("missing integer model")?;
            let r = m.solve_milp(settings.clone(), u64::MAX)?;
            let elapsed = start.elapsed();

            if elapsed < repeat {
                continue;
            }

            println!(
                "{epoch}\t{}\t{:?}\t{}\t{}\t{}\t{}\t{:?}\t{}",
                elapsed.as_nanos(),
                r.status,
                r.iterations,
                r.nodes,
                r.incumbent.as_ref().map_or(f64::NAN, |v| v.objective),
                r.best_bound.unwrap_or(f64::NAN),
                r.method,
                r.first_incumbent_time
                    .map_or_else(|| "-".to_owned(), |t| t.as_nanos().to_string())
            );

            if repeat.is_zero()
                && let Some(p) = r.incumbent
            {
                let mut file = BufWriter::new(std::fs::File::create_new(out)?);

                for (name, value) in m.column_names.iter().zip(p.x) {
                    writeln!(file, "{name}\t{value}")?;
                }

                file.flush()?;
            }

            return Ok(());
        }

        let r = if let Some((session, previous)) = &mut warm {
            let next = if forward { problem } else { previous };
            session.set_objective(next.objective().to_vec())?;
            session.set_row_bounds(next.row_bounds().clone())?;
            forward = !forward;

            session.solve()
        } else {
            let constructor = match (kind.as_str(), method.as_str()) {
                ("lp" | "relaxation", "hsd") => Solver::new_hsd,
                ("lp" | "relaxation" | "qp", "pdhg") => Solver::new,
                ("relaxation", "auto") => Solver::new_auto,
                ("lp", "auto") => Solver::new_lp,
                ("qp", "auto") => Solver::new_qp,
                ("socp", "auto") => Solver::new_socp,
                _ => return Err("unsupported solver method".into()),
            };
            constructor(problem, settings.clone())?.solve()
        };

        let elapsed = start.elapsed();

        if elapsed < repeat {
            continue;
        }

        println!(
            "{epoch}\t{}\t{:?}\t{}\t0\t{}\t{}\t{}",
            elapsed.as_nanos(),
            r.status,
            r.iterations,
            r.objective,
            r.dual_objective,
            if warm.is_some() { "update" } else { &method }
        );

        if repeat.is_zero() {
            if let Some((session, _)) = &warm
                && session.problem() != problem
            {
                return Err("warm update changed other model data".into());
            }

            if kind == "relaxation" {
                // Record the verified claim outside the timer. The adapter checks
                // it against both the reported status and the dataset label.
                if let Some(proof) = &r.certificate
                    && proof.verify(problem)
                {
                    let claim = match proof {
                        Certificate::Infeasible { .. } => "infeasible",
                        Certificate::Unbounded { .. } | Certificate::RationalUnbounded { .. } => {
                            "unbounded"
                        }
                        _ => return Err("unsupported certificate".into()),
                    };

                    if let [path] = prior {
                        write_witness(Path::new(path), proof)?;
                    }

                    std::fs::File::create_new(out)?.write_all(claim.as_bytes())?;
                }
            } else if let Some(m) = &model {
                let mut shown = r.clone();

                // Rows carry the Farkas ray so an infeasible answer can be checked too.
                if let Some(Certificate::Infeasible { y }) = &r.certificate {
                    shown.y.clone_from(y);
                }

                point::export_point(out, m, &shown, elapsed.as_secs_f64())?;
            } else {
                let mut file = BufWriter::new(std::fs::File::create_new(out)?);

                for v in r.x.iter().chain(&r.y) {
                    writeln!(file, "{v}")?;
                }

                file.flush()?;
            }
        }

        return Ok(());
    }
}

fn write_witness(path: &Path, proof: &Certificate) -> std::io::Result<()> {
    let mut file = BufWriter::new(std::fs::File::create_new(path)?);
    let mut sparse = |key: &str, values: &[f64]| -> std::io::Result<()> {
        for (i, &v) in values.iter().enumerate() {
            if v != 0. {
                writeln!(file, "{key}\t{i}\t{v}")?;
            }
        }
        Ok(())
    };

    match proof {
        Certificate::Infeasible { y } => sparse("y", y)?,
        Certificate::Unbounded {
            feasible,
            direction,
        } => {
            sparse("x", feasible)?;
            sparse("d", direction)?;
        }
        Certificate::RationalUnbounded {
            numerators,
            denominator,
            direction,
        } => {
            writeln!(file, "q\t0\t{denominator}")?;

            for (key, values) in [("x", numerators), ("d", direction)] {
                for (i, &v) in values.iter().enumerate() {
                    if v != 0 {
                        writeln!(file, "{key}\t{i}\t{v}")?;
                    }
                }
            }
        }
        _ => return Err(std::io::Error::other("unsupported certificate")),
    }

    file.flush()
}
