//! Worker for scripts/trace_solvers.py. Only repeat solves in the sampling
//! process. An optional previous QP seeds a warm cost and row bound update.

#[path = "../cone_input.rs"]
mod cone_input;
#[path = "../point.rs"]
mod point;

use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use jkopt::{Settings, Solver, Status};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let [kind, path, limit, tolerance, repeat, out, prior @ ..] = args.as_slice() else {
        return Err("expected kind, path, seconds, tolerance, sampling seconds, point".into());
    };

    let text = std::fs::read_to_string(path)?;
    let settings = Settings {
        tolerance: tolerance.parse()?,
        time_limit: Some(Duration::try_from_secs_f64(limit.parse()?)?),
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
        _ => return Err("only a QP accepts a previous step".into()),
    };

    let model;
    let cone;
    let problem = match kind.as_str() {
        "socp" => {
            cone = cone_input::read(&text)?;
            model = None;
            &cone
        }
        "lp" | "qp" | "milp" => {
            let parsed = jkopt::parse_qps(&text)?;

            if kind != "milp" && !parsed.integer_columns.is_empty() {
                return Err("unexpected integer columns".into());
            }

            model = Some(parsed);
            &model.as_ref().ok_or("missing model")?.problem
        }
        _ => return Err("unknown problem kind".into()),
    };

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
                "{epoch}\t{}\t{:?}\t{}\t{}\t{}\t{}\t{:?}",
                elapsed.as_nanos(),
                r.status,
                r.iterations,
                r.nodes,
                r.incumbent.as_ref().map_or(f64::NAN, |v| v.objective),
                r.best_bound.unwrap_or(f64::NAN),
                r.method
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
            let constructor = match kind.as_str() {
                "lp" => Solver::new_lp,
                "qp" => Solver::new_qp,
                "socp" => Solver::new_socp,
                _ => unreachable!(),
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
            if warm.is_some() {
                "update"
            } else if model.is_some() {
                "auto"
            } else {
                "pdhg"
            }
        );

        if repeat.is_zero() {
            if let Some((session, _)) = &warm
                && session.problem() != problem
            {
                return Err("warm update changed other model data".into());
            }

            if let Some(m) = &model {
                point::export_point(out, m, &r, elapsed.as_secs_f64())?;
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
