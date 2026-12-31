//! Count single-threaded Rust heap requests during an MPS solve.
//! Build separately with scripts/build_milp_heap.py. The main solver
//! and its timing benchmarks keep their own allocator.
#![forbid(unsafe_code)]

use allocation_counter::measure;
use jkopt::{MilpStatus, Settings, Solver, Status, parse_mps};
use std::error::Error;
use std::path::Path;
use std::{env, fs, hint::black_box};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let mode = args
        .next()
        .ok_or("expected a node cap or --simplex, then MPS paths")?;
    let limit = match mode.as_str() {
        "--simplex" => None,
        _ => Some(mode.parse::<u64>()?),
    };
    let paths = args.collect::<Vec<_>>();
    if limit == Some(0) || paths.is_empty() {
        return Err("expected a positive node cap or --simplex and at least one path".into());
    }

    // Large allocations need to be counted even when an OS profiler
    // reports them only as virtual memory mappings.
    let control = measure(|| drop(black_box(vec![0u8; 1_234_567])));
    assert_eq!(control.bytes_max, 1_234_567);
    assert_eq!(control.bytes_current, 0);

    if limit.is_some() {
        println!(
            "name\tstatus\tobjective\tbound\tviolation\tnodes\titerations\tallocations\ttotal_bytes\tpeak_live_bytes"
        );
    } else {
        println!(
            "name\tstatus\tobjective\tprimal\tdual\tgap\titerations\tallocations\ttotal_bytes\tpeak_live_bytes"
        );
    }
    for path in paths {
        let name = Path::new(&path)
            .file_stem()
            .and_then(|s| s.to_str())
            .ok_or("missing name")?;
        if name.contains(['\t', '\n', '\r']) {
            return Err("invalid TSV name".into());
        }

        let model = parse_mps(&fs::read_to_string(&path)?)?;
        let settings = Settings {
            tolerance: 1e-8,
            threads: 1,
            ..Settings::default()
        };
        let Some(limit) = limit else {
            if !model.integer_columns.is_empty() {
                return Err(format!("expected a continuous LP on {name}").into());
            }
            // As for MILP, include setup and the returned point. Keep parsing
            // and output formatting outside the allocation counter.
            let mut answer = None;
            let stats = measure(|| {
                answer = Some(Solver::new_simplex(&model.problem, settings).map(|mut s| s.solve()));
            });
            let solution = answer.ok_or("missing solve")??;
            if solution.status != Status::Optimal {
                return Err(format!("unexpected stop on {name} ({:?})", solution.status).into());
            }
            println!(
                "{name}\t{:?}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                solution.status,
                solution.objective,
                solution.residuals.primal,
                solution.residuals.dual,
                solution.residuals.gap,
                solution.iterations,
                stats.count_total,
                stats.bytes_total,
                stats.bytes_max
            );
            continue;
        };
        let mut answer = None;
        let stats = measure(|| answer = Some(model.solve_milp(settings, limit)));
        let solution = answer.ok_or("missing solve")??;
        match solution.status {
            // A numerical stop still consumed resources. Record it explicitly
            // so that a failed baseline cannot remove its pair from the study.
            MilpStatus::Optimal | MilpStatus::Infeasible | MilpStatus::NumericalError
                if solution.nodes <= limit => {}
            MilpStatus::NodeLimit if solution.nodes == limit => {}
            status => {
                return Err(format!(
                    "unexpected stop on {name} at {} nodes ({status:?})",
                    solution.nodes
                )
                .into());
            }
        }

        let field = |v: Option<f64>| v.map_or_else(String::new, |v| v.to_string());
        let point = solution.incumbent.as_ref();
        println!(
            "{name}\t{:?}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            solution.status,
            field(point.map(|p| p.objective)),
            field(solution.best_bound),
            field(point.map(|p| p.violation)),
            solution.nodes,
            solution.iterations,
            stats.count_total,
            stats.bytes_total,
            stats.bytes_max
        );
    }
    Ok(())
}
