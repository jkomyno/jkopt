//! Time single-threaded MILP solves without parsing or allocator instrumentation.
//! Build with scripts/build_milp_heap.py --timing. Check individual answers
//! separately with the corresponding benchmark runner.
#![forbid(unsafe_code)]

use jkopt::{MilpStatus, Settings, parse_mps};
use std::error::Error;
use std::{env, fs, hint::black_box, time::Instant};

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = env::args().skip(1);
    let limit = args.next().ok_or("missing node cap")?.parse::<u64>()?;
    let rounds = args.next().ok_or("missing round count")?.parse::<u64>()?;
    let mut models = Vec::new();

    for path in args {
        models.push(parse_mps(&fs::read_to_string(path)?)?);
    }

    if limit == 0 || rounds == 0 || models.is_empty() {
        return Err("expected positive NODES ROUNDS and at least one MPS path".into());
    }

    println!("round\tmodels\toptimal\tinfeasible\tlimited\tnodes\titerations\tbatch_ns");
    // Warm up once. Each call includes solver construction and result disposal.
    for round in 0..=rounds {
        let (mut optimal, mut infeasible, mut limited) = (0, 0, 0);
        let (mut nodes, mut iterations) = (0, 0);
        let start = Instant::now();

        for model in &models {
            let settings = Settings {
                threads: 1,
                tolerance: 1e-8,
                ..Settings::default()
            };
            let answer = black_box(model.solve_milp(settings, limit)?);
            if answer.nodes > limit {
                return Err("node cap exceeded".into());
            }
            match answer.status {
                MilpStatus::Optimal => optimal += 1,
                MilpStatus::Infeasible => infeasible += 1,
                MilpStatus::NodeLimit | MilpStatus::IterationLimit => limited += 1,
                status => return Err(format!("unexpected stop ({status:?})").into()),
            }
            nodes += answer.nodes;
            iterations += answer.iterations;
        }
        let ns = start.elapsed().as_nanos();

        if round != 0 {
            println!(
                "{round}\t{}\t{optimal}\t{infeasible}\t{limited}\t{nodes}\t{iterations}\t{ns}",
                models.len()
            );
        }
    }
    Ok(())
}
