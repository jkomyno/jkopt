//! One CBLIB mixed-integer cone solve. See scripts/compare_misocp.py.

mod cone_input;

use jkopt::{Device, MilpStatus, MisocpMethod, Precision, Settings, solve_misocp};
use std::io::{BufWriter, Write};
use std::time::{Duration, Instant};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1).filter(|s| s != "--bench");
    let input = args.next().ok_or("missing model")?;
    let mut columns = None;
    let mut point = None;
    let mut settings = Settings::default();
    let mut nodes = 100_000;
    let mut method = MisocpMethod::default();

    while let Some(key) = args.next() {
        let value = args
            .next()
            .ok_or_else(|| format!("missing value for {key}"))?;

        match (key.as_str(), value.as_str()) {
            ("--integers", _) => columns = Some(value),
            ("--point", _) => point = Some(value),
            ("--time-limit", s) => {
                settings.time_limit = Some(Duration::try_from_secs_f64(s.parse()?)?)
            }
            ("--node-limit", s) => nodes = s.parse()?,
            ("--tolerance", s) => settings.tolerance = s.parse()?,
            ("--method", "auto") => method = MisocpMethod::Auto,
            ("--method", "oa") => method = MisocpMethod::OuterApproximation,
            ("--method", "separated") => method = MisocpMethod::Separated,
            ("--device", "cpu") => settings.device = Device::Cpu,
            ("--device", "wgpu") => settings.device = Device::Wgpu,
            ("--device", "cuda") => settings.device = Device::Cuda,
            ("--precision", "f64") => settings.precision = Precision::F64,
            ("--precision", "f32") => settings.precision = Precision::F32,
            _ => return Err(format!("unknown option {key} {value}").into()),
        }
    }

    let p = cone_input::read(&std::fs::read_to_string(input)?)?;
    let integers = std::fs::read_to_string(columns.ok_or("missing --integers")?)?
        .split_whitespace()
        .map(str::parse)
        .collect::<Result<Vec<usize>, _>>()?;

    if integers.is_empty() {
        return Err("missing integer columns".into());
    }

    let start = Instant::now();
    let r = solve_misocp(&p, &integers, settings, nodes, method)?;
    let seconds = start.elapsed().as_secs_f64();
    let objective = r
        .incumbent
        .as_ref()
        .map(|p| p.objective.to_string())
        .unwrap_or_default();

    let bound = r.best_bound.map(|b| b.to_string()).unwrap_or_default();
    let status = match r.status {
        MilpStatus::NumericalError | MilpStatus::UnboundedRelaxation => "Unresolved".to_string(),
        status => format!("{status:?}"),
    };

    println!("status\tnodes\tseconds\tobjective\tbound\tcuts");
    println!(
        "{status}\t{}\t{seconds}\t{objective}\t{bound}\t{}",
        r.nodes, r.cuts
    );

    if let Some(path) = point {
        let mut out = BufWriter::new(std::fs::File::create(path)?);
        writeln!(out, "{seconds}")?;

        if let Some(p) = r.incumbent {
            for x in p.x {
                writeln!(out, "{x:e}")?;
            }
        }

        out.flush()?;
    }
    Ok(())
}
