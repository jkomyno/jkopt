//! Diagnostic for approximate feasibility pumping on MPS relaxations.
//! A timed or incomplete PDHG iterate can guide rounding but cannot
//! certify a feasible solution. This example never prunes a search node.

use jkopt::{Settings, Solver, parse_mps};
use std::time::{Duration, Instant};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("name\tround\tlp_status\titerations\tviolated_rows\tmax_violation\twall_ms");
    for file in std::env::args().skip(1) {
        let model = parse_mps(&std::fs::read_to_string(file)?)?;
        let p = &model.problem;
        let b = p.var_bounds();
        let row = p.row_bounds();
        let start = Instant::now();
        let mut s = Solver::new(
            p,
            Settings {
                iteration_limit: 128,
                time_limit: Some(Duration::from_millis(150)),
                tolerance: 1e-8,
                ..Settings::default()
            },
        )?;

        let mut last = None;

        for round in 0..6 {
            let r = s.solve();
            let mut x = r.x;

            if x.iter().any(|v| !v.is_finite()) {
                return Err("nonfinite relaxation point".into());
            }

            let mut cost = vec![0.; p.num_vars()];

            for &j in &model.integer_columns {
                let (lo, hi) = (b.lower()[j].ceil(), b.upper()[j].floor());

                if lo > hi {
                    return Err("empty integer domain".into());
                }
                let target = x[j].round().clamp(lo, hi);

                // On a binary domain |x - target| has this linear slope.
                // Leave wider integer domains out of the distance objective.
                if b.lower()[j] == 0. && b.upper()[j] == 1. {
                    cost[j] = p.sense().sign() * (1. - 2. * target);
                }
                x[j] = target;
            }

            let mut worst = 0.0_f64;
            let mut count = 0;

            for i in 0..p.num_rows() {
                let v = p.constraints().row_dot(i, &x);

                if !v.is_finite() {
                    return Err("nonfinite row activity".into());
                }
                let gap = (v - v.clamp(row.lower()[i], row.upper()[i])).abs();

                if gap > 1e-8 {
                    count += 1;
                }
                worst = worst.max(gap);
            }
            println!(
                "{}\t{round}\t{:?}\t{}\t{count}\t{worst:.8e}\t{:.3}",
                model.name,
                r.status,
                r.iterations,
                start.elapsed().as_secs_f64() * 1e3
            );
            if count == 0 || last.as_ref() == Some(&cost) {
                break;
            }
            s.set_objective(cost.clone())?;
            last = Some(cost);
        }
    }
    Ok(())
}
