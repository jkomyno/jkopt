//! Run both four-agent tracking loops and retain every tick, including rejections.

mod world;

use world::{Space, budget, run};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let seed = std::env::args()
        .nth(1)
        .map(|s| s.parse::<u64>())
        .transpose()?
        .unwrap_or(42);

    println!(
        "seed\tspace\ttick\tstatus\tcost\tworst\twarm\titerations\tviolation\tx\ty\tz\tnearest_pursuer"
    );

    for space in [Space::Planar, Space::Spatial] {
        for (tick, record) in run(space, seed, 50, budget())?.into_iter().enumerate() {
            let (status, cost, worst) = match record.result {
                Ok((cost, label)) => ("accepted".to_string(), cost.to_string(), label.to_string()),
                Err(error) => (format!("{error:?}"), "NA".to_string(), "NA".to_string()),
            };

            let [x, y, z] = record.position;
            let iterations = record
                .iterations
                .map_or_else(|| "NA".to_string(), |v| v.to_string());

            let violation = record
                .violation
                .map_or_else(|| "NA".to_string(), |v| v.to_string());

            println!(
                "{seed}\t{space:?}\t{tick}\t{status}\t{cost}\t{worst}\t{}\t{iterations}\t{violation}\t{x}\t{y}\t{z}\t{}",
                record.warm, record.closest_pursuer
            );
        }
    }
    Ok(())
}
