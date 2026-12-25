//! Replay an initial route draw and compare it with replanning at each observation.

mod simulation;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let first = args.next().map_or(Ok(42), |s| s.parse::<u64>())?;
    let count = args.next().map_or(Ok(1), |s| {
        s.parse::<std::num::NonZeroU64>().map(|n| n.get())
    })?;

    println!(
        "seed,mode,turn,planned_at,pairs,target0,target1,observed0,observed1,runner0,runner1,contacts,full_draw_damage,game_lower,tracking_cost,x0,y0,z0,x1,y1,z1"
    );
    for offset in 0..count {
        let seed = first.wrapping_add(offset);

        for (mode, feedback) in [("commit", false), ("replan", true)] {
            for t in simulation::run(seed, feedback)? {
                let [[x, y, z], [a, b, c]] = t.positions;
                println!(
                    "{seed},{mode},{},{},{},{},{},{},{},{},{},{},{},{},{},{x},{y},{z},{a},{b},{c}",
                    t.turn,
                    t.planned_at,
                    t.pairs,
                    t.target[0],
                    t.target[1],
                    t.observed[0],
                    t.observed[1],
                    t.runners[0],
                    t.runners[1],
                    t.contacts,
                    t.committed_damage,
                    t.lower,
                    t.cost
                );
            }
        }
    }
    Ok(())
}
