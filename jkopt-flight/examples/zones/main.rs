//! Replan around moving capture discs and compare each step with straight travel.

mod simulation;

fn main() -> Result<(), jkopt_flight::Error> {
    let ticks = simulation::run()?;

    println!(
        "tick,start_x,start_y,x,y,turn_rate,start_cx,start_cy,start_radius,center_x,center_y,radius,clearance,straight_clearance"
    );

    for (k, tick) in ticks.iter().enumerate() {
        let [a, b] = tick.start.position;
        let [x, y] = tick.end.position;
        let [start, disc] = tick.discs;
        let [px, py] = start.center;
        let [cx, cy] = disc.center;
        let clearance = |[u, v]: [f64; 2]| (u - cx).hypot(v - cy) - disc.radius;

        println!(
            "{},{a},{b},{x},{y},{},{px},{py},{},{cx},{cy},{},{},{}",
            k + 1,
            tick.input.turn_rate,
            start.radius,
            disc.radius,
            clearance(tick.end.position),
            clearance(tick.target)
        );
    }

    Ok(())
}
