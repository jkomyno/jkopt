//! Exercise the same discrete observation and continuous replay as the CSV example.

#[path = "../examples/corridors/simulation.rs"]
mod simulation;

use simulation::{TURNS, run};

#[test]
fn observing_a_different_lane_changes_the_game_and_flight_plan()
-> Result<(), Box<dyn std::error::Error>> {
    let mut changed_contacts = false;
    let mut changed_cost = false;
    let mut observed_miss = false;

    for seed in 42..50 {
        let open = run(seed, false)?;
        let closed = run(seed, true)?;
        assert_eq!((open.len(), closed.len()), (TURNS, TURNS));
        assert_eq!(open[0].target, closed[0].target);
        assert_eq!(open[0].runners, closed[0].runners);
        assert_eq!(open[0].positions, closed[0].positions);
        assert_eq!(open[0].committed_damage, closed[0].committed_damage);
        assert!((open[0].lower - 3.).abs() < 1e-8);
        let mut planned = 0;

        for (k, (a, b)) in open.iter().zip(&closed).enumerate() {
            assert_eq!(a.planned_at, 0);
            assert_eq!(b.planned_at, k);
            assert_eq!(a.pairs, 1296);
            assert_eq!(b.turn, k + 1);
            let pairs = match k {
                0 => 1296,
                1 => closed[0]
                    .observed
                    .iter()
                    .chain(&closed[0].runners)
                    .map(|&s| if s % 2 == 0 { 4 } else { 2 })
                    .product(),
                _ => 16,
            };
            assert_eq!(b.pairs, pairs);
            planned += a
                .target
                .iter()
                .zip(a.runners)
                .filter(|(x, y)| **x == *y)
                .count();

            for t in [a, b] {
                assert_eq!(
                    t.contacts,
                    t.observed
                        .iter()
                        .zip(t.runners)
                        .filter(|(x, y)| **x == *y)
                        .count()
                );
                assert!(t.cost.is_finite() && t.cost >= 0.);
                assert!(t.positions[1][1] - t.positions[0][1] >= 1.);
                observed_miss |= t.target != t.observed;
            }
        }

        assert_eq!(open[0].committed_damage, planned);
        let contacts = |ticks: &[simulation::Tick]| ticks.iter().map(|t| t.contacts).sum::<usize>();
        let cost = |ticks: &[simulation::Tick]| ticks.iter().map(|t| t.cost).sum::<f64>();
        changed_contacts |= contacts(&open) != contacts(&closed);
        changed_cost |= (cost(&open) - cost(&closed)).abs() > 1e-4;
    }

    assert!(observed_miss && changed_cost && changed_contacts);
    Ok(())
}
