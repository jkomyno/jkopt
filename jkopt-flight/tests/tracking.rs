//! Exercise the full tick loop with both public controllers.

#[path = "../examples/tracking/world.rs"]
mod world;

use jkopt::SqpStatus;
use jkopt_flight::Error;
use world::{Space, budget, run};

#[test]
fn four_agents_track_four_maneuvering_roles_for_fifty_ticks() {
    for space in [Space::Planar, Space::Spatial] {
        let records = run(space, 42, 50, budget()).unwrap();
        assert_eq!(records.len(), 50);

        for (tick, record) in records.iter().enumerate() {
            let (cost, label) = record
                .result
                .as_ref()
                .unwrap_or_else(|e| panic!("{space:?} tick {tick}: {e:?}"));
            assert!(cost.is_finite() && *cost >= 0. && *label < 2);
            assert_eq!(record.warm, tick > 0);
            assert!(record.iterations.unwrap() <= budget().iteration_limit);
            assert!(record.violation.unwrap() <= budget().tolerance);
            assert!(record.closest_pursuer.is_finite());
        }
        let [x, y, z] = records.last().unwrap().position;
        assert!(x > 12. && y > 0.5, "{space:?}: {x}, {y}");

        match space {
            Space::Planar => assert_eq!(z, 0.),
            Space::Spatial => assert!(z > 1., "altitude {z}"),
        }

        assert!(records[49].closest_pursuer < records[0].closest_pursuer);
    }
}

#[test]
fn a_stopped_solve_is_logged_and_the_next_tick_starts_cold() {
    let mut settings = budget();
    settings.iteration_limit = 0;
    let records = run(Space::Spatial, 42, 2, settings).unwrap();

    for record in records {
        assert_eq!(
            record.result,
            Err(Error::Stopped(SqpStatus::IterationLimit))
        );
        assert!(!record.warm);
        assert_eq!(record.iterations, Some(0));
    }
}
