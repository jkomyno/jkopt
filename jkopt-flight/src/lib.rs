//! Coordinate spatial point masses in discrete time. Positions are in metres,
//! time in seconds and angles in radians. See [`jkopt::flight`] for planar motion.
//!
//! ```
//! use jkopt_flight::{Controller, Model, Scenario, State};
//! let model = Model::default();
//! let mut fleet = Controller::new(model, vec![])?;
//! let paths = [Scenario { positions: vec![vec![[1., 0., 0.5]]] }];
//! let plan = fleet.step(&[State::default()], &paths, &[], Default::default())?;
//! assert!(plan.steps[0].states[0].position[2] > 0.);
//! # Ok::<(), jkopt_flight::Error>(())
//! ```

pub mod bridge;
mod controller;
pub mod gnep;
pub mod hji;
mod model;
pub mod motion;
mod shooting;

pub use controller::{Controller, Plan, Pursuer, RectangularPlan, Scenario, Sphere, Step};
pub use controller::{distributed, onboard};
pub use jkopt::flight as planar;
pub use jkopt::flight::{Disc, Error, Link, Zone};
pub use model::{Input, Model, State};
