//! Own the controller between calls and release the GIL during planning.

use super::{PyControl, runtime_error, value_error};
use crate::flight::{Controller, Disc, Error, Link, Model, Scenario, State};
use crate::trajectory::{Method, Shooting};
use crate::{Device, SqpSettings};
use pyo3::prelude::*;
use std::num::NonZeroUsize;
use std::time::Duration;

#[pyclass(module = "jkopt._native")]
pub(super) struct FlightController(Controller);

type PlanData = (
    Vec<usize>,
    Vec<Vec<[f64; 2]>>,
    Vec<Vec<[f64; 4]>>,
    usize,
    f64,
    bool,
    u64,
);
type ReportData = (
    String,
    u64,
    f64,
    f64,
    Vec<usize>,
    Option<(usize, usize, String, f64)>,
    f64,
);

#[pymethods]
impl FlightController {
    #[new]
    fn new(
        model: [f64; 7],
        links: Vec<(usize, usize, f64)>,
        method: &str,
        segment: Option<usize>,
    ) -> PyResult<Self> {
        let [
            dt,
            drag,
            max_thrust,
            max_turn,
            max_speed,
            separation,
            effort,
        ] = model;
        let model = Model {
            dt,
            drag,
            max_thrust,
            max_turn,
            max_speed,
            separation,
            effort,
        };
        let links = links
            .into_iter()
            .map(|(i, j, range)| Link {
                agents: [i, j],
                range,
            })
            .collect();
        let method = match method {
            "sqp" => Method::Sqp,
            "scp" => Method::Scp(Device::Cpu),
            _ => return Err(value_error("method must be sqp or scp")),
        };
        let shooting = match segment {
            None => Shooting::Single,
            Some(n) => Shooting::Multiple(
                NonZeroUsize::new(n).ok_or_else(|| value_error("segment must be positive"))?,
            ),
        };
        Ok(Self(
            Controller::new(model, links)
                .map_err(value_error)?
                .with_method(method)
                .with_shooting(shooting),
        ))
    }

    fn reset(&mut self) {
        self.0.reset();
    }

    fn warm_start(&self) -> Option<Vec<f64>> {
        self.0.warm_start().map(<[f64]>::to_vec)
    }

    fn last_report(&self) -> Option<ReportData> {
        self.0.last_report().map(|r| {
            (
                format!("{:?}", r.status),
                r.iterations,
                r.kkt_residual,
                r.violation,
                r.active_scenarios.clone(),
                r.worst_row
                    .as_ref()
                    .map(|w| (w.stage, w.row, w.name.to_owned(), w.amount)),
                r.objective,
            )
        })
    }

    fn step(
        &mut self,
        py: Python<'_>,
        states: Vec<[f64; 4]>,
        paths: Vec<Vec<Vec<[f64; 2]>>>,
        discs: Vec<[f64; 3]>,
        options: (f64, f64, u64, Option<f64>),
        control: Option<&PyControl>,
    ) -> PyResult<PlanData> {
        let (tolerance, step_tolerance, iteration_limit, seconds) = options;
        let time_limit = seconds
            .map(Duration::try_from_secs_f64)
            .transpose()
            .map_err(value_error)?;
        let settings = SqpSettings {
            tolerance,
            step_tolerance,
            iteration_limit,
            time_limit,
            control: control.map(|c| c.0.clone()),
        };
        let states = states
            .into_iter()
            .map(|[x, y, speed, heading]| State {
                position: [x, y],
                speed,
                heading,
            })
            .collect::<Vec<_>>();
        let scenarios = paths
            .into_iter()
            .map(|positions| Scenario { positions })
            .collect::<Vec<_>>();
        let discs = discs
            .into_iter()
            .map(|[x, y, radius]| Disc {
                center: [x, y],
                radius,
            })
            .collect::<Vec<_>>();
        let plan = py
            .detach(move || self.0.step(&states, &scenarios, &discs, settings))
            .map_err(|e| match e {
                Error::Invalid(_) | Error::Solver(crate::SqpError::InvalidTolerance) => {
                    value_error(e)
                }
                _ => runtime_error(e),
            })?;
        let inputs = plan
            .steps
            .iter()
            .map(|step| {
                step.inputs
                    .iter()
                    .map(|u| [u.thrust, u.turn_rate])
                    .collect()
            })
            .collect();
        let states = plan
            .steps
            .iter()
            .map(|step| {
                step.states
                    .iter()
                    .map(|s| [s.position[0], s.position[1], s.speed, s.heading])
                    .collect()
            })
            .collect();
        Ok((
            plan.roles,
            inputs,
            states,
            plan.worst_scenario,
            plan.cost,
            plan.warm_started,
            plan.iterations,
        ))
    }
}
