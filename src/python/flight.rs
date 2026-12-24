//! Own the controller between calls and release the GIL during planning.

use super::trajectory::{Options, ReportData, modes, report, settings};
use super::{PyControl, runtime_error, value_error};
use crate::flight::{Controller, Disc, Error, Input, Link, Model, Scenario, State};
use pyo3::prelude::*;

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
#[pymethods]
impl FlightController {
    #[new]
    fn new(
        model: [f64; 7],
        links: Vec<(usize, usize, f64)>,
        method: &str,
        device: &str,
        segment: Option<usize>,
    ) -> PyResult<Self> {
        let model = parameters(model);
        let links = links
            .into_iter()
            .map(|(i, j, range)| Link {
                agents: [i, j],
                range,
            })
            .collect();
        let (method, shooting) = modes(method, device, segment)?;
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
        self.0.last_report().map(report)
    }

    fn step(
        &mut self,
        py: Python<'_>,
        states: Vec<[f64; 4]>,
        paths: Vec<Vec<Vec<[f64; 2]>>>,
        discs: Vec<[f64; 3]>,
        options: Options,
        control: Option<&PyControl>,
    ) -> PyResult<PlanData> {
        let settings = settings(options, control)?;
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

fn parameters(
    [
        dt,
        drag,
        max_thrust,
        max_turn,
        max_speed,
        separation,
        effort,
    ]: [f64; 7],
) -> Model {
    Model {
        dt,
        drag,
        max_thrust,
        max_turn,
        max_speed,
        separation,
        effort,
    }
}

#[pyfunction]
pub(super) fn flight_transition(
    model: [f64; 7],
    state: [f64; 4],
    pair: [f64; 2],
    estimate: bool,
) -> PyResult<[f64; 4]> {
    let m = parameters(model);
    let [x, y, speed, heading] = state;
    let previous = State {
        position: [x, y],
        speed,
        heading,
    };
    let next = if estimate {
        m.estimate(previous, pair).map_err(value_error)?
    } else {
        m.advance(
            previous,
            Input {
                thrust: pair[0],
                turn_rate: pair[1],
            },
        )
    };
    Ok([next.position[0], next.position[1], next.speed, next.heading])
}
