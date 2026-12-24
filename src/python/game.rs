//! Translate Python menus once, then release the GIL for enumeration and solving.

use super::{PyControl, runtime_error, value_error};
use crate::{
    Settings,
    game::{self, Game, Scoring},
};
use pyo3::prelude::*;
use std::time::Duration;

type Team = Vec<Vec<Vec<u32>>>;
type SolveResult = (Policy, Policy, Vec<Vec<f64>>, f64, f64);

fn error(e: game::Error) -> PyErr {
    match e {
        game::Error::Stopped(_) | game::Error::Unverified => runtime_error(e),
        _ => value_error(e),
    }
}

#[pyfunction]
pub(super) fn game_routes(
    py: Python<'_>,
    edges: Vec<[u32; 2]>,
    start: u32,
    safe: Vec<u32>,
    turns: usize,
    limit: usize,
) -> PyResult<Vec<Vec<u32>>> {
    py.detach(move || game::routes(&edges, start, &safe, turns, limit))
        .map_err(error)
}

#[pyclass(frozen, module = "jkopt._native")]
pub(super) struct Policy(game::Policy);

#[pymethods]
impl Policy {
    #[new]
    fn new(choices: Vec<Vec<usize>>, probabilities: Vec<f64>) -> PyResult<Self> {
        let policy = game::Policy {
            choices,
            probabilities,
        };
        policy.sample(0.).map_err(error)?;
        Ok(Self(policy))
    }

    #[getter]
    fn probabilities(&self) -> Vec<f64> {
        self.0.probabilities.clone()
    }

    #[getter]
    fn choices(&self) -> Vec<Vec<usize>> {
        self.0.choices.clone()
    }

    fn sample(&self, draw: f64) -> PyResult<Vec<usize>> {
        self.0.sample(draw).map(<[usize]>::to_vec).map_err(error)
    }
}

#[pyclass(frozen, module = "jkopt._native")]
pub(super) struct BoardGame {
    #[pyo3(get)]
    taggers: Team,
    #[pyo3(get)]
    runners: Team,
    #[pyo3(get)]
    safe: Vec<u32>,
    scoring: Scoring,
}

impl BoardGame {
    fn game(&self) -> Game<'_> {
        Game {
            taggers: &self.taggers,
            runners: &self.runners,
            safe: &self.safe,
            scoring: self.scoring,
        }
    }
}

#[pymethods]
impl BoardGame {
    #[new]
    fn new(taggers: Team, runners: Team, safe: Vec<u32>, scoring: &str) -> PyResult<Self> {
        let scoring = match scoring {
            "repeated" => Scoring::Repeated,
            "distinct" => Scoring::Distinct,
            _ => return Err(value_error("expected repeated or distinct scoring")),
        };
        Ok(Self {
            taggers,
            runners,
            safe,
            scoring,
        })
    }

    #[getter]
    fn scoring(&self) -> &'static str {
        match self.scoring {
            Scoring::Repeated => "repeated",
            Scoring::Distinct => "distinct",
        }
    }

    fn score(
        &self,
        py: Python<'_>,
        a: Vec<usize>,
        b: Vec<usize>,
    ) -> PyResult<(Vec<usize>, Vec<Option<usize>>)> {
        let result = py
            .detach(move || self.game().score(&a, &b))
            .map_err(error)?;
        Ok((result.damage, result.escaped_at))
    }

    fn solve(
        &self,
        py: Python<'_>,
        tolerance: f64,
        iteration_limit: u64,
        seconds: Option<f64>,
        control: Option<&PyControl>,
    ) -> PyResult<SolveResult> {
        let settings = Settings {
            tolerance,
            iteration_limit,
            time_limit: seconds
                .map(Duration::try_from_secs_f64)
                .transpose()
                .map_err(value_error)?,
            control: control.map(|c| c.0.clone()),
            ..Settings::default()
        };
        let s = py
            .detach(move || self.game().solve(settings))
            .map_err(error)?;
        Ok((
            Policy(s.taggers),
            Policy(s.runners),
            s.payoff,
            s.lower,
            s.upper,
        ))
    }
}
