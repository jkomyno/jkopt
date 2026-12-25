//! Rust owns the derivative sweeps and the optimizer. Python supplies the model callbacks.

use super::{PyControl, device_from_str, runtime_error, value_error};
use crate::trajectory::{Dual, Method, Model, Report, Shooting, Terms, Trajectory};
use crate::{Bounds, SqpSettings};
use pyo3::prelude::*;
use std::cell::RefCell;
use std::num::NonZeroUsize;
use std::time::Duration;

pub(super) type ReportData = (
    String,
    u64,
    f64,
    f64,
    Vec<usize>,
    Option<(usize, usize, String, f64)>,
    f64,
);
type SolutionData = (Vec<f64>, Vec<Vec<f64>>, Vec<f64>, ReportData);
pub(super) type Options = (f64, f64, u64, Option<f64>);

pub(super) fn report(r: &Report) -> ReportData {
    (
        format!("{:?}", r.status),
        r.iterations,
        r.kkt_residual,
        r.violation,
        r.active_scenarios.clone(),
        r.worst_row
            .as_ref()
            .map(|w| (w.stage, w.row, w.name.to_string(), w.amount)),
        r.objective,
    )
}

pub(super) fn settings(
    (tolerance, step_tolerance, iteration_limit, seconds): Options,
    control: Option<&PyControl>,
) -> PyResult<SqpSettings> {
    Ok(SqpSettings {
        tolerance,
        step_tolerance,
        iteration_limit,
        time_limit: seconds
            .map(Duration::try_from_secs_f64)
            .transpose()
            .map_err(value_error)?,
        control: control.map(|c| c.0.clone()),
    })
}

pub(super) fn modes(
    method: &str,
    device: &str,
    segment: Option<usize>,
) -> PyResult<(Method, Shooting)> {
    let method = match (method, device) {
        ("sqp", "cpu") => Method::Sqp,
        ("sqp", _) => return Err(value_error("sqp requires cpu")),
        ("scp", _) => Method::Scp(device_from_str(device)?),
        _ => return Err(value_error("method must be sqp or scp")),
    };
    let shooting = match segment {
        None => Shooting::Single,
        Some(n) => Shooting::Multiple(
            NonZeroUsize::new(n).ok_or_else(|| value_error("segment must be positive"))?,
        ),
    };
    Ok((method, shooting))
}

fn scalar(v: &Bound<'_, PyAny>) -> PyResult<Dual> {
    if let Ok(d) = v.extract::<Dual>() {
        Ok(d)
    } else {
        Ok(v.extract::<f64>()?.into())
    }
}

fn displacement(values: &Bound<'_, PyAny>) -> PyResult<Vec<Dual>> {
    values.try_iter()?.map(|value| scalar(&value?)).collect()
}

#[pymethods]
impl Dual {
    #[new]
    #[pyo3(signature=(value,tangent=0.0))]
    fn new(value: f64, tangent: f64) -> Self {
        Self { value, tangent }
    }
    fn __add__(&self, rhs: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(*self + scalar(rhs)?)
    }
    fn __radd__(&self, lhs: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(scalar(lhs)? + *self)
    }
    fn __sub__(&self, rhs: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(*self - scalar(rhs)?)
    }
    fn __rsub__(&self, lhs: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(scalar(lhs)? - *self)
    }
    fn __mul__(&self, rhs: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(*self * scalar(rhs)?)
    }
    fn __rmul__(&self, lhs: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(scalar(lhs)? * *self)
    }
    fn __truediv__(&self, rhs: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(*self / scalar(rhs)?)
    }
    fn __rtruediv__(&self, lhs: &Bound<'_, PyAny>) -> PyResult<Self> {
        Ok(scalar(lhs)? / *self)
    }
    fn __neg__(&self) -> Self {
        -*self
    }
    #[pyo3(name = "square")]
    fn py_square(&self) -> Self {
        self.square()
    }
    #[pyo3(name = "sin_cos")]
    fn py_sin_cos(&self) -> (Self, Self) {
        self.sin_cos()
    }
}

// Move the accumulator into a scoped object. An escaped Python reference
// cannot change a different interval or access a borrowed Rust pointer.
#[pyclass(name = "Terms", module = "jkopt._native")]
pub(super) struct PyTerms(Option<Terms>);

impl PyTerms {
    fn active(&mut self) -> PyResult<&mut Terms> {
        self.0
            .as_mut()
            .ok_or_else(|| runtime_error("terms have expired"))
    }
}
#[pymethods]
impl PyTerms {
    fn cost(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.active()?.cost(scalar(value)?);
        Ok(())
    }
    fn loss(&mut self, scenario: usize, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.active()?.loss(scenario, scalar(value)?);
        Ok(())
    }
    fn bound(
        &mut self,
        name: String,
        value: &Bound<'_, PyAny>,
        lower: f64,
        upper: f64,
    ) -> PyResult<()> {
        self.active()?.bound(name, scalar(value)?, lower, upper);
        Ok(())
    }
    /// Require the offset to lie within the capture radius at this sample.
    #[pyo3(signature = (name, offset, radius, margin=0.0))]
    fn capture(
        &mut self,
        name: String,
        offset: &Bound<'_, PyAny>,
        radius: f64,
        margin: f64,
    ) -> PyResult<()> {
        self.active()?
            .capture(name, &displacement(offset)?, radius, margin);
        Ok(())
    }
    /// Require at least the given radius of separation at this sample.
    #[pyo3(signature = (name, offset, radius, margin=0.0))]
    fn miss_distance(
        &mut self,
        name: String,
        offset: &Bound<'_, PyAny>,
        radius: f64,
        margin: f64,
    ) -> PyResult<()> {
        self.active()?
            .miss_distance(name, &displacement(offset)?, radius, margin);
        Ok(())
    }
    /// Bound separation along the chord between two relative positions.
    #[pyo3(signature = (name, start, end, radius, margin=0.0))]
    fn miss_distance_chord(
        &mut self,
        name: String,
        start: &Bound<'_, PyAny>,
        end: &Bound<'_, PyAny>,
        radius: f64,
        margin: f64,
    ) -> PyResult<()> {
        self.active()?.miss_distance_chord(
            name,
            &displacement(start)?,
            &displacement(end)?,
            radius,
            margin,
        );
        Ok(())
    }
}

struct Callbacks {
    model: Py<PyAny>,
    error: RefCell<Option<PyErr>>,
}

impl Callbacks {
    fn terms(
        &self,
        terms: &mut Terms,
        invoke: impl FnOnce(&Bound<'_, PyAny>, &Bound<'_, PyTerms>) -> PyResult<()>,
    ) {
        if self.error.borrow().is_some() {
            return;
        }

        let result = Python::attach(|py| -> PyResult<()> {
            let target = Bound::new(py, PyTerms(Some(std::mem::take(terms))))?;
            let result = invoke(self.model.bind(py), &target);
            *terms = target
                .try_borrow_mut()?
                .0
                .take()
                .ok_or_else(|| runtime_error("missing terms"))?;
            result
        });
        if let Err(e) = result {
            self.error.replace(Some(e));

            terms.cost(f64::NAN.into());
        }
    }
}

impl Model for Callbacks {
    fn dynamics(&self, k: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        if self.error.borrow().is_some() {
            return;
        }

        let result = Python::attach(|py| -> PyResult<()> {
            let out = self
                .model
                .bind(py)
                .call_method1("dynamics", (k, x.to_vec(), u.to_vec()))?;
            let mut values = out.try_iter()?;

            for v in next.iter_mut() {
                let item = values
                    .next()
                    .ok_or_else(|| value_error("incomplete next state"))??;
                *v = scalar(&item)?;
            }

            if values.next().transpose()?.is_some() {
                return Err(value_error("too many state entries"));
            }
            Ok(())
        });
        if let Err(e) = result {
            self.error.replace(Some(e));

            next.fill(f64::NAN.into());
        }
    }

    fn stage(&self, k: usize, x: &[Dual], u: &[Dual], next: &[Dual], terms: &mut Terms) {
        self.terms(terms, |model, t| {
            model.call_method1("stage", (k, x.to_vec(), u.to_vec(), next.to_vec(), t))?;
            Ok(())
        });
    }

    fn terminal(&self, x: &[Dual], terms: &mut Terms) {
        self.terms(terms, |model, t| {
            model.call_method1("terminal", (x.to_vec(), t))?;
            Ok(())
        });
    }
}

#[pyfunction]
pub(super) fn solve_trajectory(
    py: Python<'_>,
    model: Py<PyAny>,
    start: (Vec<f64>, Vec<f64>),
    bounds: (Vec<f64>, Vec<f64>),
    mode: (usize, String, String, Option<usize>),
    options: Options,
    control: Option<&PyControl>,
) -> PyResult<SolutionData> {
    let (initial, seed) = start;
    let (scenarios, method, device, segment) = mode;
    let (method, shooting) = modes(&method, &device, segment)?;
    let controls = Bounds::new(bounds.0, bounds.1).map_err(value_error)?;
    let settings = settings(options, control)?;
    py.detach(move || {
        let model = Callbacks {
            model,
            error: RefCell::new(None),
        };
        let problem = Trajectory {
            model: &model,
            initial: &initial,
            controls: &controls,
            scenarios,
            shooting,
        };
        let result = problem.solve(&seed, method, settings);
        if let Some(e) = model.error.into_inner() {
            return Err(e);
        }
        let result = result.map_err(value_error)?;
        let shifted = result.shifted_controls();
        Ok((
            result.controls,
            result.states,
            shifted,
            report(&result.report),
        ))
    })
}
