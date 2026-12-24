//! Private extension for the Python package. Only owned data crosses a GIL release.

mod flight;
mod game;
mod trajectory;

use crate::{
    BasisStatus, Bounds, Certificate, Control, Csr, Device, Incumbent, Indicator, LayerError,
    LayerOutput, MilpMethod, MilpSolution, MilpStatus, MpsModel, Precision, Problem, Progress,
    QuadraticLayer, Residuals, SecondOrderCone, Sense, Settings, Solution, Solver, Status,
    parse_mps as rust_parse_mps, parse_qps as rust_parse_qps,
    solve_milp_with_indicators as rust_solve_milp_with_indicators,
};
#[cfg(feature = "direct")]
use crate::{ProblemTangent, Sensitivity, SensitivityError, SolutionTangent};
#[cfg(feature = "direct")]
use numpy::PyArrayMethods;
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, ToPyArray};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use std::sync::Mutex;
use std::time::Duration;

#[pymodule]
fn _native(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<Layer>()?;
    module.add_class::<Saved>()?;
    module.add_class::<PySecondOrderCone>()?;
    module.add_class::<PyIndicator>()?;
    module.add_class::<PyProblem>()?;
    module.add_class::<PyControl>()?;
    module.add_class::<flight::FlightController>()?;
    module.add_function(wrap_pyfunction!(flight::flight_transition, module)?)?;
    module.add_class::<crate::trajectory::Dual>()?;
    module.add_class::<trajectory::PyTerms>()?;
    module.add_function(wrap_pyfunction!(trajectory::solve_trajectory, module)?)?;
    module.add_class::<game::BoardGame>()?;
    module.add_class::<game::Policy>()?;
    module.add_function(wrap_pyfunction!(game::game_routes, module)?)?;
    module.add_class::<PyProgress>()?;
    module.add_class::<PyResiduals>()?;
    module.add_class::<PyCertificate>()?;
    module.add_class::<PySolution>()?;
    module.add_class::<PyIncumbent>()?;
    module.add_class::<PyMilpSolution>()?;
    module.add_class::<PyMpsModel>()?;
    module.add_class::<PySolver>()?;
    #[cfg(feature = "direct")]
    {
        module.add_class::<PyProblemTangent>()?;
        module.add_class::<PySolutionTangent>()?;
        module.add_class::<PySensitivity>()?;
    }
    module.add_function(wrap_pyfunction!(has_direct, module)?)?;
    module.add_function(wrap_pyfunction!(has_wgpu, module)?)?;
    module.add_function(wrap_pyfunction!(has_cuda, module)?)?;
    module.add_function(wrap_pyfunction!(parse_mps, module)?)?;
    module.add_function(wrap_pyfunction!(parse_qps, module)?)?;
    module.add_function(wrap_pyfunction!(solve_milp, module)?)?;
    Ok(())
}

type Input<'py> = PyReadonlyArray1<'py, f64>;
type Array<'py> = Bound<'py, PyArray1<f64>>;

#[pyfunction]
fn has_direct() -> bool {
    cfg!(feature = "direct")
}

#[pyfunction]
fn has_wgpu() -> bool {
    cfg!(feature = "wgpu")
}

#[pyfunction]
fn has_cuda() -> bool {
    cfg!(feature = "cuda")
}

#[pyclass(frozen, module = "jkopt._native")]
struct Layer(Mutex<QuadraticLayer>);

#[pyclass(frozen, module = "jkopt._native")]
struct Saved(LayerOutput);

#[pymethods]
impl Saved {
    // Higher derivatives use the original double-precision solution.
    fn primal<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.primal().to_pyarray(py)
    }

    // Compiled graphs save tensors instead of a Python solver handle.
    fn dual<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.dual().to_pyarray(py)
    }
}

fn indices(input: PyReadonlyArray1<'_, i64>) -> PyResult<Vec<u32>> {
    input
        .as_slice()?
        .iter()
        .map(|&i| {
            u32::try_from(i).map_err(|_| PyValueError::new_err("CSR index outside u32 range"))
        })
        .collect()
}

fn layer_error(error: LayerError) -> PyErr {
    match error {
        LayerError::Shape
        | LayerError::InvalidData
        | LayerError::Rank
        | LayerError::Settings(_)
        | LayerError::ForeignOutput => PyValueError::new_err(error.to_string()),
        _ => PyRuntimeError::new_err(error.to_string()),
    }
}

fn into_readonly_pyarray(py: Python<'_>, values: Vec<f64>) -> PyResult<Py<PyArray1<f64>>> {
    let arr = values.into_pyarray(py);
    arr.getattr("flags")?.setattr("writeable", false)?;
    Ok(arr.unbind())
}

fn value_error(error: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(error.to_string())
}

fn runtime_error(error: impl std::fmt::Display) -> PyErr {
    PyRuntimeError::new_err(error.to_string())
}

#[pymethods]
impl Layer {
    #[new]
    fn new(
        py: Python<'_>,
        row_ptr: PyReadonlyArray1<'_, i64>,
        col_idx: PyReadonlyArray1<'_, i64>,
        values: Input<'_>,
        curvature: Input<'_>,
        compliance: Input<'_>,
        tolerance: f64,
    ) -> PyResult<Self> {
        let (ptr, idx) = (indices(row_ptr)?, indices(col_idx)?);
        let values = values.as_slice()?.to_vec();
        let d = curvature.as_slice()?.to_vec();
        let r = compliance.as_slice()?.to_vec();

        py.detach(move || {
            let a = Csr::from_raw_parts(r.len(), d.len(), ptr, idx, values).map_err(value_error)?;
            let settings = Settings {
                tolerance,
                ..Settings::default()
            };
            let layer = QuadraticLayer::new(a, d, r, settings).map_err(layer_error)?;
            Ok(Self(Mutex::new(layer)))
        })
    }

    fn forward<'py>(
        &self,
        py: Python<'py>,
        costs: Input<'_>,
        targets: Input<'_>,
    ) -> PyResult<(Array<'py>, Saved)> {
        let costs_slice = costs.as_slice()?;
        let targets_slice = targets.as_slice()?;
        let output = if let Ok(mut guard) = self.0.try_lock() {
            guard
                .forward(costs_slice, targets_slice)
                .map_err(layer_error)?
        } else {
            let costs = costs_slice.to_vec();
            let targets = targets_slice.to_vec();
            py.detach(|| self.lock()?.forward(&costs, &targets).map_err(layer_error))?
        };
        // PyTorch may mutate the returned tensor. Keep the original for the adjoint.
        Ok((output.primal().to_pyarray(py), Saved(output)))
    }

    fn adjoint<'py>(
        &self,
        py: Python<'py>,
        primal: Input<'_>,
        dual: Input<'_>,
    ) -> PyResult<(Array<'py>, Array<'py>)> {
        let primal_slice = primal.as_slice()?;
        let dual_slice = dual.as_slice()?;
        let output = if let Ok(mut guard) = self.0.try_lock() {
            guard
                .adjoint(primal_slice, dual_slice)
                .map_err(layer_error)?
        } else {
            let primal = primal_slice.to_vec();
            let dual = dual_slice.to_vec();
            py.detach(|| self.lock()?.adjoint(&primal, &dual).map_err(layer_error))?
        };
        Ok((output.primal().to_pyarray(py), output.dual().to_pyarray(py)))
    }

    fn backward<'py>(
        &self,
        py: Python<'py>,
        saved: &Saved,
        upstream: Input<'_>,
    ) -> PyResult<[Array<'py>; 5]> {
        let upstream_slice = upstream.as_slice()?;
        let g = if let Ok(mut guard) = self.0.try_lock() {
            guard
                .backward(&saved.0, upstream_slice)
                .map_err(layer_error)?
        } else {
            let upstream = upstream_slice.to_vec();
            py.detach(|| {
                self.lock()?
                    .backward(&saved.0, &upstream)
                    .map_err(layer_error)
            })?
        };
        Ok([g.costs, g.targets, g.values, g.curvature, g.compliance].map(|v| v.into_pyarray(py)))
    }
}

impl Layer {
    fn lock(&self) -> PyResult<std::sync::MutexGuard<'_, QuadraticLayer>> {
        self.0
            .lock()
            .map_err(|_| PyRuntimeError::new_err("quadratic layer lock poisoned"))
    }
}

fn sense_from_str(s: &str) -> PyResult<Sense> {
    match s {
        "minimize" | "min" => Ok(Sense::Minimize),
        "maximize" | "max" => Ok(Sense::Maximize),
        _ => Err(PyValueError::new_err(format!(
            "invalid sense {s:?}; expected 'minimize' or 'maximize'"
        ))),
    }
}

fn sense_to_str(sense: Sense) -> &'static str {
    match sense {
        Sense::Minimize => "minimize",
        Sense::Maximize => "maximize",
    }
}

fn status_to_str(status: Status) -> &'static str {
    match status {
        Status::Optimal => "optimal",
        Status::Infeasible => "infeasible",
        Status::Unbounded => "unbounded",
        Status::IterationLimit => "iteration_limit",
        Status::TimeLimit => "time_limit",
        Status::Interrupted => "interrupted",
        Status::NumericalError => "numerical_error",
        Status::DeviceError => "device_error",
    }
}

fn milp_status_to_str(status: MilpStatus) -> &'static str {
    match status {
        MilpStatus::Optimal => "optimal",
        MilpStatus::Infeasible => "infeasible",
        MilpStatus::NodeLimit => "node_limit",
        MilpStatus::IterationLimit => "iteration_limit",
        MilpStatus::TimeLimit => "time_limit",
        MilpStatus::Interrupted => "interrupted",
        MilpStatus::UnboundedRelaxation => "unbounded_relaxation",
        MilpStatus::NumericalError => "numerical_error",
    }
}

fn milp_method_to_str(method: MilpMethod) -> String {
    match method {
        MilpMethod::Presolve => "presolve".to_owned(),
        MilpMethod::FixedChargeFlow(device) => format!("fixed_charge_flow({device})"),
        MilpMethod::BinaryPacking => "binary_packing".to_owned(),
        MilpMethod::BinPacking => "bin_packing".to_owned(),
        MilpMethod::QuadraticAssignment => "quadratic_assignment".to_owned(),
        MilpMethod::BranchAndBound => "branch_and_bound".to_owned(),
    }
}

fn basis_status_to_str(status: BasisStatus) -> &'static str {
    match status {
        BasisStatus::Basic => "basic",
        BasisStatus::Lower => "lower",
        BasisStatus::Upper => "upper",
        BasisStatus::Free => "free",
    }
}

fn precision_from_str(s: &str) -> PyResult<Precision> {
    match s {
        "f64" | "float64" => Ok(Precision::F64),
        "f32" | "float32" => Ok(Precision::F32),
        _ => Err(PyValueError::new_err(format!(
            "invalid precision {s:?}; expected 'f64' or 'f32'"
        ))),
    }
}

fn parse_grid(dims: &str) -> PyResult<(usize, usize)> {
    let (r, c) = dims
        .split_once('x')
        .ok_or_else(|| PyValueError::new_err(format!("invalid grid shape {dims:?}")))?;
    let rows = r
        .parse::<usize>()
        .map_err(|_| PyValueError::new_err(format!("invalid grid rows {r:?}")))?;

    let cols = c
        .parse::<usize>()
        .map_err(|_| PyValueError::new_err(format!("invalid grid cols {c:?}")))?;
    Ok((rows, cols))
}

fn device_from_str(s: &str) -> PyResult<Device> {
    if s == "cpu" {
        return Ok(Device::Cpu);
    }
    if s == "wgpu" {
        return Ok(Device::Wgpu);
    }
    if s == "cuda" {
        return Ok(Device::Cuda);
    }
    if let Some(dims) = s.strip_prefix("cpu:") {
        let (rows, cols) = parse_grid(dims)?;
        return Ok(Device::CpuGrid { rows, cols });
    }
    if let Some(dims) = s.strip_prefix("cuda:") {
        let (rows, cols) = parse_grid(dims)?;
        return Ok(Device::CudaGrid { rows, cols });
    }

    Err(PyValueError::new_err(format!(
        "invalid device {s:?}; expected 'cpu', 'wgpu', 'cuda', 'cpu:RxC', or 'cuda:RxC'"
    )))
}

#[allow(clippy::too_many_arguments)]
fn build_settings(
    device: &str,
    precision: &str,
    tolerance: f64,
    iteration_limit: u64,
    time_limit: Option<f64>,
    check_every: u32,
    threads: usize,
    control: Option<&PyControl>,
) -> PyResult<Settings> {
    let time_limit = match time_limit {
        None => None,
        Some(secs) => Some(Duration::try_from_secs_f64(secs).map_err(|_| {
            PyValueError::new_err("time_limit must be finite, nonnegative, and fit in Duration")
        })?),
    };

    Ok(Settings {
        device: device_from_str(device)?,
        precision: precision_from_str(precision)?,
        tolerance,
        iteration_limit,
        time_limit,
        check_every,
        threads,
        control: control.map(|c| c.0.clone()),
    })
}

fn csr_from_arrays(
    num_rows: usize,
    num_cols: usize,
    row_ptr: PyReadonlyArray1<'_, i64>,
    col_idx: PyReadonlyArray1<'_, i64>,
    values: Input<'_>,
) -> PyResult<Csr<f64>> {
    let ptr = indices(row_ptr)?;
    let idx = indices(col_idx)?;
    let values = values.as_slice()?.to_vec();
    Csr::from_raw_parts(num_rows, num_cols, ptr, idx, values).map_err(value_error)
}

#[pyclass(
    frozen,
    from_py_object,
    name = "SecondOrderCone",
    module = "jkopt._native"
)]
#[derive(Clone)]
struct PySecondOrderCone(SecondOrderCone);

#[pymethods]
impl PySecondOrderCone {
    #[new]
    fn new(first_row: usize, offset: Input<'_>) -> PyResult<Self> {
        let offset = offset.as_slice()?.to_vec();
        SecondOrderCone::new(first_row, offset)
            .map(Self)
            .map_err(value_error)
    }

    #[getter]
    fn first_row(&self) -> usize {
        self.0.rows().start
    }

    #[getter]
    fn dim(&self) -> usize {
        self.0.rows().len()
    }

    #[getter]
    fn offset<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.offset().to_pyarray(py)
    }
}

#[pyclass(frozen, from_py_object, name = "Indicator", module = "jkopt._native")]
#[derive(Clone)]
struct PyIndicator(Indicator);

#[pymethods]
impl PyIndicator {
    #[new]
    fn new(row: usize, column: usize, value: bool, lower: f64, upper: f64) -> Self {
        Self(Indicator {
            row,
            column,
            value,
            lower,
            upper,
        })
    }

    #[getter]
    fn row(&self) -> usize {
        self.0.row
    }

    #[getter]
    fn column(&self) -> usize {
        self.0.column
    }

    #[getter]
    fn value(&self) -> bool {
        self.0.value
    }

    #[getter]
    fn lower(&self) -> f64 {
        self.0.lower
    }

    #[getter]
    fn upper(&self) -> f64 {
        self.0.upper
    }
}

#[pyclass(frozen, name = "Problem", module = "jkopt._native")]
#[derive(Clone)]
struct PyProblem(Problem);

#[pymethods]
impl PyProblem {
    #[new]
    #[pyo3(signature = (
        sense,
        objective,
        row_ptr,
        col_idx,
        values,
        row_lower,
        row_upper,
        var_lower,
        var_upper,
        *,
        offset = 0.0,
        q_row_ptr = None,
        q_col_idx = None,
        q_values = None,
        cones = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        sense: &str,
        objective: Input<'_>,
        row_ptr: PyReadonlyArray1<'_, i64>,
        col_idx: PyReadonlyArray1<'_, i64>,
        values: Input<'_>,
        row_lower: Input<'_>,
        row_upper: Input<'_>,
        var_lower: Input<'_>,
        var_upper: Input<'_>,
        offset: f64,
        q_row_ptr: Option<PyReadonlyArray1<'_, i64>>,
        q_col_idx: Option<PyReadonlyArray1<'_, i64>>,
        q_values: Option<Input<'_>>,
        cones: Option<Vec<PySecondOrderCone>>,
    ) -> PyResult<Self> {
        let sense = sense_from_str(sense)?;
        let obj = objective.as_slice()?.to_vec();
        let row_lo = row_lower.as_slice()?.to_vec();
        let row_hi = row_upper.as_slice()?.to_vec();
        let var_lo = var_lower.as_slice()?.to_vec();
        let var_hi = var_upper.as_slice()?.to_vec();
        let num_rows = row_lo.len();
        let num_vars = obj.len();
        let a = csr_from_arrays(num_rows, num_vars, row_ptr, col_idx, values)?;
        let rows = Bounds::new(row_lo, row_hi).map_err(value_error)?;
        let vars = Bounds::new(var_lo, var_hi).map_err(value_error)?;
        let mut problem = match sense {
            Sense::Minimize => Problem::minimize(obj, a, rows, vars),
            Sense::Maximize => Problem::maximize(obj, a, rows, vars),
        }
        .map_err(value_error)?;

        if offset != 0.0 {
            problem = problem.with_offset(offset).map_err(value_error)?;
        }

        match (q_row_ptr, q_col_idx, q_values) {
            (Some(ptr), Some(idx), Some(vals)) => {
                let q = csr_from_arrays(num_vars, num_vars, ptr, idx, vals)?;
                problem = problem.with_quadratic(q).map_err(value_error)?;
            }
            (None, None, None) => {}
            _ => {
                return Err(PyValueError::new_err(
                    "q_row_ptr, q_col_idx, and q_values must all be provided together",
                ));
            }
        }

        if let Some(cones) = cones {
            let cones = cones.into_iter().map(|c| c.0).collect();
            problem = problem.with_cones(cones).map_err(value_error)?;
        }

        Ok(Self(problem))
    }

    #[getter]
    fn num_vars(&self) -> usize {
        self.0.num_vars()
    }

    #[getter]
    fn num_rows(&self) -> usize {
        self.0.num_rows()
    }

    #[getter]
    fn sense(&self) -> &'static str {
        sense_to_str(self.0.sense())
    }

    #[getter]
    fn offset(&self) -> f64 {
        self.0.offset()
    }

    #[getter]
    fn objective<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.objective().to_pyarray(py)
    }

    #[getter]
    fn row_lower<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.row_bounds().lower().to_pyarray(py)
    }

    #[getter]
    fn row_upper<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.row_bounds().upper().to_pyarray(py)
    }

    #[getter]
    fn var_lower<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.var_bounds().lower().to_pyarray(py)
    }

    #[getter]
    fn var_upper<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.var_bounds().upper().to_pyarray(py)
    }

    #[getter]
    fn has_quadratic(&self) -> bool {
        self.0.quadratic().is_some()
    }

    #[getter]
    fn num_cones(&self) -> usize {
        self.0.cones().len()
    }

    fn objective_value(&self, x: Input<'_>) -> PyResult<f64> {
        let slice = x.as_slice()?;
        if slice.len() != self.0.num_vars() {
            return Err(PyValueError::new_err(format!(
                "expected x of length {}, got {}",
                self.0.num_vars(),
                slice.len()
            )));
        }
        Ok(self.0.objective_value(slice))
    }
}

#[pyclass(frozen, name = "Progress", module = "jkopt._native")]
#[derive(Clone, Copy)]
struct PyProgress(Progress);

#[pymethods]
impl PyProgress {
    #[getter]
    fn iterations(&self) -> u64 {
        self.0.iterations
    }

    #[getter]
    fn nodes(&self) -> u64 {
        self.0.nodes
    }

    #[getter]
    fn incumbent(&self) -> Option<f64> {
        self.0.incumbent
    }

    #[getter]
    fn best_bound(&self) -> Option<f64> {
        self.0.best_bound
    }
}

#[pyclass(frozen, name = "Control", module = "jkopt._native")]
#[derive(Clone)]
struct PyControl(Control);

#[pymethods]
impl PyControl {
    #[new]
    fn new() -> Self {
        Self(Control::new())
    }

    fn cancel(&self) {
        self.0.cancel();
    }

    fn reset(&self) {
        self.0.reset();
    }

    fn is_cancelled(&self) -> bool {
        self.0.is_cancelled()
    }

    fn progress(&self) -> PyProgress {
        PyProgress(self.0.progress())
    }
}

#[pyclass(frozen, name = "Residuals", module = "jkopt._native")]
#[derive(Clone, Copy)]
struct PyResiduals(Residuals);

#[pymethods]
impl PyResiduals {
    #[getter]
    fn primal(&self) -> f64 {
        self.0.primal
    }

    #[getter]
    fn dual(&self) -> f64 {
        self.0.dual
    }

    #[getter]
    fn gap(&self) -> f64 {
        self.0.gap
    }
}

#[pyclass(frozen, name = "Certificate", module = "jkopt._native")]
#[derive(Clone)]
struct PyCertificate(Certificate);

#[pymethods]
impl PyCertificate {
    #[getter]
    fn kind(&self) -> &'static str {
        match &self.0 {
            Certificate::Infeasible { .. } => "infeasible",
            Certificate::Unbounded { .. } | Certificate::RationalUnbounded { .. } => "unbounded",
        }
    }

    #[getter]
    fn y<'py>(&self, py: Python<'py>) -> Option<Array<'py>> {
        match &self.0 {
            Certificate::Infeasible { y } => Some(y.to_pyarray(py)),
            Certificate::Unbounded { .. } | Certificate::RationalUnbounded { .. } => None,
        }
    }

    #[getter]
    fn feasible<'py>(&self, py: Python<'py>) -> Option<Array<'py>> {
        match &self.0 {
            Certificate::Infeasible { .. } => None,
            Certificate::Unbounded { feasible, .. } => Some(feasible.to_pyarray(py)),
            Certificate::RationalUnbounded {
                numerators,
                denominator,
                ..
            } => Some(
                numerators
                    .iter()
                    .map(|&x| x as f64 / *denominator as f64)
                    .collect::<Vec<_>>()
                    .to_pyarray(py),
            ),
        }
    }

    #[getter]
    fn direction<'py>(&self, py: Python<'py>) -> Option<Array<'py>> {
        match &self.0 {
            Certificate::Infeasible { .. } => None,
            Certificate::Unbounded { direction, .. } => Some(direction.to_pyarray(py)),
            Certificate::RationalUnbounded { direction, .. } => Some(
                direction
                    .iter()
                    .map(|&x| x as f64)
                    .collect::<Vec<_>>()
                    .to_pyarray(py),
            ),
        }
    }

    fn verify(&self, py: Python<'_>, problem: &PyProblem) -> bool {
        let cert = self.0.clone();
        let problem = problem.0.clone();
        py.detach(move || cert.verify(&problem))
    }
}

#[pyclass(frozen, name = "Solution", module = "jkopt._native")]
struct PySolution {
    status: Status,
    certificate: Option<PyCertificate>,
    x: Py<PyArray1<f64>>,
    y: Py<PyArray1<f64>>,
    objective: f64,
    dual_objective: f64,
    residuals: Residuals,
    iterations: u64,
    restarts: u32,
    solve_time: Duration,
}

impl PySolution {
    fn from_solution(py: Python<'_>, sol: Solution) -> PyResult<Self> {
        Ok(Self {
            status: sol.status,
            certificate: sol.certificate.map(PyCertificate),
            x: into_readonly_pyarray(py, sol.x)?,
            y: into_readonly_pyarray(py, sol.y)?,
            objective: sol.objective,
            dual_objective: sol.dual_objective,
            residuals: sol.residuals,
            iterations: sol.iterations,
            restarts: sol.restarts,
            solve_time: sol.solve_time,
        })
    }

    #[cfg(feature = "direct")]
    fn to_solution(&self, py: Python<'_>) -> PyResult<Solution> {
        let x = self.x.bind(py).readonly().as_slice()?.to_vec();
        let y = self.y.bind(py).readonly().as_slice()?.to_vec();
        Ok(Solution {
            status: self.status,
            certificate: self.certificate.as_ref().map(|c| c.0.clone()),
            x,
            y,
            objective: self.objective,
            dual_objective: self.dual_objective,
            residuals: self.residuals,
            iterations: self.iterations,
            restarts: self.restarts,
            solve_time: self.solve_time,
        })
    }
}

#[pymethods]
impl PySolution {
    #[getter]
    fn status(&self) -> &'static str {
        status_to_str(self.status)
    }

    #[getter]
    fn certificate(&self) -> Option<PyCertificate> {
        self.certificate.clone()
    }

    #[getter]
    fn x<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        self.x.bind(py).clone()
    }

    #[getter]
    fn y<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        self.y.bind(py).clone()
    }

    #[getter]
    fn objective(&self) -> f64 {
        self.objective
    }

    #[getter]
    fn dual_objective(&self) -> f64 {
        self.dual_objective
    }

    #[getter]
    fn residuals(&self) -> PyResiduals {
        PyResiduals(self.residuals)
    }

    #[getter]
    fn iterations(&self) -> u64 {
        self.iterations
    }

    #[getter]
    fn restarts(&self) -> u32 {
        self.restarts
    }

    #[getter]
    fn solve_time(&self) -> f64 {
        self.solve_time.as_secs_f64()
    }
}

#[pyclass(frozen, name = "Incumbent", module = "jkopt._native")]
struct PyIncumbent {
    x: Py<PyArray1<f64>>,
    objective: f64,
    violation: f64,
}

impl PyIncumbent {
    fn from_incumbent(py: Python<'_>, inc: Incumbent) -> PyResult<Self> {
        Ok(Self {
            x: into_readonly_pyarray(py, inc.x)?,
            objective: inc.objective,
            violation: inc.violation,
        })
    }
}

#[pymethods]
impl PyIncumbent {
    #[getter]
    fn x<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        self.x.bind(py).clone()
    }

    #[getter]
    fn objective(&self) -> f64 {
        self.objective
    }

    #[getter]
    fn violation(&self) -> f64 {
        self.violation
    }
}

#[pyclass(frozen, name = "MilpSolution", module = "jkopt._native")]
struct PyMilpSolution {
    method: MilpMethod,
    status: MilpStatus,
    incumbent: Option<Py<PyIncumbent>>,
    first_incumbent_time: Option<Duration>,
    best_bound: Option<f64>,
    gap: Option<f64>,
    nodes: u64,
    iterations: u64,
    solve_time: Duration,
}

impl PyMilpSolution {
    fn from_milp_solution(py: Python<'_>, sol: MilpSolution) -> PyResult<Self> {
        let incumbent = match sol.incumbent {
            Some(inc) => Some(Py::new(py, PyIncumbent::from_incumbent(py, inc)?)?),
            None => None,
        };
        Ok(Self {
            method: sol.method,
            status: sol.status,
            incumbent,
            first_incumbent_time: sol.first_incumbent_time,
            best_bound: sol.best_bound,
            gap: sol.gap,
            nodes: sol.nodes,
            iterations: sol.iterations,
            solve_time: sol.solve_time,
        })
    }
}

#[pymethods]
impl PyMilpSolution {
    #[getter]
    fn method(&self) -> String {
        milp_method_to_str(self.method)
    }

    #[getter]
    fn status(&self) -> &'static str {
        milp_status_to_str(self.status)
    }

    #[getter]
    fn incumbent<'py>(&self, py: Python<'py>) -> Option<Bound<'py, PyIncumbent>> {
        self.incumbent.as_ref().map(|inc| inc.bind(py).clone())
    }

    #[getter]
    fn first_incumbent_time(&self) -> Option<f64> {
        self.first_incumbent_time.map(|d| d.as_secs_f64())
    }

    #[getter]
    fn best_bound(&self) -> Option<f64> {
        self.best_bound
    }

    #[getter]
    fn gap(&self) -> Option<f64> {
        self.gap
    }

    #[getter]
    fn nodes(&self) -> u64 {
        self.nodes
    }

    #[getter]
    fn iterations(&self) -> u64 {
        self.iterations
    }

    #[getter]
    fn solve_time(&self) -> f64 {
        self.solve_time.as_secs_f64()
    }
}

#[pyclass(frozen, name = "MpsModel", module = "jkopt._native")]
struct PyMpsModel(MpsModel);

#[pymethods]
impl PyMpsModel {
    #[getter]
    fn name(&self) -> &str {
        &self.0.name
    }

    #[getter]
    fn problem(&self) -> PyProblem {
        PyProblem(self.0.problem.clone())
    }

    #[getter]
    fn row_names(&self) -> Vec<String> {
        self.0.row_names.clone()
    }

    #[getter]
    fn column_names(&self) -> Vec<String> {
        self.0.column_names.clone()
    }

    #[getter]
    fn integer_columns(&self) -> Vec<usize> {
        self.0.integer_columns.clone()
    }

    #[getter]
    fn indicators(&self) -> Vec<PyIndicator> {
        self.0.indicators.iter().copied().map(PyIndicator).collect()
    }

    #[pyo3(signature = (
        *,
        node_limit = 10_000,
        device = "cpu",
        precision = "f64",
        tolerance = 1e-4,
        iteration_limit = u64::MAX,
        time_limit = None,
        check_every = 64,
        threads = 1,
        control = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn solve_milp(
        &self,
        py: Python<'_>,
        node_limit: u64,
        device: &str,
        precision: &str,
        tolerance: f64,
        iteration_limit: u64,
        time_limit: Option<f64>,
        check_every: u32,
        threads: usize,
        control: Option<&PyControl>,
    ) -> PyResult<PyMilpSolution> {
        let settings = build_settings(
            device,
            precision,
            tolerance,
            iteration_limit,
            time_limit,
            check_every,
            threads,
            control,
        )?;
        let model = self.0.clone();
        let sol = py
            .detach(move || model.solve_milp(settings, node_limit))
            .map_err(value_error)?;
        PyMilpSolution::from_milp_solution(py, sol)
    }
}

#[pyfunction]
fn parse_mps(py: Python<'_>, text: &str) -> PyResult<PyMpsModel> {
    let owned = text.to_owned();
    let model = py
        .detach(move || rust_parse_mps(&owned))
        .map_err(value_error)?;
    Ok(PyMpsModel(model))
}

#[pyfunction]
fn parse_qps(py: Python<'_>, text: &str) -> PyResult<PyMpsModel> {
    let owned = text.to_owned();
    let model = py
        .detach(move || rust_parse_qps(&owned))
        .map_err(value_error)?;
    Ok(PyMpsModel(model))
}

#[pyfunction]
#[pyo3(signature = (
    problem,
    integer_columns,
    indicators = None,
    *,
    node_limit = 10_000,
    device = "cpu",
    precision = "f64",
    tolerance = 1e-4,
    iteration_limit = u64::MAX,
    time_limit = None,
    check_every = 64,
    threads = 1,
    control = None,
))]
#[allow(clippy::too_many_arguments)]
fn solve_milp(
    py: Python<'_>,
    problem: &PyProblem,
    integer_columns: Vec<usize>,
    indicators: Option<Vec<PyIndicator>>,
    node_limit: u64,
    device: &str,
    precision: &str,
    tolerance: f64,
    iteration_limit: u64,
    time_limit: Option<f64>,
    check_every: u32,
    threads: usize,
    control: Option<&PyControl>,
) -> PyResult<PyMilpSolution> {
    let settings = build_settings(
        device,
        precision,
        tolerance,
        iteration_limit,
        time_limit,
        check_every,
        threads,
        control,
    )?;
    let problem = problem.0.clone();
    let indicators: Vec<Indicator> = indicators
        .unwrap_or_default()
        .into_iter()
        .map(|i| i.0)
        .collect();
    let sol = py
        .detach(move || {
            rust_solve_milp_with_indicators(
                &problem,
                &integer_columns,
                &indicators,
                settings,
                node_limit,
            )
        })
        .map_err(value_error)?;
    PyMilpSolution::from_milp_solution(py, sol)
}

#[pyclass(frozen, name = "Solver", module = "jkopt._native")]
struct PySolver(Mutex<Solver>);

#[pymethods]
impl PySolver {
    #[new]
    #[pyo3(signature = (
        problem,
        *,
        method = "auto",
        device = "cpu",
        precision = "f64",
        tolerance = 1e-4,
        iteration_limit = u64::MAX,
        time_limit = None,
        check_every = 64,
        threads = 1,
        control = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        problem: &PyProblem,
        method: &str,
        device: &str,
        precision: &str,
        tolerance: f64,
        iteration_limit: u64,
        time_limit: Option<f64>,
        check_every: u32,
        threads: usize,
        control: Option<&PyControl>,
    ) -> PyResult<Self> {
        let settings = build_settings(
            device,
            precision,
            tolerance,
            iteration_limit,
            time_limit,
            check_every,
            threads,
            control,
        )?;
        let problem = problem.0.clone();
        let method = method.to_owned();
        let solver = py.detach(move || match method.as_str() {
            "auto" => {
                if problem.quadratic().is_some() {
                    Solver::new_qp(&problem, settings)
                } else if !problem.cones().is_empty() {
                    Solver::new_socp(&problem, settings)
                } else {
                    Solver::new_auto(&problem, settings)
                }
                .map_err(value_error)
            }
            "pdhg" => Solver::new(&problem, settings).map_err(value_error),
            "lp" => Solver::new_lp(&problem, settings).map_err(value_error),
            "qp" => Solver::new_qp(&problem, settings).map_err(value_error),
            "socp" => Solver::new_socp(&problem, settings).map_err(value_error),
            "simplex" => Solver::new_simplex(&problem, settings).map_err(value_error),
            "direct" => Solver::new_direct(&problem, settings).map_err(value_error),
            other => Err(PyValueError::new_err(format!(
                "invalid method {other:?}; expected 'auto', 'pdhg', 'lp', 'qp', 'socp', 'simplex', or 'direct'"
            ))),
        })?;
        Ok(Self(Mutex::new(solver)))
    }

    fn problem(&self, py: Python<'_>) -> PyResult<PyProblem> {
        let problem = py.detach(|| Ok::<_, PyErr>(self.lock()?.problem().clone()))?;
        Ok(PyProblem(problem))
    }

    fn solve(&self, py: Python<'_>) -> PyResult<PySolution> {
        let sol = py.detach(|| Ok::<_, PyErr>(self.lock()?.solve()))?;
        PySolution::from_solution(py, sol)
    }

    #[pyo3(signature = (
        *,
        device = "cpu",
        precision = "f64",
        tolerance = 1e-4,
        iteration_limit = u64::MAX,
        time_limit = None,
        check_every = 64,
        threads = 1,
        control = None,
    ))]
    #[allow(clippy::too_many_arguments)]
    fn crossover(
        &self,
        py: Python<'_>,
        device: &str,
        precision: &str,
        tolerance: f64,
        iteration_limit: u64,
        time_limit: Option<f64>,
        check_every: u32,
        threads: usize,
        control: Option<&PyControl>,
    ) -> PyResult<u64> {
        let settings = build_settings(
            device,
            precision,
            tolerance,
            iteration_limit,
            time_limit,
            check_every,
            threads,
            control,
        )?;
        py.detach(|| self.lock()?.crossover(settings).map_err(value_error))
    }

    fn basis(&self, py: Python<'_>) -> PyResult<Option<(Vec<&'static str>, Vec<&'static str>)>> {
        py.detach(|| {
            Ok(self.lock()?.basis().map(|(cols, rows)| {
                (
                    cols.iter().copied().map(basis_status_to_str).collect(),
                    rows.iter().copied().map(basis_status_to_str).collect(),
                )
            }))
        })
    }

    fn warm_start(&self, py: Python<'_>, x: Input<'_>, y: Input<'_>) -> PyResult<()> {
        let x_slice = x.as_slice()?;
        let y_slice = y.as_slice()?;
        if let Ok(mut guard) = self.0.try_lock() {
            return guard.warm_start(x_slice, y_slice).map_err(value_error);
        }
        let x = x_slice.to_vec();
        let y = y_slice.to_vec();
        py.detach(|| self.lock()?.warm_start(&x, &y).map_err(value_error))
    }

    fn set_objective(&self, py: Python<'_>, objective: Input<'_>) -> PyResult<()> {
        let objective = objective.as_slice()?.to_vec();
        py.detach(|| self.lock()?.set_objective(objective).map_err(value_error))
    }

    fn set_row_bounds(&self, py: Python<'_>, lower: Input<'_>, upper: Input<'_>) -> PyResult<()> {
        let bounds = Bounds::new(lower.as_slice()?.to_vec(), upper.as_slice()?.to_vec())
            .map_err(value_error)?;
        py.detach(|| self.lock()?.set_row_bounds(bounds).map_err(value_error))
    }

    fn set_var_bounds(&self, py: Python<'_>, lower: Input<'_>, upper: Input<'_>) -> PyResult<()> {
        let bounds = Bounds::new(lower.as_slice()?.to_vec(), upper.as_slice()?.to_vec())
            .map_err(value_error)?;
        py.detach(|| self.lock()?.set_var_bounds(bounds).map_err(value_error))
    }
}

impl PySolver {
    fn lock(&self) -> PyResult<std::sync::MutexGuard<'_, Solver>> {
        self.0
            .lock()
            .map_err(|_| runtime_error("solver lock poisoned"))
    }
}

#[cfg(feature = "direct")]
fn sensitivity_error(error: SensitivityError) -> PyErr {
    PyValueError::new_err(error.to_string())
}

#[cfg(feature = "direct")]
#[pyclass(frozen, name = "ProblemTangent", module = "jkopt._native")]
#[derive(Clone)]
struct PyProblemTangent(ProblemTangent);

#[cfg(feature = "direct")]
#[pymethods]
impl PyProblemTangent {
    #[new]
    #[pyo3(signature = (
        objective,
        row_lower,
        row_upper,
        var_lower,
        var_upper,
        constraints,
        quadratic = None,
    ))]
    fn new(
        objective: Input<'_>,
        row_lower: Input<'_>,
        row_upper: Input<'_>,
        var_lower: Input<'_>,
        var_upper: Input<'_>,
        constraints: Input<'_>,
        quadratic: Option<Input<'_>>,
    ) -> PyResult<Self> {
        let obj = objective.as_slice()?.to_vec();
        let n = obj.len();
        let dummy = Problem::minimize(
            vec![0.0; n],
            Csr::from_triplets(0, n, std::iter::empty::<(usize, usize, f64)>())
                .map_err(value_error)?,
            Bounds::free(0),
            Bounds::free(n),
        )
        .map_err(value_error)?;
        let mut tangent = ProblemTangent::zeros(&dummy);
        tangent.objective = obj;
        tangent.row_lower = row_lower.as_slice()?.to_vec();
        tangent.row_upper = row_upper.as_slice()?.to_vec();
        tangent.var_lower = var_lower.as_slice()?.to_vec();
        tangent.var_upper = var_upper.as_slice()?.to_vec();
        tangent.constraints = constraints.as_slice()?.to_vec();
        tangent.quadratic = match quadratic {
            Some(q) => q.as_slice()?.to_vec(),
            None => Vec::new(),
        };
        Ok(Self(tangent))
    }

    #[staticmethod]
    fn zeros(problem: &PyProblem) -> Self {
        Self(ProblemTangent::zeros(&problem.0))
    }

    #[getter]
    fn objective<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.objective.to_pyarray(py)
    }

    #[getter]
    fn row_lower<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.row_lower.to_pyarray(py)
    }

    #[getter]
    fn row_upper<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.row_upper.to_pyarray(py)
    }

    #[getter]
    fn var_lower<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.var_lower.to_pyarray(py)
    }

    #[getter]
    fn var_upper<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.var_upper.to_pyarray(py)
    }

    #[getter]
    fn constraints<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.constraints.to_pyarray(py)
    }

    #[getter]
    fn quadratic<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.quadratic.to_pyarray(py)
    }
}

#[cfg(feature = "direct")]
#[pyclass(frozen, name = "SolutionTangent", module = "jkopt._native")]
#[derive(Clone)]
struct PySolutionTangent(SolutionTangent);

#[cfg(feature = "direct")]
#[pymethods]
impl PySolutionTangent {
    #[new]
    fn new(x: Input<'_>, y: Input<'_>, objective: f64) -> PyResult<Self> {
        let x_vec = x.as_slice()?.to_vec();
        let n = x_vec.len();
        let mut tangent = SolutionTangent::zeros(
            &Problem::minimize(
                vec![0.0; n],
                Csr::from_triplets(0, n, std::iter::empty::<(usize, usize, f64)>())
                    .map_err(value_error)?,
                Bounds::free(0),
                Bounds::free(n),
            )
            .map_err(value_error)?,
        );
        tangent.x = x_vec;
        tangent.y = y.as_slice()?.to_vec();
        tangent.objective = objective;
        Ok(Self(tangent))
    }

    #[staticmethod]
    fn zeros(problem: &PyProblem) -> Self {
        Self(SolutionTangent::zeros(&problem.0))
    }

    #[getter]
    fn x<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.x.to_pyarray(py)
    }

    #[getter]
    fn y<'py>(&self, py: Python<'py>) -> Array<'py> {
        self.0.y.to_pyarray(py)
    }

    #[getter]
    fn objective(&self) -> f64 {
        self.0.objective
    }
}

#[cfg(feature = "direct")]
#[pyclass(frozen, name = "Sensitivity", module = "jkopt._native")]
struct PySensitivity(Mutex<Sensitivity>);

#[cfg(feature = "direct")]
#[pymethods]
impl PySensitivity {
    #[new]
    fn new(py: Python<'_>, problem: &PyProblem, solution: &PySolution) -> PyResult<Self> {
        let problem = problem.0.clone();
        let solution = solution.to_solution(py)?;
        let sens = py
            .detach(move || Sensitivity::new(&problem, &solution))
            .map_err(sensitivity_error)?;
        Ok(Self(Mutex::new(sens)))
    }

    fn jvp(&self, py: Python<'_>, change: &PyProblemTangent) -> PyResult<PySolutionTangent> {
        let change = change.0.clone();
        let out = py.detach(|| self.lock()?.jvp(&change).map_err(sensitivity_error))?;
        Ok(PySolutionTangent(out))
    }

    fn vjp(&self, py: Python<'_>, upstream: &PySolutionTangent) -> PyResult<PyProblemTangent> {
        let upstream = upstream.0.clone();
        let out = py.detach(|| self.lock()?.vjp(&upstream).map_err(sensitivity_error))?;
        Ok(PyProblemTangent(out))
    }
}

#[cfg(feature = "direct")]
impl PySensitivity {
    fn lock(&self) -> PyResult<std::sync::MutexGuard<'_, Sensitivity>> {
        self.0
            .lock()
            .map_err(|_| runtime_error("sensitivity lock poisoned"))
    }
}
