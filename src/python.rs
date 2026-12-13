//! Private extension for the PyTorch package. Only owned data crosses a GIL release.

use crate::{Csr, LayerError, LayerOutput, QuadraticLayer, Settings};
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, ToPyArray};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use std::sync::Mutex;

#[pymodule]
fn _native(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<Layer>()
}

#[pyclass(frozen, module = "jkopt._native")]
struct Layer(Mutex<QuadraticLayer>);

#[pyclass(frozen, module = "jkopt._native")]
struct Saved(LayerOutput);

type Input<'py> = PyReadonlyArray1<'py, f64>;
type Array<'py> = Bound<'py, PyArray1<f64>>;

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
            let a = Csr::from_raw_parts(r.len(), d.len(), ptr, idx, values)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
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
        let costs = costs.as_slice()?.to_vec();
        let targets = targets.as_slice()?.to_vec();
        let output = py.detach(|| self.lock()?.forward(&costs, &targets).map_err(layer_error))?;
        // PyTorch may mutate the returned tensor. Keep the original for the adjoint.
        Ok((output.primal().to_pyarray(py), Saved(output)))
    }

    fn adjoint<'py>(
        &self,
        py: Python<'py>,
        primal: Input<'_>,
        dual: Input<'_>,
    ) -> PyResult<(Array<'py>, Array<'py>)> {
        let primal = primal.as_slice()?.to_vec();
        let dual = dual.as_slice()?.to_vec();
        let output = py.detach(|| self.lock()?.adjoint(&primal, &dual).map_err(layer_error))?;
        Ok((output.primal().to_pyarray(py), output.dual().to_pyarray(py)))
    }

    fn backward<'py>(
        &self,
        py: Python<'py>,
        saved: &Saved,
        upstream: Input<'_>,
    ) -> PyResult<[Array<'py>; 5]> {
        let upstream = upstream.as_slice()?.to_vec();
        let g = py.detach(|| {
            self.lock()?
                .backward(&saved.0, &upstream)
                .map_err(layer_error)
        })?;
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
