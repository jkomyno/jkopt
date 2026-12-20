//! Solves an MPS or QPS model in a browser, on WebGPU or on the CPU.
//!
//! Build with `scripts/build_web.sh`. See `examples/web/index.html` for a
//! one-shot solve and `examples/web/bench.html` for a persistent session.
#![cfg(target_family = "wasm")]

use jkopt::{Device, Precision, Settings, Solver};
use wasm_bindgen::prelude::*;

// Keep each sample numeric across the Wasm boundary. Boxing three
// JsValues per update also requires releasing them on the hot path.
#[cfg(feature = "hooks")]
#[wasm_bindgen(inline_js = "export function observe(f, k, x, y) { return f(k, x, y) !== false; }")]
extern "C" {
    #[wasm_bindgen(catch)]
    fn observe(f: &js_sys::Function, step: f64, x: f64, y: f64) -> Result<bool, JsValue>;
}

/// A reusable model, its CPU or GPU workspace and the latest warm start.
#[wasm_bindgen]
pub struct Session {
    solver: Solver,
    name: String,
    device: Device,
    precision: Precision,
    tolerance: f64,
    objective: Vec<f64>,
}

#[wasm_bindgen]
impl Session {
    /// The original objective, for constructing a sequence of updates.
    pub fn objective(&self) -> Vec<f64> {
        self.objective.clone()
    }

    /// Replaces the linear cost while retaining the matrix and warm start.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite costs and incorrect lengths.
    #[wasm_bindgen(js_name = setObjective)]
    pub fn set_objective(&mut self, costs: Vec<f64>) -> Result<(), JsError> {
        self.solver.set_objective(costs)?;
        Ok(())
    }

    /// Solves the current model and returns the result as a JSON object with
    /// `status`, `objective`, `dual_objective`, `iterations`, `restarts`,
    /// `solve_ms`, `tolerance`, `precision` and the residuals `primal`, `dual`
    /// and `gap`. Nonfinite numbers become `null`.
    #[wasm_bindgen(js_name = runJson)]
    pub async fn run_json(&mut self) -> String {
        let result = self.solver.solve_async().await;
        self.json(&result)
    }

    /// Calls callback(step, x[first], x[second]) synchronously on each CPU
    /// update or downloaded GPU batch. Return false to interrupt. Thrown
    /// exceptions reject the promise. Do not reenter this session.
    ///
    /// # Errors
    ///
    /// Rejects out-of-range columns or a callback exception.
    #[cfg(feature = "hooks")]
    #[wasm_bindgen(js_name = runWithHook)]
    pub async fn run_with_hook(
        &mut self,
        first: usize,
        second: usize,
        callback: js_sys::Function,
    ) -> Result<String, JsValue> {
        if first.max(second) >= self.objective.len() {
            return Err(JsError::new("hook column outside the model").into());
        }

        let mut failure = None;
        let result = self
            .solver
            .solve_with_hook_async(|step, x| {
                match observe(&callback, step as f64, x[first], x[second]) {
                    Ok(value) => value,
                    Err(error) => {
                        failure = Some(error);
                        false
                    }
                }
            })
            .await
            .map_err(JsError::from)?;

        if let Some(error) = failure {
            return Err(error);
        }
        Ok(self.json(&result))
    }

    /// Solves the current model and returns a one-line report.
    pub async fn run(&mut self) -> String {
        let result = self.solver.solve_async().await;
        let residuals = result.residuals;
        format!(
            "{} on {}: {:?}, objective {:.6e}, {} iterations, {:.6} s, worst residual {:.3e}",
            self.name,
            self.device,
            result.status,
            result.objective,
            result.iterations,
            result.solve_time.as_secs_f64(),
            residuals.primal.max(residuals.dual).max(residuals.gap)
        )
    }
}

/// Parses MPS or QPS once and allocates the device workspace.
///
/// # Errors
///
/// Fails on malformed models, integer columns, indicator rows, unknown
/// devices and unavailable backends. Only continuous models are supported.
#[wasm_bindgen]
pub async fn prepare(mps: String, device: String) -> Result<Session, JsError> {
    let model = jkopt::parse_qps(&mps)?;
    // MpsModel stores both restrictions outside the continuous problem.
    if !model.integer_columns.is_empty() || !model.indicators.is_empty() {
        return Err(JsError::new(
            "integer columns and indicator rows require the CLI with --method milp",
        ));
    }

    let device = match device.as_str() {
        "cpu" => Device::Cpu,
        "wgpu" => Device::Wgpu,
        other => return Err(JsError::new(&format!("unknown device {other:?}"))),
    };
    let settings = Settings {
        device,
        precision: Precision::F32,
        ..Settings::default()
    };
    let (precision, tolerance) = (settings.precision, settings.tolerance);
    let solver = Solver::new_async(&model.problem, settings).await?;
    Ok(Session {
        solver,
        device,
        precision,
        tolerance,
        objective: model.problem.objective().to_vec(),
        name: model.name,
    })
}

/// Solves the model in `mps` on `"wgpu"` or `"cpu"` without retaining a session.
///
/// # Errors
///
/// Returns any error from [`prepare`].
#[wasm_bindgen]
pub async fn solve(mps: String, device: String) -> Result<String, JsError> {
    Ok(prepare(mps, device).await?.run().await)
}

impl Session {
    fn json(&self, r: &jkopt::Solution) -> String {
        let (tolerance, precision) = (self.tolerance, self.precision);
        let number = |v: f64| {
            if v.is_finite() {
                format!("{v:e}")
            } else {
                "null".to_owned()
            }
        };

        format!(
            r#"{{"status":"{:?}","objective":{},"dual_objective":{},"iterations":{},"restarts":{},"solve_ms":{},"tolerance":{},"precision":"{precision}","primal":{},"dual":{},"gap":{}}}"#,
            r.status,
            number(r.objective),
            number(r.dual_objective),
            r.iterations,
            r.restarts,
            number(r.solve_time.as_secs_f64() * 1e3),
            number(tolerance),
            number(r.residuals.primal),
            number(r.residuals.dual),
            number(r.residuals.gap),
        )
    }
}
