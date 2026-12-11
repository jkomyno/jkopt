//! Solves an MPS model in a browser, on WebGPU or on the CPU.
//!
//! `scripts/build_web.sh` builds this for `wasm32` and puts it next to the page
//! in `examples/web/`. On other targets the example is empty.
#![cfg(target_family = "wasm")]

use jkopt::{Device, Precision, Settings, Solver};
use wasm_bindgen::prelude::*;

/// Solves the model in `mps` on `device`, which is `"wgpu"` or `"cpu"`, and
/// returns a one-line report.
///
/// # Errors
///
/// Fails when the text is not a valid MPS model, the device name is not
/// known, or the browser offers no such device.
#[wasm_bindgen]
pub async fn solve(mps: String, device: String) -> Result<String, JsError> {
    let model = jkopt::parse_mps(&mps).map_err(|error| JsError::new(&error.to_string()))?;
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
    let mut solver = Solver::new_async(&model.problem, settings)
        .await
        .map_err(|error| JsError::new(&error.to_string()))?;
    let solution = solver.solve_async().await;
    Ok(format!(
        "{} on {device}: {:?}, objective {:.6e}, {} iterations, {:.3} s",
        model.name,
        solution.status,
        solution.objective,
        solution.iterations,
        solution.solve_time.as_secs_f64(),
    ))
}
