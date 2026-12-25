//! Sequential convex programming with a box trust region.

use std::time::Duration;

use super::{
    Bounds, Derivatives, Hessian, Model, Point, Progress, SqpError, SqpSolution, SqpStatus, Status,
    cholesky, dot, norm, project,
};
use crate::Device;

pub(super) struct TrustRegion<'a> {
    pub radius: f64,
    pub device: Device,
    pub prices: &'a [f64],
}

pub(super) fn solve(
    model: &mut Model<'_>,
    mut p: Point,
    mut d: Derivatives,
    device: Device,
    mut trial_budget: Option<&mut dyn FnMut(u64) -> Duration>,
) -> Result<SqpSolution, SqpError> {
    let mut y = vec![0.; p.g.len()];
    let mut iterations = 0;
    let mut attempts = 0;
    let mut radius = 1.;
    let mut b = Hessian::new(p.x.len());
    let mut penalty = 2_f64;
    let mut small = false;
    let status = loop {
        let settings = &model.settings;

        if let Some(control) = &settings.control {
            control.report(Progress {
                iterations,
                ..Progress::default()
            });
        }

        if let Some(stop) = model.stopped() {
            break stop;
        }
        if model.kkt(&p, &d.lagrangian_gradient(&y), &y) <= settings.tolerance {
            break SqpStatus::Converged;
        }

        if small || radius < settings.step_tolerance {
            break SqpStatus::StepTooSmall;
        }

        if iterations >= settings.iteration_limit || attempts >= settings.iteration_limit {
            break SqpStatus::IterationLimit;
        }

        if let Some(trial_budget) = &mut trial_budget {
            let elapsed = model.start.elapsed();
            let cutoff = elapsed.saturating_add(trial_budget(attempts + 1));
            model.settings.time_limit = Some(
                settings
                    .time_limit
                    .map_or(cutoff, |limit| limit.min(cutoff)),
            );

            if let Some(stop) = model.stopped() {
                break stop;
            }

            attempts += 1;
        }

        let settings = &model.settings;
        let region = TrustRegion {
            radius,
            device,
            prices: &y,
        };

        let bounds = Bounds::new(
            p.x.iter()
                .enumerate()
                .map(|(i, x)| model.vars.lower()[i].max(x - radius))
                .collect(),
            p.x.iter()
                .enumerate()
                .map(|(i, x)| model.vars.upper()[i].min(x + radius))
                .collect(),
        )
        .map_err(|_| SqpError::InvalidSubproblem)?;

        let restricted = Model {
            vars: &bounds,
            settings: settings.clone(),
            ..*model
        };

        let factor = if let Hessian::Dense(matrix) = &b {
            let n = p.x.len();
            Some(cholesky(matrix, n).unwrap_or_else(|| {
                b = Hessian::new(n);
                super::identity(n)
            }))
        } else {
            None
        };

        let mut qp = restricted.qp(&p, &d, &b, None, Some(&region))?;

        if let Some(stop) = model.stopped() {
            break stop;
        }

        // At tiny step lengths the predicted decrease can be smaller
        // than the QP residual. Resolve the same restricted model on
        // its active faces for a more accurate step and multiplier estimate.
        let polish = qp.status != Status::Optimal || norm(&qp.x) < settings.tolerance.sqrt();
        let refined = if let Some(l) = factor.filter(|_| polish) {
            restricted
                .active_step(&p, &d.gradient, &d.jacobian, &l)
                .or_else(|| {
                    // A tiny box can make the active faces dependent. Shorten
                    // the unrestricted model step along its ray. Charge any
                    // remaining affine infeasibility in the predicted merit.
                    let (mut step, prices) = model.active_step(&p, &d.gradient, &d.jacobian, &l)?;
                    let length = norm(&step);

                    if length > radius {
                        for s in &mut step {
                            *s *= radius / length;
                        }
                    }

                    Some((step, prices))
                })
        } else {
            None
        };

        let direction = if let Some((step, prices)) = refined {
            y = prices;
            step
        } else {
            if qp.status != Status::Optimal && !p.g.is_empty() && model.stopped().is_none() {
                qp = restricted.qp(&p, &d, &b, Some(penalty.max(10.)), Some(&region))?;
            }
            if let Some(stop) = model.stopped() {
                break stop;
            }

            if qp.status != Status::Optimal {
                break SqpStatus::SubproblemFailed(qp.status);
            }

            y = qp.y;
            qp.x.truncate(p.x.len());
            qp.x
        };

        if model.kkt(&p, &d.lagrangian_gradient(&y), &y) <= settings.tolerance {
            break SqpStatus::Converged;
        }

        let step = &direction[..];
        penalty = penalty.max(1.5 * norm(&y));

        // Compare the actual L1 merit decrease to the prediction of the
        // regularized affine model, including any elastic row violations.
        let reduction = |i: usize, v: f64| {
            let distance = |v: f64| (v - project(model.rows, i, v)).abs();
            distance(p.g[i]) - distance(v)
        };

        let quadratic = match &b {
            Hessian::Dense(matrix) => matrix
                .chunks_exact(step.len())
                .zip(step)
                .map(|(row, s)| s * dot(row, step))
                .sum::<f64>(),
            Hessian::Scaled(metric) => step
                .iter()
                .enumerate()
                .map(|(i, s)| s * s * metric.at(i))
                .sum(),
        };

        let predicted = -dot(&d.gradient, step) - 0.5 * quadratic
            + penalty
                * p.g
                    .iter()
                    .enumerate()
                    .map(|(i, g)| reduction(i, g + d.jacobian.row_dot(i, step)))
                    .sum::<f64>();

        let ratio = |q: &Point| {
            let actual = p.objective - q.objective
                + penalty
                    * q.g
                        .iter()
                        .enumerate()
                        .map(|(i, &g)| reduction(i, g))
                        .sum::<f64>();

            if predicted > 0. && predicted.is_finite() {
                actual / predicted
            } else {
                0.
            }
        };

        let x =
            p.x.iter()
                .zip(step)
                .enumerate()
                .map(|(i, (v, s))| project(model.vars, i, v + s))
                .collect();

        if let Some(mut q) = model.evaluate(x) {
            if q.violation > 0. && ratio(&q) < 0.1 {
                match model.correct(&q, &d, 0.5 * norm(step), |trial| ratio(trial) >= 0.1) {
                    Ok(Some(corrected)) => q = corrected,
                    Ok(None) => {}
                    Err(stop) => break stop,
                }
            }
            let agreement = ratio(&q);

            if agreement >= 0.1 && agreement.is_finite() {
                if agreement > 0.75 {
                    radius = (radius * 2.).min(1e8);
                }

                small =
                    p.x.iter()
                        .zip(&q.x)
                        .all(|(a, b)| (a - b).abs() <= settings.step_tolerance * (1. + a.abs()));

                let next = model.derivatives(&q.x)?;
                let displacement: Vec<_> = q.x.iter().zip(&p.x).map(|(a, b)| a - b).collect();
                let change = next
                    .lagrangian_gradient(&y)
                    .iter()
                    .zip(d.lagrangian_gradient(&y).iter())
                    .map(|(a, b)| a - b)
                    .collect();
                b.update(&displacement, change);
                d = next;
                p = q;
                iterations += 1;
                continue;
            }
        }

        radius = 0.5 * radius.min(norm(step));
    };

    Ok(SqpSolution {
        status,
        kkt_residual: model.kkt(&p, &d.lagrangian_gradient(&y), &y),
        x: p.x,
        y,
        objective: p.objective,
        violation: p.violation,
        iterations,
    })
}
