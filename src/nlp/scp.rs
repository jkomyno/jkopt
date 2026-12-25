//! Sequential convex programming with a box trust region.

use std::time::Duration;

use super::{
    Bounds, Derivatives, Hessian, Model, Point, Progress, SqpError, SqpSolution, SqpStatus, Status,
    Subproblem, cholesky, dot, lifting::Lifting, norm, project,
};
use crate::Device;

pub(super) struct TrustRegion<'a> {
    pub radius: f64,
    pub device: Device,
    pub prices: &'a [f64],
}

pub(super) fn epigraph_scale(p: &Point, epigraph: bool) -> f64 {
    // A unit box can spend many steps just lowering a large loss.
    // Scale the epigraph radius and initial inverse curvature together.
    if epigraph {
        p.x[p.x.len() - 1]
            .abs()
            .clamp(1., f64::EPSILON.sqrt().recip())
    } else {
        1.
    }
}

pub(super) fn length(step: &[f64], scale: f64) -> f64 {
    let last = step.len() - 1;
    norm(&step[..last]).max(step[last].abs() / scale)
}

pub(super) fn restrict(
    model: &Model<'_>,
    p: &Point,
    radius: f64,
    scale: f64,
) -> Result<Bounds, SqpError> {
    let half_width = |i| {
        if i + 1 == p.x.len() {
            radius * scale
        } else {
            radius
        }
    };

    Bounds::new(
        p.x.iter()
            .enumerate()
            .map(|(i, x)| model.vars.lower()[i].max(x - half_width(i)))
            .collect(),
        p.x.iter()
            .enumerate()
            .map(|(i, x)| model.vars.upper()[i].min(x + half_width(i)))
            .collect(),
    )
    .map_err(|_| SqpError::InvalidSubproblem)
}

pub(super) fn solve<'a>(
    model: &mut Model<'a>,
    mut p: Point,
    mut d: Derivatives,
    device: Device,
    scenarios: usize,
    mut trial_budget: Option<&mut dyn FnMut(u64) -> Duration>,
    mut lifting: Option<&mut Lifting<'a>>,
) -> Result<SqpSolution, SqpError> {
    let mut y = vec![0.; p.g.len()];
    let mut iterations = 0;
    let mut attempts = 0;
    let mut radius = 1.;
    let epigraph = scenarios > 1;
    let scale = epigraph_scale(&p, epigraph);
    let mut b = Hessian::new(p.x.len(), scale);

    let mut penalty = 2_f64;
    let mut small = false;
    let status = 'solve: loop {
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
        let previous = model.kkt(&p, &d.lagrangian_gradient(&y), &y);

        if previous <= settings.tolerance {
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

        let half_width = |i| {
            if i + 1 == p.x.len() {
                radius * scale
            } else {
                radius
            }
        };

        let bounds = restrict(model, &p, radius, scale)?;

        let restricted = Model {
            vars: &bounds,
            settings: settings.clone(),
            ..*model
        };

        let factor = if let Hessian::Dense(matrix) = &mut b {
            Some(cholesky(matrix, p.x.len()))
        } else {
            None
        };

        let previous_price = lifting.as_ref().map_or(0., |_| norm(&y));
        let (direction, prices) = 'subproblem: {
            let direct = |l: &[f64]| restricted.active_step(&p, &d.gradient, &d.jacobian, l);
            let first = device == Device::Cpu;

            if first && let Some(step) = factor.as_deref().and_then(direct) {
                break 'subproblem step;
            }

            let mut qp = restricted.qp(&p, &d, Subproblem::Hard(&b), Some(&region))?;

            if let Some(stop) = model.stopped() {
                break 'solve stop;
            }

            // At tiny step lengths the predicted decrease can be smaller
            // than the QP residual. Refine the direction and row prices.
            let polish = qp.status != Status::Optimal || norm(&qp.x) < settings.tolerance.sqrt();

            if let Some(l) = factor.filter(|_| polish) {
                if !first && let Some(step) = direct(&l) {
                    break 'subproblem step;
                }

                // A tiny box can make the active faces dependent. Shorten
                // the unrestricted model step along its ray. Charge any
                // remaining affine infeasibility in the predicted merit.
                if let Some((mut step, prices)) =
                    model.active_step(&p, &d.gradient, &d.jacobian, &l)
                {
                    let magnitude = length(&step, scale);

                    if magnitude > radius {
                        for s in &mut step {
                            *s *= radius / magnitude;
                        }
                    }

                    break 'subproblem (step, prices);
                }
            }

            if qp.status != Status::Optimal && !p.g.is_empty() && model.stopped().is_none() {
                qp = restricted.qp(
                    &p,
                    &d,
                    Subproblem::Penalized(&b, penalty.max(10.)),
                    Some(&region),
                )?;
            }
            if let Some(stop) = model.stopped() {
                break 'solve stop;
            }

            if qp.status != Status::Optimal {
                break 'solve SqpStatus::SubproblemFailed(qp.status);
            }

            qp.x.truncate(p.x.len());
            (qp.x, qp.y)
        };
        y = prices;

        if let Some(stop) = model.stopped() {
            break stop;
        }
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

        let predicted = -dot(&d.gradient, step) - 0.5 * b.quadratic(step)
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
                .map(|(i, (v, s))| project(&bounds, i, v + s))
                .collect();

        if let Some(mut q) = model.evaluate(x) {
            // The epigraph is affine with derivative -1 on every loss row.
            // Repair it within the current box before projecting all rows.
            if epigraph && q.violation > 0. && ratio(&q) < 0.1 {
                let miss = q.g[q.g.len() - scenarios..]
                    .iter()
                    .copied()
                    .fold(0., f64::max);

                let last = q.x.len() - 1;

                if miss > 0. && q.x[last] < bounds.upper()[last] {
                    let mut fixed = q.x.clone();
                    fixed[last] = (fixed[last] + miss).min(bounds.upper()[last]);

                    if let Some(trial) = model.evaluate(fixed)
                        && ratio(&trial) > ratio(&q)
                    {
                        q = trial;
                    }
                }
            }

            if q.violation > 0. && ratio(&q) < 0.1 {
                match restricted.correct(&q, &d, 0.5 * norm(step), |trial| ratio(trial) >= 0.1) {
                    Ok(Some(corrected)) => q = corrected,
                    Ok(None) => {}
                    Err(stop) => break stop,
                }
            }
            let agreement = ratio(&q);

            if agreement >= 0.1 && agreement.is_finite() {
                let mut next = model.derivatives(&q.x)?;
                let mut agreement = agreement;
                let reset = lifting.as_deref().and_then(|lift| {
                    lift.reset(model, (previous, previous_price), &y, &q, &next, |trial| {
                        let score = ratio(trial);
                        score.is_finite()
                            && score >= 0.1
                            && trial
                                .x
                                .iter()
                                .zip(&p.x)
                                .enumerate()
                                .all(|(i, (a, b))| (a - b).abs() <= half_width(i))
                    })
                });

                if let Some(stop) = model.stopped() {
                    break stop;
                }

                if let (Some(rolled), Some(lift)) = (reset, lifting.as_deref_mut()) {
                    lift.changes.resets += 1;
                    (q, next) = rolled;
                    agreement = ratio(&q);
                }

                if agreement > 0.75 {
                    radius = (radius * 2.).min(1e8);
                }

                small =
                    p.x.iter()
                        .zip(&q.x)
                        .all(|(a, b)| (a - b).abs() <= settings.step_tolerance * (1. + a.abs()));

                let mut displacement: Vec<_> = q.x.iter().zip(&p.x).map(|(a, b)| a - b).collect();
                let change = next
                    .lagrangian_gradient(&y)
                    .iter()
                    .zip(d.lagrangian_gradient(&y).iter())
                    .map(|(a, b)| a - b)
                    .collect();

                // The Lagrangian is affine in the epigraph. Its change
                // carries no information about curvature in the controls.
                if epigraph {
                    displacement[p.x.len() - 1] = 0.;
                }
                b.update(&displacement, change, lifting.as_deref());

                if epigraph && let Hessian::Scaled(metric) = &mut b {
                    metric.set_epigraph(p.x.len(), scale.recip());
                }

                d = next;
                p = q;
                iterations += 1;

                if let Some(lift) = lifting.as_deref_mut()
                    && lift.condense(
                        model,
                        (&mut p, &mut d, &mut y),
                        &mut b,
                        previous,
                        iterations,
                        |_, _| true,
                    )
                {
                    small = false;
                    lifting = None;
                }

                continue;
            }
        }

        radius = 0.5 * radius.min(length(step, scale));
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
