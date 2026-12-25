//! Funnel globalization for line search and box trust regions.
//! See Kiessling, Leyffer and Vanaret, *A Unified Funnel Restoration SQP
//! Algorithm*, Algorithm 2. Both phases share the outer budget and KKT test.

use super::{
    Bounds, DENSE_LIMIT, Derivatives, Hessian, Model, Point, Progress, SqpError, SqpSolution,
    SqpStatus, Status, Subproblem, dot, lifting::Lifting, newton, norm, project, scp,
};
use crate::Device;

const BETA: f64 = 0.99;
const KAPPA: f64 = 0.5;
const DELTA: f64 = 0.999;
const SIGMA: f64 = 1e-4;

struct Funnel {
    tau: f64,
    restore_until: Option<f64>,
}

enum Direction {
    Ordinary(Vec<f64>, Vec<f64>),
    Restore(Vec<f64>),
    Stop(SqpStatus),
}

impl Funnel {
    fn new(h: f64) -> Result<Self, SqpError> {
        if !h.is_finite() {
            return Err(SqpError::NonFiniteEvaluation);
        }
        Ok(Self {
            tau: (1.25 * h).clamp(100., f64::MAX),
            restore_until: None,
        })
    }

    fn narrow(&mut self, h: f64) {
        self.tau = (1. - KAPPA) * h + KAPPA * self.tau;
    }

    fn restore(&mut self, h: f64) {
        // Even subnormal violations must decrease before a failed
        // linearization can be retried.
        self.restore_until
            .get_or_insert((BETA * h.min(self.tau)).min(h.next_down()));
    }

    // Reuse the first feasible ordinary QP as the next optimality step.
    fn direction(
        &mut self,
        model: &Model<'_>,
        p: &Point,
        d: &Derivatives,
        b: &mut Hessian,
        region: Option<&scp::TrustRegion<'_>>,
        h: f64,
    ) -> Result<Direction, SqpError> {
        if self.restore_until.is_none_or(|target| h <= target) {
            if region.is_none_or(|r| r.device == Device::Cpu)
                && let Some((step, prices)) = model.primary_step(p, d, b)
            {
                return Ok(Direction::Ordinary(step, prices));
            }
            if let Some(stop) = model.stopped() {
                return Ok(Direction::Stop(stop));
            }
            let qp = model.qp(p, d, Subproblem::Hard(b), region)?;

            if let Some(stop) = model.stopped() {
                return Ok(Direction::Stop(stop));
            }

            match qp.status {
                Status::Optimal => return Ok(Direction::Ordinary(qp.x, qp.y)),
                Status::Infeasible => self.restore(h),
                status => return Ok(Direction::Stop(failed(status))),
            }
        }

        let mut qp = model.qp(p, d, Subproblem::Restoration, region)?;

        if let Some(stop) = model.stopped() {
            return Ok(Direction::Stop(stop));
        }

        if qp.status != Status::Optimal {
            return Ok(Direction::Stop(failed(qp.status)));
        }

        qp.x.truncate(p.x.len());
        Ok(Direction::Restore(qp.x))
    }

    // Fix the type and full-step prediction while backtracking. The
    // sufficient decrease scales with alpha even after a correction.
    fn classify(&self, h: f64, predicted: f64) -> Rule {
        if predicted >= DELTA * h * h {
            Rule::Objective {
                limit: self.tau,
                predicted,
            }
        } else {
            Rule::Feasibility {
                limit: BETA * self.tau,
            }
        }
    }
}

#[derive(Clone, Copy)]
enum Rule {
    Objective { limit: f64, predicted: f64 },
    Feasibility { limit: f64 },
    Restoration { initial: f64, predicted: f64 },
}

impl Rule {
    fn accepts(self, h: f64, decrease: f64, alpha: f64) -> bool {
        match self {
            Self::Objective { limit, predicted } => {
                h <= limit && decrease >= SIGMA * alpha * predicted
            }
            Self::Feasibility { limit } => h <= limit,
            Self::Restoration { initial, predicted } => {
                h < initial && initial - h >= SIGMA * alpha * predicted
            }
        }
    }
}

fn total(rows: &Bounds, values: impl Iterator<Item = f64>) -> f64 {
    values
        .enumerate()
        .map(|(i, g)| (g - project(rows, i, g)).abs())
        .sum()
}

fn violation(rows: &Bounds, p: &Point) -> f64 {
    total(rows, p.g.iter().copied())
}

struct Search<'a> {
    point: &'a Point,
    derivatives: &'a Derivatives,
    step: Vec<f64>,
    rule: Rule,
}

impl Search<'_> {
    fn accepts(&self, rows: &Bounds, q: &Point, alpha: f64) -> bool {
        self.rule.accepts(
            violation(rows, q),
            self.point.objective - q.objective,
            alpha,
        )
    }

    fn trial(
        &self,
        model: &Model<'_>,
        alpha: f64,
        scenarios: usize,
    ) -> Result<Option<Point>, SqpStatus> {
        let p = self.point;
        let x =
            p.x.iter()
                .zip(&self.step)
                .enumerate()
                .map(|(i, (v, s))| project(model.vars, i, v + alpha * s))
                .collect();
        let trial = model.evaluate(x);

        if let Some(stop) = model.stopped() {
            return Err(stop);
        }

        let Some(q) = trial else { return Ok(None) };
        let h = violation(model.rows, &q);
        let mut accepted = self.rule.accepts(h, p.objective - q.objective, alpha);

        if !accepted
            && matches!(self.rule, Rule::Objective { .. })
            && let Some(delta) = model.rounded_change(p, self.derivatives, &q)?
        {
            accepted = self.rule.accepts(h, -delta, alpha);
        }

        // Reuse the same model reduction, width and step type for corrections.
        // Tightening an epigraph can remove a curved loss error in one call.
        if !matches!(self.rule, Rule::Restoration { .. })
            && q.violation > 0.
            && alpha >= 0.25
            && (!accepted || q.violation > p.violation.max(model.settings.tolerance))
        {
            let improves = |trial: &Point| {
                (!accepted || trial.violation < q.violation)
                    && self.accepts(model.rows, trial, alpha)
            };

            if scenarios > 1 {
                let miss = q.g[q.g.len() - scenarios..]
                    .iter()
                    .copied()
                    .fold(0., f64::max);

                let last = q.x.len() - 1;

                if miss > 0. && q.x[last] < model.vars.upper()[last] {
                    let mut fixed = q.x.clone();
                    fixed[last] = (fixed[last] + miss).min(model.vars.upper()[last]);
                    let trial = model.evaluate(fixed);

                    if let Some(stop) = model.stopped() {
                        return Err(stop);
                    }

                    if let Some(z) = trial
                        && improves(&z)
                    {
                        return Ok(Some(z));
                    }
                }
            }

            if let Some(z) = model.correct(
                &q,
                self.derivatives,
                0.5 * alpha * norm(&self.step),
                improves,
            )? {
                return Ok(Some(z));
            }
        }

        Ok(accepted.then_some(q))
    }

    fn run(
        &self,
        model: &Model<'_>,
        trust: bool,
        scenarios: usize,
    ) -> Result<Option<(Point, f64)>, SqpStatus> {
        let mut alpha = 1.;

        for _ in 0..if trust { 1 } else { 40 } {
            if let Some(stop) = model.stopped() {
                return Err(stop);
            }
            if let Some(q) = self.trial(model, alpha, scenarios)? {
                return Ok(Some((q, alpha)));
            }
            alpha *= 0.5;
        }
        Ok(None)
    }
}

fn failed(status: Status) -> SqpStatus {
    match status {
        Status::TimeLimit => SqpStatus::TimeLimit,
        Status::Interrupted => SqpStatus::Interrupted,
        other => SqpStatus::SubproblemFailed(other),
    }
}

pub(super) fn solve<'a>(
    model: &mut Model<'a>,
    mut p: Point,
    mut d: Derivatives,
    trust: Option<Device>,
    scenarios: usize,
    mut lifting: Option<&mut Lifting<'a>>,
) -> Result<SqpSolution, SqpError> {
    let mut y = vec![0.; p.g.len()];
    let mut iterations = 0;
    let mut small = false;
    let mut radius = 1.;
    let scale = scp::epigraph_scale(&p, scenarios > 1);
    let mut b = Hessian::new(p.x.len(), scale);
    let mut funnel = Funnel::new(violation(model.rows, &p))?;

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

        if small {
            break SqpStatus::StepTooSmall;
        }

        if iterations >= settings.iteration_limit {
            break SqpStatus::IterationLimit;
        }

        let h = violation(model.rows, &p);

        if trust.is_some() && radius < settings.step_tolerance {
            if p.violation <= settings.tolerance || funnel.restore_until.is_some() {
                break SqpStatus::StepTooSmall;
            }
            funnel.restore(h);
            radius = 1.;
        }

        let bounds = trust
            .map(|_| scp::restrict(model, &p, radius, scale))
            .transpose()?;

        let restricted = Model {
            vars: bounds.as_ref().unwrap_or(model.vars),
            settings: settings.clone(),
            ..*model
        };

        let previous_price = lifting.as_ref().map_or(0., |_| norm(&y));
        let delay = if newton::local_rows(&d.jacobian) {
            16
        } else {
            5
        };

        let mut newton = trust.is_none()
            && funnel.restore_until.is_none()
            && p.x.len() > DENSE_LIMIT
            && iterations >= delay;

        let region = trust.map(|device| scp::TrustRegion {
            radius,
            device,
            prices: &y,
        });

        let (mut q, alpha, search, prices) = loop {
            if let Some(stop) = model.stopped() {
                break 'solve stop;
            }

            let probe = std::mem::take(&mut newton);
            let direction = if probe {
                let Some((step, prices)) = model.newton_step(&p, &d) else {
                    continue;
                };
                Direction::Ordinary(step, prices)
            } else {
                funnel.direction(&restricted, &p, &d, &mut b, region.as_ref(), h)?
            };

            if let Some(stop) = model.stopped() {
                break 'solve stop;
            }

            let (step, rule, prices) = match direction {
                Direction::Stop(status) => break 'solve status,
                Direction::Ordinary(step, prices) => {
                    if funnel.restore_until.take().is_some() {
                        funnel.narrow(h);
                    }

                    if model.kkt(&p, &d.lagrangian_gradient(&prices), &prices) <= settings.tolerance
                    {
                        y = prices;
                        break 'solve SqpStatus::Converged;
                    }
                    let predicted = -dot(&d.gradient, &step) - 0.5 * b.quadratic(&step);

                    if !predicted.is_finite() {
                        if probe {
                            continue;
                        }
                        break 'solve SqpStatus::LineSearchFailed;
                    }

                    (step, funnel.classify(h, predicted), prices)
                }
                Direction::Restore(step) => {
                    let affine =
                        p.g.iter()
                            .enumerate()
                            .map(|(i, g)| g + d.jacobian.row_dot(i, &step));

                    let predicted = h - total(model.rows, affine);

                    if predicted <= 0. || !predicted.is_finite() {
                        break 'solve SqpStatus::LineSearchFailed;
                    }

                    (
                        step,
                        Rule::Restoration {
                            initial: h,
                            predicted,
                        },
                        vec![0.; p.g.len()],
                    )
                }
            };

            let search = Search {
                point: &p,
                derivatives: &d,
                step,
                rule,
            };

            match search.run(&restricted, trust.is_some(), scenarios) {
                Ok(Some((q, alpha))) => break (q, alpha, search, prices),
                Err(stop) => break 'solve stop,
                Ok(None) if probe => continue,
                Ok(None) if trust.is_some() => {
                    radius = 0.5 * radius.min(scp::length(&search.step, scale));
                    continue 'solve;
                }
                Ok(None) if funnel.restore_until.is_none() && p.violation > settings.tolerance => {
                    funnel.restore(h);
                }
                Ok(None) => break 'solve SqpStatus::LineSearchFailed,
            }
        };

        if let Some(stop) = model.stopped() {
            break stop;
        }
        let next = model.derivatives(&q.x);

        if let Some(stop) = model.stopped() {
            break stop;
        }

        let mut next = next?;
        let rule = search.rule;
        let restoring = matches!(rule, Rule::Restoration { .. });

        if !restoring && let Some(lift) = lifting.as_deref_mut() {
            let reset = lift.reset(
                model,
                (previous, previous_price),
                &prices,
                &q,
                &next,
                |trial| {
                    search.accepts(model.rows, trial, alpha)
                        && trial
                            .x
                            .iter()
                            .enumerate()
                            .all(|(i, &x)| project(restricted.vars, i, x) == x)
                },
            );

            if let Some(stop) = model.stopped() {
                break stop;
            }

            if let Some(rolled) = reset {
                (q, next) = rolled;
                lift.changes.resets += 1;
            }
        }

        y = prices;
        small =
            p.x.iter()
                .zip(&q.x)
                .all(|(a, b)| (a - b).abs() <= settings.step_tolerance * (1. + a.abs()));

        if restoring {
            #[cfg(feature = "trajectory-check")]
            crate::trajectory::profile::restored();
        } else {
            let mut displacement: Vec<_> = q.x.iter().zip(&p.x).map(|(a, b)| a - b).collect();
            let change = next
                .lagrangian_gradient(&y)
                .iter()
                .zip(d.lagrangian_gradient(&y).iter())
                .map(|(a, b)| a - b)
                .collect();

            if scenarios > 1 {
                displacement[p.x.len() - 1] = 0.;
            }
            b.update(&displacement, change, lifting.as_deref());

            if scenarios > 1
                && let Hessian::Scaled(metric) = &mut b
            {
                metric.set_epigraph(p.x.len(), scale.recip());
            }
        }

        if trust.is_some() && scp::length(&search.step, scale) >= 0.8 * radius {
            radius = (2. * radius).min(1e8);
        }

        let objective = p.objective;
        p = q;
        d = next;
        iterations += 1;

        if !restoring
            && let Some(lift) = lifting.as_deref_mut()
            && lift.condense(
                model,
                (&mut p, &mut d, &mut y),
                &mut b,
                previous,
                iterations,
                |rows, trial| {
                    rule.accepts(violation(rows, trial), objective - trial.objective, alpha)
                },
            )
        {
            lifting = None;
            small = false;
        }

        if matches!(rule, Rule::Feasibility { .. }) {
            funnel.narrow(violation(model.rows, &p));
        }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn switch_is_inclusive_and_armijo_failure_cannot_change_the_step_type() {
        let mut funnel = Funnel::new(2.).unwrap();
        assert_eq!(funnel.tau, 100.);
        let prediction = DELTA * 4.;
        let f = funnel.classify(2., prediction);
        assert!(f.accepts(100., SIGMA * prediction, 1.));
        assert!(!f.accepts(0., 0., 1.));
        assert!(!f.accepts(100.01, 2., 1.));
        assert!(f.accepts(30., 0.5 * SIGMA * prediction, 0.5));
        let h = funnel.classify(2., prediction.next_down());
        assert!(!h.accepts(99.1, 100., 1.));
        assert!(h.accepts(99., -1., 1.));
        funnel.narrow(99.);
        assert_eq!(funnel.tau, 99.5);
    }

    #[test]
    fn restoration_keeps_the_entry_target_across_infeasible_retries() {
        let mut funnel = Funnel::new(200.).unwrap();
        assert_eq!(funnel.tau, 250.);
        funnel.restore(150.);
        funnel.restore(80.);
        assert_eq!(funnel.restore_until, Some(148.5));
        let rule = Rule::Restoration {
            initial: 100.,
            predicted: 50.,
        };
        assert!(rule.accepts(99., -1., 1.));
        assert!(!rule.accepts(99.999, 20., 1.));
        assert!(!rule.accepts(100., 100., 1.));
        assert!(Funnel::new(f64::INFINITY).is_err());
    }
}
