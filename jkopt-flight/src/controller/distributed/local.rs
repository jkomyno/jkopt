use jkopt::{Bounds, Csr, Precision, Problem, Settings, Solver, SqpStatus, Status};

use super::linear::Sample;
use super::{Budget, Error, Model, Report, difference};

fn product(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn shifted(base: &Bounds, values: &[f64]) -> Result<Bounds, Error> {
    let shift = |side: &[f64]| side.iter().zip(values).map(|(v, s)| v - s).collect();
    Bounds::new(shift(base.lower()), shift(base.upper())).map_err(|_| Error::Unsafe)
}

pub(super) struct Agent {
    session: Solver,
    rows: Bounds,
    vars: Bounds,
    pub(super) gradient: Vec<f64>,
    hessian: Vec<f64>,
    diagonal: Vec<f64>,
    rho: f64,
}

impl Agent {
    pub(super) fn new(
        model: Model,
        nominal: &[f64],
        samples: &[Sample],
        target: impl Iterator<Item = [f64; 3]>,
        rho: f64,
        budget: &Budget<'_>,
    ) -> Result<Self, Error> {
        let width = nominal.len();
        let radius = super::TRUST_RADIUS;
        let lower = [0., -model.max_turn, -model.max_pitch_rate];
        let upper = [model.max_thrust, model.max_turn, model.max_pitch_rate];
        let (lo, hi) = nominal
            .iter()
            .enumerate()
            .map(|(j, &u)| {
                (
                    (lower[j % 3] - u).max(-radius),
                    (upper[j % 3] - u).min(radius),
                )
            })
            .unzip();
        let vars = Bounds::new(lo, hi).map_err(|_| Error::Unsafe)?;
        let mut gradient: Vec<_> = nominal.iter().map(|u| 2. * model.effort * u).collect();

        let mut hessian = vec![0.; width * width];
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();

        for (sample, goal) in samples.iter().skip(1).zip(target) {
            budget.remaining()?;

            let [dx, dy, dz, speed, pitch] = &sample.jac;
            let errors = difference(sample.state.position, goal);

            for (row, error) in [dx, dy, dz].into_iter().zip(errors) {
                for (j, &a) in row.iter().enumerate() {
                    gradient[j] += 2. * a * error;

                    if a != 0. {
                        for (k, &b) in row.iter().enumerate() {
                            hessian[j * width + k] += 2. * a * b;
                        }
                    }
                }
            }

            for (a, value, lower, upper) in [
                (speed, sample.state.speed, 0., model.max_speed),
                (pitch, sample.state.pitch, -model.max_pitch, model.max_pitch),
            ] {
                let l = lower - value;
                let h = upper - value;
                let mut min = 0.;
                let mut max = 0.;

                for (j, &v) in a.iter().enumerate() {
                    let left = v * vars.lower()[j];
                    let right = v * vars.upper()[j];
                    min += left.min(right);
                    max += left.max(right);
                }
                if min >= l && max <= h {
                    continue;
                }

                let row = lo.len();
                entries.extend(
                    a.iter()
                        .enumerate()
                        .filter(|(_, v)| **v != 0.)
                        .map(|(j, &v)| (row, j, v)),
                );
                lo.push(l);
                hi.push(h);
            }
        }

        for j in 0..width {
            hessian[j * width + j] += 2. * model.effort;
        }

        let diagonal: Vec<f64> = hessian
            .chunks_exact(width)
            .map(|row| row.iter().map(|x| x.abs()).sum())
            .collect();

        let q = Csr::from_triplets(
            width,
            width,
            diagonal.iter().enumerate().map(|(i, d)| (i, i, d + rho)),
        )
        .map_err(|_| Error::Unsafe)?;
        let a = Csr::from_triplets(lo.len(), width, entries).map_err(|_| Error::Unsafe)?;
        let rows = Bounds::new(lo, hi).map_err(|_| Error::Unsafe)?;
        let problem = Problem::minimize(gradient.clone(), a, rows.clone(), vars.clone())
            .and_then(|p| p.with_quadratic(q))
            .map_err(|_| Error::Unsafe)?;

        let session = Solver::new_qp(
            &problem,
            Settings {
                precision: Precision::F64,
                tolerance: (budget.settings.tolerance * 0.001).clamp(1e-12, 1e-8),
                iteration_limit: 10_000,
                check_every: 8,
                control: budget.settings.control.clone(),
                time_limit: budget.remaining()?,
                ..Default::default()
            },
        )
        .map_err(|_| Error::Invalid("agent QP"))?;

        Ok(Self {
            session,
            rows,
            vars,
            gradient,
            hessian,
            diagonal,
            rho,
        })
    }

    pub(super) fn update(
        &mut self,
        x: &mut [f64],
        z: &[f64],
        y: &[f64],
        budget: &Budget<'_>,
        report: &mut Report,
    ) -> Result<f64, Error> {
        let width = x.len();
        // D minus the Gauss-Newton Hessian B is positive semidefinite by
        // diagonal dominance. The extra proximal gradient vanishes at consensus.
        let linear = self
            .hessian
            .chunks_exact(width)
            .enumerate()
            .map(|(j, row)| self.gradient[j] + product(row, x) + self.rho * (x[j] - z[j] + y[j]))
            .collect();

        self.session
            .set_objective(linear)
            .map_err(|_| Error::Unsafe)?;

        if !self.rows.is_empty() {
            let a = self.session.problem().constraints();
            let at: Vec<_> = (0..self.rows.len()).map(|i| a.row_dot(i, x)).collect();
            let rows = shifted(&self.rows, &at)?;
            self.session
                .set_row_bounds(rows)
                .map_err(|_| Error::Unsafe)?;
        }
        let vars = shifted(&self.vars, x)?;
        self.session
            .set_var_bounds(vars)
            .map_err(|_| Error::Unsafe)?;

        report.solves += 1;
        let solution = self.session.solve();
        report.local_iterations += solution.iterations;

        budget.remaining()?;

        match solution.status {
            Status::Optimal => {}
            Status::TimeLimit => return Err(Error::Stopped(SqpStatus::TimeLimit)),
            Status::Interrupted => return Err(Error::Stopped(SqpStatus::Interrupted)),
            status => return Err(Error::Stopped(SqpStatus::SubproblemFailed(status))),
        }

        let res = solution.residuals;

        if ![res.primal, res.dual, res.gap]
            .iter()
            .chain(&solution.x)
            .all(|v| v.is_finite())
        {
            return Err(Error::Unsafe);
        }

        let mut error = 0_f64;

        for (j, row) in self.hessian.chunks_exact(width).enumerate() {
            let v = self.diagonal[j] * solution.x[j] - product(row, &solution.x);

            if !v.is_finite() {
                return Err(Error::Unsafe);
            }
            error = error.max(v.abs());
            x[j] = (x[j] + solution.x[j]).clamp(self.vars.lower()[j], self.vars.upper()[j]);
        }
        Ok(error)
    }
}
