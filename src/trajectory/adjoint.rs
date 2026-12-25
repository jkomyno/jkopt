//! Differentiate each local callback, then chain its sparse partials across shooting segments.

use super::{Dual, Row, Terms, Trajectory, Transcription};

type Partial = Vec<(usize, f64)>;

#[derive(Debug)]
pub(super) enum Failure {
    InvalidModel,
    Arithmetic,
}

struct Stage {
    control: usize,
    node: Option<usize>,
    transition: Vec<Partial>,
    costs: Vec<Partial>,
}

fn record(partial: &mut Partial, j: usize, d: Dual) -> Result<(), Failure> {
    if !d.value.is_finite() || !d.tangent.is_finite() {
        return Err(Failure::Arithmetic);
    }
    if d.tangent != 0. {
        partial.push((j, d.tangent));
    }
    Ok(())
}

impl Stage {
    fn differentiate(
        &mut self,
        problem: &Trajectory<'_>,
        k: usize,
        inputs: &mut [Dual],
        next: &mut [Dual],
        expected: &[Row],
    ) -> Result<Vec<Partial>, Failure> {
        let nx = problem.initial.len();

        let mut rows = vec![Partial::new(); expected.len()];
        let mut terms = Terms {
            stage: k,
            losses: vec![Dual::default(); problem.scenarios],
            rows: Vec::with_capacity(rows.len()),
            ..Terms::default()
        };

        let first = if k == 0 { nx } else { 0 };

        for j in first..inputs.len() {
            terms.rows.clear();
            terms.losses.fill(Dual::default());
            terms.objective = Dual::default();
            inputs[j].tangent = 1.;
            let (x, u) = inputs.split_at(nx);

            if u.is_empty() {
                problem.model.terminal(x, &mut terms);
            } else {
                next.fill(f64::NAN.into());
                problem.model.dynamics(k, x, u, next);
                problem.model.stage(k, x, u, next, &mut terms);
            }

            inputs[j].tangent = 0.;

            if terms.rows.len() != expected.len() {
                return Err(Failure::InvalidModel);
            }

            for ((partial, (r, d)), want) in rows.iter_mut().zip(&terms.rows).zip(expected) {
                if r != want {
                    return Err(Failure::InvalidModel);
                }

                record(partial, j, *d)?;
            }

            for (partial, &d) in self.transition.iter_mut().zip(next.iter()) {
                record(partial, j, d)?;
            }

            let totals = std::iter::once(terms.objective).chain(terms.losses.iter().copied());

            for (partial, d) in self.costs.iter_mut().zip(totals) {
                record(partial, j, d)?;
            }
        }

        Ok(rows)
    }
}

/// A row can reach a control through several state components. Accumulate only
/// touched columns, even when the horizon contains many independent segments.
struct Chain {
    sums: Vec<Option<f64>>,
    touched: Vec<usize>,
}

impl Chain {
    fn propagate(
        &mut self,
        local: &Partial,
        state: &[Partial],
        control: usize,
        mut emit: impl FnMut(usize, f64),
    ) {
        for &(j, a) in local {
            if let Some(sensitivity) = state.get(j) {
                for &(col, b) in sensitivity {
                    *self.sums[col].get_or_insert_with(|| {
                        self.touched.push(col);
                        0.
                    }) += a * b;
                }
            } else {
                emit(control + (j - state.len()), a);
            }
        }

        for col in self.touched.drain(..) {
            if let Some(v) = self.sums[col].take()
                && v != 0.
            {
                emit(col, v);
            }
        }
    }
}

// A small terminal derivative can otherwise disappear before two
// large stage derivatives cancel. Carry the low part across stages.
#[derive(Clone, Copy, Default)]
struct Sum {
    main: f64,
    correction: f64,
}

impl Sum {
    fn add(&mut self, value: f64) {
        let t = self.main + value;
        self.correction += if self.main.abs() >= value.abs() {
            (self.main - t) + value
        } else {
            (value - t) + self.main
        };
        self.main = t;
    }

    fn total(self) -> f64 {
        self.main + self.correction
    }
}

fn backward(stages: &[Stage], nx: usize, nu: usize, cost: usize, gradient: &mut [f64]) {
    let mut adjoint = vec![Sum::default(); nx + nu];
    let mut previous = adjoint.clone();

    for stage in stages.iter().rev() {
        previous.fill(Sum::default());

        for &(j, d) in &stage.costs[cost] {
            previous[j].main = d;
        }

        for (partial, &v) in stage.transition.iter().zip(&adjoint) {
            if v.main != 0. || v.correction != 0. {
                for &(j, d) in partial {
                    previous[j].add(v.main * d);
                    previous[j].correction += v.correction * d;
                }
            }
        }

        if !stage.transition.is_empty() {
            for (g, v) in gradient[stage.control..].iter_mut().zip(&previous[nx..]) {
                *g += v.total();
            }
        }

        if let Some(start) = stage.node {
            for (g, v) in gradient[start..].iter_mut().zip(&previous[..nx]) {
                *g += v.total();
            }

            adjoint.fill(Sum::default());
        } else {
            std::mem::swap(&mut previous, &mut adjoint);
        }
    }
}

impl Transcription<'_> {
    pub(super) fn structured(
        &self,
        x: &[f64],
        gradient: &mut [f64],
        jacobian: &mut Vec<(usize, usize, f64)>,
    ) -> Result<(), Failure> {
        let start = jacobian.len();
        let problem = self.problem;
        let nx = problem.initial.len();
        let nu = problem.controls.len();
        let horizon = self.count / nu;
        let losses = problem.scenarios;
        let epigraph = if losses > 1 { losses } else { 0 };
        let mut stages = Vec::with_capacity(horizon + 1);
        let mut inputs: Vec<_> = problem.initial.iter().copied().map(Dual::from).collect();

        let mut next = vec![Dual::default(); nx];
        let mut chain = Chain {
            sums: vec![None; x.len()],
            touched: Vec::new(),
        };

        let mut state = vec![Partial::new(); nx];
        let mut node = None;
        let mut tail = self.count;
        let mut row = 0;

        for k in 0..=horizon {
            let boundary = problem.boundary(k + 1, horizon);
            let mut stage = Stage {
                control: k * nu,
                node,
                transition: vec![Partial::new(); if k == horizon { 0 } else { nx }],
                costs: vec![Partial::new(); losses + 1],
            };

            if k < horizon {
                inputs.extend(x[stage.control..][..nu].iter().copied().map(Dual::from));
            }

            let count = self.rows[row..].iter().take_while(|r| r.stage == k).count();
            let generated = if boundary {
                nx
            } else if k == horizon {
                epigraph
            } else {
                0
            };

            let expected =
                &self.rows[row..][..count.checked_sub(generated).ok_or(Failure::InvalidModel)?];
            let local = stage.differentiate(problem, k, &mut inputs, &mut next, expected)?;

            for partial in local {
                chain.propagate(&partial, &state, stage.control, |j, d| {
                    jacobian.push((row, j, d))
                });
                row += 1;
            }

            node = None;
            inputs.clear();

            if boundary {
                for (i, partial) in stage.transition.iter().enumerate() {
                    chain.propagate(partial, &state, stage.control, |j, d| {
                        jacobian.push((row, j, d))
                    });
                    jacobian.push((row, tail + i, -1.));
                    row += 1;
                }

                for (i, partial) in state.iter_mut().enumerate() {
                    partial.clear();
                    partial.push((tail + i, 1.));
                }

                inputs.extend(x[tail..][..nx].iter().copied().map(Dual::from));
                node = Some(tail);
                tail += nx;
            } else if k < horizon {
                let mut propagated = vec![Partial::new(); nx];

                for (out, partial) in propagated.iter_mut().zip(&stage.transition) {
                    chain.propagate(partial, &state, stage.control, |j, d| out.push((j, d)));
                }
                state = propagated;
                inputs.extend(next.iter().map(|d| Dual::from(d.value)));
            }

            stages.push(stage);
        }

        gradient.fill(0.);
        backward(&stages, nx, nu, 0, gradient);

        if losses == 1 {
            backward(&stages, nx, nu, 1, gradient);
        } else if losses > 1 {
            gradient[tail] = 1.;

            let mut loss = vec![0.; tail];

            for i in 1..=losses {
                loss.fill(0.);
                backward(&stages, nx, nu, i, &mut loss);

                for (j, &v) in loss.iter().enumerate() {
                    if v != 0. {
                        jacobian.push((row, j, v));
                    }
                }
                jacobian.push((row, tail, -1.));
                row += 1;
            }
        }

        if row != self.rows.len() {
            return Err(Failure::InvalidModel);
        }

        if gradient.iter().any(|v| !v.is_finite())
            || jacobian[start..].iter().any(|(_, _, v)| !v.is_finite())
        {
            return Err(Failure::Arithmetic);
        }
        Ok(())
    }
}
