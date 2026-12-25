//! Forward resets and a single change of variables inside a local solve.

use super::{
    Bounds, Csr, DENSE_LIMIT, Derivatives, Hessian, Model, Nlp, Point, SqpError, SqpSolution,
    SqpStatus, project,
};
use crate::scalar::Dot;
use core::ops::Range;

/// Changes made by [`crate::trajectory::Trajectory::solve_adaptive`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Adaptation {
    /// Accepted updates whose intermediate states were replaced by a rollout.
    pub resets: u64,
    /// Number of accepted updates before switching to single shooting.
    /// `None` if the original variable layout was kept throughout.
    pub condensed_at: Option<u64>,
}

pub(crate) struct Lifting<'a> {
    pub nodes: Range<usize>,
    pub segment: usize,
    pub state: usize,
    pub matching: Vec<usize>,
    pub kept: Vec<usize>,
    pub reduced: &'a dyn Nlp,
    pub rows: &'a Bounds,
    pub vars: &'a Bounds,
    pub rollout: &'a dyn Fn(&[f64]) -> Option<Vec<f64>>,
    pub changes: Adaptation,
}

// Lampel and Sager, algorithms 1 and 2. Use the same projected KKT
// residual as the stopping test, including row complementarity.
const NEAR: f64 = 5e-3;
const FAR: f64 = 0.1;

impl<'a> Lifting<'a> {
    // A segment depends only on its controls and its initial state.
    // The following node in a matching row and the epigraph are affine.
    pub(super) fn update(&self, b: &mut [f64], step: &[f64], change: &[f64]) {
        let n = step.len();
        let mut block = Vec::new();

        for (i, start) in (0..self.nodes.start).step_by(self.segment).enumerate() {
            let end = (start + self.segment).min(self.nodes.start);
            let tail = self.nodes.start + i * self.state;
            let node = tail - if i == 0 { 0 } else { self.state };
            let indices = (start..end).chain(node..tail);
            let select = |values: &[f64]| indices.clone().map(|j| values[j]).collect::<Vec<_>>();
            let direction = select(step);
            let width = direction.len();

            block.clear();

            for row in indices.clone() {
                block.extend(indices.clone().map(|col| b[row * n + col]));
            }

            super::damped_bfgs(&mut block, &direction, select(change));

            for (row, values) in indices.clone().zip(block.chunks_exact(width)) {
                for (col, value) in indices.clone().zip(values) {
                    b[row * n + col] = *value;
                }
            }
        }
    }

    pub(super) fn reset(
        &self,
        model: &Model<'_>,
        (previous, price): (f64, f64),
        y: &[f64],
        trial: &Point,
        derivatives: &Derivatives,
        accepts: impl Fn(&Point) -> bool,
    ) -> Option<(Point, Derivatives)> {
        if self.changes.condensed_at.is_some()
            || previous <= NEAR
            || trial.violation > FAR
            || self.matching.iter().all(|&i| trial.g[i] == 0.)
            || model.stopped().is_some()
        {
            return None;
        }

        let x = (self.rollout)(&trial.x)?;
        let rolled = model.evaluate(x)?;

        if !accepts(&rolled) || model.stopped().is_some() {
            return None;
        }

        if previous > FAR {
            let violation = |p: &Point| {
                p.g.iter()
                    .enumerate()
                    .map(|(i, &v)| (v - project(model.rows, i, v)).abs())
                    .sum::<f64>()
            };
            let difference = rolled.objective - trial.objective
                + price * (violation(&rolled) - violation(trial));

            if !difference.is_finite() || difference >= 0. {
                return None;
            }
        }

        let d = model.derivatives(&rolled.x).ok()?;

        if previous <= FAR
            && model.kkt(&rolled, &d.lagrangian_gradient(y), y)
                >= model.kkt(trial, &derivatives.lagrangian_gradient(y), y)
        {
            return None;
        }

        Some((rolled, d))
    }

    pub(super) fn keep(&self, values: &[f64]) -> Vec<f64> {
        self.kept.iter().map(|&i| values[i]).collect()
    }

    pub(super) fn condense(
        &mut self,
        model: &mut Model<'a>,
        (p, d, y): (&mut Point, &mut Derivatives, &mut Vec<f64>),
        b: &mut Hessian,
        previous: f64,
        iterations: u64,
        accepts: impl FnOnce(&Bounds, &Point) -> bool,
    ) -> bool {
        if self.changes.condensed_at.is_some() || previous >= NEAR || model.stopped().is_some() {
            return false;
        }

        let current = model.kkt(p, &d.lagrangian_gradient(y), y);
        let defect = self.matching.iter().fold(0_f64, |v, &i| v.hypot(p.g[i]));
        let scale = p.x[self.nodes.clone()]
            .iter()
            .fold(0_f64, |v, &s| v.hypot(s));

        if current >= NEAR
            || current < previous
            || current <= model.settings.tolerance
            || !scale.is_finite()
            || self.vars.len() > DENSE_LIMIT
            || p.x.len().saturating_mul(self.vars.len()) > 8 * DENSE_LIMIT * DENSE_LIMIT
            || defect / (1e-16 + scale) >= NEAR
        {
            return false;
        }

        // Prepare the complete reduced iterate before replacing any state.
        let Some(mut full) = (self.rollout)(&p.x) else {
            return false;
        };
        let Ok(at_rollout) = model.derivatives(&full) else {
            return false;
        };
        let Some(curvature) = self.project(b, &at_rollout.jacobian) else {
            return false;
        };
        full.drain(self.nodes.clone());

        let reduced = Model {
            nlp: self.reduced,
            vars: self.vars,
            rows: self.rows,
            settings: model.settings.clone(),
            start: model.start,
        };
        let Some(next) = reduced.evaluate(full) else {
            return false;
        };

        if next.violation >= NEAR || !accepts(reduced.rows, &next) || model.stopped().is_some() {
            return false;
        }

        let Ok(next_d) = reduced.derivatives(&next.x) else {
            return false;
        };

        let prices = self.keep(y);

        if !reduced
            .kkt(&next, &next_d.lagrangian_gradient(&prices), &prices)
            .is_finite()
            || model.stopped().is_some()
        {
            return false;
        }

        *model = reduced;
        *p = next;
        *d = next_d;
        *y = prices;
        *b = curvature;
        self.changes.condensed_at = Some(iterations);
        true
    }

    // Each generated row has the form F(previous nodes, controls) - node.
    // Forward substitution gives T mapping retained steps to all variables.
    fn project(&self, b: &Hessian, jacobian: &Csr<f64>) -> Option<Hessian> {
        let n = jacobian.ncols();
        let k = self.vars.len();

        let mut product = vec![Dot::default(); k];

        let mut t = vec![0.; n * k];

        for (i, j) in (0..self.nodes.start).chain(self.nodes.end..n).enumerate() {
            t[j * k + i] = 1.;
        }

        for (node, &row) in self.nodes.clone().zip(&self.matching) {
            let (cols, values) = jacobian.row(row);
            let (&pivot, other) = cols.split_last()?;

            if pivot as usize != node || values.last() != Some(&-1.) {
                return None;
            }
            let (prior, next) = t.split_at_mut(node * k);
            product.fill(Dot::default());

            for (&col, &value) in other.iter().zip(values) {
                let start = col as usize * k;

                for (entry, &sensitivity) in product.iter_mut().zip(&prior[start..]) {
                    entry.accumulate(value, sensitivity);
                }
            }

            for (entry, sum) in next.iter_mut().zip(&product) {
                *entry = sum.value();
            }
        }

        // Accumulate T' B T one row of B T at a time.
        let mut projected = vec![Dot::default(); k * k];

        for (i, row) in t.chunks_exact(k).enumerate() {
            product.fill(Dot::default());

            match b {
                Hessian::Dense(matrix) => {
                    for (&coef, source) in matrix[i * n..].iter().zip(t.chunks_exact(k)) {
                        for (out, &x) in product.iter_mut().zip(source) {
                            out.accumulate(coef, x);
                        }
                    }
                }
                Hessian::Scaled(metric) => {
                    for (out, &x) in product.iter_mut().zip(row) {
                        out.accumulate(metric.at(i), x);
                    }
                }
            }

            for (j, &coef) in row.iter().enumerate() {
                for col in 0..=j {
                    projected[j * k + col].accumulate_scaled(coef, product[col]);
                }
            }
        }

        let mut matrix = vec![0.; k * k];

        for i in 0..k {
            for j in 0..=i {
                let value = projected[i * k + j].value();

                if !value.is_finite() {
                    return None;
                }
                matrix[i * k + j] = value;
                matrix[j * k + i] = value;
            }
        }

        Some(Hessian::Dense(matrix))
    }

    pub(super) fn expand(
        &self,
        model: &Model<'_>,
        mut solved: SqpSolution,
    ) -> Result<SqpSolution, SqpError> {
        let full = (self.rollout)(&solved.x).ok_or(SqpError::NonFiniteEvaluation)?;
        let p = model.evaluate(full).ok_or(SqpError::NonFiniteEvaluation)?;
        let d = model.derivatives(&p.x)?;

        let mut y = vec![0.; p.g.len()];

        for (&i, value) in self.kept.iter().zip(solved.y) {
            y[i] = value;
        }

        // Nodes are free. Back substitution in their stationarity equations
        // recovers the prices of the eliminated matching constraints.
        let mut gradient = d.lagrangian_terms(&y);

        for (node, &row) in self.nodes.clone().zip(&self.matching).rev() {
            y[row] = -gradient[node].value();
            let (cols, values) = d.jacobian.row(row);

            for (&col, &value) in cols.iter().zip(values) {
                gradient[col as usize].accumulate(-y[row], value);
            }
        }

        let kkt = model.kkt(&p, &d.lagrangian_gradient(&y), &y);

        if !kkt.is_finite() {
            return Err(SqpError::NonFiniteEvaluation);
        }
        if solved.status == SqpStatus::Converged && kkt > model.settings.tolerance {
            solved.status = SqpStatus::StepTooSmall;
        }

        Ok(SqpSolution {
            x: p.x,
            y,
            objective: p.objective,
            violation: p.violation,
            kkt_residual: kkt,
            ..solved
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nlp::{Instant, SqpSettings, identity, sparse::Metric};

    // Six intermediate nodes transmit u. The fourth sums three incoming
    // sensitivities with cancellation. Its successors have large opposing prices.
    struct Chain;

    impl Nlp for Chain {
        fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
            if let &[u, z] = x {
                rows.copy_from_slice(&[u, z]);
                return 3. * u - 4. * z;
            }

            let &[u, a, b, c, d, e, f, z] = x else {
                unreachable!()
            };
            rows.copy_from_slice(&[
                u,
                u - a,
                u - b,
                u - c,
                z,
                1e16 * (a - c) + b - d,
                d - e,
                d - f,
            ]);
            2. * u + d + 1e16 * (e - f) - 4. * z
        }

        fn derivatives(&self, x: &[f64], g: &mut [f64], j: &mut Vec<(usize, usize, f64)>) {
            if x.len() == 2 {
                g.copy_from_slice(&[3., -4.]);
                j.extend([(0, 0, 1.), (1, 1, 1.)]);
                return;
            }
            g.copy_from_slice(&[2., 0., 0., 0., 1., 1e16, -1e16, -4.]);
            j.extend([
                (0, 0, 1.),
                (4, 7, 1.),
                (5, 1, 1e16),
                (5, 2, 1.),
                (5, 3, -1e16),
                (5, 4, -1.),
            ]);

            for (row, col, node) in [(1, 0, 1), (2, 0, 2), (3, 0, 3), (6, 4, 5), (7, 4, 6)] {
                j.extend([(row, col, 1.), (row, node, -1.)]);
            }
        }
    }

    fn lift<'a>(rows: &'a Bounds, vars: &'a Bounds) -> Lifting<'a> {
        Lifting {
            nodes: 1..7,
            segment: 1,
            state: 1,
            matching: vec![1, 2, 3, 5, 6, 7],
            kept: vec![0, 4],
            reduced: &Chain,
            rows,
            vars,
            rollout: &|x| Some([vec![x[0]; 7], vec![*x.last()?]].concat()),
            changes: Adaptation::default(),
        }
    }

    fn model<'a>(rows: &'a Bounds, vars: &'a Bounds) -> Model<'a> {
        Model {
            nlp: &Chain,
            rows,
            vars,
            settings: SqpSettings::default(),
            start: Instant::now(),
        }
    }

    fn equalities(n: usize) -> Bounds {
        Bounds::new(vec![0.; n], vec![0.; n]).unwrap()
    }

    #[test]
    fn each_segment_updates_its_controls_and_initial_state_only() {
        let (kept, controls) = (equalities(2), Bounds::free(6));
        let lift = Lifting {
            nodes: 5..7,
            segment: 2,
            state: 1,
            ..lift(&kept, &controls)
        };

        // Blocks are (0,1), (2,3,5) and (4,6). Only the middle one
        // has negative curvature. The last coordinate is an epigraph.
        let mut b = identity(8);
        let step = [1.; 8];
        lift.update(&mut b, &step, &[2., 2., -3., -3., 4., -3., 4., 0.]);

        for (row, wanted) in b
            .as_chunks::<8>()
            .0
            .iter()
            .zip([2., 2., 0.2, 0.2, 4., 0.2, 4., 1.])
        {
            assert!((super::super::dot(row, &step) - wanted).abs() < 1e-14);
        }

        let block = [0, 0, 1, 1, 2, 1, 2, 3];

        for (i, &v) in b.iter().enumerate() {
            if block[i / 8] != block[i % 8] {
                assert_eq!(v, 0.);
            }
        }
    }

    #[test]
    fn expansion_recovers_small_prices_between_opposing_terms() {
        let solution = SqpSolution {
            status: SqpStatus::Converged,
            x: vec![0.; 2],
            y: vec![3., -4.],
            objective: 0.,
            violation: 0.,
            kkt_residual: 0.,
            iterations: 6,
        };
        let expanded = lift(&equalities(2), &Bounds::free(2))
            .expand(&model(&equalities(8), &Bounds::free(8)), solution)
            .unwrap();
        assert_eq!(expanded.y, [3., -1e16, -1., 1e16, -4., -1., -1e16, 1e16]);
        assert_eq!(expanded.kkt_residual, 0.);
        assert_eq!(expanded.status, SqpStatus::Converged);
    }

    #[test]
    fn switch_preserves_user_prices_and_coupled_directional_curvature() {
        let (rows, vars) = (equalities(8), Bounds::free(8));
        let (kept, controls) = (equalities(2), Bounds::free(2));
        let mut model = model(&rows, &vars);
        let mut lift = lift(&kept, &controls);
        let mut p = model.evaluate(vec![0.; 8]).unwrap();
        let mut d = model.derivatives(&p.x).unwrap();
        let mut y = vec![2.998, -1e16, -1., 1e16, -4., -1., -1e16, 1e16];
        let mut dense = identity(8);
        dense[7] = 0.5;
        dense[56] = 0.5;
        let mut b = Hessian::Dense(dense);
        assert!(!lift.condense(
            &mut model,
            (&mut p, &mut d, &mut y),
            &mut b,
            0.003,
            2,
            |_, _| true
        ));
        assert_eq!(p.x.len(), 8);
        assert_eq!(y.len(), 8);
        assert_eq!(lift.changes, Adaptation::default());
        // Failure during projection must not replace the live model.
        let mut bad = Hessian::Dense(vec![f64::MAX; 64]);
        assert!(!lift.condense(
            &mut model,
            (&mut p, &mut d, &mut y),
            &mut bad,
            0.001,
            3,
            |_, _| true
        ));
        assert_eq!(model.vars.len(), 8);
        assert_eq!(d.jacobian.ncols(), 8);
        assert_eq!(p.x.len(), 8);
        assert_eq!(y.len(), 8);
        assert_eq!(lift.changes, Adaptation::default());
        let Some(Hessian::Dense(scaled)) =
            lift.project(&Hessian::Scaled(Metric::identity()), &d.jacobian)
        else {
            panic!()
        };
        assert_eq!(scaled, [7., 0., 0., 1.]);
        assert!(!lift.condense(
            &mut model,
            (&mut p, &mut d, &mut y),
            &mut b,
            0.001,
            3,
            |_, _| false
        ));
        assert_eq!(p.x.len(), 8);
        assert_eq!(model.vars.len(), 8);
        assert_eq!(lift.changes, Adaptation::default());
        assert!(lift.condense(
            &mut model,
            (&mut p, &mut d, &mut y),
            &mut b,
            0.001,
            3,
            |_, _| true
        ));
        assert_eq!(y, [2.998, -4.]);
        assert_eq!(p.x, [0., 0.]);
        assert_eq!(lift.changes.condensed_at, Some(3));
        let Hessian::Dense(projected) = b else {
            panic!()
        };
        assert_eq!(projected, [7., 0.5, 0.5, 1.]);
    }
}
