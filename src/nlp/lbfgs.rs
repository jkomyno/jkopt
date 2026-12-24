//! Two-loop inverse BFGS recursion for problems without rows or bounds.
//! Retain only recent pairs with reliable positive curvature.

use super::{Derivatives, Model, Point, SqpError, dot};
use std::collections::VecDeque;

const MEMORY: usize = 32;

struct Pair {
    step: Vec<f64>,
    change: Vec<f64>,
    curvature: f64,
}

#[derive(Default)]
pub(super) struct History(VecDeque<Pair>);

impl History {
    pub(super) fn update(&mut self, step: Vec<f64>, change: Vec<f64>) {
        let curvature = dot(&step, &change);
        let scale = dot(&step, &step).sqrt() * dot(&change, &change).sqrt();

        if !curvature.is_finite() || !scale.is_finite() || curvature <= 1e-10 * scale {
            return;
        }

        if self.0.len() == MEMORY {
            self.0.pop_front();
        }
        self.0.push_back(Pair {
            step,
            change,
            curvature,
        });
    }

    pub(super) fn direction(&self, gradient: &[f64]) -> Vec<f64> {
        let mut v: Vec<_> = gradient.iter().map(|g| -g).collect();
        let mut alpha = [0.; MEMORY];

        for (pair, a) in self.0.iter().zip(&mut alpha).rev() {
            *a = dot(&pair.step, &v) / pair.curvature;

            for (r, y) in v.iter_mut().zip(&pair.change) {
                *r -= *a * y;
            }
        }

        if let Some(pair) = self.0.back() {
            let scale = pair.curvature / dot(&pair.change, &pair.change);

            for r in &mut v {
                *r *= scale;
            }
        }

        for (pair, a) in self.0.iter().zip(alpha) {
            let beta = dot(&pair.change, &v) / pair.curvature;

            for (r, s) in v.iter_mut().zip(&pair.step) {
                *r += (a - beta) * s;
            }
        }

        let slope = dot(&v, gradient);

        if !slope.is_finite() || slope >= 0. {
            return gradient.iter().map(|g| -g).collect();
        }

        v
    }
}

impl Model<'_> {
    // Armijo alone can accept a succession of very short steps with
    // negative curvature, leaving no usable pairs. Expand until the strong
    // Wolfe condition holds or bracket the step and bisect.
    pub(super) fn wolfe(
        &self,
        p: &Point,
        d: &Derivatives,
        step: &[f64],
    ) -> Result<Option<(Point, Derivatives)>, SqpError> {
        let slope = dot(&d.gradient, step);

        if !slope.is_finite() || slope >= 0. {
            return Ok(None);
        }

        let mut lo = 0.;
        let mut hi = f64::INFINITY;
        let mut alpha = 1.;
        let mut best: Option<(Point, Derivatives)> = None;

        for _ in 0..48 {
            if self.stopped().is_some() {
                return Ok(None);
            }

            let x = p.x.iter().zip(step).map(|(x, s)| x + alpha * s).collect();
            let next = self.evaluate(x);

            if self.stopped().is_some() {
                return Ok(None);
            }

            if let Some(trial) = next
                && trial.objective - p.objective <= 1e-4 * alpha * slope
            {
                let deriv = self.derivatives(&trial.x)?;

                if self.stopped().is_some() {
                    return Ok(None);
                }

                let derivative = dot(&deriv.gradient, step);

                if derivative.abs() <= -0.5 * slope {
                    return Ok(Some((trial, deriv)));
                }
                if derivative > 0. {
                    hi = alpha;
                } else {
                    lo = alpha;
                }

                if best
                    .as_ref()
                    .is_none_or(|(q, _)| trial.objective < q.objective)
                {
                    best = Some((trial, deriv));
                }
            } else {
                hi = alpha;
            }
            alpha = if hi.is_finite() {
                0.5 * (lo + hi)
            } else {
                2. * lo
            };
        }

        Ok(best)
    }
}
