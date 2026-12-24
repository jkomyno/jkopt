//! Two-loop inverse BFGS recursion for problems without rows.
//! Retain only recent pairs with reliable positive curvature.

use super::{Bounds, Derivatives, Model, Point, SqpError, dot};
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
    // Curvature on a face belongs to its free coordinates. Starting
    // fresh on a change of face avoids mixing in the normal gradient.
    pub(super) fn update_box(
        &mut self,
        old: &Point,
        new: &Point,
        vars: Option<&Bounds>,
        step: Vec<f64>,
        mut change: Vec<f64>,
    ) {
        if let Some(vars) = vars {
            for (i, c) in change.iter_mut().enumerate() {
                let at_bound = |v: f64| v == vars.lower()[i] || v == vars.upper()[i];

                if old.x[i] != new.x[i] && (at_bound(old.x[i]) || at_bound(new.x[i])) {
                    self.0.clear();
                    return;
                }

                if at_bound(new.x[i]) {
                    *c = 0.;
                }
            }
        }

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

    // Restrict both the gradient and the search direction to movable
    // coordinates. Truncation can destroy descent, so check it again.
    pub(super) fn projected_direction(
        &self,
        p: &Point,
        d: &Derivatives,
        vars: &Bounds,
    ) -> Vec<f64> {
        let mut grad = d.gradient.clone();
        let blocked = |i: usize| {
            (p.x[i] == vars.lower()[i] && d.gradient[i] > 0.)
                || (p.x[i] == vars.upper()[i] && d.gradient[i] < 0.)
        };

        for (i, g) in grad.iter_mut().enumerate() {
            if blocked(i) {
                *g = 0.;
            }
        }
        let mut step = self.direction(&grad, true);

        for (i, s) in step.iter_mut().enumerate() {
            if blocked(i)
                || (p.x[i] == vars.lower()[i] && *s < 0.)
                || (p.x[i] == vars.upper()[i] && *s > 0.)
            {
                *s = 0.;
            }
        }

        if dot(&step, &grad) >= 0. {
            return grad.into_iter().map(|g| -g).collect();
        }

        step
    }

    pub(super) fn wide(&self) -> bool {
        if let Some(pair) = self.0.back()
            && let Some(old) = self.0.iter().rev().nth(1)
        {
            super::wide_spectrum(
                (0..pair.step.len())
                    .map(|i| (pair.step[i] / pair.change[i], old.step[i] / old.change[i])),
            )
        } else {
            false
        }
    }

    pub(super) fn direction(&self, gradient: &[f64], diagonal: bool) -> Vec<f64> {
        let mut v: Vec<_> = gradient.iter().map(|g| -g).collect();

        if gradient.len() > super::DENSE_LIMIT
            && let Some(pair) = self.0.back()
            && let Some(old) = self.0.iter().rev().nth(1)
        {
            let secants = |i: usize| (pair.step[i] / pair.change[i], old.step[i] / old.change[i]);

            if self.wide() {
                // Keep an independent secant step on steep axes. Mixing in
                // earlier corrections can swamp the displacement near a root.
                let scale = pair.curvature / dot(&pair.change, &pair.change);

                for (i, r) in v.iter_mut().enumerate() {
                    let (current, previous) = secants(i);
                    *r *= if super::stable(current, previous) {
                        current
                    } else {
                        self.0
                            .iter()
                            .rev()
                            .skip(1)
                            .zip(self.0.iter().rev().skip(2))
                            .find_map(|(a, b)| {
                                let prev = a.step[i] / a.change[i];
                                super::stable(prev, b.step[i] / b.change[i]).then_some(prev)
                            })
                            .unwrap_or(scale)
                    };
                }
                let slope = dot(&v, gradient);

                if slope.is_finite() && slope < 0. {
                    return v;
                }

                v.iter_mut().zip(gradient).for_each(|(r, g)| *r = -g);
            }
        }

        let mut alpha = [0.; MEMORY];

        for (pair, a) in self.0.iter().zip(&mut alpha).rev() {
            *a = dot(&pair.step, &v) / pair.curvature;

            for (r, y) in v.iter_mut().zip(&pair.change) {
                *r -= *a * y;
            }
        }

        if let Some(pair) = self.0.back() {
            let scale = pair.curvature / dot(&pair.change, &pair.change);

            // Use coordinate curvature only when two successive secants
            // agree. With cross-coupling, retain the scalar initial metric.
            let prior = self.0.iter().rev().nth(1).filter(|_| diagonal);

            for (i, r) in v.iter_mut().enumerate() {
                let mut value = scale;

                if let Some(old) = prior {
                    let current = pair.step[i] / pair.change[i];
                    let previous = old.step[i] / old.change[i];

                    if (1e-8..=1e8).contains(&current)
                        && (current - previous).abs() <= 1e-3 * current
                    {
                        value = current;
                    }
                }

                *r *= value;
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
        let mut lo_slope = slope;
        let mut hi = f64::INFINITY;
        let mut alpha = 1.;
        let mut best: Option<(Point, Derivatives)> = None;

        let mut previous_estimate: Option<f64> = None;

        for _ in 0..48 {
            if self.stopped().is_some() {
                return Ok(None);
            }

            let mut clipped = false;
            let x =
                p.x.iter()
                    .zip(step)
                    .enumerate()
                    .map(|(i, (x, s))| {
                        let v = x + alpha * s;
                        let projected = super::project(self.vars, i, v);
                        clipped |= projected != v;
                        projected
                    })
                    .collect();
            let next = self.evaluate(x);

            if self.stopped().is_some() {
                return Ok(None);
            }

            // Once coordinates clip, only charge the displacement that
            // actually occurred in the sufficient-decrease test.
            let descent = |trial: &Point| {
                let change = if clipped {
                    trial
                        .x
                        .iter()
                        .zip(&p.x)
                        .zip(&d.gradient)
                        .map(|((new, old), g)| (new - old) * g)
                        .sum()
                } else {
                    alpha * slope
                };
                change < 0.
                    && (trial.objective - p.objective <= 1e-4 * change
                        || (trial.objective == p.objective
                            && -1e-4 * change <= f64::EPSILON * p.objective.abs()))
            };

            let mut fraction = 0.5;

            // A steep first direction can take more bisections than
            // the entire budget. A quartic overshoot can look just as
            // steep, but its quadratic estimate moves as we halve alpha.
            // Interpolate only if successive estimates agree.
            if lo == 0.
                && !clipped
                && let Some(q) = &next
                && q.objective > p.objective
            {
                let ratio = -alpha * slope;
                let scale = 0.5 * ratio / (q.objective - p.objective + ratio);

                if scale.is_normal() && scale < 1e-6 {
                    let estimate = alpha * scale;

                    if previous_estimate
                        .is_some_and(|last| (estimate - last).abs() <= 0.25 * estimate)
                    {
                        fraction = scale;
                    }
                    previous_estimate = Some(estimate);
                }
            }

            if let Some(trial) = next
                && descent(&trial)
            {
                let deriv = self.derivatives(&trial.x)?;

                if self.stopped().is_some() {
                    return Ok(None);
                }

                let derivative = deriv
                    .gradient
                    .iter()
                    .zip(step)
                    .enumerate()
                    .filter(|(i, (g, s))| {
                        // On a rounded tie, a clipped coordinate that
                        // wants to move back into the box still counts
                        // toward the slope. Otherwise an overshoot
                        // could look stationary at the wrong face.
                        (trial.objective == p.objective && **g * **s > 0.)
                            || !(trial.x[*i] == self.vars.lower()[*i] && **s < 0.
                                || trial.x[*i] == self.vars.upper()[*i] && **s > 0.)
                    })
                    .map(|(_, (g, s))| g * s)
                    .sum::<f64>();

                if derivative.abs() <= -0.1 * slope {
                    return Ok(Some((trial, deriv)));
                }
                if derivative > 0. {
                    hi = alpha;

                    // Use the secant of the two slopes on a smooth
                    // bracket. Keep bisection across a clipped face.
                    if !clipped && lo_slope.is_finite() && derivative.is_finite() {
                        fraction = (-lo_slope / (derivative - lo_slope)).clamp(0.1, 0.9);
                    }
                } else {
                    lo = alpha;
                    lo_slope = derivative;
                }

                // A rounded tie needs the curvature test above. It is
                // unsafe as a fallback when no derivative decreased.
                if trial.objective < p.objective
                    && best
                        .as_ref()
                        .is_none_or(|(q, _)| trial.objective < q.objective)
                {
                    best = Some((trial, deriv));
                }
            } else {
                hi = alpha;
            }

            alpha = if hi.is_finite() {
                lo + fraction * (hi - lo)
            } else {
                2. * lo
            };
        }

        Ok(best)
    }
}
