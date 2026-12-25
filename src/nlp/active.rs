//! Small SQP subproblems in coordinates z = Lᵀs, where B = LLᵀ.
//! The unconstrained minimizer is -L⁻¹g. Project it onto a working
//! set of faces using reorthogonalized Gram-Schmidt. Dependent rows,
//! cycling or inaccurate solves return control to the general QP solver.

use super::{Csr, Derivatives, Model, Point, SqpStatus, dot, identity, norm};

fn forward(l: &[f64], v: &mut [f64]) {
    let n = v.len();

    for i in 0..n {
        v[i] = (v[i] - dot(&l[i * n..i * n + i], &v[..i])) / l[i * n + i];
    }
}

fn backward(l: &[f64], v: &mut [f64]) {
    let n = v.len();

    for i in (0..n).rev() {
        let x = v[i] / l[i * n + i];
        v[i] = x;

        for (r, a) in v[..i].iter_mut().zip(&l[i * n..]) {
            *r -= a * x;
        }
    }
}

struct Face {
    index: usize,
    target: f64,
}

fn small(n: usize, m: usize) -> bool {
    n <= super::DENSE_LIMIT && m <= 256
}

impl Model<'_> {
    // A tangent step can violate a curved constraint by O(||s||²).
    // Project the trial with the original Jacobian, bounding the total
    // correction and accepting only on the original merit function.
    pub(super) fn correct(
        &self,
        initial: &Point,
        d: &Derivatives,
        mut budget: f64,
        accepts: impl Fn(&Point) -> bool,
    ) -> Result<Option<Point>, SqpStatus> {
        let n = initial.x.len();

        let l = small(n, initial.g.len()).then(|| identity(n));

        let zeros = vec![0.; n];

        let mut previous = None;

        for _ in 0..3 {
            let trial = previous.as_ref().unwrap_or(initial);
            let projection = match &l {
                Some(l) => self.active_step(trial, &zeros, &d.jacobian, l),
                None => self.sparse_step(
                    trial,
                    &zeros,
                    &d.jacobian,
                    &super::sparse::Metric::identity(),
                ),
            };
            let Some((correction, _)) = projection else {
                break;
            };
            let length = norm(&correction);

            if length == 0. || length > budget {
                break;
            }
            budget -= length;
            let x = trial
                .x
                .iter()
                .zip(correction)
                .enumerate()
                .map(|(i, (v, s))| super::project(self.vars, i, v + s))
                .collect();

            let Some(corrected) = self.evaluate(x) else {
                break;
            };

            if let Some(status) = self.stopped() {
                return Err(status);
            }

            if accepts(&corrected) {
                return Ok(Some(corrected));
            }
            if corrected.violation >= trial.violation {
                break;
            }
            previous = Some(corrected);
        }
        Ok(None)
    }

    pub(super) fn active_step(
        &self,
        p: &Point,
        gradient: &[f64],
        jacobian: &Csr<f64>,
        l: &[f64],
    ) -> Option<(Vec<f64>, Vec<f64>)> {
        #[cfg(feature = "trajectory-check")]
        let _timer = crate::trajectory::profile::Phase::Qp.start();

        let n = p.x.len();
        let m = p.g.len();

        if !small(n, m) {
            return None;
        }

        let bounds = |i: usize| {
            let (b, k, value) = if i < m {
                (self.rows, i, p.g[i])
            } else {
                (self.vars, i - m, p.x[i - m])
            };
            (b.lower()[k] - value, b.upper()[k] - value)
        };

        let mut active = vec![None; m + n];
        let mut faces = Vec::new();

        for (i, flag) in active.iter_mut().enumerate() {
            let (lo, hi) = bounds(i);

            if lo == hi {
                *flag = Some(lo);
                faces.push(Face {
                    index: i,
                    target: lo,
                });
            }
        }

        let mut free: Vec<_> = gradient.iter().map(|g| -g).collect();
        forward(l, &mut free);

        for _ in 0..=2 * n {
            if faces.len() > n || self.stopped().is_some() {
                return None;
            }

            let mut z = free.clone();
            let k = faces.len();
            let mut basis: Vec<Vec<f64>> = Vec::with_capacity(k);

            let mut r = vec![0.; k * k];

            let mut prices = vec![0.; k];

            for (j, face) in faces.iter().enumerate() {
                let mut a = vec![0.; n];

                if face.index < m {
                    let (cols, values) = jacobian.row(face.index);

                    for (&c, &v) in cols.iter().zip(values) {
                        a[c as usize] = v;
                    }
                } else {
                    a[face.index - m] = 1.;
                }

                forward(l, &mut a);
                let rhs = face.target - dot(&a, &z);
                let scale = norm(&a);

                for _ in 0..2 {
                    for (i, q) in basis.iter().enumerate() {
                        let t = dot(q, &a);
                        r[j * k + i] += t;

                        for (v, w) in a.iter_mut().zip(q) {
                            *v -= t * w;
                        }
                    }
                }

                let length = dot(&a, &a).sqrt();

                if !length.is_finite() || length <= 1e-12 * scale {
                    return None;
                }
                r[j * k + j] = length;
                prices[j] = rhs / length;

                for (v, w) in z.iter_mut().zip(&mut a) {
                    *w /= length;
                    *v += prices[j] * *w;
                }
                basis.push(a);
            }

            // The free step and its projection can nearly cancel. Recompute
            // the active residual in original coordinates, then solve for
            // a correction using the same orthogonal basis.
            backward(l, &mut z);

            if k > 0 {
                let mut delta: Vec<_> = faces
                    .iter()
                    .map(|face| {
                        let value = if face.index < m {
                            jacobian.row_dot(face.index, &z)
                        } else {
                            z[face.index - m]
                        };
                        face.target - value
                    })
                    .collect();
                forward(&r, &mut delta);
                let mut correction = vec![0.; n];

                for ((price, q), v) in prices.iter_mut().zip(&basis).zip(delta) {
                    *price += v;

                    for (s, a) in correction.iter_mut().zip(q) {
                        *s += v * a;
                    }
                }

                backward(l, &mut correction);

                for (s, c) in z.iter_mut().zip(correction) {
                    *s += c;
                }
            }

            backward(&r, &mut prices);

            if !z.iter().chain(&prices).all(|v| v.is_finite()) {
                return None;
            }

            let mut y = vec![0.; m];
            let mut remove = None;
            let mut worst = 0.;

            for (j, (face, &price)) in faces.iter().zip(&prices).enumerate() {
                let (lo, hi) = bounds(face.index);
                let wrong = if face.target == lo { -price } else { price };

                if lo != hi && wrong > worst {
                    worst = wrong;
                    remove = Some(j);
                }

                if face.index < m {
                    y[face.index] = price;
                }
            }
            if let Some(j) = remove {
                active[faces.remove(j).index] = None;
                continue;
            }

            let mut add = None;

            for (i, &flag) in active.iter().enumerate() {
                let (lo, hi) = bounds(i);
                let v = if i < m {
                    jacobian.row_dot(i, &z)
                } else {
                    z[i - m]
                };

                if !v.is_finite() {
                    return None;
                }
                let target = v.clamp(lo, hi);
                let miss = (target - v).abs();

                if let Some(bound) = flag {
                    if (v - bound).abs() > 1e-10 * (1. + bound.abs()) {
                        return None;
                    }
                } else if miss > worst {
                    worst = miss;
                    add = Some(Face { index: i, target });
                }
            }
            if let Some(face) = add {
                active[face.index] = Some(face.target);
                faces.push(face);
            } else {
                return Some((z, y));
            }
        }
        None
    }
}
