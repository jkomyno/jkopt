//! Small SQP subproblems in coordinates z = Lᵀs, where B = LLᵀ.
//! The unconstrained minimizer is -L⁻¹g. Project it onto a working
//! set of faces using reorthogonalized Gram-Schmidt. Unresolved rank
//! loss, cycling or inaccurate solves return control to the general QP solver.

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
    // Positive prices bind lower bounds, negative prices bind upper bounds.
    // Equalities have free prices and can never leave.
    sign: f64,
}

// A projected face depends only on the faces preceding it. Removing a
// face invalidates that suffix, appending one preserves the whole basis.
struct Projection {
    unit: Vec<f64>,
    triangular: Vec<f64>,
    coefficient: f64,
}

// A tighter inequality can depend on the entire current working set.
// Write its normal as a combination of the old normals via Rᵀw = r.
// Raising the signed incoming price by t moves old prices by -t w.
// Release the first inequality whose price reaches zero.
fn leaving(faces: &[Face], r: &mut [f64], prices: &[f64]) -> Option<usize> {
    let (incoming, old) = faces.split_last()?;

    if incoming.sign == 0. || prices.len() != old.len() {
        return None;
    }

    let k = faces.len();
    let (previous, row) = r.split_at_mut(old.len() * k);
    let w = &mut row[..old.len()];

    for i in (0..w.len()).rev() {
        let mut value = crate::scalar::Dot {
            sum: w[i],
            error: 0.,
        };

        for (j, &coefficient) in w.iter().enumerate().skip(i + 1) {
            value.accumulate(-coefficient, previous[j * k + i]);
        }

        w[i] = value.value() / previous[i * k + i];

        if !w[i].is_finite() {
            return None;
        }
    }

    let tolerance = 1e-12 * norm(w);
    let mut best = f64::INFINITY;
    let mut remove = None;

    for (i, face) in old.iter().enumerate() {
        let change = incoming.sign * w[i];

        if change * face.sign > tolerance {
            let ratio = prices[i] / change;

            if ratio >= 0. && ratio < best {
                best = ratio;
                remove = Some(i);
            }
        }
    }

    remove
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
                    sign: 0.,
                });
            }
        }

        let mut free: Vec<_> = gradient.iter().map(|g| -g).collect();
        forward(l, &mut free);

        let mut previous = Vec::new();
        let mut basis = Vec::<Projection>::new();

        'working: for _ in 0..=3 * n {
            if faces.len() > n + 1 || self.stopped().is_some() {
                return None;
            }

            let mut z = free.clone();
            let k = faces.len();
            let mut r = vec![0.; k * k];

            let mut prices = vec![0.; k];

            for (j, row) in basis.iter().enumerate() {
                r[j * k..=j * k + j].copy_from_slice(&row.triangular);
                prices[j] = row.coefficient;

                for (v, w) in z.iter_mut().zip(&row.unit) {
                    *v += prices[j] * *w;
                }
            }

            for (j, face) in faces.iter().enumerate().skip(basis.len()) {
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
                        let t = dot(&q.unit, &a);
                        r[j * k + i] += t;

                        for (v, w) in a.iter_mut().zip(&q.unit) {
                            *v -= t * w;
                        }
                    }
                }

                let length = dot(&a, &a).sqrt();

                if !length.is_finite() || !rhs.is_finite() || scale == 0. {
                    return None;
                }
                if length <= 1e-12 * scale || j == n {
                    if j + 1 != k {
                        return None;
                    }

                    let drop = leaving(&faces, &mut r, &previous)?;
                    active[faces.remove(drop).index] = None;
                    basis.truncate(drop);
                    previous.clear();
                    continue 'working;
                }

                r[j * k + j] = length;
                prices[j] = rhs / length;

                for (v, w) in z.iter_mut().zip(&mut a) {
                    *w /= length;
                    *v += prices[j] * *w;
                }

                basis.push(Projection {
                    unit: a,
                    triangular: r[j * k..=j * k + j].to_vec(),
                    coefficient: prices[j],
                });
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

                    for (s, a) in correction.iter_mut().zip(&q.unit) {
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
                let wrong = -face.sign * price;

                if wrong > worst {
                    worst = wrong;
                    remove = Some(j);
                }

                if face.index < m {
                    y[face.index] = price;
                }
            }
            if let Some(j) = remove {
                active[faces.remove(j).index] = None;
                basis.truncate(j);
                previous.clear();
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
                    // Nearly parallel rows can exchange places indefinitely
                    // over the rounding error of a projected dot product.
                    // Keep the box exact and respect both residual tolerances.
                    if k > 0
                        && i < m
                        && miss <= self.settings.tolerance.min(1e-10 * (1. + target.abs()))
                    {
                        let (js, vs) = jacobian.row(i);
                        let size = js
                            .iter()
                            .zip(vs)
                            .map(|(&j, v)| (v * z[j as usize]).abs())
                            .sum::<f64>();

                        if size.is_finite() && miss <= 8. * f64::EPSILON * size {
                            continue;
                        }
                    }
                    worst = miss;
                    add = Some(Face {
                        index: i,
                        target,
                        sign: if target == lo { 1. } else { -1. },
                    });
                }
            }

            if let Some(face) = add {
                active[face.index] = Some(face.target);
                faces.push(face);
                previous = prices;
            } else {
                return Some((z, y));
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Nlp};

    struct Pair;

    impl Nlp for Pair {
        fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
            rows.copy_from_slice(&[x[0] + x[1], x[1]]);
            0.
        }

        fn derivatives(&self, _: &[f64], g: &mut [f64], j: &mut Vec<(usize, usize, f64)>) {
            g.fill(0.);
            j.extend([(0, 0, 1.), (0, 1, 1.), (1, 1, 1.)]);
        }
    }

    fn project_pair(lo: f64, hi: f64, target: f64) -> Option<(Vec<f64>, Vec<f64>)> {
        let model = Model {
            nlp: &Pair,
            rows: &Bounds::new(vec![lo, -1.], vec![hi, 1.]).unwrap(),
            vars: &Bounds::new(vec![-1., f64::NEG_INFINITY], vec![1., f64::INFINITY]).unwrap(),
            settings: Default::default(),
            start: crate::nlp::Instant::now(),
        };
        let p = model.evaluate(vec![0., 0.]).unwrap();
        let d = model.derivatives(&p.x).unwrap();
        model.active_step(&p, &[-target; 2], &d.jacobian, &identity(2))
    }

    #[test]
    fn tighter_individual_bounds_displace_the_aggregate_limit() {
        for s in [-1., 1.] {
            let (step, prices) = project_pair(-3., 3., 4. * s).unwrap();
            assert_eq!(step, [s, s]);
            assert_eq!(prices, [0., -3. * s]);
        }
    }

    #[test]
    fn proportional_rows_keep_real_tightenings() {
        let vars = Bounds::free(2);
        let jacobian = Csr::from_triplets(2, 2, [(0, 0, 0.1), (1, 0, 0.2)]).unwrap();

        for change in [0., 1e-9] {
            let rows = Bounds::at_most(vec![0.02 - change, 0.04]).unwrap();
            let model = Model {
                nlp: &Pair,
                rows: &rows,
                vars: &vars,
                settings: Default::default(),
                start: crate::nlp::Instant::now(),
            };
            let p = model.evaluate(vec![0.; 2]).unwrap();
            let (step, y) = model
                .active_step(&p, &[-1., 0.], &jacobian, &identity(2))
                .unwrap();
            assert!((step[0] - (0.2 - 10. * change)).abs() < 1e-15);
            assert!(y.iter().all(|v| *v <= 0.));
            assert!((0.1 * y[0] + 0.2 * y[1] - (step[0] - 1.)).abs() < 1e-14);

            if change > 0. {
                assert_eq!(y[1], 0.);
            }
        }
    }

    #[test]
    fn impossible_total_has_no_active_step() {
        assert!(project_pair(3., f64::INFINITY, 0.).is_none());
        assert!(project_pair(3., 3., 0.).is_none());
    }
}
