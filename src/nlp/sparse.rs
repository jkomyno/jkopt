//! Sparse SQP with a spectral or diagonal curvature model. Eliminate fixed
//! coordinates and solve the active rows in the dual, or use the full
//! saddle system for nearly dependent equalities.

use super::{Csr, Model, Point, dot};

// Use a diagonal model only when consecutive coordinate secants
// agree over a broad spectrum. Otherwise retain the spectral step.
pub(super) struct Metric {
    beta: f64,
    previous: Vec<f64>,
    diagonal: Vec<f64>,
}

impl Metric {
    pub(super) fn identity() -> Self {
        Self {
            beta: 1.,
            previous: Vec::new(),
            diagonal: Vec::new(),
        }
    }

    pub(super) fn set_epigraph(&mut self, n: usize, curvature: f64) {
        self.diagonal.resize(n, self.beta);
        self.diagonal[n - 1] = curvature;
    }

    pub(super) fn at(&self, i: usize) -> f64 {
        self.diagonal.get(i).copied().unwrap_or(self.beta)
    }

    pub(super) fn update(&mut self, step: &[f64], change: &[f64]) {
        let estimate = dot(step, change) / dot(step, step);

        if estimate.is_finite() && estimate > 0. {
            self.beta = estimate.clamp(1e-8, 1e8);
        }

        let current: Vec<_> = step.iter().zip(change).map(|(s, y)| y / s).collect();
        self.diagonal.clear();
        let pairs = current.iter().copied().zip(self.previous.iter().copied());

        if super::wide_spectrum(pairs.clone()) {
            self.diagonal
                .extend(pairs.map(|(d, old)| if super::stable(d, old) { d } else { self.beta }));
        }

        self.previous = current;
    }
}

// Lower triangle of A_free A_freeᵀ. Slot zero is the diagonal,
// slot k the entry k columns to its left. Inactive rows use identity.
pub(super) struct Band {
    width: usize,
    data: Vec<f64>,
}

impl Band {
    pub(super) fn factor(
        at: &Csr<f64>,
        fixed: &[Option<f64>],
        faces: &[Option<f64>],
    ) -> Option<Self> {
        let mut width = 1;

        for (j, lock) in fixed.iter().enumerate() {
            if lock.is_some() {
                continue;
            }

            let mut rows = at
                .row(j)
                .0
                .iter()
                .copied()
                .filter(|&i| faces[i as usize].is_some());

            if let Some(first) = rows.next()
                && let Some(last) = rows.next_back()
            {
                width = width.max((last - first) as usize + 1);

                if width > 17 {
                    return None;
                }
            }
        }

        let m = faces.len();
        let mut data = vec![0.; m * width];
        let mut column = Vec::with_capacity(width);

        for (j, lock) in fixed.iter().enumerate() {
            if lock.is_some() {
                continue;
            }

            column.clear();

            let (rows, values) = at.row(j);

            for (&i, &a) in rows.iter().zip(values) {
                let i = i as usize;

                if faces[i].is_some() {
                    column.push((i, a));

                    for &(h, b) in &column {
                        data[i * width + i - h] += a * b;
                    }
                }
            }
        }
        for (i, face) in faces.iter().enumerate() {
            if face.is_none() {
                data[i * width] = 1.;
            }
        }
        // LDLᵀ, storing 1/D on the diagonal.
        for i in 0..m {
            let pivot = data[i * width];

            if !pivot.is_normal() || pivot <= 0. {
                return None;
            }
            data[i * width] = pivot.recip();

            for j in i + 1..(i + width).min(m) {
                let a = data[j * width + j - i];
                data[j * width + j - i] = a / pivot;

                for k in i + 1..=j {
                    data[j * width + j - k] -= a * data[k * width + k - i];
                }
            }
        }
        Some(Self { width, data })
    }

    pub(super) fn solve(&self, rhs: &mut [f64]) {
        let w = self.width;

        for i in 0..rhs.len() {
            for k in 1..=i.min(w - 1) {
                rhs[i] -= self.data[i * w + k] * rhs[i - k];
            }
        }

        for (i, v) in rhs.iter_mut().enumerate() {
            *v *= self.data[i * w];
        }
        for i in (0..rhs.len()).rev() {
            for k in 1..=i.min(w - 1) {
                rhs[i - k] -= self.data[i * w + k] * rhs[i];
            }
        }
    }
}

// For wider graphs, apply A_free A_freeᵀ without forming row products.
// A bounded preconditioned CG trial is enough for well-conditioned
// systems. The caller checks the candidate against the original rows.
fn conjugate_gradient(
    a: &Csr<f64>,
    at: &Csr<f64>,
    fixed: &[Option<f64>],
    faces: &[Option<f64>],
    rhs: &mut [f64],
    stop: impl Fn() -> bool,
) -> Option<()> {
    let m = a.nrows();
    let mut inverse = vec![0.; m];

    for (i, d) in inverse.iter_mut().enumerate() {
        if faces[i].is_none() {
            continue;
        }
        let (cols, values) = a.row(i);
        let diagonal = cols
            .iter()
            .zip(values)
            .filter(|(j, _)| fixed[**j as usize].is_none())
            .map(|(_, v)| v * v)
            .sum::<f64>();

        if !diagonal.is_normal() {
            return None;
        }

        *d = diagonal.recip();
    }

    let mut r = rhs.to_vec();
    rhs.fill(0.);

    let target = super::norm(&r) * 1e-12;

    if target == 0. && r.iter().all(|&v| v == 0.) {
        return Some(());
    }

    let mut columns = vec![0.; a.ncols()];

    let mut product = vec![0.; m];

    let mut direction = vec![0.; m];
    let mut previous = 0.;

    for iteration in 0..160 {
        if stop() {
            return None;
        }

        let rho = r.iter().zip(&inverse).map(|(r, d)| r * d * r).sum::<f64>();

        if !rho.is_normal() || rho <= 0. {
            return None;
        }
        let ratio = if iteration == 0 { 0. } else { rho / previous };
        previous = rho;

        for i in 0..m {
            direction[i] = r[i] * inverse[i] + ratio * direction[i];
        }
        at.mul_vec(&direction, &mut columns);

        for (v, lock) in columns.iter_mut().zip(fixed) {
            if lock.is_some() {
                *v = 0.;
            }
        }
        let alpha = rho / dot(&columns, &columns);

        if !alpha.is_finite() {
            return None;
        }

        a.mul_vec(&columns, &mut product);

        for i in 0..m {
            if faces[i].is_some() {
                rhs[i] += alpha * direction[i];
                r[i] -= alpha * product[i];
            }
        }
        if super::norm(&r) <= target {
            return Some(());
        }
    }
    None
}

// A rounded step may lose digits when large terms cancel. Bound
// backward error here, then check the nonlinear point in original units.
pub(super) fn backward_stable(a: &Csr<f64>, i: usize, x: &[f64], rhs: f64) -> bool {
    let (js, vs) = a.row(i);
    let size = js
        .iter()
        .zip(vs)
        .map(|(&j, v)| (v * x[j as usize]).abs())
        .sum::<f64>();

    let error = (a.row_product(i, x).value() - rhs).abs();
    size.is_finite()
        && error.is_finite()
        && error <= 1e-10 * (1. + rhs.abs()) + 8. * f64::EPSILON * size
}

impl Model<'_> {
    pub(super) fn sparse_step(
        &self,
        p: &Point,
        g: &[f64],
        a: &Csr<f64>,
        metric: &Metric,
    ) -> Option<(Vec<f64>, Vec<f64>)> {
        #[cfg(feature = "trajectory-check")]
        let _timer = crate::trajectory::profile::Phase::Qp.start();

        // Orthogonal projection minimizes the subproblem for a scalar
        // metric. In a square system the rows already determine the step.
        if (a.nrows() == a.ncols() || metric.diagonal.is_empty())
            && let Some(trial) = self.dense_rows(p, g, a, metric)
        {
            return Some(trial);
        }

        if a.nrows() == a.ncols() {
            self.pivoted_step(p, g, a, metric)
                .or_else(|| self.project_rows(p, g, a, metric))
        } else {
            self.project_rows(p, g, a, metric)
                .or_else(|| self.pivoted_step(p, g, a, metric))
        }
    }

    fn pivoted_step(
        &self,
        p: &Point,
        g: &[f64],
        a: &Csr<f64>,
        metric: &Metric,
    ) -> Option<(Vec<f64>, Vec<f64>)> {
        let n = p.x.len();

        if self.rows.lower() != self.rows.upper()
            || self.rows.len() > n
            || n > 500_000
            || a.nnz() > 8 * n
            || self.stopped().is_some()
        {
            return None;
        }

        let rhs: Vec<_> = g
            .iter()
            .map(|v| -v)
            .chain(self.rows.lower().iter().zip(&p.g).map(|(b, v)| b - v))
            .collect();

        let h = (0..n).map(|i| (i, i, metric.at(i)));
        let (s, y) = crate::banded::solve(a, h, &rhs, || self.stopped().is_some())?;
        let at = a.transpose();

        for (i, &v) in s.iter().enumerate() {
            let price = metric.at(i) * v;

            if v < self.vars.lower()[i] - p.x[i]
                || v > self.vars.upper()[i] - p.x[i]
                || !backward_stable(&at, i, &y, price + g[i])
            {
                return None;
            }
        }
        for (i, &r) in rhs[n..].iter().enumerate() {
            if !backward_stable(a, i, &s, r) {
                return None;
            }
        }

        Some((s, y))
    }

    fn project_rows(
        &self,
        p: &Point,
        g: &[f64],
        a: &Csr<f64>,
        metric: &Metric,
    ) -> Option<(Vec<f64>, Vec<f64>)> {
        let n = p.x.len();
        let m = p.g.len();
        let beta = metric.beta;
        let at = a.transpose();
        // D = sqrt(beta / H). Project using A D, but keep the step,
        // multipliers and all checks in the original coordinates.
        let scale: Vec<_> = metric.diagonal.iter().map(|d| (beta / d).sqrt()).collect();
        let scaled = (!scale.is_empty()).then(|| {
            let mut matrix = a.clone();
            matrix.scale(&vec![1.; m], &scale);
            let transpose = matrix.transpose();
            (matrix, transpose)
        });
        let (matrix, transpose) = scaled.as_ref().map_or((a, &at), |(a, at)| (a, at));
        let row = |i: usize| (self.rows.lower()[i] - p.g[i], self.rows.upper()[i] - p.g[i]);
        let var = |j: usize| (self.vars.lower()[j] - p.x[j], self.vars.upper()[j] - p.x[j]);
        let equal = |(l, u)| (l == u).then_some(l);
        let mut faces: Vec<_> = (0..m).map(row).map(equal).collect();
        let mut fixed: Vec<_> = (0..n).map(var).map(equal).collect();

        let mut s = vec![0.; n];

        let mut y = vec![0.; m];

        // Change many faces together. If the set cycles, becomes singular
        // or fails the residual check, the ordinary sparse QP takes over.
        for _ in 0..20 {
            if self.stopped().is_some() {
                return None;
            }

            for (j, v) in s.iter_mut().enumerate() {
                *v = fixed[j].unwrap_or(-g[j] / metric.at(j));
            }

            y.fill(0.);

            if faces.iter().any(Option::is_some) {
                let factor = Band::factor(transpose, &fixed, &faces);

                let mut rhs = vec![0.; m];

                // Correct the projection once in the original coordinates.
                for _ in 0..2 {
                    for (i, t) in faces.iter().enumerate() {
                        rhs[i] = t.map_or(0., |b| b - a.row_dot(i, &s));
                    }

                    if let Some(band) = &factor {
                        band.solve(&mut rhs);
                    } else if super::norm(&rhs) > 1e-13 {
                        conjugate_gradient(matrix, transpose, &fixed, &faces, &mut rhs, || {
                            self.stopped().is_some()
                        })?;
                    } else {
                        break;
                    }

                    for (i, v) in y.iter_mut().enumerate() {
                        *v += beta * rhs[i];
                    }

                    for (j, v) in s.iter_mut().enumerate() {
                        if fixed[j].is_none() {
                            *v += scale.get(j).copied().unwrap_or(1.) * transpose.row_dot(j, &rhs);
                        }
                    }
                }
            }

            if !s.iter().chain(&y).all(|v| v.is_finite()) {
                return None;
            }

            let mut changed = false;

            for (i, face) in faces.iter_mut().enumerate() {
                let (lo, hi) = row(i);
                let value = a.row_dot(i, &s);

                if !value.is_finite() {
                    return None;
                }

                if let Some(b) = *face {
                    if (value - b).abs() > 1e-10 * (1. + b.abs()) {
                        return None;
                    }

                    if lo != hi && ((b == lo && y[i] < 0.) || (b == hi && y[i] > 0.)) {
                        *face = None;
                        changed = true;
                    }
                } else if value < lo || value > hi {
                    *face = Some(value.clamp(lo, hi));
                    changed = true;
                }
            }

            if changed {
                continue;
            }

            for (j, lock) in fixed.iter_mut().enumerate() {
                let (lo, hi) = var(j);
                let price = g[j] + metric.at(j) * s[j] - at.row_dot(j, &y);

                if !price.is_finite() {
                    return None;
                }

                if let Some(b) = *lock {
                    if lo != hi && ((b == lo && price < 0.) || (b == hi && price > 0.)) {
                        *lock = None;
                        changed = true;
                    }
                } else if s[j] < lo || s[j] > hi {
                    *lock = Some(s[j].clamp(lo, hi));
                    changed = true;
                } else if price.abs() > 1e-9 * (1. + g[j].abs() + (metric.at(j) * s[j]).abs()) {
                    return None;
                }
            }

            if !changed {
                return Some((s, y));
            }
        }
        None
    }
}
