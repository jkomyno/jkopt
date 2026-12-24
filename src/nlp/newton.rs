//! Dense row projections and matrix-free truncated Newton directions.

use super::sparse::Band;
use super::{Csr, Derivatives, Model, Point, dot, norm};

// A = L Q, with orthonormal rows in Q. Avoid forming A Aᵀ, especially
// when successive rows have almost the same direction.
struct Basis<'a> {
    q: Vec<Vec<f64>>,
    l: Vec<f64>,
    rows: &'a [usize],
    total: usize,
}

// Several independent accumulators keep long row products vectorizable.
fn inner(a: &[f64], b: &[f64]) -> f64 {
    let (a, t) = a.as_chunks::<8>();
    let (b, u) = b.as_chunks::<8>();
    let mut sums = [0.; 8];

    for (x, y) in a.iter().zip(b) {
        for i in 0..8 {
            sums[i] += x[i] * y[i];
        }
    }
    sums.iter().sum::<f64>() + dot(t, u)
}

fn add(x: &mut [f64], a: f64, y: &[f64]) {
    for (x, y) in x.iter_mut().zip(y) {
        *x += a * y;
    }
}

impl<'a> Basis<'a> {
    fn factor(
        a: &Csr<f64>,
        rows: &'a [usize],
        fixed: &[(usize, f64)],
        stop: impl Fn() -> bool,
    ) -> Option<Self> {
        let (m, n) = (rows.len(), a.ncols());

        // Cap dense row storage (32 MB for Q) and the quadratic work
        // in the number of active rows. Large systems stay sparse.
        if m > n
            || m.saturating_mul(n) > 4_000_000
            || m.saturating_mul(m).saturating_mul(n) > 1_100_000_000
        {
            return None;
        }
        let mut l = vec![0.; m * m];
        let mut q: Vec<Vec<f64>> = Vec::with_capacity(m);

        for (i, &index) in rows.iter().enumerate() {
            if stop() {
                return None;
            }

            let mut v = vec![0.; n];
            let (cols, values) = a.row(index);
            let scale = norm(values);

            for (&j, &value) in cols.iter().zip(values) {
                v[j as usize] = value;
            }
            // The orthogonal projection must preserve fixed coordinates.
            for &(j, _) in fixed {
                v[j] = 0.;
            }
            for _ in 0..2 {
                for (j, u) in q.iter().enumerate() {
                    let t = inner(u, &v);
                    l[i * m + j] += t;
                    add(&mut v, -t, u);
                }
            }
            let length = inner(&v, &v).sqrt();

            if !length.is_finite() || length <= 1e-12 * scale {
                return None;
            }

            for t in &mut v {
                *t /= length;
            }

            l[i * m + i] = length;
            q.push(v);
        }

        Some(Self {
            q,
            l,
            rows,
            total: a.nrows(),
        })
    }

    fn project(&self, x: &mut [f64]) {
        for q in &self.q {
            add(x, -inner(q, x), q);
        }
    }

    fn correct(&self, a: &Csr<f64>, b: &[f64], x: &mut [f64]) {
        let m = self.q.len();

        for (i, q) in self.q.iter().enumerate() {
            let row = self.rows[i];
            let mut r = a.row_product(row, x);
            r.accumulate(-1., b[row]);
            // Earlier rows have already updated x, so this is forward
            // substitution on the residual in the original coordinates.
            add(x, -r.value() / self.l[i * m + i], q);
        }
    }

    fn prices(&self, g: &[f64]) -> Vec<f64> {
        let mut y: Vec<_> = self.q.iter().map(|q| inner(q, g)).collect();
        let m = y.len();

        for j in (0..m).rev() {
            let v = y[j] / self.l[j * m + j];
            y[j] = v;
            add(&mut y[..j], -v, &self.l[j * m..j * m + j]);
        }

        let mut result = vec![0.; self.total];

        for (&i, v) in self.rows.iter().zip(y) {
            result[i] = v;
        }
        result
    }
}

pub(super) fn local_rows(a: &Csr<f64>) -> bool {
    a.nrows() > 64 && a.nnz() <= a.ncols().saturating_mul(16)
}

// A projected Newton solve reuses one factorization for many products.
// Keep storage linear when a long sequence of rows shares local variables.
enum Projection<'a> {
    Dense(&'a Csr<f64>, Basis<'a>),
    Local {
        factor: Band,
        a: &'a Csr<f64>,
        rows: &'a [usize],
        fixed: Vec<Option<f64>>,
    },
}

impl<'a> Projection<'a> {
    fn factor(
        a: &'a Csr<f64>,
        rows: &'a [usize],
        fixed: &[(usize, f64)],
        stop: impl Fn() -> bool,
    ) -> Option<Self> {
        if stop() {
            return None;
        }

        if rows.len() > 64 && local_rows(a) {
            let mut active = vec![None; a.nrows()];

            let mut mask = vec![None; a.ncols()];

            for &i in rows {
                active[i] = Some(0.);
            }

            for &(j, v) in fixed {
                mask[j] = Some(v);
            }
            if let Some(factor) = Band::factor(&a.transpose(), &mask, &active) {
                return Some(Self::Local {
                    factor,
                    a,
                    rows,
                    fixed: mask,
                });
            }
        }
        if rows.len() > 256 {
            return None;
        }

        Basis::factor(a, rows, fixed, stop).map(|q| Self::Dense(a, q))
    }

    fn prices(&self, g: &[f64]) -> Vec<f64> {
        match self {
            Self::Dense(_, q) => q.prices(g),
            Self::Local {
                factor,
                a,
                rows,
                fixed,
            } => {
                let mut y = vec![0.; a.nrows()];

                for &i in *rows {
                    let (cols, vals) = a.row(i);
                    y[i] = cols
                        .iter()
                        .zip(vals)
                        .filter(|(j, _)| fixed[**j as usize].is_none())
                        .map(|(&j, v)| v * g[j as usize])
                        .sum();
                }

                factor.solve(&mut y);
                y
            }
        }
    }

    // Subtract A_freeᵀ (A_free A_freeᵀ)⁻¹ (Ax - b). For a tangent
    // direction b is zero and fixed entries of x are already zero.
    fn apply(&self, x: &mut [f64], rhs: Option<&[f64]>) {
        match self {
            Self::Dense(a, q) => {
                if let Some(b) = rhs {
                    q.correct(a, b, x);
                } else {
                    q.project(x);
                }
            }
            Self::Local {
                factor,
                rows,
                fixed,
                a,
            } => {
                let mut y = vec![0.; a.nrows()];

                for &i in *rows {
                    y[i] = if let Some(b) = rhs {
                        a.row_product(i, x).value() - b[i]
                    } else {
                        a.row_dot(i, x)
                    };
                }
                factor.solve(&mut y);

                for &i in *rows {
                    let (cols, vals) = a.row(i);

                    for (&j, &v) in cols.iter().zip(vals) {
                        if fixed[j as usize].is_none() {
                            x[j as usize] -= v * y[i];
                        }
                    }
                }
            }
        }
    }
}

impl Model<'_> {
    pub(super) fn dense_rows(
        &self,
        p: &Point,
        g: &[f64],
        a: &Csr<f64>,
        metric: &super::sparse::Metric,
    ) -> Option<(Vec<f64>, Vec<f64>)> {
        let (m, n) = (a.nrows(), g.len());

        // Keep short systems on the existing banded path.
        if m > n
            || !(18..=1024).contains(&m)
            || a.nnz() < n.saturating_mul(m) / 8
            || self.rows.lower() != self.rows.upper()
        {
            return None;
        }

        let rows: Vec<_> = (0..m).collect();
        let basis = Basis::factor(a, &rows, &[], || self.stopped().is_some())?;
        let rhs: Vec<_> = self
            .rows
            .lower()
            .iter()
            .zip(&p.g)
            .map(|(b, v)| b - v)
            .collect();

        // In a rectangular system, start at the unconstrained minimum.
        // Orthogonal corrections preserve its tangent component.
        let mut s = if m == n {
            vec![0.; n]
        } else {
            g.iter()
                .enumerate()
                .map(|(i, g)| -g / metric.at(i))
                .collect()
        };
        basis.correct(a, &rhs, &mut s);
        basis.correct(a, &rhs, &mut s);

        if !rhs
            .iter()
            .enumerate()
            .all(|(i, &r)| super::sparse::backward_stable(a, i, &s, r))
        {
            return None;
        }

        let mut grad = Vec::with_capacity(n);

        for (i, &v) in s.iter().enumerate() {
            if !v.is_finite()
                || v < self.vars.lower()[i] - p.x[i]
                || v > self.vars.upper()[i] - p.x[i]
            {
                return None;
            }
            grad.push(metric.at(i) * v + g[i]);
        }
        let mut y = basis.prices(&grad);
        let at = a.transpose();
        let residual: Vec<_> = grad
            .iter()
            .enumerate()
            .map(|(i, v)| v - at.row_product(i, &y).value())
            .collect();
        add(&mut y, 1., &basis.prices(&residual));

        if !grad
            .iter()
            .enumerate()
            .all(|(i, &r)| super::sparse::backward_stable(&at, i, &y, r))
        {
            return None;
        }

        Some((s, y))
    }

    // Difference gradients of a single Lagrangian, keeping the multipliers
    // fixed. Invalid probes discard this trial, never the accepted iterate.
    fn product(&self, p: &Point, y: &[f64], v: &[f64]) -> Option<Vec<f64>> {
        // Preserve the usual norm-scaled probe on balanced models,
        // but limit each perturbation to a few relative probe radii.
        // A large fixed coordinate should not drive the difference.
        let (size, relative) = v.iter().zip(&p.x).fold((0_f64, 0_f64), |(s, r), (v, x)| {
            (s.max(v.abs()), r.max(v.abs() / (1. + x.abs())))
        });

        let unit = f64::EPSILON.cbrt();
        let h = (unit * (1. + norm(&p.x)) / size).min(4. * unit / relative);

        if !h.is_normal() || h <= 0. {
            return None;
        }

        let probe = |alpha: f64| {
            if self.stopped().is_some() {
                return None;
            }

            let mut x = p.x.clone();

            for (i, value) in x.iter_mut().enumerate() {
                if v[i] == 0. {
                    continue;
                }
                let (l, u) = (self.vars.lower()[i], self.vars.upper()[i]);
                // Shift the center inward if a symmetric interval
                // about the current point would cross a bound.
                let margin = h * v[i].abs();

                if !margin.is_finite() || l + margin > u - margin {
                    return None;
                }

                *value = (value.clamp(l + margin, u - margin) + alpha * v[i]).clamp(l, u);
            }
            let q = self.evaluate(x)?;

            if self.stopped().is_some() {
                return None;
            }

            // Accumulate Jᵀy directly. Products only need the gradient,
            // so there is no need to build a CSR matrix per probe.
            let mut grad = vec![f64::NAN; v.len()];
            let mut entries = Vec::new();
            self.nlp.derivatives(&q.x, &mut grad, &mut entries);

            if self.stopped().is_some() {
                return None;
            }

            for (i, j, a) in entries {
                *grad.get_mut(j)? -= a * y.get(i)?;
            }

            grad.iter().all(|v| v.is_finite()).then_some(grad)
        };
        let mut plus = probe(h)?;
        let minus = probe(-h)?;
        let inv = 0.5 / h;

        for (a, b) in plus.iter_mut().zip(minus) {
            *a = (*a - b) * inv;
        }

        Some(plus)
    }

    pub(super) fn newton_step(&self, p: &Point, d: &Derivatives) -> Option<(Vec<f64>, Vec<f64>)> {
        let n = p.x.len();
        let m = p.g.len();

        if m >= n || (m > 256 && !local_rows(&d.jacobian)) {
            return None;
        }

        let mut faces: Vec<_> = (0..m)
            .map(|i| {
                let (lo, hi) = (self.rows.lower()[i] - p.g[i], self.rows.upper()[i] - p.g[i]);

                if lo == hi || lo > 0. {
                    Some(lo)
                } else if hi < 0. {
                    Some(hi)
                } else {
                    None
                }
            })
            .collect();

        // Add violated sides and release rows with a wrong-sign
        // multiplier. Return to sparse SQP if the set keeps changing.
        for _ in 0..=m.min(3) {
            let rows: Vec<_> = faces
                .iter()
                .enumerate()
                .filter_map(|(i, f)| f.map(|_| i))
                .collect();

            let rhs: Vec<_> = faces.iter().map(|f| f.unwrap_or(0.)).collect();
            let (step, y) = self.tangent_step(p, d, &rows, &rhs)?;
            let mut changed = false;

            for (i, face) in faces.iter_mut().enumerate() {
                let (lo, hi) = (self.rows.lower()[i] - p.g[i], self.rows.upper()[i] - p.g[i]);
                let value = d.jacobian.row_product(i, &step).value();

                if !value.is_finite() {
                    return None;
                }

                if let Some(b) = *face {
                    if !super::sparse::backward_stable(&d.jacobian, i, &step, b) {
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

            if !changed {
                return Some((step, y));
            }
        }
        None
    }

    fn tangent_step(
        &self,
        p: &Point,
        d: &Derivatives,
        rows: &[usize],
        rhs: &[f64],
    ) -> Option<(Vec<f64>, Vec<f64>)> {
        let n = p.x.len();
        let m = p.g.len();
        let mut fixed = Vec::new();

        for (i, &x) in p.x.iter().enumerate() {
            if x == self.vars.lower()[i] || x == self.vars.upper()[i] {
                fixed.push((i, 0.));
            }
        }

        // Solve again on the predicted face. The gradient of the local
        // quadratic can release a coordinate after its neighbors move.
        for pass in 0..=2 {
            let basis = Projection::factor(&d.jacobian, rows, &fixed, || self.stopped().is_some())?;
            let y = basis.prices(&d.gradient);
            let project = |x: &mut [f64]| {
                for &(i, _) in &fixed {
                    x[i] = 0.;
                }
                basis.apply(x, None);
            };

            let mut step = vec![0.; n];

            for &(i, v) in &fixed {
                step[i] = v;
            }

            basis.apply(&mut step, Some(rhs));

            let mut grad = d.gradient.clone();
            self.truncated_cg(p, &y, &mut step, &mut grad, project)?;

            basis.apply(&mut step, Some(rhs));
            let prices = basis.prices(&grad);

            if !fixed.is_empty() {
                // Use the reduced gradient for deciding which bound
                // multipliers have the wrong sign on this face.
                for &row in rows {
                    let (cols, vals) = d.jacobian.row(row);

                    for (&j, &a) in cols.iter().zip(vals) {
                        grad[j as usize] -= prices[row] * a;
                    }
                }
            }

            let mut active = Vec::new();

            for (i, s) in step.iter_mut().enumerate() {
                let (lo, hi) = (self.vars.lower()[i] - p.x[i], self.vars.upper()[i] - p.x[i]);

                if *s < lo || *s > hi || (*s == lo && grad[i] >= 0.) || (*s == hi && grad[i] <= 0.)
                {
                    *s = s.clamp(lo, hi);
                    active.push((i, *s));
                }
            }

            if pass < 2 && active != fixed {
                fixed = active;
                continue;
            }

            if m == 0 && inner(&step, &d.gradient) >= 0. {
                return None;
            }

            if !step.iter().chain(&prices).all(|v| v.is_finite()) || self.stopped().is_some() {
                return None;
            }

            return Some((step, prices));
        }
        None
    }

    // Minimize the quadratic on the tangent space. Keep the partial
    // direction at nonpositive curvature and let the line search test it.
    fn truncated_cg(
        &self,
        p: &Point,
        y: &[f64],
        step: &mut [f64],
        grad: &mut [f64],
        project: impl Fn(&mut [f64]),
    ) -> Option<()> {
        if norm(step) > 0. {
            add(grad, 1., &self.product(p, y, step)?);
        }

        let mut r: Vec<_> = grad.iter().map(|g| -g).collect();
        project(&mut r);
        let mut direction = r.clone();
        let mut rr = inner(&r, &r);
        let tol = (0.05 * self.settings.tolerance).max(norm(&r) * 1e-5);

        for _ in 0..step.len().min(320) {
            if norm(&r) <= tol {
                break;
            }

            let mut hd = self.product(p, y, &direction)?;
            let curvature = inner(&direction, &hd);

            if !curvature.is_normal() || curvature <= 0. {
                break;
            }
            let alpha = rr / curvature;

            if !alpha.is_finite() {
                return None;
            }
            add(step, alpha, &direction);
            add(grad, alpha, &hd);
            project(&mut hd);
            add(&mut r, -alpha, &hd);
            let next = inner(&r, &r);

            if !next.is_finite() {
                return None;
            }

            for (v, w) in direction.iter_mut().zip(&r) {
                *v = w + (next / rr) * *v;
            }

            rr = next;
        }
        Some(())
    }
}
