//! Spectral SQP for larger models. For B = beta I the QP is a projection
//! of -g/beta. Eliminate fixed coordinates and solve the active rows in
//! the dual. A narrow row graph permits a band factor with bounded storage.

use super::{Csr, Model, Point, dot};

pub(super) fn curvature(step: &[f64], change: &[f64], previous: f64) -> f64 {
    let sy = dot(step, change);
    let ss = dot(step, step);
    let estimate = sy / ss;

    if estimate.is_finite() && estimate > 0. {
        estimate.clamp(1e-8, 1e8)
    } else {
        previous
    }
}

// Lower triangle of A_free A_freeᵀ. Slot zero is the diagonal,
// slot k the entry k columns to its left. Inactive rows use identity.
struct Band {
    width: usize,
    data: Vec<f64>,
}

impl Band {
    fn factor(at: &Csr<f64>, fixed: &[Option<f64>], faces: &[Option<f64>]) -> Option<Self> {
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

    fn solve(&self, rhs: &mut [f64]) {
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

impl Model<'_> {
    pub(super) fn sparse_step(
        &self,
        p: &Point,
        g: &[f64],
        a: &Csr<f64>,
        beta: f64,
    ) -> Option<(Vec<f64>, Vec<f64>)> {
        let n = p.x.len();
        let m = p.g.len();
        let at = a.transpose();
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
                *v = fixed[j].unwrap_or(-g[j] / beta);
            }

            y.fill(0.);

            if faces.iter().any(Option::is_some) {
                let factor = Band::factor(&at, &fixed, &faces);

                let mut rhs = vec![0.; m];

                // Correct the projection once in the original coordinates.
                for _ in 0..2 {
                    for (i, t) in faces.iter().enumerate() {
                        rhs[i] = t.map_or(0., |b| b - a.row_dot(i, &s));
                    }

                    if let Some(band) = &factor {
                        band.solve(&mut rhs);
                    } else if super::norm(&rhs) > 1e-13 {
                        conjugate_gradient(a, &at, &fixed, &faces, &mut rhs, || {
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
                            *v += at.row_dot(j, &rhs);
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
                let price = g[j] + beta * s[j] - at.row_dot(j, &y);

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
                } else if price.abs() > 1e-9 * (1. + g[j].abs() + (beta * s[j]).abs()) {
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
