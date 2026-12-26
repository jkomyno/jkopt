//! Ellipsoid separation and linear objectives over independent diagonal ellipsoids.

use super::super::{Instant, Point, Problem, Settings, rounding, socp_certificate};
use super::{cone_norm, exhausted, project_cone};
use crate::{Certificate, Csr};

// Hough and Vavasis, (3). Each variable block (weight, displacement)
// lies in an identity Lorentz cone. The two simplex rows select the heads
// of the left and right collections. The remaining equalities equate
// their points in the convex hulls.
struct Separation<'a> {
    matrix: &'a Csr<f64>,
    rhs: &'a [f64],
    sides: Vec<usize>,
    width: usize,
    lipschitz: f64,
}

impl<'a> Separation<'a> {
    fn recognize(p: &'a Problem) -> Option<Self> {
        let cones = p.cones();
        let width = cones.first()?.rows().len();
        let m = width + 1;

        if cones.len() < 2
            || m.checked_add(p.num_vars())? != p.num_rows()
            || width.checked_mul(cones.len())? != p.num_vars()
            || p.quadratic().is_some()
            || p.objective().iter().any(|&v| v != 0.)
        {
            return None;
        }

        let rhs = &p.row_bounds().lower()[..m];
        let matrix = p.constraints();

        if rhs != &p.row_bounds().upper()[..m]
            || rhs[..2] != [1., 1.]
            || rhs[2..].iter().any(|&v| v != 0.)
        {
            return None;
        }

        for (i, cone) in cones.iter().enumerate() {
            if cone.rows().start != m + width * i
                || cone.rows().len() != width
                || cone.offset().iter().any(|&b| b != 0.)
            {
                return None;
            }

            for row in cone.rows() {
                let (&[j], &[1.]) = matrix.row(row) else {
                    return None;
                };

                if j as usize != row - m {
                    return None;
                }
            }
        }

        let mut sides = vec![None; cones.len()];

        for side in 0..2 {
            let (cols, values) = matrix.row(side);

            if cols.is_empty() {
                return None;
            }

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;

                if a != 1. || !j.is_multiple_of(width) || sides[j / width].replace(side).is_some() {
                    return None;
                }
            }
        }

        // The squared Frobenius norm bounds ‖A‖² without a power iteration.
        // A contains only the equalities. Cone rows enter the projection.
        let mut lipschitz = 0.;

        for i in 0..m {
            for &a in matrix.row(i).1 {
                lipschitz = rounding::sum(lipschitz, rounding::product(a, a).1).1;
            }
        }

        if !lipschitz.is_normal() {
            return None;
        }

        Some(Self {
            matrix,
            rhs,
            sides: sides.into_iter().collect::<Option<_>>()?,
            width,
            lipschitz,
        })
    }

    fn transpose_product(&self, first: usize, input: &[f64], out: &mut [f64]) {
        out.fill(0.);

        for (i, &v) in input.iter().enumerate().skip(first) {
            let (cols, values) = self.matrix.row(i);

            for (&j, &a) in cols.iter().zip(values) {
                out[j as usize] += a * v;
            }
        }
    }

    fn witness(&self, p: &Problem, average: &[f64], work: &mut [f64]) -> Option<Certificate> {
        // For v = (s,t,w) test the separating hyperplane at (t-s)/2.
        // The right collection already has negated centers in A.
        let midpoint = (-average[0]).midpoint(average[1]);
        self.transpose_product(2, average, work);

        let mut limits = [f64::INFINITY; 2];

        for (block, &side) in work.chunks_exact(self.width).zip(&self.sides) {
            let limit = -block[0] - cone_norm(block[1..].iter().copied());

            if !limit.is_finite() {
                return None;
            }
            limits[side] = limits[side].min(limit);
        }

        if !(-limits[0] < midpoint && midpoint < limits[1]) {
            return None;
        }

        // Move both support prices inward by a quarter of the gap. A shared
        // binary grid can preserve exact cancellation on free columns.
        let inset = 0.5 * limits[0].midpoint(limits[1]);
        let mut v = average.to_vec();
        v[0] = limits[0] - inset;
        v[1] = limits[1] - inset;
        let scale = v.iter().fold(0_f64, |m, a| m.max(a.abs()));

        if !scale.is_normal() {
            return None;
        }

        let mut y = vec![0.; p.num_rows()];

        for bits in [30, 22, 14] {
            let grid = f64::from(1 << bits);
            let (prices, cones) = y.split_at_mut(v.len());

            for (price, &value) in prices.iter_mut().zip(&v) {
                *price = ((value / scale) * grid).round() / grid;
            }

            self.transpose_product(0, prices, cones);

            for value in cones {
                *value = -*value;
            }

            if socp_certificate::separates(p, &y) {
                return Some(Certificate::Infeasible { y });
            }
        }

        None
    }
}

// Hough and Vavasis, section 6. The weighted average uses residuals
// at the extrapolated points, including the initial residual b.
pub(in crate::pdlp) fn separate(
    problem: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Certificate> {
    if exhausted(settings, start, *used) {
        return None;
    }

    let task = Separation::recognize(problem)?;

    if exhausted(settings, start, *used) {
        return None;
    }

    let mut x = vec![0.; problem.num_vars()];
    let mut y = x.clone();
    let mut work = x.clone();
    let mut residual = task.rhs.to_vec();
    let mut average = residual.clone();
    let mut theta = 1_f64;

    // Intersecting hulls have no separator. Keep the same absolute trial
    // cap as conic assignment when the caller leaves the limit unset.
    const MAX_STEPS: u32 = 4096;
    let resolution = settings.tolerance.max(1. / f64::from(MAX_STEPS));

    for _ in 0..MAX_STEPS {
        if exhausted(settings, start, *used) {
            return None;
        }

        *used += 1;
        settings.report(*used);

        task.transpose_product(0, &residual, &mut work);

        for (v, &a) in work.iter_mut().zip(&y) {
            *v = a + *v / task.lipschitz;
        }
        for block in work.chunks_exact_mut(task.width) {
            project_cone(block);
        }

        let next = 0.5 + theta.hypot(0.5);
        let momentum = (theta - 1.) / next;
        theta = next;

        for ((a, &new), &old) in y.iter_mut().zip(&work).zip(&x) {
            *a = new + momentum * (new - old);
        }
        core::mem::swap(&mut x, &mut work);

        for (i, (r, v)) in residual.iter_mut().zip(&mut average).enumerate() {
            *r = task.rhs[i] - task.matrix.row_dot(i, &y);
            *v += (*r - *v) / theta;

            if !v.is_finite() {
                return None;
            }
        }

        if let Some(proof) = task.witness(problem, &average, &mut work) {
            return (!settings.expired(start)).then_some(proof);
        }

        // A projected iterate bounds the minimum displacement by ‖b − Ax‖.
        // For this O(1/δ) search use 1/MAX_STEPS as a heuristic cutoff.
        // Only the fallback can decide feasibility, even below that cutoff.
        if residual.iter().all(|r| r.abs() <= resolution)
            && cone_norm(
                task.rhs
                    .iter()
                    .enumerate()
                    .map(|(i, b)| b - task.matrix.row_dot(i, &x)),
            ) <= resolution
        {
            return None;
        }
    }

    None
}

// A fixed cone head and one private variable per tail coordinate give
// a diagonal ellipsoid. In z = Ax + b coordinates minimize -dᵀz over
// a ball intersected with intervals containing zero. Removing an axis
// that reaches its cap can only increase the common step on the others.
pub(in crate::pdlp) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    struct Axis {
        row: usize,
        col: usize,
        a: f64,
        b: f64,
        direction: f64,
        bound: f64,
        cap: f64,
    }

    let a = p.constraints();

    if p.num_rows() - p.cones().len() != p.num_vars()
        || a.nnz() != p.num_vars()
        || !a.row(p.cones().first()?.rows().start).0.is_empty()
        || exhausted(settings, start, *used)
    {
        return None;
    }
    let mut seen = vec![false; p.num_vars()];
    let mut point = Point::zero(p);
    let mut axes = Vec::new();
    let mut clipped = Vec::new();
    let vars = p.var_bounds();
    let mut next = 0;
    let base = *used;

    for cone in p.cones() {
        let rows = cone.rows();
        let head = rows.start;
        let radius = cone.offset()[0];

        if head != next
            || !a.row(head).0.is_empty()
            || radius <= 0.
            || exhausted(settings, start, *used)
        {
            return None;
        }
        next = rows.end;
        axes.clear();
        clipped.clear();

        for (row, &b) in rows.zip(cone.offset()).skip(1) {
            let (&[col], &[v]) = a.row(row) else {
                return None;
            };
            let col = col as usize;

            if core::mem::replace(&mut seen[col], true) {
                return None;
            }
            let (lo, hi) = (vars.lower()[col], vars.upper()[col]);
            let center = -b / v;
            let cost = p.sense().sign() * p.objective()[col];
            let direction = -cost / v;

            if !center.is_finite() || !(lo..=hi).contains(&center) || !direction.is_finite() {
                return None;
            }
            let bound = if cost < 0. { hi } else { lo };
            let cap = v.mul_add(bound, b);
            point.x[col] = center;
            axes.push(Axis {
                row,
                col,
                a: v,
                b,
                direction,
                bound,
                cap,
            });
        }

        let mut budget = crate::scalar::Dot::default();
        budget.accumulate(1., 1.);

        // One pass covers every independent block. Bound work even if
        // successive passes remove just one coordinate at a time.
        let mut passes = 0;

        loop {
            if passes == 64 || exhausted(settings, start, *used) {
                return None;
            }
            passes += 1;

            if base + passes > *used {
                *used = base + passes;
                settings.report(*used);
            }

            let norm = super::cone_norm(axes.iter().map(|axis| axis.direction));

            if norm == 0. {
                break;
            }

            let fraction = budget.value().sqrt();

            if !norm.is_finite() || !fraction.is_normal() {
                return None;
            }
            let step = radius * fraction;
            let count = axes.len();
            axes.retain(|axis| {
                let z = step * (axis.direction / norm);

                if z.abs() <= axis.cap.abs() {
                    return true;
                }

                point.x[axis.col] = axis.bound;
                let ratio = axis.cap / radius;
                clipped.push((axis.row, ratio));
                budget.accumulate(-ratio, ratio);
                false
            });

            if count != axes.len() {
                continue;
            }

            let price = norm / fraction;
            point.y[head] = price;

            for &(row, ratio) in &clipped {
                point.y[row] = -price * ratio;
            }
            for axis in &axes {
                let z = step * (axis.direction / norm);
                let j = axis.col;
                point.x[j] = ((z - axis.b) / axis.a).clamp(vars.lower()[j], vars.upper()[j]);
                point.y[axis.row] = -axis.direction;
            }

            break;
        }
    }

    // The caller checks the original primal and dual residuals.
    (next == p.num_rows() && !exhausted(settings, start, *used)).then_some(point)
}
