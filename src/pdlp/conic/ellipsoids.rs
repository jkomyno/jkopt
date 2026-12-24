//! Linear objectives over disjoint diagonal ellipsoids with box bounds.

use super::super::{Instant, Point, Problem, Settings};
use super::exhausted;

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
