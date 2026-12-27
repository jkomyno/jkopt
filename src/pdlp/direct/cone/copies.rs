//! Solve a smaller system when equalities define zero-cost variables.
//! Recover both primal and dual coordinates before checking the original KKT conditions.

mod definitions;

use super::{MAX_COEFFICIENTS, MAX_SYSTEM, Point, Problem};
use crate::{Bounds, Csr, SecondOrderCone};

#[derive(Clone, Copy)]
struct Pivot {
    row: usize,
    column: usize,
    coefficient: f64,
}

pub(super) struct Copies {
    pub(super) problem: Problem,
    pub(super) point: Point,
    mapping: Projection,
    transpose: Option<Csr<f64>>,
}

struct Projection {
    columns: Vec<usize>,
    rows: Vec<usize>,
    pivots: Vec<Pivot>,
    upper_rows: Vec<(usize, usize)>,
    cost_scale: f64,
}

impl Copies {
    pub(super) fn reduce(p: &Problem, expired: impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let m = p.num_rows();
        let a = p.constraints();
        let vars = p.var_bounds();
        let bounds = p.row_bounds();

        if p.quadratic().is_some()
            || p.cones().is_empty()
            || n.max(m) > MAX_SYSTEM
            || a.nnz() > MAX_COEFFICIENTS
        {
            return None;
        }

        // ax + by >= |ax - by| implies x,y >= 0 for positive a,b.
        // Discard only the redundant sign bounds of such rotated cones.
        let mut implied = vec![false; n];

        for cone in p.cones() {
            let first = cone.rows().start;
            let (cols, head) = a.row(first);
            let (tail_cols, tail) = a.row(first + 1);

            if cols.len() == 2
                && cols == tail_cols
                && cone.offset()[..2] == [0., 0.]
                && head[0] > 0.
                && head[1] > 0.
                && ((head[0] == tail[0] && head[1] == -tail[1])
                    || (head[0] == -tail[0] && head[1] == tail[1]))
            {
                implied[cols[0] as usize] = true;
                implied[cols[1] as usize] = true;
            }
        }

        for (j, &positive) in implied.iter().enumerate() {
            if vars.upper()[j].is_finite()
                || (vars.lower()[j].is_finite() && !(positive && vars.lower()[j] == 0.))
            {
                return None;
            }
        }

        // The two nonzeros are ordered by column. Pivot on the later
        // variable only when the affine slope has magnitude at most one.
        // This leaves an acyclic chain even if several equations qualify.
        let mut define = vec![None; n];

        for i in 0..m {
            if i.is_multiple_of(4096) && expired() {
                return None;
            }

            if bounds.lower()[i] != bounds.upper()[i] {
                continue;
            }

            if let (&[k, j], &[u, v]) = a.row(i)
                && u.abs() <= v.abs()
                && v.is_normal()
                && p.objective()[j as usize] == 0.
            {
                define[j as usize].get_or_insert((i, k as usize, u, v));
            }
        }

        let mut columns = Vec::new();
        let mut pivots = Vec::new();

        let mut removed = vec![false; m];

        let mut index = vec![0; n];

        let mut scale = vec![1_f64; n];

        let mut bias = vec![0_f64; n];

        for (j, info) in define.into_iter().enumerate() {
            if let Some((i, k, u, v)) = info {
                index[j] = index[k];
                scale[j] = -(u / v) * scale[k];
                bias[j] = (-u).mul_add(bias[k], bounds.lower()[i]) / v;

                if !scale[j].is_normal() || !bias[j].is_finite() {
                    return None;
                }

                removed[i] = true;
                pivots.push(Pivot {
                    row: i,
                    column: j,
                    coefficient: v,
                });
            } else {
                index[j] = columns.len();
                columns.push(j);
            }
        }

        if columns.is_empty()
            || pivots.is_empty()
            || columns.len() + (m - pivots.len()) > MAX_SYSTEM
        {
            return None;
        }

        let rows: Vec<_> = (0..m).filter(|&i| !removed[i]).collect();
        let index = &index;
        let scale = &scale;
        let entries = rows.iter().enumerate().flat_map(|(i, &source)| {
            let (js, vs) = a.row(source);
            js.iter().zip(vs).map(move |(&j, &v)| {
                let j = j as usize;
                (i, index[j], v * scale[j])
            })
        });

        if expired() {
            return None;
        }

        let matrix = Csr::from_triplets(rows.len(), columns.len(), entries).ok()?;
        let vars = Bounds::free(columns.len());
        let mapping = Projection {
            columns,
            rows,
            pivots,
            upper_rows: Vec::new(),
            cost_scale: 1.,
        };

        Self::project(p, mapping, matrix, vars, Some(&bias), expired)
    }

    fn project(
        p: &Problem,
        mapping: Projection,
        matrix: Csr<f64>,
        vars: Bounds,
        bias: Option<&[f64]>,
        expired: impl Fn() -> bool,
    ) -> Option<Self> {
        if expired() {
            return None;
        }

        let rows = &mapping.rows;
        let a = p.constraints();
        let bounds = p.row_bounds();
        let mut lo = Vec::with_capacity(rows.len());
        let mut hi = Vec::with_capacity(rows.len());
        let mut cones = Vec::with_capacity(p.cones().len());
        let mut cone_iter = p.cones().iter().peekable();
        let mut offset = Vec::new();

        for (index, &i) in rows.iter().enumerate() {
            if index.is_multiple_of(4096) && expired() {
                return None;
            }

            let shift = bias.map_or(0., |b| a.compensated_row_dot(i, b));

            if !shift.is_finite() {
                return None;
            }

            let shifted = |bound: f64| {
                let value = bound - shift;
                (value.is_finite() == bound.is_finite()).then_some(value)
            };

            lo.push(shifted(bounds.lower()[i])?);
            hi.push(shifted(bounds.upper()[i])?);

            if let Some(cone) = cone_iter.peek()
                && cone.rows().contains(&i)
            {
                offset.push(cone.offset()[offset.len()] + shift);

                if i + 1 == cone.rows().end {
                    cones.push(
                        SecondOrderCone::new(
                            index + 1 - offset.len(),
                            core::mem::take(&mut offset),
                        )
                        .ok()?,
                    );
                    cone_iter.next();
                }
            }
        }

        if expired() {
            return None;
        }

        let mut cost = Vec::with_capacity(mapping.columns.len());
        let scale = mapping.cost_scale * p.sense().sign();

        for (k, &j) in mapping.columns.iter().enumerate() {
            if k.is_multiple_of(4096) && expired() {
                return None;
            }

            cost.push(scale * p.objective()[j]);
        }

        let problem = Problem::minimize(cost, matrix, Bounds::new(lo, hi).ok()?, vars)
            .ok()?
            .with_cones(cones)
            .ok()?
            .with_offset(scale * p.offset())
            .ok()?;

        Some(Self {
            point: Point::zero(&problem),
            problem,
            mapping,
            transpose: None,
        })
    }

    pub(super) fn recover(&mut self, p: &Problem, point: &mut Point) {
        for (&j, &v) in self.mapping.columns.iter().zip(&self.point.x) {
            point.x[j] = v;
        }

        point.y.fill(0.);

        for (&i, &v) in self.mapping.rows.iter().zip(&self.point.y) {
            point.y[i] = v / self.mapping.cost_scale;
        }

        for &Pivot {
            row,
            column,
            coefficient,
        } in &self.mapping.pivots
        {
            point.x[column] = 0.;
            point.x[column] = (p.row_bounds().lower()[row]
                - p.constraints().compensated_row_dot(row, &point.x))
                / coefficient;
        }

        // A projected factor can exceed the fill or time budget before
        // producing a point. Only recovery needs the original columns.
        let transpose = self
            .transpose
            .get_or_insert_with(|| p.constraints().transpose());

        // Each eliminated column has zero cost and no independent bound.
        // In reverse dependency order its own price is the last unknown
        // in the stationarity equation Aᵀ y = c.
        for &Pivot {
            row,
            column,
            coefficient,
        } in self.mapping.pivots.iter().rev()
        {
            point.y[row] = -transpose.compensated_row_dot(column, &point.y) / coefficient;
        }

        // A nonnegative variable with a separate upper row retains its
        // lower price in the reduced cost. Put only its negative part
        // back on the row, once all equality prices have been restored.
        for &(i, j) in &self.mapping.upper_rows {
            let price =
                p.sense().sign() * p.objective()[j] - transpose.compensated_row_dot(j, &point.y);
            point.y[i] = price.min(0.);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Instant, Settings, kkt, solve};
    use super::*;

    fn model(shift: f64) -> Problem {
        Problem::minimize(
            vec![-1., 0., 0., 0.],
            Csr::from_triplets(
                6,
                4,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (1, 1, 1.),
                    (1, 2, -1.),
                    (2, 0, 1.),
                    (2, 3, 1.),
                    (3, 2, 1.),
                    (3, 3, 1.),
                    (4, 2, 1.),
                    (4, 3, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![
                    2.,
                    0.,
                    2.,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![2., 0., 2., f64::INFINITY, f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 0., 0.],
                vec![f64::INFINITY; 4],
            )
            .unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(3, vec![shift, 0., 1.]).unwrap()])
        .unwrap()
    }

    #[test]
    fn affine_copies_restore_the_original_prices_across_a_chain() {
        let p = model(0.);
        let mut copies = Copies::reduce(&p, || false).unwrap();
        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };

        let mut used = 0;
        copies.point = solve(
            &copies.problem,
            &settings,
            Instant::now(),
            &mut used,
            &mut None,
        )
        .unwrap();

        let mut point = Point::zero(&p);
        assert!(copies.transpose.is_none());
        copies.recover(&p, &mut point);
        let prices = point.y.clone();
        let storage = copies.transpose.as_ref().unwrap().values().as_ptr();
        point.clear();
        copies.recover(&p, &mut point);
        assert_eq!(
            copies.transpose.as_ref().unwrap().values().as_ptr(),
            storage
        );
        assert_eq!(point.y, prices);

        let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
        assert!(check.worst() <= settings.tolerance);
        assert!((point.x[0] - 1.5).abs() < 1e-7);
        assert!((point.x[2] - 0.5).abs() < 1e-7);

        for (&y, expected) in point.y.iter().zip([-0.5, 0.5, -0.5, 0.5, 0., -0.5]) {
            assert!((y - expected).abs() < 1e-5, "unexpected price {y}");
        }
    }

    #[test]
    fn shifted_cone_head_does_not_imply_nonnegative_copies() {
        assert!(Copies::reduce(&model(3.), || false).is_none());
    }

    #[test]
    fn preserve_maximization_offsets_and_independent_bounds() {
        let original = model(0.);
        let mut p = Problem::maximize(
            vec![1., 0., 0., 0.],
            original.constraints().clone(),
            original.row_bounds().clone(),
            original.var_bounds().clone(),
        )
        .unwrap()
        .with_cones(original.cones().to_vec())
        .unwrap()
        .with_offset(2.)
        .unwrap();
        assert!(Copies::reduce(&p, || true).is_none());
        let copies = Copies::reduce(&p, || false).unwrap();
        assert_eq!(copies.problem.objective(), [-1.]);
        assert_eq!(copies.problem.offset(), -2.);
        let mut upper = vec![f64::INFINITY; 4];
        upper[1] = 1.;
        let bounds = Bounds::new(p.var_bounds().lower().to_vec(), upper).unwrap();
        p.set_var_bounds(bounds).unwrap();
        assert!(Copies::reduce(&p, || false).is_none());
    }

    #[test]
    fn finite_bound_cannot_become_unbounded_after_projection() {
        // y = 1e308 - x and y >= -1e308. The shifted lower bound
        // overflows, so this projection is unavailable in f64.
        let p = Problem::minimize(
            vec![1., 0., 0.],
            Csr::from_triplets(
                5,
                3,
                [(0, 1, 1.), (0, 2, 1.), (1, 2, 1.), (2, 0, 1.), (3, 1, 1.)],
            )
            .unwrap(),
            Bounds::new(
                vec![
                    1e308,
                    -1e308,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![
                    1e308,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                ],
            )
            .unwrap(),
            Bounds::free(3),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(2, vec![0., 0., 1.]).unwrap()])
        .unwrap();

        assert!(Copies::reduce(&p, || false).is_none());
    }
}
