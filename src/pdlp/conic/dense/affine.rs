//! Dualize min cᵀx subject to Gx + h ∈ K into the standard form
//! min hᵀz subject to Gᵀz = c, z ∈ K. The equality price is -x since
//! the dual slack is h - G(-x). K contains one ray per finite bound
//! and one Lorentz cone per affine block.

use super::{
    Block, Instant, MAX_ENTRIES, MAX_ROWS, Mat, Point, Problem, Settings, System, exhausted, newton,
};
use crate::Bounds;

fn sides(bounds: &Bounds) -> impl Iterator<Item = (usize, f64, f64)> + '_ {
    bounds
        .lower()
        .iter()
        .zip(bounds.upper())
        .enumerate()
        .flat_map(|(i, (&lo, &hi))| [(i, 1., -lo), (i, -1., hi)])
        .filter(|&(_, _, offset)| offset.is_finite())
}

pub(in crate::pdlp) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let m = p.num_vars();

    // Bound the vectors and per-block work too, even for one variable.
    if !(1..=MAX_ROWS).contains(&m)
        || p.num_rows() > 16_384
        || p.quadratic().is_some()
        || p.cones().is_empty()
        || exhausted(settings, start, *used)
    {
        return None;
    }

    let n = sides(p.var_bounds()).count()
        + sides(p.row_bounds()).count()
        + p.cones().iter().map(|c| c.rows().len()).sum::<usize>();

    if n < m || n > MAX_ENTRIES / m {
        return None;
    }

    let mut at = Mat::zeros(n, m);
    let mut blocks = Vec::new();
    let mut cost = Vec::with_capacity(n);
    let mut rows = Vec::new();

    for (j, sign, offset) in sides(p.var_bounds()) {
        let k = cost.len();
        at[(k, j)] = sign;
        cost.push(offset);
        blocks.push(Block {
            cols: k..k + 1,
            eta: 1.,
        });
    }

    // Only constraint prices are exported. Variable prices are implicit
    // in the original reduced costs.
    let first = cost.len();

    for (i, sign, offset) in sides(p.row_bounds()) {
        let k = cost.len();

        rows.push((i, sign));
        cost.push(offset);
        blocks.push(Block {
            cols: k..k + 1,
            eta: 1.,
        });
    }

    for cone in p.cones() {
        let k = cost.len();
        cost.extend_from_slice(cone.offset());
        rows.extend(cone.rows().map(|i| (i, 1.)));
        blocks.push(Block {
            cols: k..cost.len(),
            eta: 1.,
        });
    }
    for (k, &(i, sign)) in rows.iter().enumerate() {
        let (cols, vals) = p.constraints().row(i);

        for (&j, &a) in cols.iter().zip(vals) {
            at[(first + k, j as usize)] = sign * a;
        }
    }

    // One scale per block preserves the Lorentz cone, including offsets.
    let mut scales = vec![1.; n];

    for block in &blocks {
        let mut largest = 0_f64;

        for k in block.cols.clone() {
            largest = largest.max(cost[k].abs());

            for j in 0..m {
                largest = largest.max(at[(k, j)].abs());
            }
        }
        if largest > 0. {
            for k in block.cols.clone() {
                scales[k] = largest;
                cost[k] /= largest;
            }
        }
    }

    let mut bounds = Vec::with_capacity(m);
    let mut columns = Vec::with_capacity(m);

    for (j, c) in p.objective().iter().enumerate() {
        let col = at.col_as_slice_mut(j);
        let mut largest = 0_f64;

        for (v, scale) in col.iter_mut().zip(&scales) {
            *v /= scale;
            largest = largest.max(v.abs());
        }

        let rhs = p.sense().sign() * c / largest;

        if !rhs.is_finite() {
            return None;
        }
        bounds.push(rhs);
        columns.push(largest);

        for v in col {
            *v /= largest;
        }
    }

    let system = System {
        at,
        blocks,
        links: Vec::new(),
        cost,
        bounds: &bounds,
    };

    newton(system, p, settings, start, used, |z, prices, _, point| {
        for ((x, price), scale) in point.x.iter_mut().zip(prices).zip(&columns) {
            *x = -price / scale;
        }

        point.y.fill(0.);

        for (k, &(i, sign)) in rows.iter().enumerate() {
            point.y[i] += sign * z[first + k] / scales[first + k];
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Csr, SecondOrderCone};
    use std::time::Duration;

    #[test]
    fn inconsistent_cone_and_bound_never_return_a_candidate() {
        // (1, x, x) in Q conflicts with x >= 1.
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(3, 1, [(1, 0, 1.), (2, 0, 1.)]).unwrap(),
            Bounds::free(3),
            Bounds::at_least(vec![1.]).unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(0, vec![1., 0., 0.]).unwrap()])
        .unwrap();

        let mut settings = Settings {
            iteration_limit: 64,
            ..Settings::default()
        };

        let mut used = 0;
        assert!(solve(&p, &settings, Instant::now(), &mut used).is_none());
        assert!((1..=32).contains(&used));

        settings.time_limit = Some(Duration::ZERO);
        used = 0;
        assert!(solve(&p, &settings, Instant::now(), &mut used).is_none());
        assert_eq!(used, 0);
    }
}
