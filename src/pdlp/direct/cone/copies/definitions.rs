//! Condense short, homogeneous definitions before forming the cone system.
//! Restrict both the cost of expansion and the size of the reduced matrix.

use super::{Bounds, Copies, Csr, MAX_COEFFICIENTS, Pivot, Problem, Projection};
use crate::scalar::Dot;

// Cap the support of each substituted expression independently of the
// length of the chain. Every defining row has at most three predecessors.
const MAX_TERMS: usize = 8;

fn select(p: &Problem, fixed: &[bool], expired: &impl Fn() -> bool) -> Option<Vec<Option<Pivot>>> {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints();
    let vars = p.var_bounds();
    let bounds = p.row_bounds();

    let mut degree = vec![0_u8; n];

    for &j in a.col_idx() {
        let count = &mut degree[j as usize];
        *count = count.saturating_add(1);
    }

    let mut definition = vec![None; n];

    for i in 0..m {
        if i.is_multiple_of(4096) && expired() {
            return None;
        }

        if bounds.lower()[i] != 0. || bounds.upper()[i] != 0. {
            continue;
        }

        // Select a free zero-cost variable at the largest active index.
        // Every dependency is earlier and every slope has magnitude <= 1.
        let (cols, terms) = a.row(i);
        let mut active = cols.iter().zip(terms).filter(|&(&j, _)| !fixed[j as usize]);
        let Some((&j, &v)) = active.next_back() else {
            continue;
        };
        let j = j as usize;

        if definition[j].is_some()
            || degree[j] > 3
            || vars.lower()[j].is_finite()
            || vars.upper()[j].is_finite()
            || p.objective()[j] != 0.
            || !v.is_normal()
        {
            continue;
        }

        let mut width = 0;
        let mut largest = 0_f64;

        for (_, &u) in active {
            largest = largest.max(u.abs());
            width += 1;
        }

        if (1..=3).contains(&width) && largest <= v.abs() {
            definition[j] = Some(Pivot {
                row: i,
                column: j,
                coefficient: v,
            });
        }
    }

    Some(definition)
}

fn expand(
    p: &Problem,
    pivot: Pivot,
    starts: &[usize],
    expansion: &mut Vec<(usize, f64)>,
    terms: &mut Vec<(usize, f64, f64)>,
) -> Option<()> {
    let (ids, values) = p.constraints().row(pivot.row);
    let first = expansion.len();

    for (&k, &u) in ids.iter().zip(values) {
        let k = k as usize;

        if k >= pivot.column {
            break;
        }

        if starts[k] == starts[k + 1] {
            continue;
        }

        let slope = -u / pivot.coefficient;

        if !slope.is_normal() {
            return None;
        }

        let source = &expansion[starts[k]..starts[k + 1]];
        terms.extend(source.iter().map(|&(col, value)| (col, slope, value)));
    }

    terms.sort_unstable_by_key(|&(col, _, _)| col);

    for group in terms.chunk_by(|x, y| x.0 == y.0) {
        let mut dot = Dot::default();

        for &(_, slope, value) in group {
            dot.accumulate(slope, value);
        }

        let value = dot.value();

        if value != 0. {
            if !value.is_normal() {
                return None;
            }

            expansion.push((group[0].0, value));
        }
    }

    if expansion.len() - first > MAX_TERMS {
        return None;
    }

    terms.clear();
    Some(())
}

impl Copies {
    pub(in crate::pdlp::direct::cone) fn condense(
        p: &Problem,
        expired: impl Fn() -> bool,
    ) -> Option<Self> {
        let n = p.num_vars();
        let m = p.num_rows();
        let a = p.constraints();
        let vars = p.var_bounds();

        if p.quadratic().is_some() || p.cones().is_empty() || a.nnz() > MAX_COEFFICIENTS {
            return None;
        }

        // A pivot removes one variable and one equation. Decline a small
        // reduction before allocating either the expansion or the transpose.
        let target = (n + m).div_ceil(2);

        if 2 * n < target {
            return None;
        }

        let fixed: Vec<_> = (0..n)
            .map(|j| vars.lower()[j] == 0. && vars.upper()[j] == 0.)
            .collect();
        let fixed_count = fixed.iter().filter(|&&b| b).count();
        let definition = select(p, &fixed, &expired)?;
        let count = definition.iter().flatten().count();

        if count == 0 || 2 * count + fixed_count < target {
            return None;
        }

        let mut columns = Vec::with_capacity(n - count - fixed_count);
        let mut pivots = Vec::with_capacity(count);

        let mut removed = vec![false; m];
        let mut starts = Vec::with_capacity(n + 1);
        let mut expansion: Vec<(usize, f64)> = Vec::with_capacity(n);
        let mut terms = Vec::new();

        starts.push(0);

        for (j, pivot) in definition.into_iter().enumerate() {
            if j.is_multiple_of(4096) && expired() {
                return None;
            }

            if let Some(pivot) = pivot {
                expand(p, pivot, &starts, &mut expansion, &mut terms)?;
                removed[pivot.row] = true;
                pivots.push(pivot);
            } else if !fixed[j] {
                expansion.push((columns.len(), 1.));
                columns.push(j);
            }

            starts.push(expansion.len());
        }

        let rows: Vec<_> = (0..m).filter(|&i| !removed[i]).collect();
        let mut entries = Vec::with_capacity(a.nnz());

        for (i, &source) in rows.iter().enumerate() {
            if i.is_multiple_of(4096) && expired() {
                return None;
            }

            let (ids, values) = a.row(source);

            for (&j, &v) in ids.iter().zip(values) {
                let j = j as usize;

                for &(col, w) in &expansion[starts[j]..starts[j + 1]] {
                    if entries.len() == MAX_COEFFICIENTS {
                        return None;
                    }

                    entries.push((i, col, v * w));
                }
            }
        }

        if expired() {
            return None;
        }

        let matrix = Csr::from_triplets(rows.len(), columns.len(), entries).ok()?;

        // A positive coordinate by itself at an unshifted cone head
        // implies its sign, so no additional orthant row is needed.
        let mut implied = vec![false; n];

        for cone in p.cones() {
            if let (&[j], &[v]) = a.row(cone.rows().start)
                && v > 0.
                && cone.offset()[0] == 0.
            {
                implied[j as usize] = true;
            }
        }

        let mut lower = Vec::with_capacity(columns.len());
        let mut upper = Vec::with_capacity(columns.len());

        for &j in &columns {
            let lo = vars.lower()[j];
            lower.push(if implied[j] && lo == 0. {
                f64::NEG_INFINITY
            } else {
                lo
            });
            upper.push(vars.upper()[j]);
        }

        let vars = Bounds::new(lower, upper).ok()?;
        let mapping = Projection {
            columns,
            rows,
            pivots,
        };

        Self::project(p, mapping, matrix, vars, None, expired)
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::{Instant, Settings, kkt, solve};
    use super::*;
    use crate::SecondOrderCone;

    fn model(shift: f64) -> Problem {
        // Maximize 9 - t, with t >= 0. The defining rows and fixed zero
        // force a = b = c = d = e = x = 3. Thus t + shift >= ||(2d - e, 4)||.
        let mut lo = vec![0.; 9];
        let mut hi = vec![0.; 9];
        lo[0] = 3.;
        hi[0] = 3.;
        lo[6..].fill(f64::NEG_INFINITY);
        hi[6..].fill(f64::INFINITY);

        let mut lower = vec![f64::NEG_INFINITY; 8];
        let mut upper = vec![f64::INFINITY; 8];
        lower[0] = 0.;
        lower[2] = 0.;
        upper[2] = 0.;

        Problem::maximize(
            vec![-1., 0., 0., 0., 0., 0., 0., 0.],
            Csr::from_triplets(
                9,
                8,
                [
                    (0, 1, 1.),
                    (1, 1, -1.),
                    (1, 2, -1.),
                    (1, 3, 1.),
                    (2, 1, -1.),
                    (2, 3, -1.),
                    (2, 4, 2.),
                    (3, 3, -1.),
                    (3, 4, -2.),
                    (3, 5, 3.),
                    (4, 5, -1.),
                    (4, 6, 1.),
                    (5, 4, -1.),
                    (5, 7, 1.),
                    (6, 0, 1.),
                    (7, 6, 2.),
                    (7, 7, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(lower, upper).unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(6, vec![shift, 0., 4.]).unwrap()])
        .unwrap()
        .with_offset(9.)
        .unwrap()
    }

    #[test]
    fn merged_definitions_restore_prices_and_keep_needed_head_bounds() {
        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };

        for (shift, t, price) in [(0., 5., 0.6), (8., 0., 0.)] {
            let p = model(shift);
            assert!(Copies::condense(&p, || true).is_none());
            assert!(Copies::condense(&p, || false).is_some());

            let mut used = 0;
            let point = solve(&p, &settings, Instant::now(), &mut used, &mut None).unwrap();
            let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
            assert!(check.worst() <= settings.tolerance);
            assert!((check.primal_objective - (t - 9.)).abs() < 1e-6);
            assert_eq!(point.x[2], 0.);
            assert!(point.x[3..].iter().all(|v| (v - 3.).abs() < 1e-6));
            assert!((point.y[0] - price).abs() < 1e-4);
        }
    }

    #[test]
    fn cancellation_preserves_the_original_solve() {
        // The chain equates every free variable with x. After substitution
        // the tail 3 + x - x is constant and the x column is empty.
        let mut lo = vec![0.; 8];
        let mut hi = vec![0.; 8];
        lo[5..].fill(f64::NEG_INFINITY);
        hi[5..].fill(f64::INFINITY);

        let chain = (0..5).flat_map(|i| [(i, i + 1, 1.), (i, i + 2, -1.)]);
        let cone = [(5, 0, 1.), (6, 1, -1.), (6, 6, 1.)];
        let p = Problem::minimize(
            vec![1., 0., 0., 0., 0., 0., 0.],
            Csr::from_triplets(8, 7, chain.chain(cone)).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::free(7),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(5, vec![0., 3., 4.]).unwrap()])
        .unwrap();

        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };

        let mut used = 0;
        let point = solve(&p, &settings, Instant::now(), &mut used, &mut None).unwrap();
        let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
        assert!(check.worst() <= settings.tolerance);
        assert!((point.x[0] - 5.).abs() < 1e-6);
    }
}
