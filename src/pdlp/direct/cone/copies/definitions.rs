//! Condense short, homogeneous definitions before forming the cone system.
//! Restrict both the cost of expansion and the size of the reduced matrix.

use super::{Bounds, Copies, Csr, MAX_COEFFICIENTS, MAX_SYSTEM, Pivot, Problem, Projection};
use crate::scalar::Dot;
use core::ops::Range;

// Large inputs need a deeper reduction to fit the direct solver. Limit
// both local work (degree and predecessors) and accumulated support.
struct Limits {
    degree: u8,
    predecessors: usize,
    support: usize,
}

const SMALL: Limits = Limits {
    degree: 3,
    predecessors: 3,
    support: 8,
};

const LARGE: Limits = Limits {
    degree: 8,
    predecessors: 8,
    support: 12,
};

struct Definitions {
    fixed: Vec<bool>,
    roots: Vec<bool>,
    lower: Vec<f64>,
    upper: Vec<f64>,
    upper_rows: Vec<(usize, usize)>,
    removed: Vec<bool>,
    pivots: Vec<Option<Pivot>>,
}

fn select(p: &Problem, large: bool, expired: &impl Fn() -> bool) -> Option<Definitions> {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints();
    let vars = p.var_bounds();
    let bounds = p.row_bounds();
    let limits = if large { LARGE } else { SMALL };

    // A positive coordinate by itself at an unshifted cone head
    // implies its sign, so no additional orthant row is needed.
    let mut lower = vars.lower().to_vec();
    let mut upper = vars.upper().to_vec();

    for (i, cone) in p.cones().iter().enumerate() {
        if i.is_multiple_of(4096) && expired() {
            return None;
        }

        if let (&[j], &[v]) = a.row(cone.rows().start)
            && v > 0.
            && cone.offset()[0] == 0.
            && lower[j as usize] == 0.
            && upper[j as usize] != 0.
        {
            lower[j as usize] = f64::NEG_INFINITY;
        }
    }

    let mut fixed = vec![false; n];

    let mut roots = vec![false; n];

    for j in 0..n {
        if j.is_multiple_of(4096) && expired() {
            return None;
        }

        fixed[j] = lower[j] == 0. && upper[j] == 0.;
        let lo = if large { lower[j] } else { vars.lower()[j] };
        roots[j] = lo.is_finite() || upper[j].is_finite() || p.objective()[j] != 0.;
    }

    let mut degree = vec![0_u8; n];
    let mut active = 0;

    for (k, &j) in a.col_idx().iter().enumerate() {
        if k.is_multiple_of(4096) && expired() {
            return None;
        }

        if !fixed[j as usize] {
            active += 1;
            let count = &mut degree[j as usize];
            *count = count.saturating_add(1);
        }
    }

    if active > MAX_COEFFICIENTS {
        return None;
    }

    let mut pivots = vec![None; n];

    let mut removed = vec![false; m];
    let mut upper_rows = Vec::new();

    for (i, skip) in removed.iter_mut().enumerate() {
        if i.is_multiple_of(4096) && expired() {
            return None;
        }

        let lo = bounds.lower()[i];
        let hi = bounds.upper()[i];
        let (cols, terms) = a.row(i);

        if lo != 0. || hi != 0. {
            // Moving a single upper row onto a nonnegative variable
            // keeps that variable a root and preserves both endpoints.
            if large
                && lo == f64::NEG_INFINITY
                && hi.is_finite()
                && hi > 0.
                && let (&[j], &[1.]) = (cols, terms)
                && lower[j as usize] == 0.
                && upper[j as usize] == f64::INFINITY
            {
                upper[j as usize] = hi;
                upper_rows.push((i, j as usize));
                *skip = true;
            }

            continue;
        }

        // The last free zero-cost variable depends only on earlier
        // variables when all independently bounded or priced roots go first.
        let mut candidate = None;
        let mut width = 0;
        let mut largest = 0_f64;

        for (&j, &v) in cols.iter().zip(terms) {
            let j = j as usize;

            if fixed[j] {
                continue;
            }

            largest = largest.max(v.abs());
            width += 1;

            if !large || !roots[j] {
                candidate = Some((j, v));
            }
        }

        if large && width == 0 {
            *skip = true;
        }

        if let Some((j, v)) = candidate
            && !roots[j]
            && pivots[j].is_none()
            && degree[j] <= limits.degree
            && (large || width > 1)
            && width <= limits.predecessors + 1
            && v.is_normal()
            && largest <= v.abs()
        {
            pivots[j] = Some(Pivot {
                row: i,
                column: j,
                coefficient: v,
            });
        }
    }

    Some(Definitions {
        fixed,
        roots,
        lower,
        upper,
        upper_rows,
        removed,
        pivots,
    })
}

fn expand(
    p: &Problem,
    pivot: Pivot,
    ranges: &[Range<usize>],
    expansion: &mut Vec<(usize, f64)>,
    terms: &mut Vec<(usize, f64, f64)>,
    large: bool,
) -> Option<bool> {
    let (ids, values) = p.constraints().row(pivot.row);
    let first = expansion.len();

    for (&k, &u) in ids.iter().zip(values) {
        let k = k as usize;

        if k == pivot.column || ranges[k].is_empty() {
            continue;
        }

        let slope = -u / pivot.coefficient;

        if !slope.is_normal() {
            return None;
        }

        let source = &expansion[ranges[k].clone()];
        terms.extend(source.iter().map(|&(col, value)| (col, slope, value)));
    }

    terms.sort_unstable_by_key(|&(col, _, _)| col);

    for (k, group) in terms.chunk_by(|x, y| x.0 == y.0).enumerate() {
        // Keep the variable and its row if substitution would be dense.
        if large && k == LARGE.support {
            expansion.truncate(first);
            terms.clear();
            return Some(false);
        }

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

    if !large && expansion.len() - first > SMALL.support {
        return None;
    }

    terms.clear();
    Some(true)
}

// Substitution already visits rows in order. Sort only the current row,
// sum duplicates with compensation and store no exact zeros. Count every
// raw product against the work limit, including ones that cancel.
pub(super) fn assemble<'a>(
    a: &Csr<f64>,
    rows: &[usize],
    columns: usize,
    expression: impl Fn(usize) -> &'a [(usize, f64)],
    expired: &impl Fn() -> bool,
) -> Option<Csr<f64>> {
    let capacity = a.nnz().min(MAX_COEFFICIENTS);
    let mut offsets = Vec::with_capacity(rows.len() + 1);
    let mut indices = Vec::with_capacity(capacity);
    let mut values = Vec::with_capacity(capacity);
    let mut products = 0;
    let mut terms = Vec::new();

    offsets.push(0);

    for (i, &source) in rows.iter().enumerate() {
        if i.is_multiple_of(4096) && expired() {
            return None;
        }

        let (ids, coefficients) = a.row(source);

        terms.clear();

        for (&j, &v) in ids.iter().zip(coefficients) {
            let expression = expression(j as usize);
            products += expression.len();

            if products > MAX_COEFFICIENTS {
                return None;
            }

            terms.extend(expression.iter().map(|&(col, w)| (col, v * w)));
        }

        terms.sort_unstable_by_key(|&(col, _)| col);

        for group in terms.chunk_by(|x, y| x.0 == y.0) {
            let value = if group.len() == 1 {
                group[0].1
            } else {
                let mut dot = Dot::default();

                for &(_, v) in group {
                    dot.accumulate(1., v);
                }

                dot.value()
            };

            if value != 0. {
                indices.push(u32::try_from(group[0].0).ok()?);
                values.push(value);
            }
        }

        offsets.push(u32::try_from(values.len()).ok()?);
    }

    if expired() {
        return None;
    }

    Csr::from_raw_parts(rows.len(), columns, offsets, indices, values).ok()
}

impl Copies {
    pub(in crate::pdlp::direct::cone) fn condense(
        p: &Problem,
        expired: impl Fn() -> bool,
    ) -> Option<(Problem, Self)> {
        Self::condense_to(p, MAX_SYSTEM, expired)
    }

    fn condense_to(
        p: &Problem,
        limit: usize,
        expired: impl Fn() -> bool,
    ) -> Option<(Problem, Self)> {
        let n = p.num_vars();
        let m = p.num_rows();
        let a = p.constraints();
        let large = n.saturating_add(m) > limit;

        // Before removing fixed zeros, allow at most one extra coefficient
        // per variable. Enforce the usual limits on active terms and again
        // on the assembled system before any symbolic factorization.
        if p.quadratic().is_some()
            || p.cones().is_empty()
            || n > limit
            || m > limit + n
            || a.nnz() > MAX_COEFFICIENTS + if large { n } else { 0 }
            || expired()
        {
            return None;
        }

        let target = (n + m).div_ceil(2);

        if 2 * n < target {
            return None;
        }

        let mut plan = select(p, large, &expired)?;
        let fixed_count = plan.fixed.iter().filter(|&&b| b).count();
        let count = plan.pivots.iter().flatten().count();

        if count == 0 || 2 * count + fixed_count + plan.upper_rows.len() < target {
            return None;
        }

        let mut columns = Vec::with_capacity(n - count - fixed_count);
        let mut pivots = Vec::with_capacity(count);

        let mut ranges = vec![0..0; n];
        let mut expansion: Vec<(usize, f64)> = Vec::with_capacity(n);
        let mut terms = Vec::new();
        let root = |j: &usize| large && plan.roots[*j];
        let order = (0..n).filter(root).chain((0..n).filter(|j| !root(j)));

        for (k, j) in order.enumerate() {
            if k.is_multiple_of(4096) && expired() {
                return None;
            }

            let first = expansion.len();

            if let Some(pivot) = plan.pivots[j]
                && expand(p, pivot, &ranges, &mut expansion, &mut terms, large)?
            {
                plan.removed[pivot.row] = true;
                pivots.push(pivot);
            } else if !plan.fixed[j] {
                expansion.push((columns.len(), 1.));
                columns.push(j);
            }

            ranges[j] = first..expansion.len();
        }

        let rows: Vec<_> = (0..m).filter(|&i| !plan.removed[i]).collect();

        if columns.is_empty() || columns.len() + rows.len() > limit || expired() {
            return None;
        }

        let matrix = assemble(
            a,
            &rows,
            columns.len(),
            |j| &expansion[ranges[j].clone()],
            &expired,
        )?;

        let mut lower = Vec::with_capacity(columns.len());
        let mut upper = Vec::with_capacity(columns.len());
        let mut norm = 0_f64;

        for (k, &j) in columns.iter().enumerate() {
            if k.is_multiple_of(4096) && expired() {
                return None;
            }

            lower.push(plan.lower[j]);
            upper.push(plan.upper[j]);

            if large && p.objective()[j] != 0. {
                norm = norm.hypot(p.objective()[j]);
            }
        }

        // Balance a sparse objective against the unit initial cone prices.
        // Price recovery undoes this scaling before the original KKT check.
        let mut cost_scale = 1_f64;

        if norm > 0. {
            cost_scale = ((columns.len() as f64).sqrt() / norm).max(1.);

            if !cost_scale.is_finite() {
                return None;
            }
        }

        let vars = Bounds::new(lower, upper).ok()?;
        let mapping = Projection {
            columns,
            rows,
            pivots,
            upper_rows: plan.upper_rows,
            cost_scale,
        };

        Self::project(p, mapping, matrix, vars, None, expired)
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::{Instant, Point, Settings, kkt, solve};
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

    fn solve_projection(p: &Problem, limit: usize, settings: &Settings) -> Point {
        let (reduced, mut copies) = Copies::condense_to(p, limit, || false).unwrap();
        let mut used = 0;
        copies.point = solve(&reduced, settings, Instant::now(), &mut used, &mut None).unwrap();

        let mut point = Point::zero(p);
        copies.recover(p, &mut point);
        point
    }

    #[test]
    fn bounded_dependencies_restore_original_objective_and_prices() {
        // Maximize 3 - t/8 where t >= ||(x - u, 4)|| and 0 <= u <= 4.
        // Six defining rows depend on the later bounded variable u.
        let mut lower = vec![f64::NEG_INFINITY; 10];
        let mut upper = vec![f64::INFINITY; 10];
        lower[0] = 0.;
        lower[8] = 0.;
        lower[9] = 0.;
        upper[9] = 0.;

        let mut cost = vec![0.; 10];
        cost[0] = -0.125;

        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };

        for (x, u, expected) in [(7., 4., 0.075), (-3., 0., -0.075)] {
            let mut lo = vec![0.; 11];
            let mut hi = vec![0.; 11];
            lo[0] = x;
            hi[0] = x;
            lo[7..].fill(f64::NEG_INFINITY);
            hi[7] = 4.;
            hi[8..].fill(f64::INFINITY);
            let p = Problem::maximize(
                cost.clone(),
                Csr::from_triplets(
                    11,
                    10,
                    [
                        (0, 1, 1.),
                        (1, 1, -1.),
                        (1, 2, 1.),
                        (1, 8, 1.),
                        (1, 9, 1.),
                        (2, 1, -1.),
                        (2, 2, -1.),
                        (2, 3, 2.),
                        (2, 8, 1.),
                        (3, 3, -1.),
                        (3, 4, 1.),
                        (4, 4, -1.),
                        (4, 5, 1.),
                        (5, 5, -1.),
                        (5, 6, 1.),
                        (6, 6, -1.),
                        (6, 7, 1.),
                        (7, 8, 1.),
                        (8, 0, 1.),
                        (9, 2, -1.),
                        (9, 7, 2.),
                    ],
                )
                .unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(lower.clone(), upper.clone()).unwrap(),
            )
            .unwrap()
            .with_cones(vec![SecondOrderCone::new(8, vec![0., 0., 4.]).unwrap()])
            .unwrap()
            .with_offset(3.)
            .unwrap();

            assert!(Copies::condense_to(&p, 10, || true).is_none());
            let point = solve_projection(&p, 10, &settings);

            let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
            assert!(check.worst() <= settings.tolerance, "{check:?}");
            assert!((check.primal_objective + 2.375).abs() < 1e-7);
            assert!((point.x[8] - u).abs() < 1e-6);
            assert!(point.x[2..8].iter().all(|v| (v - x + u).abs() < 1e-6));
            assert_eq!(point.x[9], 0.);
            assert!((point.y[0] - expected).abs() < 1e-5);
            assert!((point.y[7] + expected.max(0.)).abs() < 1e-5);
        }
    }

    #[test]
    fn an_expanding_sum_can_keep_its_equality_between_copy_chains() {
        // Pin sixteen nonnegative coordinates to 1/2. Their two partial
        // sums fit separately. Substituting their total would duplicate
        // all sixteen terms, so keep its defining row and copy the total.
        let mut lower = vec![f64::NEG_INFINITY; 42];
        lower[..16].fill(0.);
        let mut lo = vec![0.; 44];
        let mut hi = vec![0.; 44];
        lo[..16].fill(0.5);
        hi[..16].fill(0.5);
        lo[41..].fill(f64::NEG_INFINITY);
        hi[41..].fill(f64::INFINITY);

        let mut cost = vec![0.; 42];
        cost[41] = 1.;
        let mut entries = Vec::new();

        for j in 0..16 {
            entries.push((j, j, 1.));
            entries.push((16 + j / 8, j, -1.));
        }

        entries.extend([
            (16, 16, 1.),
            (17, 17, 1.),
            (18, 16, -1.),
            (18, 17, -1.),
            (18, 18, 1.),
        ]);

        for j in 19..41 {
            entries.extend([(j, j - 1, -1.), (j, j, 1.)]);
        }

        entries.extend([(41, 41, 1.), (42, 40, 1.)]);

        let p = Problem::minimize(
            cost,
            Csr::from_triplets(44, 42, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(lower, vec![f64::INFINITY; 42]).unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(41, vec![0., 0., 6.]).unwrap()])
        .unwrap();

        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };
        let point = solve_projection(&p, 42, &settings);

        let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
        assert!(check.worst() <= settings.tolerance, "{check:?}");
        assert!(point.x[18..41].iter().all(|v| (v - 8.).abs() < 1e-6));
        assert!((check.primal_objective - 10.).abs() < 1e-6);
    }

    #[test]
    fn projected_rows_accumulate_in_original_precision() {
        let a = Csr::from_triplets(
            4,
            4,
            [
                (0, 0, 1e16),
                (0, 1, 1.),
                (0, 2, -1e16),
                (0, 3, 5.),
                (1, 0, 3.),
                (1, 2, -3.),
                (2, 1, -2.),
                (3, 0, f64::MAX),
                (3, 1, f64::MAX),
            ],
        )
        .unwrap();

        let expansion = [(1, 1.), (1, 1.), (1, 1.), (0, 1.)];
        let expression = |j| core::slice::from_ref(&expansion[j]);
        let matrix = assemble(&a, &[0, 1, 2], 2, expression, &|| false).unwrap();
        assert_eq!(matrix.row(0), (&[0, 1][..], &[5., 1.][..]));
        assert!(matrix.row(1).0.is_empty());
        assert_eq!(matrix.row(2), (&[1][..], &[-2.][..]));
        assert!(assemble(&a, &[3], 2, expression, &|| false).is_none());
    }
}
