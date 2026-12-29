//! Recover inequalities written as equalities with explicit slacks.
//! A nonnegative, unpriced continuous column used only here can absorb
//! exactly the residual on one side of its equality.

use super::{Bounds, Csr, Problem, Reduced, Sense};
use crate::scalar::Dot;

pub(super) struct Slack {
    row: usize,
    column: usize,
    coefficient: f64,
}

impl Slack {
    pub(super) fn restore(self, p: &Problem, x: &mut [f64]) {
        let mut residual = Dot::default();
        residual.accumulate(p.row_bounds().lower()[self.row], 1.);
        let (cols, values) = p.constraints().row(self.row);

        for (&j, &a) in cols.iter().zip(values) {
            if j as usize != self.column {
                residual.accumulate(-a, x[j as usize]);
            }
        }
        let value = residual.value() / self.coefficient;
        x[self.column] = if value.is_finite() {
            value.max(0.)
        } else {
            value
        };
    }
}

pub(in crate::pdlp::milp) fn project(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Reduced> {
    let n = p.num_vars();
    let m = p.num_rows();
    let rows = p.row_bounds();
    let vars = p.var_bounds();
    let unpriced = |j: usize| {
        p.objective()[j] == 0. && vars.lower()[j] == 0. && vars.upper()[j] == f64::INFINITY
    };

    if ids.len() >= n
        || !(0..n).any(unpriced)
        || !(0..m).any(|i| rows.lower()[i] == rows.upper()[i])
    {
        return None;
    }

    // Reuse the column counts as the old-to-new index map.
    let a = p.constraints();

    let mut index = vec![0u32; n];

    for block in a.col_idx().chunks(4096) {
        if stop() {
            return None;
        }

        for &j in block {
            let count = &mut index[j as usize];
            *count = (*count + 1).min(2);
        }
    }

    for &j in ids {
        index[j] = 0;
    }

    let mut slacks = Vec::new();

    for i in 0..m {
        if rows.lower()[i] != rows.upper()[i] {
            continue;
        }
        let (cols, values) = a.row(i);

        for (&j, &v) in cols.iter().zip(values) {
            let j = j as usize;

            if index[j] == 1 && v != 0. && unpriced(j) {
                index[j] = u32::MAX;
                slacks.push(Slack {
                    row: i,
                    column: j,
                    coefficient: v,
                });
                break;
            }
        }
    }
    if slacks.is_empty() || stop() {
        return None;
    }

    let mut columns = Vec::with_capacity(n - slacks.len());

    for (j, slot) in index.iter_mut().enumerate() {
        if *slot != u32::MAX {
            *slot = columns.len() as u32;
            columns.push(j);
        }
    }

    let mut lower = rows.lower().to_vec();
    let mut upper = rows.upper().to_vec();

    for slack in &slacks {
        if slack.coefficient > 0. {
            lower[slack.row] = f64::NEG_INFINITY;
        } else {
            upper[slack.row] = f64::INFINITY;
        }
    }
    let nnz = a.nnz() - slacks.len();
    let mut ptr = Vec::with_capacity(m + 1);
    let mut cols = Vec::with_capacity(nnz);
    let mut values = Vec::with_capacity(nnz);

    ptr.push(0);

    for i in 0..m {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (js, vs) = a.row(i);

        for (&j, &v) in js.iter().zip(vs) {
            let k = index[j as usize];

            if k != u32::MAX {
                cols.push(k);
                values.push(v);
            }
        }
        ptr.push(cols.len() as u32);
    }

    let pick = |v: &[f64]| columns.iter().map(|&j| v[j]).collect();
    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let problem = build(
        pick(p.objective()),
        Csr::from_raw_parts(m, columns.len(), ptr, cols, values).ok()?,
        Bounds::new(lower, upper).ok()?,
        Bounds::new(pick(vars.lower()), pick(vars.upper())).ok()?,
    )
    .ok()?
    .with_offset(p.offset())
    .ok()?;

    Some(Reduced {
        problem,
        integers: ids.iter().map(|&j| index[j] as usize).collect(),
        columns,
        values: vec![0.; n],
        copies: Vec::new(),
        slacks,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MilpStatus, Settings, solve_milp};

    #[test]
    fn both_sides_survive_column_mapping_and_exact_cost_checks() {
        let p = Problem::maximize(
            vec![0., 3., 0., 1.],
            Csr::from_triplets(
                2,
                4,
                [
                    (0, 0, 3.),
                    (0, 1, 2.),
                    (0, 3, 1.),
                    (1, 1, 1.),
                    (1, 2, -7.),
                    (1, 3, 2.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![5., 1.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![f64::INFINITY, 3., f64::INFINITY, 3.]).unwrap(),
        )
        .unwrap()
        .with_offset(-2.)
        .unwrap();
        let r = project(&p, &[3, 1], || false).unwrap();
        assert_eq!(r.columns, [1, 3]);
        assert_eq!(r.integers, [1, 0]);
        assert_eq!(r.problem.row_bounds().lower(), &[f64::NEG_INFINITY, 1.]);
        assert_eq!(r.problem.row_bounds().upper(), &[5., f64::INFINITY]);
        assert_eq!(r.expand(&p, vec![2., 0.]), [1. / 3., 2., 1. / 7., 0.]);
        assert!(project(&p, &[1, 3], || true).is_none());
        let mut mixed = p.clone();
        let bounds = Bounds::new(vec![5., 1.], vec![5., f64::INFINITY]).unwrap();
        mixed.set_row_bounds(bounds).unwrap();
        let partial = project(&mixed, &[1, 3], || false).unwrap();
        assert_eq!(partial.columns, [1, 2, 3]);
        assert_eq!(
            partial.problem.row_bounds().lower(),
            &[f64::NEG_INFINITY, 1.]
        );
        assert_eq!(partial.problem.row_bounds().upper(), &[5., f64::INFINITY]);
        assert!(project(&partial.problem, &partial.integers, || false).is_none());
        let answer = solve_milp(&p, &[3, 1], Settings::default(), 64).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        let point = answer.incumbent.unwrap();
        assert_eq!(point.objective, 5.);
        assert_eq!(point.x, [0., 2., 3. / 7., 1.]);
    }

    #[test]
    fn projected_optima_match_direct_enumeration_with_signed_slacks() {
        let mut state = 851043_u64;
        let mut sample = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 32) % 13) as f64 - 6.
        };

        let ids = [1, 3, 4, 6];

        for trial in 0..96 {
            let mut costs = vec![0.; 7];
            let mut upper = vec![f64::INFINITY; 7];

            for j in ids {
                costs[j] = sample();
                upper[j] = 1.;
            }

            let mut entries = Vec::new();
            let mut rhs = Vec::new();
            let mut signs = Vec::new();

            for (i, column) in [0, 2, 5].into_iter().enumerate() {
                let sign = if trial & (1 << i) == 0 { 1. } else { -1. };
                signs.push(sign);
                entries.push((i, column, sign * [3., 7., 0.5][i]));

                for j in ids {
                    entries.push((i, j, sample()));
                }

                rhs.push(sample());
            }

            let p = Problem::minimize(
                costs,
                Csr::from_triplets(3, 7, entries).unwrap(),
                Bounds::equal_to(rhs.clone()).unwrap(),
                Bounds::new(vec![0.; 7], upper).unwrap(),
            )
            .unwrap()
            .with_offset(-2.)
            .unwrap();

            let mut best = f64::INFINITY;

            for assignment in 0..16 {
                let mut x = [0.; 7];

                for (i, j) in ids.into_iter().enumerate() {
                    x[j] = f64::from(assignment & (1 << i) != 0);
                }

                if (0..3).all(|i| signs[i] * (rhs[i] - p.constraints().row_dot(i, &x)) >= 0.) {
                    best = best.min(p.objective_value(&x));
                }
            }

            let answer = solve_milp(&p, &ids, Settings::default(), 512).unwrap();

            if best.is_finite() {
                assert_eq!(answer.status, MilpStatus::Optimal, "trial {trial}");
                let point = answer.incumbent.unwrap();
                assert_eq!(point.objective, best);
                assert!(point.violation <= 1e-8);
            } else {
                assert_eq!(answer.status, MilpStatus::Infeasible, "trial {trial}");
            }
        }
    }

    #[test]
    fn keep_priced_bounded_shared_and_integer_columns() {
        let p = Problem::minimize(
            vec![1., 0., 0., 0., 0.],
            Csr::from_triplets(
                2,
                5,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 2, -1.),
                    (1, 3, 1.),
                    (1, 4, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![5., 1.]).unwrap(),
            Bounds::new(
                vec![0., 0., 0., 0., -1.],
                vec![
                    f64::INFINITY,
                    2.,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                ],
            )
            .unwrap(),
        )
        .unwrap();
        assert!(project(&p, &[3], || false).is_none());
    }
}
