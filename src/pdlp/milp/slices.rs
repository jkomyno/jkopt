//! Intersect bounds on one continuous column for every possible
//! combination of nearby binary switches. Dropping all other rows
//! relaxes the model, so an empty intersection proves infeasibility.

use super::{
    Problem,
    rounding::{product, sum},
};
use std::collections::BTreeMap;

fn empty(
    p: &Problem,
    pivot: usize,
    rows: &[usize],
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> bool {
    let mut columns = BTreeMap::new();
    let mut sides = Vec::new();

    for (r, &i) in rows.iter().enumerate() {
        let (ids, values) = p.constraints().row(i);
        let mut sign = 1.;

        for (&j, &a) in ids.iter().zip(values) {
            if j as usize == pivot {
                sign = a;
            } else {
                columns.entry(j).or_insert_with(|| vec![0.; rows.len()])[r] = a;
            }
        }

        let (l, u) = (p.row_bounds().lower()[i], p.row_bounds().upper()[i]);
        sides.push(if sign > 0. {
            (l, u, sign)
        } else {
            (-u, -l, sign)
        });
    }

    // Identical columns contribute only their count. A group of m
    // switches therefore needs m+1 cases, including zero.
    let mut groups: Vec<(Vec<f64>, usize)> = Vec::new();

    for column in columns.into_values() {
        if let Some((_, radix)) = groups.iter_mut().find(|(v, _)| *v == column) {
            *radix += 1;
        } else {
            if groups.len() >= 12 {
                return false;
            }
            groups.push((column, 2));
        }
    }

    let mut cases = 1;

    for (_, radix) in &groups {
        cases *= radix;

        if cases > 4096 {
            return false;
        }
    }
    let cost = cases * rows.len() * groups.len();

    if cost > *work {
        return false;
    }

    *work -= cost;

    for case in 0..cases {
        if case.is_multiple_of(64) && stop() {
            return false;
        }

        let mut lo = p.var_bounds().lower()[pivot];
        let mut hi = p.var_bounds().upper()[pivot];

        for (r, &(mut l, mut u, sign)) in sides.iter().enumerate() {
            let mut code = case;

            for (values, radix) in &groups {
                let count = code % radix;
                code /= radix;

                if count == 0 || values[r] == 0. {
                    continue;
                }
                let (a, b) = product(-sign * values[r], count as f64);

                if l.is_finite() {
                    l = sum(l, a).0;
                }

                if u.is_finite() {
                    u = sum(u, b).1;
                }
            }
            lo = lo.max(l);
            hi = hi.min(u);

            if lo > hi {
                break;
            }
        }
        if lo <= hi {
            return false;
        }
    }
    true
}

pub(super) fn conflict(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> bool {
    if ids.is_empty()
        || ids.len() >= p.num_vars()
        || p.num_vars() > 20000
        || p.num_rows() > 20000
        || stop()
    {
        return false;
    }
    let vars = p.var_bounds();

    let mut binary = vec![false; p.num_vars()];

    for &j in ids {
        binary[j] = vars.lower()[j] >= 0. && vars.upper()[j] <= 1.;
    }

    let mut sets = vec![vec![]; p.num_vars()];

    for i in 0..p.num_rows() {
        if i.is_multiple_of(256) && stop() {
            return false;
        }
        let (cols, a) = p.constraints().row(i);

        if !(2..=32).contains(&cols.len()) || a.iter().any(|v| v.abs() > 1e100) {
            continue;
        }

        let mut other = cols.iter().zip(a).filter(|&(&j, _)| !binary[j as usize]);

        if let Some((&j, &v)) = other.next()
            && v.abs() == 1.
            && other.next().is_none()
        {
            let rows = &mut sets[j as usize];

            if rows.len() < 16 {
                rows.push(i);
            }
        }
    }

    let mut work = 250_000;

    sets.iter().enumerate().any(|(j, rows)| {
        rows.len() >= 2
            && rows
                .iter()
                .any(|&i| p.row_bounds().lower()[i] == p.row_bounds().upper()[i])
            && empty(p, j, rows, &mut work, &stop)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn switch_totals_match_exhaustive_enumeration_with_both_pivot_signs() {
        for d in -8..=8 {
            for e in -8..=8 {
                let p = Problem::minimize(
                    vec![0.; 5],
                    Csr::from_triplets(
                        3,
                        5,
                        [
                            (0, 0, 1.),
                            (0, 1, -2.),
                            (0, 2, -2.),
                            (0, 3, -2.),
                            (0, 4, 3.),
                            (1, 0, -1.),
                            (1, 1, 1.),
                            (1, 2, 1.),
                            (1, 3, 1.),
                            (1, 4, 5.),
                            (2, 0, 1.),
                            (2, 4, 2.),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(
                        vec![d as f64, e as f64, -2.],
                        vec![d as f64, e as f64 + 1., 4.],
                    )
                    .unwrap(),
                    Bounds::new(vec![-5., 0., 0., 0., 0.], vec![5., 1., 1., 1., 1.]).unwrap(),
                )
                .unwrap();

                let feasible = (0..16).any(|mask: i32| {
                    let count = (mask & 7).count_ones() as i32;
                    let flag = mask >> 3;
                    let x = d + 2 * count - 3 * flag;
                    (-5..=5).contains(&x)
                        && (e..=e + 1).contains(&(-x + count + 5 * flag))
                        && (-2..=4).contains(&(x + 2 * flag))
                });
                assert_eq!(conflict(&p, &[1, 2, 3, 4], || false), !feasible);
            }
        }
    }

    #[test]
    fn rounded_binary_sums_keep_intersecting_endpoints() {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(
                2,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, -0.1),
                    (0, 2, -0.2),
                    (1, 0, 1.),
                    (1, 1, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![0., 1.3], vec![0., 1.3]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();
        assert!(!conflict(&p, &[1, 2], || false));
    }
}
