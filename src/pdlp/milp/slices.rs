//! Intersect bounds on one continuous column for every possible
//! combination of nearby binary switches. Dropping all other rows
//! relaxes the model, so an empty intersection proves infeasibility.

use super::{
    Problem,
    rounding::{product, sum},
};

const ROWS: usize = 16;
const GROUPS: usize = 12;

// Subtract one product from a row interval, rounding outwards.
fn subtract(l: &mut f64, u: &mut f64, a: f64, q: f64) {
    if q != 0. && a != 0. {
        let (low, high) = product(-a, q);

        if l.is_finite() {
            *l = sum(*l, low).0;
        }

        if u.is_finite() {
            *u = sum(*u, high).1;
        }
    }
}

fn empty(
    p: &Problem,
    pivot: usize,
    rows: &[usize],
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> bool {
    let mut cursors = [(&[][..], &[][..]); ROWS];
    let mut sides = [(0., 0., 0.); ROWS];
    let vars = p.var_bounds();

    for (r, &i) in rows.iter().enumerate() {
        let (ids, values) = p.constraints().row(i);
        cursors[r] = (ids, values);
        let sign = values[ids.binary_search(&(pivot as u32)).unwrap()];
        let (l, u) = (p.row_bounds().lower()[i], p.row_bounds().upper()[i]);
        sides[r] = if sign > 0. {
            (l, u, sign)
        } else {
            (-u, -l, sign)
        };
    }
    let sides = &mut sides[..rows.len()];
    let cursors = &mut cursors[..rows.len()];
    let mut groups = [([0.; ROWS], 0_usize); GROUPS];
    let mut size = 0;

    // Merge the sorted rows one column at a time. Use the same
    // direction for opposite columns so each group contributes
    // only its count. The anchor need not have an exact product.
    while let Some(&j) = cursors.iter().filter_map(|(js, _)| js.first()).min() {
        let mut column = [0.; ROWS];
        let mut reverse = None;

        for (r, (js, vs)) in cursors.iter_mut().enumerate() {
            if js.first() != Some(&j) {
                continue;
            }

            let a = vs[0];
            *js = &js[1..];
            *vs = &vs[1..];

            if j as usize == pivot {
                continue;
            }

            let flip = *reverse.get_or_insert(a < 0.);
            let low = if vars.lower()[j as usize] >= 0. && vars.upper()[j as usize] <= 1. {
                0.
            } else {
                vars.lower()[j as usize]
            };
            let anchor = if flip { low + 1. } else { low };
            let (l, u, sign) = &mut sides[r];
            subtract(l, u, *sign * a, anchor);
            column[r] = if flip { -a } else { a };
        }

        if reverse.is_none() {
            continue;
        }

        if let Some((_, radix)) = groups[..size].iter_mut().find(|(v, _)| *v == column) {
            *radix += 1;
        } else {
            if size == GROUPS {
                return false;
            }
            groups[size] = (column, 2);
            size += 1;
        }
    }

    let groups = &groups[..size];
    let mut cases = 1;

    for (_, radix) in groups {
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

            for (values, radix) in groups {
                let count = code % radix;
                code /= radix;

                subtract(&mut l, &mut u, sign * values[r], count as f64);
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
        binary[j] = (vars.lower()[j] >= 0. && vars.upper()[j] <= 1.)
            || super::reduce::consecutive(vars.lower()[j], vars.upper()[j]);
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

            if rows.len() < ROWS {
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
    fn shifted_and_reversed_switches_match_original_coordinate_enumeration() {
        let start = [-3, 5, -12, 4];
        let weights = [3, -3, -3, 1];

        for a in -12..=12 {
            for b in -12..=12 {
                let lhs = a + weights.iter().zip(start).map(|(x, y)| x * y).sum::<i32>();
                let rhs = b + start[0] + start[3];
                let p = Problem::minimize(
                    vec![0.; 5],
                    Csr::from_triplets(
                        2,
                        5,
                        [(0, 0, -1.), (1, 0, 1.), (1, 1, 1.), (1, 4, 1.)]
                            .into_iter()
                            .chain(
                                weights
                                    .iter()
                                    .enumerate()
                                    .map(|(j, &w)| (0, j + 1, w as f64)),
                            ),
                    )
                    .unwrap(),
                    Bounds::equal_to(vec![lhs as f64, rhs as f64]).unwrap(),
                    Bounds::new(vec![-5., -3., 5., -12., 4.], vec![8., -2., 6., -11., 5.]).unwrap(),
                )
                .unwrap();

                let feasible = (0..16).any(|mask: i32| {
                    let bit = |j: usize| (mask >> j) & 1;
                    let x = b - bit(0) - bit(3);
                    (-5..=8).contains(&x) && -x + 3 * (bit(0) - bit(1) - bit(2)) + bit(3) == a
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
