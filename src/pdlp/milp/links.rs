//! Binary implications in nonnegative rows and packing constraints.

use super::{Bounds, Problem};
use crate::Csr;
use std::collections::BTreeMap;

// A zero right side and a single negative term give
// sum(a_j x_j) <= M z. Each positive term needs the switch.
// Explicit zero coefficients impose no such restriction.
pub(super) fn gated_columns<'a>(
    p: &'a Problem,
    integer: &[bool],
    i: usize,
) -> Option<(usize, impl Iterator<Item = usize> + 'a)> {
    let rows = p.row_bounds();
    let sign = if rows.upper()[i] == 0. {
        1.
    } else if rows.lower()[i] == 0. {
        -1.
    } else {
        return None;
    };

    let (cols, values) = p.constraints().row(i);
    let bounds = p.var_bounds();
    let mut gate = None;

    for (&j, &a) in cols.iter().zip(values) {
        let j = j as usize;

        if bounds.lower()[j] < 0. {
            return None;
        }
        if sign * a < 0. && gate.replace(j).is_some() {
            return None;
        }
    }
    let z = gate?;

    if !integer[z] || bounds.lower()[z] != 0. || bounds.upper()[z] != 1. {
        return None;
    }

    let active = cols
        .iter()
        .zip(values)
        .filter_map(move |(&j, &a)| (sign * a > 0.).then_some(j as usize));

    Some((z, active))
}

// Each z in a packing row can imply several x. If all triggers in S
// imply x and at most one can be active, sum(S) <= x. Conversely each
// original sum(x) >= k*z follows from these bounds and nonnegativity.
pub(super) fn aggregate(p: &Problem, integers: &[usize]) -> Option<Problem> {
    let a = p.constraints();
    let b = p.row_bounds();

    if p.num_rows() > 10000
        || a.nnz() > 500_000
        || !a.values().contains(&-2.)
        || !super::binary(p, integers)
    {
        return None;
    }
    let mut owner = vec![None; p.num_vars()];

    for i in 0..p.num_rows() {
        let (js, vs) = a.row(i);

        if b.upper()[i] == 1. && vs.iter().all(|&v| v == 1.) {
            for &j in js {
                owner[j as usize].get_or_insert(i);
            }
        }
    }

    let mut links = BTreeMap::<(usize, u32), Vec<u32>>::new();
    let mut keep = Vec::new();

    for i in 0..p.num_rows() {
        let (js, vs) = a.row(i);

        if b.lower()[i] == 0.
            && b.upper()[i] == f64::INFINITY
            && js.len() >= 3
            && let Some(k) = vs.iter().position(|&v| v == -((js.len() - 1) as f64))
            && let Some(unit) = owner[js[k] as usize]
            && vs.iter().enumerate().all(|(l, &v)| l == k || v == 1.)
        {
            for &j in js {
                if j != js[k] {
                    links.entry((unit, j)).or_default().push(js[k]);
                }
            }
        } else {
            keep.push(i);
        }
    }
    if links.is_empty() || links.len() > p.num_rows() - keep.len() {
        return None;
    }

    let mut entries = Vec::with_capacity(a.nnz());
    let mut lo = Vec::new();
    let mut hi = Vec::new();

    for (i, r) in keep.into_iter().enumerate() {
        let (js, vs) = a.row(r);
        entries.extend(js.iter().zip(vs).map(|(&j, &v)| (i, j as usize, v)));
        lo.push(b.lower()[r]);
        hi.push(b.upper()[r]);
    }

    for ((_, x), mut zs) in links {
        let i = lo.len();

        zs.sort_unstable();
        zs.dedup();
        entries.push((i, x as usize, -1.));
        entries.extend(zs.into_iter().map(|z| (i, z as usize, 1.)));
        lo.push(f64::NEG_INFINITY);
        hi.push(0.);
    }

    let build = match p.sense() {
        crate::Sense::Minimize => Problem::minimize,
        crate::Sense::Maximize => Problem::maximize,
    };

    let mut c = p.objective().to_vec();
    let mut offset = p.offset();
    let sign = p.sense().sign();

    if c.iter()
        .chain([&offset])
        .all(|v| v.fract() == 0. && v.abs() <= 1e8)
    {
        for i in 0..p.num_rows() {
            let (js, vs) = a.row(i);

            if b.lower()[i] == 1. && b.upper()[i] == 1. && vs.iter().all(|&v| v == 1.) {
                let shift = js.iter().map(|&j| sign * c[j as usize]).fold(0., f64::min);

                for &j in js {
                    c[j as usize] -= sign * shift;
                }

                offset += sign * shift;
            }
        }
    }

    build(
        c,
        Csr::from_triplets(lo.len(), p.num_vars(), entries).ok()?,
        Bounds::new(lo, hi).ok()?,
        p.var_bounds().clone(),
    )
    .ok()?
    .with_offset(offset)
    .ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Settings;

    #[test]
    fn only_a_single_binary_can_control_the_positive_terms() {
        let p = Problem::minimize(
            vec![0.; 5],
            Csr::from_raw_parts(
                5,
                5,
                vec![0, 4, 7, 10, 12, 14],
                vec![0, 1, 2, 3, 0, 1, 2, 0, 1, 2, 0, 4, 0, 1],
                vec![
                    -7., 2., 3., 0., 7., -2., -3., -7., -2., 3., -7., 1., -7., 1.,
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![
                    f64::NEG_INFINITY,
                    0.,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![0., f64::INFINITY, 0., 0., 1.],
            )
            .unwrap(),
            Bounds::new(vec![0., 0., 0., 0., -1.], vec![1.; 5]).unwrap(),
        )
        .unwrap();

        let mask = [true, false, false, false, false];

        for i in [0, 1] {
            let (z, terms) = gated_columns(&p, &mask, i).unwrap();
            assert_eq!(z, 0);
            assert_eq!(terms.collect::<Vec<_>>(), [1, 2]);
        }

        for i in [2, 3, 4] {
            assert!(gated_columns(&p, &mask, i).is_none());
        }

        assert!(gated_columns(&p, &[false; 5], 0).is_none());
    }

    #[test]
    fn shared_triggers_tighten_only_the_relaxation() {
        // One trigger is mandatory. All three require both 3 and 4.
        let entries =
            (0..3).flat_map(|j| [(0, j, 1.), (j + 1, j, -2.), (j + 1, 3, 1.), (j + 1, 4, 1.)]);

        let p = Problem::minimize(
            vec![-3., -2., -1., 10., 10.],
            Csr::from_triplets(4, 5, entries).unwrap(),
            Bounds::new(
                vec![1., 0., 0., 0.],
                vec![1., f64::INFINITY, f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
        )
        .unwrap()
        .with_offset(7.)
        .unwrap();

        let ids = [0, 1, 2, 3, 4];
        let q = aggregate(&p, &ids).unwrap();
        let objective = |p: &Problem| {
            crate::Solver::new_simplex(p, Settings::default())
                .unwrap()
                .solve()
                .objective
        };
        assert!(objective(&p) < objective(&q));
        assert_eq!(objective(&q), 24.);

        for mask in 0..32 {
            let eval = |p: &Problem| {
                super::super::candidate(
                    p,
                    (0..5).map(|j| f64::from(mask >> j & 1)).collect(),
                    &ids,
                    0.,
                )
                .map(|v| v.objective)
            };
            assert_eq!(eval(&p), eval(&q));
        }

        assert!(aggregate(&p, &ids[..4]).is_none());
    }
}
