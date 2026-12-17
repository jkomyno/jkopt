//! Minimize an affine sum of parities of binary inputs. Four triangle
//! inequalities force the third value when two inputs are known bits.
//! Ignoring other constraints gives a relaxation. A matching original
//! point is required before returning an optimum.

use super::{Incumbent, Problem, candidate};
use std::collections::BTreeMap;

fn minimize(terms: &[(u64, i64)], stop: impl Fn() -> bool) -> Option<u64> {
    let mut groups = Vec::<u64>::new();

    for &(mut mask, _) in terms {
        if mask == 0 {
            continue;
        }

        groups.retain(|&g| {
            if g & mask == 0 {
                true
            } else {
                mask |= g;
                false
            }
        });
        groups.push(mask);
    }

    let mut answer = 0;
    let mut work = 4_000_000usize;

    for g in groups {
        if g.count_ones() > 18 {
            return None;
        }

        let local: Vec<_> = terms.iter().copied().filter(|&(m, _)| m & g != 0).collect();
        work = work.checked_sub(local.len() << g.count_ones())?;
        let mut best = (i64::MAX, 0);
        let mut bits = g;

        loop {
            if stop() {
                return None;
            }

            let cost = local
                .iter()
                .map(|&(mask, c)| i64::from((mask & bits).count_ones() & 1) * c)
                .sum::<i64>();
            best = best.min((cost, bits));

            if bits == 0 {
                break;
            }
            bits = (bits - 1) & g;
        }

        answer |= best.1;
    }

    Some(answer)
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();
    let bounds = p.row_bounds();
    let vars = p.var_bounds();

    if !(2..=64).contains(&ids.len())
        || n <= ids.len()
        || n > 2048
        || p.num_rows() > 8192
        || p.constraints().nnz() > 65536
        || p.offset() != 0.
        || p.sense() != crate::Sense::Minimize
        || stop()
    {
        return None;
    }

    let mut priced = (0..n).filter(|&j| p.objective()[j] != 0.);
    let h = priced.next()?;

    if priced.next().is_some() || p.objective()[h] != 1. || ids.contains(&h) {
        return None;
    }

    let mut masks = vec![None; n];

    for (i, &j) in ids.iter().enumerate() {
        if vars.lower()[j] != 0. || vars.upper()[j] != 1. {
            return None;
        }
        masks[j] = Some(1u64 << i);
    }

    let mut triples = BTreeMap::new();
    let mut copies = Vec::new();
    let mut objective = None;

    for i in 0..p.num_rows() {
        let (cols, vs) = p.constraints().row(i);
        let hi = bounds.upper()[i];

        if bounds.lower()[i] == hi {
            if cols.contains(&(h as u32)) {
                objective = Some(i);
            } else if let ([a, b], [x, y]) = (cols, vs)
                && hi == 0.
                && x.abs() == 1.
                && *x == -*y
            {
                copies.push((*a as usize, *b as usize));
            }
        } else if let ([a, b, c], [x, y, z]) = (cols, vs) {
            let sign = if hi.is_finite() { 1. } else { -1. };
            let rhs = if sign > 0. { hi } else { -bounds.lower()[i] };
            let flag = match (sign * x, sign * y, sign * z, rhs) {
                (1., -1., -1., 0.) => 1,
                (-1., 1., -1., 0.) => 2,
                (-1., -1., 1., 0.) => 4,
                (1., 1., 1., 2.) => 8,
                _ => continue,
            };

            *triples
                .entry([*a as usize, *b as usize, *c as usize])
                .or_insert(0u8) |= flag;
        }
    }

    let i = objective?;
    let gates: Vec<_> = triples
        .into_iter()
        .filter_map(|(t, f)| (f == 15).then_some(t))
        .collect();

    if gates.is_empty() {
        return None;
    }
    for _ in 0..64 {
        if stop() {
            return None;
        }

        let mut changed = false;

        for &(j, k) in &copies {
            if masks[j].is_some() != masks[k].is_some() {
                masks[j] = masks[j].or(masks[k]);
                masks[k] = masks[j];
                changed = true;
            }
        }
        for &[a, b, c] in &gates {
            for (j, k, l) in [(a, b, c), (b, c, a), (c, a, b)] {
                if let (None, Some(x), Some(y)) = (masks[j], masks[k], masks[l]) {
                    masks[j] = Some(x ^ y);
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }

    // The exact objective is integral with magnitude below 2^53.
    let small = |v: f64| (v.fract() == 0. && v.abs() <= 1e9).then_some(v as i64);
    let (cols, vs) = p.constraints().row(i);
    let scale = small(vs[cols.binary_search(&(h as u32)).ok()?])?;

    if scale.abs() != 1 {
        return None;
    }

    let mut terms = Vec::new();

    for (&j, &v) in cols.iter().zip(vs) {
        if j as usize != h {
            terms.push((masks[j as usize]?, -scale * small(v)?));
        }
    }
    let bits = minimize(&terms, stop)?;
    let value = |mask: u64| i64::from((mask & bits).count_ones() & 1);
    let lower = scale * small(bounds.upper()[i])?
        + terms.iter().map(|&(mask, c)| value(mask) * c).sum::<i64>();

    let mut x: Vec<_> = masks
        .into_iter()
        .map(|m| value(m.unwrap_or(0)) as f64)
        .collect();
    x[h] = lower as f64;

    candidate(p, x, ids, 0.)
        .filter(|point| point.violation == 0. && point.objective == lower as f64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn only_a_complete_gate_can_determine_the_affine_objective() {
        // h = 2 - (x XOR y)
        let model = |rhs| {
            Problem::minimize(
                vec![0., 0., 0., 1.],
                Csr::from_triplets(
                    5,
                    4,
                    [
                        (0, 0, -1.),
                        (0, 1, -1.),
                        (0, 2, 1.),
                        (1, 0, 1.),
                        (1, 1, 1.),
                        (1, 2, 1.),
                        (2, 0, -1.),
                        (2, 1, 1.),
                        (2, 2, 1.),
                        (3, 0, 1.),
                        (3, 1, -1.),
                        (3, 2, 1.),
                        (4, 2, 1.),
                        (4, 3, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 0., 0., 2.],
                    vec![0., rhs, f64::INFINITY, f64::INFINITY, 2.],
                )
                .unwrap(),
                Bounds::new(vec![0.; 4], vec![1., 1., 1., 2.]).unwrap(),
            )
            .unwrap()
        };
        assert_eq!(solve(&model(2.), &[0, 1], || false).unwrap().objective, 1.);
        assert!(solve(&model(3.), &[0, 1], || false).is_none());
    }

    #[test]
    fn merging_components_matches_exhaustive_enumeration() {
        let terms = [(3, -7), (12, 4), (6, -3), (32, -4), (0, -5), (9, 2)];
        let cost = |bits: u64| {
            terms
                .iter()
                .map(|&(mask, c)| i64::from((bits & mask).count_ones() & 1) * c)
                .sum::<i64>()
        };

        let bits = minimize(&terms, || false).unwrap();
        assert_eq!(cost(bits), (0..64).map(cost).min().unwrap());
        assert!(minimize(&terms, || true).is_none());
        assert!(minimize(&[(u64::MAX, 1)], || false).is_none());
    }
}
