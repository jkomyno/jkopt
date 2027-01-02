//! Interchangeable integral columns have an interval of attainable signed totals.
//! Search that interval once and distribute any answer across the original boxes.

use super::{Bounds, Csr, MAX, Problem, Reduced, Sense};

pub(super) struct Member {
    pub(super) column: u32,
    pub(super) total: u32,
    reverse: bool,
}

impl Member {
    pub(super) fn signed(&self, x: f64) -> f64 {
        if self.reverse { -x } else { x }
    }
}

pub(super) fn distribute(
    group: &[Member],
    columns: &[usize],
    p: &Problem,
    x: &mut [f64],
    values: &mut [f64],
) {
    let b = p.var_bounds();

    // Set every removed column to its smallest contribution. Distribute
    // the excess while leaving at least the retained column's minimum.
    for m in group {
        let j = m.column as usize;
        let v = if m.reverse {
            b.upper()[j].floor()
        } else {
            b.lower()[j].ceil()
        };
        x[m.total as usize] -= m.signed(v);
        values[j] = v;
    }
    for m in group {
        let j = m.column as usize;
        let k = m.total as usize;
        let width = b.upper()[j].floor() - b.lower()[j].ceil();
        let delta = width.min(x[k] - b.lower()[columns[k]].ceil());
        values[j] += m.signed(delta);
        x[k] -= delta;
    }
}

fn fold(value: f64) -> u32 {
    let b = value.abs().to_bits();
    b as u32 ^ (b >> 32) as u32
}

// Rebuilding the rows and restarting presolve costs several sparse passes.
// Require savings above one eighth of both dimensions of the work (columns
// and entries), even after discarding all false positives.
const PASSES: usize = 8;

fn groups(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<(Vec<Member>, usize)> {
    let n = p.num_vars();
    let a = p.constraints();
    let b = p.var_bounds();

    if ids.len() < 2
        || ids.len() <= n / PASSES
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || stop()
    {
        return None;
    }

    // A compact screening key is only a way to find candidates.
    // Verify every signed row and price in full before changing the model.
    let mut stack;
    let mut heap;
    let keys = if n <= 32 {
        stack = [(0u32, 0u32); 32];
        &mut stack[..n]
    } else {
        heap = vec![(0u32, 0u32); n];
        &mut heap[..]
    };

    for i in 0..a.nrows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, vals) = a.row(i);

        for (&j, &v) in cols.iter().zip(vals) {
            let h = &mut keys[j as usize].0;
            *h = h.rotate_left(7).wrapping_add(i as u32 + 1) ^ fold(v);
        }
    }

    // Each total, residual and increment stays an exact integer in f64.
    let bound = (MAX / 4. / ids.len() as f64).floor();

    // Use the second word as a bit set before sorting. A collision
    // can only overestimate the number of duplicate columns.
    let mut duplicates = 0;

    for &j in ids {
        keys[j].0 ^= fold(p.objective()[j]).rotate_left(11);
        let q = keys[j].0.wrapping_mul(0x9e37_79b9);
        let h = q ^ (q >> 16);
        let block = &mut keys[((h as u64 * n as u64) >> 32) as usize].1;
        let flag = 1 << (h % 32);
        duplicates += usize::from(*block & flag != 0);
        *block |= flag;
    }

    if duplicates <= n / PASSES || stop() {
        return None;
    }

    for col in &mut *keys {
        col.1 = 0;
    }
    for &j in ids {
        let l = b.lower()[j].ceil();
        let u = b.upper()[j].floor();

        if l < u && l >= -bound && u <= bound {
            keys[j].1 = j as u32 + 1;
        }
    }

    let mut used = 0;

    for j in 0..n {
        if keys[j].1 != 0 {
            keys[used] = keys[j];
            used += 1;
        }
    }
    let keys = &mut keys[..used];
    keys.sort_unstable();
    let count = keys.windows(2).filter(|w| w[0].0 == w[1].0).count();

    if count <= n / PASSES || stop() {
        return None;
    }

    // Many duplicate columns can occur only in short rows. Count their
    // entries before allocating the transpose used for exact comparisons.
    let mut removable = vec![0_u64; n.div_ceil(64)];

    for pair in keys.windows(2) {
        if pair[0].0 == pair[1].0 {
            let j = pair[1].1 as usize - 1;
            removable[j / 64] |= 1 << (j % 64);
        }
    }

    let quota = a.nnz() / PASSES;

    if a.col_idx()
        .iter()
        .filter(|&&j| removable[j as usize / 64] & (1 << (j % 64)) != 0)
        .nth(quota)
        .is_none()
        || stop()
    {
        return None;
    }

    drop(removable);

    let c = a.transpose();

    let mut totals = Vec::with_capacity(count);
    let price = p.objective();
    let mut removed = 0;

    for group in keys.chunk_by(|a, b| a.0 == b.0).filter(|g| g.len() > 1) {
        if stop() {
            return None;
        }

        let k = group[0].1 as usize - 1;
        let (rows, v) = c.row(k);

        if rows.is_empty() {
            continue;
        }

        for (pos, &(_, id)) in group[1..].iter().enumerate() {
            if pos % 1024 == 0 && stop() {
                return None;
            }

            let j = id as usize - 1;
            let (r, w) = c.row(j);

            if r != rows {
                continue;
            }

            let reverse = if price[j] != 0. {
                price[k] != price[j]
            } else {
                v != w
            };

            let member = Member {
                column: j as u32,
                total: k as u32,
                reverse,
            };

            if price[k] != member.signed(price[j])
                || !v.iter().zip(w).all(|(&x, &y)| x == member.signed(y))
            {
                continue;
            }

            removed += w.len();
            totals.push(member);
        }
    }

    drop(c);

    if totals.len() <= n / PASSES || removed <= a.nnz() / PASSES || stop() {
        return None;
    }

    Some((totals, removed))
}

pub(in crate::pdlp::milp) fn aggregate(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Reduced> {
    let (mut totals, removed) = groups(p, ids, &stop)?;
    let a = p.constraints();
    let b = p.var_bounds();
    let n = p.num_vars();
    let mut index = vec![0u32; n];

    for m in &totals {
        index[m.column as usize] = u32::MAX;
    }
    let mut columns = Vec::with_capacity(n - totals.len());

    for (j, id) in index.iter_mut().enumerate() {
        if *id != u32::MAX {
            *id = columns.len() as u32;
            columns.push(j);
        }
    }

    let pick = |v: &[f64]| columns.iter().map(|&j| v[j]).collect::<Vec<_>>();
    let mut lo = pick(b.lower());
    let mut hi = pick(b.upper());

    for m in &mut totals {
        m.total = index[m.total as usize];
        let k = m.total as usize;
        let j = m.column as usize;
        let l = m.signed(b.lower()[j].ceil());
        let u = m.signed(b.upper()[j].floor());
        lo[k] = lo[k].ceil() + l.min(u);
        hi[k] = hi[k].floor() + l.max(u);
    }

    let mut ptr = Vec::with_capacity(a.nrows() + 1);
    let mut jnew = Vec::with_capacity(a.nnz() - removed);
    let mut vals = Vec::with_capacity(a.nnz() - removed);

    ptr.push(0);

    for i in 0..a.nrows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (js, v) = a.row(i);

        for (&j, &x) in js.iter().zip(v) {
            let k = index[j as usize];

            if k != u32::MAX {
                jnew.push(k);
                vals.push(x);
            }
        }
        ptr.push(jnew.len() as u32);
    }

    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let problem = build(
        pick(p.objective()),
        Csr::from_raw_parts(a.nrows(), columns.len(), ptr, jnew, vals).ok()?,
        p.row_bounds().clone(),
        Bounds::new(lo, hi).ok()?,
    )
    .ok()?
    .with_offset(p.offset())
    .ok()?;

    let integers = ids
        .iter()
        .map(|&j| index[j])
        .filter(|&j| j != u32::MAX)
        .map(|k| k as usize)
        .collect();

    Some(Reduced {
        problem,
        integers,
        columns,
        restore: super::Restore::Totals(totals),
    })
}

#[cfg(test)]
mod tests {
    use super::super::super::candidate;
    use super::*;
    use crate::{MilpStatus, Settings, solve_milp};

    #[test]
    fn signed_totals_cover_every_integer_and_keep_continuous_copies() {
        let ids = [4, 3, 0, 2, 1];

        for build in [Problem::minimize as fn(_, _, _, _) -> _, Problem::maximize] {
            let p = build(
                vec![3., -3., 3., 0., 0., 2., 3.],
                Csr::from_triplets(
                    2,
                    7,
                    [
                        (0, 0, 1.),
                        (0, 1, -1.),
                        (0, 2, 1.),
                        (0, 3, -2.),
                        (0, 4, 2.),
                        (0, 6, 1.),
                        (1, 0, 3.),
                        (1, 1, -3.),
                        (1, 2, 3.),
                        (1, 5, 4.),
                        (1, 6, 3.),
                    ],
                )
                .unwrap(),
                Bounds::at_most(vec![0., 100.]).unwrap(),
                Bounds::new(
                    vec![-1.2, 1.2, -3.4, 0., -2.2, -3., -1.],
                    vec![2.4, 4.7, -1.7, 2., -0.4, 3., 1.],
                )
                .unwrap(),
            )
            .unwrap()
            .with_offset(-0.25)
            .unwrap();
            let r = aggregate(&p, &ids, || false).unwrap();
            assert_eq!(r.columns, [0, 3, 5, 6]);
            assert_eq!(r.integers, [1, 0]);
            assert_eq!(r.problem.var_bounds().lower(), [-8., 1., -3., -1.]);
            assert_eq!(r.problem.var_bounds().upper(), [-2., 4., 3., 1.]);

            for total in -8..=-2 {
                for other in 1..=4 {
                    let free = vec![f64::from(total), f64::from(other), 0.125, -0.5];
                    let x = aggregate(&p, &ids, || false)
                        .unwrap()
                        .expand(&p, free.clone());
                    let lifted = candidate(&p, x, &ids, 0.).unwrap();
                    let projected = r.restrict(&lifted).unwrap();
                    assert_eq!(projected.x, free);
                    assert_eq!(projected.objective, lifted.objective);
                }
            }

            let solution = solve_milp(&p, &ids, Settings::default(), 100).unwrap();
            assert_eq!(solution.status, MilpStatus::Optimal);
            let objective = if p.sense() == Sense::Minimize {
                -33.25
            } else {
                2.75
            };
            assert_eq!(solution.incumbent.unwrap().objective, objective);
        }
    }

    #[test]
    fn reject_inconsistent_signs_inexact_prices_and_unsafe_domains() {
        let make = |price, coef, bound| {
            Problem::minimize(
                vec![1., price],
                Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, -1.), (1, 0, 2.), (1, 1, coef)])
                    .unwrap(),
                Bounds::at_most(vec![1., 3.]).unwrap(),
                Bounds::new(vec![0.; 2], vec![2., bound]).unwrap(),
            )
            .unwrap()
        };
        let ok = make(-1., -2., 2.);
        assert!(aggregate(&ok, &[0, 1], || false).is_some());
        assert!(aggregate(&ok, &[0], || false).is_none());
        assert!(aggregate(&ok, &[0, 1], || true).is_none());

        for p in [
            make(1., -2., 2.),
            make(-1., 2., 2.),
            make((-1_f64).next_up(), -2., 2.),
            make(-1., -2., MAX),
            make(-1., -2., f64::INFINITY),
        ] {
            assert!(aggregate(&p, &[0, 1], || false).is_none());
        }
    }
}
