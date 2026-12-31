//! Reorder an integer model by prices, bounds and incidence.
//!
//! Alternate row and column ranks over the bipartite graph. Each
//! comparison uses the full sorted neighborhood. Symmetric columns
//! can still tie, so this is a search order, never an equality proof.

use super::{Bounds, Csr, Problem, Reduced, Sense};
use std::cmp::Ordering;

// Inputs exclude NaNs. Identify the two representations of zero.
fn key(x: f64) -> u64 {
    if x == 0. {
        1u64 << 63
    } else if x < 0. {
        !x.to_bits()
    } else {
        x.to_bits() ^ (1u64 << 63)
    }
}

fn rank(order: &mut [usize], index: &mut [u32], compare: impl Fn(usize, usize) -> Ordering) -> u32 {
    order.sort_unstable_by(|&i, &j| compare(i, j));
    let mut count = 0;

    for (k, &i) in order.iter().enumerate() {
        count += u32::from(k == 0 || compare(i, order[k - 1]) != Ordering::Equal);
        index[i] = count;
    }
    count
}

fn block(ptr: &[u32], i: usize) -> std::ops::Range<usize> {
    ptr[i] as usize..ptr[i + 1] as usize
}

pub(in crate::pdlp::milp) fn schedule(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Reduced> {
    let n = p.num_vars();
    let m = p.num_rows();
    let b = p.row_bounds();
    let v = p.var_bounds();
    let a = p.constraints();

    if ids.len() != n
        || !(1..=16_000).contains(&n)
        || m > 16_000
        || a.nnz() > 100_000
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || stop()
    {
        return None;
    }

    let costs = |j: usize| {
        (
            key(p.objective()[j] * p.sense().sign()),
            key(v.upper()[j]),
            key(v.lower()[j]),
        )
    };

    let mut rows: Vec<_> = (0..m).collect();
    let mut columns: Vec<_> = (0..n).collect();

    let mut col_rank = vec![0; n];

    let mut row_rank = vec![0; m + 1];
    let mut previous = (
        0,
        rank(&mut columns, &mut col_rank, |i, j| costs(i).cmp(&costs(j))),
    );

    let mut sign = vec![1i8; m];

    let mut ptr = vec![0u32; n + 1];

    for &j in a.col_idx() {
        ptr[j as usize + 1] += 1;
    }
    for j in 0..n {
        ptr[j + 1] += ptr[j];
    }

    // One workspace holds all incident edges. When transposing into
    // column order, the old column ranks can serve as write offsets.
    let mut terms = vec![(0u32, 0u64); a.nnz()];
    let width = a
        .row_ptr()
        .windows(2)
        .map(|p| p[1] - p[0])
        .max()
        .unwrap_or(0);
    let mut scratch = Vec::with_capacity(width as usize);

    let mut headers = vec![(0usize, 0u64, 0u64); m];

    for _ in 0..8 {
        if stop() {
            return None;
        }

        for i in 0..m {
            let (cols, vs) = a.row(i);
            let work = &mut terms[block(a.row_ptr(), i)];
            let direct = (key(b.lower()[i]), key(b.upper()[i]));
            let flipped = (key(-b.upper()[i]), key(-b.lower()[i]));
            let mut choice = direct.cmp(&flipped);

            for (dst, (&j, &x)) in work.iter_mut().zip(cols.iter().zip(vs)) {
                *dst = (
                    col_rank[j as usize],
                    key(if choice == Ordering::Less { -x } else { x }),
                );
            }
            work.sort_unstable();

            if choice == Ordering::Equal {
                scratch.clear();
                scratch.extend(
                    cols.iter()
                        .zip(vs)
                        .map(|(&j, &x)| (col_rank[j as usize], key(-x))),
                );
                scratch.sort_unstable();
                choice = (*work).cmp(scratch.as_slice());

                if choice == Ordering::Less {
                    work.copy_from_slice(&scratch);
                }
            }
            sign[i] = match choice {
                Ordering::Less => -1,
                Ordering::Equal => 0,
                Ordering::Greater => 1,
            };

            let (l, h) = direct.max(flipped);
            headers[i] = (cols.len(), l, h);
        }

        let nr = rank(&mut rows, &mut row_rank, |i, j| {
            headers[i]
                .cmp(&headers[j])
                .then_with(|| terms[block(a.row_ptr(), i)].cmp(&terms[block(a.row_ptr(), j)]))
        });
        col_rank.copy_from_slice(&ptr[..n]);

        for i in 0..m {
            let (js, vs) = a.row(i);

            for (&j, &x) in js.iter().zip(vs) {
                let k = &mut col_rank[j as usize];
                // Until a row and its negation can be distinguished,
                // neither can impose an orientation on the columns.
                let value = if sign[i] == 0 {
                    x.abs()
                } else {
                    x * f64::from(sign[i])
                };
                terms[*k as usize] = (row_rank[i], key(value));
                *k += 1;
            }
        }

        for j in 0..n {
            terms[block(&ptr, j)].sort_unstable();
        }

        let nc = rank(&mut columns, &mut col_rank, |i, j| {
            costs(i)
                .cmp(&costs(j))
                .then_with(|| terms[block(&ptr, i)].cmp(&terms[block(&ptr, j)]))
        });

        if (nr, nc) == previous || (nc as usize == n && nr as usize == m) {
            break;
        }
        previous = (nr, nc);
    }

    drop((ptr, terms, headers));

    if stop() {
        return None;
    }

    let mut index = col_rank;

    for (i, &j) in columns.iter().enumerate() {
        index[j] = i as u32;
    }

    let mut ptr = row_rank;
    ptr.clear();
    ptr.push(0);

    let mut js = Vec::with_capacity(a.nnz());
    let mut vals = Vec::with_capacity(a.nnz());
    let mut lower = Vec::with_capacity(m);
    let mut upper = Vec::with_capacity(m);

    for &i in &rows {
        let (cols, vs) = a.row(i);

        scratch.clear();
        scratch.extend(
            cols.iter()
                .zip(vs)
                .map(|(&j, &c)| (index[j as usize], c.to_bits())),
        );
        scratch.sort_unstable_by_key(|item| item.0);
        let flip = sign[i] < 0
            || sign[i] == 0
                && scratch
                    .first()
                    .is_some_and(|&(_, v)| f64::from_bits(v) < 0.);

        for &(j, x) in &scratch {
            js.push(j);

            let v = f64::from_bits(x);
            vals.push(if flip { -v } else { v });
        }
        ptr.push(js.len() as u32);
        lower.push(if flip { -b.upper()[i] } else { b.lower()[i] });
        upper.push(if flip { -b.lower()[i] } else { b.upper()[i] });
    }

    let matrix = Csr::from_raw_parts(m, n, ptr, js, vals).ok()?;
    let reorder = |q: &[f64]| columns.iter().map(|&j| q[j]).collect();
    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let problem = build(
        reorder(p.objective()),
        matrix,
        Bounds::new(lower, upper).ok()?,
        Bounds::new(reorder(v.lower()), reorder(v.upper())).ok()?,
    )
    .ok()?
    .with_offset(p.offset())
    .ok()?;

    Some(Reduced {
        problem,
        integers: (0..n).collect(),
        columns,
        values: Vec::new(),
        copies: Vec::new(),
        singletons: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::purchases::{Network, network};

    fn permuted(variables: [usize; 5], rows: [usize; 5], reverse: u32) -> Problem {
        let coefficients = [
            [1., 1., 0., 0., 0.],
            [-1., 0., 1., 0., 0.],
            [3., 1., 0., -2., 0.],
            [0., 1., 2., 0., -1.],
            [0., 0., 0., 1., 1.],
        ];

        let bounds = [
            (1., 1.),
            (0., 0.),
            (f64::NEG_INFINITY, 0.),
            (f64::NEG_INFINITY, 0.),
            (1., f64::INFINITY),
        ];

        let mut terms = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();

        for (i, &r) in rows.iter().enumerate() {
            let flip = reverse >> i & 1 != 0;
            let (l, u) = bounds[r];
            lo.push(if flip { -u } else { l });
            hi.push(if flip { -l } else { u });

            for (j, &k) in variables.iter().enumerate() {
                let v = coefficients[r][k];

                if v != 0. {
                    terms.push((i, j, if flip { -v } else { v }));
                }
            }
        }

        let gather = |v: [f64; 5]| variables.map(|k| v[k]).to_vec();

        Problem::maximize(
            gather([0., 0., 0., -3., -4.]),
            Csr::from_triplets(5, 5, terms).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 5], gather([1., 1., 1., 3., 5.])).unwrap(),
        )
        .unwrap()
        .with_offset(0.75)
        .unwrap()
    }

    #[test]
    fn balance_with_tied_initial_prices_has_a_consistent_final_orientation() {
        let ids = [0, 1, 2, 3, 4];
        let base = permuted(ids, ids, 0);
        let direct = schedule(&base, &ids, || false).unwrap();
        assert!(schedule(&base, &ids[..4], || false).is_none());
        assert!(schedule(&base, &ids, || true).is_none());
        let x = [1., 0., 1., 2., 2.];
        let ordered: Vec<_> = direct.columns.iter().map(|&j| x[j]).collect();

        for mask in 0..32 {
            let columns = [3, 2, 4, 0, 1];
            let p = permuted(columns, [2, 4, 0, 3, 1], mask);
            assert_eq!(network(&p), Some(Network::Coupled));
            let mapped = schedule(&p, &ids, || false).unwrap();
            let q = &mapped.problem;
            assert_eq!(q.objective(), direct.problem.objective());
            assert_eq!(q.var_bounds().upper(), direct.problem.var_bounds().upper());
            assert_eq!(q.row_bounds().lower(), direct.problem.row_bounds().lower());
            assert_eq!(q.row_bounds().upper(), direct.problem.row_bounds().upper());

            for i in ids {
                assert_eq!(q.constraints().row(i), direct.problem.constraints().row(i));
            }

            assert_eq!(q.objective_value(&ordered), base.objective_value(&x));
            let full = mapped.expand(&p, ordered.clone());
            assert_eq!(full, columns.map(|j| x[j]));
        }
    }
}
