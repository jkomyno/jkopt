//! Eight variable classes and at most 32 distinct folded rows.
//! Adapted from the discount experiment. Only original LP replay accepts.

use jkopt::{Bounds, Csr, Problem, Solver, Status};
use std::time::Instant;

pub(super) fn fold(
    p: &Problem,
    deadline: Instant,
    setup: &mut std::time::Duration,
) -> Option<(Vec<f64>, Vec<f64>)> {
    const N: usize = 8;
    let now = Instant::now();
    let a = p.constraints();
    let (ptr, col, val) = (a.row_ptr(), a.col_idx(), a.values());
    let b = p.row_bounds();
    let l = p.var_bounds();
    let mut keys = Vec::new();
    let mut group: Vec<u8> = Vec::with_capacity(p.num_vars());
    let mut cost = [0.; N];

    for (j, &c) in p.objective().iter().enumerate() {
        let key = (c, l.lower()[j], l.upper()[j]);
        let g = keys.iter().position(|k| *k == key).unwrap_or_else(|| {
            keys.push(key);
            keys.len() - 1
        });

        if g >= N {
            return None;
        }
        group.push(g as u8);

        cost[g] += c
    }

    let n = keys.len();
    let mut sigs: Vec<([f64; N], f64, f64)> = vec![];
    let mut ids: Vec<u8> = Vec::with_capacity(a.nrows());
    let mut counts = [0.; 32];
    let mut entries = vec![];

    for i in 0..a.nrows() {
        let mut v = [0.; N];

        for k in ptr[i] as usize..ptr[i + 1] as usize {
            v[group[col[k] as usize] as usize] += val[k];
        }
        let sig = (v, b.lower()[i], b.upper()[i]);
        let id = if let Some(id) = sigs
            .iter()
            .position(|s| s.1 == sig.1 && s.2 == sig.2 && s.0 == v)
        {
            id
        } else {
            let id = sigs.len();

            if id >= 32 {
                return None;
            }
            for (g, &val) in v[..n].iter().enumerate() {
                if val != 0. {
                    entries.push((id, g, val))
                }
            }

            sigs.push(sig);

            id
        };
        counts[id] += 1.;
        ids.push(id as u8)
    }

    let m = sigs.len();
    let bounds = |v: &[(_, f64, f64)]| {
        Bounds::new(
            v.iter().map(|t| t.1).collect(),
            v.iter().map(|t| t.2).collect(),
        )
    };
    let small = Problem::minimize(
        cost[..n].to_vec(),
        Csr::from_triplets(m, n, entries).ok()?,
        bounds(&sigs).ok()?,
        Bounds::new(
            keys.iter().map(|t| t.1).collect(),
            keys.iter().map(|t| t.2).collect(),
        )
        .ok()?,
    )
    .ok()?;
    let mut solver = Solver::new_simplex(&small, super::settings(deadline)).ok()?;
    *setup += now.elapsed();
    let z = solver.solve();

    if z.status != Status::Optimal {
        return None;
    }

    let x: Vec<_> = group.iter().map(|&g| z.x[g as usize]).collect();
    let y: Vec<_> = ids
        .iter()
        .map(|&i| z.y[i as usize] / counts[i as usize])
        .collect();

    Some((x, y))
}

// Fit equality prices in row order after the lifted inequality prices.
pub(super) fn project(p: &Problem, y: &mut [f64]) {
    let mut r = p.objective().to_vec();
    let b = p.row_bounds();

    for equal in [false, true] {
        for (i, price) in y.iter_mut().enumerate() {
            if (b.lower()[i] == b.upper()[i]) != equal {
                continue;
            }
            let (cols, a) = p.constraints().row(i);

            if equal {
                let norm: f64 = a.iter().map(|v| v * v).sum();

                if norm > 0. {
                    *price = cols
                        .iter()
                        .zip(a)
                        .map(|(&j, v)| v * r[j as usize])
                        .sum::<f64>()
                        / norm;
                }
            }

            for (&j, &v) in cols.iter().zip(a) {
                r[j as usize] -= v * *price;
            }
        }
    }
}
