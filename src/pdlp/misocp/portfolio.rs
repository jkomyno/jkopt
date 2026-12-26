//! Sparse simplex portfolios with affine risk limits ||V x|| <= r'x - b.
//! Get a feasible mix on small supports, then bound all supports with
//! a separating direction for the tightest risk limit.

mod search;

use super::{Problem, Search, seed::equality};

const MAX_SUPPORT: usize = 20;

struct Risk {
    gram: Vec<f64>,
    floor: f64,
    copies: Vec<(usize, usize)>,
}

impl Risk {
    fn exposure(&self, n: usize, ids: &[usize], weights: &[f64]) -> f64 {
        let mut variance = 0.;

        for (&i, &a) in ids.iter().zip(weights) {
            for (&j, &b) in ids.iter().zip(weights) {
                variance += a * b * self.gram[i * n + j];
            }
        }
        variance.max(0.).sqrt() + self.floor
    }
}

struct Mix {
    ids: Vec<usize>,
    weights: Vec<f64>,
    value: f64,
}

fn risk(
    p: &Problem,
    rows: core::ops::Range<usize>,
    index: &[Option<usize>],
    returns: &[f64],
    eq: &[Option<usize>],
) -> Option<Risk> {
    let n = returns.len();
    let mut gram = vec![0.; n * n];
    let mut copies = Vec::new();
    let mut floor = 0.;

    for (k, i) in rows.enumerate() {
        let ([j], [1.]) = p.constraints().row(i) else {
            return None;
        };
        let j = *j as usize;

        if index[j].is_some() {
            return None;
        }
        let r = eq[j]?;
        let rhs = equality(p, r)?;
        copies.push((j, r));
        let (cols, a) = p.constraints().row(r);

        let mut v = vec![0.; n];

        for (&c, &w) in cols.iter().zip(a) {
            if c as usize != j {
                if w != 0. && !(w * w).is_normal() {
                    return None;
                }
                v[index[c as usize]?] = w;
            }
        }

        if k == 0 {
            if v != returns {
                return None;
            }

            floor = rhs;
        } else {
            if rhs != 0. {
                return None;
            }

            for (row, &a) in gram.chunks_exact_mut(n).zip(&v) {
                for (entry, b) in row.iter_mut().zip(&v) {
                    *entry += a * b;
                }
            }
        }
    }

    if gram.iter().any(|entry| !entry.is_finite()) {
        return None;
    }

    Some(Risk {
        gram,
        floor,
        copies,
    })
}

// Solve Q u = 1, Q v = r on the support. The minimum variance for
// return R is 1/A + (R-B/A)^2/D. The right endpoint is a quadratic root.
fn frontier(risk: &Risk, ret: &[f64], ids: &[usize]) -> Option<Vec<f64>> {
    let n = ids.len();
    let mut mat = vec![0.; n * n];

    let mut u = vec![1.; n];
    let mut v: Vec<_> = ids.iter().map(|&j| ret[j]).collect();

    for (i, &j) in ids.iter().enumerate() {
        for (k, &l) in ids.iter().enumerate() {
            mat[i * n + k] = risk.gram[j * ret.len() + l];
        }
        // Regularize a cash asset with zero variance.
        mat[i * n + i] += 1e-10;
    }
    for i in 0..n {
        let d = mat[i * n + i];

        if d <= 0. {
            return None;
        }
        for k in i + 1..n {
            let f = mat[k * n + i] / d;

            for j in i + 1..n {
                mat[k * n + j] -= f * mat[i * n + j];
            }
            u[k] -= f * u[i];
            v[k] -= f * v[i];
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            u[i] -= mat[i * n + j] * u[j];
            v[i] -= mat[i * n + j] * v[j];
        }
        u[i] /= mat[i * n + i];
        v[i] /= mat[i * n + i];
    }
    let a = u.iter().sum::<f64>();
    let mean = v.iter().sum::<f64>() / a;
    let mut d = 0.;

    for (i, &j) in ids.iter().enumerate() {
        v[i] -= mean * u[i];
        d += v[i] * (ret[j] - mean);
    }

    let h = mean - risk.floor - 1e-10;

    if d <= 0. || d >= 1. {
        return None;
    }
    let delta = (d * h + (d * (h * h - (1. - d) / a)).sqrt()) / (1. - d);
    let mut x: Vec<_> = u
        .iter()
        .zip(v)
        .map(|(z, w)| z / a + delta * w / d)
        .collect();
    let sum = x.iter().sum::<f64>();

    for w in &mut x {
        *w /= sum;
    }

    x.iter().all(|w| *w > 0.).then_some(x)
}

fn improve(best: &mut Mix, ids: &[usize], risks: &[Risk], ret: &[f64]) {
    for risk in risks {
        let weights = if ids.len() == 1 {
            vec![1.]
        } else if let Some(x) = frontier(risk, ret, ids) {
            x
        } else {
            continue;
        };

        let value = ids
            .iter()
            .zip(&weights)
            .map(|(&i, w)| ret[i] * w)
            .sum::<f64>();

        if value <= best.value + 1e-12 {
            continue;
        }

        if risks
            .iter()
            .all(|q| q.exposure(ret.len(), ids, &weights) <= value + 1e-11)
        {
            *best = Mix {
                ids: ids.to_vec(),
                weights,
                value,
            };
        }
    }
}

pub(super) fn solve(
    p: &Problem,
    ints: &[usize],
    tol: f64,
    budget: u64,
    stop: impl Fn() -> bool,
) -> Option<Search> {
    let n = ints.len();

    if !(2..=256).contains(&n)
        || p.cones().len() > 4
        || p.cones().iter().any(|c| {
            c.offset().len() < 2 || c.offset().len() > 512 || c.offset().iter().any(|&v| v != 0.)
        })
    {
        return None;
    }
    let mut gate = vec![None; p.num_vars()];

    for (i, &j) in ints.iter().enumerate() {
        gate[j] = Some(i);
    }

    let mut assets = vec![None; n];

    let mut eq = vec![None; p.num_vars()];
    let mut cap = None;

    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);
        let h = p.row_bounds().upper()[r];

        if equality(p, r).is_some() {
            for (&j, &v) in cols.iter().zip(a) {
                if v == -1. {
                    eq[j as usize] = Some(r);
                }
            }
        } else if h == 0.
            && let ([i, j], [v, w]) = (cols, a)
        {
            let (i, j) = match (*v, *w) {
                (1., -1.) => (*i, *j),
                (-1., 1.) => (*j, *i),
                _ => continue,
            };

            if let Some(k) = gate[j as usize] {
                assets[k] = Some(i as usize);
            }
        } else if cols.len() == n
            && cols.iter().all(|&j| gate[j as usize].is_some())
            && a.iter().all(|&v| v == 1.)
        {
            cap = Some(h as usize);
        }
    }

    let limit = cap?.min(n);

    if !(1..=MAX_SUPPORT).contains(&limit) {
        return None;
    }

    let assets = assets.into_iter().collect::<Option<Vec<_>>>()?;
    let ret: Vec<_> = assets
        .iter()
        .map(|&j| -p.sense().sign() * p.objective()[j])
        .collect();

    let mut index = vec![None; p.num_vars()];

    for (i, &j) in assets.iter().enumerate() {
        if index[j].replace(i).is_some() || gate[j].is_some() || p.var_bounds().lower()[j] < 0. {
            return None;
        }
    }

    // Nonnegative weights with x_i <= z_i and integer z_i need a distinct
    // gate for each positive weight. No other column may change the return.
    let simplex = (0..p.num_rows()).any(|r| {
        let (cols, a) = p.constraints().row(r);
        equality(p, r) == Some(1.)
            && cols.len() == n
            && cols.iter().all(|&j| index[j as usize].is_some())
            && a.iter().all(|&v| v == 1.)
    });

    if !simplex
        || p.objective().iter().enumerate().any(|(j, &c)| {
            c != 0.
                && index[j].is_none()
                && (p.var_bounds().lower()[j] != 0. || p.var_bounds().upper()[j] != 0.)
        })
    {
        return None;
    }

    let mut risks = Vec::new();

    for c in p.cones() {
        if stop() {
            return None;
        }

        risks.push(risk(p, c.rows(), &index, &ret, &eq)?);
    }

    let mut best = Mix {
        ids: vec![],
        weights: vec![],
        value: f64::NEG_INFINITY,
    };

    for _ in 0..limit * 2 {
        let old = best.ids.clone();
        let mut trial = old.clone();

        if old.len() < limit {
            for j in 0..n {
                if old.contains(&j) {
                    continue;
                }
                trial.push(j);
                improve(&mut best, &trial, &risks, &ret);
                trial.pop();
            }
        }
        if best.ids == old {
            for i in 0..old.len() {
                if stop() {
                    break;
                }

                for j in 0..n {
                    if old.contains(&j) {
                        continue;
                    }
                    trial[i] = j;
                    improve(&mut best, &trial, &risks, &ret);
                }
                trial[i] = old[i];
            }
        }
        if best.ids == old || stop() {
            break;
        }
    }
    if best.ids.is_empty() {
        return None;
    }

    let sign = p.sense().sign();
    let margin = 0.8 * tol * (best.value - sign * p.offset()).abs().max(1.);
    let (upper, nodes) = search::bound(&risks, &ret, &mut best, limit, margin, budget, stop);

    let mut x = vec![0.; p.num_vars()];

    for (&i, w) in best.ids.iter().zip(best.weights) {
        x[assets[i]] = w;
        x[ints[i]] = 1.;
    }

    for risk in risks {
        for (j, r) in risk.copies {
            let (cols, a) = p.constraints().row(r);
            x[j] = cols
                .iter()
                .zip(a)
                .map(|(&k, v)| x[k as usize] * v)
                .sum::<f64>()
                - p.row_bounds().upper()[r];
        }
    }

    Some(Search {
        point: Some(x),
        bound: Some(sign * (sign * p.offset() - upper).next_down()),
        nodes,
    })
}
