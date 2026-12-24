//! Tabu repair for binary choices with an explicit total-cost column.
//! Search on the underlying choice costs. A temporary budget overrun
//! is allowed inside the search, never in the returned incumbent.

use super::{Incumbent, Problem, candidate, random_index};

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    root: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = ids.len();
    let m = p.num_rows();

    if p.num_vars() != n + 1
        || !(16..=4096).contains(&n)
        || m > 2048
        || p.constraints().nnz() > 64_000
        || stop()
    {
        return None;
    }
    let vars = p.var_bounds();
    let total = p.objective().iter().position(|&v| v != 0.)?;

    if p.sense().sign() * p.objective()[total] <= 0.
        || !vars.upper()[total].is_finite()
        || ids
            .iter()
            .any(|&j| p.objective()[j] != 0. || vars.lower()[j] != 0. || vars.upper()[j] != 1.)
    {
        return None;
    }
    let rows = p.row_bounds();
    let a = p.constraints();
    let mut budget = None;

    let mut cost = vec![0i32; n + 1];
    let mut limits = Vec::new();

    let mut columns = vec![Vec::new(); n + 1];
    // Caps keep activities, their changes and the weighted scores
    // within i32. The original floating point model checks every point.
    let side = |v: f64| {
        let v = v.clamp(-1e6, 1e6);
        (v.fract() == 0.).then_some(v as i32)
    };

    for i in 0..m {
        let (cols, values) = a.row(i);

        if let Ok(k) = cols.binary_search(&(total as u32)) {
            if budget.replace(i).is_some()
                || rows.lower()[i] != 0.
                || rows.upper()[i] != 0.
                || values[k] != -1.
                || cols.len() != n + 1
            {
                return None;
            }
            for &j in ids {
                if !(1. ..=1e6).contains(&values[j]) {
                    return None;
                }
                cost[j] = side(values[j])?;
            }

            continue;
        }

        let r = limits.len();
        limits.push((side(rows.lower()[i])?, side(rows.upper()[i])?));

        for (&j, &v) in cols.iter().zip(values) {
            if v.abs() > 64. {
                return None;
            }
            columns[j as usize].push((r, side(v)?));
        }
    }
    budget?;

    let count = ids.iter().map(|&j| root[j]).sum::<f64>();

    if count < 1. || count > n as f64 / 2. {
        return None;
    }
    let average = root[total] / count;
    let pool: Vec<_> = ids
        .iter()
        .copied()
        .filter(|&j| root[j] > 1e-8 || f64::from(cost[j]) < 1.5 * average)
        .collect();

    if pool.is_empty() {
        return None;
    }

    let mut x = vec![0.; n + 1];

    let mut activity = vec![0; limits.len()];
    let mut value = 0i64;

    for &j in &pool {
        if root[j] > 0.5 {
            x[j] = 1.;
            value += i64::from(cost[j]);

            for &(i, a) in &columns[j] {
                activity[i] += a;
            }
        }
    }

    let error = |i: usize, v: i32| (limits[i].0 - v).max(v - limits[i].1).max(0);
    let mut residual: i64 = activity
        .iter()
        .enumerate()
        .map(|(i, &r)| i64::from(error(i, r)))
        .sum();

    let mut weight = vec![5i32; limits.len()];

    let mut tabu = vec![0; n + 1];
    let mut random = random_index(12345678);
    let mut best = None;
    let mut cutoff = vars.upper()[total].floor();
    let work = pool.iter().map(|&j| columns[j].len() + 1).sum::<usize>() + m;

    for step in 0..(96_000_000 / work).min(25_000) {
        if step % 32 == 0 && stop() {
            break;
        }

        let mut pick = None;
        let mut score = i32::MAX;

        for &j in &pool {
            if tabu[j] > step {
                continue;
            }
            let d = if x[j] == 0. { 1 } else { -1 };
            let mut delta = d * cost[j];

            for &(i, a) in &columns[j] {
                let v = activity[i];
                delta += weight[i] * (error(i, v + d * a) - error(i, v));
            }
            if delta < score || (delta == score && random(2) == 0) {
                pick = Some((j, d));
                score = delta;
            }
        }
        let Some((j, d)) = pick else {
            break;
        };

        // Raise prices on violated rows at a local minimum. Decay
        // older prices so previously tight rows can be revisited.
        if score >= 0 {
            for (i, w) in weight.iter_mut().enumerate() {
                *w += 2 * error(i, activity[i]).min(1);
            }
        }

        if step % 100 == 99 {
            for w in &mut weight {
                *w = *w * 9 / 10;
            }
        }

        value += i64::from(d * cost[j]);
        x[j] += f64::from(d);
        tabu[j] = step + 2 + random(6);

        for &(i, a) in &columns[j] {
            let v = activity[i];
            activity[i] += a * d;
            residual += i64::from(error(i, activity[i]) - error(i, v));
        }
        if residual == 0 && value as f64 <= cutoff {
            x[total] = value as f64;

            if let Some(point) = candidate(p, x.clone(), ids, 0.) {
                best = Some(point);
                cutoff = value as f64 - 1.;
            }
        }
    }

    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn total_is_rebuilt_from_the_selected_items_and_checked_against_the_cap() {
        let ids: Vec<_> = (0..16).collect();
        let mut cost = vec![0.; 17];
        cost[16] = 1.;
        let mut hi = vec![1.; 17];
        hi[16] = 2.;
        let entries = (0..16)
            .flat_map(|j| [(0, j, 1.), (1, j, if j < 2 { 1. } else { 3. })])
            .chain([(1, 16, -1.)]);

        let mut p = Problem::minimize(
            cost,
            Csr::from_triplets(2, 17, entries).unwrap(),
            Bounds::equal_to(vec![2., 0.]).unwrap(),
            Bounds::new(vec![0.; 17], hi.clone()).unwrap(),
        )
        .unwrap();

        let mut root = vec![0.125; 17];
        root[16] = 5.5;
        let stop = std::cell::Cell::new(0);
        let point = trial(&p, &ids, &root, || {
            stop.set(stop.get() + 1);
            stop.get() > 6
        })
        .unwrap();
        assert_eq!(point.x[16], 2.);
        assert_eq!(point.violation, 0.);
        hi[16] = 1.;
        p.set_var_bounds(Bounds::new(vec![0.; 17], hi).unwrap())
            .unwrap();
        assert!(
            trial(&p, &ids, &root, || {
                stop.set(stop.get() + 1);
                stop.get() > 12
            })
            .is_none()
        );
    }
}
