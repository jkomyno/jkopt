//! Exclude the all-rewards face by proving that mutually separated
//! coordinates cannot fit in their combined interval.

mod placement;

pub(super) use placement::solve;

use super::{Incumbent, Problem, jump};
use std::collections::BTreeMap;

struct Row {
    terms: BTreeMap<usize, i64>,
    rhs: i64,
}

const MAX: i64 = 100_000_000;

impl Row {
    // Each pivot is ±1. Cap every reduced entry at MAX, so each
    // multiply-subtract is bounded by MAX² + MAX.
    fn reduce(&mut self, basis: &[(usize, Self)]) -> Option<()> {
        for (j, row) in basis {
            let Some(&v) = self.terms.get(j) else {
                continue;
            };
            let m = v * row.terms[j];
            self.rhs -= m * row.rhs;

            if self.rhs.abs() > MAX {
                return None;
            }

            for (&k, &a) in &row.terms {
                let x = self.terms.entry(k).or_default();
                *x -= m * a;

                if x.abs() > MAX {
                    return None;
                }
                if *x == 0 {
                    self.terms.remove(&k);
                }
            }
        }
        Some(())
    }
}

// Removing every improving assignment from the cheapest box face
// raises the lower bound by at least the smallest nonzero price.
// Prices and offsets fit in MAX, so the sum of at most 2,049 terms
// is an exact integer both here and in the original objective.
fn price(p: &Problem, ids: &[usize], cost: Option<f64>, stop: &impl Fn() -> bool) -> Option<f64> {
    let n = p.num_vars();
    let vars = p.var_bounds();
    let rows = p.row_bounds();
    let sign = p.sense().sign();

    if n > 2048
        || ids.len() >= n
        || n - ids.len() > 128
        || p.num_rows() > 8192
        || p.offset().abs() > MAX as f64
        || p.offset().fract() != 0.
        || stop()
    {
        return None;
    }
    let mut sum = (sign * p.offset()) as i64;
    let mut least = MAX;
    let mut priced = 0;

    // Check eligibility before building the elimination tables. Several
    // mixed models have a price only on the continuous columns.
    for &j in ids {
        let c = sign * p.objective()[j];

        if vars.lower()[j] != 0. || vars.upper()[j] != 1. || c.fract() != 0. || c.abs() > MAX as f64
        {
            return None;
        }
        if c != 0. {
            priced += 1;
            sum += (c as i64).min(0);
            least = least.min(c.abs() as i64);
        }
    }

    // Any improvement must use every priced bit at its cheaper end.
    let lower = (sum + least) as f64;

    if priced == 0
        || cost.is_some_and(|v| sign * v != lower)
        || p.objective().iter().filter(|&&c| c != 0.).count() != priced
    {
        return None;
    }

    let binary = super::binary_mask(vars, ids)?;
    let mut basis = Vec::new();
    let mut choices = Vec::new();

    let mut arcs = vec![None; n];

    let mut lo = vec![-MAX; n];

    let mut hi = vec![MAX; n];

    let mut bounded = vec![(false, false); n];

    for equality in [true, false] {
        for i in 0..p.num_rows() {
            if i % 64 == 0 && stop() {
                return None;
            }
            let (l, h) = (rows.lower()[i], rows.upper()[i]);
            let (u, side) = if h.is_finite() { (h, 1) } else { (-l, -1) };

            if (l == h) != equality || u.abs() > MAX as f64 || u.fract() != 0. {
                continue;
            }

            let (cols, v) = p.constraints().row(i);

            if cols.len() > 64 || v.iter().any(|a| a.fract() != 0. || a.abs() > MAX as f64) {
                continue;
            }

            // Apply all fixed prices in one pass over the row. This
            // also avoids a separate one-entry equation for each
            // priced bit in the basis.
            let mut rhs = u as i64;
            let mut terms = BTreeMap::new();

            for (&j, &v) in cols.iter().zip(v) {
                let j = j as usize;
                let coefficient = side * v as i64;
                let c = sign * p.objective()[j];

                if c < 0. {
                    rhs -= coefficient;
                } else if c == 0. && coefficient != 0 {
                    terms.insert(j, coefficient);
                }
            }

            if rhs.abs() > MAX {
                return None;
            }

            let mut row = Row { terms, rhs };
            row.reduce(&basis)?;

            if equality {
                if basis.len() >= 256 || row.terms.len() > 64 {
                    return None;
                }

                if let Some((&j, _)) = row.terms.iter().find(|&(&j, &a)| binary[j] && a.abs() == 1)
                {
                    basis.push((j, row));
                }

                continue;
            }

            let mut coordinates = row.terms.iter().filter(|&(j, _)| !binary[*j]);
            let Some((&x, &a)) = coordinates.next() else {
                // Starting at the largest activity, the row needs
                // some positive bit off or some negative bit on.
                let high: i64 = row.terms.values().map(|&v| v.max(0)).sum();

                if high > row.rhs {
                    choices.push(row.terms);
                }

                continue;
            };

            if a.abs() != 1 {
                continue;
            }

            let Some((&y, &b)) = coordinates.next() else {
                // Relax each switch at its most favorable endpoint.
                let rhs = row.rhs
                    - row
                        .terms
                        .iter()
                        .filter_map(|(&j, &v)| binary[j].then_some(v.min(0)))
                        .sum::<i64>();

                if rhs > MAX {
                    continue;
                }

                if a > 0 {
                    hi[x] = hi[x].min(rhs);
                    bounded[x].1 = true;
                } else {
                    lo[x] = lo[x].max(-rhs);
                    bounded[x].0 = true;
                }

                continue;
            };

            if b != -a || row.terms.len() != 3 {
                continue;
            }

            if let Some((&j, &weight)) = row.terms.iter().find(|&(j, _)| binary[*j]) {
                let (from, to) = if a > 0 { (x, y) } else { (y, x) };
                // A reversed control enforces the separation at zero.
                arcs[j] = Some((from, to, weight.max(0) - row.rhs, weight > 0));
            }
        }
    }

    // Each choice needs an active gate. Discard directions that
    // cannot fit. When all remaining gates separate the same two
    // coordinates, even the shortest separation is mandatory.
    let mut edges = BTreeMap::new();

    'choice: for group in choices {
        let mut pair = None;
        let mut gap = i64::MAX;

        for (&j, &a) in &group {
            let Some((x, y, d, on)) = arcs[j] else {
                continue 'choice;
            };

            if on != (a < 0) {
                continue 'choice;
            }

            if bounded[x].0 && bounded[y].1 && hi[y] - lo[x] < d {
                continue;
            }
            let key = (x.min(y), x.max(y));

            if d <= 0 || pair.is_some_and(|k| k != key) {
                continue 'choice;
            }
            pair = Some(key);
            gap = gap.min(d);
        }

        let Some(key) = pair else { return Some(lower) };
        edges.insert(key, gap);
    }

    // Sorting the coordinates in a clique exposes one mandatory
    // gap between each consecutive pair.
    let coords = (0..n)
        .filter(|&j| !binary[j] && bounded[j] == (true, true))
        .collect::<Vec<_>>();

    for &x in &coords {
        if stop() {
            return None;
        }

        let mut clique = vec![x];
        let (mut left, mut right, mut gap) = (lo[x], hi[x], i64::MAX);

        for &y in &coords {
            let Some(d) = clique
                .iter()
                .map(|&j| edges.get(&(j.min(y), j.max(y))).copied())
                .try_fold(gap, |g, v| Some(g.min(v?)))
            else {
                continue;
            };
            clique.push(y);
            left = left.min(lo[y]);
            right = right.max(hi[y]);
            gap = d;

            if right - left < gap * (clique.len() as i64 - 1) {
                return Some(lower);
            }
        }
    }
    None
}

pub(super) fn proves(p: &Problem, ids: &[usize], cost: f64, stop: impl Fn() -> bool) -> bool {
    price(p, ids, Some(cost), &stop).is_some()
}

// On a recovered formulation, only pay for a primal search after
// finding a bound. Its point still needs to attain that exact value.
pub(super) fn trial(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    // A row retry can recover a hidden equality, exposing the gate
    // terms through elimination. Leave direct inequalities to the
    // root dive and check its incumbent there.
    if !p
        .row_bounds()
        .lower()
        .iter()
        .zip(p.row_bounds().upper())
        .any(|(l, h)| l == h)
    {
        return None;
    }
    let lower = price(p, ids, None, &stop)?;
    let vars = p.var_bounds();
    let point = jump::trial(
        p,
        ids,
        (vars.lower(), vars.upper()),
        0.,
        &stop,
        || {},
        |_| {},
    )?;

    (point.violation == 0. && p.sense().sign() * point.objective == lower && !stop())
        .then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn line(n: usize, length: i32, skip: bool) -> (Problem, Vec<usize>) {
        let mut c = vec![0.; n];
        c.extend(vec![-3.; n]);
        c.extend(vec![0.; n]);
        let mut entries = Vec::new();
        let mut upper = Vec::new();
        let mut add = |rhs: f64, terms: &[(usize, f64)]| {
            entries.extend(terms.iter().map(|&(j, a)| (upper.len(), j, a)));
            upper.push(rhs);
        };

        for i in 0..n {
            add(0., &[(n + i, 1.), (2 * n + i, -1.)]);
        }
        for i in 0..n {
            add(0., &[(i, -1.)]);
            add(length as f64, &[(i, 1.)]);

            for j in 0..i {
                if skip && (i, j) == (1, 0) {
                    continue;
                }

                let k = c.len();
                c.extend([0., 0.]);

                add(
                    1.,
                    &[(2 * n + i, 1.), (2 * n + j, 1.), (k, -1.), (k + 1, -1.)],
                );
                add(100., &[(i, 1.), (j, -1.), (k, 103.)]);
                add(100., &[(i, -1.), (j, 1.), (k + 1, 103.)]);
            }
        }
        let size = c.len();
        let mut hi = vec![1.; size];
        hi[..n].fill(f64::INFINITY);
        let mut lower = vec![f64::NEG_INFINITY; upper.len()];
        lower[..n].fill(0.);
        let p = Problem::minimize(
            c,
            Csr::from_triplets(upper.len(), size, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; size], hi).unwrap(),
        )
        .unwrap();

        (p, (n..size).collect())
    }

    fn reflect(p: &Problem, ids: &[usize], mask: usize) -> Problem {
        let n = p.num_vars();
        let m = p.num_rows();
        let mut a = p.constraints().clone();
        let mut lo = p.row_bounds().lower().to_vec();
        let mut hi = p.row_bounds().upper().to_vec();
        let mut cost = p.objective().to_vec();
        let mut offset = p.offset();

        for (k, &j) in ids.iter().enumerate() {
            if mask & (1 << k) != 0 {
                offset += cost[j];
                cost[j] = -cost[j];
            }
        }

        for i in 0..m {
            let (cols, vs) = a.row_mut(i);

            for (&j, v) in cols.iter().zip(vs.iter_mut()) {
                let j = j as usize;

                if j >= n - ids.len() && mask & (1 << (j - (n - ids.len()))) != 0 {
                    lo[i] -= *v;
                    hi[i] -= *v;
                    *v = -*v;
                }
            }

            if !(i + mask).is_multiple_of(3) {
                (lo[i], hi[i]) = (-hi[i], -lo[i]);

                for v in vs {
                    *v = -*v;
                }
            }
        }

        Problem::minimize(
            cost,
            a,
            Bounds::new(lo, hi).unwrap(),
            p.var_bounds().clone(),
        )
        .unwrap()
        .with_offset(offset)
        .unwrap()
    }

    #[test]
    fn assignment_and_separation_switches_can_each_run_backwards() {
        let (short, ids) = line(3, 5, false);
        let (long, _) = line(3, 6, false);

        for mask in 0..(1 << ids.len()) {
            let p = reflect(&short, &ids, mask);
            assert!(proves(&p, &ids, -6., || false), "mask {mask}");
            let p = reflect(&long, &ids, mask);
            assert!(!proves(&p, &ids, -6., || false), "mask {mask}");
        }
    }

    #[test]
    fn separating_all_pairs_requires_room_for_each_gap() {
        for n in 2..=10 {
            let width = 3 * (n as i32 - 1);
            let cost = -(width as f64);
            let (p, ids) = line(n, width - 1, false);
            assert!(proves(&p, &ids, cost, || false));
            assert!(!proves(&p, &ids, cost + 3., || false));
            assert!(!proves(&p, &ids, cost, || true));
            let (p, ids) = line(n, width, false);
            assert!(!proves(&p, &ids, cost, || false));
            let (p, ids) = line(n, width - 1, true);
            assert!(!proves(&p, &ids, cost, || false));
        }
    }
}
