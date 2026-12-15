//! Exclude the all-rewards face by proving that mutually separated
//! coordinates cannot fit in their combined interval.

use super::Problem;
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

fn contradiction(p: &Problem, ids: &[usize], cost: f64, stop: impl Fn() -> bool) -> Option<bool> {
    let n = p.num_vars();
    let vars = p.var_bounds();
    let rows = p.row_bounds();
    let sign = p.sense().sign();

    if n > 2048
        || ids.len() >= n
        || n - ids.len() > 128
        || p.num_rows() > 8192
        || p.offset() != 0.
        || stop()
    {
        return None;
    }
    let mut binary = vec![false; n];

    for &j in ids {
        if vars.lower()[j] != 0. || vars.upper()[j] != 1. || std::mem::replace(&mut binary[j], true)
        {
            return None;
        }
    }

    let mut sum = 0;
    let mut least = MAX;
    let mut basis = Vec::new();

    for (j, &c) in p.objective().iter().enumerate() {
        if c == 0. {
            continue;
        }
        let gain = -sign * c;

        if !binary[j] || !(1. ..=MAX as f64).contains(&gain) || gain.fract() != 0. {
            return None;
        }
        sum += gain as i64;
        least = least.min(gain as i64);
        basis.push((
            j,
            Row {
                terms: BTreeMap::from([(j, 1)]),
                rhs: 1,
            },
        ));
    }
    // Any improvement must collect every reward, even the smallest.
    if basis.is_empty() || sign * cost != (least - sum) as f64 {
        return None;
    }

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
            let u = rows.upper()[i];

            if (u == rows.lower()[i]) != equality || u.abs() > MAX as f64 || u.fract() != 0. {
                continue;
            }
            let (cols, v) = p.constraints().row(i);

            if cols.len() > 64 || v.iter().any(|a| a.fract() != 0. || a.abs() > MAX as f64) {
                continue;
            }

            let mut row = Row {
                terms: cols
                    .iter()
                    .zip(v)
                    .filter(|&(_, &a)| a != 0.)
                    .map(|(&j, &a)| (j as usize, a as i64))
                    .collect(),
                rhs: u as i64,
            };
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

            if row.rhs < 0 && row.terms.iter().all(|(&j, &a)| binary[j] && a < 0) {
                choices.push(row.terms);
                continue;
            }

            let mut coordinates = row.terms.iter().filter(|&(j, _)| !binary[*j]);
            let Some((&x, &a)) = coordinates.next() else {
                continue;
            };

            if a.abs() != 1 {
                continue;
            }

            let Some((&y, &b)) = coordinates.next() else {
                if row.terms.iter().any(|(&j, &v)| binary[j] && v < 0) {
                    continue;
                }

                if a > 0 {
                    hi[x] = hi[x].min(row.rhs);
                    bounded[x].1 = true;
                } else {
                    lo[x] = lo[x].max(-row.rhs);
                    bounded[x].0 = true;
                }

                continue;
            };

            if b != -a || row.terms.len() != 3 {
                continue;
            }

            if let Some((&j, &weight)) = row.terms.iter().find(|&(j, _)| binary[*j]) {
                let (from, to) = if a > 0 { (x, y) } else { (y, x) };
                arcs[j] = Some((from, to, weight - row.rhs));
            }
        }
    }

    // Each choice needs a nonzero gate. Discard directions that
    // cannot fit. When all remaining gates separate the same two
    // coordinates, even the shortest separation is mandatory.
    let mut edges = BTreeMap::new();

    'choice: for group in choices {
        let mut pair = None;
        let mut gap = i64::MAX;

        for j in group.keys() {
            let Some((x, y, d)) = arcs[*j] else {
                continue 'choice;
            };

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

        let Some(key) = pair else { return Some(true) };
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
                return Some(true);
            }
        }
    }
    Some(false)
}

pub(super) fn proves(p: &Problem, ids: &[usize], cost: f64, stop: impl Fn() -> bool) -> bool {
    contradiction(p, ids, cost, stop) == Some(true)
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
