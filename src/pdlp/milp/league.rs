//! Cyclic double round robins for odd team counts. A round contains
//! one bye, one home flag for each host and one visit per guest.

use super::{Incumbent, Problem, binary, candidate};

mod balanced;

struct Slot {
    bye: usize,
    home: usize,
    visit: Vec<usize>,
}

struct League {
    n: usize,
    slots: Vec<Slot>,
}

impl League {
    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = (3..=11)
            .step_by(2)
            .find(|&n| 2 * n * n * (n + 1) == p.num_vars())?;

        if !binary(p, ids) || p.objective().iter().any(|c| c * p.sense().sign() < 0.) {
            return None;
        }
        let rows = p.row_bounds();
        let a = p.constraints();

        let mut host = vec![None; p.num_vars()];

        let mut incoming = vec![0; p.num_vars()];

        // A visit implies the corresponding home flag at the destination.
        for i in 0..p.num_rows() {
            let (js, v) = a.row(i);

            if js.len() == 2 && rows.lower()[i] == 0. && v[0].abs() == 1. && v[1] == -v[0] {
                let k = usize::from(v[0] < 0.);
                let home = js[k] as usize;
                host[js[1 - k] as usize] = Some(home);
                incoming[home] += 1;
            }
        }

        if incoming.iter().filter(|&&v| v == n - 1).count() != 2 * n * n {
            return None;
        }

        let mut team = vec![None; p.num_vars()];

        let mut round = vec![None; p.num_vars()];
        let mut teams = 0;
        let mut rounds = 0;

        for i in 0..p.num_rows() {
            let (js, v) = a.row(i);
            let rhs = rows.upper()[i];

            if rows.lower()[i] != rhs
                || !v.iter().all(|&a| a == 1.)
                || js
                    .iter()
                    .any(|&j| host[j as usize].is_some() || incoming[j as usize] != 0)
            {
                continue;
            }
            if js.len() == 2 * n && rhs == 2. {
                for &j in js {
                    team[j as usize] = Some(teams);
                }

                teams += 1;
            } else if js.len() == n && rhs == 1. {
                for &j in js {
                    round[j as usize] = Some(rounds);
                }

                rounds += 1;
            }
        }

        if teams != n || rounds != 2 * n {
            return None;
        }

        let mut slots: Vec<_> = (0..2 * n * n).map(|_| None).collect();

        let mut destination = vec![None; p.num_vars()];

        for i in 0..p.num_rows() {
            let (js, v) = a.row(i);

            if js.len() != n + 1
                || rows.lower()[i] != 1.
                || rows.upper()[i] != 1.
                || !v.iter().all(|&a| a == 1.)
            {
                continue;
            }

            let bye = js
                .iter()
                .map(|&j| j as usize)
                .find(|&j| team[j].is_some())?;

            let home = js
                .iter()
                .map(|&j| j as usize)
                .find(|&j| incoming[j] == n - 1)?;

            let t = team[bye]?;
            let r = round[bye]?;
            destination[home] = Some((t, r));
            slots[r * n + t] = Some((bye, home, i));
        }

        let slots = slots
            .into_iter()
            .enumerate()
            .map(|(k, slot)| {
                let (bye, home, row) = slot?;

                let mut visit = vec![usize::MAX; n];

                for &j in a.row(row).0 {
                    let j = j as usize;

                    if j != home && j != bye {
                        let (t, r) = destination[host[j]?]?;

                        if r != k / n || t == k % n || visit[t] != usize::MAX {
                            return None;
                        }
                        visit[t] = j;
                    }
                }
                Some(Slot { bye, home, visit })
            })
            .collect::<Option<_>>()?;

        Some(Self { n, slots })
    }

    fn write(&self, x: &mut [f64], half: usize, pattern: &Round, shift: usize) {
        let n = self.n;

        for i in 0..n {
            let row = &self.slots[(half * n + i) * n..];
            let team = |j: usize| (j + 2 * n - i - shift) % n;
            x[row[team(0)].bye] = 1.;

            for &(h, a) in &pattern.pairs {
                x[row[team(h)].home] = 1.;
                x[row[team(a)].visit[team(h)]] = 1.;
            }
        }
    }
}

#[derive(Clone, Default)]
struct Round {
    pairs: Vec<(usize, usize)>,
    differences: u16,
}

impl Round {
    fn generate(&mut self, n: usize, remaining: u16, out: &mut Vec<Self>) {
        if remaining == 0 {
            out.push(self.clone());
            return;
        }
        let i = remaining.trailing_zeros() as usize;

        for j in i + 1..n {
            if remaining & (1 << j) == 0 {
                continue;
            }
            for (h, a) in [(i, j), (j, i)] {
                let bit = 1 << ((n + a - h) % n);

                if self.differences & bit != 0 {
                    continue;
                }
                self.pairs.push((h, a));
                self.differences |= bit;
                self.generate(n, remaining ^ (1 << i) ^ (1 << j), out);
                self.differences ^= bit;
                self.pairs.pop();
            }
        }
    }

    fn streaks(&self, n: usize) -> usize {
        let mut role = [0; 11];

        for &(h, a) in &self.pairs {
            role[h] = 1;
            role[a] = 2;
        }

        (1..n)
            .map(|j| {
                (1..=2)
                    .filter(|&d| role[j] == role[(j + d) % n] && role[j] == role[(j + 2 * d) % n])
                    .count()
            })
            .sum()
    }
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    if let Some(point) = balanced::solve(p, ids, &stop) {
        return Some(point);
    }
    let league = League::read(p, ids)?;
    let n = league.n;
    let mut patterns = Vec::new();
    Round::default().generate(n, (1 << n) - 2, &mut patterns);
    patterns.sort_by_cached_key(|r| r.streaks(n));
    let mut x = vec![0.; p.num_vars()];
    let mut work = 10000;

    // Rotating a pair covers exactly the ordered matchups with its
    // modular difference. The two halves must cover disjoint differences.
    for first in &patterns {
        for second in &patterns {
            if stop() {
                return None;
            }

            if first.differences & second.differences != 0 {
                continue;
            }

            for shift in 0..n {
                if work == 0 {
                    return None;
                }
                work -= 1;
                x.fill(0.);
                league.write(&mut x, 0, first, 1);
                league.write(&mut x, 1, second, shift);

                if p.objective()
                    .iter()
                    .zip(&x)
                    .any(|(&c, &v)| c != 0. && v != 0.)
                {
                    continue;
                }

                if let Some(point) = candidate(p, x.clone(), ids, 0.) {
                    return Some(point);
                }
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn fixture(n: usize, forbidden: bool) -> Problem {
        let count = 2 * n * n * (n + 1);
        let col = |t: usize, r: usize, k: usize| count - 1 - ((t * 2 * n + r) * (n + 1) + k);
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut add = |terms: Vec<(usize, f64)>, lower: f64, upper: f64| {
            entries.extend(terms.into_iter().map(|(j, v)| (lo.len(), j, v)));
            lo.push(lower);
            hi.push(upper);
        };

        for t in 0..n {
            add((0..2 * n).map(|r| (col(t, r, 0), 1.)).collect(), 2., 2.);
        }

        for r in 0..2 * n {
            add((0..n).map(|t| (col(t, r, 0), 1.)).collect(), 1., 1.);

            for t in 0..n {
                add((0..=n).map(|k| (col(t, r, k), 1.)).collect(), 1., 1.);

                for d in 1..n {
                    add(
                        vec![(col(t, r, d + 1), -1.), (col((t + d) % n, r, 1), 1.)],
                        0.,
                        f64::INFINITY,
                    );
                }
            }
        }

        if forbidden {
            add(
                (0..n).map(|t| (col(t, 0, 0), 1.)).collect(),
                f64::NEG_INFINITY,
                0.,
            );
        }

        let mut costs = vec![0.; count];
        costs[col(0, 0, 0)] = 1.;

        Problem::minimize(
            costs,
            Csr::from_triplets(lo.len(), count, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; count], vec![1.; count]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn rotations_visit_each_opponent_once_in_both_directions() {
        for n in [3, 5, 7, 9, 11] {
            let p = fixture(n, false);
            let ids: Vec<_> = (0..p.num_vars()).collect();
            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(point.objective, 0.);

            for team in 0..n {
                for d in 1..n {
                    let visits: f64 = (0..2 * n)
                        .map(|r| point.x[p.num_vars() - 1 - ((team * 2 * n + r) * (n + 1) + d + 1)])
                        .sum();
                    assert_eq!(visits, 1.);
                }
            }
        }

        let p = fixture(3, true);
        let ids: Vec<_> = (0..p.num_vars()).collect();
        assert!(solve(&p, &ids, || false).is_none());
        assert!(solve(&fixture(3, false), &ids, || true).is_none());
    }
}
