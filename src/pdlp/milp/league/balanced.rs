//! Even leagues with one game per period and two appearances per
//! team in each period. There is one extra round of repeated games.

use super::{Incumbent, Problem, candidate};
use std::collections::BTreeMap;

// Split 2m teams into two copies of Z_m, m = 4k+1. Each half of the
// season translates a single round. Pair opposite residues within
// each copy for k distances, then pair the rest across copies.
// Swapping copies in the second half balances every period. Rotate
// the cross games by one period so the repeated zero difference
// never occurs twice in a period.
fn game(m: usize, round: usize, period: usize) -> (usize, usize) {
    let k = m / 4;
    let half = round / m;
    let team = |side: usize, d: usize| m * side + (round + d) % m;

    if period < 2 * k {
        let side = (period / k) ^ half;
        let d = 1 + period % k + half * k;
        (team(side, d), team(side, m - d))
    } else {
        let r = (period - 2 * k + half) % (2 * k + 1);
        let d = if r == 0 {
            0
        } else {
            let v = 1 + (r - 1) % k + (1 - half) * k;

            if r <= k { v } else { m - v }
        };
        (team(0, d), team(1, m - d))
    }
}

fn id(map: &mut BTreeMap<Vec<usize>, usize>, mut key: Vec<usize>) -> usize {
    key.sort_unstable();
    key.dedup();

    let next = map.len();
    *map.entry(key).or_insert(next)
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Incumbent> {
    let m = (5usize..=13)
        .step_by(4)
        .find(|&m| (2 * m * m).pow(2) == ids.len())?;

    let n = 2 * m;
    let count = n * m;
    let a = p.constraints();
    let b = p.row_bounds();
    let vars = p.var_bounds();

    if p.num_vars() > 2 * ids.len()
        || p.offset() != 0.
        || vars.lower().iter().any(|&l| l < 0.)
        || p.objective()
            .iter()
            .any(|&v| p.sense().sign() * v < 0. || v.abs() > 1e6 || v.fract() != 0.)
        || stop()
    {
        return None;
    }
    let size = p.num_vars();
    let mut integer = vec![false; size];

    for &j in ids {
        integer[j] = true;
    }

    let mut slots = Vec::new();

    let mut covered = vec![false; size];

    let mut teams = vec![Vec::new(); size];
    let mut appearances = 0;

    let mut games = vec![None; size];

    let mut periods = vec![None; size];
    let mut demands = Vec::new();

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, v) = a.row(i);
        let (l, u) = (b.lower()[i], b.upper()[i]);

        if l == 1. && u == 1. && v.iter().all(|&x| x == 1.) {
            if cols.len() == count {
                slots.push(cols);

                for &j in cols {
                    if !integer[j as usize] || std::mem::replace(&mut covered[j as usize], true) {
                        return None;
                    }
                }
            } else if cols.len() == count - m {
                appearances += 1;

                for &j in cols {
                    teams[j as usize].push(i);
                }
            }
        } else if l == 1. && v.iter().all(|&x| x == 1.) {
            demands.push(cols);

            for &j in cols {
                games[j as usize] = Some(i);
            }
        } else if u == 1. && cols.len() == n + 1 {
            for &j in cols {
                periods[j as usize] = Some(i);
            }
        }
    }

    // The slot equations sum to count. The team equations sum to
    // twice that, with each slot variable counted at most twice.
    // Every variable counted fewer than twice is therefore zero.
    if slots.len() != count
        || appearances != 2 * count
        || teams
            .iter()
            .enumerate()
            .any(|(j, t)| t.len() > 2 || (!t.is_empty() && !covered[j]))
    {
        return None;
    }

    let mut x = vec![0.; size];

    for cols in demands {
        let mut live = cols
            .iter()
            .map(|&j| j as usize)
            .filter(|&j| !covered[j] || teams[j].len() == 2);

        if let Some(j) = live.next()
            && live.next().is_none()
            && p.objective()[j] != 0.
        {
            x[j] = 1.;
        }
    }

    // Label teams from the first slot. Game rows carry that labeling
    // across rounds, and the period rows identify corresponding slots.
    let mut labels = BTreeMap::new();

    let mut pairs = vec![vec![None; n]; n];

    for &j in slots[0] {
        if let [a, b] = teams[j as usize][..] {
            let next = labels.len();
            let u = *labels.entry(a).or_insert(next);
            let next = labels.len();
            let v = *labels.entry(b).or_insert(next);

            if u >= n || v >= n {
                return None;
            }
            pairs[u][v] = games[j as usize];
            pairs[v][u] = games[j as usize];
        }
    }

    let mut rounds = BTreeMap::new();
    let mut courts = BTreeMap::new();

    for cols in slots {
        if stop() {
            return None;
        }

        let r = id(
            &mut rounds,
            cols.iter()
                .flat_map(|&j| teams[j as usize].iter().copied())
                .collect(),
        );

        let t = id(
            &mut courts,
            cols.iter().filter_map(|&j| periods[j as usize]).collect(),
        );

        if r >= n || t >= m {
            return None;
        }
        let (u, v) = game(m, r, t);
        let key = pairs[u][v]?;
        let j = *cols.iter().find(|&&j| games[j as usize] == Some(key))? as usize;

        if p.objective()[j] != 0. {
            return None;
        }
        x[j] = 1.;
    }

    // Only the forced unit penalties contribute to this point's cost.
    candidate(p, x, ids, 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn all_teams_meet_and_appear_twice_per_period() {
        for m in [5, 9, 13] {
            let n = 2 * m;
            let mut games = vec![vec![0; n]; n];

            let mut played = vec![vec![0; n]; m];

            for r in 0..n {
                let mut seen = vec![false; n];

                for (t, counts) in played.iter_mut().enumerate() {
                    let (a, b) = game(m, r, t);

                    for j in [a, b] {
                        assert!(!std::mem::replace(&mut seen[j], true));
                        counts[j] += 1;
                    }

                    let period = 1 << t;
                    assert_eq!(games[a][b] & period, 0);
                    games[a][b] |= period;
                    games[b][a] |= period;
                }
            }
            assert!(played.iter().flatten().all(|&v| v == 2));

            for (j, row) in games.iter().enumerate() {
                assert!(
                    row.iter()
                        .enumerate()
                        .all(|(k, &bits)| (bits == 0) == (j == k))
                );
            }
        }
    }

    fn season(broken: bool) -> (Problem, Vec<usize>) {
        let n = 10;
        let m = 5;
        let slots = n * m;
        let choices = slots * slots;
        let size = choices + slots;
        let pairs = (0..n)
            .flat_map(|i| (i + 1..n).map(move |j| (i, j)))
            .collect::<Vec<_>>();

        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut add = |l, u, cols: Vec<usize>| {
            entries.extend(cols.into_iter().map(|j| (lo.len(), j, 1.)));
            lo.push(l);
            hi.push(u);
        };

        let col = |s, g| s * slots + g;

        for s in 0..slots {
            add(1., 1., (0..slots).map(|g| col(s, g)).collect());
        }

        for r in 0..n {
            for team in 0..n {
                if broken && r == 0 && team == 0 {
                    continue;
                }

                let mut cols = Vec::new();

                for (k, &(a, b)) in pairs.iter().enumerate() {
                    if team == a || team == b {
                        cols.extend((0..m).map(|t| col(r * m + t, k)));
                    }
                }

                add(1., 1., cols);
            }
        }

        for g in 0..slots {
            let mut cols = vec![choices + g];
            cols.extend((0..slots).map(|s| col(s, g)));
            add(1., f64::INFINITY, cols);

            for t in 0..m {
                let mut cols = vec![choices + g];
                cols.extend((0..n).map(|r| col(r * m + t, g)));
                add(f64::NEG_INFINITY, 1., cols);
            }
        }

        let mut costs = vec![0.; size];
        costs[choices..].fill(7.);
        let p = Problem::minimize(
            costs,
            Csr::from_triplets(lo.len(), size, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; size], vec![1.; size]).unwrap(),
        )
        .unwrap();

        (p, (0..choices).collect())
    }

    #[test]
    fn only_saturated_appearances_force_the_unused_choices() {
        let (p, ids) = season(false);
        let point = solve(&p, &ids, &|| false).unwrap();
        assert_eq!(point.objective, 35.);
        assert_eq!(point.violation, 0.);
        assert!(solve(&p, &ids, &|| true).is_none());
        let (p, ids) = season(true);
        assert!(solve(&p, &ids, &|| false).is_none());
    }
}
