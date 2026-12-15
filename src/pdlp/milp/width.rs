//! Minimize the largest prefix length minus the number of groups
//! completed by that prefix. A group needs all its items to finish.

use super::{Incumbent, Problem, candidate};

struct Search<'a> {
    membership: &'a [u32],
    failed: Vec<u8>,
    order: Vec<usize>,
    visits: usize,
}

impl Search<'_> {
    // Extend a suffix backwards. Its items block exactly the union of
    // their memberships. A suffix set has the same possible extensions
    // regardless of the order in which its items were selected.
    fn extend(
        &mut self,
        left: u32,
        blocked: u32,
        limit: u8,
        stop: &impl Fn() -> bool,
    ) -> Option<bool> {
        if left == 0 {
            return Some(true);
        }
        if self.failed[left as usize] > limit {
            return Some(false);
        }
        self.visits += 1;

        if self.visits.is_multiple_of(1024) && stop() {
            return None;
        }

        let mut choices = left;

        while choices != 0 {
            let j = choices.trailing_zeros() as usize;
            choices &= choices - 1;
            let union = blocked | self.membership[j];

            if union.count_ones() as usize > self.order.len() + 1 + limit as usize {
                continue;
            }
            self.order.push(j);

            if self.extend(left ^ (1 << j), union, limit, stop)? {
                return Some(true);
            }
            self.order.pop();
        }
        self.failed[left as usize] = limit + 1;
        Some(false)
    }
}

fn minimize(membership: &[u32], stop: &impl Fn() -> bool) -> Option<(usize, Vec<usize>)> {
    let n = membership.len();
    let mut search = Search {
        membership,
        failed: vec![0; 1 << n],
        order: Vec::new(),
        visits: 0,
    };

    let (mut lo, mut hi) = (0, n);
    let mut best: Vec<_> = (0..n).collect();

    while lo < hi {
        if stop() {
            return None;
        }

        let mid = (lo + hi) / 2;

        search.order.clear();

        if search.extend((1 << n) - 1, 0, mid as u8, stop)? {
            hi = mid;
            best.clone_from(&search.order);
        } else {
            lo = mid + 1;
        }
    }
    best.reverse();
    Some((hi, best))
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let size = p.num_vars();
    let n = (3..=24).find(|n| 2 * n * n + 1 == size)?;

    if ids.len() != size || p.offset() != 0. || stop() {
        return None;
    }

    let mut costs = p.objective().iter().enumerate().filter(|(_, v)| **v != 0.);
    let (width, cost) = costs.next()?;
    let vars = p.var_bounds();

    if cost * p.sense().sign() != 1.
        || costs.next().is_some()
        || vars.lower()[width] < 0.
        || (0..size).any(|j| j != width && (vars.lower()[j] != 0. || vars.upper()[j] != 1.))
    {
        return None;
    }
    let a = p.constraints();
    let b = p.row_bounds();

    let mut flags = vec![None; size];

    let mut at = vec![Vec::new(); n];

    let mut link = vec![None; size];
    let mut pairs = Vec::new();
    let mut assignments = Vec::new();

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, v) = a.row(i);
        let l = b.lower()[i];
        let u = b.upper()[i];

        if cols.len() == n + 1
            && cols.contains(&(width as u32))
            && v.iter().all(|&x| x == 1.)
            && l.fract() == 0.
            && (0.0..n as f64).contains(&l)
        {
            let t = l as usize;

            for &j in cols {
                if j as usize != width {
                    if flags[j as usize].replace(t).is_some() {
                        return None;
                    }
                    at[t].push(j as usize);
                }
            }
        } else if cols.len() == n && l == 1. && u == 1. && v.iter().all(|&x| x == 1.) {
            assignments.push(cols);
        } else if cols.len() == 2 && v == [1., 1.] && u == 1. {
            pairs.push((cols[0] as usize, cols[1] as usize));
        } else if cols.len() == 2 && v[0].abs() == 1. && v[0] == -v[1] && u == 0. {
            let k = usize::from(v[0] < 0.);
            link[cols[k] as usize] = Some(cols[1 - k] as usize);
        }
    }

    if at.iter().any(|v| v.len() != n) {
        return None;
    }

    // Nondecreasing flags mean that a conflict at a later position
    // also prevents the group from claiming completion now.
    let mut group = vec![None; size];

    for (g, &first) in at[0].iter().enumerate() {
        let mut j = first;

        for t in 0..n {
            if flags[j] != Some(t) || group[j].replace(g).is_some() {
                return None;
            }
            if t + 1 < n {
                j = link[j]?;
            }
        }
    }

    let mut slot = vec![None; size];

    let mut mask = vec![0; size];

    for (i, j) in pairs {
        let (y, x) = if flags[i].is_some() { (i, j) } else { (j, i) };
        let t = flags[y]?;

        if flags[x].is_some() || x == width || slot[x].replace(t).is_some_and(|old| old != t) {
            return None;
        }
        mask[x] |= 1 << group[y]?;
    }

    let mut used = vec![false; size];

    let mut positions = vec![false; n];
    let mut items = Vec::new();
    let mut membership = Vec::new();

    for cols in assignments {
        let first = cols[0] as usize;
        let t = slot[first]?;

        if cols.iter().all(|&j| slot[j as usize] == Some(t)) {
            positions[t] = true;
            continue;
        }

        let mut row = vec![usize::MAX; n];

        for &j in cols {
            let j = j as usize;
            let k = slot[j]?;

            if used[j] || row[k] != usize::MAX || mask[j] != mask[first] {
                return None;
            }
            row[k] = j;
            used[j] = true;
        }

        membership.push(mask[first]);
        items.push(row);
    }

    // The final position is implied by the other n-1 sums and the
    // n item equalities. Each position has exactly n columns.
    if items.len() != n || positions.iter().filter(|&&v| !v).count() > 1 {
        return None;
    }

    let (value, order) = minimize(&membership, &stop)?;

    let mut x = vec![0.; size];
    x[width] = value as f64;
    let mut blocked = 0;

    for (t, &item) in order.iter().enumerate().rev() {
        x[items[item][t]] = 1.;
        blocked |= membership[item];

        for &j in &at[t] {
            x[j] = f64::from(blocked & (1 << group[j]?) == 0);
        }
    }
    candidate(p, x, ids, 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn score(membership: &[u32], order: &[usize]) -> usize {
        (0..order.len())
            .map(|t| {
                let done = (0..order.len())
                    .filter(|g| order[t..].iter().all(|&j| membership[j] & (1 << g) == 0))
                    .count();
                t.saturating_sub(done)
            })
            .max()
            .unwrap()
    }

    fn enumerate(membership: &[u32], order: &mut [usize], k: usize) -> usize {
        if k == order.len() {
            return score(membership, order);
        }

        let mut best = usize::MAX;

        for j in k..order.len() {
            order.swap(j, k);
            best = best.min(enumerate(membership, order, k + 1));
            order.swap(j, k);
        }
        best
    }

    #[test]
    fn suffix_search_matches_every_order_on_small_directed_instances() {
        let mut state = 41u32;

        for n in 3..=7 {
            for _ in 0..12 {
                let membership = (0..n)
                    .map(|_| {
                        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                        (state >> 16) & ((1 << n) - 1)
                    })
                    .collect::<Vec<_>>();
                let (bound, order) = minimize(&membership, &|| false).unwrap();
                let mut all = (0..n).collect::<Vec<_>>();
                assert_eq!(score(&membership, &order), bound);
                assert_eq!(enumerate(&membership, &mut all, 0), bound);
            }
        }
    }

    fn cycle(skip_link: bool, skip_position: bool) -> Problem {
        let n = 4;
        let size = 2 * n * n + 1;
        let x = |j, t| 1 + n * t + j;
        let y = |j, t| 1 + n * n + n * j + t;
        let mut entries = vec![];
        let mut lo = vec![];
        let mut hi = vec![];
        let mut add = |l, u, row: Vec<(usize, f64)>| {
            entries.extend(row.into_iter().map(|(j, v)| (lo.len(), j, v)));
            lo.push(l);
            hi.push(u);
        };

        for t in 0..n {
            let mut width = vec![(0, 1.)];

            for j in 0..n {
                width.push((y(j, t), 1.));

                for k in [j, (j + 1) % n] {
                    add(f64::NEG_INFINITY, 1., vec![(x(k, t), 1.), (y(j, t), 1.)]);
                }

                if t > 0 && !(skip_link && t == 2 && j == 1) {
                    add(
                        f64::NEG_INFINITY,
                        0.,
                        vec![(y(j, t - 1), 1.), (y(j, t), -1.)],
                    );
                }
            }

            add(t as f64, f64::INFINITY, width);

            if t > 0 && !(skip_position && t == 1) {
                add(1., 1., (0..n).map(|j| (x(j, t), 1.)).collect());
            }

            add(1., 1., (0..n).map(|j| (x(t, j), 1.)).collect());
        }

        let mut cost = vec![0.; size];
        cost[0] = 1.;

        let mut top = vec![1.; size];
        top[0] = f64::INFINITY;

        Problem::minimize(
            cost,
            Csr::from_triplets(lo.len(), size, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; size], top).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn only_complete_chains_and_permutations_certify_width() {
        let p = cycle(false, false);
        let ids = (0..p.num_vars()).collect::<Vec<_>>();
        let point = solve(&p, &ids, || false).unwrap();
        assert_eq!(point.objective, 1.);
        assert_eq!(point.violation, 0.);
        assert!(solve(&p, &ids, || true).is_none());
        assert!(solve(&cycle(true, false), &ids, || false).is_none());
        assert!(solve(&cycle(false, true), &ids, || false).is_none());
    }
}
