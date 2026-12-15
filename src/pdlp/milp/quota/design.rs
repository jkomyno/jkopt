//! Each item can serve two groups, serve one, or sit out.
//! Assign complete pairs to one quota and a regular graph to the
//! remaining quota. Exchanges preserve the number served per group.

use super::super::candidate;
use super::{Incumbent, Partition, Problem};

pub(super) struct Data<'a> {
    pub selected: &'a [u32],
    pub need: usize,
    pub links: &'a [Vec<usize>],
    pub definitions: &'a [Option<(usize, usize)>],
    pub partition: Partition,
}

struct Choice {
    columns: Vec<usize>,
    rows: Vec<usize>,
    value: f64,
}

struct Item {
    special: bool,
    loss: i64,
    value: usize,
    choices: Vec<Choice>,
}

fn regular(n: usize, count: usize) -> Option<Vec<usize>> {
    if count > n * (n - 1) / 2 || !(2 * count).is_multiple_of(n) {
        return None;
    }
    let degree = 2 * count / n;
    let mut slots = Vec::new();
    let mut k = 0;

    for i in 0..n {
        for j in i + 1..n {
            let d = (j - i).min(n - (j - i));

            if d <= degree / 2 || (degree % 2 == 1 && 2 * d == n) {
                slots.push(k);
            }

            k += 1;
        }
    }
    Some(slots)
}

fn shuffle(items: &mut [usize], random: &mut impl FnMut(usize) -> usize) {
    for i in (1..items.len()).rev() {
        items.swap(i, random(i + 1));
    }
}

struct Walk {
    items: Vec<Item>,
    left: Vec<i32>,
    score: i64,
    pairs: usize,
    slot: Vec<usize>,
}

impl Walk {
    fn change(&mut self, i: usize, d: i32) {
        let item = &self.items[i];
        let k = self.slot[i];

        if k < self.pairs {
            self.score += i64::from(d) * item.loss;
        }

        for &j in &item.choices[k].rows {
            let l = &mut self.left[j];
            self.score += i64::from((d - *l).max(0) - (-*l).max(0));
            *l -= d;
        }
    }

    fn exchange(&mut self, i: usize, j: usize) {
        self.change(i, -1);
        self.change(j, -1);
        self.slot.swap(i, j);
        self.change(i, 1);
        self.change(j, 1);
    }

    fn search(
        &mut self,
        goal: i64,
        random: &mut impl FnMut(usize) -> usize,
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        let n = self.slot.len();

        for t in 0..2_000_000 {
            if self.score == goal {
                return Some(());
            }

            if t % 1024 == 0 && stop() {
                return None;
            }

            let i = random(n);
            let j = random(n);

            if self.slot[i] == self.slot[j]
                || (self.items[i].special != self.items[j].special
                    && self.slot[i].min(self.slot[j]) < self.pairs)
            {
                continue;
            }
            let old = self.score;
            self.exchange(i, j);

            if self.score > old {
                let heat = 0.25 * (1. - 0.95 * (t % 500_000) as f64 / 500_000.);

                if random(1_000_000) as f64 >= 1e6 * ((old - self.score) as f64 / heat).exp() {
                    self.exchange(i, j);
                }
            }
        }
        None
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    data: Data<'_>,
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let Data {
        selected,
        need,
        links,
        definitions,
        partition,
    } = data;
    let pairs = partition.quota;
    let groups = (3..=16).find(|&n| n * (n - 1) / 2 == pairs)?;
    let count = selected.len();

    if count > 512 || need > count || stop() {
        return None;
    }

    let mut roles = vec![false; p.num_vars()];
    let mut blocks = Vec::new();

    let mut resources = vec![Vec::new(); p.num_vars()];
    let mut left = Vec::new();

    let mut requires = vec![Vec::new(); p.num_vars()];
    let mut ordered = Vec::new();

    for &z in selected {
        if links[z as usize].len() != pairs {
            return None;
        }
        roles[z as usize] = true;
    }

    for (j, &def) in definitions.iter().enumerate() {
        let Some((i, k)) = def else { continue };
        let (cols, v) = p.constraints().row(i);

        if cols.len() != 4 {
            return None;
        }

        let mut roles_by_size = cols
            .iter()
            .enumerate()
            .filter(|&(t, _)| t != k)
            .map(|(t, &x)| (x as usize, -v[t] * v[k]))
            .collect::<Vec<_>>();
        roles_by_size.sort_by_key(|&(x, _)| std::cmp::Reverse(links[x].len()));
        let [(a, low), (b, high), (c, other)] = roles_by_size[..] else {
            return None;
        };

        if !std::mem::take(&mut roles[a])
            || links[b].len() != groups
            || !links[c].is_empty()
            || high != other
            || low >= high
        {
            return None;
        }
        blocks.push((j, a, b, c, low, high));
    }

    if blocks.len() != count {
        return None;
    }

    let mut idle = vec![false; p.num_vars()];

    for &(_, _, _, c, _, _) in &blocks {
        idle[c] = true;
    }

    let mut min_idle = 0;
    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, v) = p.constraints().row(i);
        let (l, u) = (rows.lower()[i], rows.upper()[i]);

        if cols.len() == 2 && v[0].abs() == 1. && v[0] == -v[1] && (l == 0. || u == 0.) {
            let k = usize::from((u == 0.) != (v[0] > 0.));
            let a = cols[k] as usize;
            let b = cols[1 - k] as usize;
            requires[a].push(b);

            if p.objective()[a] != 0. && p.objective()[b] != 0. {
                ordered.push((a, b));
            }
        }

        if !v.iter().all(|&a| a == 1.) {
            continue;
        }

        if l > 0. && cols.len() == count && cols.iter().all(|&j| idle[j as usize]) {
            min_idle = min_idle.max(l.ceil() as usize);
        }

        if (1. ..=32.).contains(&u) && !l.is_finite() && cols.len() < count {
            for &j in cols {
                resources[j as usize].push(left.len());
            }
            left.push(u.floor() as i32);
        }
    }
    // For equal low and high values, value_i <= value_j forbids
    // combining the high choice at i with the low choice at j.
    let mut high_rows = vec![Vec::new(); p.num_vars()];

    let mut low_rows = vec![Vec::new(); p.num_vars()];

    for (i, j) in ordered {
        high_rows[i].push(left.len());
        low_rows[j].push(left.len());
        left.push(1);
    }

    let mut items = Vec::new();

    for (value, a, b, c, low, high) in blocks {
        let mut choices = Vec::new();
        let special = partition.inside[links[a][0]];
        let mut add = |columns: Vec<usize>, val: f64, extra: &[usize]| {
            if extra.len() > 128 {
                return None;
            }
            let mut rows = extra.to_vec();

            for &j in &columns {
                if resources[j].len() > 128 {
                    return None;
                }
                rows.extend_from_slice(&resources[j]);
            }
            choices.push(Choice {
                columns,
                rows,
                value: val,
            });
            Some(())
        };

        for &j in &links[a] {
            let &[x, y] = requires[j].as_slice() else {
                return None;
            };
            add(vec![a, j, x, y], low, &low_rows[value])?;
        }

        for &j in &links[b] {
            add(vec![b, j], high, &high_rows[value])?;
        }

        add(vec![c], high, &high_rows[value])?;
        let loss = (p.sense().sign() * p.objective()[value] * (low - high)) as i64;
        items.push(Item {
            special,
            loss,
            value,
            choices,
        });
    }

    let mut state = 71_u64;
    let mut random = |n: usize| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % n
    };

    let singles = (count - need).checked_sub(min_idle)? / groups * groups;
    let mut rest = (0..count - need)
        .map(|i| pairs + if i < singles { i % groups } else { groups })
        .collect::<Vec<_>>();

    // Slot order is a heuristic. The original rows check the group
    // labels and every implied membership before accepting a point.
    let mut pools = [
        regular(groups, need.checked_sub(pairs)?)?,
        (0..pairs).collect(),
    ];

    shuffle(&mut rest, &mut random);

    for pool in &mut pools {
        shuffle(pool, &mut random);
    }

    let mut order = (0..count).collect::<Vec<_>>();
    order.sort_by_key(|&i| items[i].loss);
    let mut slot = vec![0; count];

    for i in order {
        slot[i] = pools[usize::from(items[i].special)]
            .pop()
            .or_else(|| rest.pop())?;
    }

    let mut walk = Walk {
        items,
        left,
        score: 0,
        pairs,
        slot,
    };

    for i in 0..count {
        walk.change(i, 1);
    }
    walk.search(partition.charge, &mut random, stop)?;
    let mut x = vec![0.; p.num_vars()];

    for (item, k) in walk.items.iter().zip(walk.slot) {
        let action = &item.choices[k];
        x[item.value] = action.value;

        for &j in &action.columns {
            x[j] = 1.;
        }
    }
    candidate(p, x, ids, 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn every_regular_pair_schedule_has_the_required_degree() {
        for n in 3..=16 {
            for k in 0..=n * (n - 1) / 2 {
                let Some(slots) = regular(n, k) else {
                    assert!(!(2 * k).is_multiple_of(n));
                    continue;
                };

                let mut degrees = vec![0; n];
                let mut index = 0;

                for i in 0..n {
                    for j in i + 1..n {
                        if slots.contains(&index) {
                            degrees[i] += 1;
                            degrees[j] += 1;
                        }
                        index += 1;
                    }
                }

                assert_eq!(slots.len(), k);
                assert_eq!(degrees, vec![2 * k / n; n]);
            }
        }
    }

    fn roster(block: bool) -> (Problem, Vec<usize>) {
        let (items, groups) = (7, 3);
        let size = items * 13;
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut add = |l, h, row: Vec<(usize, f64)>| {
            entries.extend(row.into_iter().map(|(j, a)| (lo.len(), j, a)));
            lo.push(l);
            hi.push(h);
        };

        let col = |i: usize, k: usize| items + i * 12 + k;
        let none = f64::NEG_INFINITY;

        for i in 0..items {
            let (a, b, c) = (col(i, 0), col(i, 1), col(i, 2));
            add(1., 1., vec![(a, 1.), (b, 1.), (c, 1.)]);
            add(0., 0., vec![(i, 1.), (a, -2.), (b, -4.), (c, -4.)]);
            let mut pairs = vec![(a, -1.)];

            let mut singles = vec![(b, -1.)];

            for k in 0..groups {
                let pair = col(i, 3 + k);
                pairs.push((pair, 1.));
                singles.push((col(i, 6 + k), 1.));

                for g in [k, (k + 1) % groups] {
                    add(none, 0., vec![(pair, 1.), (col(i, 9 + g), -1.)]);
                }
            }

            add(none, 0., pairs);
            add(0., 0., singles);
        }

        add(3., 3., (0..items).map(|i| (col(i, 0), 1.)).collect());
        add(
            3.,
            3.,
            (0..items)
                .flat_map(|i| (0..groups).map(move |k| (col(i, 3 + k), 1.)))
                .collect(),
        );

        for k in 0..groups {
            add(1., 1., (0..4).map(|i| (col(i, 3 + k), 1.)).collect());
        }

        if block {
            add(none, 5., (0..items).map(|i| (col(i, 0), 2.)).collect());
        }

        let mut costs = vec![0.; size];
        costs[..items].fill(-1.);
        let mut upper = vec![1.; size];
        upper[..items].fill(4.);
        let p = Problem::minimize(
            costs,
            Csr::from_triplets(lo.len(), size, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; size], upper).unwrap(),
        )
        .unwrap();

        (p, (items..size).collect())
    }

    #[test]
    fn a_quota_bound_needs_a_checked_schedule_to_prove_optimality() {
        for block in [false, true] {
            let (p, ids) = roster(block);
            let (bound, point) = super::super::evaluate(&p, &ids, || false).unwrap();
            assert_eq!(bound, -22.);

            if block {
                assert!(point.is_none());
            } else {
                let point = point.unwrap();
                assert_eq!(point.objective, bound);
                assert_eq!(point.violation, 0.);
            }
        }
    }
}
