//! Price repeated loads against a shared budget. Give each product
//! an integer weight w in [0,d]. Cover its weighted production in
//! each independent block by local resource rows. Its remaining d-w
//! copies cost at most (d-w) times the shared budget. The quantities
//! themselves may be continuous.

use super::super::{blocks, integral::gcd};
use super::{Packing, bits};

const SIZE: usize = 20;

type Weights = [u8; SIZE];

struct Work<'a> {
    stop: &'a dyn Fn() -> bool,
    left: usize,
}

impl Work<'_> {
    fn step(&mut self) -> Option<()> {
        self.left = self.left.checked_sub(1)?;
        (!self.left.is_multiple_of(512) || !(self.stop)()).then_some(())
    }
}

struct Block {
    // At most one endpoint of each edge can produce a positive amount.
    conflicts: [u128; SIZE],
    // A row applies either unconditionally or if its trigger produces.
    rows: Vec<(u128, u128)>,
}

impl Block {
    fn read(pack: &Packing<'_>, rows: &[usize], index: &[u128], cap: i64) -> Self {
        let mut block = Self {
            conflicts: [0; SIZE],
            rows: Vec::new(),
        };

        for &i in rows {
            let (cols, vs) = pack.p.constraints().row(i);
            let b = pack.p.row_bounds().upper()[i];

            if b > 1e6
                || b.fract() != 0.
                || vs
                    .iter()
                    .any(|&v| !(0.0..=1e6).contains(&v) || v.fract() != 0.)
            {
                continue;
            }

            let mut quantity = 0;
            let mut gate = 0;

            for (&j, &v) in cols.iter().zip(vs) {
                let j = j as usize;

                if v >= 1. {
                    quantity |= index[j];
                    gate |= index[pack.switch[j]];
                }
            }

            if b == 1. && gate.count_ones() > 1 {
                for j in bits(gate) {
                    block.conflicts[j] |= gate ^ (1 << j);
                }
            }

            if quantity.count_ones() < 2 {
                continue;
            }

            if b <= cap as f64 {
                block.rows.push((quantity, 0));
            } else {
                for (&j, &v) in cols.iter().zip(vs) {
                    let trigger = index[pack.switch[j as usize]];

                    if trigger != 0 && b - v <= cap as f64 {
                        block.rows.push((quantity, trigger));
                    }
                }
            }
        }

        block.rows.sort_unstable();
        block.rows.dedup();
        block
    }

    fn intersect(&mut self, other: &Self) {
        for (a, b) in self.conflicts.iter_mut().zip(other.conflicts) {
            *a &= b;
        }

        self.rows
            .retain(|pair| other.rows.binary_search(pair).is_ok());
    }

    fn resources(&self, active: u128) -> impl Iterator<Item = u128> + '_ {
        self.rows.iter().filter_map(move |&(members, gate)| {
            (gate == 0 || active & gate != 0).then_some(members & active)
        })
    }

    // Only sets with neither conflicts nor one all-covering row
    // require a search. Sets with no shared local resource give
    // particularly cheap inequalities on the prices.
    fn subsets(
        &self,
        active: u128,
        mut free: u128,
        independent: &mut Vec<u128>,
        test: &mut Vec<u128>,
        work: &mut Work<'_>,
    ) -> Option<()> {
        work.step()?;

        if active.count_ones() >= 2 {
            let mut relevant = false;
            let mut full = true;

            for covered in self.resources(active) {
                if covered == active {
                    full = false;
                    relevant = false;
                    break;
                }
                if covered.count_ones() >= 2 {
                    full = false;
                    relevant = true;
                }
            }
            if full {
                independent.push(active);
            }

            if relevant {
                test.push(active);
            }
            if independent.len() > 512 || test.len() > 8192 {
                return None;
            }
        }

        while free != 0 {
            let j = free.trailing_zeros() as usize;
            free &= free - 1;
            self.subsets(
                active | (1 << j),
                free & !self.conflicts[j],
                independent,
                test,
                work,
            )?;
        }
        Some(())
    }
}

struct Prices {
    unit: i64,
    cap: i64,
    scale: u8,
    independent: Vec<u128>,
    test: Vec<u128>,
    rejected: Vec<(u128, Weights)>,
    block: Block,
    order: Vec<usize>,
}

impl Prices {
    // Each copy of a row pays for one unit of weight on every
    // quantity it contains. Unused coefficients are nonnegative.
    fn cover(&self, active: u128, mut w: Weights, room: i64, work: &mut Work<'_>) -> Option<bool> {
        work.step()?;

        let mut total = 0;
        let mut pivot = 0;
        let mut high = 0;

        for i in bits(active) {
            total += i64::from(w[i]);

            if high < w[i] {
                high = w[i];
                pivot = i;
            }
        }

        if total * self.unit <= room {
            return Some(true);
        }
        if room < self.cap || i64::from(high) * self.unit > room {
            return Some(false);
        }

        let mut tried = [0u128; SIZE];
        let mut n = 0;

        for row in self.block.resources(active) {
            if row & (1 << pivot) == 0 || row.count_ones() < 2 {
                continue;
            }

            if tried[..n].iter().any(|&old| old & row == row) {
                continue;
            }
            if n < SIZE {
                tried[n] = row;
                n += 1;
            }

            let mut after = w;

            for i in bits(row) {
                after[i] = after[i].saturating_sub(1);
            }
            if self.cover(active, after, room - self.cap, work)? {
                return Some(true);
            }
        }

        w[pivot] -= 1;
        self.cover(active, w, room - self.unit, work)
    }

    fn choose(
        &mut self,
        depth: usize,
        required: i64,
        w: &mut Weights,
        support: u128,
        work: &mut Work<'_>,
    ) -> Option<bool> {
        work.step()?;

        let room = self.cap * i64::from(self.scale);

        if required == 0 {
            for i in 0..self.test.len() {
                let mask = self.test[i];

                if mask & !support == 0 && !self.cover(mask, *w, room, work)? {
                    if self.rejected.len() < 32 {
                        self.rejected.push((mask, *w));
                    }
                    self.test.swap(0, i);
                    return Some(false);
                }
            }
            return Some(true);
        }
        if depth == self.order.len() {
            return Some(false);
        }
        let mut upper = [i64::from(self.scale); SIZE];

        for &mask in &self.independent {
            let left =
                room / self.unit - bits(mask & support).map(|k| i64::from(w[k])).sum::<i64>();

            for k in bits(mask & !support) {
                upper[k] = upper[k].min(left);
            }
        }
        let j = self.order[depth];
        let tail = self.order[depth + 1..]
            .iter()
            .map(|&k| upper[k])
            .sum::<i64>();

        for price in (required - tail).max(0)..=upper[j].min(required) {
            w[j] = price as u8;
            let mask = if price > 0 { support | 1 << j } else { support };

            // The same unsupported combination would reject all
            // extensions, including higher prices on the same items.
            if price > 0
                && self.rejected.iter().any(|&(bad, ref costs)| {
                    bad & (1 << j) != 0 && bad & !mask == 0 && bits(bad).all(|k| w[k] >= costs[k])
                })
            {
                continue;
            }

            if self.choose(depth + 1, required - price, w, mask, work)? {
                return Some(true);
            }
        }
        w[j] = 0;
        Some(false)
    }

    fn prove(
        block: Block,
        count: usize,
        copies: i64,
        unit: i64,
        cap: i64,
        work: &mut Work<'_>,
    ) -> Option<i64> {
        // Represent the capacity ratio exactly for small denominators.
        let scale = (unit / gcd(unit, cap)).min(6);
        let target = (copies * cap * scale) / unit + 1;

        if target > count as i64 * scale || cap * scale > 12 * unit {
            return None;
        }
        let mut prices = Self {
            unit,
            cap,
            scale: scale as u8,
            independent: Vec::new(),
            test: Vec::new(),
            rejected: Vec::new(),
            block,
            order: (0..count).collect(),
        };
        prices.block.subsets(
            0,
            (1 << count) - 1,
            &mut prices.independent,
            &mut prices.test,
            work,
        )?;
        prices.test.sort_unstable_by_key(|s| s.count_ones());
        prices
            .independent
            .sort_unstable_by_key(|s| std::cmp::Reverse(s.count_ones()));
        let mut maximal = Vec::new();

        for m in prices.independent {
            if !maximal.iter().any(|&other| m & other == m) {
                maximal.push(m);
            }
        }
        prices.independent = maximal;
        prices.order.sort_unstable_by_key(|&j| {
            std::cmp::Reverse(
                prices
                    .independent
                    .iter()
                    .filter(|&&m| m & (1 << j) != 0)
                    .count(),
            )
        });
        let mut w = [0; SIZE];

        if !prices.choose(0, target, &mut w, 0, work)? {
            return None;
        }

        // Increase individual prices while both the local resource
        // covers and independent sets permit it. On interruption the
        // previous, completely checked weights remain valid.
        let mut value = target;

        for j in 0..count {
            let bit = 1 << j;

            while w[j] < prices.scale {
                w[j] += 1;
                let affordable = prices
                    .independent
                    .iter()
                    .filter(|&&m| m & bit != 0)
                    .all(|&m| bits(m).map(|k| i64::from(w[k])).sum::<i64>() * unit <= cap * scale);

                if !affordable
                    || prices.test.iter().filter(|&&m| m & bit != 0).any(|&m| {
                        bits(m).all(|k| w[k] != 0)
                            && prices.cover(m, w, cap * scale, work) != Some(true)
                    })
                {
                    w[j] -= 1;
                    break;
                }

                value += 1;
            }
        }

        Some(value * unit / scale - copies * cap)
    }
}

pub(super) fn certify(
    pack: &Packing<'_>,
    ids: &[usize],
    stop: &impl Fn() -> bool,
) -> Option<(f64, Vec<usize>)> {
    let p = pack.p;
    let sign = p.sense().sign();
    let rhs = p.row_bounds().upper();
    let reward = -sign * p.objective()[pack.switch[*ids.first()?]];

    if p.offset() != 0.
        || ids.len() > 1024
        || !(1.0..=1e6).contains(&reward)
        || reward.fract() != 0.
        || ids
            .iter()
            .any(|&z| p.objective()[z] != 0. || sign * p.objective()[pack.switch[z]] != -reward)
    {
        return None;
    }

    if stop() {
        return None;
    }

    let unit = pack
        .units
        .iter()
        .map(|&i| rhs[i])
        .fold(f64::INFINITY, f64::min);

    let cap = pack
        .units
        .iter()
        .map(|&i| rhs[i])
        .filter(|&b| b > unit)
        .fold(f64::INFINITY, f64::min);

    if unit < 1. || cap > 1e6 || unit.fract() != 0. || cap.fract() != 0. {
        return None;
    }

    let budgets: Vec<_> = pack
        .units
        .iter()
        .copied()
        .filter(|&i| rhs[i] == unit)
        .collect();

    let mut group = vec![usize::MAX; p.num_vars()];

    for (g, &i) in budgets.iter().enumerate() {
        for &j in p.constraints().row(i).0 {
            if std::mem::replace(&mut group[j as usize], g) != usize::MAX {
                return None;
            }
        }
    }

    if ids.iter().any(|&z| group[pack.switch[z]] == usize::MAX) {
        return None;
    }

    let lanes = blocks::split(p, &pack.columns, &budgets, 128, stop)?;
    let largest = lanes.iter().max_by_key(|lane| lane.cols.len())?;
    let mut family: Vec<_> = largest
        .cols
        .iter()
        .map(|&j| group[j])
        .filter(|&g| g != usize::MAX)
        .collect();

    if !(2..=SIZE).contains(&family.len()) {
        return None;
    }
    family.sort_unstable();

    let mut common: Option<Block> = None;
    let mut copies = 0;

    let mut index = vec![0u128; p.num_vars()];

    for lane in &lanes {
        if stop() {
            return None;
        }

        let mut seen = 0;

        for &j in &lane.cols {
            if let Ok(k) = family.binary_search(&group[j]) {
                let bit = 1 << k;

                if seen & bit != 0 {
                    return None;
                }
                seen |= bit;
                index[j] = bit;
            }
        }
        if seen == 0 {
            continue;
        }

        copies += 1;
        let current = Block::read(pack, &lane.rows, &index, cap as i64);

        if let Some(first) = &mut common {
            first.intersect(&current);
        } else {
            common = Some(current);
        }
    }

    let mut work = Work {
        stop,
        left: 2_000_000,
    };
    let saving = Prices::prove(
        common?,
        family.len(),
        copies,
        unit as i64,
        cap as i64,
        &mut work,
    )?;
    // At most 1024 products, budgets and rewards <= 10^6. The
    // integer weighted sums and final objective fit exactly in f64.
    Some((
        -reward * (budgets.len() as f64 * unit - saving as f64),
        budgets,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Problem};

    // Two periods and four products. The first pair cannot run
    // together. Each choice triggers a row covering all production.
    fn example(unit: i32, cap: i32, conflict: [bool; 2], reward: f64) -> Problem {
        let (u, c) = (f64::from(unit), f64::from(cap));
        let mut upper = Vec::new();
        let mut entries = Vec::new();
        let mut add = |rhs: f64, terms: Vec<(usize, f64)>| {
            let i = upper.len();
            upper.push(rhs);
            entries.extend(terms.into_iter().map(|(j, v)| (i, j, v)));
        };

        for j in 0..4 {
            add(u, vec![(j, 1.), (j + 4, 1.)]);
        }

        for j in 0..8 {
            add(0., vec![(j, 1.), (j + 8, -u)]);
        }

        for (t, blocked) in conflict.into_iter().enumerate() {
            let j = 4 * t;

            if blocked {
                add(1., vec![(j + 8, 1.), (j + 9, 1.)]);
            }

            add(c, vec![(j + 2, 1.), (j + 3, 1.)]);

            for k in j..j + 2 {
                add(2. * c, vec![(k, 1.), (j + 2, 1.), (j + 3, 1.), (k + 8, c)]);
            }
        }

        let mut hi = vec![f64::INFINITY; 16];
        hi[8..].fill(1.);
        let mut objective = vec![0.; 16];
        objective[..8].fill(reward);

        Problem::maximize(
            objective,
            Csr::from_triplets(upper.len(), 16, entries).unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY; upper.len()], upper).unwrap(),
            Bounds::new(vec![0.; 16], hi).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn a_resource_needs_to_cover_each_possible_choice_in_both_periods() {
        let ids = (8..16).rev().collect::<Vec<_>>();

        for (unit, cap, reward) in [(2, 3, 1.), (3, 4, 5.), (6, 10, 3.)] {
            let p = example(unit, cap, [true; 2], reward);
            let pack = Packing::read(&p, &ids).unwrap();
            let exact = -2. * f64::from(cap) * reward;
            assert_eq!(certify(&pack, &ids, &|| false).map(|p| p.0), Some(exact));
            assert!(certify(&pack, &ids, &|| true).is_none());
            let mut x = vec![0.; 16];

            for j in 0..2 {
                x[5 * j] = f64::from(unit);
                x[5 * j + 2] = f64::from(cap - unit);
                x[5 * j + 8] = 1.;
                x[5 * j + 10] = 1.;
            }
            let point = super::super::super::candidate(&p, x, &ids, 0.).unwrap();
            assert_eq!(point.objective, -exact);
        }
    }

    #[test]
    fn one_missing_conflict_keeps_the_fractional_full_budget_solution() {
        let p = example(2, 3, [true, false], 1.);
        let ids = (8..16).collect::<Vec<_>>();
        let pack = Packing::read(&p, &ids).unwrap();
        // The second period can now serve the two first products
        // together. A common proof cannot use the first conflict.
        assert!(certify(&pack, &ids, &|| false).is_none());
        let x = vec![
            0., 0., 1.5, 1.5, 2., 2., 0.5, 0.5, 0., 0., 1., 1., 1., 1., 1., 1.,
        ];
        assert_eq!(
            super::super::super::candidate(&p, x, &ids, 0.)
                .unwrap()
                .objective,
            8.
        );
    }
}
