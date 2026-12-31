//! Independent sets of binary counts sharing purchased capacity.
//!
//! Enumerate feasible selections within each connected component of
//! the count rows. Only the loads couple these components. To bound
//! a completion, value each unit of demand at the cheapest offer rate
//! for its resource. The cheapest selection in every remaining group
//! then gives a lower bound even when lots can cover several groups.
//! Round rates down in integer arithmetic. Check the winning point
//! against every original row, including any relaxed purchase limits.

use super::{CELLS, INF, Incumbent, Load, N, Problem, Rule, Use, VISITS, candidate, units};

mod trails;

const SCALE: i64 = 256;
const OPTIONS: usize = 4096;

#[derive(Default)]
struct Column {
    parent: u16,
    local: u8,
    head: u16,
    occurrences: u8,
    reversed: bool,
    fee: u32,
    weight: i64,
}

fn root(c: &mut [Column], mut k: usize) -> u16 {
    while c[k].parent as usize != k {
        let parent = c[k].parent as usize;
        c[k].parent = c[parent].parent;
        k = c[k].parent as usize;
    }
    k as u16
}

struct Tariff {
    load: Load,
    row: usize,
    rate: i64,
}

struct Pool {
    columns: Vec<Column>,
    uses: Vec<Use>,
    prices: Vec<u32>,
    tariffs: Vec<Tariff>,
    base: f64,
}

struct Group {
    first: usize,
    options: std::ops::Range<usize>,
    low: i64,
    selected: u128,
    best: u128,
}

struct Search<'a> {
    pool: Pool,
    members: Vec<usize>,
    options: Vec<(i64, u128)>,
    groups: Vec<Group>,
    best: u32,
    left: u64,
    stop: &'a dyn Fn() -> bool,
}

impl Pool {
    // Every nonzero price belongs to a seller. The other columns
    // are bits and can each draw from multiple capacity rows.
    fn read(
        p: &Problem,
        tick: f64,
        rules: &mut Vec<(u16, u16)>,
        members: &mut Vec<usize>,
        stop: &dyn Fn() -> bool,
    ) -> Option<Self> {
        let sign = p.sense().sign();
        let mut users = 0;
        let mut base = p.offset() / tick;
        let bound = (1_u64 << 50) as f64;

        if base.abs() > bound {
            return None;
        }
        for (j, &c) in p.objective().iter().enumerate() {
            let h = p.var_bounds().upper()[j];
            let v = sign * c / tick;

            if p.var_bounds().lower()[j] != 0.
                || h.fract() != 0.
                || h > 65535.
                || v.fract() != 0.
                || v.abs() >= f64::from(INF)
            {
                return None;
            }
            // Measure purchases from the least expensive endpoint.
            // A reversed seller's entire starting credit is exact
            // because the scaled price times its bound is below 2^48.
            if v < 0. {
                base += sign * v * h;

                if base.abs() > bound {
                    return None;
                }
            }

            if v == 0. {
                if h != 1. {
                    return None;
                }

                users += 1;
            }
        }
        if users < 2 || users == p.num_vars() {
            return None;
        }

        // Reject unrelated pure integer models before allocating the
        // incidence graph. A priced variable in a mixed row must
        // supply capacity when increased from its cheaper endpoint.
        let a = p.constraints();
        let mut counts = 0;
        let mut mixed = 0;
        let b = p.row_bounds();

        for i in 0..p.num_rows() {
            let (cols, vs) = a.row(i);
            let user = |j: u32| p.objective()[j as usize] == 0.;

            if !cols.iter().any(|&j| user(j)) {
                continue;
            }

            if cols.iter().all(|&j| user(j)) {
                if cols.len() > N || vs.iter().any(|v| v.abs() != 1.) {
                    return None;
                }

                counts += 1;
            } else {
                let lower = b.lower()[i].is_finite();

                if lower == b.upper()[i].is_finite()
                    || cols.iter().zip(vs).any(|(&j, &v)| {
                        !user(j) && ((v > 0.) != (sign * p.objective()[j as usize] < 0.)) != lower
                    })
                {
                    return None;
                }

                mixed += 1;
            }
        }

        if counts == 0 || mixed == 0 || mixed > 256 || stop() {
            return None;
        }

        let mut columns: Vec<_> = p
            .objective()
            .iter()
            .enumerate()
            .map(|(j, &c)| Column {
                parent: j as u16,
                fee: (c.abs() / tick) as u32,
                reversed: sign * c < 0.,
                ..Column::default()
            })
            .collect();

        for &j in a.col_idx() {
            let count = &mut columns[j as usize].occurrences;
            *count = count.saturating_add(1);
        }

        let mut cells = 0usize;
        let mut uses = 0;
        let mut mass = 0u32;
        let mut tariffs = Vec::with_capacity(mixed);

        rules.reserve_exact(counts);

        for i in 0..p.num_rows() {
            if i % 128 == 0 && stop() {
                return None;
            }
            let (js, vs) = a.row(i);
            let bits = js.iter().filter(|&&j| columns[j as usize].fee == 0).count();

            if bits == 0
                && (js.is_empty() || js.iter().any(|&j| columns[j as usize].occurrences > 1))
            {
                // Relax a side condition on purchases. Integer rows
                // of this size evaluate exactly in the final check.
                if vs.iter().any(|v| v.fract() != 0. || v.abs() > 65535.) {
                    return None;
                }

                continue;
            }

            if bits == js.len() {
                let first = root(&mut columns, js[0] as usize);

                for &j in &js[1..] {
                    let other = root(&mut columns, j as usize);
                    columns[other as usize].parent = first;
                }

                rules.push((first, i as u16));
                continue;
            }

            if tariffs.len() > u8::MAX as usize {
                return None;
            }

            let b = p.row_bounds();
            let (l, h) = (b.lower()[i], b.upper()[i]);
            let (sign, mut rhs) = if l == f64::NEG_INFINITY {
                (1., h)
            } else if h == f64::INFINITY {
                (-1., -l)
            } else {
                return None;
            };
            // The terms below are integral. Tighten before shifting
            // so that a fractional shortfall survives cancellation.
            rhs = rhs.floor();

            if rhs.abs() > 65535. {
                return None;
            }

            let mut demand = 0i32;
            let mut rate = i64::MAX;

            for (&j, &v) in js.iter().zip(vs) {
                if v.fract() != 0. || v == 0. || v.abs() > 65535. {
                    return None;
                }

                let col = &mut columns[j as usize];
                let negative = sign * v < 0.;

                if col.fee > 0 {
                    if negative == col.reversed || col.head != 0 {
                        return None;
                    }
                    if col.reversed {
                        rhs -= v * sign * p.var_bounds().upper()[j as usize];
                    }

                    rate = rate.min(SCALE * i64::from(col.fee) / (v.abs() as i64));
                } else {
                    // Complement a bit only if all its loads agree.
                    if col.head != 0 && negative != col.reversed {
                        return None;
                    }
                    col.reversed = negative;

                    if negative {
                        rhs -= v * sign;
                    }

                    demand += v.abs() as i32;
                    uses += 1;
                }

                // During recognition only, mark columns already used.
                col.head = 1;
            }
            if rhs.abs() > 65535. {
                return None;
            }
            // Rates are below 2^40. Limiting total absolute demand
            // and credits to 2^21 bounds every scaled sum by 2^61.
            mass += demand as u32 + rhs.abs() as u32;

            if mass > 1 << 21 {
                return None;
            }

            let width = (1 + demand - rhs as i32).max(1) as usize;
            cells = cells.checked_add(width.checked_mul(js.len() - bits)?)?;

            if cells > CELLS {
                return None;
            }

            tariffs.push(Tariff {
                load: Load::new(-(rhs as i32), width),
                row: i,
                rate,
            });
        }

        members.reserve_exact(users);

        for j in 0..columns.len() {
            if columns[j].fee == 0 {
                columns[j].head = 0;
                columns[j].parent = root(&mut columns, j);
                members.push(j);
            }
        }

        members.sort_unstable_by_key(|&j| columns[j].parent);

        for (j, _) in rules.iter_mut() {
            *j = columns[*j as usize].parent;
        }
        rules.sort_unstable();

        Some(Self {
            base,
            columns,
            uses: Vec::with_capacity(uses),
            prices: Vec::with_capacity(cells),
            tariffs,
        })
    }

    fn prepare(&mut self, p: &Problem, stop: &dyn Fn() -> bool) -> Option<(u32, i64)> {
        let mut paid = 0u32;
        let mut floor = 0;

        for (r, tariff) in self.tariffs.iter_mut().enumerate() {
            if stop() {
                return None;
            }

            let load = &mut tariff.load;
            load.build(p, tariff.row, &mut self.prices, |j, units, _| {
                let col = &mut self.columns[j];

                if col.fee != 0 {
                    return Some(col.fee);
                }

                self.uses.push(Use {
                    resource: r as u8,
                    units,
                    prev: col.head,
                });
                col.head = self.uses.len() as u16;
                col.weight += tariff.rate * i64::from(units);
                None
            });
            paid = paid.saturating_add(load.price(&self.prices));
            // An allowance reduces the bound, even if it is unused.
            floor += tariff.rate * i64::from(load.net);
        }

        (paid != INF).then_some((paid, floor))
    }

    fn update(&mut self, members: &[usize], mut bits: u128, add: bool) -> u32 {
        let mut inc = 0u32;

        while bits != 0 {
            let j = members[bits.trailing_zeros() as usize];
            bits &= bits - 1;
            let mut k = self.columns[j].head;

            while k != 0 {
                let change = &self.uses[k as usize - 1];
                let load = &mut self.tariffs[change.resource as usize].load;

                if add {
                    let before = load.price(&self.prices);
                    load.net += i32::from(change.units);
                    inc = inc.saturating_add(load.price(&self.prices) - before);
                } else {
                    load.net -= i32::from(change.units);
                }

                k = change.prev;
            }
        }
        inc
    }
}

impl Search<'_> {
    fn spend(&mut self) -> Option<()> {
        if self.left == 0 || self.left.is_multiple_of(64) && (self.stop)() {
            return None;
        }
        self.left -= 1;
        Some(())
    }

    fn collect(&mut self, rows: &[(u16, u16)], p: &Problem) -> Option<i64> {
        let mut floor = 0;
        let mut first = 0;
        let mut rules = [Rule::default(); N];

        for block in rows.chunk_by(|x, y| x.0 == y.0) {
            if (self.stop)() || block.len() > N || self.groups.len() >= N {
                return None;
            }
            let parent = block[0].0;
            let c = &mut self.pool.columns;

            while first < self.members.len() && c[self.members[first]].parent != parent {
                first += 1;
            }
            let mut end = first;
            let mut reversed = 0;

            while end < self.members.len() && c[self.members[end]].parent == parent {
                if end - first == N {
                    return None;
                }
                let q = &mut c[self.members[end]];
                q.local = (end - first) as u8;

                if q.reversed {
                    reversed |= 1u128 << q.local;
                }

                end += 1;
            }

            let rows = &mut rules[..block.len()];

            for (row, &(_, i)) in rows.iter_mut().zip(block) {
                *row = Rule::read(p, i as usize, |j| c[j].local as usize)?;
                row.reverse(reversed);
            }

            let start = self.options.len();

            if let Some(trail) = trails::Trail::read(rows, first, end - first) {
                trail.enumerate(self)?;
            } else {
                self.enumerate(rows, first, 0, u128::MAX)?;
            }
            let slice = &mut self.options[start..];
            slice.sort_unstable();
            let low = slice.first()?.0;
            floor += low;
            self.groups.push(Group {
                first,
                options: start..self.options.len(),
                low,
                selected: 0,
                best: 0,
            });
            first = end;
        }

        // Try groups with the largest range of possible payments
        // first. An expensive alternative can then prune a whole tail.
        self.groups
            .sort_unstable_by_key(|g| g.low - self.options[g.options.end - 1].0);

        Some(floor)
    }

    // Stop at the first feasible subset on a branch. No superset
    // consumes less, and only the consumption affects the price.
    fn enumerate(&mut self, rules: &[Rule], first: usize, x: u128, mut free: u128) -> Option<()> {
        self.spend()?;

        let mut candidates = 0;
        let mut branches = i32::MAX;

        for rule in rules {
            let (bits, need) = rule.missing(x);

            if need > 0 {
                let columns = bits & free;
                let ways = columns.count_ones() as i32 - need + 1;

                if ways <= 0 {
                    return Some(());
                }
                if ways < branches {
                    candidates = columns;
                    branches = ways;
                }
            }
        }
        if candidates == 0 {
            if self.options.len() >= OPTIONS {
                return None;
            }

            let mut score = 0;
            let mut mask = x;

            while mask != 0 {
                let j = self.members[first + mask.trailing_zeros() as usize];
                mask &= mask - 1;
                score += self.pool.columns[j].weight;
            }
            self.options.push((score, x));
            return Some(());
        }
        for _ in 0..branches {
            let bit = 1u128 << candidates.trailing_zeros();
            candidates ^= bit;
            free ^= bit;
            self.enumerate(rules, first, x | bit, free)?;
        }
        Some(())
    }

    fn search(&mut self, g: usize, cost: u32, floor: i64) -> Option<()> {
        if g == self.groups.len() {
            self.best = cost;

            for group in &mut self.groups {
                group.best = group.selected;
            }
            return Some(());
        }
        let group = &self.groups[g];
        let (first, low) = (group.first, group.low);

        for k in group.options.clone() {
            let (w, x) = self.options[k];
            // Replace the cheapest possible demand with the actual
            // selection. Even with overbuying, the final integral cost
            // cannot improve unless this lower bound reaches best-1.
            let bound = floor + w - low;

            if bound > SCALE * (i64::from(self.best) - 1) || cost >= self.best {
                break;
            }
            self.spend()?;
            let value = cost.saturating_add(self.pool.update(&self.members[first..], x, true));

            if value < self.best {
                self.groups[g].selected = x;
                self.search(g + 1, value, bound)?;
            }
            self.pool.update(&self.members[first..], x, false);
        }
        Some(())
    }

    fn point(&mut self, p: &Problem) -> Option<Vec<f64>> {
        let mut x = vec![0.; p.num_vars()];

        for group in &self.groups {
            let members = &self.members[group.first..];
            let mut bits = group.best;
            self.pool.update(members, bits, true);

            while bits != 0 {
                x[members[bits.trailing_zeros() as usize]] = 1.;
                bits &= bits - 1;
            }
        }
        let c = &self.pool.columns;

        for t in &self.pool.tariffs {
            t.load.recover(p, t.row, &self.pool.prices, &mut x, |j| {
                let fee = c[j].fee;
                (fee > 0).then_some(fee)
            })?;
        }

        for (j, q) in c.iter().enumerate() {
            if q.reversed {
                x[j] = p.var_bounds().upper()[j] - x[j];
            }
        }
        Some(x)
    }
}

pub(super) fn solve(
    p: &Problem,
    ids: &[usize],
    limit: u64,
    stop: &dyn Fn() -> bool,
) -> Option<Incumbent> {
    // Column and row indices, including demand links, use u16.
    if p.num_vars() > 4096 || p.num_rows() > 4096 || p.constraints().nnz() > u16::MAX as usize {
        return None;
    }
    let tick = units::price_tick(p)?;
    let mut rules = Vec::new();
    let mut members = Vec::new();
    let mut pool = Pool::read(p, tick, &mut rules, &mut members, stop)?;
    let (initial, offset) = pool.prepare(p, stop)?;
    let mut search = Search {
        pool,
        members,
        options: Vec::new(),
        groups: Vec::new(),
        best: INF,
        left: limit.min(VISITS),
        stop,
    };
    let floor = offset + search.collect(&rules, p)?;
    drop(rules);

    search.search(0, initial, floor)?;

    if search.best == INF || stop() {
        return None;
    }

    // A feasible minimizer of a relaxation solves the original.
    // Reject a cheaper relaxed point that violates a purchase limit.
    let x = search.point(p)?;
    let answer = candidate(p, x, ids, 0.)?;
    (answer.objective == (search.pool.base + p.sense().sign() * f64::from(search.best)) * tick)
        .then_some(answer)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    fn menu(minimum: f64) -> Problem {
        let mut terms = Vec::new();
        let mut fees = vec![0.; 160];
        fees.extend([3., 4., 5., 6., 7., 2.]);
        let mut upper = vec![1.; 160];
        upper.extend([40., 40., 40., 40., 40., 4.]);

        for j in 0..160 {
            terms.push((j / 5, j, 1.));
            terms.push((32 + j % 5, j, 2.));
        }
        for r in 0..5 {
            terms.push((32 + r, 160 + r, -2.));
            terms.push((37, 160 + r, 1.));
        }
        // A standing deficit must be purchased even with no choices.
        terms.push((38, 165, 3.));
        let mut lo = vec![1.; 32];
        let mut hi = lo.clone();
        lo.extend([f64::NEG_INFINITY; 5]);
        hi.extend([0.; 5]);
        lo.extend([minimum, 5.]);
        hi.extend([f64::INFINITY; 2]);

        Problem::minimize(
            fees,
            Csr::from_triplets(39, 166, terms).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 166], upper).unwrap(),
        )
        .unwrap()
        .with_offset(-0.25)
        .unwrap()
    }

    #[test]
    fn more_than_one_word_of_choices_shares_a_single_purchase() {
        let ids: Vec<_> = (0..166).rev().collect();
        let p = menu(32.);
        let answer = solve(&p, &ids, VISITS, &|| false).unwrap();
        assert_eq!(answer.violation, 0.);
        assert_eq!(answer.objective, 99.75);
        assert_eq!(&answer.x[160..], [32., 0., 0., 0., 0., 2.]);
        assert!(solve(&p, &ids, 1, &|| false).is_none());
        assert!(solve(&p, &ids, VISITS, &|| true).is_none());
        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!((result.nodes, result.iterations), (0, 0));
        assert_eq!(result.incumbent.unwrap().objective, 99.75);
    }

    #[test]
    fn complemented_orders_start_from_the_full_seller_credit() {
        for (sign, rhs, value, w) in [
            (1., 8., 9., 0.),
            (-1., 8., 9., 0.),
            (1., 8f64.next_down(), 7., 1.),
            (-1., 7.5, 7., 1.),
        ] {
            let make = if sign > 0. {
                Problem::minimize
            } else {
                Problem::maximize
            };

            // Paying to reduce z from four to three buys two units
            // for three. Buying both units from w would cost four.
            let p = make(
                vec![0., 0., -3. * sign, 2. * sign],
                Csr::from_triplets(
                    2,
                    4,
                    [
                        (0, 0, 1.),
                        (0, 1, 1.),
                        (1, 0, 3.),
                        (1, 1, 2.),
                        (1, 2, 2.),
                        (1, 3, -1.),
                    ],
                )
                .unwrap(),
                Bounds::new(vec![1., f64::NEG_INFINITY], vec![1., rhs]).unwrap(),
                Bounds::new(vec![0.; 4], vec![1., 1., 4., 8.]).unwrap(),
            )
            .unwrap()
            .with_offset(0.125)
            .unwrap();
            let point = solve(&p, &[0, 1, 2, 3], VISITS, &|| false).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, 0.125 - value * sign);
            assert_eq!(point.x, [0., 1., 3., w]);
        }
    }

    #[test]
    fn purchase_side_constraint_can_invalidate_the_relaxed_minimum() {
        assert!(solve(&menu(33.), &(0..166).collect::<Vec<_>>(), VISITS, &|| false).is_none());
    }
}
