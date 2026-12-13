//! Recognize cover equalities followed by per-worker, per-day cliques.
//! The indexing convention only guides proposals. The full model checks them.

use super::{Block, Plan, Prices, Problem, Roster, Simplex, WIDTH};

mod bound;

struct Cost {
    local: Vec<[u16; 125]>,
    runs: Vec<u16>,
    count: [u16; WIDTH],
    groups: Vec<u32>,
}

impl Cost {
    fn new(days: usize) -> Self {
        Self {
            local: vec![[0; 125]; days - 2],
            runs: vec![0; 3 * WIDTH * WIDTH],
            count: [0; WIDTH],
            groups: vec![],
        }
    }

    fn pack(self, blocks: &mut Vec<Block>) -> Prices {
        // At most (29 + 24) blocks per worker, 128 workers.
        let mut intern = |block: Block| -> u16 {
            if let Some(i) = blocks.iter().position(|b| b == &block) {
                return i as u16;
            }
            blocks.push(block);
            (blocks.len() - 1) as u16
        };

        let mut prices = Prices {
            count: self.count,
            ..Prices::default()
        };

        if self.runs[2 * WIDTH * WIDTH..].iter().any(|&c| c != 0) {
            prices.groups[..self.groups.len()].copy_from_slice(&self.groups);
        }

        for (id, row) in prices.local.iter_mut().zip(self.local) {
            let mut block = [0; 128];
            block[..125].copy_from_slice(&row);
            *id = intern(block);
        }

        for (id, block) in prices.runs.iter_mut().zip(self.runs.as_chunks::<128>().0) {
            *id = intern(*block);
        }

        prices
    }
}

struct Builder {
    days: usize,
    kinds: usize,
    columns: Vec<u32>,
    plans: Vec<Plan>,
    costs: Vec<Cost>,
}

#[derive(Clone, Copy)]
enum Role {
    Other,
    Shift(usize, usize, usize),
    Group(usize, usize),
    Interval(usize, usize, u32),
}

fn layout(p: &Problem, seed: &[f64], roles: &mut [Role]) -> Option<Builder> {
    let a = p.constraints();
    let r = p.row_bounds();
    let workers = a.row(0).0.len();

    if !(2..=128).contains(&workers) {
        return None;
    }

    let covers = (0..p.num_rows())
        .take_while(|&i| {
            let (js, v) = a.row(i);
            r.lower()[i] == r.upper()[i] && js.len() == workers && v.iter().all(|&x| x == 1.)
        })
        .count();

    if covers == 0 || covers == p.num_rows() {
        return None;
    }
    let kinds = a.row(covers).0.len();

    if !(1..=4).contains(&kinds) || !covers.is_multiple_of(kinds) {
        return None;
    }
    let days = covers / kinds;

    if !(3..WIDTH).contains(&days) || covers + workers * days > p.num_rows() {
        return None;
    }
    let mut cover = vec![usize::MAX; p.num_vars()];

    for i in 0..covers {
        for &j in a.row(i).0 {
            if p.var_bounds().upper()[j as usize] != 1.
                || std::mem::replace(&mut cover[j as usize], i) != usize::MAX
            {
                return None;
            }
        }
    }

    let mut plans = vec![Plan::default(); workers];

    let mut columns = vec![u32::MAX; workers * covers];

    for (w, plan) in plans.iter_mut().enumerate() {
        for d in 0..days {
            let i = covers + w * days + d;
            let (js, v) = a.row(i);

            if js.len() != kinds || r.upper()[i] != 1. || v.iter().any(|&x| x != 1.) {
                return None;
            }

            for &col in js {
                let j = col as usize;
                let t = cover[j];

                if !matches!(roles[j], Role::Other)
                    || t / kinds != d
                    || std::mem::replace(&mut columns[w * covers + t], col) != u32::MAX
                {
                    return None;
                }
                let k = t % kinds + 1;
                roles[j] = Role::Shift(w, d, k);

                if seed[j] == 1. {
                    plan.shifts[d] = k as u8;
                    plan.work |= 1 << d;
                }
            }
        }
    }

    Some(Builder {
        days,
        kinds,
        plans,
        columns,
        costs: (0..workers).map(|_| Cost::new(days)).collect(),
    })
}

fn windows(
    p: &Problem,
    roster: &mut Builder,
    roles: &mut [Role],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let r = p.row_bounds();
    let a = p.constraints();

    // A day can activate a group of days. An equality partitions work
    // (or rest) into intervals. Collect the support of each interval.
    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (js, v) = a.row(i);
        let eq = r.lower()[i] == r.upper()[i];

        if !eq && (js.len() != roster.kinds + 1 || r.lower()[i] != 0.) {
            continue;
        }

        let mut shifts = js
            .iter()
            .zip(v)
            .filter_map(|(&j, &x)| match roles[j as usize] {
                Role::Shift(w, d, _) => Some((w, d, x)),
                _ => None,
            });
        let Some((w, d, x)) = shifts.next() else {
            continue;
        };

        if shifts.filter(|&s| s == (w, d, x)).count() + 1 != roster.kinds {
            continue;
        }

        for (&j, &y) in js.iter().zip(v) {
            let role = &mut roles[j as usize];

            if matches!(role, Role::Shift(..)) {
                continue;
            }

            if eq && x == 1. && r.lower()[i] == (y + 1.) / 2. {
                interval(role, w, usize::from(y > 0.), d)?;
            } else if !eq && x < 0. && y > 0. {
                let cost = &mut roster.costs[w];
                let g = match *role {
                    Role::Other if cost.groups.len() < 8 => {
                        cost.groups.push(0);
                        *role = Role::Group(w, cost.groups.len() - 1);
                        cost.groups.len() - 1
                    }
                    Role::Group(owner, g) if owner == w => g,
                    _ => return None,
                };
                cost.groups[g] |= 1 << d;
            }
        }
    }

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        if r.lower()[i] != 0. || r.upper()[i] != 0. {
            continue;
        }
        let (js, v) = a.row(i);
        let Some((w, g)) = js
            .iter()
            .zip(v)
            .find_map(|(&j, &y)| match roles[j as usize] {
                Role::Group(w, g) if y > 0. => Some((w, g)),
                _ => None,
            })
        else {
            continue;
        };

        for (&j, &x) in js.iter().zip(v) {
            if x < 0. {
                interval(&mut roles[j as usize], w, 2, g)?;
            }
        }
    }
    Some(())
}

fn interval(role: &mut Role, w: usize, kind: usize, d: usize) -> Option<()> {
    let mask = match *role {
        Role::Other => 0,
        Role::Interval(owner, k, m) if owner == w && kind == k => m,
        _ => return None,
    };
    *role = Role::Interval(w, kind, mask | 1 << d);
    Some(())
}

pub(super) fn compile(
    p: &Problem,
    simplex: &Simplex,
    seed: &[f64],
    stop: &impl Fn() -> bool,
) -> Option<(Roster, Option<bound::Dual>)> {
    if p.num_rows() == 0 || p.sense() != crate::Sense::Minimize || stop() {
        return None;
    }
    let mut roles = vec![Role::Other; p.num_vars()];
    let mut roster = layout(p, seed, &mut roles)?;
    windows(p, &mut roster, &mut roles, stop)?;

    for (j, &role) in roles.iter().enumerate() {
        if j % 1024 == 0 && stop() {
            return None;
        }
        let price = p.objective()[j];

        if !(0.0..=65535.).contains(&price) || price.fract() != 0. {
            return None;
        }
        let price = price as u16;

        if let Role::Interval(w, k, mask) = role {
            let start = mask.trailing_zeros() as usize;
            let end = 32 - mask.leading_zeros() as usize;

            if mask.count_ones() as usize != end - start {
                return None;
            }
            roster.costs[w].runs[k * WIDTH * WIDTH + start * WIDTH + end] = price;
        }
    }
    penalties(p, &mut roster, &roles, simplex, stop)?;
    // Project only the interval and slack costs. Day pricing adds
    // the cheapest shift separately, so include shift prices only after
    // the projection to avoid double charging.
    let dual = bound::prepare(p, simplex, &roster, &roles, stop);

    for (j, &role) in roles.iter().enumerate() {
        if let Role::Shift(w, d, k) = role {
            let price = p.objective()[j] as u16;
            let start = d.min(roster.days - 3);

            for (code, value) in roster.costs[w].local[start].iter_mut().enumerate() {
                if code / [1, 5, 25][d - start] % 5 == k {
                    *value = value.checked_add(price)?;
                }
            }
        }
    }

    let mut blocks = vec![];
    let mut prices = Vec::with_capacity(roster.costs.len());

    for cost in roster.costs {
        if stop() {
            return None;
        }

        prices.push(cost.pack(&mut blocks));
    }
    Some((
        Roster {
            days: roster.days,
            kinds: roster.kinds,
            columns: roster.columns,
            plans: roster.plans,
            prices,
            blocks,
        },
        dual,
    ))
}

// A paid slack can relax multiple rows. For each shift pattern, charge
// only the largest required value of that column, once.
fn penalties(
    p: &Problem,
    roster: &mut Builder,
    roles: &[Role],
    simplex: &Simplex,
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let r = p.row_bounds();

    for (j, role) in roles.iter().enumerate() {
        if j % 128 == 0 && stop() {
            return None;
        }
        let price = p.objective()[j];

        if !matches!(role, Role::Other) || price == 0. {
            continue;
        }

        let rows = simplex.column_rows(j);
        let mut owner = None;
        let mut mask = 0u32;
        let mut count = true;

        for &i in rows {
            let (js, v) = p.constraints().row(i as usize);
            count &= js.len() == roster.days * roster.kinds + 1;

            for (&col, &a) in js.iter().zip(v) {
                let w = match roles[col as usize] {
                    Role::Other if col as usize == j => continue,
                    Role::Shift(w, d, _) => {
                        mask |= 1 << d;
                        count &= a > 0.;
                        w
                    }
                    Role::Group(w, g) => {
                        mask |= roster.costs[w].groups[g];
                        count = false;
                        w
                    }
                    _ => return None,
                };

                if owner.replace(w).is_some_and(|other| other != w) {
                    return None;
                }
            }
        }

        let Some(w) = owner else { continue };
        let cost = &mut roster.costs[w];
        let start = (mask.trailing_zeros() as usize).min(roster.days - 3);

        if !count && mask >> (start + 3) != 0 {
            return None;
        }
        let table = if count {
            &mut cost.count[..=roster.days]
        } else {
            &mut cost.local[start][..]
        };

        let mut required = [0u16; 125];

        for &i in rows {
            let i = i as usize;
            let (js, v) = p.constraints().row(i);
            let sign = v[js.iter().position(|&col| col as usize == j)?];

            for (code, value) in required[..table.len()].iter_mut().enumerate() {
                let mut activity = code as f64;

                if !count {
                    let shifts = [code % 5, code / 5 % 5, code / 25];
                    let work =
                        (0..3).fold(0u32, |m, k| m | u32::from(shifts[k] != 0) << (start + k));

                    activity = 0.;

                    for (&col, &x) in js.iter().zip(v) {
                        let on = match roles[col as usize] {
                            Role::Shift(_, d, k) => shifts[d - start] == k,
                            Role::Group(_, g) => work & cost.groups[g] != 0,
                            _ => false,
                        };

                        if on {
                            activity += x;
                        }
                    }
                }

                let amount = if sign > 0. {
                    r.lower()[i].ceil() - activity
                } else {
                    activity - r.upper()[i].floor()
                };

                let penalty = amount.max(0.) * price;

                if penalty > 65535. {
                    return None;
                }

                *value = (*value).max(penalty as u16);
            }
        }

        for (c, value) in table.iter_mut().zip(required) {
            *c = c.checked_add(value)?;
        }
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cooling_restarts_retain_the_best_feasible_exchange() {
        // One shift each day. Moving one of the first worker's three
        // shifts saves the overtime fee. The target deliberately stays
        // below the unavoidable base cost, so the search must restart.
        let mut blocks = vec![];
        let mut cost = Cost::new(3);
        cost.count[..4].copy_from_slice(&[2, 2, 2, 5]);
        let mut roster = Roster {
            days: 3,
            kinds: 1,
            columns: (0..6).collect(),
            plans: vec![Plan::default(); 2],
            prices: vec![cost.pack(&mut blocks), Cost::new(3).pack(&mut blocks)],
            blocks,
        };
        roster.plans[0].work = 7;
        roster.plans[0].shifts[..3].fill(1);

        let calls = std::cell::Cell::new(0);
        let best = roster
            .search(5., 1, false, &|| {
                calls.set(calls.get() + 1);
                false
            })
            .unwrap();
        assert!(calls.get() <= super::super::EPOCHS);
        assert_eq!(best[0].work ^ best[1].work, 7);
        roster.plans = best;
        assert_eq!(roster.score(0).total + roster.score(1).total, 2);
    }

    #[test]
    fn incremental_scores_match_unpacked_prices_for_every_interval() {
        let days = 31;
        let mut cost = Cost::new(days);

        for (i, price) in cost.runs.iter_mut().enumerate() {
            *price = i as u16;
        }

        for (d, table) in cost.local.iter_mut().enumerate() {
            for (code, price) in table.iter_mut().enumerate() {
                *price = (d + code) as u16;
            }
        }

        cost.groups = (0..8).map(|g| 3 << (g * 4)).collect();
        let mut blocks = vec![];
        let prices = cost.pack(&mut blocks);
        let initial = Plan::default();
        let roster = Roster {
            days,
            kinds: 4,
            columns: vec![],
            plans: vec![initial],
            prices: vec![prices],
            blocks,
        };
        let base = roster.score(0);

        for start in 0..days {
            for end in start + 1..=days {
                let mut plan = initial;
                plan.work = (1 << end) - (1 << start);

                for (d, shift) in plan.shifts.iter_mut().enumerate().take(end).skip(start) {
                    *shift = (1 + d % 4) as u8;
                }
                let score = roster.rescore(0, base, &plan, start, end);
                let mut expected = start * 32 + end;

                if start > 0 {
                    expected += 1024 + start;
                }
                if end < days {
                    expected += 1024 + end * 32 + days;
                }

                let active: Vec<_> = (0..8)
                    .filter(|g| (3u32 << (4 * g)) & plan.work != 0)
                    .collect();

                if let (Some(first), Some(last)) = (active.first(), active.last()) {
                    expected += 2048 + first * 32 + last + 1;
                }
                for (d, s) in plan.shifts[..days].windows(3).enumerate() {
                    expected += d + usize::from(s[0] + 5 * s[1] + 25 * s[2]);
                }
                assert_eq!(score.total, expected as i32, "{start}..{end}");
            }
        }
    }
}
