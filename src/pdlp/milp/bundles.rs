//! Construct covers in which selecting a bundle requires every member,
//! and the number of selected members equals the total bundle width.
//! Overlapping bundles can leave room for additional members.

use super::{Incumbent, Problem, candidate};

struct Plan {
    members: Vec<usize>,
    starts: Vec<(usize, u32)>,
    width: usize,
}

impl Plan {
    fn read(p: &Problem, i: usize, gates: &[Vec<usize>]) -> Option<Self> {
        let (cols, a) = p.constraints().row(i);
        let members: Vec<_> = cols
            .iter()
            .zip(a)
            .filter(|&(_, v)| *v == 1.)
            .map(|(&j, _)| j as usize)
            .collect();

        if !(2..=24).contains(&members.len()) {
            return None;
        }

        let mut starts = Vec::new();
        let mut width = 0;

        for (&j, &v) in cols.iter().zip(a) {
            if v == 1. {
                continue;
            }

            let j = j as usize;

            if gates[j].is_empty()
                || v != -(gates[j].len() as f64)
                || (width != 0 && width != gates[j].len())
            {
                return None;
            }
            width = gates[j].len();
            let mut mask = 0;

            for k in &gates[j] {
                mask |= 1 << members.iter().position(|c| c == k)?;
            }
            starts.push((j, mask));
        }

        if starts.len() < 2 {
            return None;
        }

        Some(Self {
            members,
            starts,
            width,
        })
    }

    fn error(&self, mask: u32) -> usize {
        let count = mask.count_ones() as usize;
        let full = self.starts.iter().filter(|(_, s)| mask & s == *s).count();
        (0..=self.members.len() / self.width)
            .map(|k| count.abs_diff(k * self.width) + 2 * k.saturating_sub(full))
            .min()
            .unwrap()
    }

    fn write(&self, mask: u32, x: &mut [f64]) {
        for (k, &j) in self.members.iter().enumerate() {
            x[j] = f64::from(mask & (1 << k) != 0);
        }
        let count = mask.count_ones() as usize / self.width;

        for &(j, _) in self
            .starts
            .iter()
            .filter(|(_, s)| mask & s == *s)
            .take(count)
        {
            x[j] = 1.;
        }
    }
}

struct Demand {
    required: usize,
    alternatives: Vec<(usize, Vec<usize>)>,
}

struct Cover {
    plans: Vec<Plan>,
    demand: Vec<Demand>,
    owner: Vec<Option<(usize, u32)>>,
}

impl Cover {
    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();

        if ids.len() != n
            || n > 32768
            || p.num_rows() > 32768
            || p.constraints().nnz() > 150_000
            || !p.var_bounds().upper().iter().any(|&v| v > 1.)
        {
            return None;
        }

        let binary = |j: usize| p.var_bounds().lower()[j] == 0. && p.var_bounds().upper()[j] == 1.;
        let rows = p.row_bounds();

        let mut gates = vec![Vec::new(); n];

        let mut links = vec![Vec::new(); n];

        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);

            if rows.lower()[i] != 0.
                || rows.upper()[i].is_finite()
                || !(2..=25).contains(&cols.len())
                || !cols.iter().all(|&j| binary(j as usize))
            {
                continue;
            }

            let Some(k) = a.iter().position(|&v| v < 0.) else {
                continue;
            };

            if !a.iter().enumerate().all(|(l, &v)| l == k || v == 1.) {
                continue;
            }
            let list = if a[k] == -1. {
                &mut links
            } else if a[k] == -((cols.len() - 1) as f64) {
                &mut gates
            } else {
                continue;
            };

            list[cols[k] as usize] = cols
                .iter()
                .filter(|&&j| j != cols[k])
                .map(|&j| j as usize)
                .collect();
        }

        if gates.iter().all(Vec::is_empty) {
            return None;
        }

        let mut plans = Vec::new();

        let mut owner = vec![None; n];
        let mut demand = Vec::new();

        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);

            if rows.lower()[i] == 0.
                && rows.upper()[i] == 0.
                && let Some(plan) = Plan::read(p, i, &gates)
            {
                for (k, &j) in plan.members.iter().enumerate() {
                    if owner[j].replace((plans.len(), 1 << k)).is_some() {
                        return None;
                    }
                }
                plans.push(plan);
            } else if rows.lower()[i] > 0.
                && a.iter().all(|&v| v == 1.)
                && cols.iter().all(|&j| !links[j as usize].is_empty())
            {
                let alternatives = cols
                    .iter()
                    .map(|&j| (j as usize, links[j as usize].clone()))
                    .collect();
                demand.push(Demand {
                    required: rows.lower()[i].ceil() as usize,
                    alternatives,
                });
            }
        }

        if plans.is_empty() || demand.is_empty() || demand.len() > 512 || plans.len() > 1024 {
            return None;
        }

        Some(Self {
            plans,
            demand,
            owner,
        })
    }
}

// At a positive staff lower bound, try filling the required shifts on
// one worker. Keep the subset only when all local implications hold.
fn baseline(
    p: &Problem,
    cover: &Cover,
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> Option<Vec<bool>> {
    let mut reserved = vec![false; x.len()];
    let mut work = 16_000_000usize;

    let mut slot = vec![None; x.len()];

    for (i, d) in cover.demand.iter().enumerate() {
        for (_, choices) in &d.alternatives {
            for &j in choices {
                slot[j] = Some(i);
            }
        }
    }

    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        if rows.lower()[i] != 0. || rows.upper()[i] != 0. {
            continue;
        }
        let (cols, a) = p.constraints().row(i);
        let Some(k) = a.iter().position(|&v| v < -1.) else {
            continue;
        };
        let staff = cols[k] as usize;

        if p.var_bounds().upper()[staff] <= 1.
            || !a.iter().enumerate().all(|(l, &v)| k == l || v == 1.)
        {
            continue;
        }

        let mut seen = vec![false; cover.demand.len()];
        let mut first = Vec::new();

        for &j in cols {
            let j = j as usize;

            if j == staff {
                continue;
            }
            reserved[j] = true;
            let r = slot[j]?;

            if !std::mem::replace(&mut seen[r], true) {
                first.push(j);
            }
        }

        let required = (-a[k] * x[staff]) as usize;

        if required == 0 {
            continue;
        }
        if first.len() > 16 || required > first.len() {
            return None;
        }

        work = work.checked_sub(p.constraints().nnz())?;
        let local: Vec<_> = (0..p.num_rows())
            .filter(|&r| {
                let (js, _) = p.constraints().row(r);
                js.iter().any(|&j| first.contains(&(j as usize)))
                    && js
                        .iter()
                        .all(|&j| j as usize == staff || cols.binary_search(&j).is_ok())
            })
            .collect();

        let terms: usize = local.iter().map(|&r| p.constraints().row(r).0.len()).sum();
        let mut found = false;

        for mask in 0..1u32 << first.len() {
            if mask.count_ones() as usize != required {
                continue;
            }

            if stop() {
                return None;
            }

            work = work.checked_sub(terms + first.len())?;

            for (k, &j) in first.iter().enumerate() {
                x[j] = f64::from(mask & (1 << k) != 0);
            }

            if local
                .iter()
                .all(|&r| super::certificate::row_violation(p, rows, r, x) == 0.)
            {
                found = true;
                break;
            }
        }

        if !found {
            return None;
        }
    }

    Some(reserved)
}

struct Pool {
    required: usize,
    choices: Vec<(usize, u32)>,
}

// Separate pools sharing a plan. Each move transfers one covered
// position to a different plan without changing the demand total.
fn fill(plans: &[Plan], mut pools: Vec<Pool>, stop: &impl Fn() -> bool) -> Option<Vec<u32>> {
    let mut masks = vec![0u32; plans.len()];

    let mut visited = vec![false; plans.len()];
    let mut work = 4_000_000usize;

    while let Some(pool) = pools.pop() {
        let mut group = vec![pool];
        let mut active = Vec::new();
        let mut current = 0;

        while current < group.len() {
            for &(j, _) in &group[current].choices {
                if !std::mem::replace(&mut visited[j], true) {
                    active.push(j);
                }
            }
            current += 1;

            for i in (0..pools.len()).rev() {
                if pools[i].choices.iter().any(|&(j, _)| visited[j]) {
                    group.push(pools.swap_remove(i));
                }
            }
        }
        repair(plans, &mut group, &active, &mut masks, &mut work, stop)?;
    }

    Some(masks)
}

fn repair(
    plans: &[Plan],
    pools: &mut [Pool],
    active: &[usize],
    masks: &mut [u32],
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let mut errors = vec![0; plans.len()];
    let mut seed = 1u64;
    let mut random = |n: usize| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize % n
    };

    for t in 0..1000 {
        if stop() {
            return None;
        }

        if t % 50 == 0 {
            for &j in active {
                masks[j] = 0;
            }
            for pool in pools.iter_mut() {
                for k in 0..pool.required {
                    let j = k + random(pool.choices.len() - k);
                    pool.choices.swap(k, j);
                    let (a, bit) = pool.choices[k];
                    masks[a] |= bit;
                }
            }
        }
        for &j in active {
            errors[j] = plans[j].error(masks[j]);
        }

        if errors.iter().all(|&e| e == 0) {
            return Some(());
        }

        let mut chosen = None;
        let mut best = isize::MAX;
        let mut ties = 0;

        for pool in pools.iter() {
            for &(i, a) in &pool.choices {
                if masks[i] & a == 0 {
                    continue;
                }

                for &(j, b) in &pool.choices {
                    if masks[j] & b != 0 || i == j || errors[i] + errors[j] == 0 {
                        continue;
                    }

                    *work = work.checked_sub(1)?;
                    let score = (plans[i].error(masks[i] ^ a) + plans[j].error(masks[j] ^ b))
                        as isize
                        - (errors[i] + errors[j]) as isize;

                    if score < best {
                        best = score;
                        ties = 0;
                    }
                    if score == best {
                        ties += 1;

                        if random(ties) == 0 {
                            chosen = Some((i, a, j, b));
                        }
                    }
                }
            }
        }

        let (i, a, j, b) = chosen?;
        masks[i] ^= a;
        masks[j] ^= b;
    }
    None
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: impl Fn() -> bool,
) -> Option<(Incumbent, Option<f64>)> {
    if stop() {
        return None;
    }

    let cover = Cover::read(p, ids)?;
    let mut x = p.var_bounds().lower().to_vec();

    if !x.iter().all(|v| v.is_finite() && v.fract() == 0.) {
        return None;
    }
    let reserved = baseline(p, &cover, &mut x, &stop)?;
    let mut pools = Vec::new();

    for d in &cover.demand {
        let mut required = d.required;
        let mut choices = Vec::new();

        for (_, support) in &d.alternatives {
            if support.iter().any(|&j| x[j] > 0.) {
                required = required.saturating_sub(1);
                continue;
            }

            let j = *support.iter().find(|&&j| !reserved[j])?;

            if let Some(choice) = cover.owner[j] {
                choices.push(choice);
            } else if required > 0 {
                x[j] = 1.;
                required -= 1;
            }
        }

        if required > choices.len() {
            return None;
        }

        if required > 0 {
            pools.push(Pool { required, choices });
        }
    }

    let masks = fill(&cover.plans, pools, &stop)?;

    for (plan, mask) in cover.plans.iter().zip(masks) {
        plan.write(mask, &mut x);
    }

    for d in &cover.demand {
        for (j, support) in &d.alternatives {
            x[*j] = f64::from(support.iter().any(|&k| x[k] > 0.));
        }
    }

    for i in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(i);

        if p.row_bounds().lower()[i] == 0.
            && p.row_bounds().upper()[i] == 0.
            && let Some(k) = a.iter().position(|&v| v == -1.)
            && p.objective()[cols[k] as usize] != 0.
            && a.iter().enumerate().all(|(l, &v)| k == l || v == 1.)
        {
            x[cols[k] as usize] = cols
                .iter()
                .enumerate()
                .filter(|&(l, _)| l != k)
                .map(|(_, &j)| x[j as usize])
                .sum();
        }
    }

    Some((candidate(p, x, ids, tol)?, None))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn overlaps_leave_a_member_outside_the_selected_bundles() {
        // Two bundles require {4,5} and {5,6}. Their total width
        // forces the fourth member as well. Column 10 counts bundles.
        let mut entries = vec![
            (8, 4, 1.),
            (8, 5, 1.),
            (8, 8, -2.),
            (9, 5, 1.),
            (9, 6, 1.),
            (9, 9, -2.),
            (10, 8, -2.),
            (10, 9, -2.),
            (11, 8, 1.),
            (11, 9, 1.),
            (11, 10, -1.),
            (12, 7, 1.),
        ];

        for i in 0..4 {
            entries.extend([
                (i, i, 1.),
                (i + 4, i, -1.),
                (i + 4, i + 4, 1.),
                (10, i + 4, 1.),
            ]);
        }

        let mut cost = vec![0.; 11];
        cost[10] = 3.;
        let mut hi = vec![1.; 11];
        hi[10] = 2.;
        let mut lower = vec![0.; 13];
        lower[..4].fill(0.5);
        let make = |cap| {
            let mut upper = vec![f64::INFINITY; 13];
            upper[10..12].fill(0.);
            upper[12] = cap;
            Problem::minimize(
                cost.clone(),
                Csr::from_triplets(13, 11, entries.clone()).unwrap(),
                Bounds::new(lower.clone(), upper).unwrap(),
                Bounds::new(vec![0.; 11], hi.clone()).unwrap(),
            )
            .unwrap()
        };

        let ids: Vec<_> = (0..11).collect();
        let (point, bound) = trial(&make(1.), &ids, 0., || false).unwrap();
        assert_eq!(point.objective, 6.);
        assert_eq!(&point.x[..10], &[1.; 10]);
        assert_eq!(bound, None);
        assert!(trial(&make(0.), &ids, 0., || false).is_none());
    }
}
