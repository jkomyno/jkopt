//! Price simultaneous work, then search the completion events that
//! fit the deadline and both nonrenewable budgets.

use super::Project;
use crate::{Bounds, Csr, Problem};

#[derive(Clone, Copy, Default)]
struct Mode {
    duration: u8,
    load: [usize; 2],
    cost: [usize; 2],
    weight: i64,
    extra: i64,
}

struct Job {
    before: u32,
    modes: [Mode; 3],
    tail: u8,
}

struct Group {
    mask: u64,
    free: [usize; 2],
    members: Vec<(usize, usize)>,
}

struct Search<'a> {
    jobs: Vec<Job>,
    rate: i64,
    failed: Vec<[u128; 4]>,
    calls: usize,
    stop: &'a dyn Fn() -> bool,
}

#[derive(Clone, Copy)]
struct State {
    left: u32,
    active: [u16; 5],
    free: [usize; 2],
    budget: [usize; 2],
    time: u8,
    slack: i64,
    price: i64,
}

fn price(
    jobs: &mut [Job],
    groups: &[Group],
    budget: [usize; 2],
    solve: impl FnOnce(&Problem) -> Option<crate::Solution>,
) -> Option<(i64, i64)> {
    // One column per feasible simultaneous group. Each period of
    // mode k delivers 1/d of a job and consumes 1/d of its budget.
    let n = jobs.len();
    let mut entries = vec![];

    for (j, g) in groups.iter().enumerate() {
        let mut cost = [0.; 2];

        for &(i, k) in &g.members {
            let m = jobs[i].modes[k];
            let d = f64::from(m.duration);
            entries.push((i, j, 1. / d));

            for (b, q) in cost.iter_mut().zip(m.cost) {
                *b += q as f64 / d;
            }
        }

        for (r, b) in cost.into_iter().enumerate() {
            if b > 0. {
                entries.push((n + r, j, b));
            }
        }
    }

    let mut lo = vec![1.; n];
    lo.extend([-f64::INFINITY; 2]);
    let mut hi = vec![1.; n];
    hi.extend(budget.map(|b| b as f64));
    let p = Problem::minimize(
        vec![1.; groups.len()],
        Csr::from_triplets(n + 2, groups.len(), entries).ok()?,
        Bounds::new(lo, hi).ok()?,
        Bounds::nonnegative(groups.len()),
    )
    .ok()?;

    let s = solve(&p)?;

    if s.y.len() != n + 2 || s.status != crate::Status::Optimal {
        return None;
    }

    // Even inaccurate prices are safe. Recompute the maximum
    // simultaneous price and every mode's surcharge in integers.
    let quantize = |x: f64| (x.clamp(0., 100.) * 100_000.) as i64;
    let penalties = [quantize(-s.y[n]), quantize(-s.y[n + 1])];
    let mut base = -(penalties[0] * budget[0] as i64 + penalties[1] * budget[1] as i64);

    for (i, t) in jobs.iter_mut().enumerate() {
        for m in &mut t.modes {
            let [b, c] = m.cost.map(|x| x as i64);
            m.weight = quantize(
                (s.y[i] + b as f64 * s.y[n] + c as f64 * s.y[n + 1]) / f64::from(m.duration),
            );
            m.extra = m.weight * i64::from(m.duration) + penalties[0] * b + penalties[1] * c;
        }

        let least = t.modes.iter().map(|m| m.extra).min()?;
        base += least;

        for m in &mut t.modes {
            m.extra -= least;
        }
    }

    let rate = groups
        .iter()
        .map(|g| {
            g.members
                .iter()
                .map(|&(i, k)| jobs[i].modes[k].weight)
                .sum::<i64>()
        })
        .max()?;

    (rate > 0).then_some((rate, base))
}

impl Search<'_> {
    fn feasible(&mut self, s: State) -> Option<bool> {
        self.calls += 1;

        if self.calls > 4_000_000 || self.calls.is_multiple_of(512) && (self.stop)() {
            return None;
        }

        let mut todo = s.left;
        let mut len = 0;

        for v in s.active {
            if v != 0 {
                todo &= !(1 << (v >> 6));
                len += 1;
            }
        }
        if todo == 0 {
            return Some(true);
        }

        // A running task uses five id bits, two mode bits and four
        // duration bits. Keep all 87 bits to distinguish collisions.
        let key = s
            .active
            .iter()
            .fold(u128::from(s.left), |k, &v| (k << 11) | u128::from(v));

        let key = (key << 32) | ((s.budget[1] as u128) << 16) | (s.budget[0] as u128);
        let hash = (key as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15)
            ^ ((key >> 64) as u64).wrapping_mul(0xd6e8_feb8_6659_fd93);

        let slot = (hash ^ (hash >> 32)) as usize & (self.failed.len() - 1);

        // A failed state with the same remaining budgets and more
        // time rules out this one. Running tasks fix the free capacity.
        if self.failed[slot]
            .iter()
            .any(|&v| v >> 8 == key && v as u8 >= s.time)
        {
            return Some(false);
        }

        let mut ready = 0;
        let mut must = 0;

        while todo != 0 {
            let i = todo.trailing_zeros() as usize;
            todo &= todo - 1;
            let job = &self.jobs[i];
            let d = job.modes.iter().map(|m| m.duration).min()?;

            if d + job.tail > s.time {
                return Some(false);
            }
            if d + job.tail == s.time {
                must |= 1 << i;
            }

            if job.before & s.left == 0 {
                ready |= 1 << i;
            }
        }

        if must & !ready != 0 {
            return Some(false);
        }
        if self.choose(s, len, ready, must)? {
            return Some(true);
        }

        let replace = self.failed[slot].iter_mut().min_by_key(|v| **v as u8)?;
        *replace = (key << 8) | u128::from(s.time);
        Some(false)
    }

    fn choose(&mut self, s: State, len: usize, mut ready: u32, must: u32) -> Option<bool> {
        while ready != 0 {
            let i = ready.trailing_zeros() as usize;
            ready &= ready - 1;

            for (k, m) in self.jobs[i].modes.into_iter().enumerate() {
                if s.slack < m.extra
                    || s.time < m.duration + self.jobs[i].tail
                    || (0..2).any(|r| s.free[r] < m.load[r] || s.budget[r] < m.cost[r])
                {
                    continue;
                }
                let mut next = s;
                *next.active.get_mut(len)? =
                    ((i as u16) << 6) | ((k as u16) << 4) | u16::from(m.duration);

                for r in 0..2 {
                    next.free[r] -= m.load[r];
                    next.budget[r] -= m.cost[r];
                }

                next.price += m.weight;
                next.slack -= m.extra;

                if self.choose(next, len + 1, ready, must & !(1 << i))? {
                    return Some(true);
                }
            }
            if must & (1 << i) != 0 {
                return Some(false);
            }
        }

        if len == 0 {
            return Some(false);
        }

        let dt = s.active[..len].iter().map(|&v| (v & 15) as u8).min()?;
        let mut next = s;
        next.time -= dt;
        next.slack -= i64::from(dt) * (self.rate - s.price);

        if next.slack < 0 {
            return Some(false);
        }

        next.active = [0; 5];
        let mut k = 0;

        for &v in &s.active[..len] {
            if (v & 15) as u8 == dt {
                let i = (v >> 6) as usize;
                let m = self.jobs[i].modes[(v as usize >> 4) & 3];
                next.left &= !(1 << i);

                for r in 0..2 {
                    next.free[r] += m.load[r];
                }

                next.price -= m.weight;
            } else {
                next.active[k] = v - u16::from(dt);
                k += 1;
            }
        }
        next.active[..k].sort_unstable();
        self.feasible(next)
    }
}

pub(super) fn excludes(
    project: &Project,
    deadline: usize,
    stop: &impl Fn() -> bool,
    solve: impl FnOnce(&Problem) -> Option<crate::Solution>,
) -> Option<bool> {
    let n = project.tasks.len();

    if !(1..=32).contains(&n) || deadline > 63 || stop() {
        return None;
    }

    let [a, b] = project.renewable.as_slice() else {
        return None;
    };

    let [c, d] = project.budgets.as_slice() else {
        return None;
    };

    let mut jobs = vec![];
    let mut ancestors = vec![];

    for (i, t) in project.tasks.iter().enumerate() {
        if t.duration.iter().any(|&v| !(1..=15).contains(&v)) {
            return None;
        }

        let modes = std::array::from_fn(|k| Mode {
            duration: t.duration[k] as u8,
            load: [a.load[i][k], b.load[i][k]],
            cost: [c.load[i][k], d.load[i][k]],
            ..Mode::default()
        });
        jobs.push(Job {
            before: t.before as u32,
            modes,
            tail: 0,
        });
        ancestors.push(t.before);
    }

    for _ in 0..n {
        for i in 0..n {
            let bound = jobs[i].tail + jobs[i].modes.iter().map(|m| m.duration).min()?;

            if bound as usize > deadline {
                return Some(true);
            }

            let mut mask = jobs[i].before;

            while mask != 0 {
                let j = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                jobs[j].tail = jobs[j].tail.max(bound);
                ancestors[i] |= ancestors[j];
            }
        }
    }

    let free = [a.capacity, b.capacity];
    let budget = [c.capacity, d.capacity];

    if budget.iter().any(|&b| b > u16::MAX as usize) {
        return None;
    }

    let mut groups = vec![Group {
        mask: 0,
        free,
        members: vec![],
    }];

    for (i, t) in jobs.iter().enumerate() {
        if stop() {
            return None;
        }

        for j in 0..groups.len() {
            if ancestors[i] & groups[j].mask != 0
                || groups[j]
                    .members
                    .iter()
                    .any(|&(h, _)| ancestors[h] & (1 << i) != 0)
            {
                continue;
            }

            for (k, m) in t.modes.iter().enumerate() {
                if (0..2).any(|r| groups[j].free[r] < m.load[r]) {
                    continue;
                }

                if groups.len() >= 40_000 || groups[j].members.len() >= 5 {
                    return None;
                }
                let mut members = groups[j].members.clone();
                members.push((i, k));
                groups.push(Group {
                    mask: groups[j].mask | 1 << i,
                    free: std::array::from_fn(|r| groups[j].free[r] - m.load[r]),
                    members,
                });
            }
        }
    }

    if stop() {
        return None;
    }

    let (rate, base) = price(&mut jobs, &groups, budget, solve)?;
    drop(groups);

    // Every period costs at most rate. A schedule spends at least
    // base plus the mode surcharges, since each budget multiplier
    // is nonnegative. Subtract both surcharges and unused period
    // capacity from the available slack as the search progresses.
    let slack = deadline as i64 * rate - base;

    if slack < 0 {
        return Some(true);
    }

    if stop() {
        return None;
    }

    let state = State {
        left: u32::MAX >> (32 - n),
        active: [0; 5],
        free,
        budget,
        time: deadline as u8,
        slack,
        price: 0,
    };

    let mut search = Search {
        jobs,
        rate,
        failed: vec![[0; 4]; 1 << n.min(17)],
        calls: 0,
        stop,
    };

    Some(!search.feasible(state)?)
}

#[cfg(test)]
mod tests {
    use super::super::{Limit, Task};
    use super::*;

    fn solve(p: &Problem) -> Option<crate::Solution> {
        Some(
            crate::Solver::new_simplex(p, crate::Settings::default())
                .ok()?
                .solve(),
        )
    }

    #[test]
    fn priced_events_match_two_job_enumeration() {
        let mut p = Project {
            finish: 2,
            tasks: (0..2)
                .map(|start| Task {
                    start,
                    flags: [0; 3],
                    before: 0,
                    duration: [1, 2, 4],
                })
                .collect(),
            renewable: vec![
                Limit {
                    capacity: 3,
                    load: vec![[2, 1, 1]; 2],
                },
                Limit {
                    capacity: 4,
                    load: vec![[1, 3, 1]; 2],
                },
            ],
            budgets: vec![
                Limit {
                    capacity: 6,
                    load: vec![[4, 2, 1]; 2],
                },
                Limit {
                    capacity: 6,
                    load: vec![[1, 3, 2]; 2],
                },
            ],
        };

        for cap in 2..=8 {
            p.budgets[0].capacity = cap;

            for pred in [0, 1] {
                p.tasks[1].before = pred;
                let mut best = usize::MAX;

                for i in 0..3 {
                    for j in 0..3 {
                        if p.budgets
                            .iter()
                            .any(|b| b.load[0][i] + b.load[1][j] > b.capacity)
                        {
                            continue;
                        }

                        let a = p.tasks[0].duration[i];
                        let b = p.tasks[1].duration[j];
                        let overlap = pred == 0
                            && p.renewable
                                .iter()
                                .all(|r| r.load[0][i] + r.load[1][j] <= r.capacity);
                        best = best.min(if overlap { a.max(b) } else { a + b });
                    }
                }
                assert_eq!(excludes(&p, best - 1, &|| false, solve), Some(true));
                assert_eq!(excludes(&p, best, &|| false, solve), Some(false));
            }
        }
        assert_eq!(excludes(&p, 5, &|| true, solve), None);
        assert_eq!(excludes(&p, 5, &|| false, |_| None), None);
    }

    #[test]
    fn priced_search_matches_all_starts_and_modes_with_two_budgets() {
        let mut random = super::super::super::generator();

        for case in 0..128 {
            let tasks = (0..4)
                .map(|start| Task {
                    start,
                    flags: [0; 3],
                    before: random(1 << start) as u64,
                    duration: [1, 1 + random(2), 3],
                })
                .collect();

            let mut limits = || {
                (0..2)
                    .map(|_| Limit {
                        capacity: 3 + random(4),
                        load: (0..4).map(|_| [1 + random(3), random(4), 0]).collect(),
                    })
                    .collect()
            };

            let p = Project {
                finish: 4,
                tasks,
                renewable: limits(),
                budgets: limits(),
            };

            let feasible = (0..9_usize.pow(4)).any(|mut code| {
                let mut end = [0; 4];
                let mut usage = [[0; 3]; 2];
                let mut spent = [0; 2];

                for (i, t) in p.tasks.iter().enumerate() {
                    let k = code % 3;
                    let start = code / 3 % 3;
                    code /= 9;
                    end[i] = start + t.duration[k];

                    if end[i] > 3 || (0..i).any(|j| t.before & (1 << j) != 0 && end[j] > start) {
                        return false;
                    }

                    for r in 0..2 {
                        spent[r] += p.budgets[r].load[i][k];

                        if spent[r] > p.budgets[r].capacity {
                            return false;
                        }

                        for load in &mut usage[r][start..end[i]] {
                            *load += p.renewable[r].load[i][k];

                            if *load > p.renewable[r].capacity {
                                return false;
                            }
                        }
                    }
                }
                true
            });
            assert_eq!(
                excludes(&p, 3, &|| false, solve),
                Some(!feasible),
                "case {case}"
            );
        }
    }
}
