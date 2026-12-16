//! Exact search over completion events. With only precedences and
//! constant capacities, a start strictly between completions can
//! shift left to the previous completion or zero. During the added
//! interval all other running jobs were also running at the old
//! start. Repeating this shift preserves feasibility.

use super::Project;

// A nibble per resource. The high bit stays set after subtraction
// precisely when the remaining capacity covers every demand.
const HIGH: u64 = 0x8888_8888_8888_8888;

struct Job {
    duration: u8,
    before: u32,
    demand: Vec<u64>,
    tail: u8,
}

// A running job needs only its id, selected mode and remaining time.
#[derive(Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
struct Running {
    id: u8,
    mode: u8,
    remaining: u8,
}

type Active = [Running; 5];

struct Search<'a> {
    jobs: Vec<Job>,
    failed: Vec<[u128; 4]>,
    calls: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    fn feasible(&mut self, left: u32, active: Active, free: u64, limit: u8) -> Option<bool> {
        self.calls += 1;

        if self.calls > 8_000_000 || self.calls.is_multiple_of(1024) && (self.stop)() {
            return None;
        }

        if left == 0 {
            return Some(true);
        }
        let mut pending = left;
        let mut len = 0;

        for r in active {
            if r.remaining > limit {
                return Some(false);
            }
            if r.remaining > 0 {
                pending &= !(1 << r.id);
                len += 1;
            }
        }
        if pending == 0 {
            return Some(true);
        }

        // A state needs 32 unfinished bits plus five 16-bit slots.
        // Keep the entire key so collisions only cause recomputation.
        let key = active.iter().fold(u128::from(left), |v, r| {
            (v << 16)
                | (u128::from(r.id) << 10)
                | (u128::from(r.mode) << 6)
                | u128::from(r.remaining)
        });

        let hash = (key as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15)
            ^ ((key >> 64) as u64).wrapping_mul(0xd6e8_feb8_6659_fd93);

        let slot = ((hash ^ (hash >> 32)) as usize) & (self.failed.len() - 1);

        if self.failed[slot]
            .iter()
            .any(|&entry| entry >> 8 == key && entry as u8 >= limit)
        {
            return Some(false);
        }

        let mut ready = 0;
        let mut must = 0;

        while pending != 0 {
            let i = pending.trailing_zeros() as usize;
            pending &= pending - 1;
            let t = &self.jobs[i];

            if t.tail > limit {
                return Some(false);
            }
            if t.tail == limit {
                must |= 1 << i;
            }

            if t.before & left == 0 {
                ready |= 1 << i;
            }
        }
        if must & !ready != 0 {
            return Some(false);
        }
        if self.choose(left, active, len, free, limit, (ready, must))? {
            return Some(true);
        }

        // Failures at longer deadlines also rule out shorter ones.
        let replace = self.failed[slot]
            .iter_mut()
            .min_by_key(|entry| **entry as u8)?;
        *replace = (key << 8) | u128::from(limit);
        Some(false)
    }

    fn choose(
        &mut self,
        left: u32,
        mut active: Active,
        len: usize,
        free: u64,
        limit: u8,
        (mut ready, must): (u32, u32),
    ) -> Option<bool> {
        // Enumerate subsets in increasing id order, including waiting
        // for the next finish when no critical chain needs to start.
        while ready != 0 {
            let i = ready.trailing_zeros() as usize;
            ready &= ready - 1;

            for k in 0..self.jobs[i].demand.len() {
                let available = free - self.jobs[i].demand[k];

                if available & HIGH != HIGH {
                    continue;
                }

                *active.get_mut(len)? = Running {
                    id: i as u8,
                    mode: k as u8,
                    remaining: self.jobs[i].duration,
                };

                if self.choose(
                    left,
                    active,
                    len + 1,
                    available,
                    limit,
                    (ready, must & !(1 << i)),
                )? {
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

        let dt = active[..len].iter().map(|r| r.remaining).min()?;

        if dt > limit {
            return Some(false);
        }

        let mut next = Active::default();
        let mut count = 0;
        let mut available = free;
        let mut todo = left;

        for &r in &active[..len] {
            if r.remaining == dt {
                todo &= !(1 << r.id);
                available += self.jobs[r.id as usize].demand[r.mode as usize];
            } else {
                next[count] = Running {
                    remaining: r.remaining - dt,
                    ..r
                };

                count += 1;
            }
        }
        next[..count].sort_unstable();
        self.feasible(todo, next, available, limit - dt)
    }
}

pub(super) fn excludes(
    project: &Project,
    deadline: usize,
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    let n = project.tasks.len();

    if deadline > 63 || n > 32 || project.capacity.len() > 16 || stop() {
        return None;
    }

    let mut free = HIGH;

    for (r, &cap) in project.capacity.iter().enumerate() {
        if cap > 7 {
            return None;
        }
        free |= (cap as u64) << (4 * r);
    }

    let mut jobs = Vec::new();

    for t in &project.tasks {
        if t.modes.len() > 16 || t.duration > deadline {
            return None;
        }

        let demand = t
            .modes
            .iter()
            .map(|m| m.demand.iter().map(|&(r, q)| (q as u64) << (4 * r)).sum())
            .collect();
        jobs.push(Job {
            duration: t.duration as u8,
            before: t.before as u32,
            demand,
            tail: t.duration as u8,
        });
    }

    for _ in 0..n {
        let mut changed = false;

        for i in 0..n {
            let mut mask = jobs[i].before;

            while mask != 0 {
                let j = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let bound = jobs[i].tail.checked_add(jobs[j].duration)?;

                if bound > jobs[j].tail {
                    jobs[j].tail = bound;
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }

    let mut search = Search {
        jobs,
        failed: vec![[0; 4]; 1 << n.clamp(6, 17)],
        calls: 0,
        stop,
    };

    let all = u32::MAX >> (32 - n);
    Some(!search.feasible(all, Active::default(), free, deadline as u8)?)
}

#[cfg(test)]
mod tests {
    use super::super::super::{Mode, Task};
    use super::*;

    fn enumerate(p: &Project, finish: &mut Vec<usize>, used: &mut [[usize; 2]]) -> bool {
        let i = finish.len();

        if i == p.tasks.len() {
            return true;
        }
        let task = &p.tasks[i];
        let first = finish
            .iter()
            .enumerate()
            .filter(|(k, _)| task.before & (1 << k) != 0)
            .map(|(_, t)| *t)
            .max()
            .unwrap_or(0);

        for end in first + task.duration..=used.len() {
            let start = end - task.duration;

            for m in &task.modes {
                if used[start..end]
                    .iter()
                    .any(|u| m.demand.iter().any(|&(r, q)| u[r] + q > p.capacity[r]))
                {
                    continue;
                }
                for u in &mut used[start..end] {
                    for &(r, q) in &m.demand {
                        u[r] += q;
                    }
                }
                finish.push(end);

                if enumerate(p, finish, used) {
                    return true;
                }
                finish.pop();

                for u in &mut used[start..end] {
                    for &(r, q) in &m.demand {
                        u[r] -= q;
                    }
                }
            }
        }
        false
    }

    #[test]
    fn completion_events_match_every_start_and_mode_on_small_projects() {
        for seed in 0..64 {
            let p = Project {
                finish: 4,
                horizon: 6,
                capacity: vec![2, 1],
                tasks: (0..4)
                    .map(|i| {
                        let mut modes = vec![Mode {
                            bits: 0,
                            demand: vec![(0, 1 + ((seed >> i) & 1))],
                        }];

                        if (seed + i) % 3 != 0 {
                            modes.push(Mode {
                                bits: 1,
                                demand: vec![(1, 1)],
                            });
                        }

                        Task {
                            column: i,
                            duration: 1 + ((seed + i) % 3),
                            before: ((seed >> [0, 0, 1, 3][i]) & ((1 << i) - 1)) as u64,
                            selectors: vec![],
                            modes,
                        }
                    })
                    .collect(),
            };

            for d in 3..=6 {
                let feasible = enumerate(&p, &mut vec![], &mut vec![[0; 2]; d]);
                assert_eq!(
                    excludes(&p, d, &|| false),
                    Some(!feasible),
                    "seed {seed}, deadline {d}"
                );
            }
        }
    }

    #[test]
    fn running_out_of_state_space_cannot_prove_infeasibility() {
        let p = Project {
            finish: 6,
            horizon: 1,
            capacity: vec![6],
            tasks: (0..6)
                .map(|column| Task {
                    column,
                    duration: 1,
                    before: 0,
                    selectors: vec![],
                    modes: vec![Mode {
                        bits: 0,
                        demand: vec![(0, 1)],
                    }],
                })
                .collect(),
        };
        assert_eq!(excludes(&p, 1, &|| false), None);
        assert_eq!(excludes(&p, 1, &|| true), None);
    }
}
