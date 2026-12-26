//! Polish a feasible schedule by freeing two jobs at a time. Both can
//! change machine, move to another slot or pay their skip penalty.

use super::super::{Incumbent, Problem, candidate};
use super::{Model, Placement, cost};

const SKIP: usize = 16;

pub(in crate::pdlp::milp) struct Exchange {
    model: Model,
    capacity: [usize; SKIP + 1],
    fee: [i64; SKIP + 1],
    previous: f64,
}

impl Exchange {
    pub(super) fn new(p: &Problem, mut model: Model) -> Option<Self> {
        let mut capacity = [0; SKIP + 1];
        let mut fee = [0; SKIP + 1];

        if model.jobs.len() < 2 {
            return None;
        }

        for (i, m) in model.machines.iter().enumerate() {
            capacity[i] = m.capacity;
            fee[i] = cost(p, m.switch);
        }
        // A virtual machine with no activation cost can take all the jobs.
        capacity[SKIP] = 64 * 63;

        for job in &mut model.jobs {
            if let Some(column) = job.skip {
                job.options.push(Placement {
                    machine: SKIP,
                    column,
                    conflicts: 0,
                });
            }
            // Bound the work between cancellation checks.
            if job.options.len() > 64 {
                return None;
            }
        }
        Some(Self {
            model,
            capacity,
            fee,
            previous: f64::INFINITY,
        })
    }

    pub(in crate::pdlp::milp) fn improve(
        &mut self,
        p: &Problem,
        ids: &[usize],
        point: &Incumbent,
        lower: f64,
        stop: impl Fn() -> bool,
    ) -> Option<Incumbent> {
        let sign = p.sense().sign();

        if sign * point.objective >= self.previous || point.violation != 0. {
            return None;
        }
        self.previous = sign * point.objective;
        let mut mask = 0u128;
        let mut current = [0; 64];
        let mut total = 0;
        let mut slack = self.capacity;
        let jobs = &self.model.jobs;

        for (i, job) in jobs.iter().enumerate() {
            let k = job.options.iter().position(|o| point.x[o.column] == 1.)?;
            let o = &job.options[k];
            current[i] = k;

            if slack[o.machine] == self.capacity[o.machine] {
                total += self.fee[o.machine];
            }
            slack[o.machine] = slack[o.machine].checked_sub(job.load)?;
            mask |= o.conflicts;
            total += cost(p, o.column);
        }

        let n = jobs.len();
        let mut state = 1u32;

        // Cycle through every ordered pair. Tie breaking lets jobs
        // change slots at equal cost to make room for a later move.
        for step in 0..8192 {
            if step % 32 == 0 && stop() {
                break;
            }
            let a = step % n;
            let b = (a + 1 + step / n % (n - 1)) % n;
            let mut pick = (current[a], current[b], total);
            let mut score = (total, u32::MAX);

            for id in [a, b] {
                let job = &jobs[id];
                let old = &job.options[current[id]];
                slack[old.machine] += job.load;
                mask ^= old.conflicts;
                total -= cost(p, old.column);

                if slack[old.machine] == self.capacity[old.machine] {
                    total -= self.fee[old.machine];
                }
            }

            let price = |o: &Placement, slack: usize| {
                cost(p, o.column)
                    + if slack == self.capacity[o.machine] {
                        self.fee[o.machine]
                    } else {
                        0
                    }
            };

            let left = &jobs[a];
            let right = &jobs[b];
            state = tie(state);

            for (u, l) in left.options.iter().enumerate() {
                let v = l.machine;

                if l.conflicts & mask != 0 || left.load > slack[v] {
                    continue;
                }
                let used = mask | l.conflicts;
                let base = total + price(l, slack[v]);
                slack[v] -= left.load;

                for (w, r) in right.options.iter().enumerate() {
                    let k = r.machine;

                    if r.conflicts & used != 0 || right.load > slack[k] {
                        continue;
                    }
                    let value = base + price(r, slack[k]);
                    state = tie(state);

                    if (value, state) < score {
                        score = (value, state);
                        pick = (u, w, value);
                    }
                }

                slack[v] += left.load;
            }
            (current[a], current[b], total) = pick;

            for id in [a, b] {
                let job = &jobs[id];
                let o = &job.options[current[id]];
                slack[o.machine] -= job.load;
                mask |= o.conflicts;
            }

            if total as f64 + sign * p.offset() <= lower {
                break;
            }
        }

        if total as f64 + sign * p.offset() >= self.previous {
            return None;
        }

        let mut x = vec![0.; p.num_vars()];

        for (job, &k) in jobs.iter().zip(&current) {
            let o = &job.options[k];
            x[o.column] = 1.;

            if o.machine != SKIP {
                x[self.model.machines[o.machine].switch] = 1.;
            }
        }

        let next = candidate(p, x, ids, 0.)?;
        let cost = sign * next.objective;

        if cost < lower || cost >= self.previous {
            return None;
        }
        self.previous = cost;

        Some(next)
    }
}

pub(super) fn tie(state: u32) -> u32 {
    state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223)
}
