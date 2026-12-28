//! Event search for indivisible jobs sharing one cumulative resource.
//! Optimize the projected relaxation, then let the caller check the
//! chosen starts and all omitted restrictions in the original problem.

mod bound;
mod read;

use super::{Csr, Pricing, Row};

const N: usize = 64;
const HORIZON: usize = 256;
const CAPACITY: usize = 64;
const SCALE: i32 = 128;

#[derive(Clone, Copy, Default, Debug)]
struct Job {
    release: usize,
    latest: usize,
    duration: usize,
    load: usize,
    due: i32,
    group: usize,
    offset: usize,
}

impl Job {
    fn cost(&self, t: usize) -> i32 {
        (t as i32 - self.due).max(0)
    }
}

struct Calendar {
    jobs: Vec<Job>,
    capacity: usize,
    horizon: usize,
}

struct Events {
    arrived: [u64; HORIZON + 1],
    new: [u64; HORIZON + 1],
    due: [u64; HORIZON + 1],
    fits: [u64; CAPACITY + 1],
    finish: [usize; HORIZON + 1],
}

impl Events {
    fn new(model: &Calendar) -> Self {
        debug_assert!(model.jobs.is_sorted_by_key(|j| j.release));
        let n = model.horizon;
        let mut events = Self {
            arrived: [0; HORIZON + 1],
            new: [0; HORIZON + 1],
            due: [0; HORIZON + 1],
            fits: [0; CAPACITY + 1],
            finish: [n; HORIZON + 1],
        };

        for (i, job) in model.jobs.iter().enumerate() {
            let bit = 1u64 << i;
            events.new[job.release] |= bit;

            for set in &mut events.due[job.latest..=n] {
                *set |= bit;
            }

            for set in &mut events.arrived[job.release..=n] {
                *set |= bit;
            }

            for set in &mut events.fits[job.load..=model.capacity] {
                *set |= bit;
            }

            for end in &mut events.finish[..job.release] {
                *end = (*end).min(job.release + job.duration);
            }
        }

        events
    }
}

struct Search<'a> {
    model: &'a Calendar,
    events: Events,
    prices: bound::Prices,
    max_load: usize,
    ending: [usize; HORIZON + 1],
    start: [usize; N],
    solution: [usize; N],
    ceiling: i32,
    found: bool,
    budget: usize,
    stop: &'a dyn Fn() -> bool,
}

#[derive(Clone, Copy)]
struct State {
    time: usize,
    pending: u64,
    room: usize,
    previous: usize,
    cost: i32,
    lower: i32,
    free: u64,
}

fn bits(mut set: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if set == 0 {
            return None;
        }
        let i = set.trailing_zeros() as usize;
        set &= set - 1;
        Some(i)
    })
}

impl Search<'_> {
    /// Of all optima choose one with minimum sum of start times. Any
    /// job starting after release must have been blocked immediately
    /// before its start. Otherwise shifting it one period earlier is
    /// feasible, with a nonincreasing cost and a smaller sum of starts.
    fn visit(&mut self, state: State) -> Option<()> {
        if state.lower > (self.ceiling - 1) * SCALE {
            return Some(());
        }
        if state.pending == 0 {
            if state.cost < self.ceiling {
                self.found = true;
                self.ceiling = state.cost;
                self.solution = self.start;
            }
            return Some(());
        }

        let t = state.time;
        let waiting = state.pending & self.events.arrived[t];
        let newly_possible = self.events.new[t] | !self.events.fits[state.previous];
        let eligible = waiting & self.events.fits[state.room] & newly_possible;
        let mut next = self.model.horizon;
        let mut completion = self.events.finish[t];
        let mut freed = [self.model.horizon as u16; CAPACITY + 1];

        // Collect the first releases of capacity from jobs in service.
        // No pending job needs more than the maximum individual load.
        if state.room < self.model.capacity {
            let mut quantity = 0;
            let load = self.max_load;

            for q in t + 1..=self.model.horizon {
                if self.ending[q] != 0 {
                    if quantity == 0 {
                        next = q;
                        completion = completion.min(q);
                    }
                    let more = quantity + self.ending[q];
                    freed[quantity + 1..=more.min(load)].fill(q as u16);
                    quantity = more;

                    if quantity >= load || state.room + quantity == self.model.capacity {
                        break;
                    }
                }
            }
        }

        // Delayed starts require a completion. There can be none before
        // the first running job finishes, a new release finishes or a
        // job selected now finishes.
        let earliest =
            bits(eligible).fold(completion, |e, i| e.min(t + self.model.jobs[i].duration));

        let forced = waiting & self.events.due[earliest - 1];

        if forced & !eligible != 0 {
            return Some(());
        }

        let mut capacity = state.room;
        let mut fixed = state.cost;
        let mut lower = state.lower;
        let mut first = self.model.horizon;

        for i in bits(forced) {
            let job = self.model.jobs[i];

            // We may have skipped this job's entire window while
            // there was too little capacity to start it.
            if t > job.latest || job.load > capacity {
                return Some(());
            }
            capacity -= job.load;
            fixed += job.cost(t);
            lower += self.prices.cost[job.offset + t - job.release].0;
            first = first.min(t + job.duration);
        }

        let choices = (eligible ^ forced) & self.events.fits[capacity];
        let mut subset = choices;

        loop {
            self.budget = self.budget.checked_sub(1)?;

            if self.budget.is_multiple_of(8192) && (self.stop)() {
                return None;
            }

            let selected = forced | subset;
            let mut finish = first;
            let mut used = 0;
            let mut cost = fixed;
            let mut estimate = lower;
            let mut left = subset;
            let limit = (self.ceiling - 1) * SCALE;

            while left != 0 {
                let i = 63 - left.leading_zeros() as usize;
                left ^= 1 << i;
                let job = self.model.jobs[i];
                used += job.load;
                estimate += self.prices.cost[job.offset + t - job.release].0;

                if used > capacity || estimate > limit {
                    // Every completion of this high-bit prefix has at
                    // least as much load and nonnegative extra price.
                    subset ^= left;
                    break;
                }

                finish = finish.min(t + job.duration);
                cost += job.cost(t);
            }
            if used <= capacity && estimate <= limit && cost < self.ceiling {
                let room = capacity - used;
                // Until the next completion, free capacity cannot
                // increase. Skip releases that cannot start a job.
                // The lowest bit has the earliest release.
                let future = self.events.fits[room] & !self.events.arrived[t];
                let mut event = next.min(finish);

                if future != 0 {
                    let i = future.trailing_zeros() as usize;
                    event = event.min(self.model.jobs[i].release);
                }

                estimate += (self.prices.sum[event] - self.prices.sum[t]) * room as i32;
                let delayed = waiting ^ selected;
                let free = (state.free | self.events.new[t]) & delayed & self.events.fits[room];
                let mut bound = estimate;

                for i in bits(delayed) {
                    let job = self.model.jobs[i];
                    let mut begin = finish.min(completion);

                    if job.load > room {
                        begin = begin.max(usize::from(freed[job.load - room]).min(finish));
                    }
                    if begin > job.latest
                        || (free & (1 << i) != 0 && event >= job.release + job.duration)
                    {
                        // This job either misses its window or could
                        // already have run in full since its release.
                        bound = i32::MAX;
                        break;
                    }
                    bound += self.prices.cost[job.offset + begin - job.release].1;

                    if bound > limit {
                        break;
                    }
                }
                if bound <= limit {
                    for i in bits(selected) {
                        let job = self.model.jobs[i];
                        self.start[i] = t;
                        self.ending[t + job.duration] += job.load;
                    }
                    self.visit(State {
                        time: event,
                        pending: state.pending ^ selected,
                        room: room + self.ending[event],
                        previous: room,
                        cost,
                        lower: estimate,
                        free,
                    })?;

                    for i in bits(selected) {
                        let job = self.model.jobs[i];
                        self.ending[t + job.duration] -= job.load;
                    }
                }
            }

            if subset == 0 {
                break;
            }
            subset = (subset - 1) & choices;
        }
        Some(())
    }
}

impl Calendar {
    fn minimum(&self, stop: &dyn Fn() -> bool) -> Option<([usize; N], i32)> {
        let prices = bound::Prices::new(self, stop)?;
        let first = State {
            time: 0,
            pending: u64::MAX >> (N - self.jobs.len()),
            room: self.capacity,
            previous: self.capacity,
            cost: 0,
            lower: prices.lower,
            free: 0,
        };

        let maximum = self.jobs.iter().map(|j| j.cost(j.latest)).sum::<i32>();
        let mut search = Search {
            model: self,
            events: Events::new(self),
            max_load: self.jobs.iter().map(|j| j.load).max()?,
            prices,
            ending: [0; HORIZON + 1],
            start: [0; N],
            solution: [0; N],
            ceiling: 0,
            found: false,
            budget: 60_000_000,
            stop,
        };

        let step = (self.jobs.len() as i32 * 2).isqrt().max(1);
        let mut bound = (first.lower.max(0) + SCALE - 1) / SCALE;

        while bound <= maximum {
            search.ceiling = (bound + step).min(maximum + 1);
            search.visit(first)?;

            if search.found {
                return Some((search.solution, search.ceiling));
            }

            bound = search.ceiling;
        }
        None
    }
}

pub(super) fn choose(
    part: &[usize],
    groups: &[(usize, Vec<usize>)],
    columns: &Csr<f64>,
    rows: &[Row],
    prices: &Pricing,
    stop: &dyn Fn() -> bool,
) -> Option<(Vec<usize>, f64)> {
    let (model, options) = read::calendar(part, groups, columns, rows, prices)?;
    let (starts, price) = model.minimum(stop)?;

    let mut chosen = vec![0; part.len()];

    for (i, job) in model.jobs.iter().enumerate() {
        chosen[job.group] = options[job.offset + starts[i] - job.release];
    }
    Some((chosen, f64::from(price)))
}

#[cfg(test)]
mod tests;
