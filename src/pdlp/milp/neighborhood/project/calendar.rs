//! Event search for indivisible jobs sharing one cumulative resource.
//! Optimize the projected relaxation, then let the caller check the
//! chosen starts and all omitted restrictions in the original problem.

pub(super) mod balances;
mod bound;
mod exchange;
mod history;
mod read;

use super::{Csr, Pricing, Row};
use crate::pdlp::milp::bits;

pub(super) const N: usize = 64;
const WORK: usize = 60_000_000;
const HORIZON: usize = 256;
// Use the capacity itself as a table index when it fits. Otherwise
// there are at most N distinct demands or future completion events.
const CAPACITY: usize = N;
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
    loads: [u32; N],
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
            loads: [u32::MAX; N],
            finish: [n; HORIZON + 1],
        };

        let wide = model.capacity > CAPACITY;

        if wide {
            for (load, job) in events.loads.iter_mut().zip(&model.jobs) {
                *load = job.load as u32;
            }
            events.loads.sort_unstable();
        }

        for (i, job) in model.jobs.iter().enumerate() {
            let bit = 1u64 << i;
            events.new[job.release] |= bit;

            for set in &mut events.due[job.latest..=n] {
                *set |= bit;
            }

            for set in &mut events.arrived[job.release..=n] {
                *set |= bit;
            }

            let first = if wide {
                events.loads.partition_point(|&w| w < job.load as u32) + 1
            } else {
                job.load
            };

            for set in &mut events.fits[first..] {
                *set |= bit;
            }

            for end in &mut events.finish[..job.release] {
                *end = (*end).min(job.release + job.duration);
            }
        }

        events
    }

    fn fits<const WIDE: bool>(&self, room: usize) -> u64 {
        // Count all demands at or below room, including tied loads.
        let index = if WIDE {
            self.loads.partition_point(|&w| w <= room as u32)
        } else {
            room
        };
        self.fits[index]
    }
}

struct Search<'a> {
    model: &'a Calendar,
    events: Events,
    order: exchange::Order,
    prices: bound::Prices,
    max_load: usize,
    // Bit q - 1 is set until the last job ending at q is undone.
    // The total ending together fits the projected capacity (<= 2^17).
    completions: [u64; HORIZON.div_ceil(64)],
    ending: [u32; HORIZON + 1],
    finishing: [u64; HORIZON + 1],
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

impl Search<'_> {
    // Count each attempted subset, including a rejected prefix whose
    // unprocessed suffix never needs to be enumerated.
    fn attempt(&mut self) -> Option<()> {
        self.budget = self.budget.checked_sub(1)?;

        if self.budget.is_multiple_of(8192) && (self.stop)() {
            return None;
        }
        Some(())
    }

    // Without resource prices, the delay at the earliest start is
    // also the cheapest remaining choice. This path needs no table.
    fn cost<const PRICED: bool>(&self, job: Job, t: usize) -> (i32, i32) {
        if PRICED {
            self.prices.cost[job.offset + t - job.release]
        } else {
            let extra = (job.cost(t) - job.cost(job.release)) * SCALE;
            (extra, extra)
        }
    }

    /// Of all optima choose one with minimum sum of start times. Any
    /// job starting after release must have been blocked immediately
    /// before its start. Otherwise shifting it one period earlier is
    /// feasible, with a nonincreasing cost and a smaller sum of starts.
    fn visit<const PRICED: bool, const WIDE: bool, const RECORDS: usize>(
        &mut self,
        state: State,
        past: &mut [history::Prefix; RECORDS],
        total: u16,
    ) -> Option<()> {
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

        if RECORDS != 0
            && self.events.new[t] != 0
            && history::dominated(past, state, total, self.model, &self.ending)
        {
            return Some(());
        }
        let waiting = state.pending & self.events.arrived[t];
        let newly_possible = self.events.new[t] | !self.events.fits::<WIDE>(state.previous);
        let eligible = waiting & self.events.fits::<WIDE>(state.room) & newly_possible;
        let eligible =
            self.order
                .adjacent(self.model, &self.events, self.finishing[t], t, eligible);

        let mut next = self.model.horizon;
        let mut completion = self.events.finish[t];
        let mut freed = [self.model.horizon as u16; CAPACITY + 1];
        let mut amounts = [0u32; N];
        let mut changes = 0;

        // Collect the first releases of capacity from jobs in service.
        // No pending job needs more than the maximum individual load.
        if state.room < self.model.capacity {
            let mut quantity = 0;
            let load = self.max_load;

            // Earlier completions remain marked for backtracking.
            // Ignore slots through t in the first word only.
            let mut mask = u64::MAX << (t % 64);

            'endings: for word in t / 64..self.completions.len() {
                let active = self.completions[word] & mask;
                mask = u64::MAX;

                for bit in bits(active) {
                    let q = 1 + word * 64 + bit;

                    if quantity == 0 {
                        next = q;
                        completion = completion.min(q);
                    }
                    let more = quantity + self.ending[q] as usize;

                    if WIDE {
                        // Each distinct completion raises available room.
                        // A deficit needs the first cumulative release at
                        // least that large, or the horizon sentinel.
                        amounts[changes] = more as u32;
                        freed[changes] = q as u16;
                        changes += 1;
                    } else {
                        freed[quantity + 1..=more.min(load)].fill(q as u16);
                    }

                    quantity = more;

                    if quantity >= load || state.room + quantity == self.model.capacity {
                        break 'endings;
                    }
                }
            }
        }

        // Delayed starts require a completion. There can be none before
        // the first running job finishes, a new release finishes or a
        // job selected now finishes.
        let earliest =
            bits(eligible).fold(completion, |e, i| e.min(t + self.model.jobs[i].duration));

        let mut forced = waiting & self.events.due[earliest - 1];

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
            lower += self.cost::<PRICED>(job, t).0;
            first = first.min(t + job.duration);
        }

        let mut choices = (eligible ^ forced) & self.events.fits::<WIDE>(capacity);

        // Propagate prices before generating exponentially many subsets.
        // Each job either starts now or waits for at least one completion.
        // Reserve the cheaper price for later tests. A forced decision
        // changes the actual path cost only when the job starts here.
        if choices.count_ones() >= 2 {
            let mut margin = (self.ceiling - 1) * SCALE - lower;

            for i in bits(choices) {
                let job = self.model.jobs[i];
                let start = self.cost::<PRICED>(job, t).0;
                let wait = self.cost::<PRICED>(job, earliest).1;

                if start > margin {
                    if wait > margin {
                        return Some(());
                    }

                    choices ^= 1 << i;
                } else if wait > margin {
                    if job.load > capacity {
                        return Some(());
                    }

                    forced |= 1 << i;
                    choices ^= 1 << i;
                    capacity -= job.load;
                    fixed += job.cost(t);
                    first = first.min(t + job.duration);
                    lower += start;
                }
                margin -= start.min(wait);
            }
            choices &= self.events.fits::<WIDE>(capacity);
        }
        let mut subset = choices;

        loop {
            self.attempt()?;

            let mut finish = first;
            let mut used = 0;
            let mut cost = fixed;
            let mut estimate = lower;
            let mut left = subset;
            let limit = (self.ceiling - 1) * SCALE;

            while left != 0 {
                let i = 63 - left.leading_zeros() as usize;
                let bit = 1u64 << i;
                left ^= bit;
                let job = self.model.jobs[i];
                let price = self.cost::<PRICED>(job, t).0;
                used += job.load;
                estimate += price;

                if used > capacity || estimate > limit {
                    // All completions with this bit set are too costly
                    // or too large. Keep the higher choices and their
                    // totals. With this bit cleared, every lower choice
                    // must be reconsidered, including previously unset bits.
                    self.attempt()?;
                    used -= job.load;
                    estimate -= price;
                    let prefix = subset ^ left ^ bit;
                    left = (bit - 1) & choices;
                    subset = prefix | left;
                    continue;
                }

                finish = finish.min(t + job.duration);
                cost += job.cost(t);
            }

            let selected = forced | subset;

            if estimate <= limit && cost < self.ceiling && !self.order.inverted(waiting, selected) {
                let room = capacity - used;
                // Until the next completion, free capacity cannot
                // increase. Skip releases that cannot start a job.
                // The lowest bit has the earliest release.
                let future = self.events.fits::<WIDE>(room) & !self.events.arrived[t];
                let mut event = next.min(finish);

                if future != 0 {
                    let i = future.trailing_zeros() as usize;
                    event = event.min(self.model.jobs[i].release);
                }

                if PRICED {
                    let change = self.prices.sum[event] - self.prices.sum[t];
                    estimate += bound::charge(change, room, WIDE);
                }

                let delayed = waiting ^ selected;
                let free =
                    (state.free | self.events.new[t]) & delayed & self.events.fits::<WIDE>(room);

                let mut bound = estimate;

                for i in bits(delayed) {
                    let job = self.model.jobs[i];
                    let mut begin = finish.min(completion);

                    if job.load > room {
                        let deficit = job.load - room;
                        let index = if WIDE {
                            amounts[..changes].partition_point(|&a| a < deficit as u32)
                        } else {
                            deficit
                        };
                        begin = begin.max(usize::from(freed[index]).min(finish));
                    } else {
                        // Free capacity stays constant until the next event.
                        // A waiting job that fits now could move left one
                        // slot if it started at that event.
                        begin = begin.max(event + 1);
                    }

                    if begin > job.latest
                        || (free & (1 << i) != 0 && event >= job.release + job.duration)
                    {
                        // This job either misses its window or could
                        // already have run in full since its release.
                        bound = i32::MAX;
                        break;
                    }
                    bound += self.cost::<PRICED>(job, begin).1;

                    if bound > limit {
                        break;
                    }
                }

                if bound <= limit {
                    for i in bits(selected) {
                        let job = self.model.jobs[i];
                        self.start[i] = t;
                        let end = t + job.duration;
                        self.completions[(end - 1) / 64] |= 1 << ((end - 1) % 64);
                        self.ending[end] += job.load as u32;
                        self.finishing[end] |= 1 << i;
                    }
                    // The sum of starts is at most 64 * 255.
                    let sum = if RECORDS == 0 {
                        0
                    } else {
                        total + t as u16 * selected.count_ones() as u16
                    };

                    let result = self.visit::<PRICED, WIDE, RECORDS>(
                        State {
                            time: event,
                            pending: state.pending ^ selected,
                            room: room + self.ending[event] as usize,
                            previous: room,
                            cost,
                            lower: estimate,
                            free,
                        },
                        past,
                        sum,
                    );

                    for i in bits(selected) {
                        let job = self.model.jobs[i];
                        let end = t + job.duration;
                        self.ending[end] -= job.load as u32;
                        self.finishing[end] ^= 1 << i;

                        if self.ending[end] == 0 {
                            self.completions[(end - 1) / 64] &= !(1 << ((end - 1) % 64));
                        }
                    }

                    result?;
                }
            }

            if self.ceiling == 0 || subset == 0 {
                break;
            }
            subset = (subset - 1) & choices;
        }
        Some(())
    }

    // Start fresh at each ceiling. An earlier search may have pruned
    // the same prefix under a stricter cutoff. Long jobs and the short
    // price-free probe need neither records nor a sum of start times.
    fn pass<const PRICED: bool, const WIDE: bool>(&mut self, first: State) -> Option<()> {
        if PRICED && history::supported(self.model) {
            let mut past = [history::Prefix::default(); history::SLOTS];
            self.visit::<PRICED, WIDE, { history::SLOTS }>(first, &mut past, 0)
        } else {
            self.visit::<PRICED, WIDE, 0>(first, &mut [], 0)
        }
    }

    fn optimize<const PRICED: bool>(&mut self, maximum: i32) -> Option<()> {
        let first = State {
            time: 0,
            pending: u64::MAX >> (N - self.model.jobs.len()),
            room: self.model.capacity,
            previous: self.model.capacity,
            cost: 0,
            lower: self.prices.lower,
            free: 0,
        };

        // A narrow increase repeats almost the same subset search
        // near the optimum. Advance two square-root steps at once.
        let step = 2 * (self.model.jobs.len() as i32 * 2).isqrt();
        let mut bound = (first.lower.max(0) + SCALE - 1) / SCALE;

        while bound <= maximum {
            self.ceiling = (bound + step).min(maximum + 1);

            if self.model.capacity <= CAPACITY {
                self.pass::<PRICED, false>(first)?;
            } else {
                self.pass::<PRICED, true>(first)?;
            }

            if self.found {
                break;
            }

            bound = self.ceiling;
        }
        Some(())
    }
}

impl Calendar {
    // A completed search with no solution rules out this calendar.
    // Interruption must instead abandon the entire sequence of bounds.
    fn search<'a>(
        &'a self,
        stop: &'a dyn Fn() -> bool,
        budget: usize,
        scratch: Vec<(i32, i32)>,
    ) -> Option<Search<'a>> {
        if stop() || budget == 0 {
            return None;
        }

        let options = self
            .jobs
            .iter()
            .map(|j| j.latest + 1 - j.release)
            .sum::<usize>();
        let trial = (32 * options).min(8192);
        let prices = bound::Prices {
            lower: self.jobs.iter().map(|j| j.cost(j.release)).sum::<i32>() * SCALE,
            sum: [0; HORIZON + 1],
            cost: scratch,
        };

        let maximum = self.jobs.iter().map(|j| j.cost(j.latest)).sum::<i32>();
        let mut search = Search {
            model: self,
            events: Events::new(self),
            order: exchange::Order::new(self),
            max_load: self.jobs.iter().map(|j| j.load).max()?,
            prices,
            completions: [0; HORIZON.div_ceil(64)],
            ending: [0; HORIZON + 1],
            finishing: [0; HORIZON + 1],
            start: [0; N],
            solution: [0; N],
            ceiling: 0,
            found: false,
            budget,
            stop,
        };

        // A short event search often costs less than computing prices
        // for every placement. Charge it to the same budget and keep
        // only a completed proof. visit unwinds all scheduled jobs on
        // interruption, including the completion index.
        if trial <= budget / 4 {
            search.budget = trial;

            if search.optimize::<false>(maximum).is_some() {
                search.budget += budget - trial;
                return Some(search);
            }

            if stop() {
                return None;
            }

            search.found = false;
            search.budget = budget - trial;
        }
        search.prices = bound::Prices::new(self, stop, search.prices.cost)?;
        search.optimize::<true>(maximum)?;
        Some(search)
    }

    fn solve(&self, peak: bool, stop: &dyn Fn() -> bool) -> Option<([usize; N], i32)> {
        if peak {
            self.minimum_peak(stop, WORK)
        } else {
            self.minimum(stop)
        }
    }

    fn minimum(&self, stop: &dyn Fn() -> bool) -> Option<([usize; N], i32)> {
        let search = self.search(stop, WORK, Vec::new())?;
        search.found.then_some((search.solution, search.ceiling))
    }

    /// A peak of p is feasible iff every start can be at most due + p.
    /// Reverse the time axis to turn these tightened deadlines into
    /// releases. The same event search can then start with the jobs
    /// most constrained by the peak. Reflection preserves every load.
    fn minimum_peak(
        &self,
        stop: &dyn Fn() -> bool,
        mut budget: usize,
    ) -> Option<([usize; N], i32)> {
        let first = self.jobs.iter().map(|j| j.cost(j.release)).max()?;
        let last = self.jobs.iter().map(|j| j.cost(j.latest)).max()?;
        let mut reversed = Calendar {
            jobs: Vec::with_capacity(self.jobs.len()),
            capacity: self.capacity,
            horizon: 0,
        };

        let options = self.jobs.iter().map(|j| j.latest + 1 - j.release).sum();
        let mut scratch = Vec::with_capacity(options);

        for peak in first..=last {
            let latest = |j: &Job| j.latest.min((j.due + peak) as usize);
            let horizon = self.jobs.iter().map(|j| latest(j) + j.duration).max()?;
            reversed.horizon = horizon;
            reversed.jobs.clear();

            let mut offset = 0;

            for (group, job) in self.jobs.iter().enumerate() {
                let end = horizon - job.duration;
                reversed.jobs.push(Job {
                    release: end - latest(job),
                    latest: end - job.release,
                    due: horizon as i32,
                    group,
                    offset,
                    ..*job
                });
                offset += latest(job) - job.release + 1;
            }

            reversed
                .jobs
                .sort_unstable_by_key(|j| (j.release, j.latest, j.duration, j.load));
            let search = reversed.search(stop, budget, scratch)?;

            if search.found {
                let mut starts = [0; N];

                for (j, t) in reversed.jobs.iter().zip(search.solution) {
                    starts[j.group] = horizon - j.duration - t;
                }
                return Some((starts, peak));
            }

            budget = search.budget;
            scratch = search.prices.cost;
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
    let (starts, price) = model.solve(prices.peak, stop)?;

    let mut chosen = vec![0; part.len()];

    for (i, job) in model.jobs.iter().enumerate() {
        chosen[job.group] = options[job.offset + starts[i] - job.release];
    }
    Some((chosen, f64::from(price)))
}

#[cfg(test)]
mod tests;
