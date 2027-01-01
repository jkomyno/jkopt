//! Sometimes every job can occupy any cell of the same regular grid,
//! and no larger simultaneous set is possible. Then a lane assignment
//! suffices. Times and weights may still differ for every job.

mod balance;
mod prices;
mod quota;
mod residual;
mod split;

use super::{Floor, N, Placement, Plan};
use balance::Balance;
use prices::Prices;

const LANES: usize = 4;
const CACHE: usize = 256;
const SCALE: i64 = 1 << 20;

type Times = [u32; LANES];

struct Grid {
    size: [u8; 2],
    across: u8,
    count: usize,
}

impl Grid {
    fn build(floor: &Floor) -> Option<Self> {
        let mut size = [0; 2];
        let mut least = floor.size;

        for job in &floor.jobs {
            for i in 0..2 {
                size[i] = size[i].max(job.size[i]);
                least[i] = least[i].min(job.size[i]);
            }
        }

        let dims = |[w, h]: [u8; 2]| [floor.size[0] / w, floor.size[1] / h];
        let [across, down] = dims(size);
        let count = usize::from(across) * usize::from(down);

        // Put nx interior points at the cuts dividing the first axis
        // into nx + 1 equal intervals, and similarly for ny. Every
        // footprint strictly contains one of the nx * ny grid points,
        // hence at most this many jobs can overlap in time. Conversely
        // the largest dimensions give nx * ny disjoint common cells.
        ((1..=LANES).contains(&count) && dims(least) == [across, down]).then_some(Self {
            size,
            across,
            count,
        })
    }

    fn place(&self, jobs: &[Task], chosen: &[u8; N]) -> (Plan, Placement) {
        let mut plan = Plan {
            delay: 0,
            starts: [0; N],
            conflicts: [0; N],
        };

        let mut layout = Placement {
            plan: 0,
            positions: [[0; N]; 2],
        };

        let mut free = [0u32; LANES];

        for j in jobs {
            let i = j.id as usize;
            let lane = chosen[i];
            let t = &mut free[lane as usize];
            plan.starts[i] = *t as u16;
            plan.delay += j.weight * i64::from(*t);
            layout.positions[0][i] = lane % self.across * self.size[0];
            layout.positions[1][i] = lane / self.across * self.size[1];
            *t += j.duration;
        }

        (plan, layout)
    }
}

#[derive(Clone, Copy, Default)]
struct Task {
    duration: u32,
    id: u8,
    weight: i64,
    rate: i64,
    left: i64,
    prev: usize,
}

fn by_rate(floor: &Floor) -> [Task; N] {
    let mut tasks = [Task::default(); N];

    for (id, job) in floor.jobs.iter().enumerate() {
        tasks[id] = Task {
            duration: u32::from(job.duration),
            id: id as u8,
            weight: job.weight,
            rate: SCALE * job.weight / i64::from(job.duration),
            left: 0,
            prev: N,
        };
    }
    rate_order(&mut tasks[..floor.jobs.len()]);
    tasks
}

fn rate_order(used: &mut [Task]) {
    // For two neighbors a,b the only variable cross term is
    // duration(a) * weight(b) or duration(b) * weight(a). On every
    // lane an optimal order therefore follows this same global list.
    used.sort_unstable_by(|a, b| {
        (i64::from(a.duration) * b.weight)
            .cmp(&(i64::from(b.duration) * a.weight))
            .then(b.duration.cmp(&a.duration))
    });
}

// The pair charge min(d_i*w_j, d_j*w_i) is invariant under
// exchanging durations with weights. This reverses rate order.
// A long equal-rate prefix has many nearly indistinguishable ways
// to spread its load. Leave it for last so earlier decisions have
// different marginal costs. Rebuild the schedule in original units.
fn transpose(jobs: &mut [Task], count: usize) -> bool {
    let tie =
        |x: Task, y: &Task| x.weight * i64::from(y.duration) == y.weight * i64::from(x.duration);

    let front = jobs.iter().take_while(|j| tie(jobs[0], j)).count();
    let back = jobs
        .iter()
        .rev()
        .take_while(|j| tie(jobs[jobs.len() - 1], j))
        .count();

    // Below one price bin of relative spread the shorter time
    // horizon usually gives a sharper bound. Keep it in input units.
    let bins = prices::INITIAL as i64;
    let reverse = front > count
        && front > back
        && jobs[0].duration != jobs[front - 1].duration
        && jobs[jobs.len() - 1].rate * bins < jobs[0].rate * (bins - 1);

    if reverse {
        for j in jobs.iter_mut() {
            let weight = j.weight;
            j.weight = i64::from(j.duration);
            j.duration = weight as u32;
            j.rate = SCALE * j.weight / weight;
        }
        rate_order(jobs);
    }

    reverse
}

fn prepare(jobs: &mut [Task]) {
    let mut left = 0;

    for i in (0..jobs.len()).rev() {
        left += jobs[i].weight;
        jobs[i].left = left;
        jobs[i].prev = jobs[..i]
            .iter()
            .rposition(|j| j.duration == jobs[i].duration)
            .unwrap_or(N);
    }
}

// For any prefix of the remaining jobs,
//
//   2 sum(duration * start)
//      = sum(new load²) - sum(old load²) - sum(duration²).
//
// Relax the assignments by distributing each prefix's total duration
// in integer ticks among the least loaded lanes. The resulting bound
// applies to every prefix. Sum their increments against nonincreasing
// weight/duration ratios. Summation by parts gives a lower bound since
// every coefficient of a prefix sum is nonnegative. Rounding each rate
// down first preserves that order. The true scaled delay is at most
// SCALE * 24 * 1_000_000 * (24 * 2048), safely inside i64.
fn delay_bound(tasks: &[Task], free: &[u32]) -> i64 {
    let first = i64::from(free[0]);
    let mut volume = first;
    let mut active = 1;
    let mut squares = -first * first;
    let mut value = 0;
    let mut weighted = 0;

    for job in tasks {
        let d = i64::from(job.duration);
        volume += d;
        squares -= d * d;

        while active < free.len() {
            let t = i64::from(free[active]);

            if volume < active as i64 * t {
                break;
            }
            squares -= t * t;
            volume += t;
            active += 1;
        }
        let avg = volume / active as i64;
        let spare = volume - avg * active as i64;
        let prefix = (squares + avg * volume + spare * (avg + 1)) / 2;
        let next = prefix.max(value + first * d);
        weighted += (next - value) * job.rate;
        value = next;
    }
    (weighted + SCALE - 1) / SCALE
}

struct Search<'a> {
    jobs: &'a [Task],
    count: usize,
    starts: [u32; N + 1],
    choices: [u8; N],
    best: [u8; N],
    limit: i64,
    stop: &'a dyn Fn() -> bool,
    visits: usize,
    known: [(Times, i64); CACHE],
}

enum Filter<'a> {
    Residual(&'a residual::Residual),
    Quota(&'a quota::Quota),
    Equal(&'a mut Balance),
    General(&'a mut Prices),
}

impl Search<'_> {
    fn dominated(&mut self, times: Times, delay: i64) -> bool {
        // Positive durations identify the prefix by its total load.
        // Equal sorted loads then give identical feasible suffixes.
        // Collisions in this bounded cache only evict an older entry.
        let [a, b, c, d] = times.map(u64::from);
        let key = a | b << 16 | c << 32 | d << 48;
        let index = key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> (64 - CACHE.ilog2());
        let slot = &mut self.known[index as usize];

        if slot.0 == times && slot.1 <= delay {
            return true;
        }

        *slot = (times, delay);
        false
    }

    fn visit(&mut self, at: usize, times: Times, cost: i64, filter: &mut Filter<'_>) -> Option<()> {
        let Some(&job) = self.jobs.get(at) else {
            if cost < self.limit {
                self.best = self.choices;
                self.limit = cost;

                if let Filter::Equal(bounds) = filter {
                    bounds.update(cost);
                }
            }
            return Some(());
        };

        if cost + job.left * i64::from(times[0]) >= self.limit {
            return Some(());
        }
        self.visits += 1;

        if self.visits > 500_000 || (self.visits % 1024 == 1 && (self.stop)()) {
            return None;
        }

        // The earliest possible start of an identical copy depends on the
        // preceding copy. Wait for the end of the run before merging.
        let repeated = at > 0 && job.prev == at - 1 && job.weight == self.jobs[at - 1].weight;

        if !repeated && self.dominated(times, cost) {
            return Some(());
        }
        let free = &times[..self.count];
        let mut order = std::array::from_fn::<_, LANES, _>(|k| k);
        let mut lower = [0; LANES];

        match filter {
            Filter::Residual(bound) => {
                if cost + bound.bound(at, times, self.count, self.jobs) >= self.limit {
                    return Some(());
                }
            }
            Filter::Quota(bound) => {
                if bound.bound(at, free).is_none_or(|d| cost + d >= self.limit) {
                    return Some(());
                }
            }
            Filter::General(prices) if self.visits >= 256 && at + 1 < self.jobs.len() => {
                prices.prepare(self.jobs, self.count, self.visits);
                prices.branch(at, job, free, &mut lower);
                order[..self.count].sort_unstable_by_key(|&k| lower[k]);
            }
            Filter::Equal(bounds) => {
                if !bounds.possible(at, free) {
                    return Some(());
                }
            }
            Filter::General(_) => {
                if cost + delay_bound(&self.jobs[at..], free) >= self.limit {
                    return Some(());
                }
            }
        }

        for &k in &order[..self.count] {
            if k > 0 && times[k] == times[k - 1] {
                continue;
            }
            if cost + lower[k] >= self.limit {
                break;
            }
            if let Filter::Equal(bounds) = filter
                && !bounds.fits(times[k] + job.duration)
            {
                break;
            }
            // Exchanging two jobs of equal length keeps every other
            // start unchanged. A higher weight must start first. Tied
            // copies can be numbered in order of start time.
            if times[k] < self.starts[job.prev] {
                continue;
            }
            self.starts[at] = times[k];
            let value = cost + job.weight * i64::from(times[k]);

            if value >= self.limit {
                continue;
            }

            let mut next = times;
            let end = times[k] + job.duration;
            let mut to = k;

            while to + 1 < self.count && end > next[to + 1] {
                next[to] = next[to + 1];
                to += 1;
            }
            next[to] = end;
            self.choices[at] = k as u8;
            self.visit(at + 1, next, value, filter)?;

            if at + 1 == self.jobs.len() {
                break;
            }
        }
        Some(())
    }
}

impl Search<'_> {
    // Keep the large price table off the recursive call stack.
    #[inline(never)]
    fn priced(&mut self) -> Option<()> {
        self.visit(
            0,
            [0; LANES],
            0,
            &mut Filter::General(&mut Prices::default()),
        )
    }

    fn assign(&mut self, offset: u8, assignment: &mut [u8; N], reversed: bool) -> Option<i64> {
        let jobs = self.jobs;

        if self.count == 1
            || jobs.len() <= self.count
            || jobs.iter().all(|j| j.duration == jobs[0].duration)
        {
            // Equal processing times give the same sequence of start
            // slots on every lane. Fill them by descending weight.
            let mut end = [0u32; LANES];
            let mut cost = 0;

            for (i, j) in jobs.iter().enumerate() {
                let k = i % self.count;
                cost += i64::from(end[k]) * j.weight;
                assignment[j.id as usize] = offset + k as u8;
                end[k] += j.duration;
            }
            return Some(cost);
        }
        let first = jobs.first()?;
        let last = jobs.last()?;

        if first.weight * i64::from(last.duration) == last.weight * i64::from(first.duration) {
            let mut bounds = Balance::new(jobs, self.count);
            self.visit(0, [0; LANES], 0, &mut Filter::Equal(&mut bounds))?;
        } else if reversed {
            self.priced()?;
        } else if let Some(bounds) = quota::Quota::new(jobs, self.count) {
            self.visit(0, [0; LANES], 0, &mut Filter::Quota(&bounds))?;
        } else if let Some(bounds) = residual::Residual::new(jobs, self.count) {
            self.visit(0, [0; LANES], 0, &mut Filter::Residual(&bounds))?;
        } else {
            self.priced()?;
        }
        if self.limit == i64::MAX {
            return None;
        }

        // The search records ranks in sorted load order. Replay those
        // ranks once to recover a physical lane for each job.
        let mut slots: [(u32, u8); LANES] = std::array::from_fn(|k| (0, offset + k as u8));

        for (j, &k) in jobs.iter().zip(&self.best) {
            let slot = &mut slots[k as usize];
            assignment[j.id as usize] = slot.1;
            slot.0 += j.duration;
            slots[..self.count].sort_unstable();
        }

        Some(self.limit)
    }
}

struct Work<'a> {
    visits: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Work<'_> {
    fn part(
        &mut self,
        jobs: &mut [Task],
        count: usize,
        offset: u8,
        assignment: &mut [u8; N],
    ) -> Option<i64> {
        if (self.stop)() {
            return None;
        }

        let reversed = transpose(jobs, count);
        prepare(jobs);
        let mut search = Search {
            jobs,
            count,
            starts: [0; N + 1],
            choices: [0; N],
            best: [0; N],
            limit: i64::MAX,
            stop: self.stop,
            visits: self.visits,
            known: [([0; LANES], i64::MAX); CACHE],
        };
        let cost = search.assign(offset, assignment, reversed)?;
        self.visits = search.visits;

        Some(cost)
    }

    fn assign(&mut self, jobs: &mut [Task], count: usize) -> Option<([u8; N], i64)> {
        let mut best = [0; N];
        let Some(split) = split::Split::find(jobs, count) else {
            let cost = self.part(jobs, count, 0, &mut best)?;
            return Some((best, cost));
        };

        let mut limit = i64::MAX;

        for mask in split.choices(jobs) {
            // Preserve rate order within each independent assignment.
            let mut a = [Task::default(); N];
            let mut b = a;
            let (mut h, mut l) = (0, 0);

            for (i, &j) in jobs.iter().enumerate() {
                if mask & (1 << i) != 0 {
                    a[h] = j;
                    h += 1;
                } else {
                    b[l] = j;
                    l += 1;
                }
            }

            let mut assignment = [0; N];
            let cost = self.part(&mut a[..h], split.lanes, 0, &mut assignment)?
                + self.part(
                    &mut b[..l],
                    count - split.lanes,
                    split.lanes as u8,
                    &mut assignment,
                )?;

            if cost < limit {
                limit = cost;
                best = assignment;
            }
        }
        (limit != i64::MAX).then_some((best, limit))
    }
}

pub(super) fn solve(floor: &Floor, stop: &dyn Fn() -> bool) -> Option<(Plan, Placement)> {
    let grid = Grid::build(floor)?;
    let sorted = by_rate(floor);
    let mut worklist = sorted;
    let jobs = &mut worklist[..floor.jobs.len()];
    let mut work = Work { visits: 0, stop };
    let (lanes, best) = work.assign(jobs, grid.count)?;
    let result = grid.place(&sorted[..floor.jobs.len()], &lanes);
    debug_assert_eq!(result.0.delay, best);

    Some(result)
}

#[cfg(test)]
mod tests;
