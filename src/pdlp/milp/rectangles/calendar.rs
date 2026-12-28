//! Fix the temporal order of every pair whose footprints intersect.
//! With positive durations, this precedence graph has no cycles.
//! Moving each job to its earliest possible start never increases the
//! cost. Each start is now zero or a completion time. We can enumerate
//! these schedules using just an area test before doing any geometry.

use super::{BATCH, Floor, N, Plan};
use std::cmp::Ordering;

struct Calendar<'a> {
    floor: &'a Floor,
    order: [usize; N],
    area: u32,
    starts: [u16; N],
    plans: Vec<Plan>,
    limit: i64,
    visits: usize,
    stop: &'a dyn Fn() -> bool,
}

#[derive(Clone, Copy)]
struct Event {
    now: u16,
    free: u32,
    choose: u32,
    wait: u32,
    delay: i64,
    rate: i64,
}

impl Plan {
    fn dominates(&self, other: &Self) -> bool {
        self.delay <= other.delay
            && self
                .conflicts
                .iter()
                .zip(&other.conflicts)
                .all(|(&x, &y)| x & !y == 0)
    }
}

impl Calendar<'_> {
    fn retain(&mut self, delay: i64) {
        let mut plan = Plan {
            delay,
            starts: self.starts,
            conflicts: [0; N],
        };

        let jobs = &self.floor.jobs;

        for (i, a) in jobs.iter().enumerate() {
            for (j, b) in jobs[..i].iter().enumerate() {
                if self.starts[i] < self.starts[j] + b.duration
                    && self.starts[j] < self.starts[i] + a.duration
                {
                    plan.conflicts[i] |= 1 << j;
                }
            }
        }

        if self.plans.iter().any(|old| old.dominates(&plan)) {
            return;
        }

        self.plans.retain(|old| !plan.dominates(old));

        if self.plans.len() == BATCH {
            self.plans.pop();
        }

        let k = self.plans.partition_point(|p| p.delay <= delay);
        self.plans.insert(k, plan);

        // Keep the cutoff even when a later schedule replaces several
        // earlier ones. Every omitted plan either has a cheaper subset
        // of conflicts here or costs at least this much. We only need
        // one witness attaining or beating this inclusive lower bound.
        if self.plans.len() == BATCH {
            self.limit = self.limit.min(self.plans[BATCH - 1].delay);
        }
    }

    fn visit(&mut self, e: Event) -> Option<()> {
        if e.delay + e.rate >= self.limit {
            return Some(());
        }
        self.visits += 1;

        if self.visits > 500_000 || (self.visits % 512 == 1 && (self.stop)()) {
            return None;
        }
        if e.choose != 0 {
            let k = e.choose.trailing_zeros() as usize;
            let bit = 1 << k;
            let j = self.order[k];
            let job = self.floor.jobs[j];
            let choose = e.choose ^ bit;

            if job.area() <= e.free {
                self.starts[j] = e.now;
                self.visit(Event {
                    free: e.free - job.area(),
                    choose,
                    ..e
                })?;
            }
            return self.visit(Event {
                choose,
                wait: e.wait | bit,
                rate: e.rate + job.weight,
                ..e
            });
        }
        if e.wait == 0 {
            self.retain(e.delay);
            return Some(());
        }

        // Skip any number of idle ticks. All held jobs pay until the
        // next release. Recompute free area only at the release itself.
        let mut next = u16::MAX;
        let mut release = 0;

        for (k, &j) in self.order[..self.floor.jobs.len()].iter().enumerate() {
            if e.wait >> k & 1 != 0 {
                continue;
            }

            let job = self.floor.jobs[j];
            let end = self.starts[j] + job.duration;

            if end > e.now {
                match end.cmp(&next) {
                    Ordering::Less => {
                        next = end;
                        release = job.area();
                    }
                    Ordering::Equal => release += job.area(),
                    Ordering::Greater => {}
                }
            }
        }
        if next == u16::MAX {
            return Some(());
        }

        debug_assert!(e.free + release <= self.area);

        self.visit(Event {
            now: next,
            free: e.free + release,
            choose: e.wait,
            wait: 0,
            delay: e.delay + e.rate * i64::from(next - e.now),
            rate: 0,
        })
    }
}

pub(super) fn generate(floor: &Floor, stop: &dyn Fn() -> bool) -> Option<Vec<Plan>> {
    let n = floor.jobs.len();
    let mut order = std::array::from_fn(|i| i);
    // Launch expensive, small jobs first to fill the batch cheaply.
    order[..n].sort_unstable_by(|&i, &j| {
        let (a, b) = (floor.jobs[i], floor.jobs[j]);
        (b.weight * i64::from(a.area())).cmp(&(a.weight * i64::from(b.area())))
    });
    let area = u32::from(floor.size[0]) * u32::from(floor.size[1]);
    let mut generator = Calendar {
        floor,
        order,
        area,
        starts: [0; N],
        plans: Vec::with_capacity(BATCH),
        limit: i64::MAX,
        visits: 0,
        stop,
    };
    generator.visit(Event {
        now: 0,
        free: area,
        choose: (1 << n) - 1,
        wait: 0,
        delay: 0,
        rate: 0,
    })?;
    Some(generator.plans)
}
