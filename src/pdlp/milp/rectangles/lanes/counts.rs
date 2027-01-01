//! A second bound for a same-rate suffix with similar durations.
//! Each proposed count vector gives a small transportation relaxation.
//! Tangents of the squared loads price each lane. Rearrangement then
//! minimizes the linear part without solving an LP.

use super::{LANES, N, Task};

pub(super) struct Counts {
    prefix: [i64; N + 1],
    n: usize,
    shortest: i64,
}

impl Counts {
    pub(super) fn new(jobs: &[Task], first: usize) -> Option<Self> {
        let shortest = jobs.last()?.duration;

        // Wide spreads give too many plausible count vectors. Leave
        // those to the subset bound. Only the suffix is sorted by size.
        if first == 0 || jobs[first].duration > shortest + shortest / 4 {
            return None;
        }

        let mut prefix = [0; N + 1];

        for (i, j) in jobs.iter().enumerate() {
            prefix[i + 1] = prefix[i] + i64::from(j.duration);
        }
        Some(Self {
            prefix,
            n: jobs.len(),
            shortest: i64::from(shortest),
        })
    }

    fn shortest_sum(&self, count: usize) -> i64 {
        self.prefix[self.n] - self.prefix[self.n - count]
    }

    fn longest_sum(&self, at: usize, count: usize) -> i64 {
        self.prefix[at + count] - self.prefix[at]
    }

    pub(super) fn squares(&self, at: usize, times: &[u32]) -> Option<i64> {
        let remaining = self.n - at;
        let mean = self.prefix[self.n] / times.len() as i64;
        let mut cap = [0; LANES];
        let mut lightest = mean;

        // Removing a suffix job must leave its lane no busier than
        // the lightest lane, or moving that job strictly saves cost.
        // Bound each count using the shortest duration. Tighten the
        // upper bound on the lightest load using all of these counts.
        for (bound, &t) in cap.iter_mut().zip(times) {
            let t = i64::from(t);

            if t <= mean {
                *bound = (1 + ((mean - t) / self.shortest) as usize).min(remaining);
            }
            lightest = lightest.min(t + self.longest_sum(at, *bound));
        }

        for (bound, &t) in cap.iter_mut().zip(times) {
            while *bound > 0 && i64::from(t) + self.shortest_sum(*bound - 1) > lightest {
                *bound -= 1;
            }
        }

        // Enumerate the unused slots. At most six across four lanes
        // gives at most 84 count vectors. Unused lanes have zero cap.
        let spare = cap.iter().sum::<usize>().checked_sub(remaining)?;

        if spare > 6 {
            return None;
        }

        let mut minimum = i64::MAX;
        let [a, b, c, d] = cap;

        for i in 0..=spare.min(a) {
            for j in 0..=(spare - i).min(b) {
                let rest = spare - i - j;

                for k in rest.saturating_sub(d)..=rest.min(c) {
                    let counts = [a - i, b - j, c - k, d - (rest - k)];
                    minimum = minimum.min(self.tangent(at, times, counts));
                }
            }
        }
        Some(minimum)
    }

    fn tangent(&self, at: usize, times: &[u32], counts: [usize; LANES]) -> i64 {
        // Order lanes by the final loads they would have at the
        // average remaining duration. Any order gives a valid bound.
        let remaining = self.n - at;
        let volume = self.longest_sum(at, remaining);
        let mut lanes = [(0, 0, 0); LANES];

        for (i, &t) in times.iter().enumerate() {
            let c = counts[i];
            let t = i64::from(t);
            lanes[i] = (t * remaining as i64 + c as i64 * volume, c, t);
        }
        let lanes = &mut lanes[..times.len()];
        lanes.sort_unstable();

        // For increasing prices p the minimum of sum 2*p*load
        // assigns the longest jobs to the cheapest slots. Pool adjacent
        // levels until their means increase, keeping this ordering valid.
        let mut levels = [(0i64, 0i64); LANES];
        let mut len = 0;
        let mut next = at;

        for &(_, c, t) in lanes.iter() {
            let mut load = t + self.longest_sum(next, c);
            next += c;
            let mut size = 1;

            while len > 0 && levels[len - 1].0 * size > load * levels[len - 1].1 {
                len -= 1;
                load += levels[len].0;
                size += levels[len].1;
            }
            levels[len] = (load, size);
            len += 1;
        }

        // load^2 = 2*p*load - p^2 + (load-p)^2. Bound the last
        // term independently by the distance to the attainable range.
        let mut value = 0;
        let mut i = 0;

        for &(load, size) in &levels[..len] {
            let p = (load + size / 2) / size;
            value += p * (2 * load - size * p);

            for _ in 0..size {
                let (_, c, t) = lanes[i];
                let lo = t + self.shortest_sum(c);
                let hi = t + self.longest_sum(at, c);
                value += (lo - p).max(p - hi).max(0).pow(2);
                i += 1;
            }
        }
        value
    }
}
