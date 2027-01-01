//! Bound a schedule with a fixed job count per lane and weights
//! w = a * duration + b. The slope charges squared final loads. The
//! intercept charges the sum of starts, which we can bound by counting
//! how many later starts include each duration.

use super::{N, Task};

pub(super) struct Quota {
    count: u32,
    shortest: u32,
    slope: i64,
    shift: i64,
    prefix: [i64; N + 1],
    squares: [i64; N + 1],
    n: usize,
}

impl Quota {
    pub(super) fn new(jobs: &[Task], lanes: usize) -> Option<Self> {
        let n = jobs.len();

        if !n.is_multiple_of(lanes) {
            return None;
        }

        let first = jobs.first()?;
        let last = jobs.last()?;
        let slope = (last.weight - first.weight)
            .checked_div(i64::from(last.duration) - i64::from(first.duration))?;

        let shift = first.weight - slope * i64::from(first.duration);

        if slope <= 0
            || shift == 0
            || jobs
                .iter()
                .any(|j| slope * i64::from(j.duration) + shift != j.weight)
        {
            return None;
        }

        // Durations are monotone in rate order. The same moving
        // argument as in split applies with every job long. A lane
        // with k jobs has load in [k * shortest, (k + 1) * shortest)
        // for every k up to count, so its load identifies its size.
        let shortest = first.duration.min(last.duration);
        let count = (n / lanes) as u32;

        if count * first.duration.abs_diff(last.duration) >= shortest
            || i64::from(count) * (first.weight - last.weight).abs()
                >= first.weight.min(last.weight)
        {
            return None;
        }

        let mut prefix = [0; N + 1];
        let mut squares = prefix;

        for (i, j) in jobs.iter().enumerate() {
            let d = i64::from(j.duration);
            prefix[i + 1] = prefix[i] + d;
            squares[i + 1] = squares[i] + d * d;
        }
        Some(Self {
            count,
            shortest,
            slope,
            shift,
            prefix,
            squares,
            n,
        })
    }

    pub(super) fn bound(&self, at: usize, times: &[u32]) -> Option<i64> {
        let mut ranks = [0u8; N];
        let mut starts = 0;
        let mut penalty = 0;
        let q = times.len() as i64;
        let total = self.prefix[self.n];
        let mut old = 0;

        for &t in times {
            let count = self.count.checked_sub(t / self.shortest)? as usize;

            if count > self.n - at {
                return None;
            }

            let t = i64::from(t);
            starts += t * count as i64;
            old += t * t;

            // The first and last count jobs in the suffix enclose
            // every possible load increment for this lane.
            let a = self.prefix[at + count] - self.prefix[at];
            let b = total - self.prefix[self.n - count];
            let lo = q * (t + a.min(b)) - total;
            let hi = q * (t + a.max(b)) - total;
            penalty += lo.max(-hi).max(0).pow(2);

            for rank in &mut ranks[..count] {
                *rank += 1;
            }
        }

        // Pair the largest ranks with the shortest jobs if b is
        // positive, the longest if negative. This is rate order in
        // both cases. Dropping assignment constraints can only help.
        let mut i = at;

        for (k, &rank) in ranks[..self.count as usize].iter().enumerate().rev() {
            let j = i + usize::from(rank);
            starts += (self.prefix[j] - self.prefix[i]) * k as i64;
            i = j;
        }
        debug_assert_eq!(i, self.n);
        // Sum (q * load - total)^2 over the q lanes and rearrange.
        let squares = (q * total * total + penalty + q * q - 1) / (q * q);
        let added = squares - old - (self.squares[self.n] - self.squares[at]);
        Some(self.slope * added / 2 + self.shift * starts)
    }
}
