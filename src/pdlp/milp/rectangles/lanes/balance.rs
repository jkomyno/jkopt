//! If every weight has the same ratio to its duration, the cost
//! depends only on the sum of squared final loads. Keep a window of
//! loads that could improve the incumbent. A lane can reach a load
//! only by adding a subset of the remaining durations.

use super::{N, Task};

const WORDS: usize = 128;
const RESIDUES: usize = 64 * WORDS;

pub(super) struct Balance {
    step: u32,
    reachable: [[u64; WORDS]; N + 1],
    low: u32,
    high: u32,
    total: i64,
    squares: i64,
    other: i64,
    first: Task,
}

impl Balance {
    pub(super) fn new(jobs: &[Task], count: usize) -> Self {
        // Count attainable ticks in units of the common divisor. An
        // incumbent optimal on this lattice can close the whole tree.
        let step = jobs.iter().fold(0u32, |mut a, j| {
            let mut b = j.duration;

            while b != 0 {
                (a, b) = (b, a % b);
            }
            a
        });

        let mut reachable = [[0; WORDS]; N + 1];
        reachable[jobs.len()][0] = 1;
        let mut total = 0;
        let mut squares = 0;

        for (i, job) in jobs.iter().enumerate().rev() {
            let d = job.duration as usize;
            total += d as i64;
            squares += (d * d) as i64;
            let scaled = d / step as usize;
            let (words, bits) = (scaled / 64, scaled % 64);

            // A cyclic shift gives all reachable subset sums modulo
            // RESIDUES. Aliasing can only admit extra loads.
            for k in 0..WORDS {
                let v = reachable[i + 1][k];
                reachable[i][k] |= v;
                reachable[i][(k + words) % WORDS] |= v << bits;

                if bits != 0 {
                    reachable[i][(k + words + 1) % WORDS] |= v >> (64 - bits);
                }
            }
        }
        Self {
            step,
            reachable,
            low: 0,
            high: u32::MAX,
            total,
            squares,
            other: count as i64 - 1,
            first: jobs[0],
        }
    }

    pub(super) fn update(&mut self, cost: i64) {
        // Fix one final load x and balance all remaining ticks across
        // the other lanes. This discrete convex lower bound has its
        // minimum at floor(total / count). Only strict gains matter.
        let improves = |x: i64| {
            let x = x * i64::from(self.step);
            let rest = (self.total - x) / i64::from(self.step);
            let avg = rest / self.other;
            let sq = x * x
                + (rest * avg + (rest % self.other) * (avg + 1)) * i64::from(self.step).pow(2);
            (sq - self.squares) * self.first.weight < cost * 2 * i64::from(self.first.duration)
        };

        let center = self.total / i64::from(self.step) / (self.other + 1);

        if !improves(center) {
            self.low = 1;
            self.high = 0;
            return;
        }

        let (mut lo, mut hi) = (0, center);

        while lo < hi {
            let mid = (lo + hi) / 2;

            if improves(mid) {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        self.low = lo as u32 * self.step;
        (lo, hi) = (center, self.total / i64::from(self.step));

        while lo < hi {
            let mid = (lo + hi + 1) / 2;

            if improves(mid) {
                lo = mid;
            } else {
                hi = mid - 1;
            }
        }
        self.high = lo as u32 * self.step;
    }

    pub(super) fn fits(&self, end: u32) -> bool {
        self.low <= self.high && end <= self.high
    }

    pub(super) fn possible(&self, at: usize, times: &[u32]) -> bool {
        if times[times.len() - 1] > self.high || self.low > self.high {
            return false;
        }
        let high = self.high / self.step;
        let low = self.low / self.step;
        let width = (high - low) as usize;

        if width >= 64 {
            return true;
        }

        // Test a narrow window in at most two words. Times are sorted.
        let row = &self.reachable[at];
        let keep = u64::MAX >> (63 - width);

        for &t in times {
            if t >= self.low {
                break;
            }
            let delta = (low - t / self.step) as usize % RESIDUES;
            let (j, bits) = (delta / 64, delta % 64);

            if row[j] >> bits & keep != 0 {
                continue;
            }

            if bits + width < 64 || row[(j + 1) % WORDS] << (64 - bits) & keep == 0 {
                return false;
            }
        }
        true
    }
}
