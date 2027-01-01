//! Once all remaining jobs have the same weight per tick, their cost
//! depends only on the sum of squared final loads. A lane can reach a
//! load only by adding a subset of the remaining durations.

use super::{N, Task};

const WORDS: usize = 128;
const RESIDUES: usize = 64 * WORDS;

pub(super) struct Residues([[u64; WORDS]; N + 1]);

impl Residues {
    pub(super) fn new(jobs: &[Task], step: u32) -> Self {
        let mut reachable = [[0; WORDS]; N + 1];
        reachable[jobs.len()][0] = 1;

        for (i, job) in jobs.iter().enumerate().rev() {
            let d = job.duration as usize;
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
        Self(reachable)
    }

    // Lower bound on the distance from a reachable sum to the two
    // adjacent targets upper-1 and upper. Look only one word each way.
    pub(super) fn distance(&self, at: usize, upper: u32) -> i64 {
        if upper == 0 {
            0
        } else {
            self.gap(at, upper - 1, 1)
        }
    }

    fn gap(&self, at: usize, low_target: u32, step: u32) -> i64 {
        let row = &self.0[at];
        let b = (low_target / step + 1) as usize % RESIDUES;
        let rem = low_target % step;
        let (k, r) = (b / 64, b % 64);
        let mut high = row[k] >> r;
        let mut low = row[(k + WORDS - 1) % WORDS] >> r;

        if r != 0 {
            high |= row[(k + 1) % WORDS] << (64 - r);
            low |= row[k] << (64 - r);
        }
        i64::from(
            (step - 1 - rem + high.trailing_zeros() * step).min(rem + low.leading_zeros() * step),
        )
    }
}

pub(super) struct Balance {
    pub(super) start: usize,
    step: u32,
    unit: u32,
    target: u32,
    minimum: i64,
    squares: [i64; N + 1],
    weight: i64,
    duration: i64,
    counts: Option<super::counts::Counts>,
    reachable: Residues,
}

impl Balance {
    pub(super) fn new(jobs: &[Task], count: usize) -> Option<Self> {
        let last = jobs.last()?;
        let duration = i64::from(last.duration);
        let weight = last.weight;
        let tied = jobs
            .iter()
            .rev()
            .take_while(|j| j.weight * duration == weight * i64::from(j.duration))
            .count();

        if count <= 1 || tied <= count {
            return None;
        }
        let start = jobs.len() - tied;
        let divisor = jobs[start..].iter().fold(0u32, |mut a, j| {
            let mut b = j.duration;

            while b != 0 {
                (a, b) = (b, a % b);
            }
            a
        });

        // The entire schedule can use the common divisor as its unit
        // only if earlier jobs also respect it. The suffix always can.
        let unit = if start == 0 { divisor } else { 1 };
        let step = divisor / unit;
        let total = jobs.iter().map(|j| j.duration / unit).sum::<u32>();
        let target = total / count as u32;
        let minimum = i64::from(target) * i64::from(total)
            + i64::from(total % count as u32) * i64::from(target + 1);

        let mut squares = [0; N + 1];

        for (i, j) in jobs.iter().enumerate().skip(start).rev() {
            squares[i] = squares[i + 1] + i64::from(j.duration / unit).pow(2);
        }
        Some(Self {
            start,
            step,
            unit,
            target,
            minimum,
            squares,
            weight: weight * i64::from(unit),
            duration: duration / i64::from(unit),
            counts: super::counts::Counts::new(jobs, start),
            reachable: Residues::new(&jobs[start..], divisor),
        })
    }

    pub(super) fn bound(&self, at: usize, times: &[u32]) -> i64 {
        // For total T and target u=floor(T/q), the excess above
        // balanced squares is exactly sum (load-u)*(load-u-1).
        // Each term is nonnegative, so relax the choice of subsets
        // independently. Include the current loads in original order.
        let mut squares = self.minimum;
        let mut old = self.squares[at];

        for &t in times {
            let t = t / self.unit;
            let gap = if t > self.target {
                i64::from(t - self.target - 1)
            } else {
                self.reachable
                    .gap(at - self.start, self.target - t, self.step)
            };
            squares += gap * (gap + 1);
            old += i64::from(t).pow(2);
        }
        if let Some(counts) = &self.counts
            && let Some(bound) = counts.squares(at, times)
        {
            squares = squares.max(bound);
        }
        let value = squares - old;
        (value.max(0) * self.weight + 2 * self.duration - 1) / (2 * self.duration)
    }
}
