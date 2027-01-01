//! Bound a suffix by letting each lane choose an arbitrary subset of
//! its jobs. Pay a rebate for every job taken. Adding one rebate per job
//! back to the sum of the independent minima gives a lower bound, since
//! a valid assignment claims each rebate exactly once.
//!
//! For one lane available at t the adjusted minimum satisfies
//!
//!   V_i(t) = min(V_{i+1}(t), w_i*t - rebate_i + V_{i+1}(t+d_i)).
//!
//! Each subset gives an affine, nondecreasing function of t. The
//! minimum is concave, so chords between sampled lower bounds remain
//! lower bounds. The table stores only integer points on a uniform grid.

use super::{LANES, N, Task};

pub(super) const INITIAL: usize = 512;
const BINS: usize = 2 * INITIAL;
const DENSE: usize = 8192;

pub(super) struct Prices {
    rows: [[i32; BINS]; N],
    sums: [i64; N],
    step: i64,
    scale: i64,
    refined: bool,
    drop_bits: u32,
}

impl Default for Prices {
    fn default() -> Self {
        Self {
            rows: [[0; BINS]; N],
            sums: [0; N],
            step: 0,
            scale: 0,
            refined: false,
            drop_bits: 0,
        }
    }
}

impl Prices {
    pub(super) fn prepare(&mut self, jobs: &[Task], count: usize, visits: usize) {
        if self.step == 0 {
            self.build(jobs, count);
        }

        if visits >= 4096 && !self.refined {
            self.refined = true;
            let total: usize = jobs.iter().map(|j| j.duration as usize).sum();
            let step = total.div_ceil(BINS * count);

            if step * BINS <= DENSE {
                self.step = step as i64;
                self.refine(jobs);
            }
        }
    }

    fn value(&self, i: usize, t: i64) -> i64 {
        let k = (t / self.step) as usize;

        if k >= BINS || i == N {
            return 0;
        }
        let a = i64::from(self.rows[i][k]);
        let b = i64::from(self.rows[i].get(k + 1).copied().unwrap_or(0));
        a + (b - a) * (t - k as i64 * self.step) / self.step
    }

    fn build(&mut self, jobs: &[Task], count: usize) {
        let mut length: usize = jobs.iter().map(|j| j.duration as usize).sum();
        let total = length as i64;
        self.step = length.div_ceil(INITIAL * count) as i64;
        self.scale = 2 * count as i64;
        // A lane at or beyond total/count can always decline all
        // jobs. Every scaled rebate is at most 2 * total * weight,
        // so taking a job there cannot help. This justifies returning
        // zero beyond the table. The same cap bounds all discounts.
        // Leave another bit of room for rounding down at each step.
        self.drop_bits = (jobs[0].left * 2 * total)
            .ilog2()
            .saturating_sub(i32::BITS - 3);

        let mut rebates = [0; N];

        // Start from the marginal cost of a lane carrying an equal
        // share of each job. With h(i,j)=min(d_i*w_j, d_j*w_i),
        // subtract the diagonal h(i,i)/2 from sum_j h(i,j)/count.
        // The global order splits the sum into a prefix and suffix.
        for (i, j) in jobs.iter().enumerate().rev() {
            let d = i64::from(j.duration);
            let sum = j.weight * length as i64 + d * (j.left - j.weight);
            rebates[i] = 2 * sum - count as i64 * d * j.weight;
            length -= j.duration as usize;
        }
        self.sample(jobs, &rebates);
        self.adjust(jobs, total, &mut rebates);
        self.sample(jobs, &rebates);
    }

    // On deeper searches compute each integer time once, then retain
    // only every step-th value. Advancing time in ascending order keeps
    // the two terms from the next row alive until both have been used.
    #[inline(never)]
    fn refine(&mut self, jobs: &[Task]) {
        let mut v = [0i32; DENSE];
        let mut end = 0;

        for (i, j) in jobs.iter().enumerate().skip(1).rev() {
            let d = j.duration as usize;
            let rate = self.scale * j.weight;
            let charge = self.sums[i] - self.sums.get(i + 1).copied().unwrap_or(0);
            end = end.max(((charge.max(0) + rate - 1) / rate) as usize);
            let limit = end.saturating_sub(d);

            for t in 0..limit {
                let pay = t as i64 * rate - charge;
                v[t] = v[t].min((pay >> self.drop_bits) as i32 + v[t + d]);
            }

            for (t, slot) in v[..end].iter_mut().enumerate().skip(limit) {
                let pay = t as i64 * rate - charge;
                *slot = (*slot).min((pay >> self.drop_bits) as i32);
            }

            for (dest, &x) in self.rows[i]
                .iter_mut()
                .zip(v.iter().step_by(self.step as usize))
            {
                *dest = x;
            }
        }
    }

    fn sample(&mut self, jobs: &[Task], rebates: &[i64; N]) {
        let mut sum = 0;
        let mut end = 0;

        for (i, job) in jobs.iter().enumerate().skip(1).rev() {
            sum += rebates[i];
            self.sums[i] = sum;
            let d = i64::from(job.duration);

            let rate = job.weight * self.scale * self.step;
            end = end.max(((rebates[i].max(0) + rate - 1) / rate) as usize);
            self.rows[i][end..].fill(0);

            for k in 0..end {
                let t = k as i64 * self.step;
                let charge = (t * job.weight * self.scale - rebates[i]) >> self.drop_bits;
                let take = charge + self.value(i + 1, t + d);
                let skip = if i + 1 < jobs.len() {
                    i64::from(self.rows[i + 1][k])
                } else {
                    0
                };
                self.rows[i][k] = skip.min(take) as i32;
            }
        }
    }

    // One forward pass estimates how much it costs a lane to take
    // each job instead of skipping it. Keep one partial assignment per
    // bin for this estimate only. A damped correction avoids switching
    // all nearly tied choices at once. Any capped prices are valid
    // because sample() recomputes every lower bound from scratch.
    fn adjust(&self, jobs: &[Task], total: i64, rebates: &mut [i64; N]) {
        let mut partial = [(0i64, i64::MAX); INITIAL];
        partial[0] = (0, 0);

        let mut reached = 0;

        for (i, job) in jobs.iter().enumerate() {
            let width = ((reached / self.step) as usize + 1).min(INITIAL);
            let d = i64::from(job.duration);
            let rate = job.weight * self.scale;
            let tail = |t| self.value(i + 1, t) << self.drop_bits;
            let mut skip = i64::MAX;
            let mut take = i64::MAX;

            for &(t, cost) in &partial[..width] {
                if cost != i64::MAX {
                    skip = skip.min(cost + tail(t));
                    take = take.min(cost + t * rate - rebates[i] + tail(t + d));
                }
            }
            rebates[i] = (rebates[i] + (take - skip) * 3 / 4).clamp(0, 2 * total * job.weight);

            reached += d;

            for k in (0..width).rev() {
                let (t, cost) = partial[k];

                if cost == i64::MAX {
                    continue;
                }

                let index = ((t + d) / self.step) as usize;

                if index >= INITIAL {
                    continue;
                }

                let next = cost + t * rate - rebates[i];
                let (old, prior) = partial[index];

                if prior == i64::MAX || next + tail(t + d) < prior + tail(old) {
                    partial[index] = (t + d, next);
                }
            }
        }
    }

    // Enforce exactly one copy of this job. Every child shares the
    // same suffix minima except for the lane receiving the job.
    pub(super) fn branch(&self, at: usize, job: Task, free: &[u32], lower: &mut [i64; LANES]) {
        let mut common = self.sums[at + 1];

        for (k, &time) in free.iter().enumerate() {
            let t = i64::from(time);
            let before = self.value(at + 1, t);
            let after = self.value(at + 1, t + i64::from(job.duration));
            common += before << self.drop_bits;
            lower[k] = self.scale * job.weight * t + ((after - before) << self.drop_bits);
        }

        for bound in &mut lower[..free.len()] {
            *bound = ((common + *bound).max(0) + self.scale - 1) / self.scale;
        }
    }
}
