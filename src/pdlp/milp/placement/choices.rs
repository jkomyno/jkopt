//! Use resource prices to restrict exact assignment to the jobs
//! with the smallest price differences. The prices need only be
//! nonnegative. They affect how many jobs we can discard, never
//! which bounds are valid.

use super::{Change, LIMIT, RESOURCES, SCALE};

pub(super) const SIZE: usize = 20;

#[derive(Clone, Copy, Default)]
pub(super) struct Choice {
    job: usize,
    penalty: i64,
}

struct Search<'a> {
    jobs: &'a [Change],
    choices: &'a [Choice],
    prices: &'a [i64],
    spare: [i32; RESOURCES],
    best: i64,
    mask: Option<u32>,
    left: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    fn visit(&mut self, pos: usize, delta: i64, mask: u32) -> Option<()> {
        if delta >= self.best || self.mask.is_some() && self.best < SCALE {
            return Some(());
        }
        let Some(&choice) = self.choices.get(pos) else {
            // Gap above the common box minimum in units of 1/SCALE.
            // There are at most 256 capacities, each below 2^22
            // with prices <= 2^32, and at most 20 penalties < 2^41.
            let gap = self
                .prices
                .iter()
                .zip(&self.spare)
                .fold(delta, |sum, (&p, &v)| sum + p * i64::from(v));
            if gap < self.best {
                self.best = gap;
                self.mask = Some(mask);
            }
            return Some(());
        };
        let job = self.jobs[choice.job];
        self.left = self.left.checked_sub(1)?;
        if self.left.is_multiple_of(256) && (self.stop)() {
            return None;
        }

        for (end, extra, bit) in [(job.release, 0, 0), (job.take, choice.penalty, 1 << pos)] {
            let row = usize::from(end.row);
            let weight = i32::from(end.weight);
            if self.spare[row] >= weight {
                self.spare[row] -= weight;
                self.visit(pos + 1, delta + extra, mask | bit)?;
                self.spare[row] += weight;
            }
        }
        Some(())
    }
}

// Add the load prices to each alternative. For any assignment,
// cost minus the minimum priced cost (net of priced capacity)
// equals the sum of its penalties and the value of unused room.
// A solution changing an omitted job pays at least the first
// excluded penalty. Improving an integer cost saves at least SCALE.
pub(super) fn restricted(
    size: usize,
    jobs: &mut [Change],
    slack: &mut [i32],
    prices: &[i64],
    order: &mut [Choice],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    for (j, job) in jobs.iter_mut().enumerate() {
        let extra = prices[usize::from(job.take.row)] * i64::from(job.take.weight)
            - prices[usize::from(job.release.row)] * i64::from(job.release.weight)
            - SCALE * i64::from(job.saving);
        if extra < 0 {
            job.flip(slack);
        }
        order[j] = Choice {
            job: j,
            penalty: extra.abs(),
        };
    }
    let mut best = i64::MAX;
    let active = if order.len() > size {
        let (left, next, _) = order.select_nth_unstable_by_key(size, |v| v.penalty);
        best = next.penalty + SCALE;
        left
    } else {
        order
    };
    let mut search = Search {
        jobs,
        choices: active,
        prices,
        spare: [0; RESOURCES],
        best,
        mask: None,
        left: 1 << 16,
        stop,
    };
    search.spare[..slack.len()].copy_from_slice(slack);
    for pick in active.iter() {
        let end = jobs[pick.job].release;
        search.spare[usize::from(end.row)] += i32::from(end.weight);
    }
    if search.spare[..slack.len()].iter().any(|&v| v < 0) {
        return None;
    }
    search.visit(0, 0, 0)?;
    let mask = search.mask?;
    for (j, choice) in active.iter().enumerate() {
        if mask >> j & 1 != 0 {
            jobs[choice.job].flip(slack);
        }
    }
    Some(())
}

pub(super) fn solve(
    jobs: &mut [Change],
    slack: &mut [i32],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let mut prices = [0_i64; RESOURCES];
    let prices = &mut prices[..slack.len()];
    if jobs.len() <= SIZE {
        let mut order = [Choice::default(); SIZE];
        return restricted(SIZE, jobs, slack, prices, &mut order[..jobs.len()], stop);
    }

    // Smooth the choice between two endpoints to estimate how much
    // extra load each site would take at the current prices. Reduce
    // the smoothing as the prices settle. All arithmetic after the
    // prices have been proposed is independent of these estimates.
    let mut order = vec![Choice::default(); jobs.len()];
    let mut width = jobs.iter().map(|j| f64::from(j.saving.abs())).sum::<f64>() / jobs.len() as f64;
    width = width.max(1.);
    for pass in 0..24 {
        if stop() {
            return None;
        }
        let mut excess = [0.; RESOURCES];
        let mut slope = [0.; RESOURCES];
        for (v, &room) in excess.iter_mut().zip(&*slack) {
            *v = -f64::from(room);
        }
        let inv = 1. / (width * SCALE as f64);
        for job in &*jobs {
            let (i, k) = (usize::from(job.release.row), usize::from(job.take.row));
            let (a, b) = (f64::from(job.release.weight), f64::from(job.take.weight));
            let benefit =
                f64::from(job.saving) * SCALE as f64 + prices[i] as f64 * a - prices[k] as f64 * b;
            let share = 1. / (1. + (-benefit * inv).exp());
            excess[i] -= a * share;
            excess[k] += b * share;
            let weight = share * (1. - share) + 0.003;
            slope[i] += a * a * weight;
            slope[k] += b * b * weight;
        }
        for (i, p) in prices.iter_mut().enumerate() {
            let step = 0.85 * excess[i] / slope[i].max(1.) / inv;
            *p = (*p as f64 + step).round().clamp(0., LIMIT as f64) as i64;
        }
        if pass % 2 == 1 {
            if restricted(SIZE, jobs, slack, prices, &mut order, stop).is_some() {
                return Some(());
            }
            width = (0.6 * width).max(0.01);
        }
    }
    None
}
