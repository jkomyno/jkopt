//! Use resource prices to restrict exact assignment to the jobs
//! with the smallest price differences. The prices need only be
//! nonnegative. They affect how many jobs we can discard, never
//! which bounds are valid.

use super::{Change, Extra, LIMIT, RESOURCES, SCALE};

pub(super) const SIZE: usize = 20;
const WIDTH: usize = u32::BITS as usize;

#[derive(Clone, Copy)]
struct Choice {
    job: usize,
    penalty: i64,
}

// Extra cost for moving this job after pricing the capacity it
// consumes and crediting the capacity it releases. Each resource
// occurs at most once in a column, so the magnitude is below 2^48.
fn difference(job: Change, extra: &[Extra], prices: &[i64]) -> i64 {
    let rent = |load: super::Load| prices[usize::from(load.row)] * i64::from(load.weight);
    let mut cost = rent(job.take) - rent(job.release) - SCALE * i64::from(job.saving);

    for (load, take) in job.others(extra) {
        cost += if take { rent(load) } else { -rent(load) };
    }
    cost
}

// In a feasible assignment a move taking w can use at most
// min(w, slack) units of free room. For each resource, the sum of
// the remaining positive demands is at most the released load.
// Charge for these demands and credit every release at full price.
// A strict improvement needs at least SCALE unmatched savings.
fn covers(jobs: &[Change], slack: &[i32], extra: &[Extra], prices: &[i64]) -> bool {
    let mut unmatched = 0;

    for job in jobs {
        let mut cost = difference(*job, extra, prices);

        for load in job.loads(true, extra) {
            let i = usize::from(load.row);
            cost -= prices[i] * i64::from(slack[i].min(i32::from(load.weight)));
        }
        unmatched += (-cost).max(0);

        if unmatched >= SCALE {
            return false;
        }
    }
    true
}

struct Search<'a> {
    extra: &'a [Extra],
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
            // with prices <= 2^32, and at most 32 penalties < 2^48.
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

        for (take, cost, bit) in [(false, 0, 0), (true, choice.penalty, 1 << pos)] {
            if job
                .loads(take, self.extra)
                .all(|load| self.spare[usize::from(load.row)] >= i32::from(load.weight))
            {
                for load in job.loads(take, self.extra) {
                    self.spare[usize::from(load.row)] -= i32::from(load.weight);
                }
                self.visit(pos + 1, delta + cost, mask | bit)?;

                for load in job.loads(take, self.extra) {
                    self.spare[usize::from(load.row)] += i32::from(load.weight);
                }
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
    extra: &[Extra],
    prices: &[i64],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    // Select in batches so every job sees the cutoff from the last
    // batch, without allocating space proportional to all jobs.
    let mut order = [Choice { job: 0, penalty: 0 }; 2 * WIDTH];
    let n = jobs.len();
    let mut count = 0;
    let mut cutoff = i64::MAX;

    for (j, job) in jobs.iter_mut().enumerate() {
        let cost = difference(*job, extra, prices);

        if cost < 0 {
            job.flip(slack, extra);
        }
        let penalty = cost.abs();

        if penalty < cutoff {
            order[count] = Choice { job: j, penalty };
            count += 1;
        }

        if count == order.len() || (j + 1 == n && count > size) {
            let (_, next, _) = order[..count].select_nth_unstable_by_key(size, |v| v.penalty);
            cutoff = next.penalty;
            count = size;
        }
    }

    let best = cutoff.saturating_add(SCALE);
    let active = &order[..count];

    if slack.iter().all(|&s| s >= 0) {
        let gap: i64 = prices
            .iter()
            .zip(&*slack)
            .map(|(&p, &s)| p * i64::from(s))
            .sum();

        if gap < SCALE || (gap >= best && covers(jobs, slack, extra, prices)) {
            return Some(());
        }
    }

    let mut search = Search {
        extra,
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
        for end in jobs[pick.job].loads(false, extra) {
            search.spare[usize::from(end.row)] += i32::from(end.weight);
        }
    }

    if search.spare[..slack.len()].iter().any(|&v| v < 0) {
        return None;
    }
    search.visit(0, 0, 0)?;
    let mask = search.mask?;

    for (j, choice) in active.iter().enumerate() {
        if mask >> j & 1 != 0 {
            jobs[choice.job].flip(slack, extra);
        }
    }
    Some(())
}

// Smooth step with the same value and slope as 1/(1+exp(z))
// at a tie. The two weights swap under reversal. Three squarings
// per side give a bounded proposal without a transcendental call.
fn share(z: f64) -> f64 {
    let z = z.clamp(-16., 16.);
    let take = (16. - z).powi(8);
    let stay = (16. + z).powi(8);
    take / (take + stay)
}

pub(super) fn solve(
    jobs: &mut [Change],
    slack: &mut [i32],
    extra: &[Extra],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let mut prices = [0_i64; RESOURCES];
    let prices = &mut prices[..slack.len()];

    if jobs.len() <= SIZE {
        return restricted(SIZE, jobs, slack, extra, prices, stop);
    }

    // Smooth the choice between two endpoints to estimate how much
    // extra load each site would take at the current prices. Reduce
    // the smoothing as the prices settle. All arithmetic after the
    // prices have been proposed is independent of these estimates.
    let mut width = jobs.iter().map(|j| f64::from(j.saving.abs())).sum::<f64>() / jobs.len() as f64;
    width = width.max(1.);

    for pass in 0..32 {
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
            let cost = difference(*job, extra, prices);
            let share = share(cost as f64 * inv);
            // Keep a positive slope even for a saturated choice.
            // This limits oscillations on lightly used resources.
            let weight = share * (1. - share) + 0.01;
            let mut add = |load: super::Load, take| {
                let i = usize::from(load.row);
                let a = f64::from(load.weight);
                excess[i] += if take { a * share } else { -a * share };
                slope[i] += a * a * weight;
            };
            add(job.release, false);
            add(job.take, true);

            for (load, take) in job.others(extra) {
                add(load, take);
            }
        }

        for (i, p) in prices.iter_mut().enumerate() {
            let step = 0.9 * excess[i] / slope[i].max(1.) / inv;
            *p = (*p as f64 + step).round().clamp(0., LIMIT as f64) as i64;
        }

        if pass % 2 == 1 {
            // Once the prices have settled, several nearly tied
            // moves can still block a proof. Use the rest of the
            // mask for these, keeping the same search budget.
            let size = if pass < 16 { SIZE } else { WIDTH };

            if restricted(size, jobs, slack, extra, prices, stop).is_some() {
                return Some(());
            }

            width = (0.6 * width).max(0.01);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn smoothed_shares_reverse_and_decrease() {
        assert_eq!(share(0.), 0.5);
        let mut last = 1.;

        for k in -400..=400 {
            let z = f64::from(k) / 16.;
            let s = share(z);
            assert!((0. ..=last).contains(&s));
            assert!((s + share(-z) - 1.).abs() <= f64::EPSILON);
            last = s;
        }
        assert_eq!(last, 0.);
    }
}
