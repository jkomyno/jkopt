//! Write each weight as a * duration plus a common premium, a
//! common discount, or zero adjustment. Rate order puts premiums at
//! the front (shortest first), discounts at the back (longest first).
//! Bound the former forward and the latter backward.

use super::{LANES, N, Task, Times, balance::Residues};

pub(super) struct Residual {
    sums: Residues,
    slope: i64,
    premium: i64,
    center: u32,
    front: usize,
    base: [i64; N + 1],
    discount: [i64; N + 1],
}

impl Residual {
    pub(super) fn new(jobs: &[Task], count: usize) -> Option<Self> {
        let q = count as i64;
        let total = jobs.iter().map(|j| i64::from(j.duration)).sum::<i64>();
        let slope = (jobs[0].left + total / 2) / total;
        let change = |j: &Task| j.weight - slope * i64::from(j.duration);
        let premium = change(&jobs[0]);
        let reduction = -change(jobs.last()?);

        if slope <= 0
            || premium <= 0
            || reduction <= 0
            || jobs
                .iter()
                .any(|j| ![-reduction, 0, premium].contains(&change(j)))
        {
            return None;
        }

        let front = jobs.iter().take_while(|j| change(j) > 0).count();
        let center = total / q;
        let extra = total % q;
        let mut base = [0; N + 1];
        let mut discount = [0; N + 1];

        // Start with the most balanced final loads. A job with a
        // discount h contributes h*(duration + work after it - load).
        // Reversing time gives ordinary start times with availability
        // -load. Shift all by center+1 so those releases are 0 or 1.
        let mut back = [1u32; LANES];
        back[..extra as usize].fill(0);
        base[jobs.len()] = slope * (total * center + extra * (center + 1));

        for (i, j) in jobs.iter().enumerate().rev() {
            base[i] = base[i + 1] - slope * i64::from(j.duration).pow(2);
            discount[i] = discount[i + 1];

            if change(j) < 0 {
                discount[i] += reduction;

                if discount[i] >= slope {
                    return None;
                }

                back[0] += j.duration;
                base[i] += 2 * reduction * (i64::from(back[0]) - center - 1);
                back[..count].sort_unstable();
            }
        }
        Some(Self {
            sums: Residues::new(jobs, 1),
            slope,
            premium,
            center: center as u32,
            front,
            base,
            discount,
        })
    }

    pub(super) fn bound(&self, at: usize, mut times: Times, count: usize, jobs: &[Task]) -> i64 {
        let mut twice = self.base[at];
        // Move one tick from a final load x to y with x>=y+2.
        // The quadratic cost falls by slope*(x-y-1). The reversed
        // schedule's cost can rise by at most the total discount.
        // Thus balancing minimizes the relaxation. We can still
        // charge (slope-discount) times the excess half sum of squares.
        // For each load its share of the excess in the sum of squares
        // is (load-center)*(load-center-1), linear terms canceling.
        let high = self.center + 1;

        for &t in &times[..count] {
            let d = if t > high {
                i64::from(t - high)
            } else {
                self.sums.distance(at, high - t)
            };

            twice +=
                (self.slope - self.discount[at]) * d * (d + 1) - self.slope * i64::from(t).pow(2);
        }

        // Minimize unweighted starts independently for each end.
        // The earliest available lane can take a longest queue (swap
        // entire queues). Its first job delays the most successors,
        // so a shortest job can go there. Repeat with the new releases.
        for j in &jobs[at..self.front.max(at)] {
            twice += 2 * self.premium * i64::from(times[0]);
            times[0] += j.duration;
            let mut k = 0;

            while k + 1 < count && times[k] > times[k + 1] {
                times.swap(k, k + 1);
                k += 1;
            }
        }
        (twice + 1).div_euclid(2)
    }
}
