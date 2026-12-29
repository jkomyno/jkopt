//! Least time needed to produce each quantity with bounded lots.
//! In any schedule every active batch except the last must pay a
//! changeover. Charge the cheapest possible successor, and allow a
//! single batch across the two product classes to finish for free.

use super::Batch;

const LAST: u16 = 1 << 15;

pub(super) struct Profile {
    // Paid in full, or with one final changeover waived.
    time: Vec<[f64; 2]>,
    jobs: Vec<usize>,
    take: Vec<[u16; 2]>,
}

impl Profile {
    pub fn new(limit: usize) -> Self {
        let mut time = vec![[f64::INFINITY; 2]; limit + 1];
        time[0][0] = 0.;
        Self {
            time,
            jobs: Vec::new(),
            take: Vec::new(),
        }
    }

    pub fn add(&mut self, i: usize, job: &Batch, cap: f64, change: f64) {
        let n = self.time.len();
        self.jobs.push(i);
        let start = self.take.len();
        self.take.resize(start + n, [0; 2]);

        // Descending quantities keep every source in the previous layer.
        for total in (1..n).rev() {
            for q in 1..=total.min(cap as usize) {
                let [paid, free] = self.time[total - q];

                if paid.is_infinite() && free.is_infinite() {
                    continue;
                }

                let duration = (q as f64 * job.time).next_down();
                let full = (duration + change).next_down();
                let alternatives = [paid + full, free + full, paid + duration];

                for (k, cost) in alternatives.into_iter().enumerate() {
                    let state = k.min(1);

                    if cost.is_finite() && cost.next_down() < self.time[total][state] {
                        self.time[total][state] = cost.next_down();
                        self.take[start + total][state] = q as u16 | if k == 2 { LAST } else { 0 };
                    }
                }
            }
        }
    }

    fn trace(
        &self,
        mut total: usize,
        waived: bool,
        runs: &mut Vec<(usize, u32)>,
        last: &mut Option<usize>,
    ) -> Option<()> {
        let mut state = usize::from(waived);

        for (i, &j) in self.jobs.iter().enumerate().rev() {
            let code = self.take[i * self.time.len() + total][state];

            if code != 0 {
                if code & LAST != 0 {
                    *last = Some(runs.len());
                    state = 0;
                }
                let count = code & !LAST;
                runs.push((j, u32::from(count)));
                total -= usize::from(count);
            }
        }

        (total == 0 && state == 0).then_some(())
    }
}

pub(super) struct Pair(pub Profile, pub Profile);

impl Pair {
    fn best(&self, a: usize, b: usize) -> (f64, bool) {
        let [paid_a, free_a] = self.0.time[a];
        let [paid_b, free_b] = self.1.time[b];
        let first = free_a + paid_b;
        let second = paid_a + free_b;
        (first.min(second).next_down(), first < second)
    }

    pub fn tighten(&self, horizon: f64, totals: &mut Vec<usize>) {
        for (q, total) in totals.iter_mut().enumerate() {
            if q > 0 && self.best(q, 0).0 > horizon {
                totals.truncate(q);
                break;
            }

            while *total > q && self.best(q, *total - q).0 > horizon {
                *total -= 1;
            }
        }
    }

    pub fn schedule(&self, a: usize, b: usize, runs: &mut Vec<(usize, u32)>) -> Option<()> {
        if a + b == 0 {
            return Some(());
        }
        let first = self.best(a, b).1;
        let mut last = None;
        self.0.trace(a, first, runs, &mut last)?;
        self.1.trace(b, !first, runs, &mut last)?;
        let end = runs.len().checked_sub(1)?;
        runs.swap(last?, end);
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounded_profiles_charge_all_but_one_changeover() {
        let mut seed = 893019_u64;
        let mut sample = |n: u32| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as u32 % n
        };

        for _ in 0..192 {
            let time = [(); 4].map(|_| 1 + sample(5));
            let change = [(); 4].map(|_| sample(7));
            let cap = [(); 4].map(|_| sample(4));
            let mut profiles = Pair(Profile::new(6), Profile::new(6));

            for i in 0..4 {
                let batch = Batch {
                    start: 0,
                    active: 0,
                    units: i,
                    deadline: 60.,
                    time: f64::from(time[i]),
                };

                let class = if i < 2 {
                    &mut profiles.0
                } else {
                    &mut profiles.1
                };
                class.add(i, &batch, f64::from(cap[i]), f64::from(change[i]));
            }

            let mut best = [[u32::MAX; 7]; 7];
            best[0][0] = 0;

            for k in 0..256 {
                let q = [0, 1, 2, 3].map(|i| (k >> (2 * i)) & 3u32);

                if (0..4).any(|i| q[i] > cap[i]) {
                    continue;
                }

                let a = (q[0] + q[1]) as usize;
                let b = (q[2] + q[3]) as usize;

                for last in 0..4 {
                    if q[last] == 0 {
                        continue;
                    }

                    let occupied = (0..4)
                        .filter(|&i| q[i] > 0)
                        .map(|i| q[i] * time[i] + if i == last { 0 } else { change[i] })
                        .sum();
                    best[a][b] = best[a][b].min(occupied);
                }
            }

            for (a, row) in best.iter().enumerate() {
                for (b, &value) in row.iter().enumerate() {
                    if a + b == 0 {
                        continue;
                    }
                    let lower = profiles.best(a, b).0;

                    if value == u32::MAX {
                        assert!(lower > 100.);
                        continue;
                    }
                    assert!(lower <= f64::from(value) && f64::from(value) - lower < 1e-10);
                    let mut runs = Vec::new();
                    profiles.schedule(a, b, &mut runs).unwrap();

                    let mut count = [0; 2];
                    let mut occupied = 0;

                    for (k, &(i, q)) in runs.iter().enumerate() {
                        assert!(q > 0 && q <= cap[i]);
                        count[i / 2] += q as usize;
                        occupied += q * time[i];

                        if k + 1 < runs.len() {
                            occupied += change[i];
                        }
                    }
                    assert_eq!(count, [a, b]);
                    assert_eq!(occupied, value);
                }
            }
        }
    }
}
