//! Try to fill the first period with unused capacity. When the total
//! demand fills the horizon, every period must be tight. Otherwise
//! allow idle space up to the remaining area. A miss proves nothing.

use super::{super::TRIES, Job};

struct Sweep<'a> {
    jobs: &'a [Job],
    order: [usize; 64],
    start: [u64; 256],
    expired: [u64; 257],
    room: [i64; 256],
    periods: usize,
    left: usize,
    first: u32,
}

impl Sweep<'_> {
    // When the residual fits one word, check whether a subset of
    // starts could fill this period without exhausting all slack.
    fn possible(&self, mut active: u64, need: i64, slack: i64) -> bool {
        if need >= 64 || slack >= need {
            return true;
        }
        let mut bits = 1u64;
        while active != 0 {
            let i = active.trailing_zeros() as usize;
            active &= active - 1;
            let w = self.jobs[self.order[i]].weight;
            if w <= need {
                bits |= bits << w;
            }
        }
        // Keep only bits for demand in [need - slack, need].
        (bits << (63 - need)) >> (63 - slack) != 0
    }

    fn visit(
        &mut self,
        mut t: usize,
        open: u64,
        mut starts: u64,
        mut slack: i64,
        x: &mut [f64],
        stop: &impl Fn() -> bool,
    ) -> bool {
        if open == 0 {
            return true;
        }
        while self.left > 0 {
            if stop() {
                self.left = 0;
                return false;
            }
            self.left -= 1;
            while t < self.periods && self.room[t] == 0 {
                t += 1;
                starts = u64::MAX;
            }
            if t == self.periods || open & self.expired[t] != 0 {
                return false;
            }
            starts &= open & self.start[t];
            let need = self.room[t];
            if open & self.expired[t + 1] & !starts != 0 || !self.possible(starts, need, slack) {
                return false;
            }

            // Try each subset once. The shortest placement for a given
            // start consumes no more capacity than a longer one.
            while starts != 0 && self.left > 0 {
                let next = starts.rotate_right(self.first).trailing_zeros();
                let i = ((next + self.first) % 64) as usize;
                starts ^= 1 << i;
                let job = &self.jobs[self.order[i]];
                if job.weight > need {
                    continue;
                }
                let k = job.choices.partition_point(|(_, r)| r.start < t);
                let (j, span) = &job.choices[k];
                if self.room[span.clone()].iter().any(|&v| v < job.weight) {
                    continue;
                }
                for v in &mut self.room[span.clone()] {
                    *v -= job.weight;
                }
                if self.visit(t, open ^ (1 << i), starts, slack, x, stop) {
                    x[*j] = 1.;
                    return true;
                }
                for v in &mut self.room[span.clone()] {
                    *v += job.weight;
                }
            }
            // Skip a plateau as one event. Jobs with restricted starts
            // might need an interior start, so retain the main fallback.
            while t < self.periods && self.room[t] == need {
                slack -= need;
                if slack < 0 {
                    return false;
                }
                t += 1;
            }
            starts = u64::MAX;
        }
        false
    }
}

pub(super) fn fill(
    jobs: &[Job],
    fixed: &[i64],
    target: i64,
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> bool {
    let mut tab = Sweep {
        jobs,
        order: std::array::from_fn(|i| i),
        room: [0; 256],
        periods: fixed.len(),
        start: [0; 256],
        expired: [0; 257],
        left: 0,
        first: 0,
    };
    for (&v, c) in fixed.iter().zip(&mut tab.room) {
        if v > target {
            return false;
        }
        *c = target - v;
    }
    let mut slack = tab.room[..fixed.len()].iter().sum::<i64>();
    tab.order[..jobs.len()]
        .sort_unstable_by_key(|&i| (jobs[i].choices.len(), std::cmp::Reverse(jobs[i].weight)));
    for (i, &j) in tab.order[..jobs.len()].iter().enumerate() {
        let job = &jobs[j];
        tab.expired[job.choices.last().unwrap().1.start + 1] |= 1 << i;
        let mut shortest = fixed.len();
        for (_, r) in &job.choices {
            tab.start[r.start] |= 1 << i;
            shortest = shortest.min(r.len());
        }
        slack -= job.weight * shortest as i64;
    }
    if slack < 0 {
        return false;
    }
    for i in 1..=fixed.len() {
        tab.expired[i] |= tab.expired[i - 1];
    }
    let open = u64::MAX >> (64 - jobs.len());
    let rounds = if slack > 0 { jobs.len().min(16) } else { 1 };
    for turn in 0..rounds {
        tab.first = turn as u32;
        tab.left = TRIES / rounds;
        if tab.visit(0, open, u64::MAX, slack, x, stop) {
            return true;
        }
        if tab.left > 0 || stop() {
            break;
        }
    }
    false
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_fills_include_the_last_period_and_sixty_fourth_job() {
        let jobs: Vec<_> = (0..64)
            .map(|k| Job {
                weight: 1023,
                choices: vec![(k, 255..256)],
            })
            .collect();
        let target = 1023 * 64;
        let mut fixed = [target; 256];
        fixed[255] = 0;
        let mut x = [0.; 64];
        assert!(!fill(&jobs, &fixed, target, &mut x, &|| true));
        assert_eq!(x, [0.; 64]);
        assert!(fill(&jobs, &fixed, target, &mut x, &|| false));
        assert_eq!(x, [1.; 64]);
    }

    #[test]
    fn slack_can_pay_for_an_idle_period() {
        let jobs = [Job {
            weight: 4,
            choices: vec![(0, 1..2)],
        }];
        let mut x = [0.];
        assert!(!fill(&jobs, &[1, 0], 3, &mut x, &|| false));
        assert_eq!(x, [0.]);
        assert!(fill(&jobs, &[1, 0], 4, &mut x, &|| false));
        assert_eq!(x, [1.]);
    }

    #[test]
    fn incomplete_search_cannot_leave_assignments_behind() {
        let jobs = [
            Job {
                weight: 5,
                choices: vec![(0, 0..2)],
            },
            Job {
                weight: 4,
                choices: vec![(1, 0..2), (2, 2..4)],
            },
        ];
        let mut x = [0.; 3];
        let calls = std::cell::Cell::new(0);
        let stop = || {
            calls.set(calls.get() + 1);
            calls.get() > 1
        };
        assert!(!fill(&jobs, &[0; 4], 5, &mut x, &stop));
        assert_eq!(x, [0.; 3]);
        assert!(fill(&jobs, &[0; 4], 5, &mut x, &|| false));
        assert_eq!(x, [1., 0., 1.]);
    }

    #[test]
    fn every_reported_plan_respects_the_enumerated_minimum() {
        let mut next = crate::pdlp::milp::random_index(853499);
        for case in 0..256 {
            let n = 3 + next(9);
            let fixed: Vec<_> = (0..n).map(|_| next(32) as i64).collect();
            let scale = [1, 7, 3276][case % 3];
            let jobs: Vec<_> = (0..5)
                .map(|i| {
                    let mut choices = Vec::new();
                    for k in 0..3 {
                        let t = next(n);
                        choices.push((i * 3 + k, t..t + 1 + next(n - t)));
                    }
                    choices.sort_unstable_by_key(|(_, r)| (r.start, r.end));
                    Job {
                        weight: scale * (next(20) as i64 + 1),
                        choices,
                    }
                })
                .collect();
            let peak = |plan: &[usize]| {
                let mut load = fixed.clone();
                for (j, &k) in jobs.iter().zip(plan) {
                    for v in &mut load[j.choices[k].1.clone()] {
                        *v += j.weight;
                    }
                }
                *load.iter().max().unwrap()
            };
            let best = (0..3usize.pow(5))
                .map(|mut code| {
                    let plan: [usize; 5] = std::array::from_fn(|_| {
                        let k = code % 3;
                        code /= 3;
                        k
                    });
                    peak(&plan)
                })
                .min()
                .unwrap();
            for target in [best - 1, best] {
                let mut x = [0.; 15];
                if fill(&jobs, &fixed, target, &mut x, &|| false) {
                    let plan: [usize; 5] = std::array::from_fn(|i| {
                        jobs[i]
                            .choices
                            .iter()
                            .position(|&(j, _)| x[j] == 1.)
                            .unwrap()
                    });
                    assert_eq!(x.iter().sum::<f64>(), 5.);
                    assert_eq!(peak(&plan), target);
                    assert_eq!(target, best);
                } else {
                    assert_eq!(x, [0.; 15]);
                }
            }
        }
    }
}
