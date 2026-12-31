//! Pack unrestricted jobs by joining two rectangles at a time.
//! Each join gives a concrete placement. Some valid schedules admit
//! no such arrangement, so this is a source of witnesses only.

use super::{super::TRIES, Job};

#[derive(Clone, Copy, Default)]
struct Block {
    width: usize,
    height: i64,
    jobs: u64,
}

impl Block {
    fn area(self) -> i64 {
        self.width as i64 * self.height
    }

    fn join(self, other: Self, serial: bool) -> Self {
        let (width, height) = if serial {
            (self.width + other.width, self.height.max(other.height))
        } else {
            (self.width.max(other.width), self.height + other.height)
        };
        Self {
            width,
            height,
            jobs: self.jobs | other.jobs,
        }
    }
}

struct Join {
    left: usize,
    right: usize,
    serial: bool,
    block: Block,
    gap: i64,
}

// Prefer a join spanning the full width or height. Alternate between
// the two orientations and try both with and without a penalty for the
// empty area enclosed by a join. Only the ranking uses randomness.
fn choose(
    parts: &[Block],
    width: usize,
    height: i64,
    room: i64,
    turn: usize,
    next: &mut impl FnMut(usize) -> usize,
) -> Option<Join> {
    let mut best = None;
    let mut high = -1;

    for (i, &a) in parts.iter().enumerate() {
        for (j, &b) in parts[..i].iter().enumerate() {
            for serial in [false, true] {
                let block = a.join(b, serial);

                if block.width > width || block.height > height {
                    continue;
                }
                let gap = block.area() - a.area() - b.area();

                if gap > room {
                    continue;
                }

                let full = block.width == width || block.height == height;
                let preferred = match turn % 3 {
                    0 => true,
                    1 => serial,
                    _ => !serial,
                };

                let priority = 2 * i64::from(full) + i64::from(preferred);
                let sample = next(1 << 20) as i64;
                let score = if turn % 6 < 3 {
                    (priority << 20) + sample
                } else {
                    (sample << priority) / (1 + gap)
                };

                if score > high {
                    high = score;
                    best = Some(Join {
                        left: i,
                        right: j,
                        serial,
                        block,
                        gap,
                    });
                }
            }
        }
    }
    best
}

pub(super) fn place(
    jobs: &[Job],
    fixed: &[i64],
    target: i64,
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> bool {
    if stop() || fixed.iter().any(|&v| v != fixed[0]) {
        return false;
    }
    let height = target - fixed[0];
    let width = fixed.len();
    let mut blocks = [Block::default(); 64];
    let mut slack = height * width as i64;

    for (i, j) in jobs.iter().enumerate() {
        // Require every start exactly once at one duration. Each final
        // start then addresses the corresponding placement directly.
        let d = j.choices[0].1.len();

        if j.weight > height
            || j.choices.len() != width + 1 - d
            || !j
                .choices
                .iter()
                .enumerate()
                .all(|(k, (_, r))| r.start == k && r.len() == d)
        {
            return false;
        }
        blocks[i] = Block {
            width: d,
            height: j.weight,
            jobs: 1 << i,
        };
        slack -= blocks[i].area();
    }

    if slack < 0 {
        return false;
    }

    let mut next = crate::pdlp::milp::random_index(42);
    // Each remaining pair is scored at most twice in one round.
    let mut work = TRIES * 32;

    'plans: for turn in 0..96 {
        let mut room = slack;
        let mut parts = blocks;
        let mut start = [0; 64];

        for k in (2..=jobs.len()).rev() {
            if stop() || work < k * (k - 1) {
                return false;
            }
            work -= k * (k - 1);
            let Some(Join {
                left: i,
                right: j,
                serial,
                block,
                gap,
            }) = choose(&parts[..k], width, height, room, turn, &mut next)
            else {
                continue 'plans;
            };

            if serial {
                // Every job in the right block shifts by the width of
                // the left one. Parallel jobs keep their start times.
                let mut right = parts[j].jobs;

                while right != 0 {
                    start[right.trailing_zeros() as usize] += parts[i].width;
                    right &= right - 1;
                }
            }

            room -= gap;
            parts[j] = block;
            parts[i] = parts[k - 1];
        }
        for (j, &k) in jobs.iter().zip(&start) {
            x[j.choices[k].0] = 1.;
        }
        return true;
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    fn jobs(periods: usize, sizes: &[(i64, usize)]) -> Vec<Job> {
        let mut j = 0;
        sizes
            .iter()
            .map(|&(weight, len)| Job {
                weight,
                choices: (0..=periods - len)
                    .map(|k| {
                        j += 1;
                        (j - 1, k..k + len)
                    })
                    .collect(),
            })
            .collect()
    }

    #[test]
    fn combine_simultaneous_and_serial_jobs_at_a_fixed_base() {
        let jobs = jobs(6, &[(3, 4), (2, 4), (5, 2)]);
        let mut x = [0.; 11];
        assert!(!place(&jobs, &[1; 6], 5, &mut x, &|| false));
        assert!(!place(&jobs, &[1; 6], 6, &mut x, &|| true));
        assert!(!place(&jobs, &[1, 2, 1, 1, 1, 1], 7, &mut x, &|| false));
        assert_eq!(x, [0.; 11]);
        assert!(place(&jobs, &[1; 6], 6, &mut x, &|| false));
        check(&jobs, &x, 6, 5);
    }

    #[test]
    fn skip_missing_duplicated_or_irregular_starts() {
        for irregular in 0..3 {
            let mut jobs = jobs(5, &[(5, 2), (4, 2)]);

            match irregular {
                0 => {
                    jobs[1].choices.remove(2);
                }
                1 => jobs[1].choices[1].1 = 0..2,
                _ => jobs[1].choices[1].1 = 1..4,
            }
            assert!(!place(&jobs, &[0; 5], 9, &mut [0.; 8], &|| false));
        }
    }

    fn check(jobs: &[Job], x: &[f64], n: usize, peak: i64) {
        let mut load = vec![0; n];

        for job in jobs {
            let mut active = job.choices.iter().filter(|(j, _)| x[*j] == 1.);
            let (_, r) = active.next().unwrap();
            assert!(active.next().is_none());
            for value in &mut load[r.clone()] {
                *value += job.weight;
            }
        }
        assert!(load.into_iter().all(|v| v <= peak));
    }

    #[test]
    fn verify_each_placement_after_multiple_joins() {
        let mut next = crate::pdlp::milp::random_index(568311);
        let mut found = 0;

        for i in 0..128 {
            let periods = 8 + next(16);
            let scale = if i % 2 == 0 { 1 } else { 4096 };
            let sizes: Vec<_> = (0..4 + next(6))
                .map(|_| (scale * (1 + next(15)) as i64, 1 + next(periods)))
                .collect();
            let jobs = jobs(periods, &sizes);
            let mut x = vec![0.; jobs.iter().map(|j| j.choices.len()).sum()];
            let height = scale * (10 + next(40)) as i64;

            if place(&jobs, &vec![0; periods], height, &mut x, &|| false) {
                found += 1;

                check(&jobs, &x, periods, height);
            } else {
                assert!(x.iter().all(|&v| v == 0.));
            }
        }
        assert!(found > 0);
    }

    #[test]
    fn every_job_can_shift_including_the_last_bit() {
        let jobs = jobs(64, &[(65535, 1); 64]);
        let mut x = [0.; 4096];
        assert!(place(&jobs, &[0; 64], 65535, &mut x, &|| false));
        check(&jobs, &x, 64, 65535);
    }
}
