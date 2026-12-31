//! Small sets of jobs can be assigned directly. Undo the current
//! loads, then try their cheaper ends first. Once an endpoint is
//! occupied the remaining jobs can only reduce the residual capacity.

use super::{Change, RESOURCES};

pub(super) const SIZE: usize = 20;

struct Search<'a> {
    jobs: &'a [Change],
    spare: [i32; RESOURCES],
    best: i32,
    mask: u32,
    left: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    fn visit(&mut self, pos: usize, delta: i32, mask: u32) -> Option<()> {
        if delta >= self.best {
            return Some(());
        }
        let Some(&job) = self.jobs.get(pos) else {
            self.best = delta;
            self.mask = mask;
            return Some(());
        };

        self.left = self.left.checked_sub(1)?;
        if self.left % 256 == 0 && (self.stop)() {
            return None;
        }

        for (end, extra, bit) in [(job.release, 0, 0), (job.take, -job.saving, 1 << pos)] {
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

pub(super) fn solve(
    jobs: &mut [Change],
    slack: &mut [i32],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    for job in &mut *jobs {
        if job.saving > 0 {
            job.flip(slack);
        }
    }

    let mut search = Search {
        jobs,
        spare: [0; RESOURCES],
        best: i32::MAX,
        mask: 0,
        left: 1 << 16,
        stop,
    };
    search.spare[..slack.len()].copy_from_slice(slack);
    for job in jobs.iter() {
        search.spare[usize::from(job.release.row)] += i32::from(job.release.weight);
    }

    search.visit(0, 0, 0)?;
    if search.best == i32::MAX {
        return None;
    }
    let mask = search.mask;
    for (j, job) in jobs.iter_mut().enumerate() {
        if mask >> j & 1 != 0 {
            job.flip(slack);
        }
    }
    Some(())
}
