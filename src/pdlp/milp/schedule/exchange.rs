//! Exchanges in the permutation relaxation. A retained order still
//! needs validation against all original upper bounds and inactive rows.

use super::{Job, Model};

impl Job {
    // Increase in this job's cost if it waits for another job.
    fn delay(&self, start: i64, length: i64) -> i64 {
        length + (length - (self.due - start).max(0)).max(0)
    }
}

impl Model {
    pub(super) fn choices(&self, order: &[usize], depth: usize, time: i64) -> u32 {
        let (prefix, free) = order.split_at(depth);
        let earliest = free
            .iter()
            .map(|&j| self.jobs[j].place(time).0)
            .min()
            .unwrap();
        let latest = free.iter().map(|&j| self.jobs[j].release).max().unwrap();
        let mut choices = 0;

        for &j in free {
            let job = &self.jobs[j];
            // Another job fits entirely inside the idle interval.
            // Moving it forward strictly improves its own start.
            if job.release >= earliest {
                continue;
            }

            if let Some(&i) = prefix.last() {
                let prev = &self.jobs[i];
                let t = time - prev.duration;
                // Both jobs could start at t. Reversing them leaves
                // the same finish. Require strict savings here, since
                // the exchange below already resolves equal costs.
                if job.release <= t && prev.delay(t, job.duration) < job.delay(t, prev.duration) {
                    continue;
                }
            }

            let start = time.max(job.release);
            let slack = (job.due - start).max(0);
            let dominated = free.iter().any(|&i| {
                let other = &self.jobs[i];
                let delta = job.duration - other.duration;
                if delta < 0 || other.release > start {
                    return false;
                }
                // Swap the endpoints of a subsequence j,...,i.
                // With equal lengths the interior stays fixed. For
                // unequal lengths we require all jobs released by
                // the new first finish, so the interior advances by
                // delta and the last finish stays fixed.
                if delta > 0 && start + other.duration < latest {
                    return false;
                }
                let early = (other.due - start).max(0);
                if delta == 0 {
                    return (early, i) < (slack, j);
                }
                // If i started B units later, the two start times
                // save delta. Tardiness changes by at most
                // max(0, B-delta-slack) - max(0, B-early).
                // This is at most delta under the following test.
                // In ties prefer the shorter job first.
                early <= slack + 2 * delta
            });
            if !dominated {
                choices |= 1 << j;
            }
        }
        choices
    }
}
