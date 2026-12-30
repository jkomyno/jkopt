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
    // Move a ready job of length p from later in the sequence
    // to the front. Each displaced job costs at most 2p extra,
    // and the suffix after the moved job can keep its times.
    //
    // If the displaced jobs have total length L, the move saves
    // at least L and at least 2L-slack on the ready job. In each
    // comparison charge every possible deficit of an intermediate
    // job to the first job. A longer first job cannot be optimal.
    fn first_limit(&self, free: &[usize], time: i64) -> i64 {
        let mut limit = i64::MAX;

        for &i in free {
            let job = &self.jobs[i];
            let p = job.duration;

            if job.release > time || p >= limit {
                continue;
            }
            let mut once = 2 * p;
            let mut twice = p + ((job.due - time).max(0) + 1) / 2;

            for &k in free {
                if k != i {
                    let q = self.jobs[k].duration;
                    once += (2 * p - q).max(0);
                    twice += (p - q).max(0);
                }
            }
            limit = limit.min(once.min(twice));
        }
        limit
    }

    pub(super) fn choices(&self, order: &[usize], depth: usize, time: i64) -> u32 {
        let (prefix, free) = order.split_at(depth);
        let earliest = free
            .iter()
            .map(|&j| self.jobs[j].place(time).0)
            .min()
            .unwrap();

        let latest = free.iter().map(|&j| self.jobs[j].release).max().unwrap();
        let limit = if time < latest {
            self.first_limit(free, time)
        } else {
            i64::MAX
        };

        let max_length = free.iter().map(|&j| self.jobs[j].duration).max().unwrap();
        let mut choices = 0;

        for &j in free {
            let job = &self.jobs[j];

            // Another job fits entirely inside the idle interval.
            // Moving it forward strictly improves its own start.
            if job.release >= earliest || job.duration > limit {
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
                if early <= slack + 2 * delta {
                    return true;
                }
                // With m intervening jobs we save (m+1)*delta
                // on starts. Only (m+2)*delta < early-slack
                // can lose. For these short interiors the most
                // extra lateness is other.duration + m*max_length
                // minus slack. Charge only positive excess per job.
                let count = ((early - slack - 1) / delta - 2).min(free.len() as i64 - 2);
                other.duration + count * (max_length - delta).max(0) <= slack + delta
            });

            if !dominated {
                choices |= 1 << j;
            }
        }

        choices
    }
}
