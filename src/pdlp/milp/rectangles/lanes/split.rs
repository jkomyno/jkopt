//! Separate lanes with different counts of long jobs. The charge
//! for putting jobs i and j together in rate order is
//! min(duration_i * weight_j, duration_j * weight_i). Moving one
//! job changes exactly the charges incident to it.

use super::{N, Task};

pub(super) struct Split {
    pub(super) lanes: usize,
    required: u32,
    ties: u32,
    take: u32,
}

impl Split {
    pub(super) fn find(jobs: &[Task], count: usize) -> Option<Self> {
        if count <= 1 || jobs.len() <= count {
            return None;
        }

        let mut order = std::array::from_fn::<_, N, _>(|k| k);
        let order = &mut order[..jobs.len()];
        order.sort_unstable_by_key(|&k| jobs[k].duration);
        let duration = |k: usize| i64::from(jobs[k].duration);
        let weight = |k: usize| jobs[k].weight;
        let longest = duration(*order.last()?);
        let at = order.partition_point(|&k| 2 * duration(k) <= longest);
        let (short, long) = order.split_at(at);
        let m = (long.len() / count) as i64;
        let lanes = long.len() % count;

        if lanes == 0 || m == 0 {
            return None;
        }

        // On each axis m+1 of the smallest long jobs outweigh m of
        // the largest plus every short job. Multiplying the duration
        // and weight inequalities by the other job's weight and
        // duration and taking the minimum preserves this comparison.
        // Thus moving a long job from a lane with at least two extra
        // long jobs to the least populated lane strictly improves cost.
        // Every lane gets m or m+1. A short job on an m+1 lane would
        // strictly benefit from moving to an m lane.
        let separated = |value: &dyn Fn(usize) -> i64| {
            let lo = long.iter().map(|&k| value(k)).min().unwrap();
            let hi = long.iter().map(|&k| value(k)).max().unwrap();
            m * (hi - lo) + short.iter().map(|&k| value(k)).sum::<i64>() < lo
        };

        if !separated(&duration) || !separated(&weight) {
            return None;
        }

        // Can the m+1 lanes take the shortest long jobs? For every
        // possible inversion across this cut, bound the saving from
        // swapping i for j against m neighbors and the cost of the
        // reverse swap against m-1 neighbors and any short jobs.
        let cut = lanes * (m as usize + 1);
        let top = duration(long[cut - 1]);
        let bottom = duration(long[cut]);
        let pair = |i: usize, j: usize| (duration(i) * weight(j)).min(duration(j) * weight(i));

        for &i in long.iter().filter(|&&i| duration(i) >= bottom) {
            for &j in long.iter().take_while(|&&j| duration(j) <= top) {
                if duration(i) <= duration(j) {
                    continue;
                }

                let change = |&k: &usize| pair(i, k) - pair(j, k);
                let min = long.iter().map(change).min()?;
                let max = long.iter().map(change).max()?;
                let extra = short.iter().map(|k| change(k).max(0)).sum::<i64>();

                if m * min < (m - 1) * max + extra {
                    return None;
                }
            }
        }

        // Equal lengths may have different weights. Try all choices
        // at the cutoff when small enough, otherwise keep one joint
        // search. No other jobs can cross the cut.
        let mask = |indices: &[usize]| indices.iter().fold(0u32, |bits, &k| bits | (1 << k));
        let begin = long.partition_point(|&i| duration(i) < top);
        let end = long.partition_point(|&i| duration(i) <= top);
        let tied = &long[begin..end];

        if top < bottom || tied.iter().all(|&k| weight(k) == weight(tied[0])) {
            return Some(Self {
                lanes,
                required: mask(&long[..cut]),
                ties: 0,
                take: 0,
            });
        }

        (tied.len() <= 10).then(|| Self {
            lanes,
            required: mask(&long[..begin]),
            ties: mask(tied),
            take: (cut - begin) as u32,
        })
    }

    pub(super) fn choices(&self, jobs: &[Task]) -> impl Iterator<Item = u32> {
        // Within a run of identical jobs keep the first copies.
        let mut repeat = 0u32;

        for (i, pair) in jobs.windows(2).enumerate() {
            if pair[0].weight == pair[1].weight && pair[0].duration == pair[1].duration {
                repeat |= 2 << i;
            }
        }

        std::iter::successors(Some(self.ties), move |&mask| {
            mask.checked_sub(1).map(|k| k & self.ties)
        })
        .filter(move |&m| m.count_ones() == self.take && m & repeat & !(m << 1) == 0)
        .map(move |m| self.required | m)
    }
}
