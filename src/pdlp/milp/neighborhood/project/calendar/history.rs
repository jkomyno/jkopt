//! Remember partial schedules at release times. Only short jobs use
//! this table, so a fixed number of slots captures the full future load.

use super::{Calendar, HORIZON, State};

// A job started before the current event has at most duration - 1
// occupied slots left. The complete table fits in six KiB on the stack.
const SPAN: usize = 8;
pub(super) const SLOTS: usize = 128;

pub(super) fn supported(model: &Calendar) -> bool {
    model.jobs.iter().all(|job| job.duration <= SPAN + 1)
}

#[derive(Clone, Copy, Default)]
pub(super) struct Prefix {
    pending: u64,
    cost: i32,
    time: u16,
    total: u16,
    loads: [u32; SPAN],
}

fn index(pending: u64) -> usize {
    let key = pending.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    (key >> (u64::BITS - SLOTS.ilog2())) as usize
}

// With the same pending jobs at the same time, a prefix using no more
// capacity can take the entire suffix. Keep the smaller (cost, sum of
// starts). A strict improvement contradicts optimality in that order.
//
// On equality consider the first visited optimum with no equal-duration
// inversions. Splicing keeps that property: the inversion check at each
// start depends only on the waiting and selected jobs. The earlier prefix
// already passed, and the suffix sees exactly the same pending jobs.
// Other left shifts and adjacent swaps strictly improve cost or the sum
// of starts. So the splice would be an earlier such optimum in this pass.
pub(super) fn dominated(
    table: &mut [Prefix],
    state: State,
    total: u16,
    model: &Calendar,
    ending: &[usize; HORIZON + 1],
) -> bool {
    // Multiplication mixes high bits into the index. A collision
    // can evict a useful prefix but the full key must match to prune.
    let slot = &mut table[index(state.pending)];
    let time = state.time;
    let mut used = model.capacity - state.room;
    let mut loads = [0; SPAN];
    loads[0] = used as u32;

    for k in 1..SPAN.min(model.horizon - time) {
        used -= ending[time + k];
        loads[k] = used as u32;
    }

    if slot.pending == state.pending
        && slot.time == time as u16
        && (slot.cost, slot.total) <= (state.cost, total)
        && slot.loads.iter().zip(loads).all(|(&old, now)| old <= now)
    {
        return true;
    }

    *slot = Prefix {
        pending: state.pending,
        time: time as u16,
        cost: state.cost,
        total,
        loads,
    };
    false
}

#[cfg(test)]
mod tests {
    use super::super::Job;
    use super::*;

    #[test]
    fn equal_prefixes_require_the_same_future_and_deadlines() {
        let model = Calendar {
            jobs: vec![Job {
                duration: SPAN + 1,
                ..Job::default()
            }],
            capacity: 1000,
            horizon: 10,
        };
        assert!(supported(&model));
        let mut table = [Prefix::default(); SLOTS];
        let first = State {
            time: 2,
            pending: 1,
            room: 50,
            previous: 0,
            cost: 8,
            lower: 0,
            free: 0,
        };

        let test = |table: &mut [Prefix], state, total, end| {
            let mut ending = [0; HORIZON + 1];
            ending[end] = 950;
            dominated(table, state, total, &model, &ending)
        };
        assert!(!test(&mut table, first, 3, 10));
        assert!(test(&mut table, first, 3, 10));
        // The last slot alone can distinguish two otherwise equal plans.
        assert!(!test(&mut table, first, 3, 9));
        assert!(test(&mut table, first, 4, 10));
        assert!(!test(&mut table, first, 2, 10));
        assert!(!test(&mut table, State { time: 3, ..first }, 3, 10));
        assert!(!test(&mut table, State { cost: 7, ..first }, 5, 10));
        let other = (2..=1024u64)
            .find(|&v| index(v) == index(first.pending))
            .unwrap();
        assert!(!test(
            &mut table,
            State {
                pending: other,
                ..first
            },
            6,
            10
        ));
        let mut long = model;
        long.jobs[0].duration += 1;
        assert!(!supported(&long));
    }
}
