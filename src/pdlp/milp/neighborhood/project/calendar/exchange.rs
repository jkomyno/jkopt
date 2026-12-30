//! Exchange arguments for schedules with equal resource requirements.

use super::{Calendar, Events, HORIZON, N, bits};

pub(super) struct Order {
    earlier: u64,
    later: [u64; N],
    shorter: [u64; N],
    within: [u64; HORIZON + 1],
}

impl Order {
    pub fn new(model: &Calendar) -> Self {
        let mut order = Self {
            earlier: 0,
            later: [0; N],
            shorter: [0; N],
            within: [0; HORIZON + 1],
        };

        for (i, a) in model.jobs.iter().enumerate() {
            for mask in &mut order.within[a.duration..=model.horizon] {
                *mask |= 1 << i;
            }
            for (j, b) in model.jobs.iter().enumerate() {
                let release = a.release.max(b.release);

                if a.load != b.load || release > a.latest.min(b.latest) {
                    continue;
                }

                // For adjacent jobs starting at t and t + da, put the
                // shorter b first. The delay saved on b is
                // clamp(t + da - due_b, 0, da). The delay added to a is
                // clamp(t + db - due_a, 0, db). The first dominates for
                // all t from the joint release onward under this test.
                if a.duration > b.duration
                    && b.due + b.duration as i32 <= a.due.max(release as i32) + a.duration as i32
                    && release + b.duration <= a.latest
                    && release + a.duration <= b.latest
                {
                    order.shorter[i] |= 1 << j;
                }

                // Both jobs are available. If b goes first, swap their
                // starts. The later deadline accommodates b and delaying
                // b costs no more than delaying a, including when both
                // are already late. Loads and the sum of starts stay fixed.
                // Break ties by the lexicographically earliest start
                // vector in (deadline, due date, index) order.
                if a.duration == b.duration
                    && (a.latest, a.due, i) < (b.latest, b.due, j)
                    && a.due <= b.due.max(release as i32)
                {
                    order.earlier |= 1 << i;
                    order.later[i] |= 1 << j;
                }
            }
        }

        order
    }

    // If b was available when a started and a can move right by
    // b's duration, reversing the pair preserves the entire load
    // profile and strictly decreases the sum of starts.
    pub fn adjacent(
        &self,
        model: &Calendar,
        events: &Events,
        ending: u64,
        time: usize,
        mut eligible: u64,
    ) -> u64 {
        for i in bits(ending) {
            let swap = self.shorter[i] & eligible;

            if swap != 0 {
                let a = &model.jobs[i];
                let start = time - a.duration;
                eligible &= !(swap & events.arrived[start] & self.within[a.latest - start]);
            }
        }
        eligible
    }

    pub fn inverted(&self, waiting: u64, selected: u64) -> bool {
        bits(self.earlier & waiting & !selected).any(|i| self.later[i] & selected != 0)
    }
}
