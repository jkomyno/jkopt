//! Exchange arguments for schedules with equal resource requirements.

use super::{Calendar, N, bits};

pub(super) struct Order {
    earlier: u64,
    later: [u64; N],
}

impl Order {
    pub fn new(model: &Calendar) -> Self {
        let mut order = Self {
            earlier: 0,
            later: [0; N],
        };
        for (i, a) in model.jobs.iter().enumerate() {
            for (j, b) in model.jobs.iter().enumerate() {
                let release = a.release.max(b.release);
                if a.load != b.load || a.duration != b.duration || release > a.latest.min(b.latest)
                {
                    continue;
                }

                // Both jobs are available. If b goes first, swap their
                // starts. The later deadline accommodates b and delaying
                // b costs no more than delaying a, including when both
                // are already late. Loads and the sum of starts stay fixed.
                // Break ties by the lexicographically earliest start
                // vector in (deadline, due date, index) order.
                if (a.latest, a.due, i) < (b.latest, b.due, j) && a.due <= b.due.max(release as i32)
                {
                    order.earlier |= 1 << i;
                    order.later[i] |= 1 << j;
                }
            }
        }
        order
    }

    pub fn inverted(&self, waiting: u64, selected: u64) -> bool {
        bits(self.earlier & waiting & !selected).any(|i| self.later[i] & selected != 0)
    }
}
