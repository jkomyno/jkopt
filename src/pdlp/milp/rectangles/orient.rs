//! Each bit denotes one complete time schedule. Whenever the earliest
//! spatial coordinates collide, separate the schedules needing that
//! pair from those that can ignore it. The former have four choices.
//! For the second axis insist on overlap along the first, so that
//! layouts separating on both axes occur in only one subtree.

use super::{Floor, N, Placement, Plan};

mod region;

#[derive(Clone, Copy, Default)]
struct Axis {
    // Measured inwards from either end. The reverse order on the
    // opposite side propagates latest starts by exactly the same rule.
    distance: [[u8; N]; 2],
    after: [[u32; N]; 2],
    overlap: [u32; N],
    // Only earliest coordinates determine which boxes collide.
    moved: u32,
}

struct Span {
    width: [u8; N],
    room: [u8; N],
}

impl Axis {
    fn raise(&mut self, span: &Span, side: usize, i: usize, value: u16, path: u32) -> bool {
        if value <= u16::from(self.distance[side][i]) {
            return true;
        }
        // Revisiting an ancestor with a strict increase witnesses a
        // positive cycle in the current difference constraints.
        if path >> i & 1 != 0
            || value + u16::from(self.distance[1 - side][i]) > u16::from(span.room[i])
        {
            return false;
        }
        self.distance[side][i] = value as u8;

        if side == 0 {
            self.moved |= 1 << i;
        }

        let path = path | (1 << i);
        let mut next = self.after[side][i];
        let end = value + u16::from(span.width[i]);

        while next != 0 {
            let j = next.trailing_zeros() as usize;
            next &= next - 1;

            if !self.raise(span, side, j, end, path) {
                return false;
            }
        }
        let mut overlap = self.overlap[i];

        while overlap != 0 {
            let j = overlap.trailing_zeros() as usize;
            overlap &= overlap - 1;
            let start = (value + 1).saturating_sub(u16::from(span.width[j]));

            if !self.raise(span, side, j, start, path) {
                return false;
            }
        }
        true
    }

    fn order(&mut self, span: &Span, i: usize, j: usize) -> bool {
        self.after[0][i] |= 1 << j;
        self.after[1][j] |= 1 << i;
        let a = u16::from(self.distance[0][i]) + u16::from(span.width[i]);
        let b = u16::from(self.distance[1][j]) + u16::from(span.width[j]);
        self.raise(span, 0, j, a, 0) && self.raise(span, 1, i, b, 0)
    }

    fn intersect(&mut self, span: &Span, i: usize, j: usize) -> bool {
        self.overlap[i] |= 1 << j;
        self.overlap[j] |= 1 << i;

        for side in 0..2 {
            for (u, v) in [(i, j), (j, i)] {
                let pos = u16::from(self.distance[side][u]) + 1;

                if !self.raise(
                    span,
                    side,
                    v,
                    pos.saturating_sub(u16::from(span.width[v])),
                    0,
                ) {
                    return false;
                }
            }
        }
        true
    }
}

// Row i holds the pairs (i,j) with j < i. The same row can
// discard already separated pairs for all plans at once.
#[derive(Clone, Copy, Default)]
struct Row {
    earlier: u32,
    schedules: [u32; N],
}

struct Collision {
    i: usize,
    j: usize,
    possible: u8,
    required: u32,
}

struct Search<'a> {
    axes: [Span; 2],
    rows: &'a [Row],
    plans: &'a [Plan],
    remaining: u32,
    best: Option<Placement>,
    visits: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    // Rows before front have been checked for a superset of the
    // current schedules. A new collision in that prefix must involve
    // an endpoint that moved since we checked it. Propagation can
    // move a whole chain, including jobs before the last pair.
    fn collision(
        &self,
        state: &mut [Axis; 2],
        active: &mut u32,
        front: usize,
    ) -> Option<Collision> {
        let moved = std::mem::take(&mut state[0].moved) | std::mem::take(&mut state[1].moved);
        let first = front.min(moved.trailing_zeros() as usize);

        for i in first..self.rows.len() {
            let row = &self.rows[i];
            let mut candidates = row.earlier;

            if i < front && moved >> i & 1 == 0 {
                candidates &= moved;
            }

            for axis in state.iter() {
                candidates &= !(axis.after[0][i] | axis.after[1][i]);
            }

            while candidates != 0 {
                let j = candidates.trailing_zeros() as usize;
                candidates &= candidates - 1;
                let required = *active & row.schedules[j];

                if required == 0 {
                    continue;
                }

                let mut possible = 0u8;
                let mut separate = false;

                for (axis, (s, span)) in state.iter().zip(&self.axes).enumerate() {
                    let lo = &s.distance[0];
                    // An end is at most the length of the axis.
                    let a = lo[i] + span.width[i];
                    let b = lo[j] + span.width[j];

                    if a <= lo[j] || b <= lo[i] {
                        separate = true;
                        break;
                    }

                    let hi = &s.distance[1];
                    possible |= u8::from(a <= span.room[j] - hi[j]) << (2 * axis);
                    possible |= u8::from(b <= span.room[i] - hi[i]) << (2 * axis + 1);
                }
                if separate {
                    continue;
                }

                if possible == 0 {
                    *active &= !required;

                    if *active == 0 {
                        return None;
                    }

                    continue;
                }

                return Some(Collision {
                    i,
                    j,
                    possible,
                    required,
                });
            }
        }
        None
    }

    fn visit(&mut self, state: &mut [Axis; 2], mut active: u32, mut front: usize) -> Option<()> {
        self.visits += 1;

        if self.visits > 12_000_000 || (self.visits % 2048 == 1 && (self.stop)()) {
            return None;
        }
        'propagate: while let Some(Collision {
            i,
            j,
            mut possible,
            required,
        }) = self.collision(state, &mut active, front)
        {
            // Restart at i even when tightening avoids a branch. We
            // consumed the old movement flags to find this row.
            front = i;

            // Keep forced moves cheap. With several directions, trim
            // the entire domain before copying the state for a child.
            if i >= 2 && possible.count_ones() > 1 {
                match self.tighten(state, active, i) {
                    None => return Some(()),
                    Some(true) => continue 'propagate,
                    Some(false) => {}
                }
            }

            let skip = active & !required;

            if skip != 0 {
                let mut child = *state;
                self.visit(&mut child, skip, front)?;
            }
            // Large boxes first. Reuse the current state for the
            // last viable direction, including all forced moves.
            for k in [1, 0, 3, 2] {
                let keep = required & self.remaining;

                if keep == 0 {
                    break;
                }

                if k == 3 && !state[0].intersect(&self.axes[0], i, j) {
                    break;
                }
                let bit = 1 << k;

                if possible & bit == 0 {
                    continue;
                }
                possible ^= bit;
                let axis = k / 2;
                let (u, v) = if k % 2 == 0 { (i, j) } else { (j, i) };

                if possible == 0 {
                    if state[axis].order(&self.axes[axis], u, v) {
                        active = keep;
                        continue 'propagate;
                    }

                    break;
                }
                let mut child = *state;

                if child[axis].order(&self.axes[axis], u, v) {
                    self.visit(&mut child, keep, front)?;
                }
            }
            return Some(());
        }
        if active == 0 {
            return Some(());
        }
        let plan = active.trailing_zeros() as usize;
        let cost = self.plans[plan].delay;
        let cheaper = self.plans.partition_point(|p| p.delay < cost);
        self.remaining = (1 << cheaper) - 1;
        self.best = Some(Placement {
            plan,
            positions: [state[0].distance[0], state[1].distance[0]],
        });
        Some(())
    }
}

pub(super) fn place(floor: &Floor, plans: &[Plan], stop: &dyn Fn() -> bool) -> Option<Placement> {
    if plans.is_empty() {
        return None;
    }

    let n = floor.jobs.len();
    // Jobs have decreasing area. Resolve conflicts in the largest
    // sublayout first, regardless of the ordering of the input rows.
    let mut rows = [Row::default(); N];

    for (k, p) in plans.iter().enumerate() {
        for (row, &mask) in rows[..n].iter_mut().zip(&p.conflicts) {
            row.earlier |= mask;
            let mut left = mask;

            while left != 0 {
                let j = left.trailing_zeros() as usize;
                left &= left - 1;
                row.schedules[j] |= 1 << k;
            }
        }
    }

    let mut state = [Axis::default(); 2];
    let axes = std::array::from_fn(|k| {
        let mut span = Span {
            width: [0; N],
            room: [0; N],
        };

        for (i, job) in floor.jobs.iter().enumerate() {
            span.width[i] = job.size[k];
            span.room[i] = floor.size[k] - job.size[k];
        }
        // Independent reflections put one designated center in
        // the first half of each axis without changing any overlaps.
        state[k].distance[1][0] = span.room[0].div_ceil(2);
        span
    });

    let remaining = u32::MAX >> (u32::BITS as usize - plans.len());
    let mut search = Search {
        plans,
        axes,
        rows: &rows[..n],
        remaining,
        visits: 0,
        best: None,
        stop,
    };
    search.visit(&mut state, remaining, 0)?;
    search.best
}
