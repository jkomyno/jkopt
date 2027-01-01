//! Tighten the possible origins of one job against compulsory
//! overlaps. Each sweep inspects endpoints, independent of how
//! finely the floor is discretized.

use super::{Axis, N, Search};

// The box of possible origins and each forbidden region use half-open
// coordinates. A positive width leaves at most 255 distinct origins.
#[derive(Clone, Copy, Default, PartialEq, Debug)]
struct Region {
    lo: [u8; 2],
    end: [u8; 2],
}

impl Region {
    fn contains(&self, k: usize, x: u8) -> bool {
        self.lo[k] <= x && x < self.end[k]
    }

    // Find the first supported position on one axis. A blocker that
    // covers the current point lets us jump past it on the other
    // axis. If these jumps cover the whole line, that proof lasts
    // until the first of the blockers ends on the sweep axis.
    // Reversing both directions gives the opposite extreme.
    fn trim<const HIGH: bool>(&mut self, blocks: &[Self], axis: usize) -> Option<bool> {
        let other = 1 - axis;
        let edge = |b: &Self| if HIGH { b.lo } else { b.end };
        let start = if HIGH { self.end } else { self.lo };
        let stop = edge(self);
        let inside = |k: usize, x: u8| if HIGH { x > stop[k] } else { x < stop[k] };
        let mut x = start[axis];

        while inside(axis, x) {
            let mut next = stop[axis];
            let mut y = start[other];

            'line: while inside(other, y) {
                for b in blocks {
                    if b.contains(axis, x - u8::from(HIGH)) && b.contains(other, y - u8::from(HIGH))
                    {
                        let until = edge(b);
                        next = if HIGH {
                            next.max(until[axis])
                        } else {
                            next.min(until[axis])
                        };

                        y = until[other];
                        continue 'line;
                    }
                }

                if HIGH {
                    self.end[axis] = x;
                } else {
                    self.lo[axis] = x;
                }

                return Some(y == start[other]);
            }
            x = next;
        }
        None
    }

    fn hull(mut self, blocks: &[Self]) -> Option<Self> {
        // A supporting corner fixes both coordinates at once.
        if !self.trim::<false>(blocks, 0)? {
            self.trim::<false>(blocks, 1)?;
        }
        if !self.trim::<true>(blocks, 0)? {
            self.trim::<true>(blocks, 1)?;
        }
        Some(self)
    }
}

impl Search<'_> {
    // Even at its latest possible position a neighbor can force an
    // overlap. Remove only origins blocked in every active schedule.
    // We can ignore later jobs and explicit orders when computing
    // this relaxation. The ordinary pair checks still enforce them.
    pub(super) fn tighten(&self, state: &mut [Axis; 2], active: u32, i: usize) -> Option<bool> {
        let row = &self.rows[i];
        let mut earlier = row.earlier;

        for s in state.iter() {
            earlier &= !(s.after[0][i] | s.after[1][i]);
        }

        let domain = Region {
            lo: std::array::from_fn(|k| state[k].distance[0][i]),
            end: std::array::from_fn(|k| self.axes[k].room[i] - state[k].distance[1][i] + 1),
        };

        let mut blocks = [Region::default(); N];
        let mut count = 0;

        'pair: while earlier != 0 {
            let j = earlier.trailing_zeros() as usize;
            earlier &= earlier - 1;

            if row.schedules[j] & active != active {
                continue;
            }

            let mut blocked = Region::default();

            for (k, (s, span)) in state.iter().zip(&self.axes).enumerate() {
                // A blocked origin starts before the earliest end of j and
                // finishes strictly after its latest start.
                let end = s.distance[0][j] + span.width[j];
                let latest = span.room[j] - s.distance[1][j];
                let lo = (latest + 1).saturating_sub(span.width[i]);

                if end <= domain.lo[k] || lo >= domain.end[k] || lo >= end {
                    continue 'pair;
                }
                blocked.lo[k] = lo;
                blocked.end[k] = end;
            }
            blocks[count] = blocked;
            count += 1;
        }
        if count == 0 {
            return Some(false);
        }
        let hull = domain.hull(&blocks[..count])?;

        if hull == domain {
            return Some(false);
        }
        for (k, (s, span)) in state.iter_mut().zip(&self.axes).enumerate() {
            let far = span.room[i] + 1 - hull.end[k];

            if !s.raise(span, 0, i, u16::from(hull.lo[k]), 0)
                || !s.raise(span, 1, i, u16::from(far), 0)
            {
                return None;
            }
        }
        Some(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Compare both extremes to all lattice points. Include boxes
    // touching the largest value of each half-open coordinate.
    #[test]
    fn supported_corners_match_all_unblocked_origins() {
        let mut pick = crate::pdlp::milp::random_index(317914);

        for offset in [0u8, 246] {
            let domain = Region {
                lo: [offset; 2],
                end: [offset + 9; 2],
            };

            for n in 0..=N {
                for _ in 0..48 {
                    let mut blocks = [Region::default(); N];
                    let blocks = &mut blocks[..n];

                    for b in &mut *blocks {
                        for k in 0..2 {
                            let l = pick(9);
                            b.lo[k] = offset + l as u8;
                            b.end[k] = b.lo[k] + 1 + pick(9 - l) as u8;
                        }
                    }

                    let mut want = None::<Region>;

                    for x in offset..offset + 9 {
                        for y in offset..offset + 9 {
                            if blocks.iter().any(|b| {
                                b.lo[0] <= x && x < b.end[0] && b.lo[1] <= y && y < b.end[1]
                            }) {
                                continue;
                            }

                            let r = want.get_or_insert(Region {
                                lo: [x, y],
                                end: [x + 1, y + 1],
                            });

                            for (i, u) in [x, y].into_iter().enumerate() {
                                r.lo[i] = r.lo[i].min(u);
                                r.end[i] = r.end[i].max(u + 1);
                            }
                        }
                    }
                    assert_eq!(domain.hull(blocks), want, "{blocks:?}");
                }
            }
        }
    }
}
