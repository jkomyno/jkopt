//! Directed tree search along a topological order. Across a cut,
//! keep one bit per earlier vertex that still has an outgoing arc
//! to process. The cost of reaching a new vertex is the cheapest
//! incoming arc from a reached predecessor. No flow quantity or
//! terminal identity crosses the cut in this relaxation.

use super::{Network, Position};

#[derive(Default)]
struct Slot {
    pending: u16,
    bit: u8,
    keep: u8,
}

impl Slot {
    fn size(&self) -> usize {
        1 << (u8::BITS - (self.keep | self.bit).leading_zeros())
    }
}

const NONE: u16 = u16::MAX;

#[derive(Clone, Copy)]
struct Choice {
    before: u8,
    lane: u16,
}

impl Network {
    pub(super) fn frontier(
        &self,
        order: &[Position],
        root: usize,
        reverse: bool,
        stop: &impl Fn() -> bool,
    ) -> Option<(Vec<f64>, u64)> {
        let incoming = |v| {
            if reverse {
                self.outgoing(v)
            } else {
                self.incoming(v)
            }
        };
        let outgoing = |v| {
            if reverse {
                self.incoming(v)
            } else {
                self.outgoing(v)
            }
        };
        let source = |k: usize| {
            if reverse {
                self.arcs[k].to
            } else {
                self.arcs[k].from
            }
        };

        let mut slots: Vec<_> = (0..order.len())
            .map(|v| Slot {
                pending: outgoing(v).len() as u16,
                ..Slot::default()
            })
            .collect();

        // Release a bit on the last outgoing arc. The new vertex
        // can immediately use it, as the masks belong to distinct cuts.
        let mut active = 0u8;
        let mut size = 0;
        for place in order {
            let v = place.vertex as usize;
            for &k in incoming(v) {
                let from = &mut slots[source(k)];
                from.pending -= 1;
                if from.pending == 0 {
                    active &= !from.bit;
                }
            }
            let slot = &mut slots[v];
            slot.keep = active;
            if slot.pending != 0 {
                slot.bit = (!active) & active.wrapping_add(1);
                if slot.bit == 0 {
                    return None;
                }
                active |= slot.bit;
            }
            size += slot.size();
        }
        if size > 131_072 || stop() {
            return None;
        }

        // Prices never exceed 2,047 paid arcs at 1,000,000 each.
        let mut history = vec![
            Choice {
                before: 0,
                lane: NONE
            };
            size
        ];
        let mut previous = &mut [u32::MAX; 256];
        let mut next = &mut [u32::MAX; 256];
        previous[0] = 0;
        let mut len = 1;
        let mut base = 0;
        for place in order {
            if stop() {
                return None;
            }
            let v = place.vertex as usize;
            let slot = &slots[v];
            let end = base + slot.size();
            let step = &mut history[base..end];
            next[..step.len()].fill(u32::MAX);
            for (mask, &price) in previous[..len].iter().enumerate() {
                if price == u32::MAX {
                    continue;
                }
                let stay = mask & slot.keep as usize;
                if self.balance[v] == 0 && price < next[stay] {
                    next[stay] = price;
                    step[stay] = Choice {
                        before: mask as u8,
                        lane: NONE,
                    };
                }
                let reach = stay | slot.bit as usize;
                if price >= next[reach] {
                    continue;
                }
                if v == root {
                    next[reach] = price;
                    step[reach] = Choice {
                        before: mask as u8,
                        lane: NONE,
                    };
                    continue;
                }

                for &k in incoming(v) {
                    if mask & slots[source(k)].bit as usize != 0 {
                        let via = price + self.arcs[k].cost as u32;
                        if via < next[reach] {
                            next[reach] = via;
                            step[reach] = Choice {
                                before: mask as u8,
                                lane: k as u16,
                            };
                        }
                    }
                }
            }
            std::mem::swap(&mut previous, &mut next);
            len = step.len();
            base = end;
        }
        let best = previous[0];
        if best == u32::MAX {
            return None;
        }
        // Unwind once. Every downstream amount is known by the
        // time we visit its unique incoming lane.
        let mut x = vec![0.; 2 * self.arcs.len()];
        let mut mask = 0;
        for place in order.iter().rev() {
            let v = place.vertex as usize;
            base -= slots[v].size();
            let step = history[base + mask];
            mask = step.before as usize;
            if step.lane != NONE {
                let arc = &self.arcs[step.lane as usize];
                let amount = self.balance[v].unsigned_abs() as f64
                    + outgoing(v)
                        .iter()
                        .map(|&k| x[self.arcs[k].flow])
                        .sum::<f64>();
                if amount > arc.capacity as f64 {
                    return None;
                }
                x[arc.flow] = amount;
                x[arc.switch] = f64::from(amount > 0.);
            }
        }
        Some((x, u64::from(best)))
    }
}
