//! Directed tree search along a topological order. Across a cut,
//! keep one bit per earlier vertex that still has an outgoing arc
//! to process. The cost of reaching a new vertex is the cheapest
//! incoming arc from a reached predecessor. No flow quantity or
//! terminal identity crosses the cut in this relaxation.

use super::{Network, Position};

#[derive(Default, Clone, Copy)]
pub(super) struct Slot {
    pub(super) pending: u16,
    bit: u8,
    keep: u8,
}

impl Slot {
    fn size(&self) -> usize {
        1 << (u8::BITS - (self.keep | self.bit).leading_zeros())
    }
}

impl Network {
    pub(super) fn frontier(
        &self,
        order: &mut [Position],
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

        // Release a bit on the last outgoing arc. The new vertex
        // can immediately use it, as the masks belong to distinct cuts.
        let mut active = 0u8;
        let mut size = 0;

        for i in 0..order.len() {
            let v = order[i].vertex as usize;

            for &k in incoming(v) {
                let from = &mut order[source(k)].slot;
                from.pending -= 1;

                if from.pending == 0 {
                    active &= !from.bit;
                }
            }
            let slot = &mut order[v].slot;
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
        // One byte per state. On the way back the previous mask
        // alone identifies the cheapest way to serve this vertex.
        let mut history = vec![0u8; size];
        let mut previous = &mut [u32::MAX; 256];
        let mut next = &mut [u32::MAX; 256];
        previous[0] = 0;
        let mut len = 1;
        let mut base = 0;

        for place in order.iter() {
            if stop() {
                return None;
            }

            let v = place.vertex as usize;
            let slot = &order[v].slot;
            let lanes = incoming(v);
            let required = self.balance[v] != 0;
            let end = base + slot.size();
            let step = &mut history[base..end];
            next[..step.len()].fill(u32::MAX);

            for (mask, &price) in previous[..len].iter().enumerate() {
                if price == u32::MAX {
                    continue;
                }

                let stay = mask & slot.keep as usize;

                if !required && price < next[stay] {
                    next[stay] = price;
                    step[stay] = mask as u8;
                }
                let reach = stay | slot.bit as usize;

                if price >= next[reach] {
                    continue;
                }
                if v == root {
                    next[reach] = price;
                    step[reach] = mask as u8;
                    continue;
                }

                for &k in lanes {
                    if mask & order[source(k)].slot.bit as usize != 0 {
                        let via = price + self.arcs[k].cost as u32;

                        if via < next[reach] {
                            next[reach] = via;
                            step[reach] = mask as u8;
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
            base -= order[v].slot.size();
            mask = history[base + mask] as usize;

            if v == root {
                continue;
            }

            let amount = self.balance[v].unsigned_abs() as f64
                + outgoing(v)
                    .iter()
                    .map(|&k| x[self.arcs[k].flow])
                    .sum::<f64>();

            if amount == 0. {
                continue;
            }

            let k = match incoming(v) {
                [only] => *only,
                lanes => *lanes
                    .iter()
                    .filter(|&&k| mask & order[source(k)].slot.bit as usize != 0)
                    .min_by_key(|&&k| self.arcs[k].cost)?,
            };

            let arc = &self.arcs[k];

            if amount > arc.capacity as f64 {
                return None;
            }
            x[arc.flow] = amount;
            x[arc.switch] = 1.;
        }

        Some((x, u64::from(best)))
    }
}
