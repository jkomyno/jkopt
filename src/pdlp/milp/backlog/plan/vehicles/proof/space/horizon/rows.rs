//! Index only feasible prefixes of the widest product coordinate.
//!
//! The other coordinates select a row. A date puts nonnegative upper
//! bounds on each order, every stock pool and total volume. Within a
//! row the possible quantities therefore start at zero and end at the
//! first violation. Store their cumulative counts for constant-time
//! lookups, including empty rows. The last date needs counts alone.

use super::{Layout, Model, VEHICLES, WIDTH, Work};

// Measure storage in u16 cells. Retain the former ceiling of a dense
// history (including its terminal values) and one packed word per key.
const CELLS: usize = WIDTH * (VEHICLES + 1 + 4);

impl Model {
    pub(super) fn compress(
        &mut self,
        layout: &Layout,
        total: u64,
        last: usize,
        work: &mut Work<'_>,
    ) -> Option<usize> {
        let n = layout.n;
        let dense = self.trips[n].offset + last;
        // Allow both a partial row and a sentinel at each date.
        let indices = dense / self.span + 2 * (n + 1);
        let budget = CELLS.checked_sub(4 * self.packed.len() + indices)?;
        self.index.reserve_exact(indices);

        let mut entries = 0;
        let mut previous = self.high;
        let mut capacity = 0;

        for i in 0..=n {
            let end = if i == n {
                last
            } else {
                self.trips[i + 1].offset - self.trips[i].offset
            };
            work.charge(end)?;
            let trip = &mut self.trips[i];
            trip.offset = entries;
            trip.block = self.index.len() as u32;
            let mut count = 0_u16;
            self.index.push(count);

            for &base in &self.packed[..end.div_ceil(self.span)] {
                let free = previous - base;

                if free & self.high == self.high {
                    let mut len = 1;

                    while len < self.span
                        && (free - self.unit * len as u64) & self.high == self.high
                    {
                        len += 1;
                    }
                    count += len as u16;
                }
                self.index.push(count);
            }

            if i == n {
                break;
            }

            entries += usize::from(count);

            if entries > budget {
                return None;
            }

            // Even with unlimited stock, this class could only have
            // filled the trucks available up to and including this one.
            // Total volume occupies the most significant guarded field.
            capacity += layout.slots[i].capacity as u64;
            let limit = (trip.room - self.high) / total;
            trip.room -= total * limit.saturating_sub(capacity);
            previous = trip.room;
        }
        Some(entries)
    }

    pub(super) fn price_rows(&mut self, i: usize, work: &mut Work<'_>) -> Option<i64> {
        const CHUNK: usize = 32;
        let trip = self.trips[i];
        let bids = &self.offers[trip.range()];
        let next = self.trips[i + 1];
        let rows = &self.index[trip.block as usize..next.block as usize];
        let later = &self.index[next.block as usize..];
        let (before, after) = self.upper.split_at_mut(next.offset);
        let here = &mut before[trip.offset..];
        let mut sum = 0_i128;

        work.charge(here.len())?;

        for (row, pair) in rows.windows(2).enumerate() {
            let output = &mut here[usize::from(pair[0])..usize::from(pair[1])];

            if output.is_empty() {
                continue;
            }

            let free = trip.room - self.packed[row];
            let skip = usize::from(later[row]);

            // Start with the price of skipping this truck. Keep exact
            // maxima in small batches until every offer has been tried.
            for (chunk, costs) in output.chunks_mut(CHUNK).enumerate() {
                let start = chunk * CHUNK;
                let mut values = [0_i64; CHUNK];
                let best = &mut values[..costs.len()];

                if !after.is_empty() {
                    for (v, &b) in best.iter_mut().zip(&after[skip + start..]) {
                        *v = i64::from(b) << self.shift;
                        sum -= i128::from(*v);
                    }
                }

                work.charge(bids.len() * costs.len())?;

                for bid in bids {
                    let block = usize::from(bid.block);

                    if (free - self.packed[block]) & self.high != self.high {
                        continue;
                    }
                    // Addition cannot carry into another product. One
                    // offset and one end test cover a whole run of bids
                    // for increasing quantities of the first product.
                    let to = row + block;
                    let first = usize::from(later[to]) + usize::from(bid.low) + start;
                    let end = usize::from(later[to + 1]);

                    if first >= end {
                        continue;
                    }

                    if after.is_empty() {
                        for v in best.iter_mut().take(end - first) {
                            *v = (*v).max(bid.gain);
                        }
                    } else {
                        for (v, &b) in best.iter_mut().zip(&after[first..end]) {
                            *v = (*v).max(bid.gain + (i64::from(b) << self.shift));
                        }
                    }
                }

                for (v, &b) in costs.iter_mut().zip(best.iter()) {
                    *v = u16::try_from((b + ((1 << self.shift) - 1)) >> self.shift).ok()?;
                    sum += i128::from(b);
                }
            }
        }

        Some((sum / here.len() as i128) as i64)
    }

    pub(super) fn charge_rows(&mut self, i: usize, cost: u16) {
        let trip = self.trips[i];
        let next = self.trips[i + 1];
        let rows = &self.index[trip.block as usize..next.block as usize];
        let later = &self.index[next.block as usize..];
        let (before, after) = self.upper.split_at_mut(next.offset);
        let here = &mut before[trip.offset..];

        for (row, pair) in rows.windows(2).enumerate() {
            let first = usize::from(later[row]);
            let current = &mut here[usize::from(pair[0])..usize::from(pair[1])];

            for (j, v) in current.iter_mut().enumerate() {
                let skip = if after.is_empty() {
                    0
                } else {
                    after[first + j]
                };
                *v = v.saturating_sub(cost).max(skip);
            }
        }
    }
}
