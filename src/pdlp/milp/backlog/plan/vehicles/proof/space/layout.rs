//! Mixed radices for indexing, independent guarded fields for
//! checking *all* vehicle and stock capacities in a single addition.

use super::{Class, Fleet, PERIODS, Trucks, VEHICLES, WIDTH};
use crate::pdlp::milp::integral::gcd;

#[derive(Clone, Copy, Default)]
pub(super) struct Slot {
    pub(super) day: usize,
    pub(super) id: usize,
    pub(super) stride: usize,
    pub(super) capacity: usize,
    unit: u64,
    mask: u64,
}

pub(super) struct Layout {
    pub(super) slots: [Slot; VEHICLES],
    pub(super) n: usize,
    pub(super) units: i64,
    pub(super) width: usize,
    pub(super) pool: usize,
    pub(super) stock: [i64; PERIODS],
    pub(super) room: u64,
    pub(super) high: u64,
}

pub(super) fn field(high: &mut u64, maximum: usize) -> Option<u64> {
    let used = u64::BITS - high.leading_zeros();
    let bits = usize::BITS - maximum.leading_zeros();
    *high |= 1u64.checked_shl(used + bits)?;
    Some(1u64 << used)
}

impl Layout {
    fn field(&mut self, limit: usize, maximum: usize) -> Option<u64> {
        let unit = field(&mut self.high, maximum)?;
        self.room |= self.high | (limit as u64 * unit);
        Some(unit)
    }

    pub(super) fn read(f: &Fleet, data: &Trucks, g: &Class) -> Option<Self> {
        let first = &g.customers[0];
        let pool = first.items[0].stock;
        let size = g.weight[pool];

        if g.customers.iter().any(|c| {
            c.products()
                .iter()
                .any(|p| p.stock != pool || p.weight != size)
        }) {
            return None;
        }

        let mut divisor = size;
        let mut n = 0;

        for (t, &regular) in data.regular.iter().enumerate().take(data.days) {
            for &capacity in &data.capacity[t][..=regular as usize] {
                n += 1;
                divisor = gcd(divisor, capacity);
            }
        }
        if n > VEHICLES {
            return None;
        }

        // At fixed switches, a unit of flow is the greatest common
        // volume shared by an item and every physical vehicle limit.
        let units = size / divisor;
        let mut layout = Self {
            n,
            slots: Default::default(),
            width: 1,
            room: 0,
            high: 0,
            stock: [0; PERIODS],
            pool,
            units,
        };

        let pools = f.stocks.len() / data.days;
        let mut index = 0;
        let mut due = 0;

        for (t, &regular) in data.regular.iter().enumerate().take(data.days) {
            let available = f.stocks[t * pools + pool].available * units;
            layout.stock[t] = available;

            for c in &g.customers {
                for item in c.products() {
                    due += item.demand[t] * units;
                }
            }
            for (id, &capacity) in data.capacity[t][..=regular as usize].iter().enumerate() {
                let cap = (capacity / divisor).min(available).min(due) as usize;
                layout.slots[index] = Slot {
                    day: t,
                    id,
                    capacity: cap,
                    ..Slot::default()
                };

                index += 1;
            }
        }
        Some(layout)
    }

    pub(super) fn index(&mut self) -> Option<()> {
        let mut total = 0;

        for i in 0..self.n {
            let Slot { day, capacity, .. } = self.slots[i];
            let stride = self.width;

            if capacity >= WIDTH / stride {
                return None;
            }
            self.width *= capacity + 1;
            let unit = self.field(capacity, capacity)?;
            let slot = &mut self.slots[i];
            slot.stride = stride;
            slot.unit = unit;
            slot.mask = (1 << self.high.ilog2()) - unit;
            total += capacity;

            if i + 1 < self.n && self.slots[i + 1].day == day {
                continue;
            }

            // An earlier delivery uses stock at each later date too.
            // No field is needed for a redundant prefix.
            let available = self.stock[day];

            if available < total as i64 {
                let unit = self.field(available as usize, total)?;

                for s in &mut self.slots[..=i] {
                    s.unit += unit;
                }
            }
        }
        Some(())
    }

    pub(super) fn coded(&self, packed: &mut [u64]) {
        packed[0] = 0;

        for s in &self.slots[..self.n] {
            for j in s.stride..s.stride * (s.capacity + 1) {
                packed[j] = packed[j - s.stride] + s.unit;
            }
        }
    }

    pub(super) fn used(&self, load: u64) -> usize {
        let mut set = 0;

        for (i, s) in self.slots[..self.n].iter().enumerate() {
            set |= usize::from(load & s.mask != 0) << i;
        }
        set
    }
}

impl Slot {
    pub(super) fn quantity(&self, index: usize) -> usize {
        index / self.stride % (self.capacity + 1)
    }
}
