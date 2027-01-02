//! Enumerate shipments to one customer. Several products can share
//! one fee. All vehicles on a date may be used, including split loads.

use super::{Customer, Fleet, Layout, PRODUCTS, Table, VEHICLES};

#[derive(Clone, Copy, Default)]
struct Plan {
    sent: [i64; PRODUCTS],
    codes: [u16; PRODUCTS],
    cleared: u16,
    index: usize,
    amount: i64,
    profit: i64,
}

pub(super) struct Visits<'a> {
    slots: &'a Layout,
    client: &'a Customer,
    fees: [i64; VEHICLES],
    due: [[i64; PRODUCTS]; VEHICLES],
    best: &'a mut [i64],
    choices: &'a mut Vec<u16>,
    products: &'a mut [u16],
    work: &'a mut usize,
    stop: &'a dyn Fn() -> bool,
}

impl Visits<'_> {
    pub(super) fn list(
        f: &Fleet,
        slots: &Layout,
        c: &Customer,
        table: &mut Table<'_>,
        products: &mut [u16],
        stop: &dyn Fn() -> bool,
    ) -> Option<()> {
        let mut fees = [0; VEHICLES];
        let mut due = [[0; PRODUCTS]; VEHICLES];
        let g = &f.groups[c.group];

        for (i, slot) in slots.slots[..slots.n].iter().enumerate() {
            fees[i] = f.stops[c.stops[slot.day][slot.id] as usize].fee * slots.units;

            for (k, v) in due[i][..c.count].iter_mut().enumerate() {
                *v = slots.ticks(f.balances[slot.day * f.n + g.streams[k]].amount as i64);
            }
        }
        let mut list = Visits {
            slots,
            client: c,
            fees,
            due,
            best: &mut table.value[..slots.width],
            choices: &mut table.choices,
            products,
            work: &mut table.left,
            stop,
        };
        list.extend(0, Plan::default())
    }

    fn extend(&mut self, i: usize, p: Plan) -> Option<()> {
        if i == self.slots.n {
            if p.profit > self.best[p.index] {
                if self.best[p.index] == 0 {
                    self.choices.push(p.index as u16);
                }
                self.best[p.index] = p.profit;

                for (part, key) in self.products.chunks_exact_mut(self.best.len()).zip(p.codes) {
                    part[p.index] = key;
                }
                // The last product load follows by subtraction.
                // Its record can hold the full-service dates.
                if self.slots.dedicated != 0 {
                    self.products[(self.client.count - 1) * self.best.len() + p.index] = p.cleared;
                }
            }
            return Some(());
        }
        let s = self.slots.slots[i];

        // Once the fee is paid, fill a dedicated or single-stop
        // truck with as much of the outstanding demand as possible.
        if self.slots.dedicated & (1 << i) != 0 || s.single > 0 {
            self.extend(i + 1, p)?;
            let mut next = p;
            next.profit -= self.fees[i];

            for (j, item) in self.client.products().iter().enumerate() {
                let due = self.due[i][j] - p.sent[j];
                let qty = if s.single > 0 {
                    due.min(s.single as i64)
                } else {
                    due
                };
                next.sent[j] += qty;
                next.amount += qty;
                next.profit += qty * item.saved[s.day] * self.slots.step;
            }
            if next.profit > p.profit {
                if s.single > 0 {
                    next.index += s.stride;
                } else {
                    next.cleared |= 1 << s.day;
                }
                return self.extend(i + 1, next);
            }
            return Some(());
        }
        let available = self.slots.stock[s.day] - p.amount;
        let space = (s.capacity as i64).min(available);
        self.load(i, 0, space, p, p.profit)
    }

    fn load(&mut self, i: usize, k: usize, space: i64, p: Plan, old: i64) -> Option<()> {
        let s = self.slots.slots[i];
        let h = self.client.items[k].saved[s.day] * self.slots.step;
        let max = space.min(self.due[i][k] - p.sent[k]);

        for q in 0..=max {
            if *self.work == 0 {
                return None;
            }

            *self.work -= 1;

            if (*self.work).is_multiple_of(4096) && (self.stop)() {
                return None;
            }

            let mut next = p;
            next.amount += q;
            next.profit += q * h;
            next.sent[k] += q;
            let code = s.stride * q as usize;
            next.index += code;
            next.codes[k] += code as u16;

            if k + 1 < self.client.count && space > q {
                self.load(i, k + 1, space - q, next, old)?;
                continue;
            }
            // Every earlier vehicle together contributes less than
            // this stride, and no later vehicle has a load yet.
            if next.index >= s.stride {
                next.profit -= self.fees[i];

                // Removing an unprofitable stop leaves more demand
                // for later dates and releases capacity and inventory.
                if next.profit <= old {
                    continue;
                }
            }
            self.extend(i + 1, next)?;
        }
        Some(())
    }
}
