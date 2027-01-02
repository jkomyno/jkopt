//! Price the best opening dates for one group of compatible loads.
//! The input prices are nonnegative integers. Each date permits a
//! regular stop, possibly a discounted stop, or no stop.

use super::{Class, Customer, PERIODS, PRODUCTS, Times, Trucks};

// With 32 streams, eight dates and data bounded by 2^20,
// total delay costs less than 2^51 before scaling. Price ticks
// are capped at 2^31 and each stock holds at most 8 * 2^20 units.
// A positive net saving never exceeds the remaining delay cost.
pub(super) const UNIT: i64 = 256;

#[derive(Default, Clone, Copy)]
pub(super) struct Prices {
    pub(super) stock: [i64; PRODUCTS],
    pub(super) truck: Times,
    pub(super) bound: i64,
}

#[derive(Default, Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Plan {
    pub(super) cheap: u16,
    pub(super) full: u16,
}

impl Plan {
    pub(super) fn visits(self, t: usize) -> bool {
        (self.cheap | self.full) & (1 << t) != 0
    }

    pub(super) fn small(self, t: usize) -> bool {
        self.cheap & (1 << t) != 0
    }
}

#[derive(Default, Clone, Copy)]
pub(super) struct Demand {
    pub(super) goods: [i64; PRODUCTS],
    pub(super) volume: Times,
    pub(super) profit: i64,
}

impl Prices {
    pub(super) fn rebate(self, side: &Class, data: &Trucks, allow: u16) -> i64 {
        let stock = self
            .stock
            .iter()
            .zip(side.supply)
            .map(|(p, a)| p * a)
            .sum::<i64>();
        stock
            + (0..data.days)
                .filter(|t| allow & (1 << t) != 0)
                .map(|t| self.truck[t] * data.capacity[t][0])
                .sum::<i64>()
    }
}

impl Customer {
    pub(super) fn evaluate(&self, days: usize, plan: Plan, price: Prices) -> i64 {
        let mut earned = 0;

        for t in 0..days {
            if plan.visits(t) {
                earned -= UNIT * self.fee[usize::from(!plan.small(t))][t];
            }
        }
        for item in self.products() {
            let mut best = 0;

            for t in (0..days).rev() {
                if plan.visits(t) {
                    let toll = if plan.small(t) {
                        price.truck[t] * item.weight
                    } else {
                        0
                    };
                    best = best.max(item.saved[t] * UNIT - price.stock[item.stock] - toll);
                }
                earned += best * item.demand[t];
            }
        }
        earned
    }

    pub(super) fn usage(&self, days: usize, plan: Plan, price: Prices) -> Demand {
        let mut load = Demand::default();

        for t in 0..days {
            if plan.visits(t) {
                load.profit -= self.fee[usize::from(!plan.small(t))][t];
            }
        }
        for item in self.products() {
            let mut best = 0;
            let mut date = 0;

            for t in (0..days).rev() {
                if plan.visits(t) {
                    let toll = if plan.small(t) {
                        price.truck[t] * item.weight
                    } else {
                        0
                    };

                    let value = item.saved[t] * UNIT - price.stock[item.stock] - toll;

                    if value > best {
                        best = value;
                        date = t;
                    }
                }
                if best > 0 {
                    let q = item.demand[t];
                    load.profit += item.saved[date] * q;
                    load.goods[item.stock] += q;

                    if plan.small(date) {
                        load.volume[date] += item.weight * q;
                    }
                }
            }
        }
        load
    }

    // Keep every profile less than room below the best. For the
    // maximum alone, one tick retains all ties. Repricing also needs
    // the best profile under each subset of permitted dates.
    pub(super) fn profiles(
        &self,
        days: usize,
        allow: u16,
        price: Prices,
        room: i64,
        mut emit: impl FnMut(Plan, i64),
    ) {
        match self.count {
            1 => self.visit::<1>(days, allow, price, room, &mut emit),
            2 => self.visit::<2>(days, allow, price, room, &mut emit),
            _ => self.visit::<PRODUCTS>(days, allow, price, room, &mut emit),
        }
    }

    fn visit<const N: usize>(
        &self,
        days: usize,
        allow: u16,
        price: Prices,
        room: i64,
        emit: &mut impl FnMut(Plan, i64),
    ) {
        let mut calendar = [Date::<N> {
            allowed: false,
            qty: [0; N],
            prefix: [0; N],
            value: [[0; N]; 2],
            fee: [0; 2],
        }; PERIODS];

        let mut prefix = [0; N];

        for (t, d) in calendar.iter_mut().enumerate().take(days) {
            d.allowed = allow & (1 << t) != 0;
            d.fee = [self.fee[0][t] * UNIT, self.fee[1][t] * UNIT];

            for (j, item) in self.products().iter().enumerate() {
                d.qty[j] = item.demand[t];
                prefix[j] += d.qty[j];
                d.prefix[j] = prefix[j];
                let v = item.saved[t] * UNIT - price.stock[item.stock];
                d.value[1][j] = v;
                d.value[0][j] = v - price.truck[t] * item.weight;
            }
        }
        walk(&calendar[..days], [0; N], Plan::default(), 0, room, emit);
    }
}

#[derive(Clone, Copy)]
struct Date<const N: usize> {
    allowed: bool,
    qty: [i64; N],
    prefix: [i64; N],
    value: [[i64; N]; 2],
    fee: [i64; 2],
}

// Walk the calendar backwards. For each new demand the best
// available later date is already known. Include no delivery
// (zero savings) even when a stop is open.
fn walk<const N: usize>(
    dates: &[Date<N>],
    best: [i64; N],
    plan: Plan,
    score: i64,
    room: i64,
    emit: &mut impl FnMut(Plan, i64),
) {
    let Some((date, rest)) = dates.split_last() else {
        emit(plan, score);
        return;
    };
    let bit = 1 << rest.len();
    let mut value = score;

    for (q, v) in date.qty.iter().zip(best) {
        value += q * v;
    }
    walk(rest, best, plan, value, room, emit);

    for j in usize::from(!date.allowed)..2 {
        let mut next = plan;

        if j == 0 {
            next.cheap |= bit;
        } else {
            next.full |= bit;
        }

        let mut updated = best;
        let mut earned = score - date.fee[j];

        // Dropping this stop saves its fee. At most the prefix
        // demand can lose the improvement over later dates. Drop
        // stops from earliest to latest and these gains add because
        // the later options used in each bound are still open.
        // Dropping a stop never needs additional permitted dates.
        let mut loss = date.fee[j];

        for (k, v) in updated.iter_mut().enumerate() {
            let previous = *v;
            *v = (*v).max(date.value[j][k]);
            loss -= date.prefix[k] * (*v - previous);
            earned += date.qty[k] * *v;
        }

        if loss < room {
            walk(rest, updated, next, earned, room - loss.max(0), emit);
        }
    }
}
