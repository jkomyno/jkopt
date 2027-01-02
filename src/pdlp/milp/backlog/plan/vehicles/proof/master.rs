//! A restricted packing LP suggests nonnegative tariffs for stock
//! and vehicle capacity. All reported bounds are recomputed by exact
//! repricing, independent of pivot accuracy or convergence.

use super::{
    Budget, CLIENTS, Class, Customer, PERIODS, PRODUCTS, Plan, Prices, ROUNDS, Trucks, UNIT,
};

const M: usize = CLIENTS + PRODUCTS + PERIODS;

type Row = [f64; M];

#[derive(Default)]
pub(super) struct Work {
    columns: Vec<Column>,
}

#[derive(Default, Clone, Copy)]
struct Column {
    profit: f64,
    a: Row,
}

struct Master {
    n: usize,
    inverse: [Row; M],
    quantity: Row,
    price: Row,
}

fn dot(a: &Row, b: &Row, n: usize) -> f64 {
    a[..n].iter().zip(b).map(|(a, b)| a * b).sum()
}

impl Master {
    fn new(n: usize, quantity: Row, columns: &mut Vec<Column>) -> Self {
        let mut inverse = [[0.; M]; M];

        for (i, row) in inverse.iter_mut().enumerate().take(n) {
            row[i] = 1.;
            columns.push(Column {
                profit: 0.,
                a: *row,
            });
        }
        Self {
            n,
            inverse,
            quantity,
            price: [0.; M],
        }
    }

    fn improve(&mut self, work: &Work, budget: &mut Budget<'_>) -> bool {
        if !budget.node() {
            return false;
        }

        for _ in 0..96 {
            let mut most = 1e-4;
            let mut enter = None;

            for c in &work.columns {
                let rc = c.profit - dot(&self.price, &c.a, self.n);

                if rc > most {
                    most = rc;
                    enter = Some(c);
                }
            }
            let Some(col) = enter else {
                return true;
            };

            let mut dist = f64::INFINITY;
            let mut jump = [0.; M];
            let mut pivot = 0;

            for (i, j) in jump.iter_mut().enumerate().take(self.n) {
                *j = dot(&self.inverse[i], &col.a, self.n);

                if *j > 1e-8 && self.quantity[i].max(0.) < dist * *j {
                    dist = self.quantity[i].max(0.) / *j;
                    pivot = i;
                }
            }

            if !dist.is_finite() {
                return false;
            }

            if !budget.step() {
                return false;
            }

            let mut r = self.inverse[pivot];

            for (j, x) in r.iter_mut().enumerate().take(self.n) {
                *x /= jump[pivot];
                self.price[j] += most * *x;
            }
            for (i, &d) in jump.iter().enumerate().take(self.n) {
                if d.abs() < 1e-12 || i == pivot {
                    continue;
                }
                for (j, &v) in r.iter().enumerate().take(self.n) {
                    self.inverse[i][j] -= d * v;
                }
                self.quantity[i] -= d * dist;
            }
            self.inverse[pivot] = r;
            self.quantity[pivot] = dist;
        }
        false
    }
}

impl Class {
    pub(super) fn price(
        &self,
        data: &Trucks,
        allow: u16,
        warm: Prices,
        work: &mut Work,
        budget: &mut Budget<'_>,
    ) -> Option<Prices> {
        let n = self.customers.len();
        let mut qty = [0.; M];
        qty[..n].fill(1.);
        let mut k = n;
        let mut goods = [None; PRODUCTS];
        let mut truck = [None; PERIODS];

        for (j, col) in goods.iter_mut().enumerate() {
            if self.demand[j] > self.supply[j] {
                qty[k] = self.supply[j] as f64;
                *col = Some(k);
                k += 1;
            }
        }

        // At most the smaller of stock and demand for each good
        // can use the vehicle. Remove rows already implied by the
        // goods and customer constraints.
        let volume = self.volumes(data.days);

        for (t, col) in truck.iter_mut().enumerate().take(data.days) {
            if allow & (1 << t) != 0 && data.capacity[t][0] < volume[t] {
                qty[k] = data.capacity[t][0] as f64;
                *col = Some(k);
                k += 1;
            }
        }

        // With no shared resource left, zero tariffs maximize
        // the bound. The caller still exhausts the profiles.
        if k == n {
            return Some(Prices::default());
        }

        if k == n + 1 {
            let resource = if let Some(j) = goods.iter().position(Option::is_some) {
                Resource::Stock(j)
            } else {
                Resource::Truck(truck.iter().position(Option::is_some)?)
            };
            return self.single(data, allow, resource, warm, budget);
        }

        // The variables are amounts of candidate service plans.
        // Slack columns start in the basis. Each customer chooses
        // at most one plan, with each scarce resource priced once.
        // Reuse the same allocation across both classes and all
        // masks. Allow for slacks and four choices per customer.
        work.columns.clear();
        work.columns.reserve(k + 4 * n);
        let mut lp = Master::new(k, qty, &mut work.columns);
        let mut best = Prices {
            bound: i64::MIN,
            ..Default::default()
        };

        for round in 0..ROUNDS {
            if !budget.step() || (budget.stop)() {
                return None;
            }

            // The suggested numbers can be arbitrarily inaccurate.
            // Nonnegative capped, integral tariffs always give a bound.
            let tick = |j: Option<usize>| {
                j.map_or(0, |i| {
                    (lp.price[i] * UNIT as f64)
                        .round()
                        .clamp(0., (1u64 << 31) as f64) as i64
                })
            };
            // The first pass priced all dates. Its tariffs often
            // already identify the plans relevant to a restricted
            // calendar. Omitted dates receive no capacity rebate.
            let mut prices = if round == 0 {
                warm
            } else {
                Prices {
                    stock: goods.map(tick),
                    truck: truck.map(tick),
                    bound: 0,
                }
            };

            let mut value = self.base * UNIT - prices.rebate(self, data, allow);
            let start = work.columns.len();

            for (i, c) in self.customers.iter().enumerate() {
                // A restricted calendar inherits prices from all dates.
                // Offer a wider first choice when a cheap date disappears.
                // A plan using only regular vehicles remains available even
                // if the price of every discounted truck rises.
                let first = round == 0;
                let count = if first && allow != (1 << data.days) - 1 {
                    4
                } else {
                    2
                };

                let mut top = [(0, Plan::default()); 4];
                let plans = &mut top[..count];
                let mut regular = (0, Plan::default());
                c.profiles(data.days, allow, prices, 1, |p, v| {
                    if first && p.cheap == 0 && v > regular.0 {
                        regular = (v, p);
                    }

                    if v > plans[count - 1].0 {
                        let j = plans.partition_point(|(gain, _)| *gain >= v);
                        plans.copy_within(j..count - 1, j + 1);
                        plans[j] = (v, p);
                    }
                });
                // Only the maximum contributes to the exact bound.
                value -= plans[0].0;

                if round + 1 == ROUNDS {
                    continue;
                }

                if plans.contains(&regular) {
                    regular.0 = 0;
                }
                for (gain, plan) in plans.iter().copied().chain([regular]) {
                    if gain == 0 {
                        break;
                    }

                    let usage = c.usage(data.days, plan, prices);
                    let mut col = Column {
                        profit: usage.profit as f64,
                        ..Default::default()
                    };
                    col.a[i] = 1.;

                    for (j, k) in goods.iter().enumerate() {
                        if let Some(index) = k {
                            col.a[*index] = usage.goods[j] as f64;
                        }
                    }
                    for (t, k) in truck.iter().enumerate() {
                        if let Some(index) = k {
                            col.a[*index] = usage.volume[t] as f64;
                        }
                    }
                    if col.profit - dot(&lp.price, &col.a, lp.n) > 1e-4 {
                        work.columns.push(col);
                    }
                }
            }

            if value > best.bound {
                prices.bound = value;
                best = prices;
            }

            if work.columns.len() == start || !lp.improve(work, budget) {
                break;
            }
        }

        Some(best)
    }
}

// A single shared resource has a scalar price. At each price,
// independent best plans give the bound and a supporting line.
// The two lines of opposite slope bracket a maximizing price.
// No matrix or simplex pivots are needed.
#[derive(Clone, Copy)]
enum Resource {
    Stock(usize),
    Truck(usize),
}

#[derive(Clone, Copy)]
struct Quote {
    tick: i64,
    value: i64,
    slope: i64,
}

impl Class {
    fn single(
        &self,
        data: &Trucks,
        allow: u16,
        resource: Resource,
        warm: Prices,
        budget: &mut Budget<'_>,
    ) -> Option<Prices> {
        let mut best = Prices {
            bound: i64::MIN,
            ..Default::default()
        };

        let mut quote = |tick: i64| -> Option<Quote> {
            if !budget.step() || (budget.stop)() {
                return None;
            }

            let mut price = Prices::default();
            let cap = match resource {
                Resource::Stock(j) => {
                    price.stock[j] = tick;
                    self.supply[j]
                }
                Resource::Truck(t) => {
                    price.truck[t] = tick;
                    data.capacity[t][0]
                }
            };

            let mut value = self.base * UNIT - cap * tick;
            let mut slope = -cap;

            for c in &self.customers {
                let (gain, used) = match resource {
                    Resource::Stock(j) => c.stock(data.days, allow, j, tick),
                    Resource::Truck(t) => {
                        let mut top = (0, Plan::default());
                        c.profiles(data.days, allow, price, 1, |p, gain| {
                            if gain > top.0 {
                                top = (gain, p);
                            }
                        });
                        (top.0, c.usage(data.days, top.1, price).volume[t])
                    }
                };
                value -= gain;
                slope += used;
            }

            if value > best.bound {
                best = Prices {
                    bound: value,
                    ..price
                };
            }

            Some(Quote { tick, value, slope })
        };

        let tick = match resource {
            Resource::Stock(j) => warm.stock[j],
            Resource::Truck(t) => warm.truck[t],
        };

        let seed = quote(tick)?;
        // A price from the full calendar can be optimal for a
        // restricted calendar too. Its slope tells us which half
        // of the price range still needs a supporting line.
        let (mut left, mut right) = if seed.slope > 0 && tick < 1 << 31 {
            (seed, quote(1 << 31)?)
        } else if seed.slope < 0 && tick > 0 {
            (quote(0)?, seed)
        } else {
            return Some(best);
        };

        for _ in 2..ROUNDS {
            if left.slope <= 0 || right.slope >= 0 || right.tick - left.tick <= 1 {
                break;
            }

            let intercept =
                |q: Quote| i128::from(q.value) - i128::from(q.slope) * i128::from(q.tick);
            let mid = (intercept(right) - intercept(left))
                .div_euclid(i128::from(left.slope - right.slope));

            let x = mid.clamp(i128::from(left.tick + 1), i128::from(right.tick - 1)) as i64;
            let trial = quote(x)?;

            if trial.slope > 0 {
                left = trial;
            } else if trial.slope < 0 {
                right = trial;
            } else {
                break;
            }
        }

        Some(best)
    }
}

// A stock price is independent of the delivery date. Savings
// decrease over time, so each order uses the next stop or stays
// unserved. A final stop on day t earns the positive savings on
// just the interval since the preceding stop. Keep the best value
// through each prefix and how much of the priced stock it uses.
impl Customer {
    pub(super) fn stock(&self, days: usize, allow: u16, pool: usize, tick: i64) -> (i64, i64) {
        let mut best = [(0, 0); PERIODS + 1];

        for t in 0..days {
            let mut fee = self.fee[1][t];

            if allow & (1 << t) != 0 {
                fee = fee.min(self.fee[0][t]);
            }
            let mut gain = -fee * UNIT;
            let mut used = 0;
            let mut end = (i64::MIN, 0);

            for s in (0..=t).rev() {
                for p in self.products() {
                    let mut rate = p.saved[t] * UNIT;

                    if p.stock == pool {
                        rate -= tick;

                        if rate > 0 {
                            used += p.demand[s];
                        }
                    }
                    gain += rate.max(0) * p.demand[s];
                }
                let candidate = best[s].0 + gain;

                if candidate >= end.0 {
                    end = (candidate, best[s].1 + used);
                }
            }
            // Prefer omitting the latest stop on ties, as in profiles.
            best[t + 1] = if end.0 > best[t].0 { end } else { best[t] };
        }
        best[days]
    }
}
