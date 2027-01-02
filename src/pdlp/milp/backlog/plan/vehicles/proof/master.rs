//! A restricted packing LP suggests nonnegative tariffs for stock
//! and vehicle capacity. All reported bounds are recomputed by exact
//! repricing, independent of pivot accuracy or convergence.

use super::{Budget, CLIENTS, Class, PERIODS, PRODUCTS, Plan, Prices, ROUNDS, Trucks, UNIT};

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

        // The variables are amounts of candidate service plans.
        // Slack columns start in the basis. Each customer chooses
        // at most one plan, with each scarce resource priced once.
        // Reuse the same allocation across both classes and all
        // masks. Allow for slacks and two rounds of plan pairs.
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
                // Give the master an alternate plan when a scarce
                // resource prices the first choice out. Only the
                // strongest profit contributes to the exact bound.
                let mut plans = [(0, Plan::default()); 2];
                c.profiles(data.days, allow, prices, 1, |p, v| {
                    if v > plans[0].0 {
                        plans = [(v, p), plans[0]];
                    } else if v > plans[1].0 {
                        plans[1] = (v, p);
                    }
                });
                value -= plans[0].0;

                for (gain, plan) in plans {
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
