//! After pricing each group independently, list only schedules
//! whose optimistic cost is below the outstanding global cutoff.
//! Each price vector supplies another additive test at every depth.

use super::{Budget, CLIENTS, Class, Plan, Prices, Trucks, UNIT, assign::Assignment};

const STOCK: [i64; 4] = [6, 7, 9, 10];
const TRUCK: usize = 5;
const TESTS: usize = 1 + super::PRODUCTS * STOCK.len() + super::PERIODS * TRUCK;

type Bills = [i64; TESTS];

struct OptionCost {
    plan: Plan,
    // Index into Screen::losses. At most CLIENTS * 1025 * TESTS
    // entries are appended between resets.
    first: u32,
}

#[derive(Default)]
struct Line {
    customer: usize,
    later: u16,
    choices: std::ops::Range<usize>,
}

// The screen enumerates visits. Delay billing and splitting
// regular loads until the assignment reaches the flow search.
pub(super) struct Candidate {
    pub(super) price: i64,
    pub(super) stops: [Plan; CLIENTS],
}

impl Candidate {
    pub(super) fn assignment(&self) -> Assignment {
        Assignment {
            stops: self.stops,
            ..Default::default()
        }
    }
}

#[derive(Default)]
pub(super) struct Screen {
    lines: [Line; CLIENTS],
    // All the choices in a pass use the same set of tariffs. A
    // stock-only pass can need just one or five of them.
    losses: Vec<i64>,
    options: Vec<OptionCost>,
}

impl Screen {
    fn scenarios<'a>(
        model: &Class,
        data: &Trucks,
        allow: u16,
        prices: &'a mut [Prices; TESTS],
    ) -> &'a [Prices] {
        let base = prices[0];
        let mut len = 1;

        for (j, &stock) in base.stock.iter().enumerate() {
            if stock > 0 {
                for factor in STOCK {
                    let mut p = base;
                    p.stock[j] = stock * factor / 8;
                    prices[len] = p;
                    len += 1;
                }
            }
        }

        for t in 0..data.days {
            if allow & (1 << t) == 0 {
                continue;
            }

            let rate = model.customers.iter().map(|c| c.fee[0][t]).min().unwrap() * UNIT
                / data.capacity[t][0].max(1);

            let stock = base.truck[t];
            let changes: [i64; TRUCK] = [
                0,
                stock / 2,
                stock + rate / 4,
                stock + rate * 3 / 4,
                stock + rate * 2,
            ];

            for v in changes {
                let mut p = base;
                p.truck[t] = v;
                prices[len] = p;
                len += 1;
            }
        }

        &prices[..len]
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn list(
        &mut self,
        data: &Trucks,
        side: usize,
        allow: u16,
        price: Prices,
        cutoff: i64,
        answers: &mut Vec<Candidate>,
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        let model = &data.classes[side];

        answers.clear();

        let slack = cutoff - price.bound;

        if slack <= 0 {
            return Some(());
        }

        // Extra tariff tests only guide the search. Skip individually
        // redundant truck capacities, keeping the original price vector.
        let volume = model.volumes(data.days);
        let mut constrained = allow;

        for (t, row) in data.capacity.iter().enumerate().take(data.days) {
            if volume[t] <= row[0] {
                constrained &= !(1 << t);
            }
        }

        let mut storage = [price; TESTS];
        let prices = Self::scenarios(model, data, constrained, &mut storage);
        let k = prices.len();
        let mut start = [0; TESTS];

        // Count each pass over the retained plans at a new tariff.
        for _ in 0..k {
            if !budget.step() {
                return None;
            }
        }

        for (b, &p) in start.iter_mut().zip(prices) {
            *b = model.base * UNIT - p.rebate(model, data, allow);
        }

        let n = model.customers.len();
        let lines = &mut self.lines[..n];
        let losses = &mut self.losses;
        losses.clear();
        // Reserve four choices per customer, as for individual
        // small vectors. Most customers never need more room.
        losses.reserve(4 * n * k);
        let options = &mut self.options;
        options.clear();
        options.reserve(4 * n);

        for (i, (c, line)) in model.customers.iter().zip(lines.iter_mut()).enumerate() {
            if (budget.stop)() {
                return None;
            }

            // A full-price visit is dominated wherever a cheaper
            // assigned vehicle has room for every order already due.
            // Switching frees a regular vehicle and can only help
            // satisfy the required discounted dates.
            let mut dominated = allow & !constrained;

            for t in 0..data.days {
                if c.fee[0][t] > c.fee[1][t] {
                    dominated &= !(1 << t);
                }
            }

            let mut max = 0;
            line.customer = i;
            let begin = options.len();
            // Most customers need very few plans. While finding the
            // maximum, save contenders that can still fit the margin.
            // If the buffer fills, enumerate again with the final
            // maximum. A larger slate must never be truncated.
            let mut short = [(Plan::default(), 0); 32];
            let mut len = 0usize;
            c.profiles(data.days, allow, price, slack, |plan, gain| {
                max = max.max(gain);

                if max - gain >= slack || plan.full & dominated != 0 {
                    return;
                }

                if let Some(slot) = short.get_mut(len) {
                    *slot = (plan, gain);
                }
                len += 1;
            });
            // A plan losing the entire remaining margin even with the
            // other groups chosen independently can be removed before
            // testing alternate tariffs. Recompute the best remaining
            // plan at every tariff, including unfavorable negative gains.
            let mut top = [i64::MIN; TESTS];
            let mut push = |plan: Plan, gain| {
                if plan.full & dominated != 0 || max - gain >= slack || options.len() - begin > 1024
                {
                    return;
                }

                let first = losses.len() as u32;

                for (j, &p) in prices.iter().enumerate() {
                    let v = if j == 0 {
                        gain
                    } else {
                        c.evaluate(data.days, plan, p)
                    };
                    top[j] = top[j].max(v);
                    losses.push(v);
                }

                options.push(OptionCost { plan, first });
            };

            if let Some(plans) = short.get(..len) {
                for &(plan, gain) in plans {
                    push(plan, gain);
                }
            } else {
                c.profiles(data.days, allow, price, slack, push);
            }

            if options.len() - begin > 1024 {
                return None;
            }

            line.choices = begin..options.len();

            if line.choices.is_empty() {
                return Some(());
            }

            for (bound, v) in start.iter_mut().zip(top).take(k) {
                *bound -= v;
            }

            for cost in &options[line.choices.clone()] {
                for (v, &max) in losses[cost.first as usize..].iter_mut().zip(&top).take(k) {
                    *v = max - *v;
                }
            }
        }

        for line in &mut *lines {
            let slice = &mut options[line.choices.clone()];
            let mut size = 0;

            for i in 0..slice.len() {
                let first = slice[i].first as usize;

                if (0..k).all(|j| losses[first + j] + start[j] < cutoff) {
                    slice.swap(size, i);
                    size += 1;
                }
            }

            line.choices.end = line.choices.start + size;
            slice[..size].sort_unstable_by_key(|c| losses[c.first as usize]);

            if line.choices.is_empty() {
                return Some(());
            }
        }

        lines.sort_unstable_by_key(|l| l.choices.len());
        // Assign every unused designated truck to class zero. A
        // joint schedule now belongs to exactly one mask, determined
        // by the dates on which class one actually uses the truck.
        // Price class one first so an impossible mask also skips the
        // larger class. Record dates still available after each line.
        let required = if side == 1 { allow } else { 0 };
        let mut possible = 0;

        for line in lines.iter_mut().rev() {
            line.later = possible;

            if required != 0 {
                for cost in &options[line.choices.clone()] {
                    possible |= cost.plan.cheap;
                }
            }
        }
        if required & !possible != 0 {
            return Some(());
        }

        let mut walk = Walk {
            answers,
            cutoff,
            k,
            visits: 0,
            truck: k - TRUCK * constrained.count_ones() as usize,
            allocation: [Plan::default(); CLIENTS],
            budget,
            model,
            data,
            allow,
            prices,
            losses,
            options,
            constrained,
        };
        walk.visit(lines, &start, required)?;
        answers.sort_unstable_by_key(|s| s.price);
        Some(())
    }
}

struct Walk<'a, 'b> {
    answers: &'a mut Vec<Candidate>,
    cutoff: i64,
    k: usize,
    visits: usize,
    truck: usize,
    budget: &'a mut Budget<'b>,
    model: &'a Class,
    data: &'a Trucks,
    allow: u16,
    prices: &'a [Prices],
    losses: &'a [i64],
    options: &'a [OptionCost],
    constrained: u16,
    allocation: [Plan; CLIENTS],
}

impl Walk<'_, '_> {
    // Decreases and increases can interact. Try all individually
    // preferred rates together, computing the entire bill afresh.
    fn joint(&mut self, cost: &Bills) -> Option<i64> {
        let mut start = 1;
        let mut changes = 0;
        let mut choose = |n| {
            let mut best = 0;

            for k in start..start + n {
                if cost[k] > cost[best] {
                    best = k;
                }
            }
            start += n;
            changes += usize::from(best != 0);
            self.prices[best]
        };

        let mut trial = self.prices[0];

        for (j, v) in trial.stock.iter_mut().enumerate() {
            if *v > 0 {
                *v = choose(STOCK.len()).stock[j];
            }
        }

        for (t, v) in trial.truck.iter_mut().enumerate().take(self.data.days) {
            if self.constrained & (1 << t) != 0 {
                *v = choose(TRUCK).truck[t];
            }
        }

        if changes < 2 {
            return Some(cost[0]);
        }

        if !self.budget.step() {
            return None;
        }
        let mut price = self.model.base * UNIT - trial.rebate(self.model, self.data, self.allow);

        for (c, &plan) in self.model.customers.iter().zip(&self.allocation) {
            price -= c.evaluate(self.data.days, plan, trial);
        }
        Some(price)
    }

    fn visit(&mut self, lines: &[Line], cost: &Bills, required: u16) -> Option<()> {
        let Some((line, other)) = lines.split_first() else {
            let price = combine(&cost[..self.k], self.truck);

            if price >= self.cutoff {
                return Some(());
            }
            let price = price.max(self.joint(cost)?);

            if price >= self.cutoff {
                return Some(());
            }
            self.answers.push(Candidate {
                price,
                stops: self.allocation,
            });
            return (self.answers.len() <= 50000).then_some(());
        };

        let mut next = [0; TESTS];

        'p: for p in &self.options[line.choices.clone()] {
            self.visits += 1;

            if self.visits > 4_000_000 || (self.visits.is_multiple_of(1024) && (self.budget.stop)())
            {
                return None;
            }
            let loss = &self.losses[p.first as usize..];

            if loss[0] + cost[0] >= self.cutoff {
                break;
            }

            let missing = required & !p.plan.cheap;

            if missing & !line.later != 0 {
                continue;
            }

            for ((out, c), delta) in next.iter_mut().zip(cost).zip(loss).take(self.k) {
                let v = c + delta;

                if v >= self.cutoff {
                    continue 'p;
                }

                *out = v;
            }
            self.allocation[line.customer] = p.plan;
            self.visit(other, &next, missing)?;
        }
        Some(())
    }
}

// Once every visit is fixed, simultaneous capacity tariff increases
// lose at least the sum of the separate losses in savings. For each
// demand only a unique favorite date can lose anything on its own.
// For decreases the gain is the largest gain among individual dates,
// at most their sum. The rebates are linear. Stock changes on different
// products are independent. Never add changes with opposite signs.
fn combine(cost: &[i64], truck: usize) -> i64 {
    let base = cost[0];
    let mut stock = base;
    let mut increase = base;
    let mut decrease = base;

    for &[a, b, c, d] in cost[1..truck].as_chunks::<4>().0 {
        stock += a.max(b).max(c).max(d).max(base) - base;
    }
    for &[a, b, c, d, e] in cost[truck..].as_chunks::<5>().0 {
        decrease += a.max(b).max(base) - base;
        increase += c.max(d).max(e).max(base) - base;
    }
    stock.max(increase).max(decrease)
}

#[test]
fn same_direction_prices_bound_every_fixed_stop_plan() {
    // All four demands can wait for any of the later visits.
    // Test inactive dates, tied best dates and several stock pools.
    for seed in 0..96 {
        let mut data = super::tests::single_date(seed);
        data.days = 4;
        let mut customer = super::Customer {
            count: 3,
            ..Default::default()
        };

        let mut base = Prices::default();

        for (j, u) in customer.items.iter_mut().enumerate().take(3) {
            u.stock = j % 2;
            u.weight = j as i64 + 1;
            base.stock[u.stock] = seed * 11;

            for k in 0..4 {
                u.demand[k] = (seed + 3 * k as i64 + j as i64) % 4;
                u.saved[k] = 2 + (seed + 2 * k as i64 + j as i64) % 8;
                base.truck[k] = (seed * 37 + 3 * k as i64) % 512;
            }
        }

        let model = &data.classes[0];
        let allow = 15;
        let mut storage = [base; TESTS];
        let tests = Screen::scenarios(model, &data, allow, &mut storage);
        let truck = tests.len() - 4 * TRUCK;
        customer.profiles(4, allow, base, i64::MAX, |plan, _| {
            let bill = |p: Prices| -p.rebate(model, &data, allow) - customer.evaluate(4, plan, p);
            let costs = tests.iter().copied().map(bill).collect::<Vec<_>>();
            let bound = combine(&costs, truck);
            assert!(costs.iter().all(|&b| b <= bound));
            let select = |first: usize, len: usize| {
                let j = (first..first + len)
                    .chain([0])
                    .max_by_key(|&j| costs[j])
                    .unwrap();
                tests[j]
            };

            let mut up = base;
            let mut down = base;
            let mut stock = base;

            for k in 0..4 {
                let start = truck + k * TRUCK;
                up.truck[k] = select(start + 2, 3).truck[k];
                down.truck[k] = select(start, 2).truck[k];
            }

            if truck > 1 {
                stock.stock[0] = select(1, 4).stock[0];
                stock.stock[1] = select(5, 4).stock[1];
            }
            assert!(bound <= bill(up).max(bill(down)).max(bill(stock)));
        });
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{budget, single_date};
    use super::*;

    #[test]
    fn small_and_large_plan_lists_include_every_profitable_calendar() {
        let mut data = single_date(14);
        let mut screen = Screen::default();
        let mut answers = Vec::new();

        for days in 3..=7 {
            data.days = days;

            for capacity in &mut data.capacity[..days] {
                capacity[0] = 1;
            }
            // With a loose cutoff all three choices per day survive.
            // This crosses both the local buffer and the search limit.
            let result = screen.list(
                &data,
                0,
                (1 << days) - 1,
                Prices::default(),
                i64::MAX / 4,
                &mut answers,
                &mut budget(),
            );

            if days == 7 {
                assert!(result.is_none());
                continue;
            }

            result.unwrap();
            let plans = answers
                .iter()
                .map(|a| {
                    let p = a.stops[0];
                    assert_eq!(p.full & p.cheap, 0);
                    (p.full, p.cheap)
                })
                .collect::<std::collections::BTreeSet<_>>();
            assert_eq!(plans.len(), 3_usize.pow(days as u32));
            assert_eq!(answers.len(), plans.len());
        }
    }

    #[test]
    fn only_usable_stock_needs_space_on_the_discount_vehicle() {
        let mut data = single_date(14);
        assert_eq!(data.classes[0].volume(), 4);
        let mut screen = Screen::default();
        let mut answers = Vec::new();

        for (capacity, trials) in [(3, 1 + TRUCK), (4, 1), (5, 1), (6, 1)] {
            if capacity == 6 {
                data.classes[0].customers[0].fee[0][0] = 42;
            }
            data.capacity[0][0] = capacity;
            let mut prices = Prices::default();
            prices.truck[0] = 1;
            screen
                .list(
                    &data,
                    0,
                    1,
                    prices,
                    i64::MAX / 4,
                    &mut answers,
                    &mut budget(),
                )
                .unwrap();
            assert_eq!(screen.losses.len(), screen.options.len() * trials);
            let mut choices = answers
                .iter()
                .map(|a| {
                    let p = a.stops[0];
                    (p.cheap, p.full)
                })
                .collect::<Vec<_>>();
            choices.sort_unstable();

            if capacity == 3 || capacity == 6 {
                assert_eq!(choices, [(0, 0), (0, 1), (1, 0)]);
            } else {
                assert_eq!(choices, [(0, 0), (1, 0)]);
            }
        }
    }
}
