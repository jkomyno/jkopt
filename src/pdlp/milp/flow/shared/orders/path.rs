//! Choose setup dates from last to first. A state keeps just the
//! next setup of each product and the overload at the next date.
//! Only the first two possible dates of a previous setup affect the
//! charge for that overload. Equal states can share the cheaper suffix.

use super::{HIGH, ITEMS, Model, PERIODS, Prices, SCALE};

const WORK: usize = 1 << 21;

#[derive(Clone, Copy, Default)]
struct State {
    next: [u8; ITEMS],
    pending: u32,
    cost: i64,
    // During a depth-first proof there are no links to recover.
    // Reuse the parent index for the number of dates still open.
    parent: u16,
}

#[derive(Clone, Copy, Default)]
struct Link {
    mask: u16,
    parent: u16,
}

#[derive(Clone, Copy, Default)]
struct Toggle {
    penalty: i64,
    change: i32,
    item: u8,
}

struct Search<'a> {
    model: &'a Model,
    prices: &'a Prices,
    table: Vec<State>,
    width: usize,
    batch: usize,
    probing: bool,
    limit: i64,
    discarded: i64,
    period: usize,
    m: usize,
    actions: [Toggle; ITEMS],
    stop: &'a dyn Fn() -> bool,
    fuel: usize,
}

impl Search<'_> {
    // Dropped prefixes could be optimal. Record the cheapest drop
    // over all layers, even if a later layer has a higher cutoff.
    fn trim(&mut self) {
        self.table
            .sort_unstable_by_key(|s| (u128::from_le_bytes(s.next), s.pending, s.cost));
        // For the same future setup dates, an earlier prefix pays
        // a nonnegative amount per displaced unit. A cheaper suffix
        // with no more excess always dominates.
        let mut last = [0; ITEMS];
        let mut best = HIGH;
        self.table.retain(|s| {
            if s.next != last {
                last = s.next;
                best = HIGH;
            }
            if s.cost >= best {
                false
            } else {
                best = s.cost;
                true
            }
        });

        if self.table.len() > self.width {
            let (_, next, _) = self
                .table
                .select_nth_unstable_by_key(self.width, |s| s.cost);
            self.limit = next.cost;
            self.discarded = self.discarded.min(self.limit);
            self.table.truncate(self.width);
        }
    }

    fn extend(&mut self, old: &State, s: State, load: i32, top: usize) -> Option<()> {
        self.fuel = self.fuel.checked_sub(1)?;

        if self.fuel.is_multiple_of(4096) && (self.stop)() {
            return None;
        }
        let t = self.period;
        let capacity = self.model.capacity[t] as i32;
        let over = load - capacity;
        let rate = self.prices.toll[t];
        let fee = if over < 0 {
            i64::from(-over) * rate
        } else {
            i64::from(over) * (self.prices.minimum[t] * SCALE - rate)
        };

        if (t != 0 || over + old.pending as i32 <= 0) && s.cost + fee < self.limit {
            let extra = if old.pending == 0 {
                Some(0)
            } else {
                self.prices
                    .additional(self.model, t, &old.next[..self.m], &s.next)
            };
            if let Some(price) = extra {
                let cost = s.cost + fee + price * i64::from(old.pending);

                if cost < self.limit {
                    self.table.push(State {
                        cost,
                        pending: over.max(0) as u32,
                        ..s
                    });

                    if self.table.len() == self.batch {
                        if self.probing {
                            return None;
                        }
                        self.trim();
                    }
                }
            }
        }
        // Assign every reversal set to its largest index, once.
        for i in 0..top {
            let action = self.actions[i];
            let cost = s.cost + action.penalty;

            if cost >= self.limit {
                continue;
            }

            let key = usize::from(action.item);
            let mut next = State { cost, ..s };
            next.next[key] = if usize::from(s.next[key]) == t {
                old.next[key]
            } else {
                t as u8
            };
            self.extend(old, next, load + action.change, i)?;
        }
        Some(())
    }

    // Every retained child costs strictly less than the cutoff. Emptying the
    // stack excludes all cheaper paths. A complete one rules out using
    // this relaxation to certify the plan. Hitting a limit proves neither.
    fn excludes(&mut self, root: State) -> Option<bool> {
        self.table.push(State {
            parent: self.period as u16,
            ..root
        });

        while let Some(state) = self.table.pop() {
            if state.parent == 0 {
                return Some(false);
            }

            if WORK - self.fuel >= WORK / 64 {
                return None;
            }
            self.period = usize::from(state.parent) - 1;
            self.start(&state, self.period)?;
        }
        Some(true)
    }

    fn start(&mut self, old: &State, index: usize) -> Option<()> {
        let t = self.period;
        // The first-period knapsack prepaid a minimum charge.
        // Restore the selected marginal costs before repricing that
        // period. This partial sum can be negative until all choices
        // are known. An impossible skip must still be excluded.
        let mut cost = old.cost;

        if t == 0 {
            cost -= self.prices.head;
        }

        let mut next = old.next;
        let mut load = 0;
        let mut top = 0;

        for (j, date) in next.iter_mut().enumerate().take(self.m) {
            let a = self
                .prices
                .at(j, t, usize::from(old.next[j]), self.model.capacity.len());
            cost += i64::from(a.credit);
            let weight = a.load as i32;
            let open = a.difference < 0;

            if open {
                load += weight;
                *date = t as u8;
            }

            let penalty = a.difference.abs();

            if penalty != HIGH && cost + penalty < self.limit {
                self.actions[top] = Toggle {
                    penalty,
                    change: if open { -weight } else { weight },
                    item: j as u8,
                };

                top += 1;
            }
        }

        // Start from the cheaper choices. Only a switch whose
        // extra cost fits the gap can be reversed.
        self.extend(
            old,
            State {
                cost,
                next,
                parent: index as u16,
                pending: 0,
            },
            load,
            top,
        )
    }
}

pub(super) struct Pass {
    pub(super) lower: i64,
    // A surviving path bounds the best possible result of a wider
    // search in this relaxation. It need not be feasible as an order.
    pub(super) relaxed_upper: i64,
    pub(super) plan: Option<[u16; PERIODS]>,
}

// All transitions have nonnegative cost. Excluding branches that
// meet the incumbent or the local cutoff is therefore safe for the
// smaller of the two, including when a whole layer is excluded.
pub(super) fn run(
    model: &Model,
    prices: &Prices,
    width: usize,
    upper: i64,
    trace: bool,
    stop: &dyn Fn() -> bool,
) -> Option<Pass> {
    let n = model.capacity.len();
    let m = model.lots.len() / n;
    // A strict improvement saves at least one full cost unit.
    let limit = if upper == HIGH {
        HIGH
    } else {
        (upper - 1) * SCALE + 1 - prices.base
    };

    // On short horizons there are fewer chances for different paths to
    // share a suffix. Try the proof with a small stack before reserving
    // two full layers. Keep the same total transition budget on fallback.
    let probing = !trace && upper != HIGH && n <= m && width >= 8;
    let batch = width + width / 2 + 1;
    let initial = if probing { width / 4 } else { batch };
    let root = State {
        next: [n as u8; ITEMS],
        ..State::default()
    };

    let mut search = Search {
        model,
        prices,
        width,
        batch: initial,
        probing,
        limit,
        discarded: limit,
        table: Vec::with_capacity(initial),
        period: n,
        m,
        actions: [Toggle::default(); ITEMS],
        stop,
        fuel: WORK,
    };

    if probing {
        if stop() {
            return None;
        }

        if let Some(excluded) = search.excludes(root) {
            return excluded.then_some(Pass {
                lower: upper,
                plan: None,
                relaxed_upper: HIGH,
            });
        }

        if stop() {
            return None;
        }

        search.probing = false;
        search.batch = batch;
        search.table.clear();
        search.table.reserve_exact(batch);
    }

    let mut links = if trace {
        vec![Link::default(); width * n]
    } else {
        Vec::new()
    };

    let mut layer = Vec::with_capacity(width);
    layer.push(root);

    for t in (0..n).rev() {
        if stop() {
            return None;
        }

        search.period = t;
        search.limit = limit;
        search.table.clear();

        for (index, old) in layer.iter().enumerate() {
            if old.cost >= search.limit {
                continue;
            }
            search.start(old, index)?;
        }
        search.trim();
        layer.clear();
        layer.extend_from_slice(&search.table);

        if layer.is_empty() {
            break;
        }

        if trace {
            for (s, link) in layer.iter().zip(&mut links[t * width..]) {
                let mut mask = 0;

                for (j, &next) in s.next[..m].iter().enumerate() {
                    if usize::from(next) == t {
                        mask |= 1 << j;
                    }
                }

                *link = Link {
                    mask,
                    parent: s.parent,
                };
            }
        }
    }

    let best = layer.iter().enumerate().min_by_key(|(_, s)| s.cost);
    let delta = best.map_or(search.discarded, |(_, s)| s.cost.min(search.discarded));

    if delta == HIGH {
        return None;
    }

    // With switches fixed, the remaining network has an integral
    // optimum. Round up the bound only after adding back the base.
    let rounded = |cost: i64| (prices.base + cost + SCALE - 1).max(0) / SCALE;
    let lower = rounded(delta);
    let relaxed_upper = best.map_or(HIGH, |(_, s)| rounded(s.cost));
    let plan = if trace {
        best.map(|(mut i, _)| {
            let mut masks = [0; PERIODS];

            for t in 0..n {
                let link = links[t * width + i];
                masks[t] = link.mask;
                i = usize::from(link.parent);
            }
            masks
        })
    } else {
        None
    };

    Some(Pass {
        lower,
        plan,
        relaxed_upper,
    })
}
