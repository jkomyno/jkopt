//! Directed series and parallel composition with fixed opening prices.
//! Ignoring capacities gives a lower bound. Keep enough information
//! to recover a flow attaining it when the cheapest routes have room.

mod capacity;

use super::Network;

#[derive(Clone, Copy)]
struct Edge {
    // Original flow column receiving the component's inflow.
    column: usize,
    minimum: i32,
    // Outflow equals inflow minus internal net demand.
    demand: i32,
    cost: u32,
    extra: u32,
    // Excess over the minimum attainable for the quoted surcharge.
    // Negative when even the minimum has no such realization.
    spare: i32,
}

enum Split {
    Series { net: i32 },
    Parallel { left_min: i32, right_max: i32 },
}

struct Step {
    left: usize,
    right: usize,
    split: Split,
}

impl Step {
    fn restore(&self, x: &mut [f64]) {
        let limit = match self.split {
            Split::Parallel { right_max, .. } => right_max,
            _ => 0,
        };
        self.restore_limit(x, limit)
    }

    fn restore_limit(&self, x: &mut [f64], limit: i32) {
        let amount = x[self.left] as i32;
        let right = match self.split {
            Split::Series { net } => amount - net,
            Split::Parallel { left_min, .. } => {
                let sent = (amount - left_min).min(limit);
                x[self.left] = (amount - sent) as f64;
                sent
            }
        };
        x[self.right] = right as f64;
    }
}

impl Edge {
    fn parallel(&mut self, b: Self, history: &mut Vec<Step>) {
        // Both components must receive their minima. If either charges
        // for excess, sending it all along a cheapest branch is optimal.
        // On a price tie prefer more room. Two free branches may share it.
        let free = self.extra == 0 && b.extra == 0;
        let right = b.extra < self.extra || (b.extra == self.extra && b.spare > self.spare);
        let right_max = b.minimum + if free || right { b.spare } else { 0 };
        history.push(Step {
            left: self.column,
            right: b.column,
            split: Split::Parallel {
                left_min: self.minimum,
                right_max,
            },
        });

        if self.spare < 0 || b.spare < 0 {
            self.spare = -1;
        } else if free {
            self.spare += b.spare;
        } else if right {
            self.spare = b.spare;
        }
        self.minimum += b.minimum;
        self.demand += b.demand;
        self.cost += b.cost;
        self.extra = self.extra.min(b.extra);
    }

    fn series(self, balance: i32, b: Self, history: &mut Vec<Step>) -> Self {
        let net = self.demand + balance;
        let minimum = self.minimum.max(net + b.minimum);
        let left = minimum - self.minimum;
        let right = minimum - net - b.minimum;
        let cost = self.cost
            + b.cost
            + if left != 0 { self.extra } else { 0 }
            + if right != 0 { b.extra } else { 0 };
        history.push(Step {
            left: self.column,
            right: b.column,
            split: Split::Series { net },
        });

        Self {
            column: self.column,
            minimum,
            demand: net + b.demand,
            cost,
            extra: self.cost + b.cost + self.extra + b.extra - cost,
            spare: (self.spare - left).min(b.spare - right).max(-1),
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Side {
    count: u16,
    // Removing an edge cancels its index in the xor. When only
    // one edge remains the index is available without a search.
    index: u16,
}

impl Side {
    fn insert(&mut self, i: usize) {
        self.count += 1;
        self.index ^= i as u16;
    }

    fn remove(&mut self, i: usize) {
        self.count -= 1;
        self.index ^= i as u16;
    }
}

#[derive(Clone, Copy, Default)]
struct Junction {
    input: Side,
    output: Side,
}

impl Junction {
    fn reducible(self) -> bool {
        self.input.count == 1 && self.output.count == 1
    }
}

impl Network {
    pub(super) fn series(&self, stop: &impl Fn() -> bool) -> Option<(u64, Option<Vec<f64>>)> {
        let n = self.balance.len();

        if self.arcs.len() > 2048 || n > 512 {
            return None;
        }

        // At most 2,048 fees and capacities of 10^6 each. Even
        // their sums fit in a signed word. The 512 balances bound
        // every internal demand and minimum by 512 * 10^6. An
        // impossible spare is clamped to -1 after each subtraction.
        let mut cost: Vec<_> = self
            .arcs
            .iter()
            .map(|arc| Edge {
                column: arc.flow,
                minimum: 0,
                demand: 0,
                cost: 0,
                extra: arc.cost as u32,
                spare: arc.capacity as i32,
            })
            .collect();

        let mut history = Vec::with_capacity(self.arcs.len());

        let mut nodes = vec![Junction::default(); n];

        let mut dest = vec![n; self.arcs.len()];
        // Each live path keeps an original outgoing edge at its
        // source. Only its destination changes under contraction.
        let direct = |u: usize, v: usize, dest: &[usize]| {
            self.outgoing(u).iter().copied().find(|&k| dest[k] == v)
        };

        for u in 0..n {
            if stop() {
                return None;
            }

            for &i in self.outgoing(u) {
                let v = self.arcs[i].to;

                if let Some(k) = direct(u, v, &dest) {
                    let edge = cost[i];
                    cost[k].parallel(edge, &mut history);
                } else {
                    dest[i] = v;
                    nodes[u].output.insert(i);
                    nodes[v].input.insert(i);
                }
            }
        }

        let mut queue = Vec::with_capacity(n);
        queue.extend((0..n).filter(|&v| nodes[v].reducible()));

        while let Some(mid) = queue.pop() {
            if stop() {
                return None;
            }

            let i = nodes[mid].input.index as usize;
            let j = nodes[mid].output.index as usize;
            let u = self.arcs[i].from;
            let v = dest[j];

            if u == v {
                return None;
            }

            let edge = cost[i].series(self.balance[mid] as i32, cost[j], &mut history);
            dest[j] = n;
            nodes[v].input.remove(j);

            if let Some(k) = direct(u, v, &dest) {
                cost[k].parallel(edge, &mut history);
                dest[i] = n;
                nodes[u].output.remove(i);

                // Only a parallel merge reduces a surviving degree.
                // Neither endpoint could be queued before this merge.
                for vertex in [u, v] {
                    if nodes[vertex].reducible() {
                        queue.push(vertex);
                    }
                }
            } else {
                cost[i] = edge;
                dest[i] = v;
                nodes[v].input.insert(i);
            }
        }

        let mut remaining = dest.iter().enumerate().filter(|&(_, &v)| v < n);
        let (i, &v) = remaining.next()?;

        if remaining.next().is_some() {
            return None;
        }

        let u = self.arcs[i].from;
        let edge = cost[i];
        let input = -self.balance[u] as i32;

        if stop() || input < edge.minimum || input - edge.demand != self.balance[v] as i32 {
            return None;
        }
        let price = edge.cost + if input > edge.minimum { edge.extra } else { 0 };
        let (price, mut x) = if input - edge.minimum > edge.spare {
            let Some(answer) = capacity::expand(self, &history, edge.column, input, stop) else {
                return Some((u64::from(price), None));
            };
            answer
        } else {
            let mut x = vec![0.; 2 * self.arcs.len()];
            x[edge.column] = input as f64;

            for step in history.iter().rev() {
                step.restore(&mut x);
            }
            (price, x)
        };

        for arc in &self.arcs {
            if x[arc.flow] > 0. {
                x[arc.switch] = 1.;
            }
        }
        Some((u64::from(price), Some(x)))
    }
}
