//! Directed series and parallel composition with fixed opening prices.
//! Ignoring capacities gives a lower bound. Keep enough information
//! to recover a flow attaining it when the cheapest routes have room.

use super::Network;

#[derive(Clone, Copy)]
struct Edge {
    // Original flow column receiving the component's inflow.
    column: usize,
    minimum: i64,
    // Outflow equals inflow minus internal net demand.
    demand: i64,
    cost: u64,
    extra: u64,
    // Excess over the minimum attainable for the quoted surcharge.
    // Negative when even the minimum has no such realization.
    spare: i64,
}

enum Split {
    Series { net: i64 },
    Parallel { left_min: i64, right_max: i64 },
}

struct Step {
    left: usize,
    right: usize,
    split: Split,
}

impl Step {
    fn restore(&self, x: &mut [f64]) {
        let amount = x[self.left] as i64;
        let right = match self.split {
            Split::Series { net } => amount - net,
            Split::Parallel {
                left_min,
                right_max,
            } => {
                let sent = (amount - left_min).min(right_max);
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

    fn series(self, balance: i64, b: Self, history: &mut Vec<Step>) -> Self {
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
            spare: (self.spare - left).min(b.spare - right),
        }
    }
}

impl Network {
    pub(super) fn series(&self, stop: &impl Fn() -> bool) -> Option<(u64, Option<Vec<f64>>)> {
        use std::collections::BTreeMap;

        let n = self.balance.len();

        if n > 512 || self.arcs.len() > 2048 {
            return None;
        }
        // At most 512 integer balances and 2,048 fees and capacities
        // bounded by 10^6. All restored amounts are exact in binary64.
        let mut history = Vec::with_capacity(self.arcs.len());
        let mut edges = BTreeMap::new();

        for arc in &self.arcs {
            let edge = Edge {
                column: arc.flow,
                minimum: 0,
                demand: 0,
                cost: 0,
                extra: arc.cost,
                spare: arc.capacity as i64,
            };
            edges
                .entry((arc.from, arc.to))
                .and_modify(|a: &mut Edge| a.parallel(edge, &mut history))
                .or_insert(edge);
        }

        let mut degree = vec![[0; 2]; n];

        while edges.len() > 1 {
            if stop() {
                return None;
            }

            degree.fill([0; 2]);

            for &(u, v) in edges.keys() {
                degree[u][0] += 1;
                degree[v][1] += 1;
            }

            let mid = degree.iter().position(|&d| d == [1, 1])?;
            let &(u, _) = edges.keys().find(|&&(_, v)| v == mid)?;
            let &(_, v) = edges.keys().find(|&&(u, _)| u == mid)?;

            if u == v {
                return None;
            }
            let a = edges.remove(&(u, mid))?;
            let b = edges.remove(&(mid, v))?;
            let merged = a.series(self.balance[mid], b, &mut history);
            edges
                .entry((u, v))
                .and_modify(|a| a.parallel(merged, &mut history))
                .or_insert(merged);
        }
        let ((u, v), edge) = edges.pop_first()?;
        let input = -self.balance[u];

        if stop() || input < edge.minimum || input - edge.demand != self.balance[v] {
            return None;
        }
        let price = edge.cost + if input > edge.minimum { edge.extra } else { 0 };

        if input - edge.minimum > edge.spare {
            return Some((price, None));
        }

        let mut x = vec![0.; 2 * self.arcs.len()];
        x[edge.column] = input as f64;

        for step in history.iter().rev() {
            step.restore(&mut x);
        }
        for arc in &self.arcs {
            if x[arc.flow] > 0. {
                x[arc.switch] = 1.;
            }
        }
        Some((price, Some(x)))
    }
}
