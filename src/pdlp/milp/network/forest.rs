//! Relax arc capacities on small transshipment networks. A cycle in
//! the undirected support admits a cost-nonincreasing adjustment until
//! one arc reaches zero. For a directed cycle simply reduce every flow.
//! Opening fees are nonnegative, so a minimum-cost forest exists.
//! Removing any edge of a forest fixes its flow to the net imbalance
//! of the detached vertices. All of these flows are integral. Check
//! the resulting point against the original capacities before use.

use super::super::{Duration, assignment::bits};
use super::{Network, splits};

// All charges are nonnegative. Values above the table range cannot
// contribute to a smaller result. Fall back if the root saturates.
const INF: u32 = u32::MAX;

const SITES: usize = 16;

type Costs = [u32; SITES];

enum Step {
    Free(usize),
    Connect(usize),
}

impl Network {
    // Serve S through an external vertex v. The branches at v
    // either split S or reach all of S through a single child.
    // A balanced set also has the option of remaining disconnected.
    fn branch(&self, table: &[Costs], v: usize, set: usize, demand: i64) -> (u32, Step) {
        let first = set.trailing_zeros() as usize;
        let mut best = (INF, Step::Free(first));

        if demand == 0 {
            best.0 = table[set & (set - 1)][first];
        } else {
            let arcs = if demand > 0 {
                &self.outgoing[v]
            } else {
                &self.incoming[v]
            };

            for &k in arcs {
                let edge = &self.arcs[k];
                let child = if demand > 0 { edge.to } else { edge.from };

                if set & (1 << child) != 0 {
                    let cost = u64::from(table[set ^ (1 << child)][child])
                        + edge.cost
                        + edge.rate * demand.unsigned_abs();

                    if cost < u64::from(best.0) {
                        best = (cost as u32, Step::Connect(k));
                    }
                }
            }
        }

        best
    }

    pub(super) fn forest(
        &self,
        remaining: Option<Duration>,
        stop: &impl Fn() -> bool,
    ) -> Option<(Vec<f64>, u64)> {
        let n = self.balance.len();

        if n > SITES || stop() {
            return None;
        }
        // Exclude the root from all subsets. With at most 15 used arcs,
        // balances and rates up to 10^6 put the total below 2^47.
        let root = n - 1;
        let count = 1 << root;

        if count * self.arcs.len() > 1 << 24 {
            return None;
        }
        // A pair of disjoint subsets assigns each non-root site to
        // either side or neither. Price the pairs once and allow one
        // scan of all arcs per subset. These empirical nanosecond
        // estimates only guide dispatch. The deadline is checked below.
        if let Some(time) = remaining {
            let pairs = 3_u64.pow(root as u32) / 2;
            let work = 4 * pairs + 2 * (count * self.arcs.len()) as u64;

            if time < Duration::from_nanos(work) {
                return None;
            }
        }

        // A subset exchanges its entire imbalance with one parent.
        // Without transshipment that parent only sends or only receives,
        // so its own supply or demand must cover the exchange.
        let transit = self
            .incoming
            .iter()
            .zip(&self.outgoing)
            .any(|(ins, outs)| !ins.is_empty() && !outs.is_empty());
        let exchange = if transit {
            i64::MIN..=i64::MAX
        } else {
            -*self.balance.iter().max()?..=-*self.balance.iter().min()?
        };

        let mut table = vec![[INF; SITES]; count];
        table[0].fill(0);
        let mut net = vec![0; count];

        for set in 1..count {
            if stop() {
                return None;
            }

            net[set] = net[set & (set - 1)] + self.balance[set.trailing_zeros() as usize];
            if !exchange.contains(&net[set]) {
                continue;
            }

            let mut row = [INF; SITES];

            for v in bits(((1 << n) - 1) ^ set) {
                row[v] = self.branch(&table, v, set, net[set]).0;
            }

            // Compare all parents in one loop. Only entries outside
            // this subset are ever queried.
            for (a, b) in splits(set) {
                let left = &table[a];
                let right = &table[b];

                for i in 0..SITES {
                    row[i] = row[i].min(left[i].saturating_add(right[i]));
                }
            }
            table[set] = row;
        }
        let best = table[count - 1][root];

        if best == INF {
            return None;
        }

        // Recompute only the winning decisions to avoid a second table.
        let mut x = vec![0.; self.arcs.len() * 2];

        let mut stack = vec![(count - 1, root)];

        while let Some((set, v)) = stack.pop() {
            if set == 0 {
                continue;
            }

            if stop() {
                return None;
            }

            let (single, step) = self.branch(&table, v, set, net[set]);

            if table[set][v] < single {
                let (a, b) = splits(set)
                    .find(|&(a, b)| table[a][v].saturating_add(table[b][v]) == table[set][v])?;
                stack.extend([(a, v), (b, v)]);
                continue;
            }
            let child = match step {
                Step::Free(j) => j,
                Step::Connect(k) => {
                    let edge = &self.arcs[k];
                    x[edge.flow] = net[set].unsigned_abs() as f64;
                    x[edge.switch] = 1.;

                    if net[set] > 0 { edge.to } else { edge.from }
                }
            };
            stack.push((set ^ (1 << child), child));
        }

        Some((x, u64::from(best)))
    }
}
