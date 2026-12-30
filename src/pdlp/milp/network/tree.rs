//! Fixed-charge delivery from a single source or to a single destination.

mod frontier;

use super::{Network, splits};
use std::{cmp::Reverse, collections::BinaryHeap};

// Two inverse maps in the same allocation. The rank field holds
// incoming degree until a vertex leaves the queue. At most 2,048
// vertices and 10,000 arcs fit in Network::read.
#[derive(Clone, Copy, Default)]
pub(super) struct Position {
    vertex: u16,
    rank: u16,
    slot: frontier::Slot,
}

impl Network {
    pub(super) fn order(&self, reverse: bool) -> Option<Vec<Position>> {
        let n = self.balance.len();
        let mut order = vec![Position::default(); n];
        let mut len = 0;

        for v in 0..n {
            let count = if reverse {
                self.outgoing(v)
            } else {
                self.incoming(v)
            }
            .len();
            order[v].rank = count as u16;

            if count == 0 {
                order[len].vertex = v as u16;
                len += 1;
            }
        }

        for i in 0..n {
            if i == len {
                return None;
            }
            let v = usize::from(order[i].vertex);
            order[v].rank = i as u16;
            let next = if reverse {
                self.incoming(v)
            } else {
                self.outgoing(v)
            };
            order[v].slot.pending = next.len() as u16;

            for &k in next {
                let arc = &self.arcs[k];
                let neighbor = if reverse { arc.from } else { arc.to };
                order[neighbor].rank -= 1;

                if order[neighbor].rank == 0 {
                    order[len].vertex = neighbor as u16;
                    len += 1;
                }
            }
        }
        Some(order)
    }

    // Directed Steiner tree relaxation for a single source. Every feasible
    // support contains a rooted tree reaching all positive demands. Drop
    // capacities here, then check the reconstructed flow in the original LP.
    pub(super) fn tree(&self, stop: &impl Fn() -> bool) -> Option<(Vec<f64>, u64)> {
        // Reversing all lanes and balances preserves every fixed
        // charge and lane limit. Either sign can be the single root.
        let mut positive = self.balance.iter().enumerate().filter(|&(_, &v)| v > 0);
        let mut negative = self.balance.iter().enumerate().filter(|&(_, &v)| v < 0);
        let from = negative.next()?.0;
        let to = positive.next()?.0;
        let reverse = negative.next().is_some();

        if (reverse && positive.next().is_some()) || stop() {
            return None;
        }
        let root = if reverse { to } else { from };
        let mut dag = self.order(reverse);

        if let Some(order) = &mut dag
            && let Some(answer) = self.frontier(order, root, reverse, stop)
        {
            return Some(answer);
        }
        self.by_terminals(root, reverse, dag.as_deref(), stop)
    }

    pub(super) fn by_terminals(
        &self,
        root: usize,
        reverse: bool,
        dag: Option<&[Position]>,
        stop: &impl Fn() -> bool,
    ) -> Option<(Vec<f64>, u64)> {
        // At most eight terminals and 10,000 arcs. The choices
        // fit in four bytes even on a 64-bit target.
        const LIMIT: usize = 8;

        #[derive(Clone, Copy)]
        enum Step {
            Terminal,
            Split(u8),
            Arc(u16),
        }

        let mut sinks = [0; LIMIT];
        let mut count = 0;

        for (i, &value) in self.balance.iter().enumerate() {
            if value != 0 && (value < 0) == reverse {
                *sinks.get_mut(count)? = i;
                count += 1;
            }
        }
        let n = self.balance.len();
        let subsets = 1usize << count;

        let rank = |v: usize| dag.map_or(v, |order| usize::from(order[v].rank));
        // In a DAG a tree serving a set must begin no later than its
        // first terminal. Store just that prefix of the topological
        // order. Removing a terminal can only extend this prefix, so
        // both sides of a split include every index we need.
        let mut offset = [0usize; (1 << LIMIT) + 1];

        for mask in 1..subsets {
            let rest = mask & (mask - 1);
            let width = if rest == 0 {
                n
            } else {
                offset[rest + 1] - offset[rest]
            };

            let t = sinks[mask.trailing_zeros() as usize];
            let end = if dag.is_some() {
                width.min(rank(t) + 1)
            } else {
                width
            };
            offset[mask + 1] = offset[mask] + end;
        }
        let size = offset[subsets];

        if size > 131_072 || rank(root) >= size - offset[subsets - 1] || stop() {
            return None;
        }
        // A minimum support contains a tree with at most 2,047
        // arcs, each priced at most 1,000,000. Only nonminimal
        // combinations or unreachable subsets can saturate.
        let mut cost = vec![u32::MAX; size];

        let mut step = vec![Step::Terminal; size];
        let mut demand = [0; 1 << LIMIT];
        let mut heap = BinaryHeap::with_capacity(if dag.is_some() { 0 } else { n });

        for mask in 1..subsets {
            if stop() {
                return None;
            }

            let base = offset[mask];
            let width = offset[mask + 1] - base;
            let t = sinks[mask.trailing_zeros() as usize];
            demand[mask] = demand[mask & (mask - 1)] + self.balance[t].abs();

            let (previous, current) = cost.split_at_mut(base);
            let current = &mut current[..width];
            let choice = &mut step[base..base + width];

            if mask.is_power_of_two() {
                current[rank(t)] = 0;
            }
            // At the first branching vertex the two subtrees pay for
            // disjoint edges. A terminal can itself be the branch point.
            for (left, right) in splits(mask) {
                let a = &previous[offset[left]..][..width];
                let b = &previous[offset[right]..][..width];

                for v in 0..width {
                    let split = a[v].saturating_add(b[v]);

                    // On a tie keep the largest left mask, as in
                    // the descending tree search.
                    if split <= current[v] {
                        current[v] = split;
                        choice[v] = Step::Split(left as u8);
                    }
                }
            }
            // A single reverse sweep settles all predecessors on a
            // DAG. Only a cycle needs the shortest-path heap.
            if dag.is_none() {
                for (v, &d) in current.iter().enumerate() {
                    if d != u32::MAX {
                        heap.push(Reverse((d, v)));
                    }
                }
            }

            let mut cursor = width;

            loop {
                let (d, v) = if let Some(order) = dag {
                    if cursor == 0 {
                        break;
                    }
                    cursor -= 1;
                    let price = current[cursor];

                    if price == u32::MAX {
                        continue;
                    }

                    (price, usize::from(order[cursor].vertex))
                } else if let Some(Reverse((d, v))) = heap.pop() {
                    if d != current[v] {
                        continue;
                    }
                    (d, v)
                } else {
                    break;
                };
                let lanes = if reverse {
                    self.outgoing(v)
                } else {
                    self.incoming(v)
                };

                for &k in lanes {
                    let a = &self.arcs[k];
                    let prev = if reverse { a.to } else { a.from };
                    let u = rank(prev);

                    let via = d.saturating_add(a.cost as u32);

                    if via < current[u] {
                        current[u] = via;
                        choice[u] = Step::Arc(k as u16);

                        if dag.is_none() {
                            heap.push(Reverse((current[u], prev)));
                        }
                    }
                }
            }
        }
        let best = cost[offset[subsets - 1] + rank(root)];

        if best == u32::MAX {
            return None;
        }

        let mut x = vec![0.; self.arcs.len() * 2];

        // Live masks are nonempty and disjoint. Following a lane
        // preserves one mask. A split leaves only one side to revisit.
        let mut pending = [(0, 0); LIMIT];
        pending[0] = (subsets - 1, root);
        let mut len = 1;

        while len != 0 {
            len -= 1;
            let (mut mask, mut v) = pending[len];

            loop {
                match step[offset[mask] + rank(v)] {
                    Step::Terminal => break,
                    Step::Split(left) => {
                        let left = usize::from(left);
                        pending[len] = (left, v);
                        len += 1;
                        mask ^= left;
                    }
                    Step::Arc(k) => {
                        let arc = &self.arcs[usize::from(k)];
                        x[arc.flow] += demand[mask] as f64;
                        x[arc.switch] = 1.;
                        v = if reverse { arc.from } else { arc.to };
                    }
                }
            }
        }
        Some((x, u64::from(best)))
    }
}
