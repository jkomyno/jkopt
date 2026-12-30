//! Fixed-charge transshipment. Route demand on shared arcs and pack
//! directed cuts against the activation costs using integer arithmetic.

mod chains;
mod forest;
mod series;

use super::{Duration, Incumbent, Problem, candidate, integral::Signs, links::gated_columns};
use crate::Sense;
use std::{cmp::Reverse, collections::BinaryHeap};

struct Arc {
    from: usize,
    to: usize,
    flow: usize,
    switch: usize,
    cost: u64,
    rate: u64,
    capacity: u64,
}

struct Network {
    balance: Vec<i64>,
    arcs: Vec<Arc>,
    // The first half indexes destinations, the second origins.
    offsets: Vec<usize>,
    incident: Vec<usize>,
}

fn small(x: f64) -> Option<i64> {
    (x.abs() <= 1_000_000. && x.fract() == 0.).then_some(x as i64)
}

// Keep the highest bit on the right, visiting each unordered
// partition once. The smaller side grows in mask order.
pub(super) fn splits(set: usize) -> impl Iterator<Item = (usize, usize)> {
    let mut right = (set - 1) & set;
    std::iter::from_fn(move || {
        if right <= set / 2 {
            return None;
        }
        let pair = (set ^ right, right);
        right = (right - 1) & set;
        Some(pair)
    })
}

impl Network {
    fn incoming(&self, v: usize) -> &[usize] {
        &self.incident[self.offsets[v]..self.offsets[v + 1]]
    }

    fn outgoing(&self, v: usize) -> &[usize] {
        let i = self.balance.len() + v;
        &self.incident[self.offsets[i]..self.offsets[i + 1]]
    }

    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = ids.len();
        let m = p.num_rows().checked_sub(n)?;

        if p.sense() != Sense::Minimize
            || !(2..=10_000).contains(&n)
            || !(2..=2048).contains(&m)
            || p.num_vars() != 2 * n
            || !(4 * n..=5 * n).contains(&p.constraints().nnz())
            || p.var_bounds().lower().iter().any(|&x| x != 0.)
        {
            return None;
        }
        small(p.offset())?;

        let binary = super::binary_mask(p.var_bounds(), ids)?;

        for &j in ids {
            if small(p.objective()[j])? < 0 {
                return None;
            }
        }

        Self::lanes(p, &binary, None).or_else(|| {
            let chains = chains::Chains::new(p, &binary)?;
            Self::lanes(p, &binary, Some(chains))
        })
    }

    fn lanes(p: &Problem, binary: &[bool], mut chains: Option<chains::Chains>) -> Option<Self> {
        let n = p.num_vars() / 2;
        let m = p.num_rows() - n;
        let mut balance = Vec::with_capacity(m);
        let mut signs = Signs::new(m);

        // A lane or switch occupies one column. The checks above
        // bound the number of columns by 20,000 and rows by 12,048.
        #[derive(Clone, Copy, Default)]
        struct Column {
            first: Option<(u16, bool)>,
            second: Option<u16>,
            paired: Option<u16>,
            capacity: u32,
            closed: bool,
        }

        let mut columns = vec![Column::default(); 2 * n];
        let rows = p.row_bounds();

        for i in 0..p.num_rows() {
            let (js, vs) = p.constraints().row(i);

            // A one-sided row may close a lane without eliminating
            // the switch. Leave its columns at zero in the full point.
            if let [j] = js
                && binary[*j as usize]
                && ((vs[0] > 0. && rows.upper()[i] == 0.) || (vs[0] < 0. && rows.lower()[i] == 0.))
            {
                columns[*j as usize].closed = true;
                continue;
            }

            if rows.lower()[i] == rows.upper()[i] {
                let node = balance.len();

                if node >= m {
                    return None;
                }

                balance.push(small(rows.lower()[i])?);

                // A flow must enter one balance and leave another.
                // Equal signs require negating exactly one of the rows.
                for (&j, &a) in js.iter().zip(vs) {
                    let j = j as usize;

                    if binary[j] || a.abs() != 1. {
                        return None;
                    }
                    let j = match &mut chains {
                        Some(c) => c.balance(p, i, j)?,
                        None => j,
                    };
                    let entry = &mut columns[j];
                    if let Some((u, positive)) = entry.first {
                        if entry.second.replace(node as u16).is_some()
                            || !signs.join(node, usize::from(u), positive == (a > 0.))
                        {
                            return None;
                        }
                    } else {
                        entry.first = Some((node as u16, a > 0.));
                    }
                }
            } else {
                // Each positive flow activates a private switch.
                // Keep its capacity in case the cheapest forest is infeasible.
                if js.len() != 2 || vs.iter().any(|&a| small(a).is_none()) {
                    return None;
                }

                let (z, mut flows) = gated_columns(p, binary, i)?;
                let j = flows.next()?;
                let k = usize::from(js[0] as usize != j);
                // Rounding the limit outwards preserves a relaxation.
                let cap = (vs[1 - k].abs() as u32).div_ceil(vs[k].abs() as u32);

                let j = match &mut chains {
                    Some(c) => c.gate(j)?,
                    None => j,
                };
                if binary[j]
                    || columns[j].paired.replace(z as u16).is_some()
                    || columns[z].paired.replace(j as u16).is_some()
                {
                    return None;
                }
                columns[j].capacity = cap;
            }
        }

        for (i, b) in balance.iter_mut().enumerate() {
            if signs.root(i).1 {
                *b = -*b;
            }
        }
        let m = balance.len();

        if m < 2 || balance.iter().sum::<i64>() != 0 {
            return None;
        }
        let mut offsets = vec![0; 2 * m + 1];
        let mut arcs = Vec::with_capacity(n);

        for j in 0..2 * n {
            if !binary[j] {
                let col = columns[j];
                let (first, positive) = col.first?;
                let u = usize::from(first);
                let v = usize::from(col.second?);
                let z = usize::from(col.paired?);
                let cap = u64::from(col.capacity);
                let (from, to) = if positive ^ signs.root(u).1 {
                    (v, u)
                } else {
                    (u, v)
                };

                let rate = u64::try_from(small(p.objective()[j])?).ok()?;

                if !columns[z].closed {
                    offsets[to] += 1;
                    offsets[m + from] += 1;
                }
                arcs.push(Arc {
                    from,
                    to,
                    flow: j,
                    switch: z,
                    cost: p.objective()[z] as u64,
                    rate,
                    capacity: if columns[z].closed {
                        0
                    } else {
                        cap.min(p.var_bounds().upper()[j].ceil() as u64)
                    },
                });
            }
        }

        // Count ends first, then consume them backwards. This restores
        // start offsets in place and retains the original arc order.
        let mut size = 0;

        for end in &mut offsets {
            size += *end;
            *end = size;
        }

        let mut incident = vec![0; size];

        for (i, arc) in arcs.iter().enumerate().rev() {
            if !columns[arc.switch].closed {
                for j in [arc.to, m + arc.from] {
                    offsets[j] -= 1;
                    incident[offsets[j]] = i;
                }
            }
        }
        Some(Self {
            balance,
            arcs,
            offsets,
            incident,
        })
    }

    // Kahn's algorithm reuses the incoming degree array for ranks.
    // Once enqueued, a vertex has no unprocessed predecessors.
    fn order(&self, reverse: bool) -> Option<(Vec<usize>, Vec<usize>)> {
        let n = self.balance.len();
        let mut rank = Vec::with_capacity(n);
        let mut order = Vec::with_capacity(n);
        for v in 0..n {
            let count = if reverse {
                self.outgoing(v)
            } else {
                self.incoming(v)
            }
            .len();
            rank.push(count);
            if count == 0 {
                order.push(v);
            }
        }

        for i in 0..n {
            let v = *order.get(i)?;
            rank[v] = i;
            let next = if reverse {
                self.incoming(v)
            } else {
                self.outgoing(v)
            };
            for &k in next {
                let arc = &self.arcs[k];
                let neighbor = if reverse { arc.from } else { arc.to };
                rank[neighbor] -= 1;
                if rank[neighbor] == 0 {
                    order.push(neighbor);
                }
            }
        }
        Some((order, rank))
    }

    // Directed Steiner tree relaxation for a single source. Every feasible
    // support contains a rooted tree reaching all positive demands. Drop
    // capacities here, then check the reconstructed flow in the original LP.
    fn tree(&self, stop: &impl Fn() -> bool) -> Option<(Vec<f64>, u64)> {
        // At most eight terminals and 10,000 arcs. The choices
        // fit in four bytes even on a 64-bit target.
        const LIMIT: usize = 8;
        #[derive(Clone, Copy)]
        enum Step {
            Terminal,
            Split(u8),
            Arc(u16),
        }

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

        let dag = self.order(reverse);
        let rank = |v: usize| dag.as_ref().map_or(v, |(_, rank)| rank[v]);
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
        let mut cost = vec![u64::MAX; size];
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

            if mask.is_power_of_two() {
                cost[base + rank(t)] = 0;
            }
            // At the first branching vertex the two subtrees pay for
            // disjoint edges. A terminal can itself be the branch point.
            for (left, right) in splits(mask) {
                for v in 0..width {
                    let split = cost[offset[left] + v].saturating_add(cost[offset[right] + v]);

                    // On a tie keep the largest left mask, as in
                    // the descending tree search.
                    if split <= cost[base + v] {
                        cost[base + v] = split;
                        step[base + v] = Step::Split(left as u8);
                    }
                }
            }
            // A single reverse sweep settles all predecessors on a
            // DAG. Only a cycle needs the shortest-path heap.
            if dag.is_none() {
                for v in 0..n {
                    if cost[base + v] != u64::MAX {
                        heap.push(Reverse((cost[base + v], v)));
                    }
                }
            }

            let mut cursor = width;
            loop {
                let (d, v) = if let Some((order, _)) = &dag {
                    if cursor == 0 {
                        break;
                    }
                    cursor -= 1;
                    let price = cost[base + cursor];
                    if price == u64::MAX {
                        continue;
                    }
                    (price, order[cursor])
                } else if let Some(Reverse((d, v))) = heap.pop() {
                    if d != cost[base + v] {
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
                    let u = base + rank(prev);

                    if d + a.cost < cost[u] {
                        cost[u] = d + a.cost;
                        step[u] = Step::Arc(k as u16);
                        if dag.is_none() {
                            heap.push(Reverse((cost[u], prev)));
                        }
                    }
                }
            }
        }
        let best = cost[offset[subsets - 1] + rank(root)];

        if best == u64::MAX {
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
        Some((x, best))
    }

    // A positive net demand inside S forces at least one active arc
    // entering S. Grow S backwards along zero residual cost arcs, then
    // charge the cheapest incoming cost to every arc crossing that cut.
    fn pack(&self, residual: &mut [u64], stop: &impl Fn() -> bool) -> u64 {
        let mut total = 0;

        let mut seen = vec![false; self.balance.len()];
        let mut set = Vec::new();
        let mut boundary = Vec::new();
        let mut work = 2_000_000usize;
        let mut active: Vec<_> = self
            .balance
            .iter()
            .enumerate()
            .filter_map(|(i, &v)| (v > 0).then_some(i))
            .collect();

        while !active.is_empty() {
            let mut next = vec![];

            for &root in &active {
                if stop() {
                    return total;
                }

                seen.fill(false);
                set.clear();
                seen[root] = true;
                set.push(root);

                let mut demand = 0;
                let mut i = 0;

                while i < set.len() {
                    let v = set[i];
                    i += 1;
                    demand += self.balance[v];
                    let Some(left) = work.checked_sub(self.incoming(v).len() + 1) else {
                        return total;
                    };
                    work = left;

                    for &k in self.incoming(v) {
                        let u = self.arcs[k].from;

                        if residual[k] == 0 && !seen[u] {
                            seen[u] = true;
                            set.push(u);
                        }
                    }
                }
                if demand <= 0 {
                    continue;
                }

                boundary.clear();

                for &v in &set {
                    boundary.extend(
                        self.incoming(v)
                            .iter()
                            .copied()
                            .filter(|&k| !seen[self.arcs[k].from]),
                    );
                }

                let Some(price) = boundary.iter().map(|&k| residual[k]).min() else {
                    continue;
                };
                total += price;

                for &k in &boundary {
                    residual[k] -= price;
                }

                next.push(root);
            }
            active = next;
        }

        total
    }

    // Send one outstanding demand at a time. Once an arc has been
    // activated, further flow incurs no additional charge.
    fn route(&self, prices: &[u64], stop: &impl Fn() -> bool) -> Option<Vec<f64>> {
        let mut b = self.balance.clone();

        let mut x = vec![0.; 2 * self.arcs.len()];

        let mut dist = vec![u64::MAX; b.len()];

        let mut pred = vec![None; b.len()];
        let mut heap = BinaryHeap::new();
        let mut work = 3_000_000usize;
        let multiple = b.iter().filter(|&&v| v < 0).count() > 1;

        while b.iter().any(|&v| v > 0) {
            if stop() {
                return None;
            }

            heap.clear();
            dist.fill(u64::MAX);
            pred.fill(None);

            for (v, &d) in b.iter().enumerate() {
                if d < 0 {
                    dist[v] = 0;
                    heap.push(Reverse((0, v)));
                }
            }
            let sink = loop {
                let Reverse((cost, v)) = heap.pop()?;

                if dist[v] != cost {
                    continue;
                }
                if b[v] > 0 {
                    break v;
                }
                // An earlier choice of source may block another sink.
                // Allow cancellation up to the flow already on each arc.
                if multiple {
                    work = work.checked_sub(self.incoming(v).len())?;

                    for &k in self.incoming(v) {
                        let a = &self.arcs[k];

                        if x[a.flow] > 0. && cost < dist[a.from] {
                            dist[a.from] = cost;
                            pred[a.from] = Some(k);
                            heap.push(Reverse((cost, a.from)));
                        }
                    }
                }
                work = work.checked_sub(1 + self.outgoing(v).len())?;

                for &k in self.outgoing(v) {
                    let a = &self.arcs[k];
                    let new = cost + if x[a.switch] == 0. { prices[k] } else { 0 };

                    if new < dist[a.to] {
                        dist[a.to] = new;
                        pred[a.to] = Some(k);
                        heap.push(Reverse((new, a.to)));
                    }
                }
            };

            let mut source = sink;
            let mut amount = b[sink];

            while let Some(k) = pred[source] {
                let a = &self.arcs[k];

                if source == a.from {
                    amount = amount.min(x[a.flow] as i64);
                    source = a.to;
                } else {
                    source = a.from;
                }
            }
            amount = amount.min(-b[source]);
            b[sink] -= amount;
            b[source] += amount;
            let mut v = sink;

            while let Some(k) = pred[v] {
                let a = &self.arcs[k];

                if v == a.from {
                    x[a.flow] -= amount as f64;
                    v = a.to;
                } else {
                    x[a.flow] += amount as f64;
                    v = a.from;
                }
                x[a.switch] = f64::from(x[a.flow] > 0.);
            }
        }

        Some(x)
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
    remaining: Option<Duration>,
    found: impl FnOnce(),
) -> Option<(Incumbent, Option<f64>)> {
    let graph = Network::read(p, ids)?;
    let check = |(x, lower): (Vec<f64>, u64)| {
        let point = candidate(p, x, ids, 0.)?;
        (!stop()).then_some((point, Some(p.offset() + lower as f64)))
    };

    if graph.arcs.iter().any(|a| a.rate != 0) {
        let relaxed = graph.forest(remaining, &stop)?;
        return check(relaxed).or_else(|| graph.capacitated(&stop).and_then(check));
    }

    let mut series = 0;

    if let Some((price, plan)) = graph.series(&stop) {
        series = price;

        if let Some(x) = plan
            && let Some(answer) = check((x, price))
            && answer.0.objective == p.offset() + price as f64
        {
            return Some(answer);
        }
    }

    if let Some(solution) = graph.tree(&stop).and_then(check) {
        return Some(solution);
    }

    let mut prices: Vec<_> = graph.arcs.iter().map(|a| a.cost).collect();
    let mut best = graph
        .route(&prices, &stop)
        .and_then(|x| candidate(p, x, ids, 0.));

    if best.is_some() {
        found();
    }

    if let Some(point) = &best
        && point.objective == p.offset() + series as f64
    {
        return Some((best?, Some(p.offset() + series as f64)));
    }
    let bound = p.offset() + series.max(graph.pack(&mut prices, &stop)) as f64;

    for (v, a) in prices.iter_mut().zip(&graph.arcs) {
        *v = *v * 4 + a.cost;
    }

    if let Some(point) = graph
        .route(&prices, &stop)
        .and_then(|x| candidate(p, x, ids, 0.))
        && best.as_ref().is_none_or(|b| point.objective < b.objective)
    {
        best = Some(point);
    }

    Some((best?, Some(bound)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn instance(edges: &[(usize, usize, u64)], b: &[i64], capacity: f64) -> (Problem, Vec<usize>) {
        let n = edges.len();
        let mut cost = vec![0.; n];
        let mut lower: Vec<_> = b.iter().map(|&v| v as f64).collect();
        let mut upper = lower.clone();
        let mut entries = Vec::new();

        for (i, &(u, v, c)) in edges.iter().enumerate() {
            let r = lower.len();
            entries.extend([(u, i, -1.), (v, i, 1.), (r, i, 1.), (r, i + n, -capacity)]);
            lower.push(f64::NEG_INFINITY);
            upper.push(0.);
            cost.push(c as f64);
        }

        let mut hi = vec![f64::INFINITY; n];
        hi.resize(2 * n, 1.);
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(lower.len(), 2 * n, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; 2 * n], hi).unwrap(),
        )
        .unwrap()
        .with_offset(-7.)
        .unwrap();

        (p, (n..2 * n).rev().collect())
    }

    #[test]
    fn equal_flows_can_share_one_column_for_all_gates_and_balances() {
        let (p, ids) = instance(&[(0, 1, 7), (1, 2, 2), (2, 3, 6)], &[-3, 0, 0, 3], 4.);
        // All three gates and both end balances were placed on x0.
        // Either equality may be oriented in either direction.
        for hub in 0..3 {
            for signs in 0..4 {
                let mut entries = vec![(0, hub, -1.), (3, hub, 1.)];
                for (r, member) in (0..3).filter(|&j| j != hub).enumerate() {
                    let a = if signs & (1 << r) == 0 { 1. } else { -1. };
                    entries.extend([(r + 1, hub, a), (r + 1, member, -a)]);
                }
                for k in 0..3 {
                    entries.extend([(4 + k, hub, 1.), (4 + k, 3 + k, -4.)]);
                }
                let make = |e| {
                    p.with_linear_rows(Csr::from_triplets(7, 6, e).unwrap(), p.row_bounds().clone())
                        .unwrap()
                };
                let same = make(entries.clone());
                let (point, bound) = trial(&same, &ids, || false, None, || {}).unwrap();
                assert_eq!(point.violation, 0.);
                assert_eq!(point.objective, 8.);
                assert_eq!(bound, Some(8.));
                entries[2].2 *= 2.;
                assert!(Network::read(&make(entries), &ids).is_none());
            }
        }
    }

    #[test]
    fn splits_cover_each_pair_once_in_mask_order() {
        for set in 1_usize..256 {
            let expected: Vec<_> = (1..=set / 2)
                .filter(|&left| left & set == left)
                .map(|left| (left, set ^ left))
                .collect();
            assert_eq!(splits(set).collect::<Vec<_>>(), expected);
        }
    }

    #[test]
    fn cuts_never_overcharge_a_feasible_flow() {
        let mut state = 43u64;

        for i in 0..128 {
            let mut edges = vec![];

            for j in 0..4 {
                for k in [1, 2] {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    edges.push((j, (j + k) % 4, (state >> 32) % 19));
                }
            }

            let b = if i % 2 == 0 {
                [-2, 0, 1, 1]
            } else {
                [-1, 1, -1, 1]
            };

            let (p, ids) = instance(&edges, &b, 2.);
            let g = Network::read(&p, &ids).unwrap();
            let mut residual: Vec<_> = g.arcs.iter().map(|a| a.cost).collect();
            let lower = g.pack(&mut residual, &|| false);
            // Two unit demands. Enumerate all arc loads from 0 to 2.
            let mut optimum = u64::MAX;

            for mut code in 0..3u32.pow(8) {
                let mut net = [0; 4];
                let mut cost = 0;

                for &(u, v, c) in &edges {
                    let x = i64::from(code % 3);
                    code /= 3;
                    net[u] -= x;
                    net[v] += x;

                    if x > 0 {
                        cost += c;
                    }
                }
                if net == b {
                    optimum = optimum.min(cost);
                }
            }
            assert!(lower <= optimum);

            if i % 2 == 0 {
                let (x, bound) = g.tree(&|| false).unwrap();
                assert_eq!(bound, optimum);
                assert_eq!(
                    candidate(&p, x, &ids, 0.).unwrap().objective,
                    optimum as f64 - 7.
                );
            }

            let (point, bound) = trial(&p, &ids, || false, None, || {}).unwrap();
            assert!(point.objective >= optimum as f64 - 7.);
            assert!(bound.unwrap() <= optimum as f64 - 7.);
            assert_eq!(point.violation, 0.);
        }
    }

    #[test]
    fn series_and_parallel_prices_match_all_splits_with_internal_supplies() {
        // The left path consumes d internally, the right produces s.
        for d in 0..=3 {
            for s in 0..=3 {
                for input in d..=7 {
                    let edges = [(0, 1, 2), (1, 3, 5), (0, 2, 4), (2, 3, 7), (0, 3, 6)];
                    let (p, ids) = instance(&edges, &[-input, d, -s, input - d + s], 10.);
                    let g = Network::read(&p, &ids).unwrap();
                    let mut best = u64::MAX;

                    for left in d..=input {
                        for right in 0..=input - left {
                            let flows = [left, left - d, right, right + s, input - left - right];
                            let cost = edges
                                .iter()
                                .zip(flows)
                                .filter(|&(_, x)| x > 0)
                                .map(|(a, _)| a.2)
                                .sum();
                            best = best.min(cost);
                        }
                    }

                    let (price, flow) = g.series(&|| false).unwrap();
                    assert_eq!(price, best);
                    let point = candidate(&p, flow.unwrap(), &ids, 0.).unwrap();
                    assert_eq!(point.objective, best as f64 - 7.);
                    assert!(g.series(&|| true).is_none());
                }
            }
        }
    }

    #[test]
    fn parallel_fees_choose_a_wide_branch_and_pay_for_every_additional_open_lane() {
        for reverse in [false, true] {
            for (fee, demand, total) in [(0, 5, 0), (3, 4, 3), (3, 5, 6)] {
                let (mut p, ids) = instance(&[(0, 1, fee), (0, 1, fee)], &[-demand, demand], 4.);
                let mut upper = p.var_bounds().upper().to_vec();
                upper[usize::from(reverse)] = 1.;
                p.set_var_bounds(Bounds::new(vec![0.; 4], upper).unwrap())
                    .unwrap();
                let g = Network::read(&p, &ids).unwrap();
                let (price, plan) = g.series(&|| false).unwrap();
                assert_eq!(price, total);
                let point = candidate(&p, plan.unwrap(), &ids, 0.).unwrap();
                assert_eq!(point.objective, total as f64 - 7.);
            }
        }
    }

    #[test]
    fn one_delivery_or_one_supply_has_the_same_tree_price() {
        // Crossing lanes prevent two-terminal contraction. The optimal
        // routes visit both customers and pay the shared stem once.
        let edges = [(0, 1, 1), (0, 2, 5), (1, 2, 1), (1, 3, 7), (2, 3, 2)];
        for reverse in [false, true] {
            let arcs = edges.map(|(u, v, c)| if reverse { (v, u, c) } else { (u, v, c) });
            let b = [-2, 0, 1, 1].map(|x| if reverse { -x } else { x });
            let (p, ids) = instance(&arcs, &b, 2.);
            let graph = Network::read(&p, &ids).unwrap();
            assert!(graph.series(&|| false).is_none());
            let (x, price) = graph.tree(&|| false).unwrap();
            assert_eq!(price, 4);
            let plan = candidate(&p, x, &ids, 0.).unwrap();
            assert_eq!(plan.objective, -3.);
            assert!(graph.tree(&|| true).is_none());
        }
    }

    #[test]
    fn tree_prefixes_match_all_supports_with_and_without_cycles() {
        for seed in 0..128 {
            let cross = if seed % 2 == 0 { (1, 3) } else { (3, 1) };
            let edges = [(0, 1), (0, 2), (1, 2), (1, 4), (2, 3), (3, 4), cross]
                .map(|(i, j)| (i, j, ((i * 7 + j * 3 + seed * 3) * (seed + 1) % 17) as u64));
            let demand = [-3, 1, 0, 1, 1];
            let mut best = u64::MAX;
            for set in 1..1usize << edges.len() {
                let mut seen = 1_u32;
                let mut fee = 0;
                for (j, &(_, _, cost)) in edges.iter().enumerate() {
                    if set & (1 << j) != 0 {
                        fee += cost;
                    }
                }
                for _ in 0..4 {
                    for (j, &(u, v, _)) in edges.iter().enumerate() {
                        if set & (1 << j) != 0 && seen & (1 << u) != 0 {
                            seen |= 1 << v;
                        }
                    }
                }
                if seen & 0b11010 == 0b11010 {
                    best = best.min(fee);
                }
            }
            for reverse in [false, true] {
                let b = demand.map(|v| if reverse { -v } else { v });
                let arcs = edges.map(|(i, j, c)| if reverse { (j, i, c) } else { (i, j, c) });
                let (p, ids) = instance(&arcs, &b, 3.);
                let graph = Network::read(&p, &ids).unwrap();
                assert_eq!(graph.order(reverse).is_some(), seed % 2 == 0);
                let (x, price) = graph.tree(&|| false).unwrap();
                assert_eq!(price, best);
                assert_eq!(
                    candidate(&p, x, &ids, 0.).unwrap().objective,
                    price as f64 - 7.
                );
            }
        }
    }

    #[test]
    fn full_fee_and_volume_ranges_survive_contraction() {
        // Eight parallel lanes at each of 256 stages. All 2,048
        // charges are necessary when each lane can carry 1/8.
        for (fee, room) in [(1_000_000, 125_000.), (0, 1_000_000.)] {
            let edges: Vec<_> = (0..256).flat_map(|i| [(i, i + 1, fee); 8]).collect();
            let mut demand = [0; 257];
            demand[0] = -1_000_000;
            demand[256] = 1_000_000;
            let (p, ids) = instance(&edges, &demand, room);
            let graph = Network::read(&p, &ids).unwrap();
            let (price, plan) = graph.series(&|| false).unwrap();
            assert_eq!(price, 2048 * fee);
            let checked = candidate(&p, plan.unwrap(), &ids, 0.).unwrap();
            assert_eq!(checked.objective, price as f64 - 7.);
        }
        let edges = vec![(0, 1, 0); 2048];
        let (p, ids) = instance(&edges, &[-1_000_000, 1_000_000], 1_000_000.);
        let graph = Network::read(&p, &ids).unwrap();
        let (price, plan) = graph.series(&|| false).unwrap();
        assert_eq!(price, 0);
        assert!(candidate(&p, plan.unwrap(), &ids, 0.).is_some());
    }

    #[test]
    fn bounded_component_prices_match_every_available_split() {
        // Two branches consume or inject a unit, with a direct route
        // in parallel. Exercise zero fees and both contraction orders.
        for seed in 0..384 {
            let fees = [1, 5, 7, 9, 13].map(|v| ((seed * v / 7) % 6) as u64);
            let limits = [7, 11, 13, 17, 19].map(|v| (seed * v / 5) % 6);
            let take = seed % 3;
            let give = seed / 3 % 3;
            let input = take + seed / 9 % 6;
            let mut expected = u64::MAX;
            for left in take..=input {
                for right in 0..=input - left {
                    let flow = [left, left - take, right, right + give, input - left - right];
                    if flow.iter().zip(limits).all(|(&x, c)| x <= c) {
                        let value = flow
                            .iter()
                            .zip(fees)
                            .filter(|&(&x, _)| x != 0)
                            .map(|(_, c)| c)
                            .sum();
                        expected = expected.min(value);
                    }
                }
            }

            for reverse in [false, true] {
                let mut edges = [
                    (0, 1, fees[0]),
                    (1, 3, fees[1]),
                    (0, 2, fees[2]),
                    (2, 3, fees[3]),
                    (0, 3, fees[4]),
                ];
                let mut upper = limits.map(|u| u as f64);
                if reverse {
                    edges.reverse();
                    upper.reverse();
                }
                let (mut p, ids) =
                    instance(&edges, &[-input, take, -give, input - take + give], 10.);
                let mut hi = p.var_bounds().upper().to_vec();
                hi[..5].copy_from_slice(&upper);
                p.set_var_bounds(Bounds::new(vec![0.; 10], hi).unwrap())
                    .unwrap();

                let g = Network::read(&p, &ids).unwrap();
                let (lower, plan) = g.series(&|| false).unwrap();
                assert!(lower <= expected);
                if expected == u64::MAX {
                    assert!(plan.is_none());
                } else {
                    assert_eq!(lower, expected, "seed {seed}");
                    let checked = candidate(&p, plan.unwrap(), &ids, 0.).unwrap();
                    assert_eq!(checked.objective, expected as f64 - 7.);
                }
            }
        }
    }

    #[test]
    fn mandatory_flow_can_exhaust_a_component_before_the_final_split() {
        // The middle demand forces two units through an arc with room
        // for one, even though its parallel neighbor has ample space.
        let (p, ids) = instance(&[(0, 1, 3), (1, 2, 1), (0, 2, 2)], &[-2, 2, 0], 1.);
        let g = Network::read(&p, &ids).unwrap();
        assert_eq!(g.series(&|| false), Some((3, None)));
    }

    // Two suppliers and two buyers. After the first lane carries a
    // units the other three must carry 3-a, 2-a and a respectively.
    fn shipping(signs: u8, conflict: bool, block: Option<f64>) -> (Problem, Vec<usize>) {
        let edges = [(0, 2), (0, 3), (1, 2), (1, 3)];
        let mut lower = vec![-3., -2., 2., 3.];
        let mut upper = lower.clone();
        let mut entries = Vec::new();

        for (i, (from, to)) in edges.into_iter().enumerate() {
            let at_source = if conflict && i == 0 { 1. } else { -1. };
            entries.extend([
                (from, i, at_source),
                (to, i, 1.),
                (i + 4, i, 1.),
                (i + 4, i + 4, -3.),
            ]);
            lower.push(f64::NEG_INFINITY);
            upper.push(0.);
        }

        for (i, (l, u)) in lower.iter_mut().zip(&mut upper).enumerate() {
            if signs & (1 << i) != 0 {
                (*l, *u) = (-*u, -*l);
            }
        }

        for (i, _, value) in &mut entries {
            if signs & (1 << *i) != 0 {
                *value = -*value;
            }
        }
        if let Some(coeff) = block {
            entries.push((8, 4, coeff));
            lower.push(if coeff > 0. { f64::NEG_INFINITY } else { 0. });
            upper.push(if coeff > 0. { 0. } else { f64::INFINITY });
        }

        let p = Problem::minimize(
            vec![1., 5., 4., 0., 2., 3., 7., 5.],
            Csr::from_triplets(lower.len(), 8, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; 8], vec![3., 3., 3., 3., 1., 1., 1., 1.]).unwrap(),
        )
        .unwrap();

        (p, (4..8).collect())
    }

    #[test]
    fn reorienting_either_margin_or_gate_preserves_the_shipping_proof() {
        for signs in 0..=u8::MAX {
            let (p, ids) = shipping(signs, false, None);
            let (point, bound) = trial(&p, &ids, || false, None, || {}).unwrap();
            assert_eq!(bound, Some(17.));
            assert_eq!(point.objective, 17.);
            assert_eq!(&point.x[..4], &[2., 1., 0., 2.]);
            assert_eq!(point.violation, 0.);
        }

        let (p, ids) = shipping(3, true, None);
        assert!(Network::read(&p, &ids).is_none());
    }

    #[test]
    fn closed_switches_leave_no_shipping_lane_in_the_relaxation() {
        for coeff in [-1., 1.] {
            let (p, ids) = shipping(3, false, Some(coeff));
            let (point, bound) = trial(&p, &ids, || false, None, || {}).unwrap();
            assert_eq!(bound, Some(33.));
            assert_eq!(point.objective, 33.);
            assert_eq!(point.violation, 0.);
            assert_eq!(&point.x[..4], &[0., 3., 2., 0.]);
        }
    }

    #[test]
    fn rates_can_favor_two_balanced_components() {
        let edges = [(0, 1, 5), (1, 0, 3), (0, 3, 1), (2, 1, 1), (2, 3, 5)];
        let (mut p, ids) = instance(&edges, &[-2, 2, -2, 2], 4.);
        let mut cost = p.objective().to_vec();
        cost[..5].copy_from_slice(&[1., 0., 10., 10., 1.]);
        p.set_objective(cost).unwrap();
        let (point, bound) = trial(&p, &ids, || false, None, || {}).unwrap();
        assert_eq!(bound, Some(7.));
        assert_eq!(point.objective, 7.);
        assert_eq!(point.violation, 0.);
        assert_eq!(&point.x[..5], &[2., 0., 0., 0., 2.]);
    }

    #[test]
    fn a_transfer_can_exceed_every_individual_supply_and_demand() {
        let edges = [(0, 2, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (3, 5, 1)];
        let (mut p, ids) = instance(&edges, &[-3, -3, 0, 0, 3, 3], 6.);
        p.set_objective(vec![1.; 10]).unwrap();
        let (point, bound) = trial(&p, &ids, || false, None, || {}).unwrap();
        assert_eq!(&point.x[..5], &[3., 3., 6., 3., 3.]);
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, 16.);
        assert_eq!(bound, Some(point.objective));
    }

    #[test]
    fn priced_relaxation_must_respect_the_original_gate() {
        let edges = [(0, 1, 2), (0, 1, 7)];

        for capacity in [2., 3.] {
            let (mut p, ids) = instance(&edges, &[-3, 3], capacity);
            let mut cost = p.objective().to_vec();
            cost[..2].copy_from_slice(&[1., 2.]);
            p.set_objective(cost).unwrap();
            let solve = || trial(&p, &ids, || false, None, || {});
            let (point, bound) = solve().unwrap();
            let expected = if capacity == 2. {
                // Both switches must open to deliver all three units.
                assert_eq!(&point.x[..2], &[2., 1.]);
                6.
            } else {
                assert_eq!(&point.x[..2], &[3., 0.]);
                -2.
            };
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, expected);
            assert_eq!(bound, Some(expected));
            assert!(trial(&p, &ids, || true, None, || {}).is_none());
            assert!(trial(&p, &ids, || false, Some(Duration::ZERO), || {}).is_none());
        }
    }

    #[test]
    fn rounded_capacity_cannot_certify_an_overloaded_lane() {
        let edges = [(0, 1, 1), (0, 1, 4)];
        let (mut p, ids) = instance(&edges, &[-3, 3], 3.);
        p.set_var_bounds(Bounds::new(vec![0.; 4], vec![1.5, 1.5, 1., 1.]).unwrap())
            .unwrap();
        p.set_objective(vec![1., 2., 1., 4.]).unwrap();
        // Splitting the load evenly is feasible. Rounding the capacities
        // outwards gives a cheaper plan that violates the original gates.
        assert!(trial(&p, &ids, || false, None, || {}).is_none());
    }

    #[test]
    fn interruption_during_flow_enumeration_discards_the_partial_minimum() {
        let (p, ids) = instance(&[(0, 1, 1), (0, 1, 2)], &[-2, 2], 2.);
        let g = Network::read(&p, &ids).unwrap();
        let checks = std::cell::Cell::new(0);
        assert!(
            g.capacitated(&|| {
                checks.set(checks.get() + 1);
                checks.get() > 1
            })
            .is_none()
        );
        assert_eq!(checks.get(), 2);
    }

    #[test]
    fn excessive_or_disconnected_flow_choices_fall_back() {
        let edges = [(0, 1, 1), (0, 1, 2), (0, 1, 3)];
        let (p, ids) = instance(&edges, &[-1, 1], 128.);
        let g = Network::read(&p, &ids).unwrap();
        assert!(g.capacitated(&|| false).is_none());
        let (p, ids) = instance(&edges, &[-1, 1, 0], 2.);
        let g = Network::read(&p, &ids).unwrap();
        assert!(g.capacitated(&|| false).is_none());
    }

    #[test]
    fn saturation_never_wraps_a_branch_or_split_to_a_cheaper_price() {
        let edges = [(0, 1, 1), (0, 2, 2), (0, 1, 0)];
        let (mut p, ids) = instance(&edges, &[-600_000, 300_000, 300_000], 600_000.);
        let mut cost = p.objective().to_vec();
        cost[..3].copy_from_slice(&[10_000., 10_000., 1_000_000.]);
        p.set_objective(cost.clone()).unwrap();
        assert!(trial(&p, &ids, || false, None, || {}).is_none());

        // The costly parallel alternative and the split above overflow
        // the table. A cheaper parallel arc still gives an exact total.
        cost[2] = 1000.;
        p.set_objective(cost).unwrap();
        let (point, bound) = trial(&p, &ids, || false, None, || {}).unwrap();
        assert_eq!(bound, Some(3_299_999_995.));
        assert_eq!(point.objective, 3_299_999_995.);
    }

    #[test]
    fn priced_forests_match_all_small_flows() {
        let mut next = super::super::random_index(5131);

        for case in 0_u64..128 {
            let arcs = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (2, 1), (1, 3)];
            let edges = arcs.map(|(u, v)| (u, v, next(21) as u64));
            let rates = arcs.map(|_| next(11) as u64);
            let mut demand = [0; 4];

            for _ in 0..2 {
                demand[next(4)] -= 1;
                demand[next(4)] += 1;
            }

            let mut best = u64::MAX;
            let mut limited = u64::MAX;
            let limits: [u64; 7] = std::array::from_fn(|j| 1 + ((case >> j) & 1_u64));

            for mut code in 0..3_u64.pow(edges.len() as u32) {
                let mut net = [0; 4];
                let mut cost = 0;

                let mut fits = true;

                for ((&(u, v, fee), &rate), cap) in edges.iter().zip(&rates).zip(limits) {
                    let x = code % 3;
                    code /= 3;
                    fits &= x <= cap;

                    if x > 0 {
                        cost += fee + rate * x;
                        net[u] -= x as i64;
                        net[v] += x as i64;
                    }
                }
                if net == demand {
                    best = best.min(cost);

                    if fits {
                        limited = limited.min(cost);
                    }
                }
            }

            let (mut p, ids) = instance(&edges, &demand, 2.);
            let mut cost = p.objective().to_vec();
            cost[..edges.len()].copy_from_slice(&rates.map(|rate| rate as f64));
            p.set_objective(cost).unwrap();
            let graph = Network::read(&p, &ids).unwrap();
            let (x, bound) = graph.forest(None, &|| false).unwrap();
            let point = candidate(&p, x, &ids, 0.).unwrap();
            assert_eq!(bound, best, "network {case}");
            assert_eq!(point.objective, best as f64 - 7.);

            let mut hi = limits.map(|u| u as f64).to_vec();
            hi.resize(p.num_vars(), 1.);
            p.set_var_bounds(Bounds::new(vec![0.; p.num_vars()], hi).unwrap())
                .unwrap();
            let graph = Network::read(&p, &ids).unwrap();
            let result = graph.capacitated(&|| false);

            if limited == u64::MAX {
                assert!(result.is_none());
            } else {
                let (x, bound) = result.unwrap();
                assert_eq!(bound, limited, "bounded network {case}");
                let point = candidate(&p, x, &ids, 0.).unwrap();
                assert_eq!(point.objective, limited as f64 - 7.);
            }
        }
    }

    #[test]
    fn reroute_when_only_one_source_can_reach_the_last_sink() {
        let (p, ids) = instance(&[(0, 2, 1), (1, 2, 2), (0, 3, 3)], &[-1, -1, 1, 1], 1.);
        let (point, _) = trial(&p, &ids, || false, None, || {}).unwrap();
        assert_eq!(point.x, [0., 1., 1., 0., 1., 1.]);
    }

    #[test]
    fn interrupted_or_over_capacity_routes_cannot_claim_optimality() {
        let (p, ids) = instance(&[(0, 1, 1), (1, 2, 1)], &[-2, 1, 1], 1.);
        assert!(trial(&p, &ids, || false, None, || {}).is_none());
        assert!(trial(&p, &ids, || true, None, || {}).is_none());
        assert!(Network::read(&p, &[2, 2]).is_none());
    }
}
