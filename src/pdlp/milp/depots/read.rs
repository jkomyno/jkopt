//! Infer directed components from flow balance and service equations.
//! Names, row units and the ordering of customers and vehicles are irrelevant.

use super::{Arc, Fleet, NONE, Node, Problem, STOPS, VEHICLES, rounding};

fn direction(
    columns: &[u32],
    values: &[f64],
    positive: bool,
    owners: &[usize],
    arcs: &[Arc],
) -> Option<usize> {
    let mut client = None;

    for (&j, &v) in columns.iter().zip(values) {
        let j = j as usize;

        if (v > 0.) == positive {
            if arcs[j].from != NONE || client.is_some_and(|c| owners[j] != c) {
                return None;
            }
            client = Some(owners[j]);
        } else if arcs[j].to != NONE {
            return None;
        }
    }

    client
}

impl Fleet {
    pub(super) fn read(p: &Problem, stop: &dyn Fn() -> bool) -> Option<Self> {
        let a = p.constraints();
        let bounds = p.row_bounds();
        let mut customers = 0;

        let mut owners = vec![0; p.num_vars()];
        let mut nodes = Vec::new();

        for i in 0..p.num_rows() {
            let b = bounds.lower()[i];

            if b != bounds.upper()[i] {
                continue;
            }
            let (cols, values) = a.row(i);

            if cols.len() < 2 {
                continue;
            }

            if b != 0. && values.iter().all(|&x| x == b) {
                if customers >= STOPS {
                    return None;
                }
                for &j in cols {
                    if owners[j as usize] != 0 {
                        return None;
                    }
                    owners[j as usize] = 1 << customers;
                }

                customers += 1;
            } else if b == 0.
                && values[0] != 0.
                && values.iter().all(|x| x.abs() == values[0].abs())
            {
                if nodes.len() == 64 {
                    return None;
                }
                nodes.push(Node {
                    row: i,
                    customer: usize::MAX,
                    vehicle: NONE,
                });
            }
        }

        let size = 1 << customers;

        if customers < 2 || nodes.len() < customers + 1 || p.num_rows() < size - 1 || stop() {
            return None;
        }

        // All outgoing arcs of a customer share a service equation.
        // A depot has none. If both sides look possible, a neighboring
        // equation can settle the direction on a later pass.
        let mut arcs = vec![
            Arc {
                from: NONE,
                to: NONE,
                direct: 0,
                pair: 0
            };
            p.num_vars()
        ];

        let mut left = nodes.len();

        while left > 0 {
            let before = left;

            for (i, node) in nodes.iter_mut().enumerate() {
                if node.customer != usize::MAX {
                    continue;
                }

                let (cols, values) = a.row(node.row);
                let read = |s| direction(cols, values, s, &owners, &arcs);
                let (positive, client) = match (read(true), read(false)) {
                    (Some(c), None) => (true, c),
                    (None, Some(c)) => (false, c),
                    (Some(_), Some(_)) => continue,
                    (None, None) => return None,
                };
                node.customer = client;

                for (&j, &v) in cols.iter().zip(values) {
                    let e = &mut arcs[j as usize];

                    if (v > 0.) == positive {
                        e.from = i;
                    } else {
                        e.to = i;
                    }
                }

                left -= 1;
            }

            if before == left || stop() {
                return None;
            }
        }

        let mut flags = Vec::new();
        let mut neighbors = [0u64; 64];

        for (j, e) in arcs.iter().enumerate() {
            match (e.from, e.to) {
                (NONE, NONE) => {
                    if owners[j] == 0 {
                        if flags.len() >= 64 {
                            return None;
                        }
                        flags.push(j);
                    }
                }
                (NONE, _) | (_, NONE) => return None,
                (u, v) => {
                    neighbors[u] |= 1 << v;
                    neighbors[v] |= 1 << u;
                }
            }
        }

        let mut vehicles = 0;

        for i in 0..nodes.len() {
            if nodes[i].vehicle != NONE {
                continue;
            }

            if vehicles == VEHICLES {
                return None;
            }

            let mut queue = 1u64 << i;
            let mut seen = 0;

            while queue != 0 {
                let j = queue.trailing_zeros() as usize;
                seen |= 1u64 << j;
                queue = (queue | neighbors[j]) & !seen;
                nodes[j].vehicle = vehicles;
            }
            if seen.count_ones() as usize > super::VISITS {
                return None;
            }

            vehicles += 1;
        }

        let mut fleet = Self {
            arcs,
            nodes,
            flags,
            pairs: Vec::new(),
            allowed: vec![true; vehicles * size],
            size,
        };
        fleet.restrictions(p, stop)?;
        Some(fleet)
    }

    fn restrictions(&mut self, p: &Problem, stop: &dyn Fn() -> bool) -> Option<()> {
        let mut cuts = vec![false; self.size];

        let mut weights = vec![0.; self.arcs.len()];

        let mut sums = vec![0.; self.size];
        let mut returns = [false; VEHICLES];
        let bounds = p.row_bounds();

        for row in 0..p.num_rows() {
            if row % 128 == 0 && stop() {
                return None;
            }
            let (cols, values) = p.constraints().row(row);

            for (sign, b) in [(1., bounds.upper()[row]), (-1., -bounds.lower()[row])] {
                if !b.is_finite() {
                    continue;
                }

                if b < 0. {
                    // A positive requirement supported solely by arcs
                    // entering S forbids a closed cycle on exactly S.
                    let mut from = 0;
                    let mut to = 0;
                    let entering = cols.iter().zip(values).all(|(&j, &v)| {
                        let e = self.arcs[j as usize];

                        if e.from == NONE || v * sign >= 0. || self.nodes[e.to].customer == 0 {
                            return false;
                        }
                        from |= self.nodes[e.from].customer;
                        to |= self.nodes[e.to].customer;
                        true
                    });

                    if entering && from & to == 0 {
                        cuts[to] = true;
                    }

                    continue;
                }

                let mut negative = cols.iter().zip(values).filter(|(_, v)| **v * sign < 0.);

                if let Some((&j, _)) = negative.next() {
                    if negative.next().is_none()
                        && let Some(bit) = self.flags.iter().position(|&x| x == j as usize)
                    {
                        self.activation(cols, values, sign, b, 1 << bit);
                    }

                    continue;
                }

                for (&j, &v) in cols.iter().zip(values) {
                    weights[j as usize] = v * sign;
                }
                self.capacity(&weights, b, &mut returns, &mut sums);

                for &j in cols {
                    weights[j as usize] = 0.;
                }
            }
        }

        let vehicles = self.allowed.len() / self.size;

        if !returns[..vehicles].iter().all(|&v| v) || !cuts[1..].iter().all(|&v| v) {
            return None;
        }
        Some(())
    }

    // With only one negative coefficient, a single large term or
    // two terms exceeding half the allowance force that flag. Missing
    // implications only weaken the resulting bound.
    fn activation(&mut self, cols: &[u32], values: &[f64], sign: f64, b: f64, flag: u64) {
        let mut pair = false;

        for (&j, &v) in cols.iter().zip(values) {
            let e = &mut self.arcs[j as usize];
            let w = v * sign;

            if w > b {
                e.direct |= flag;
            } else if w * 2. > b && e.from != NONE && self.pairs.len() < 64 {
                pair = true;
                e.pair |= 1 << self.pairs.len();
            }
        }
        if pair {
            self.pairs.push(flag);
        }
    }

    // Each customer contributes at least the cheapest outgoing weight.
    // Test a vehicle in isolation, dropping other nonnegative terms.
    fn capacity(
        &mut self,
        weights: &[f64],
        b: f64,
        returns: &mut [bool; VEHICLES],
        sums: &mut [f64],
    ) {
        let mut load = [[f64::INFINITY; STOPS]; VEHICLES];
        let mut back = [f64::INFINITY; VEHICLES];

        for (edge, &w) in self.arcs.iter().zip(weights) {
            if edge.from == NONE {
                continue;
            }
            let u = &self.nodes[edge.from];

            if u.customer == 0 {
                continue;
            }

            let k = u.vehicle;
            let i = u.customer.trailing_zeros() as usize;
            load[k][i] = load[k][i].min(w);

            if self.nodes[edge.to].customer == 0 {
                back[k] = back[k].min(w);
            }
        }
        for (k, allowed) in self.allowed.chunks_exact_mut(self.size).enumerate() {
            returns[k] |= back[k] * 2. > b;

            for mask in 1..self.size {
                let w = load[k][mask.trailing_zeros() as usize];
                let prior = sums[mask & (mask - 1)];
                sums[mask] = if w.is_finite() && prior.is_finite() {
                    rounding::sum(w, prior).0
                } else {
                    f64::INFINITY
                };
                allowed[mask] &= sums[mask] <= b;
            }
        }
    }
}
