//! Make arc charges nonnegative before dropping unused edges and
//! depot-only cycles. A node potential cancels by flow balance. The
//! service equality and the cut into each single customer require
//! exactly one departure and one arrival across the whole fleet.
//! Thus every complete solution pays each customer adjustment once.

use super::{Fleet, NONE, Problem, STOPS, VISITS};
use crate::pdlp::milp::units::price_tick;

pub(super) fn read(p: &Problem, stop: &dyn Fn() -> bool) -> Option<(Fleet, Charges)> {
    let sign = p.sense().sign();

    if p.objective()
        .iter()
        .all(|&v| v.fract() == 0. && (0.0..=u32::MAX as f64).contains(&(sign * v)))
    {
        let fleet = Fleet::read(p, stop)?;
        let cost = p.objective().iter().map(|&v| (sign * v) as u64).collect();
        return Some((
            fleet,
            Charges {
                cost,
                tick: 1.,
                change: 0,
            },
        ));
    }

    // Reject unrelated models before allocating the graph. Every
    // service row is an equality whose terms all equal its RHS.
    let rows = p.row_bounds();
    let mut customers = 0;

    for i in 0..p.num_rows() {
        let b = rows.lower()[i];

        if b != 0. && b == rows.upper()[i] {
            let (_, a) = p.constraints().row(i);

            if a.len() >= 2 && a.iter().all(|&v| v == b) {
                customers += 1;

                if customers > STOPS {
                    return None;
                }
            }
        }
    }
    if customers < 2 || p.num_rows() < (1 << customers) - 1 {
        return None;
    }

    let tick = price_tick(p)?;

    if (p.offset() / tick).abs() > (1u64 << 48) as f64
        || p.objective()
            .iter()
            .any(|v| v.abs() / tick > u32::MAX as f64)
    {
        return None;
    }
    let fleet = Fleet::read(p, stop)?;
    let charges = normalize(&fleet, p, tick)?;
    Some((fleet, charges))
}

pub(super) struct Charges {
    pub(super) cost: Vec<u64>,
    pub(super) tick: f64,
    pub(super) change: i64,
}

fn normalize(g: &Fleet, p: &Problem, tick: f64) -> Option<Charges> {
    let sign = p.sense().sign();
    let raw = |j: usize| (sign * p.objective()[j] / tick) as i64;
    let mut potential = [0i64; 64];
    let mut inbound = [0; STOPS + 1];
    let mut outbound = [0; STOPS + 1];

    // Only depot-to-depot edges lack a customer adjustment. Relax
    // these edges from a zero source. Components have at most 16
    // nodes. A further improvement signals a negative cycle.
    for pass in 0..VISITS {
        let mut changed = false;

        for (u, node) in g.nodes.iter().enumerate() {
            if node.customer != 0 {
                continue;
            }

            for &j in p.constraints().row(node.row).0 {
                let j = j as usize;
                let arc = g.arcs[j];

                if arc.from == u && g.nodes[arc.to].customer == 0 {
                    let proposal = potential[u] + raw(j);

                    if proposal < potential[arc.to] {
                        potential[arc.to] = proposal;
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }

        if pass + 1 == VISITS {
            return None;
        }
    }

    // Zero denotes a depot. All customer indices are one-based.
    let client = |i: usize| {
        let c = g.nodes[i].customer;

        if c == 0 {
            0
        } else {
            c.trailing_zeros() as usize + 1
        }
    };

    let adjusted = |j: usize, edge: &super::Arc| raw(j) + potential[edge.from] - potential[edge.to];

    for (j, edge) in g.arcs.iter().enumerate() {
        if edge.from == NONE {
            continue;
        }
        let c = adjusted(j, edge);

        if c < 0 {
            let u = client(edge.from);
            let v = client(edge.to);

            if u != 0 {
                outbound[u] = outbound[u].min(c);
            } else if v != 0 {
                inbound[v] = inbound[v].min(c);
            } else {
                return None;
            }
        }
    }
    // A depot potential uses at most 15 signed 32-bit magnitudes.
    // Even two customer corrections and 4096 selected columns keep
    // the sum below 2^51, leaving room for the original offset.
    let mut cost = Vec::with_capacity(g.arcs.len());

    for (j, edge) in g.arcs.iter().enumerate() {
        let c = if edge.from == NONE {
            raw(j)
        } else {
            adjusted(j, edge) - outbound[client(edge.from)] - inbound[client(edge.to)]
        };
        cost.push(u64::try_from(c).ok()?);
    }
    Some(Charges {
        cost,
        tick,
        change: outbound.iter().chain(&inbound).sum(),
    })
}

#[cfg(test)]
mod tests {
    use super::super::{Arc, Node};
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn potentials_require_nonnegative_depot_cycles() {
        // A three-arc cycle through depots alone has no compulsory service.
        // Every balanced cycle must keep its original cost after repricing.
        let g = Fleet {
            nodes: (0..3)
                .map(|i| Node {
                    row: i,
                    vehicle: 0,
                    customer: 0,
                })
                .collect(),
            arcs: (0..3)
                .map(|i| Arc {
                    from: i,
                    to: (i + 1) % 3,
                    direct: 0,
                    pair: 0,
                })
                .collect(),
            flags: vec![],
            pairs: vec![],
            allowed: vec![],
            size: 1,
        };

        for end in [0., 1., 2., 3., 5.] {
            let p = Problem::minimize(
                vec![-5., 3., end],
                Csr::from_triplets(
                    3,
                    3,
                    [
                        (0, 0, 1.),
                        (0, 2, -1.),
                        (1, 1, 1.),
                        (1, 0, -1.),
                        (2, 2, 1.),
                        (2, 1, -1.),
                    ],
                )
                .unwrap(),
                Bounds::equal_to(vec![0.; 3]).unwrap(),
                Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
            )
            .unwrap();
            let charges = normalize(&g, &p, 1.);

            if end < 2. {
                assert!(charges.is_none());
            } else {
                let c = charges.unwrap();
                assert_eq!(c.change, 0);
                assert_eq!(c.cost.iter().sum::<u64>(), end as u64 - 2);
            }
        }
    }
}
