//! Each vehicle can pay to visit any subset of its stops. Distinct
//! subsets and conflicting classes compete as alternatives for the
//! same capacity. Once chosen, a trip has one fixed fee and a single
//! incoming capacity arc, just like an individual dispatch.

use super::super::{Dispatch, STREAMS, calendar::Offers, read::small};
use super::{NONE, Orders, Problem, read::carriers};

pub(in crate::pdlp::milp::backlog::plan) fn combinations(
    p: &Problem,
    o: &Orders,
    n: usize,
    cell: &[usize],
    offers: &mut Offers<'_>,
) -> Option<()> {
    let (space, vehicles) = carriers(p, o, cell)?;
    let mut routes = Vec::new();

    let mut owner = vec![u16::MAX; p.num_vars()];

    for (j, &slot) in cell.iter().enumerate() {
        let l = o.link[j];

        if slot == NONE || l.gate == NONE {
            continue;
        }

        let s = space[j];

        if s.weight == 0 {
            return None;
        }

        // A single paid switch must never be billed to two trips.
        let prior = std::mem::replace(&mut owner[l.gate], s.vehicle);

        if prior != u16::MAX && prior != s.vehicle {
            return None;
        }
        routes.push((s.vehicle, l.mode, l.gate, j));
    }
    routes.sort_unstable();

    for loads in routes.chunk_by(|a, b| a.0 == b.0) {
        let (vehicle, mode, _, first) = loads[0];
        let day = cell[first] / n;

        if loads.len() > n
            || loads
                .iter()
                .any(|&(_, m, _, j)| m.abs() != mode.abs() || cell[j] / n != day)
        {
            return None;
        }

        // Opposite signs of the same packing row prove that selecting
        // a shipment in one class rules out the other class entirely.
        for class in loads.chunk_by(|a, b| a.1 == b.1) {
            let mut visit = [0u8; STREAMS];
            let mut gates = [0usize; STREAMS];
            let mut count = 0;

            for &(_, _, gate, j) in class {
                if count == 0 || gates[count - 1] != gate {
                    gates[count] = gate;
                    count += 1;
                }
                visit[count - 1] |= 1 << (cell[j] % n);
            }
            for subset in 1..(1usize << count) {
                let mut d = Dispatch {
                    gate: gates[subset.trailing_zeros() as usize] as u16,
                    choice: vehicle + 1,
                    day,
                    fee: 0,
                    capacity: 0,
                    modes: [0; 2],
                    deliveries: [u16::MAX; STREAMS],
                    rates: [0; STREAMS],
                };

                for i in 0..count {
                    if subset & (1 << i) != 0 {
                        d.modes[0] |= visit[i];
                        d.fee += small(p.sense().sign() * p.objective()[gates[i]])?;
                    }
                }

                let mut lightest = u32::MAX;

                for &(_, _, _, j) in class {
                    let k = cell[j] % n;

                    if d.modes[0] & (1 << k) == 0 {
                        continue;
                    }
                    d.deliveries[k] = j as u16;
                    d.rates[k] = small(p.sense().sign() * p.objective()[j])? as u32;
                    lightest = lightest.min(space[j].weight);
                }
                // Rounding up and charging each unit its smallest
                // possible volume relaxes the row. The original weights
                // and all fees are checked again on the lifted flow.
                d.capacity = (vehicles[vehicle as usize].free as usize).div_ceil(lightest as usize);
                offers.add(d)?;
            }
        }
    }
    Some(())
}
