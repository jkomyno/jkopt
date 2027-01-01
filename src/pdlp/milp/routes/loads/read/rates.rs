//! Recover one price per hop, allowing exact transfers along
//! balance and split equalities in either direction.

use super::super::Order;
use super::{Fleet, K, N, NONE, Problem, Reader, units};

// Preserve each binary64 price as an exact number of ticks, reserving
// room for differences along paths and the excess-cost comparison.
pub(super) fn tick(p: &Problem) -> Option<f64> {
    let base = units::price_tick(p)?;
    let limit = (1u128 << 88) as f64 * base;
    p.objective()
        .iter()
        .all(|c| c.abs() < limit)
        .then_some(p.sense().sign() * base)
}

// The price per hop can be rational even for integer arc prices.
#[derive(Clone, Copy)]
pub(super) struct Rate {
    pub(super) num: i128,
    pub(super) den: i128,
}

impl Rate {
    fn check(rate: &mut Option<Self>, mut num: i128, mut den: i128) -> Option<()> {
        if den == 0 {
            return (num == 0).then_some(());
        }
        if den < 0 {
            den = -den;
            num = -num;
        }

        if num <= 0 || rate.is_some_and(|r| r.num * den != num * r.den) {
            return None;
        }

        *rate = Some(Self { num, den });
        Some(())
    }
}

#[derive(Clone, Copy, Default)]
struct Potential {
    start: [i128; K],
    steps: i128,
}

impl Fleet {
    // Write the sum of the total and carrier prices as a common
    // charge per leg and a difference of stop potentials. On the first
    // carrier, the potential is affine in the unknown rate. On the
    // others only the difference from the first price matters. Those
    // differences must vanish at every unconstrained transfer point.
    pub(super) fn pricing(
        &self,
        r: &Reader<'_>,
        o: &Order,
        protected: u64,
        rate: &mut Option<Rate>,
    ) -> Option<()> {
        let k = self.vehicles.len();
        let mut pot = [None; N];

        // Start each component at an unconstrained vertex if possible.
        for root in (0..self.n)
            .filter(|&v| protected >> v & 1 == 0)
            .chain(0..self.n)
        {
            if pot[root].is_some() {
                continue;
            }
            pot[root] = Some(Potential::default());
            let mut queue = 1u64 << root;

            while queue != 0 {
                let u = queue.trailing_zeros() as usize;
                queue &= queue - 1;
                let here = pot[u]?;

                for v in 0..self.n {
                    for (idx, sign) in [(o.flow[u * N + v], 1i128), (o.flow[v * N + u], -1)] {
                        if idx == NONE {
                            continue;
                        }
                        let s = &self.split[usize::from(idx)];
                        let f = r.cost(s.parts[0]);
                        let mut next = here;
                        next.steps += sign;
                        next.start[0] -= sign * (r.cost(s.total) + f);

                        for (x, &j) in next.start[1..k].iter_mut().zip(&s.parts[1..]) {
                            *x -= sign * (r.cost(j) - f);
                        }

                        if let Some(old) = pot[v] {
                            if old.start[1..k] != next.start[1..k] {
                                return None;
                            }
                            Rate::check(
                                rate,
                                old.start[0] - next.start[0],
                                next.steps - old.steps,
                            )?;
                        } else {
                            if protected >> v & 1 == 0 && next.start[1..k].iter().any(|&x| x != 0) {
                                return None;
                            }
                            pot[v] = Some(next);
                            queue |= 1 << v;
                        }
                    }
                }
            }
        }
        Some(())
    }
}
