//! Periodic potential differences. For a fixed integer lap count the
//! continuous potentials may be rounded together by floor(x + t), with
//! a common t in [0,1). Integral difference bounds are preserved, and
//! averaging over t gives the original objective. Thus an integer
//! optimum exists, even when the potentials are declared continuous.
//!
//! Optimize relative phases after removing lap bounds. Lift the result
//! back to actual laps and require equality with the proved lower bound
//! and exact feasibility in the original problem.

pub(super) mod circuit;
mod lift;

use super::{Incumbent, Problem, candidate, differences::Network};
use crate::Sense;

const N: usize = 256;
const MAX_PERIOD: usize = 64;

struct Event {
    a: usize,
    b: usize,
    lap: usize,
    lo: i32,
    hi: i32,
    weight: i64,
}

struct Model {
    period: i32,
    events: Vec<Event>,
}

struct Lift {
    initial: [i32; N],
    gradient: Vec<i64>,
    offset: i64,
    intervals: Vec<(usize, usize, i32, i32)>,
    gates: Vec<Gate>,
}

struct Gate {
    a: usize,
    b: usize,
    allowed: u64,
    period: i32,
}

impl Gate {
    // When the current value lies in a forbidden run, return the
    // adjacent legal differences on its two sides.
    fn gap(&self, v: i32) -> Option<(i32, i32)> {
        let r = v.rem_euclid(self.period);

        if self.allowed >> r & 1 != 0 {
            return None;
        }
        Some((self.previous(v), self.next(v)))
    }

    fn next(&self, v: i32) -> i32 {
        let r = v.rem_euclid(self.period);
        let suffix = self.allowed >> r;

        if suffix != 0 {
            v + suffix.trailing_zeros() as i32
        } else {
            v - r + self.period + self.allowed.trailing_zeros() as i32
        }
    }

    fn previous(&self, v: i32) -> i32 {
        let r = v.rem_euclid(self.period);
        let prefix = self.allowed << (63 - r);

        if prefix != 0 {
            v - prefix.leading_zeros() as i32
        } else {
            v - r - self.period + 63 - self.allowed.leading_zeros() as i32
        }
    }
}

impl Model {
    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();

        if ids.is_empty()
            || n <= ids.len()
            || ids.len() > 2048
            || n - ids.len() > 512
            || p.num_rows() < ids.len()
            || p.num_rows() > 2 * ids.len()
            || p.constraints().nnz() != 3 * p.num_rows()
            || p.sense() != Sense::Minimize
            || ids.iter().any(|&j| p.objective()[j] < 0.)
        {
            return None;
        }
        // Lap indices start at one. Potential columns stay zero
        // until we assemble the implied objective in the same buffer.
        let mut index = vec![0_i32; n];
        let mut arcs = Vec::with_capacity(ids.len());

        for &j in ids {
            index[j] = arcs.len() as i32 + 1;
            arcs.push(Event {
                a: n,
                b: n,
                lap: j,
                lo: i32::MIN,
                hi: i32::MAX,
                weight: 0,
            });
        }

        let mut period = 0;
        let rows = p.row_bounds();

        for i in 0..p.num_rows() {
            let (cols, vs) = p.constraints().row(i);

            if cols.len() != 3 {
                return None;
            }

            let mut lap = None;
            let (mut a, mut b) = (n, n);

            for (&j, &v) in cols.iter().zip(vs) {
                let j = j as usize;

                if index[j] != 0 {
                    let k = (index[j] - 1) as usize;

                    if !(2.0..=MAX_PERIOD as f64).contains(&v.abs())
                        || v.fract() != 0.
                        || (period != 0 && period != v.abs() as i32)
                    {
                        return None;
                    }
                    lap = Some((k, v.signum()));
                    period = v.abs() as i32;
                } else if v == -1. {
                    a = j;
                } else if v == 1. {
                    b = j;
                } else {
                    return None;
                }
            }
            if a == n || b == n {
                return None;
            }

            let (k, s) = lap?;
            let (lo, hi) = if s > 0. {
                (rows.lower()[i], rows.upper()[i])
            } else {
                std::mem::swap(&mut a, &mut b);
                (-rows.upper()[i], -rows.lower()[i])
            };

            let edge = &mut arcs[k];

            if edge.a != n && (edge.a != a || edge.b != b) {
                return None;
            }
            edge.a = a;
            edge.b = b;
            let integer = |v: f64| (v.abs() <= 1_000_000. && v.fract() == 0.).then_some(v as i32);

            if lo.is_finite() {
                edge.lo = edge.lo.max(integer(lo)?);
            }

            if hi.is_finite() {
                edge.hi = edge.hi.min(integer(hi)?);
            }
        }

        // Match every potential coefficient to the weighted incidence
        // vector. This is what makes a common phase shift cost neutral.
        // At most 2048 events contribute 8192 each. A lap costs
        // at most 64 times that weight. Every value fits i32.
        let mut balance = index;

        for e in &mut arcs {
            let c = p.objective()[e.lap];
            let weight = c / period as f64;

            if e.a == n
                || e.lo == i32::MIN
                || e.hi == i32::MAX
                || e.lo > e.hi
                || e.hi - e.lo >= period
                || !(0.0..=8192.).contains(&weight)
                || weight.fract() != 0.
                || weight * period as f64 != c
            {
                return None;
            }
            e.weight = weight as i64;
            balance[e.lap] = c as i32;
            balance[e.a] -= weight as i32;
            balance[e.b] += weight as i32;
        }

        if balance
            .into_iter()
            .zip(p.objective())
            .any(|(v, &c)| f64::from(v) != c)
        {
            return None;
        }

        Some(Self {
            period,
            events: arcs,
        })
    }
}

struct Search<'a> {
    network: Network<'a, N>,
    gates: &'a [Gate],
    best: [i32; N],
    cost: i64,
}

impl Search<'_> {
    fn visit(&mut self, depth: usize) -> Option<()> {
        if self.network.bound >= self.cost {
            return Some(());
        }

        if depth >= N {
            return None;
        }
        // Prefer short intervals. The next forbidden run splits an
        // integer difference into disjoint lower and upper alternatives.
        for g in self.gates {
            let delta = self.network.x[g.b] - self.network.x[g.a];

            if let Some((lo, hi)) = g.gap(delta) {
                let mut children = [(g.a, g.b, lo), (g.b, g.a, -hi)];

                if delta - lo > hi - delta {
                    children.reverse();
                }

                let mark = self.network.save();

                for (a, b, w) in children {
                    if self.network.enforce(a, b, w, self.cost)? {
                        self.visit(depth + 1)?;
                    }
                    self.network.restore(mark);

                    if self.cost == self.network.bound {
                        break;
                    }
                }
                return Some(());
            }
        }
        self.cost = self.network.bound;
        self.best = self.network.x;
        Some(())
    }
}

fn minimize(model: &Lift, stop: &dyn Fn() -> bool) -> Option<(i64, [i32; N])> {
    let n = model.gradient.len();
    let mut network = Network::new(n, model.initial, 2 * model.intervals.len() + N, stop);

    for &(a, b, l, h) in &model.intervals {
        network.push(a, b, h, i64::MAX)?;
        network.push(b, a, -l, i64::MAX)?;
    }
    network.initialize(&model.gradient, model.offset)?;
    let mut search = Search {
        network,
        gates: &model.gates,
        best: [0; N],
        cost: i64::MAX,
    };
    search.visit(0)?;
    (search.cost != i64::MAX).then_some((search.cost, search.best))
}

pub(super) fn trial(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let model = Model::read(p, ids)?;
    let (lift, coordinates) = model.lift(p.num_vars(), &stop)?;
    let (cost, phases) = minimize(&lift, &stop)?;

    let mut x = vec![0.; p.num_vars()];

    for (j, &(i, d)) in coordinates.iter().enumerate() {
        if i != usize::MAX {
            x[j] = (phases[i] + d).rem_euclid(model.period) as f64;
        }
    }
    for e in model.events {
        let delta = x[e.b] as i32 - x[e.a] as i32;
        let lap = (e.lo - delta + model.period - 1).div_euclid(model.period);
        x[e.lap] = lap as f64;
    }
    let point = candidate(p, x, ids, 0.)?;
    // The phase search prices only the weighted differences. A
    // change of lap origin adds a constant independent of all gates.
    // Require exact addition before reporting a closed bound.
    let bound = super::reduce::exact(super::rounding::sum(cost as f64, p.offset()))?;
    (point.objective == bound).then_some(point)
}

#[cfg(test)]
mod tests;
