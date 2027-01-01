//! Recover switches, stop order and activation charges. The price
//! of an admissible route depends on its vehicle and shipment lengths.

mod flows;
mod rates;
mod rows;

use super::{Fleet, K, N, NONE, Problem, Vehicle, binary_mask, units};
use rates::{Rate, tick};
use rows::{Rows, Term};

const MAX_COLUMNS: usize = 4096;

#[derive(Clone, Copy, PartialEq, Eq)]
struct Arc {
    from: u16,
    to: u16,
    reversed: bool,
}

fn agree(slot: &mut u16, value: u16) -> Option<()> {
    if *slot != NONE && *slot != value {
        return None;
    }

    *slot = value;
    Some(())
}

struct Reader<'a> {
    p: &'a Problem,
    binary: Vec<bool>,
    rows: Rows,
    tick: f64,
    flip: Vec<bool>,
}

impl Reader<'_> {
    fn cost(&self, j: u16) -> i128 {
        let j = usize::from(j);
        let c = (self.p.objective()[j] / self.tick) as i128;

        if self.flip[j] { -c } else { c }
    }

    fn bit(&self, j: u16) -> bool {
        self.binary[usize::from(j)]
    }

    // If the control is enabled, the inequality must strictly
    // increase the clock. The other direction need not be tight.
    fn arc(&self, row: &[Term], sign: i32, rhs: i32) -> Option<(u16, Arc)> {
        if !(2..=3).contains(&row.len()) {
            return None;
        }

        let (mut from, mut to) = (NONE, NONE);
        let mut switch = None;

        for &Term(j, v) in row {
            let a = sign * v;

            if self.bit(j) {
                if switch.is_some() || a.abs() < 2 || rhs >= a.max(0) || rhs < a.min(0) {
                    return None;
                }
                switch = Some((j, a < 0));
            } else {
                if self.cost(j) != 0 {
                    return None;
                }
                match a {
                    1 if from == NONE => from = j,
                    -1 if to == NONE => to = j,
                    _ => return None,
                }
            }
        }
        let (j, reversed) = switch?;
        (to != NONE && to != from).then_some((j, Arc { from, to, reversed }))
    }

    fn vehicles(&mut self, ids: &[usize]) -> Option<Vec<Vehicle>> {
        let mut arcs = vec![None; self.p.num_vars()];

        for (row, sign, rhs) in self.rows.sides() {
            if let Some((j, arc)) = self.arc(row, sign, rhs)
                && arcs[usize::from(j)]
                    .replace(arc)
                    .is_some_and(|old| old != arc)
            {
                return None;
            }
        }

        let mut charges = [NONE; K];
        let mut k = 0;

        for &j in ids {
            let c = self.cost(j as u16);
            self.flip[j] = if let Some(arc) = arcs[j] {
                arc.reversed
            } else {
                *charges.get_mut(k)? = j as u16;
                k += 1;
                c < 0
            };
        }

        self.rows.orient(&self.flip)?;

        let mut vehicles = Vec::with_capacity(k);
        let mut size = 0;

        for (row, rhs) in self.rows.equalities() {
            if rhs != 1
                || !(2..=N).contains(&row.len())
                || !row.iter().all(|&Term(j, a)| {
                    a == 1 && arcs[usize::from(j)].is_some_and(|e| e.from == NONE)
                })
            {
                continue;
            }
            if vehicles.len() == k || size != 0 && row.len() != size {
                return None;
            }
            size = row.len();
            let mut v = Vehicle::new();

            for (i, &Term(j, _)) in row.iter().enumerate() {
                v.first[i] = j;
                let t = arcs[usize::from(j)].take()?.to;

                if v.clocks.contains(&t) || vehicles.iter().any(|u: &Vehicle| u.clocks.contains(&t))
                {
                    return None;
                }
                v.clocks[i] = t;
            }

            vehicles.push(v);
        }

        if k == 0 || vehicles.len() != k {
            return None;
        }

        for &j in ids {
            let Some(e) = arcs[j] else {
                continue;
            };

            if e.from == NONE {
                return None;
            }

            let v = vehicles.iter_mut().find(|v| v.clocks.contains(&e.from))?;
            let a = v.clocks.iter().position(|&t| t == e.from)?;

            if let Some(b) = v.clocks.iter().position(|&t| t == e.to) {
                agree(&mut v.gates[a * N + b], j as u16)?;
            } else {
                agree(&mut v.terminal, e.to)?;
                agree(&mut v.last[a], j as u16)?;
            }
        }

        // Unit source, exact balances and a strict order leave one
        // simple path per vehicle, possibly with no internal arc.
        let mut need = Vec::with_capacity(2 * N);

        for i in 0..k {
            let v = &vehicles[i];

            if v.terminal == NONE
                || v.last[..size].contains(&NONE)
                || v.gates.iter().all(|&y| y == NONE)
            {
                return None;
            }

            if vehicles.iter().any(|w| w.clocks.contains(&v.terminal))
                || vehicles[..i].iter().any(|w| w.terminal == v.terminal)
            {
                return None;
            }

            for a in 0..size {
                need.clear();
                need.push(Term(v.first[a], -1));
                need.push(Term(v.last[a], 1));

                for b in 0..size {
                    for (g, s) in [(v.gates[a * N + b], 1), (v.gates[b * N + a], -1)] {
                        if g != NONE {
                            need.push(Term(g, s));
                        }
                    }
                }
                if !self.rows.equals(&mut need, 0) {
                    return None;
                }
            }

            // A terminal arc exposes the potential on its stop.
            // Subtracting these multiples of the balance equations
            // leaves a common price on starts and zero on links.
            let potential = |a: usize| self.cost(v.last[a]);
            let base = self.cost(v.first[0]) + potential(0);

            for u in 0..size {
                if self.cost(v.first[u]) + potential(u) != base {
                    return None;
                }
                for w in 0..size {
                    let y = v.gates[u * N + w];

                    if y != NONE && self.cost(y) != potential(u) - potential(w) {
                        return None;
                    }
                }
            }

            let z = charges[..k].iter_mut().find(|z| {
                **z != NONE
                    && v.gates.iter().all(|&g| {
                        g == NONE
                            || self
                                .rows
                                .find(&mut [Term(g, 1), Term(**z, -1)])
                                .is_some_and(|(_, hi)| hi <= 0)
                    })
            })?;
            vehicles[i].paid = *z;
            *z = NONE;
        }

        Some(vehicles)
    }
}

pub(super) struct Input {
    pub(super) fleet: Fleet,
    rate: Rate,
    fees: [i128; K],
    flip: Vec<bool>,
    rows: Rows,
}

// Each destination and the terminal need a strict clock increase.
// Reject models lacking these rows before allocating a column mask.
fn clock_rows(p: &Problem, ids: &[usize]) -> bool {
    let mut need = ids.len().saturating_sub(K * (N + 1)).max(3);

    if !p
        .objective()
        .iter()
        .zip(p.var_bounds().upper())
        .any(|(&c, &hi)| c == 0. && hi >= 2.)
    {
        return false;
    }

    for i in 0..p.num_rows() {
        let (js, vs) = p.constraints().row(i);

        if js.len() == 3
            && (0..3).any(|a| {
                let b = (a + 1) % 3;
                vs[a] == -vs[b]
                    && vs[(a + 2) % 3].abs() > vs[a].abs()
                    && p.objective()[js[a] as usize] == 0.
                    && p.objective()[js[b] as usize] == 0.
            })
        {
            need -= 1;

            if need == 0 {
                return true;
            }
        }
    }
    false
}

pub(super) fn extract(p: &Problem, ids: &[usize]) -> Option<Input> {
    if !(5..=K * N * (N + 1) + K).contains(&ids.len())
        || p.num_vars() > MAX_COLUMNS
        || p.num_vars() <= ids.len()
        || p.num_rows() > 8192
        || p.constraints().nnz() > 100_000
        || p.var_bounds().lower().iter().any(|&v| v != 0.)
        || !clock_rows(p, ids)
    {
        return None;
    }
    let binary = binary_mask(p.var_bounds(), ids)?;

    if p.var_bounds()
        .upper()
        .iter()
        .any(|&v| v.is_finite() && (v.fract() != 0. || v > 1_048_576.))
    {
        return None;
    }

    let mut r = Reader {
        p,
        binary,
        tick: tick(p)?,
        rows: Rows::new(p)?,
        flip: vec![false; p.num_vars()],
    };
    let mut vehicles = r.vehicles(ids)?;
    vehicles.sort_by_key(|v| r.cost(v.paid));
    let mut fees = [0; K];

    for (fee, v) in fees.iter_mut().zip(&vehicles) {
        *fee = r.cost(v.paid);
    }
    let k = vehicles.len();
    let n = vehicles[0].first.iter().filter(|&&j| j != NONE).count();
    let mut f = Fleet {
        n,
        vehicles,
        limits: Vec::new(),
        orders: Vec::with_capacity(8),
        transfers: 0,
        capacity: 0,
        split: Vec::with_capacity(p.num_vars() / (k + 1)),
    };
    let rate = f.shipments(&r)?;
    Some(Input {
        fleet: f,
        flip: r.flip,
        rows: r.rows,
        rate,
        fees,
    })
}

impl Input {
    // All values are small integer multiples of 1/den. Check the
    // original rows with that common denominator before conversion.
    pub(super) fn restore(&self, p: &Problem, mut x: Vec<i64>, den: i64) -> Option<Vec<f64>> {
        if x.iter().any(|&v| v < 0 || v > (N + 1) as i64 * den) || !self.rows.holds(&x, den) {
            return None;
        }

        for (j, a) in x.iter_mut().enumerate() {
            if self.flip[j] {
                *a = den - *a;
            }
            let hi = p.var_bounds().upper()[j];

            // The common denominator fits in 48 bits. A loose
            // original bound may still need another 20 bits.
            if *a < 0 || hi.is_finite() && i128::from(*a) > i128::from(hi as i64) * i128::from(den)
            {
                return None;
            }
        }

        Some(x.into_iter().map(|a| a as f64 / den as f64).collect())
    }

    // Compare the minimum fees for two fleet sizes plus their
    // shipping costs. Cross-multiply only the fractional remainders.
    pub(super) fn no_more(
        &self,
        n: usize,
        a: super::Cost,
        m: usize,
        b: super::Cost,
    ) -> Option<bool> {
        let total = |k: usize, x: super::Cost| {
            let fees: i128 = self.fees[..k].iter().sum();
            let top = self.rate.num.checked_mul(i128::from(x.num))?;
            let bottom = self.rate.den * i128::from(x.den);
            Some((fees.checked_add(top / bottom)?, top % bottom, bottom))
        };
        let (x, r, s) = total(n, a)?;
        let (y, t, u) = total(m, b)?;
        Some(x < y || x == y && r * u <= t * s)
    }
}
