//! The LP selects a convex combination of two affine costs for each
//! resource. Its solution need not be optimal or even dual feasible.
//! Reprice all routes independently with downward-rounded coefficients.

use super::read::{entries, rhs};
use super::{Bounds, Kink, Model, Prices, Problem, Q, Resource, rounding};
use crate::Csr;

const BITS: u32 = 40;
pub(super) const ONE: i64 = 1 << BITS;
const MAX: i128 = 1 << 58;

pub(super) fn ticks(v: f64) -> Option<i64> {
    let v = (v * Q).floor();
    (v.abs() <= MAX as f64).then_some(v as i64)
}

fn mix(value: i64, fraction: i64) -> i64 {
    ((value as i128 * fraction as i128) >> BITS) as i64
}

impl Kink {
    // All possible loads are between lo and hi, inclusive. Charge only
    // the part of the positive function above its affine minorant.
    pub(super) fn residual(&self, lo: i64, hi: i64) -> i64 {
        if lo > self.threshold {
            let mut extra = 0;

            for &(factor, offset) in &self.higher {
                extra = extra.max(mix(lo, factor) - offset);
            }
            mix(lo - self.threshold, ONE - self.fraction) + extra
        } else if hi < self.threshold {
            mix(self.threshold - hi, self.fraction)
        } else {
            0
        }
    }
}

impl Model {
    pub(super) fn projection(&self, p: &Problem) -> Option<Problem> {
        let n = self.charges.len();
        let k = n + self.demands.len();
        let m = k + self.responses.len() - 1;
        let limits = self.responses.iter().map(|r| r.limits.len()).sum::<usize>();
        let mut cost = vec![0.; m + limits];

        let mut upper = vec![f64::INFINITY; m + limits];
        upper[..n].fill(1.);

        let mut base: Vec<_> = self.column.iter().map(|&j| p.objective()[j]).collect();

        // The small price LP needs one row per route. Count the
        // triplets before merging contributions from paired faces.
        let mut nnz = self.column.len();

        for r in &self.responses {
            nnz += r.takes.iter().filter(|&&a| a != 0).count();

            for lim in &r.limits {
                nnz += p.constraints().row(lim.row).0.len();
            }
        }
        for z in &self.charges {
            for &(row, _) in &z.faces[..2] {
                nnz += p.constraints().row(row).0.len() - 1;
            }
        }
        let mut matrix = Vec::with_capacity(nnz);

        for (i, d) in self.demands.iter().enumerate() {
            cost[n + i] = -(d.amount as f64);

            for &j in &d.routes {
                base[j] += p.objective()[self.gate[j]] / d.amount as f64;
                matrix.push((j, n + i, 1.));
            }
        }
        for (a, r) in self.responses[1..].iter().enumerate() {
            for (j, &v) in r.takes.iter().enumerate() {
                if v != 0 {
                    matrix.push((j, k + a, -1.));
                }
            }
            for &j in &r.branches {
                matrix.push((j, k + a, 1.));
            }
        }
        for (i, z) in self.charges.iter().enumerate() {
            let w = p.objective()[z.col];
            cost[i] = w * (rhs(p, z.faces[0]) - rhs(p, z.faces[1]));

            for (t, &(row, s)) in z.faces[..2].iter().enumerate() {
                for (j, v) in entries(p, row) {
                    if j == z.col {
                        continue;
                    }

                    let j = self.slot[j];
                    let slope = -s * v * w;

                    if t == 0 {
                        base[j] += slope;
                    }
                    matrix.push((j, i, if t == 0 { slope } else { -slope }));
                }
            }
        }

        for (i, row) in self.responses.iter().flat_map(|r| &r.limits).enumerate() {
            let t = m + i;
            cost[t] = row.capacity as f64 / 256.;

            for (j, v) in entries(p, row.row) {
                matrix.push((self.slot[j], t, -v.abs()));
            }
        }

        let width = cost.len();
        let b = Bounds::new(vec![f64::NEG_INFINITY; self.column.len()], base).ok()?;

        Problem::minimize(
            cost,
            Csr::from_triplets(self.column.len(), width, matrix).ok()?,
            b,
            Bounds::new(vec![0.; width], upper).ok()?,
        )
        .ok()
    }

    pub(super) fn prices(&self, p: &Problem, theta: &[f64]) -> Option<Prices> {
        let n = self.column.len();
        let mut unit = vec![0; n + 1];

        let mut fee = vec![0; n + 1];
        let mut lower = ticks(p.offset())?;
        let mut kinks = Vec::with_capacity(self.charges.len());
        let total = self.demands.iter().map(|d| d.amount as i128).sum::<i128>();
        // Each charge sees at most one response with volume <= total.
        // Leave space for interval sums over several overlapping splits.
        let mut magnitude = lower.abs() as i128;

        for (j, &k) in self.gate.iter().enumerate() {
            unit[j] = ticks(p.objective()[self.column[j]])?;
            fee[j] = ticks(p.objective()[k])?;
            magnitude += fee[j] as i128;
        }
        magnitude += *unit.iter().max()? as i128 * total * self.responses.len() as i128;

        let mut slopes = vec![0; (n + 1) * self.charges.len()];

        let mut first = vec![0; n + 1];
        let mut face = first.clone();

        for (i, z) in self.charges.iter().enumerate() {
            let weighted = |v| ticks(rounding::product(p.objective()[z.col], v).0);
            let f = *theta.get(i)?;

            if !f.is_finite() {
                return None;
            }
            let fraction = (f.clamp(0., 1.) * ONE as f64).round() as i64;
            let a = weighted(rhs(p, z.faces[0]))?;
            let b = weighted(rhs(p, z.faces[1]))?;
            let threshold = a - b;

            if threshold < 0 {
                return None;
            }

            first.fill(0);
            let slope = &mut slopes[i * (n + 1)..(i + 1) * (n + 1)];

            for (&(row, s), dest) in z.faces.iter().zip([&mut first[..], &mut *slope]) {
                for (j, v) in entries(p, row) {
                    if j != z.col {
                        dest[self.slot[j]] = weighted(-v * s)?;
                    }
                }
            }

            // Recover steeper faces on the same load axis. A single
            // coefficient ratio valid for every nonnegative flow gives
            // face_t >= face_1 + ratio * load - offset.
            let mut higher = vec![];
            let mut peak = *slope.iter().max()?;

            for &(row, s) in &z.faces[2..] {
                face.fill(0);

                for (j, v) in entries(p, row) {
                    if j != z.col {
                        face[self.slot[j]] = weighted(-v * s)?;
                    }
                }

                let mut factor = 64 * ONE as i128;

                for ((&a0, &a1), &at) in first.iter().zip(slope.iter()).zip(&face) {
                    if at < a1 || a1 < a0 {
                        factor = 0;
                        break;
                    }
                    if a1 > a0 {
                        factor = factor.min((at - a1) as i128 * ONE as i128 / (a1 - a0) as i128);
                    }
                }
                if factor > 0 {
                    higher.push((factor as i64, b - weighted(rhs(p, (row, s)))?));
                    peak = peak.max(*face.iter().max()?);
                }
            }
            magnitude += (a.abs() + b.abs()) as i128 + 2 * total * peak as i128;

            if magnitude > MAX {
                return None;
            }

            lower += a + mix(-threshold, fraction);

            for ((delta, &start), u) in slope.iter_mut().zip(&first).zip(&mut unit) {
                if *delta < start || start < 0 {
                    return None;
                }

                *delta -= start;
                *u += start + mix(*delta, fraction);
            }

            kinks.push(Kink {
                threshold,
                fraction,
                higher,
            });
        }
        // A nonnegative price on load <= capacity adds a nonpositive
        // cost to every feasible assignment. Round the price to ticks
        // per scaled unit, then apply it to both sides exactly.
        let mut capacity = Vec::with_capacity(self.responses.len());
        let mut index = self.charges.len() + self.demands.len() + self.responses.len() - 1;

        for r in &self.responses {
            let mut active: Option<Resource> = None;

            for row in &r.limits {
                let v = theta.get(index).copied().unwrap_or(0.);
                index += 1;

                if !v.is_finite() {
                    return None;
                }
                let price = ticks(v.max(0.) / 256.)?;

                if price == 0 {
                    continue;
                }

                let peak = i128::from(*self.load(row).iter().max()?);
                magnitude += price as i128 * (row.capacity as i128 + 2 * total * peak);

                if magnitude > MAX {
                    return None;
                }

                let sum = active.get_or_insert_with(|| Resource {
                    ceiling: 0,
                    partial: 0,
                    load: vec![0; n + 1],
                });
                sum.ceiling += price * row.capacity;
                lower -= price * row.capacity;

                for (j, &a) in self.load(row).iter().enumerate() {
                    let premium = price * i64::from(a);
                    unit[j] += premium;
                    sum.load[j] += premium;
                }
            }

            if let Some(price) = &mut active {
                price.partial = price.ceiling;

                for d in &self.demands[self.feeding..] {
                    price.partial -= d.amount * d.routes.iter().map(|&j| price.load[j]).max()?;
                }
            }
            capacity.push(active);
        }

        // Every induced unit pays at least the cheapest response rate.
        // Charge that minimum to the primaries that induce the flow.
        for r in &self.responses[1..] {
            let cheapest = r.branches.iter().map(|&j| unit[j]).min()?;

            for &j in &r.branches {
                unit[j] -= cheapest;
            }

            for (u, &v) in unit.iter_mut().zip(&r.takes) {
                if v != 0 {
                    *u += cheapest;
                }
            }
        }

        let mut excess = vec![0; n + 1];

        for d in &self.demands {
            let whole = |j: usize| fee[j] + d.amount * unit[j];
            let best = d.routes.iter().map(|&j| whole(j)).min()?;
            lower += best;

            for &j in &d.routes {
                excess[j] = whole(j) - best;
            }
        }

        Some(Prices {
            capacity,
            lower,
            unit,
            fee,
            excess,
            kinks,
            slopes,
        })
    }
}
