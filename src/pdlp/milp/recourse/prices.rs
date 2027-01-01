//! The LP prices each change of slope using a convex combination
//! of two affine costs. Its solution need not be optimal or even dual feasible.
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

                    if t == 0 && !z.increment {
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

        // Every induced unit must take a branch. Move the cheapest
        // base price to the triggering flows before running simplex.
        for r in &self.responses[1..] {
            let least = r
                .branches
                .iter()
                .map(|&j| base[j])
                .fold(f64::INFINITY, f64::min);

            for &j in &r.branches {
                base[j] -= least;
            }

            for (price, &v) in base.iter_mut().zip(&r.takes) {
                if v != 0 {
                    *price += least;
                }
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

    pub(super) fn prices(&self, p: &Problem, theta: Option<&[f64]>) -> Option<Prices> {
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

            let f = match theta {
                Some(x) => *x.get(i)?,
                None => self.estimate(i, &first, slope, threshold)?,
            };

            if !f.is_finite() {
                return None;
            }
            let fraction = (f.clamp(0., 1.) * ONE as f64).round() as i64;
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

            lower += if z.increment { 0 } else { a } + mix(-threshold, fraction);

            for ((delta, &start), u) in slope.iter_mut().zip(&first).zip(&mut unit) {
                if *delta < start || start < 0 {
                    return None;
                }

                *delta -= start;
                *u += if z.increment { 0 } else { start } + mix(*delta, fraction);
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
                let v = theta.and_then(|x| x.get(index)).copied().unwrap_or(0.);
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

        let volume = self.bounds(first)?;
        Some(Prices {
            volume,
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

// Along any ray of nonnegative flow, the slopes of consecutive
// planes differ by d and their intercepts by -t. The ordering test
// d_next * t <= d * t_next is componentwise, so no later difference
// can be positive while an earlier one is negative. The maximum is
// the first plane plus the positive parts of successive differences.
// Check the actual rounded coefficients used by the bound.
impl Model {
    fn ordered(&self, p: &Problem, charge: &super::Charge, scratch: &mut Vec<i64>) -> Option<bool> {
        let width = self.column.len();
        scratch.resize(3 * width, 0);
        let price = |x| ticks(rounding::product(p.objective()[charge.col], x).0);
        let mut last = 0;
        let mut previous_drop = 0;

        for (t, &(i, s)) in charge.faces.iter().enumerate() {
            let dest = (t % 3) * width;
            scratch[dest..dest + width].fill(0);

            let intercept = price(rhs(p, (i, s)))?;

            for (j, c) in entries(p, i) {
                if j != charge.col {
                    scratch[dest + self.slot[j]] = price(-s * c)?;
                }
            }

            if t == 0 {
                last = intercept;
                continue;
            }
            let drop = last - intercept;

            if drop < 0 {
                return Some(false);
            }

            let prior = (t + 2) % 3 * width;
            let older = (t + 1) % 3 * width;

            for j in 0..width {
                let b = scratch[prior + j];
                let delta = scratch[dest + j] - b;

                if delta < 0
                    || (t >= 2
                        && i128::from(delta) * i128::from(previous_drop)
                            > i128::from(b - scratch[older + j]) * i128::from(drop))
                {
                    return Some(false);
                }
            }

            last = intercept;
            previous_drop = drop;
        }
        Some(true)
    }

    pub(super) fn split_tariffs(&mut self, p: &Problem) -> Option<()> {
        if self
            .charges
            .iter()
            .map(|z| z.faces.len() - 1)
            .sum::<usize>()
            > super::MAX_CHARGES
        {
            return Some(());
        }

        let mut scratch = Vec::new();

        for k in 0..self.responses.len() {
            let n = self.responses[k].charges.len();

            for a in 0..n {
                let i = self.responses[k].charges[a];
                let charge = &self.charges[i];

                if charge.faces.len() <= 2 || !self.ordered(p, charge, &mut scratch)? {
                    continue;
                }

                // Keep the first pair in place. Each extra pair adds
                // just its change in cost to the same output column.
                for t in 1..self.charges[i].faces.len() - 1 {
                    self.responses[k].charges.push(self.charges.len());
                    self.charges.push(super::Charge {
                        increment: true,
                        col: self.charges[i].col,
                        faces: self.charges[i].faces[t..t + 2].to_vec(),
                    });
                }
                self.charges[i].faces.truncate(2);
            }
        }
        Some(())
    }
}

// Treat every route of a demand and every branch of a response as
// equally likely. The expected load suggests which face to price.
// Feasibility and optimality do not rely on that distribution.
impl Model {
    fn estimate(&self, i: usize, base: &[i64], next: &[i64], threshold: i64) -> Option<f64> {
        let r = self.responses.iter().find(|r| r.charges.contains(&i))?;
        let delta = |j: usize| (next[j] - base[j]) as f64;
        let rate = r.branches.iter().map(|&j| delta(j)).sum::<f64>() / r.branches.len() as f64;
        let mut load = 0.;

        for d in &self.demands {
            let sum = d
                .routes
                .iter()
                .map(|&j| delta(j) + r.takes[j] as f64 * rate)
                .sum::<f64>();
            load += sum * d.amount as f64 / d.routes.len() as f64;
        }

        Some(if load >= threshold as f64 { 1. } else { 0. })
    }
}

impl Model {
    // Reserve the cheapest possible load of each demand on every
    // resource, including its response. A unit sent on route j must
    // pay the difference from this minimum. Round the resulting volume
    // limit outward so that fractional assignments remain covered.
    fn bounds(&self, mut volume: Vec<i64>) -> Option<Vec<i64>> {
        use super::boxes::SCALE;
        for d in &self.demands {
            for &j in &d.routes {
                volume[j] = d.amount * SCALE;
            }
        }

        let mut minima = [0; super::GROUPS];

        for r in &self.responses {
            for row in &r.limits {
                let a = self.load(row);
                let branch = r.branches.iter().map(|&j| a[j]).min()? as i64;
                let rate = |j: usize| a[j] as i64 + branch * r.takes[j];
                let mut free = row.capacity;

                for (d, base) in self.demands.iter().zip(&mut minima) {
                    *base = d.routes.iter().map(|&j| rate(j)).min()?;
                    free -= d.amount * *base;
                }

                if free < 0 {
                    return None;
                }
                let room = free * SCALE;

                for (d, &base) in self.demands.iter().zip(&minima) {
                    for &j in &d.routes {
                        let delta = rate(j) - base;

                        if delta * d.amount > free {
                            volume[j] = volume[j].min((room + delta - 1) / delta);
                        }
                    }
                }
            }
        }

        Some(volume)
    }
}
