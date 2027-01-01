//! Price affine costs with convex combinations suggested by an LP.
//! Its solution need not be optimal or even dual feasible.
//! Reprice all routes independently with downward-rounded coefficients.

use super::read::{entries, rhs};
use super::{Kink, Model, Prices, Problem, Q, Resource, rounding};

mod projection;

const BITS: u32 = 40;
pub(super) const ONE: i64 = 1 << BITS;
const MAX: i128 = 1 << 58;

pub(super) fn ticks(v: f64) -> Option<i64> {
    let v = (v * Q).floor();
    (v.abs() <= MAX as f64).then_some(v as i64)
}

pub(super) fn mix(value: i64, fraction: i64) -> i64 {
    ((value as i128 * fraction as i128) >> BITS) as i64
}

// For slopes a,b,c find the greatest capped f with c-b >= f*(b-a)
// componentwise. On a common load axis every ratio is the same.
// Compare by cross multiplication and round down only once.
fn ratio(first: &[i64], second: &[i64], last: &[i64]) -> (i64, bool) {
    let mut least: Option<(i128, i128)> = None;
    let mut aligned = true;

    for ((&a, &b), &c) in first.iter().zip(second).zip(last) {
        if c < b || b < a {
            return (0, false);
        }
        if a == b {
            aligned &= b == c;
            continue;
        }
        let x = i128::from(c - b);
        let y = i128::from(b - a);

        if let Some((u, v)) = least {
            aligned &= x * v == y * u;

            if x * v >= y * u {
                continue;
            }
        }
        least = Some((x, y));
    }
    let Some((x, y)) = least else {
        return (0, aligned);
    };
    let f = (x * i128::from(ONE) / y).min(64 * i128::from(ONE));
    (f as i64, aligned && x <= 64 * y)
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
    // One column per additional face, and a simplex constraint
    // per multi-face price. A larger table keeps just the first pair.
    fn additional_prices(&self) -> Option<(usize, usize)> {
        let mut more = 0;
        let mut groups = 0;

        for z in &self.charges {
            more += z.faces.len() - 2;

            if self.charges.len() + more > super::MAX_CHARGES {
                return None;
            }

            groups += usize::from(z.faces.len() > 2);
        }
        Some((more, groups))
    }

    pub(super) fn prices(&self, p: &Problem, theta: Option<&[f64]>) -> Option<Prices> {
        let n = self.routes.len();
        let mut unit = vec![0; n + 1];

        let mut fee = vec![0; n + 1];
        let mut lower = ticks(p.offset())?;
        let mut kinks = Vec::with_capacity(self.charges.len());
        let total = self.demands.iter().map(|d| d.amount as i128).sum::<i128>();
        // Each charge sees at most one response with volume <= total.
        // Leave space for interval sums over several overlapping splits.
        let mut magnitude = lower.abs() as i128;

        for (j, &k) in self.routes.iter().enumerate() {
            unit[j] = ticks(p.objective()[k.flow()])?;
            fee[j] = ticks(k.fee(p.objective()))?;
            magnitude += i128::from(fee[j].abs());

            if k.sign < 0 {
                // c*y = c - c*(1-y). Round both terms down.
                let shift = ticks(p.objective()[k.switch()])?;
                magnitude += i128::from(shift.abs());

                if magnitude > MAX {
                    return None;
                }

                lower += shift;
            }
        }

        magnitude +=
            unit.iter().map(|u| u.abs() as i128).max()? * total * self.responses.len() as i128;

        if magnitude > MAX {
            return None;
        }

        let mut slopes = vec![0; (n + 1) * self.charges.len()];
        let mut planes = Vec::new();
        let mut groups = Vec::new();
        let allow = self.additional_prices().is_some();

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
                        dest[usize::from(self.slot[j])] = weighted(-v / s)?;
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
            let start = planes.len();
            let mut peak = *slope.iter().chain(&first).max()?;
            let mut oblique = theta.is_some() && z.faces.len() > 2;

            for &(row, s) in &z.faces[2..] {
                face.fill(0);

                for (j, v) in entries(p, row) {
                    if j != z.col {
                        face[usize::from(self.slot[j])] = weighted(-v / s)?;
                    }
                }
                let (factor, aligned) = ratio(&first, slope, &face);
                oblique |= !aligned;

                if allow && oblique {
                    break;
                }

                if factor > 0 {
                    if higher.is_empty() {
                        higher.reserve_exact(z.faces.len() - 2);
                    }
                    higher.push((factor, b - weighted(rhs(p, (row, s)))?));
                    peak = peak.max(*face.iter().max()?);
                }
            }

            // Keep a second load axis only when a scalar ratio would
            // lose information. Beyond the storage budget the scalar
            // prices still give a valid lower bound.
            if allow && oblique {
                if groups.is_empty() {
                    groups.resize(self.charges.len(), 0..0);
                }

                higher = Vec::new();
                planes.reserve((z.faces.len() - 2) * (n + 2));

                for &(row, s) in &z.faces[2..] {
                    let offset = weighted(rhs(p, (row, s)))? - a;
                    magnitude += i128::from(offset).abs();
                    planes.push(offset);
                    let begin = planes.len();
                    planes.extend(first.iter().map(|&v| -v));

                    for (j, v) in entries(p, row) {
                        if j != z.col {
                            let rate = weighted(-v / s)?;
                            peak = peak.max(rate);
                            planes[begin + usize::from(self.slot[j])] += rate;
                        }
                    }
                }

                groups[i] = start..planes.len();
            }

            magnitude += (a.abs() + b.abs()) as i128 + 2 * total * peak as i128;

            if magnitude > MAX {
                return None;
            }

            lower += if z.increment { 0 } else { a } + mix(-threshold, fraction);

            for ((delta, &start), u) in slope.iter_mut().zip(&first).zip(&mut unit) {
                if *delta < 0 || start < 0 {
                    return None;
                }

                // Both slopes charge nonnegative flow. Their difference
                // can have either sign when routes are priced differently.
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
                sum.ceiling += price * i64::from(row.capacity);
                lower -= price * i64::from(row.capacity);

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
            // One branch is charged. Keep the minimum fee in the
            // root floor and charge only the excess when selecting it.
            let common = r.branches.iter().map(|&j| fee[j]).min()?;
            lower += common;
            let cheapest = r.branches.iter().map(|&j| unit[j]).min()?;

            for &j in &r.branches {
                unit[j] -= cheapest;
                fee[j] -= common;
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

        let mut volume = first;

        if !self.fits(Some(&mut volume)) {
            return None;
        }
        Some(Prices {
            volume,
            capacity,
            lower,
            unit,
            fee,
            excess,
            kinks,
            slopes,
            planes,
            groups,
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
        let width = self.routes.len();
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
                    scratch[dest + usize::from(self.slot[j])] = price(-c / s)?;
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
        if self.additional_prices().is_none() {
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
    // With no output buffer this only tests feasibility. Return
    // false exclusively on a proved violation of a resource limit.
    #[inline]
    pub(super) fn fits(&self, mut volume: Option<&mut [i64]>) -> bool {
        use super::boxes::SCALE;
        if let Some(volume) = volume.as_deref_mut() {
            for d in &self.demands {
                for &j in &d.routes {
                    volume[j] = d.amount * SCALE;
                }
            }
        }

        let mut minima = [0; super::GROUPS];

        for r in &self.responses {
            for row in &r.limits {
                let a = self.load(row);
                let branch = r.branches.iter().map(|&j| a[j]).min().unwrap_or(0) as i64;
                let rate = |j: usize| a[j] as i64 + branch * r.takes[j];
                let mut free = i64::from(row.capacity);

                for (d, base) in self.demands.iter().zip(&mut minima) {
                    *base = d.routes.iter().map(|&j| rate(j)).min().unwrap_or(0);
                    free -= d.amount * *base;
                }

                if free < 0 {
                    return false;
                }

                let Some(volume) = volume.as_deref_mut() else {
                    continue;
                };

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

        true
    }
}
