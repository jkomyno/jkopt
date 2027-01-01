//! Root cuts and disjunctions valid on integer columns.

mod totals;

pub(super) use totals::solve;

use super::{Bounds, Problem};
use crate::Csr;
use std::collections::{BTreeMap, BTreeSet};

// A bounded dense elimination keeps the inner loop contiguous. Each XOR
// combines 512 coefficients, including those beyond the first machine word.
const WIDTH: usize = 512;

#[derive(Clone, Copy, Default)]
struct Equation {
    bits: [u64; WIDTH / 64],
    rhs: bool,
}

impl Equation {
    fn contains(&self, j: usize) -> bool {
        self.bits[j / 64] & (1 << (j % 64)) != 0
    }

    fn add(&mut self, other: &Self) {
        for (a, b) in self.bits.iter_mut().zip(other.bits) {
            *a ^= b;
        }
        self.rhs ^= other.rhs;
    }
}

fn reduce(rows: &mut [Equation], lo: &mut [f64], hi: &mut [f64]) -> Option<()> {
    let mut rank = 0;

    for j in 0..lo.len() {
        let Some(k) = rows[rank..].iter().position(|row| row.contains(j)) else {
            continue;
        };
        rows.swap(rank, rank + k);
        let pivot = rows[rank];

        for (i, row) in rows.iter_mut().enumerate() {
            if i != rank && row.contains(j) {
                row.add(&pivot);
            }
        }

        rank += 1;
    }
    for row in rows {
        let mut first = None;

        for (k, &bits) in row.bits.iter().enumerate() {
            if bits != 0 {
                if first.is_some() || !bits.is_power_of_two() {
                    first = Some(WIDTH);
                    break;
                }
                first = Some(64 * k + bits.trailing_zeros() as usize);
            }
        }
        match first {
            None if row.rhs => return None,
            Some(j) if j < WIDTH => {
                if ((lo[j] as i64 & 1) != 0) != row.rhs {
                    lo[j] += 1.;
                }
                if ((hi[j] as i64 & 1) != 0) != row.rhs {
                    hi[j] -= 1.;
                }
                if lo[j] > hi[j] {
                    return None;
                }
            }
            _ => {}
        }
    }
    Some(())
}

// Wide systems store only odd coefficients. Charge both input and
// fill-in against the budget. Dropping an equation loses deductions only.
#[derive(Default)]
struct SparseParity {
    pivots: BTreeMap<u32, (Vec<u32>, bool)>,
    work: usize,
}

impl SparseParity {
    const MAX_WORK: usize = 1 << 18;

    fn insert(&mut self, mut row: BTreeSet<u32>, mut rhs: bool) -> Option<()> {
        while let Some(j) = row.pop_first() {
            let Some((tail, bit)) = self.pivots.get(&j) else {
                self.pivots.insert(j, (row.into_iter().collect(), rhs));
                return Some(());
            };

            self.work = self.work.saturating_add(tail.len() + 1);

            if self.work > Self::MAX_WORK {
                return Some(());
            }

            rhs ^= bit;

            for &k in tail {
                if !row.remove(&k) {
                    row.insert(k);
                }
            }
        }
        (!rhs).then_some(())
    }

    fn charge(&mut self, size: usize) -> bool {
        self.work = self.work.saturating_add(size);
        self.work <= Self::MAX_WORK
    }
}

pub(super) fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

// In a primitive equality, reduce modulo the gcd of every coefficient
// except a_j. Then a_j is invertible, so x_j has one possible residue.
// Coefficients and rhs are bounded by 2^51. Use i128 for Bezout products.
fn residues(
    cols: &[u32],
    values: &[f64],
    unit: i64,
    rhs: i64,
    lo: &mut [f64],
    hi: &mut [f64],
    domains: &mut Vec<(usize, Vec<f64>)>,
) -> Option<()> {
    let mut prefix = Vec::with_capacity(values.len());
    let mut divisor = 0;

    for &a in values {
        prefix.push(divisor);
        divisor = gcd(divisor, a.abs() as i64);
    }

    let mut suffix = 0;

    for k in (0..cols.len()).rev() {
        let j = cols[k] as usize;
        let a = values[k] as i64;
        let modulus = gcd(prefix[k], suffix) / unit;
        suffix = gcd(suffix, a.abs());

        if modulus < 2 || !lo[j].is_finite() || !hi[j].is_finite() {
            continue;
        }

        let m = i128::from(modulus);
        let (mut r, mut s) = (m, i128::from(a / unit).rem_euclid(m));
        let (mut u, mut v) = (0, 1);

        while s != 0 {
            (u, v) = (v, u - (r / s) * v);
            (r, s) = (s, r % s);
        }
        debug_assert_eq!(r, 1);
        let residue = (u * i128::from(rhs / unit)).rem_euclid(m);
        let (l, h) = (lo[j] as i128, hi[j] as i128);
        let first = l + (residue - l).rem_euclid(m);
        let last = h - (h - residue).rem_euclid(m);

        if first > last {
            return None;
        }
        lo[j] = first as f64;
        hi[j] = last as f64;

        if first != last
            && (last - first) / m <= 128
            && domains.len() < 64
            && !domains.iter().any(|&(col, _)| col == j)
        {
            let allowed = (0..=(last - first) / m)
                .map(|t| (first + t * m) as f64)
                .collect();
            domains.push((j, allowed));
        }
    }
    Some(())
}

// The other terms sum to a multiple of d. Subtract the most favorable
// contribution of a bounded variable, round the remainder to that
// multiple, then restore its least favorable contribution. Return the
// position to omit and the bounds on the remaining sum if both sides
// are independent of the variable throughout its domain.
fn tighten_remainder(
    cols: &[u32],
    a: &[f64],
    lo: &[f64],
    hi: &[f64],
    lower: &mut f64,
    upper: &mut f64,
) -> Option<(usize, f64, f64)> {
    let k = (0..a.len()).min_by_key(|&i| a[i].abs() as i64)?;
    let j = cols[k] as usize;

    if !lo[j].is_finite() || !hi[j].is_finite() {
        return None;
    }

    let d = a[..k]
        .iter()
        .chain(&a[k + 1..])
        .fold(0, |g, v| gcd(g, v.abs() as i64));

    let (l, h) = (lo[j] as i128, hi[j] as i128);
    let v = a[k] as i128;
    let d = i128::from(d);

    if d == 0 || v.abs() * (h - l) >= d {
        return None;
    }

    let round = |u: f64, v: i128| {
        if u.abs() > (1_u64 << 51) as f64 {
            return (u, u.is_infinite().then_some(u));
        }
        let rhs = u.floor() as i128;
        let (min, max) = if v > 0 {
            (v * l, v * h)
        } else {
            (v * h, v * l)
        };

        // The intermediates fit in 106 bits. Since max - min < d,
        // the final value is within d of rhs and fits exactly in f64.
        let rest = (rhs - min).div_euclid(d) * d;
        let bound = rest + max;
        // If even the least favorable contribution fits, every value
        // of this variable admits exactly the same multiples of d.
        let projected = (bound <= rhs && rest.abs() <= 1_i128 << 53).then_some(rest as f64);
        (u.min(bound as f64), projected)
    };
    let (neg, low) = round(-*lower, -v);
    let (pos, high) = round(*upper, v);
    *lower = -neg;
    *upper = pos;

    Some((k, -low?, high?))
}

// In a badly scaled row d*H + L, H is integral and the box bounds
// the magnitude of L. For any side k*d + r, an H different from k
// decides the inequality on its own. At H = k only L and r matter.
// Replacing d by a smaller spacing D and clipping r to ±D/2 therefore
// preserves every integer slice when |L| < D/2 and D < d.
pub(super) fn separate(
    p: &Problem,
    i: usize,
    discrete: &[bool],
    peak: f64,
) -> Option<(Vec<f64>, f64, f64)> {
    use super::rounding::{product, sum};

    let (cols, values) = p.constraints().row(i);
    // Group dominant integer coefficients by the gcd of their
    // significands at a common exponent. Decline inexact rescaling.
    let cutoff = peak / 65536.;
    let scale = 2f64.powi(peak.log2().floor() as i32 - 52);
    let mut gcd_units = 0;
    let mut radius = 0.;
    let vars = p.var_bounds();

    for (&j, &a) in cols.iter().zip(values) {
        let j = j as usize;

        if a.abs() >= cutoff {
            let units = a.abs() / scale;

            if !discrete[j] || units.fract() != 0. || units >= (1u64 << 54) as f64 {
                return None;
            }
            gcd_units = gcd(gcd_units, units as i64);
        } else {
            let bound = vars.lower()[j].abs().max(vars.upper()[j].abs());
            radius = sum(radius, product(a.abs(), bound).1).1;
        }
    }

    if !radius.is_finite() {
        return None;
    }

    let d = gcd_units as f64 * scale;
    let spacing = 2f64.powi(radius.max(1.).log2().ceil() as i32 + 2);

    if !(d.is_finite() && radius > 0. && radius < spacing / 2. && spacing < d / 4.) {
        return None;
    }

    let exact = |(l, u): (f64, f64)| (l == u && l.is_finite()).then_some(l);
    let side = |b: f64| {
        if b.is_infinite() {
            return Some(b);
        }
        let k = (b / d).round();
        let r = exact(sum(b, -exact(product(k, d))?))?;

        if r.abs() > d / 2. {
            return None;
        }

        exact(sum(
            exact(product(k, spacing))?,
            r.clamp(-spacing / 2., spacing / 2.),
        ))
    };

    let rows = p.row_bounds();
    let lower = side(rows.lower()[i])?;
    let upper = side(rows.upper()[i])?;
    let mut scaled = values.to_vec();

    for a in &mut scaled {
        if a.abs() >= cutoff {
            let ratio = (*a / d).round();

            if exact(product(d, ratio))? != *a {
                return None;
            }

            *a = exact(product(spacing, ratio))?;
        }
    }

    Some((scaled, lower, upper))
}

// Two rows can bound one integer even if the remaining, much larger
// terms are continuous. Pair only nearby sparse rows and require every
// other term to cancel exactly. This handles both orientations of |Ax|.
fn opposing(
    p: &Problem,
    i: usize,
    discrete: &[bool],
    lo: &mut [f64],
    hi: &mut [f64],
) -> Option<()> {
    use super::rounding::{quotient, sum};
    let (cols, a) = p.constraints().row(i);

    if !(2..=32).contains(&cols.len()) {
        return Some(());
    }

    let peak = a.iter().fold(0.0_f64, |m, v| m.max(v.abs()));

    if a.iter().all(|v| v.abs() >= peak / 65536.) {
        return Some(());
    }

    let b = p.row_bounds();

    for t in i.saturating_sub(8)..i {
        let (other, c) = p.constraints().row(t);

        if other != cols {
            continue;
        }

        let mut kept = a
            .iter()
            .zip(c)
            .enumerate()
            .filter(|(_, (x, y))| **x != -**y);
        let Some((k, (&v, &w))) = kept.next() else {
            continue;
        };
        let j = cols[k] as usize;

        if !discrete[j] || v != w || kept.next().is_some() || v == 0. || !(2. * v).is_finite() {
            continue;
        }

        for (rhs, sign) in [(b.upper(), 1.), (b.lower(), -1.)] {
            let coef = sign * v;
            let s = sum(sign * rhs[i], sign * rhs[t]).1;

            if !s.is_finite() {
                continue;
            }
            let end = quotient(s, 2. * coef.abs()).1.floor();

            if end.abs() > (1_u64 << 53) as f64 || !end.is_finite() {
                continue;
            }
            if coef > 0. {
                hi[j] = hi[j].min(end);
            } else {
                lo[j] = lo[j].max(-end);
            }
            if lo[j] > hi[j] {
                return None;
            }
        }
    }
    Some(())
}

// Leave fractional LP bounds available for sibling ordering when
// pricing coupled sums or half units. Only the minimum over the whole
// search can be rounded to a global step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum CostStep {
    Node(f64),
    Global(f64),
}

// Each pair imposes a relative sign on two rows (or two columns).
// The parent link records whether to negate on the way to the root.
// Halving a path combines those two sign changes. Keep the sign
// in the low bit. Every valid index in a vector of machine words
// fits in the remaining bits.
pub(super) struct Signs(Vec<usize>);

impl Signs {
    pub(super) fn new(n: usize) -> Self {
        Self((0..n).map(|j| j << 1).collect())
    }

    pub(super) fn root(&mut self, mut j: usize) -> (usize, bool) {
        let mut flip = false;

        while self.0[j] >> 1 != j {
            let link = self.0[j];
            let next = self.0[link >> 1] ^ (link & 1);
            self.0[j] = next;
            flip ^= next & 1 != 0;
            j = next >> 1;
        }
        (j, flip)
    }

    pub(super) fn join(&mut self, j: usize, k: usize, opposite: bool) -> bool {
        let (j, left) = self.root(j);
        let (k, right) = self.root(k);
        let flip = opposite ^ left ^ right;

        if j == k {
            return !flip;
        }
        self.0[j.max(k)] = (j.min(k) << 1) | usize::from(flip);
        true
    }
}

// Fix the integers and absorb single-column rows into the bounds.
// Negating whole rows or columns preserves absolute determinants.
// Make the two entries of each paired column opposite by signing rows.
// Expand square minors along any column with at most one entry. If
// none exists the rows sum to zero. The same proof holds transposed,
// so some optimum uses the endpoint grid even for unpriced flows.
fn network_grid(
    p: &Problem,
    discrete: &[bool],
    on_grid: &mut impl FnMut(f64) -> bool,
    expired: &impl Fn() -> bool,
) -> bool {
    #[derive(Clone, Copy)]
    enum Column {
        Empty,
        Once(usize, bool),
        Paired,
    }

    let rows = p.row_bounds();

    let mut columns = vec![Column::Empty; discrete.len()];
    let mut row_signs = Signs::new(p.num_rows());
    let mut col_signs = Signs::new(discrete.len());
    let (mut by_row, mut by_column) = (true, true);

    for i in 0..p.num_rows() {
        if i.is_multiple_of(128) && expired() {
            return false;
        }
        let (cols, values) = p.constraints().row(i);
        let terms = cols
            .iter()
            .zip(values)
            .filter_map(|(&j, &a)| (!discrete[j as usize]).then_some((j as usize, a)));
        let mut pair = terms.clone();
        let Some((j, first)) = pair.next() else {
            continue;
        };

        if first.abs() != 1.
            || !on_grid(rows.lower()[i])
            || !on_grid(rows.upper()[i])
            || !values.iter().copied().all(&mut *on_grid)
        {
            return false;
        }

        let Some((k, second)) = pair.next() else {
            continue;
        };
        by_row = by_row && pair.next().is_none() && col_signs.join(j, k, first == second);

        for (j, a) in terms {
            if a.abs() != 1. {
                return false;
            }
            if by_column {
                let positive = a > 0.;

                match columns[j] {
                    Column::Empty => columns[j] = Column::Once(i, positive),
                    Column::Once(k, b) => {
                        by_column = row_signs.join(i, k, b == positive);
                        columns[j] = Column::Paired;
                    }
                    Column::Paired => by_column = false,
                }
            }
        }
        if !by_row && !by_column {
            return false;
        }
    }

    let vars = p.var_bounds();

    discrete
        .iter()
        .enumerate()
        .all(|(j, &integer)| integer || (on_grid(vars.lower()[j]) && on_grid(vars.upper()[j])))
}

// Fixing the integers leaves intervals, possibly linked by disjoint
// signed sums with unit coefficients. In each sum, two off-grid entries
// can move together until one reaches a grid point without raising cost.
// A final off-grid entry can move to a box or sum endpoint. Thus some
// cheapest completion uses only whole or half units.
fn objective_step(p: &Problem, discrete: &[bool], expired: &impl Fn() -> bool) -> Option<CostStep> {
    let mut half = false;
    let mut on_grid = |v: f64| {
        if v.fract().abs() == 0.5 {
            half = true;
            true
        } else {
            v.is_infinite() || v.fract() == 0.
        }
    };

    // A power of two preserves the binary64 coefficients exactly. As in
    // block presolve, decline prices that need more than 20 fraction bits.
    let mut scale = 1.;

    if p.objective().iter().any(|c| c.fract() != 0.) {
        let vars = p.var_bounds();

        if !discrete.iter().all(|&b| b)
            || !vars
                .lower()
                .iter()
                .zip(vars.upper())
                .any(|(l, u)| u.floor() - l.ceil() > 1.)
        {
            return None;
        }

        scale = (1_u64 << 20) as f64;
    }

    let mut grouped = false;
    let mut step = 0;
    const MAX: f64 = (1_u64 << 51) as f64;
    let mut units = BTreeMap::new();

    for (j, &price) in p.objective().iter().enumerate() {
        let c = price * scale;

        if c == 0. {
            continue;
        }
        if c.fract() != 0. || c.abs() > MAX {
            return None;
        }

        if discrete[j] {
            step = gcd(step, c.abs() as i64);
        } else if on_grid(p.var_bounds().lower()[j]) && on_grid(p.var_bounds().upper()[j]) {
            units.insert(j, (1, false));
        } else {
            return None;
        }
    }

    if !units.is_empty() {
        for i in 0..p.num_rows() {
            if i % 128 == 0 && expired() {
                return None;
            }
            let (cols, values) = p.constraints().row(i);
            let Some(k) = cols
                .iter()
                .position(|&j| !discrete[j as usize] && p.objective()[j as usize] != 0.)
            else {
                continue;
            };

            let rhs = p.row_bounds().lower()[i];
            let upper = p.row_bounds().upper()[i];

            if !on_grid(rhs) || !on_grid(upper) || !values.iter().copied().all(&mut on_grid) {
                return None;
            }

            let coupled = cols.iter().any(|&j| j != cols[k] && !discrete[j as usize]);

            for (&j, &v) in cols.iter().zip(values) {
                let j = j as usize;

                if !discrete[j] {
                    if v.abs() != 1. {
                        return None;
                    }

                    match units.get_mut(&j) {
                        Some((_, paired)) if !coupled || !*paired => *paired |= coupled,
                        _ => {
                            if !network_grid(p, discrete, &mut on_grid, expired) {
                                return None;
                            }

                            // Mixed models have integral prices here. Use
                            // their common step without assuming a total
                            // from an equality already visited.
                            let g = p.objective().iter().fold(0, |g, c| gcd(g, c.abs() as i64));
                            return Some(CostStep::Global(g as f64 / if half { 2. } else { 1. }));
                        }
                    }
                }
            }

            // In an equality, the total is a multiple of the gcd of
            // the right side and the integer terms. One such row is
            // enough, even when other rows also constrain this total.
            if !coupled
                && rhs == upper
                && rhs.fract() == 0.
                && rhs.abs() <= MAX
                && values.iter().all(|v| v.abs() <= MAX && v.fract() == 0.)
            {
                let unit = values[..k]
                    .iter()
                    .chain(&values[k + 1..])
                    .fold(rhs.abs() as i64, |g, v| gcd(g, v.abs() as i64));

                let j = cols[k] as usize;

                if unit as f64 * p.objective()[j].abs() <= MAX {
                    let (current, _) = units.get_mut(&j)?;
                    *current = unit.max(*current);
                }
            }
        }

        for (j, (unit, paired)) in units {
            grouped |= paired;
            step = gcd(step, unit * p.objective()[j].abs() as i64);
        }
    }

    if half {
        scale *= 2.;
    }
    let value = step as f64 / scale;
    (step > 0).then_some(if grouped || half {
        CostStep::Global(value)
    } else {
        CostStep::Node(value)
    })
}

pub(super) struct Cuts {
    pub rows: Bounds,
    pub matrix: Option<Csr<f64>>,
    pub objective_step: Option<CostStep>,
    // A short, sorted list only for columns whose interior has holes.
    domains: Vec<(usize, Vec<f64>)>,
}

impl Cuts {
    pub fn derive(
        problem: &Problem,
        integers: &[usize],
        lo: &mut [f64],
        hi: &mut [f64],
        expired: impl Fn() -> bool,
    ) -> Option<Self> {
        let mut discrete = vec![false; lo.len()];

        for &j in integers {
            discrete[j] = true;
        }

        let objective_step = objective_step(problem, &discrete, &expired);
        let mut lower = problem.row_bounds().lower().to_vec();
        let mut upper = problem.row_bounds().upper().to_vec();
        let mut parity = Vec::new();
        let mut sparse = SparseParity::default();
        let mut domains = Vec::new();
        let mut omissions = Vec::new();

        for i in 0..problem.num_rows() {
            if i % 128 == 0 && expired() {
                break;
            }
            let (cols, values) = problem.constraints().row(i);

            if cols.iter().any(|&j| !discrete[j as usize]) {
                if !integers.is_empty() {
                    opposing(problem, i, &discrete, lo, hi)?;
                }

                continue;
            }

            if values.iter().any(|a| a.fract() != 0.) {
                // If only a_j is fractional and the RHS is integral, a_j*x_j
                // must be integral. Keep even borderline rounded products.
                if lower[i] == upper[i] && lower[i].fract() == 0. && domains.len() < 64 {
                    let mut fractional = cols.iter().zip(values).filter(|(_, a)| a.fract() != 0.);

                    if let Some((&col, &a)) = fractional.next()
                        && fractional.next().is_none()
                    {
                        let j = col as usize;

                        if hi[j] - lo[j] <= 128. && !domains.iter().any(|(k, _)| *k == j) {
                            let allowed: Vec<_> = (lo[j] as i64..=hi[j] as i64)
                                .map(|x| x as f64)
                                .filter(|x| {
                                    let v = a * x;
                                    (v - v.round()).abs() <= 1e-8
                                })
                                .collect();
                            lo[j] = *allowed.first()?;
                            hi[j] = *allowed.last()?;
                            domains.push((j, allowed));
                        }
                    }
                }

                continue;
            }
            const MAX: f64 = (1_u64 << 51) as f64;
            if values.iter().any(|a| a.abs() > MAX) {
                continue;
            }

            let unit = values.iter().fold(0_i64, |d, a| gcd(d, a.abs() as i64));

            if unit == 0 {
                continue;
            }
            // Integer row activities lie in unit * Z. Integer division avoids
            // rounding a quotient across a multiple on negative RHS values.
            if lower[i].abs() <= MAX {
                let rhs = lower[i].ceil() as i64;
                lower[i] = (-(-rhs).div_euclid(unit) * unit) as f64;
            }
            if upper[i].abs() <= MAX {
                upper[i] = ((upper[i].floor() as i64).div_euclid(unit) * unit) as f64;
            }

            let uneven = values.len() >= 2 && values.iter().any(|a| a.abs() > unit as f64);

            if uneven
                && let Some((k, l, h)) =
                    tighten_remainder(cols, values, lo, hi, &mut lower[i], &mut upper[i])
            {
                omissions.push((i, k, l, h));
            }

            if lower[i] > upper[i] {
                return None;
            }

            if lower[i] != upper[i] || lower[i].abs() > MAX {
                continue;
            }

            // With two unit coefficients, removing any one term
            // leaves a unit. No column can have a nontrivial residue,
            // so avoid building the prefix divisors for this row.
            if uneven
                && cols.len() <= WIDTH
                && values
                    .iter()
                    .filter(|v| v.abs() == unit as f64)
                    .nth(1)
                    .is_none()
            {
                residues(cols, values, unit, lower[i] as i64, lo, hi, &mut domains)?;
            }

            let dense = lo.len() <= WIDTH && parity.len() < WIDTH;

            if !dense && (cols.len() > WIDTH || !sparse.charge(cols.len() + 1)) {
                continue;
            }

            let mut eq = Equation {
                rhs: (lower[i] as i64 / unit) & 1 != 0,
                ..Equation::default()
            };

            let mut odd = BTreeSet::new();

            for (&col, &a) in cols.iter().zip(values) {
                let j = col as usize;

                if (a as i64 / unit) & 1 != 0 {
                    if lo[j] == hi[j] {
                        eq.rhs ^= lo[j] as i64 & 1 != 0;
                    } else if dense {
                        eq.bits[j / 64] |= 1 << (j % 64);
                    } else {
                        odd.insert(col);
                    }
                }
            }
            if dense {
                parity.push(eq);
            } else {
                sparse.insert(odd, eq.rhs)?;
            }
        }

        if !parity.is_empty() {
            reduce(&mut parity, lo, hi)?;
        }

        // Parity and residue tests above use the original coefficients.
        let matrix = if omissions.is_empty() || expired() {
            None
        } else {
            let a = problem.constraints();
            let size = a.nnz() - omissions.len();
            let mut columns = Vec::with_capacity(size);
            let mut values = Vec::with_capacity(size);
            let mut ptr = vec![0];
            let mut edits = omissions.into_iter().peekable();

            for i in 0..a.nrows() {
                let (cols, row) = a.row(i);

                if let Some((_, k, l, h)) = edits.next_if(|&(r, ..)| r == i) {
                    lower[i] = l;
                    upper[i] = h;
                    columns.extend_from_slice(&cols[..k]);
                    columns.extend_from_slice(&cols[k + 1..]);
                    values.extend_from_slice(&row[..k]);
                    values.extend_from_slice(&row[k + 1..]);
                } else {
                    columns.extend_from_slice(cols);
                    values.extend_from_slice(row);
                }

                ptr.push(columns.len() as u32);
            }

            Some(
                Csr::from_raw_parts(a.nrows(), a.ncols(), ptr, columns, values)
                    .expect("subset of a valid constraint matrix"),
            )
        };

        Some(Self {
            matrix,
            rows: Bounds::new(lower, upper).ok()?,
            domains,
            objective_step,
        })
    }

    pub fn split(
        &self,
        integers: &[usize],
        x: &[f64],
        lo: &[f64],
        hi: &[f64],
    ) -> Option<(usize, f64, f64)> {
        // Prefer a disjunction that removes a whole interval of forbidden
        // integers. Otherwise use the most fractional coordinate.
        for (j, domain) in &self.domains {
            let v = x[*j];
            let k = domain.partition_point(|&z| z < v);

            if k > 0
                && k < domain.len()
                && v < domain[k]
                && domain[k - 1] >= lo[*j]
                && domain[k] <= hi[*j]
            {
                return Some((*j, domain[k - 1], domain[k]));
            }
        }

        integers
            .iter()
            .copied()
            .filter(|&j| lo[j] < x[j] && x[j] < hi[j] && x[j].fract() != 0.)
            .max_by(|&j, &k| {
                (x[j] - x[j].round())
                    .abs()
                    .total_cmp(&(x[k] - x[k].round()).abs())
            })
            .map(|j| (j, x[j].floor(), x[j].ceil()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signs_survive_path_halving_and_rejected_cycles() {
        let mut draw = super::super::random_index(537641);

        for n in [1, 2, 31, 64, 129, 2049] {
            let expected: Vec<_> = (0..n).map(|_| draw(2) != 0).collect();
            let mut forest = Signs::new(n);

            // Join in reverse order to force a path of length n-1.
            for j in (1..n).rev() {
                assert!(forest.join(j, j - 1, expected[j] != expected[j - 1]));
            }
            assert_eq!(forest.root(n - 1), (0, expected[n - 1] != expected[0]));

            for _ in 0..4 * n {
                let (j, k) = (draw(n), draw(n));
                let flip = draw(2) != 0;
                assert_eq!(
                    forest.join(j, k, flip),
                    flip == (expected[j] != expected[k])
                );
            }

            for j in 0..n {
                assert_eq!(forest.root(j), (0, expected[j] != expected[0]));
            }
        }
    }

    #[test]
    fn priced_totals_share_the_discrete_cost_grid() {
        let grid = |rhs: f64, upper: f64, rate: f64, fixed: f64| {
            let p = Problem::minimize(
                vec![fixed, 0., rate],
                Csr::from_triplets(1, 3, [(0, 0, 10.), (0, 1, -15.), (0, 2, -1.)]).unwrap(),
                Bounds::new(vec![rhs], vec![upper]).unwrap(),
                Bounds::new(vec![0., 0., -100.], vec![2., 2., 100.]).unwrap(),
            )
            .unwrap();

            objective_step(&p, &[true, true, false], &|| false)
        };

        assert_eq!(grid(-5., -5., -2., 0.), Some(CostStep::Node(10.)));
        assert_eq!(grid(0., 0., 2., 15.), Some(CostStep::Node(5.)));
        assert_eq!(grid(1., 1., 2., 0.), Some(CostStep::Node(2.)));
        assert_eq!(grid(-5., 5., 2., 0.), Some(CostStep::Node(2.)));
        assert_eq!(
            grid(0., 0., 2_f64.powi(51), 0.),
            Some(CostStep::Node(2_f64.powi(51)))
        );
        assert_eq!(grid(0.5, 0.5, 2., 0.), Some(CostStep::Global(1.)));
        assert_eq!(grid(0.25, 0.25, 2., 0.), None);
    }

    #[test]
    fn integer_flows_also_allow_column_incidence_and_simple_gates() {
        let grid = |reverse: bool, extra: bool| {
            let mut rows = vec![
                (0, 0, -12.),
                (0, 1, 1.),
                (1, 1, -1.),
                (1, 2, -1.),
                (1, 3, 1.),
                (2, 1, if reverse { 1. } else { -1. }),
                (2, 2, 1.),
                (2, 3, -1.),
            ];

            if extra {
                rows.extend([(3, 2, 1.), (3, 3, -1.)]);
            }

            let p = Problem::minimize(
                vec![7., 4., 5., 8.],
                Csr::from_triplets(4, 4, rows).unwrap(),
                Bounds::new(vec![f64::NEG_INFINITY; 4], vec![0., 3., 1., 2.]).unwrap(),
                Bounds::new(vec![0.; 4], vec![1., 12., 12., 12.]).unwrap(),
            )
            .unwrap();

            objective_step(&p, &[true, false, false, false], &|| false)
        };
        assert_eq!(grid(true, false), Some(CostStep::Global(1.)));
        assert_eq!(grid(false, false), None);
        assert_eq!(grid(true, true), None);
    }

    #[test]
    fn unpriced_events_can_join_differences_but_not_arbitrary_sums() {
        let grid = |side: f64, sign: f64, price: f64, lower: f64, stop: bool| {
            let p = Problem::minimize(
                vec![6., -4., price, 2.],
                Csr::from_triplets(
                    3,
                    4,
                    [
                        (0, 0, 3.),
                        (0, 1, -1.),
                        (0, 2, 1.),
                        (1, 2, -1.),
                        (1, 3, sign),
                        (2, 1, 1.),
                        (2, 3, -1.),
                    ],
                )
                .unwrap(),
                Bounds::new(vec![side, 0., -3.], vec![f64::INFINITY; 3]).unwrap(),
                Bounds::new(vec![0., 0., lower, 0.], vec![8.; 4]).unwrap(),
            )
            .unwrap();

            objective_step(&p, &[true, false, false, false], &|| stop)
        };
        assert_eq!(grid(1., 1., 0., 0., false), Some(CostStep::Global(2.)));
        assert_eq!(grid(1., 1., 8., 0., false), Some(CostStep::Global(2.)));
        assert_eq!(grid(0.5, 1., 0., 0., false), Some(CostStep::Global(1.)));
        assert_eq!(grid(1., 1., 0., 0.5, false), Some(CostStep::Global(1.)));
        assert_eq!(grid(1., 1., 0., 0.25, false), None);
        assert_eq!(grid(1., -1., 0., 0., false), None);
        assert_eq!(grid(1., 2., 0., 0., false), None);
        assert_eq!(grid(1., 1., 0., 0., true), None);
    }

    #[test]
    fn row_and_column_reflections_preserve_the_incidence_grid() {
        // A triangle with a fourth edge in parallel. Every vertex of
        // the continuous polytope stays integral under these reflections.
        for transposed in [false, true] {
            for signs in 0..128 {
                for broken in [false, true] {
                    let (m, n) = if transposed { (4, 3) } else { (3, 4) };
                    let mut entries = Vec::new();

                    for (k, (u, v)) in [(0, 1), (1, 2), (2, 0), (0, 1)].into_iter().enumerate() {
                        for i in [u, v] {
                            let flip = (signs >> i ^ signs >> (k + 3)) & 1 != 0;
                            let positive = (i == u) ^ flip ^ (broken && k == 3 && i == u);
                            let (row, col) = if transposed { (k, i) } else { (i, k) };
                            entries.push((row, col, if positive { 1. } else { -1. }));
                        }
                    }

                    let p = Problem::minimize(
                        vec![3.; n],
                        Csr::from_triplets(m, n, entries).unwrap(),
                        Bounds::new(vec![0.; m], vec![1.; m]).unwrap(),
                        Bounds::new(vec![0.; n], vec![2.; n]).unwrap(),
                    )
                    .unwrap();

                    let expected = (!broken).then_some(CostStep::Global(3.));
                    assert_eq!(objective_step(&p, &vec![false; n], &|| false), expected);
                }
            }
        }
    }

    #[test]
    fn signed_sums_require_disjoint_groups_or_network_incidence() {
        let grid = |extra: Vec<(usize, usize, f64)>, rhs, last| {
            let mut rows = vec![
                (0, 0, 1.),
                (0, 1, -1.),
                (1, 0, 1.),
                (1, 2, -1.),
                (2, 1, 1.),
                (2, 2, 1.),
            ];
            rows.extend(extra);
            let p = Problem::minimize(
                vec![0., 2., last, 3.],
                Csr::from_triplets(4, 4, rows).unwrap(),
                Bounds::new(vec![rhs, 0., 1., 0.], vec![f64::INFINITY; 4]).unwrap(),
                Bounds::new(vec![0.; 4], vec![1., 3., 3., 3.]).unwrap(),
            )
            .unwrap();
            objective_step(&p, &[true, false, false, false], &|| false)
        };

        assert_eq!(grid(vec![], 0., 1.), Some(CostStep::Global(1.)));
        assert_eq!(
            grid(vec![(3, 0, 0.5), (3, 3, 1.)], 0., -3.),
            Some(CostStep::Global(0.5))
        );
        assert_eq!(grid(vec![], -0.5, 1.), Some(CostStep::Global(0.5)));
        // The unpriced column occurs in only one coupled row. Adding
        // both its sum and its difference permits half-integral vertices.
        assert_eq!(grid(vec![], 0., 0.), Some(CostStep::Global(1.)));
        assert_eq!(grid(vec![(3, 1, 1.), (3, 2, -1.)], 0., 0.), None);
        // A difference against a third column leaves a path. Flipping
        // column 2 makes the only sum into another difference.
        assert_eq!(
            grid(vec![(3, 1, 1.), (3, 3, -1.)], 0., 1.),
            Some(CostStep::Global(1.))
        );
        assert_eq!(grid(vec![(3, 3, 2.)], 0., 1.), None);
        assert_eq!(grid(vec![], 0.25, 1.), None);
    }

    #[test]
    fn bounded_remainders_preserve_signed_integer_slices() {
        for v in [-3., -1., 1., 3.] {
            for left in -3..=2 {
                for right in left..=3 {
                    for side in -20..=20 {
                        let mut l = side as f64;
                        let mut h = l + 5.;
                        let a = [-14., v, 21.];
                        let lo = [-2., left as f64, -2.];
                        let hi = [2., right as f64, 2.];
                        let projected = tighten_remainder(&[0, 1, 2], &a, &lo, &hi, &mut l, &mut h);
                        assert!(l >= side as f64 && h <= side as f64 + 5.);

                        for k in -5..=5 {
                            for x in left..=right {
                                let value = (7 * k) as f64 + v * x as f64;

                                if let Some((j, low, high)) = projected {
                                    assert_eq!(j, 1);
                                    assert_eq!(
                                        (side as f64..=side as f64 + 5.).contains(&value),
                                        (low..=high).contains(&((7 * k) as f64))
                                    );
                                }

                                assert_eq!(
                                    (side as f64..=side as f64 + 5.).contains(&value),
                                    (l..=h).contains(&value)
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn small_switch_cannot_bridge_the_next_multiple() {
        let (mut l, mut h) = (4200., 8500.);
        let projected = tighten_remainder(
            &[0, 1, 2],
            &[4000., 4000., 1.],
            &[0.; 3],
            &[4., 4., 1.],
            &mut l,
            &mut h,
        );
        assert_eq!((l, h), (8000., 8001.));
        assert_eq!(projected, Some((2, 8000., 8000.)));
    }

    #[test]
    fn only_project_discrete_rows_when_both_sides_allow_the_entire_domain() {
        let a = Csr::from_triplets(
            4,
            3,
            [
                (0, 0, 1.),
                (0, 1, 8.),
                (1, 0, 1.),
                (1, 1, 8.),
                (2, 0, 1.),
                (2, 2, 8.),
                (3, 0, -8.),
                (3, 1, -1.),
            ],
        )
        .unwrap();

        let mut lo = [0.; 3];
        let mut hi = [2.; 3];
        let p = Problem::minimize(
            vec![1.; 3],
            a,
            Bounds::new(vec![4., 4., 4., -12.], vec![12., 9., 12., f64::INFINITY]).unwrap(),
            Bounds::new(lo.to_vec(), hi.to_vec()).unwrap(),
        )
        .unwrap();
        let cuts = Cuts::derive(&p, &[0, 1], &mut lo, &mut hi, || false).unwrap();
        let matrix = cuts.matrix.unwrap();
        assert_eq!(matrix.row(0), (&[1][..], &[8.][..]));
        assert_eq!(matrix.row(1), p.constraints().row(1));
        assert_eq!(matrix.row(2), p.constraints().row(2));
        assert_eq!(matrix.row(3), (&[0][..], &[-8.][..]));
        assert_eq!(cuts.rows.lower(), [8., 8., 4., -8.]);
        assert_eq!(cuts.rows.upper(), [8., 9., 12., f64::INFINITY]);
    }

    #[test]
    fn one_unit_still_requires_a_residue_and_two_keep_all_domain_endpoints() {
        for (row, expected) in [
            ([3., -6., 15.], (0., 8.)),
            ([3., -9., 18.], (1., 7.)),
            ([3., -3., 12.], (0., 8.)),
        ] {
            let p = Problem::minimize(
                vec![1.; 3],
                Csr::from_triplets(1, 3, row.into_iter().enumerate().map(|(j, a)| (0, j, a)))
                    .unwrap(),
                Bounds::equal_to(vec![3.]).unwrap(),
                Bounds::new(vec![0.; 3], vec![8.; 3]).unwrap(),
            )
            .unwrap();

            let (mut lo, mut hi) = ([0.; 3], [8.; 3]);
            Cuts::derive(&p, &[0, 1, 2], &mut lo, &mut hi, || false).unwrap();
            assert_eq!((lo[0], hi[0]), expected);
        }
    }

    #[test]
    fn signed_residues_match_direct_divisibility() {
        for (a, b, scale) in [
            (2, 3, 1),
            (-4, 9, 7),
            (7, -15, 3),
            (-11, -6, 5),
            ((1_i64 << 51) - 3, (1_i64 << 51) - 1, 1),
        ] {
            for rhs in -20..=20 {
                for base in [-(1_i64 << 53), -17, (1_i64 << 53) - 33] {
                    let allowed = (base..=base + 33)
                        .filter(|&x| {
                            (i128::from(a) * i128::from(x) - i128::from(rhs)) % i128::from(b) == 0
                        })
                        .map(|x| x as f64)
                        .collect::<Vec<_>>();

                    let mut lo = [base as f64, f64::NEG_INFINITY];
                    let mut hi = [(base + 33) as f64, f64::INFINITY];
                    let mut domains = Vec::new();
                    let ok = residues(
                        &[0, 1],
                        &[(a * scale) as f64, (b * scale) as f64],
                        scale,
                        rhs * scale,
                        &mut lo,
                        &mut hi,
                        &mut domains,
                    );

                    assert_eq!(ok.is_some(), !allowed.is_empty());

                    if !allowed.is_empty() {
                        assert_eq!(lo[0], allowed[0]);
                        assert_eq!(hi[0], *allowed.last().unwrap());
                    }

                    if allowed.len() > 1 {
                        assert_eq!(domains[0].1, allowed);
                    }
                }
            }
        }
    }
}
