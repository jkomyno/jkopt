//! Complemented mixed-integer rounding on aggregated rows, after
//! Marchand and Wolsey (2001). Floating-point estimates choose the rows,
//! the bound substitutions and the divisor. The chosen cut is then derived
//! again with directed rounding, so it holds for the exact input data.

use super::super::rounding::{product, quotient, sum};
use super::Cut;
use crate::{Csr, Problem};

// Work limits for one separation round.
const STARTS: usize = 2000;
const AGGREGATIONS: usize = 5;
const DIVISORS: usize = 8;
// Fractional parts of the scaled right side that give useful cuts.
const FRACTION: (f64, f64) = (0.05, 0.999);
const DYNAMISM: f64 = 1e6;
const EFFICACY: f64 = 1e-4;

/// Bounds on an exact real number.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Real {
    lo: f64,
    hi: f64,
}

impl Real {
    const ZERO: Self = Self::exact(0.);

    const fn exact(v: f64) -> Self {
        Self { lo: v, hi: v }
    }

    fn plus(self, other: Self) -> Self {
        Self {
            lo: sum(self.lo, other.lo).0,
            hi: sum(self.hi, other.hi).1,
        }
    }

    fn times(self, s: f64) -> Self {
        let (a, b) = if s < 0. {
            (self.hi, self.lo)
        } else {
            (self.lo, self.hi)
        };

        Self {
            lo: product(a, s).0,
            hi: product(b, s).1,
        }
    }

    fn over(self, s: f64) -> Self {
        let (a, b) = if s < 0. {
            (self.hi, self.lo)
        } else {
            (self.lo, self.hi)
        };

        Self {
            lo: quotient(a, s).0,
            hi: quotient(b, s).1,
        }
    }

    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }

    fn mid(self) -> f64 {
        0.5 * self.lo + 0.5 * self.hi
    }
}

/// A row with one continuous column x and one integer column y, read as
/// slack = side (rhs - ax x - ay y) >= 0 with side +1 on the upper row bound.
#[derive(Clone, Copy, Debug)]
struct Link {
    side: f64,
    rhs: f64,
    ax: f64,
    y: usize,
    ay: f64,
}

impl Link {
    fn slack(&self, x: f64, y: f64) -> f64 {
        self.side * (self.rhs - self.ax * x - self.ay * y)
    }

    // x = (rhs - ay y - side slack) / ax bounds x from above when side / ax > 0.
    fn upper(&self) -> bool {
        self.side * self.ax > 0.
    }

    fn rank(&self, v: f64, x: &[f64]) -> (f64, bool) {
        (
            self.slack(v, x[self.y]).max(0.) / self.ax.abs(),
            self.upper(),
        )
    }

    // The LP point stays fixed throughout separation. Preserve the old
    // order by favoring lower bounds and then the last link on that side.
    fn keep(self, slot: &mut Option<Box<Link>>, v: f64, x: &[f64]) {
        match slot {
            Some(old) if self.rank(v, x) <= old.rank(v, x) => **old = self,
            Some(_) => {}
            None => *slot = Some(Box::new(self)),
        }
    }
}

/// How a continuous column becomes a nonnegative variable.
#[derive(Clone, Copy, Debug)]
enum Substitute {
    Lower,
    Upper,
    Link(Link),
}

struct Int {
    col: usize,
    coef: Real,
    lower: f64,
    upper: f64,
}

// Estimates for different divisors reuse the same endpoint translation.
// Only the endpoint choice is used to derive the final cut.
#[derive(Clone, Copy)]
struct Shift {
    upper: bool,
    rhs: f64,
    weight: f64,
    distance: f64,
}

impl Int {
    fn new(col: usize, coef: Real, p: &Problem) -> Option<Self> {
        // Complementing preserves integrality only at an integer endpoint.
        let bounds = p.var_bounds();
        let lower = bounds.lower()[col];
        let upper = bounds.upper()[col];
        let lower = if lower.fract() == 0. {
            lower
        } else {
            f64::NEG_INFINITY
        };
        let upper = if upper.fract() == 0. {
            upper
        } else {
            f64::INFINITY
        };
        (lower.is_finite() || upper.is_finite()).then_some(Self {
            col,
            coef,
            lower,
            upper,
        })
    }

    fn shift(&self, x: f64, upper: bool) -> Shift {
        let a = self.coef.mid();
        let bound = if upper { self.upper } else { self.lower };
        Shift {
            upper,
            rhs: a * bound,
            weight: if upper { -a } else { a },
            distance: if upper { bound - x } else { x - bound }.max(0.),
        }
    }
}

struct Cont {
    col: usize,
    how: Substitute,
    coef: Real,
    value: f64,
}

/// The aggregated row after substituting every continuous column. Each
/// integer column is complemented later, so its coefficient is untransformed.
#[derive(Default)]
struct Base {
    rhs: Real,
    ints: Vec<Int>,
    conts: Vec<Cont>,
}

impl Base {
    // All columns are integral. CSR already orders the coefficients,
    // and there is no continuous variable to eliminate in another row.
    fn single(&mut self, p: &Problem, i: usize, weight: f64) -> Option<()> {
        let (cols, vs) = p.constraints().row(i);
        let b = p.row_bounds();
        let side = if weight > 0. {
            b.upper()[i]
        } else {
            b.lower()[i]
        };

        // Only divisor one can be proposed here. Every integral shift
        // leaves the fractional part of an integral side at zero.
        if side.fract() == 0. && vs.iter().all(|v| v.abs() == 1.) {
            return None;
        }

        self.rhs = Real::exact(side * weight);
        self.ints.clear();
        self.ints.reserve(cols.len());
        self.conts.clear();

        for (&j, &value) in cols.iter().zip(vs) {
            if value != 0. {
                self.ints
                    .push(Int::new(j as usize, Real::exact(value * weight), p)?);
            }
        }
        Some(())
    }

    fn translated(&self, shifts: &[Shift]) -> f64 {
        shifts.iter().fold(self.rhs.mid(), |b, t| b - t.rhs)
    }

    // Estimated efficacy of the cut for a divisor, in transformed space.
    fn estimate(&self, shifts: &[Shift], beta: f64, delta: f64) -> Option<f64> {
        let b = beta / delta;
        let f0 = b - b.floor();

        if !(FRACTION.0..=FRACTION.1).contains(&f0) {
            return None;
        }

        let mut violation = -b.floor();
        let mut norm = 0.;

        for t in shifts {
            let a = t.weight / delta;
            let g = a.floor() + (a - a.floor() - f0).max(0.) / (1. - f0);
            violation += g * t.distance;
            norm += g * g;
        }

        for c in &self.conts {
            let a = c.coef.mid() / delta;

            if a < 0. {
                let g = a / (1. - f0);
                violation += g * c.value;
                norm += g * g;
            }
        }

        (norm > 0.).then(|| violation / norm.sqrt())
    }
}

// Every trial may reject a row before producing a cut. Reuse its
// storage for the next aggregation, including after an early return.
#[derive(Default)]
struct Scratch {
    base: Base,
    terms: Vec<(usize, Real)>,
    shifts: Vec<Shift>,
    inner: Vec<(f64, usize)>,
}

struct Separator<'a> {
    p: &'a Problem,
    integer: &'a [bool],
    x: &'a [f64],
    columns: Option<Csr<f64>>,
    activity: Vec<f64>,
    links: Vec<Option<Box<Link>>>,
    // The aggregated row sum coef[j] x[j] <= rhs.
    coef: Vec<Real>,
    member: Vec<bool>,
    support: Vec<usize>,
    rhs: Real,
    used: Vec<usize>,
}

impl Separator<'_> {
    fn lower(&self, j: usize) -> f64 {
        self.p.var_bounds().lower()[j]
    }

    fn upper(&self, j: usize) -> f64 {
        self.p.var_bounds().upper()[j]
    }

    // A starting row is already ordered and has distinct columns.
    // Its only multiplier is a sign, so no interval operations are
    // needed until the first aggregation.
    fn start(&mut self, i: usize, weight: f64) {
        debug_assert_eq!(weight.abs(), 1.);
        for &j in &self.support {
            self.member[j] = false;
        }
        self.support.clear();
        self.used.clear();
        self.used.push(i);

        let b = self.p.row_bounds();
        let side = if weight > 0. {
            b.upper()[i]
        } else {
            b.lower()[i]
        };
        self.rhs = Real::exact(side * weight);
        let (cols, values) = self.p.constraints().row(i);
        self.support.reserve(cols.len());

        for (&j, &v) in cols.iter().zip(values) {
            let j = j as usize;
            self.coef[j] = Real::exact(v * weight);
            self.member[j] = true;
            self.support.push(j);
        }
    }

    // Add weight times row i, on its upper side for a positive weight.
    fn add(&mut self, i: usize, weight: f64) {
        let bounds = self.p.row_bounds();
        let side = if weight > 0. {
            bounds.upper()[i]
        } else {
            bounds.lower()[i]
        };
        self.rhs = self.rhs.plus(Real::exact(side).times(weight));
        let (js, vs) = self.p.constraints().row(i);

        for (&j, &v) in js.iter().zip(vs) {
            let j = j as usize;

            let amount = Real::exact(v).times(weight);

            if self.member[j] {
                self.coef[j] = self.coef[j].plus(amount);
            } else {
                self.member[j] = true;
                self.support.push(j);
                self.coef[j] = amount;
            }
        }
        self.used.push(i);
    }

    // The nearest simple or variable bound, and its distance from x.
    fn substitute(&self, j: usize) -> Option<(Substitute, f64)> {
        let (l, u, v) = (self.lower(j), self.upper(j), self.x[j]);
        let low = l.is_finite().then(|| (Substitute::Lower, (v - l).max(0.)));
        let high = u.is_finite().then(|| (Substitute::Upper, (u - v).max(0.)));
        let simple = match (low, high) {
            (Some(a), Some(b)) => Some(if a.1 <= b.1 { a } else { b }),
            (a, b) => a.or(b),
        };

        // At equal distances a variable bound brings its integer into the cut.
        if let Some(&link) = self.links[j].as_deref() {
            let distance = link.rank(v, self.x).0;

            if simple.is_none_or(|(_, d)| distance <= d) {
                return Some((Substitute::Link(link), distance));
            }
        }

        simple
    }

    fn base(&self, base: &mut Base, ints: &mut Vec<(usize, Real)>) -> Option<()> {
        let mut rhs = self.rhs;

        ints.clear();
        base.conts.clear();
        base.ints.clear();

        for &j in &self.support {
            let c = self.coef[j];

            if c == Real::ZERO {
                continue;
            }

            if self.integer[j] {
                ints.push((j, c));
                continue;
            }
            let (how, _) = self.substitute(j)?;
            let (coef, value) = match how {
                Substitute::Lower => {
                    rhs = rhs.plus(c.times(self.lower(j)).neg());
                    (c, self.x[j] - self.lower(j))
                }
                Substitute::Upper => {
                    rhs = rhs.plus(c.times(self.upper(j)).neg());
                    (c.neg(), self.upper(j) - self.x[j])
                }
                Substitute::Link(link) => {
                    let t = c.over(link.ax);
                    rhs = rhs.plus(t.times(link.rhs).neg());
                    ints.push((link.y, t.times(link.ay).neg()));
                    (t.times(-link.side), link.slack(self.x[j], self.x[link.y]))
                }
            };
            base.conts.push(Cont {
                col: j,
                how,
                coef,
                value: value.max(0.),
            });
        }

        ints.sort_by_key(|t| t.0);
        let merged = &mut base.ints;

        for &(col, coef) in ints.iter() {
            match merged.last_mut() {
                Some(t) if t.col == col => t.coef = t.coef.plus(coef),
                _ => merged.push(Int::new(col, coef, self.p)?),
            }
        }

        base.rhs = rhs;
        Some(())
    }

    // Choose a divisor and complementation, then derive the cut.
    fn cut(&self, scratch: &mut Scratch) -> Option<Cut> {
        let Scratch {
            base,
            terms,
            shifts,
            inner,
        } = scratch;

        shifts.clear();
        inner.clear();
        shifts.reserve(base.ints.len());

        // Collect the possible divisors while translating the row.
        for (k, t) in base.ints.iter().enumerate() {
            let x = self.x[t.col];
            let shift = t.shift(
                x,
                !t.lower.is_finite() || (t.upper.is_finite() && t.upper - x < x - t.lower),
            );

            let v = shift.distance;
            let a = shift.weight.abs();

            if v > 1e-6 && v < t.upper - t.lower - 1e-6 && a > 1e-6 && a.is_finite() {
                inner.push((v, k));
            }

            shifts.push(shift);
        }
        if inner.is_empty() {
            return None;
        }

        inner.sort_by(|a, b| b.0.total_cmp(&a.0));
        let mut deltas = [0.; DIVISORS];
        let mut count = 0;

        for &(_, k) in inner.iter() {
            let d = shifts[k].weight.abs();

            if !deltas[..count].iter().any(|&e| (e - d).abs() <= 1e-9 * e) {
                deltas[count] = d;
                count += 1;

                if count == DIVISORS {
                    break;
                }
            }
        }

        let deltas = &deltas[..count];
        let beta = base.translated(shifts);

        let (mut score, first) = deltas
            .iter()
            .filter_map(|&d| Some((base.estimate(shifts, beta, d)?, d)))
            .max_by(|a, b| a.0.total_cmp(&b.0))?;

        let mut delta = first;

        for k in [2., 4., 8.] {
            if let Some(e) = base.estimate(shifts, beta, first / k)
                && e > score
            {
                (score, delta) = (e, first / k);
            }
        }

        for &(_, k) in inner.iter() {
            let t = &base.ints[k];

            if !t.lower.is_finite() || !t.upper.is_finite() {
                continue;
            }

            let old = shifts[k];
            shifts[k] = t.shift(self.x[t.col], !old.upper);

            match base.estimate(shifts, base.translated(shifts), delta) {
                Some(e) if e > score => score = e,
                _ => shifts[k] = old,
            }
        }

        if score < EFFICACY {
            return None;
        }

        self.derive(base, shifts, delta, terms)
    }

    // Each step relaxes an inequality that holds for the exact data:
    // coefficients of nonnegative variables round down, right sides round up.
    fn derive(
        &self,
        base: &Base,
        shifts: &[Shift],
        delta: f64,
        terms: &mut Vec<(usize, Real)>,
    ) -> Option<Cut> {
        let mut beta = base.rhs;

        for (t, choice) in base.ints.iter().zip(shifts) {
            let up = choice.upper;
            beta = beta.plus(t.coef.times(if up { t.upper } else { t.lower }).neg());
        }
        let b = quotient(beta.hi, delta).1;
        let floor = b.floor();
        let f0 = Real::exact(b).plus(Real::exact(-floor));

        if !b.is_finite() || f0.lo < FRACTION.0 || f0.hi > FRACTION.1 {
            return None;
        }
        // Bounds on 1 - f0.
        let (low, high) = (sum(1., -f0.hi).0, sum(1., -f0.lo).1);

        terms.clear();

        let mut rhs = Real::exact(floor);

        for (t, choice) in base.ints.iter().zip(shifts) {
            let up = choice.upper;
            let a = if up { -t.coef.hi } else { t.coef.lo };
            let q = quotient(a, delta).0;
            let f = sum(q, -q.floor()).0;
            let gap = sum(f, -f0.hi).0;
            let lift = if gap > 0. { quotient(gap, high).0 } else { 0. };
            let g = sum(q.floor(), lift).0;

            if g == 0. {
                continue;
            }

            // g (x - lower) or g (upper - x).
            if up {
                terms.push((t.col, Real::exact(-g)));
                rhs = rhs.plus(Real::exact(g).times(t.upper).neg());
            } else {
                terms.push((t.col, Real::exact(g)));
                rhs = rhs.plus(Real::exact(g).times(t.lower));
            }
        }

        for c in &base.conts {
            let q = quotient(c.coef.lo, delta).0;

            if q >= 0. {
                continue;
            }
            let g = quotient(q, low).0;
            let j = c.col;

            match c.how {
                Substitute::Lower => {
                    terms.push((j, Real::exact(g)));
                    rhs = rhs.plus(Real::exact(g).times(self.lower(j)));
                }
                Substitute::Upper => {
                    terms.push((j, Real::exact(-g)));
                    rhs = rhs.plus(Real::exact(g).times(self.upper(j)).neg());
                }
                Substitute::Link(link) => {
                    // g side (rhs - ax x - ay y), with an exact sign change.
                    let s = -g * link.side;
                    terms.push((j, Real::exact(s).times(link.ax)));
                    terms.push((link.y, Real::exact(s).times(link.ay)));
                    rhs = rhs.plus(Real::exact(s).times(link.rhs));
                }
            }
        }

        terms.sort_by_key(|t| t.0);
        // Finish bounding and merging into the reusable workspace.
        // Allocate the two exact-length vectors only for a useful cut.
        let mut count = 0;
        let mut largest = 0_f64;
        let mut d = rhs.hi;
        let mut k = 0;

        while k < terms.len() {
            let j = terms[k].0;
            let mut c = Real::ZERO;

            while k < terms.len() && terms[k].0 == j {
                c = c.plus(terms[k].1);
                k += 1;
            }

            // Pick an endpoint of the enclosure and pay for the difference
            // with the bound that limits it.
            let v = if c.lo == c.hi {
                c.lo
            } else {
                let w = sum(c.hi, -c.lo).1;
                let (l, u) = (self.lower(j), self.upper(j));
                let below = l.is_finite().then(|| product(w, (-l).max(0.)).1);
                let above = u.is_finite().then(|| product(w, u.max(0.)).1);
                let (v, penalty) = match (below, above) {
                    (Some(a), Some(b)) if b < a => (c.hi, b),
                    (Some(a), _) => (c.lo, a),
                    (None, Some(b)) => (c.hi, b),
                    (None, None) => return None,
                };
                d = sum(d, penalty).1;

                v
            };

            if v != 0. {
                terms[count] = (j, Real::exact(v));
                largest = largest.max(v.abs());
                count += 1;
            }
        }

        if !largest.is_finite() || largest == 0. {
            return None;
        }

        // Drop tiny coefficients by their bounds to cap the dynamism.
        let mut kept = 0;

        for k in 0..count {
            let (j, c) = terms[k];
            let v = c.lo;

            if v.abs() * DYNAMISM < largest {
                let bound = if v > 0. { self.lower(j) } else { self.upper(j) };

                if !bound.is_finite() {
                    return None;
                }
                d = sum(d, product(-v, bound).1).1;
            } else {
                terms[kept] = (j, c);
                kept += 1;
            }
        }
        let output = &terms[..kept];
        let norm = output.iter().map(|(_, v)| v.lo * v.lo).sum::<f64>().sqrt();
        let activity: f64 = output.iter().map(|&(j, v)| v.lo * self.x[j]).sum();

        if !d.is_finite() || (activity - d) / norm < EFFICACY {
            return None;
        }

        // A power of two scales exactly.
        let scale = 2_f64.powi(-(largest.log2().floor() as i32));

        if !(d * scale).is_finite() {
            return None;
        }

        Some((
            (
                output.iter().map(|&(j, _)| j as u32).collect(),
                output.iter().map(|&(_, v)| v.lo * scale).collect(),
            ),
            d * scale,
        ))
    }

    // Cancel the continuous column farthest from its bounds with the
    // tightest unused row, so that the next base can round it away.
    fn eliminate(&mut self) -> bool {
        let bounds = self.p.row_bounds();
        let mut best: Option<(f64, usize, f64)> = None;

        for &j in &self.support {
            let c = self.coef[j];

            if self.integer[j] || (c.lo <= 0. && c.hi >= 0.) {
                continue;
            }

            let distance = self.substitute(j).map_or(f64::INFINITY, |s| s.1);

            if distance <= 1e-9 || best.is_some_and(|b| b.0 >= distance) {
                continue;
            }

            // Only a continuous variable between bounds needs other
            // source rows. Leave the transpose unallocated until then.
            let columns = self
                .columns
                .get_or_insert_with(|| self.p.constraints().transpose_prefix(self.activity.len()));
            let (rows, values) = columns.row(j);
            let mut pick: Option<(f64, usize, f64)> = None;

            for (&r, &v) in rows.iter().zip(values) {
                let r = r as usize;

                if self.used.contains(&r) {
                    continue;
                }

                let weight = -c.mid() / v;
                let slack = if weight > 0. {
                    bounds.upper()[r] - self.activity[r]
                } else {
                    bounds.lower()[r] - self.activity[r]
                } * weight;

                if slack.is_finite() && pick.is_none_or(|p| slack < p.0) {
                    pick = Some((slack.max(0.), r, weight));
                }
            }

            if let Some((_, r, weight)) = pick {
                best = Some((distance, r, weight));
            }
        }

        let Some((_, r, weight)) = best else {
            return false;
        };
        self.add(r, weight);
        true
    }
}

/// Cuts from tight source rows, each aggregated with up to
/// five more rows to remove continuous columns between their bounds.
pub(super) fn candidates(
    p: &Problem,
    integer: &[bool],
    x: &[f64],
    rows: usize,
    stop: &dyn Fn() -> bool,
) -> Vec<Cut> {
    let n = p.num_vars();
    let a = p.constraints();
    let bounds = p.row_bounds();
    let vars = p.var_bounds();

    let pure = integer.iter().all(|&b| b);
    let mixed_width = if pure { 0 } else { n };
    let mut links = vec![None; mixed_width];

    if !pure {
        for i in 0..rows {
            let (&[j, k], &[u, v]) = a.row(i) else {
                continue;
            };
            let (j, k) = (j as usize, k as usize);
            let (c, ax, y, ay) = match (integer[j], integer[k]) {
                (false, true) => (j, u, k, v),
                (true, false) => (k, v, j, u),
                _ => continue,
            };

            if ax == 0. || ay == 0. || !vars.lower()[y].is_finite() || !vars.upper()[y].is_finite()
            {
                continue;
            }

            for (side, rhs) in [(1., bounds.upper()[i]), (-1., bounds.lower()[i])] {
                if rhs.is_finite() {
                    Link {
                        side,
                        rhs,
                        ax,
                        y,
                        ay,
                    }
                    .keep(&mut links[c], x[c], x);
                }
            }
        }
    }
    let mut activity = if pure {
        Vec::new()
    } else {
        Vec::with_capacity(rows)
    };

    let mut starts = Vec::new();

    for i in 0..rows {
        let level = a.row_dot(i, x);

        if !pure {
            activity.push(level);
        }

        let (js, vs) = a.row(i);
        let scale = vs.iter().fold(0_f64, |m, v| m.max(v.abs()));

        if scale == 0.
            || !js
                .iter()
                .any(|&j| integer[j as usize] || links[j as usize].is_some())
        {
            continue;
        }

        for (weight, slack) in [
            (1., bounds.upper()[i] - level),
            (-1., level - bounds.lower()[i]),
        ] {
            if slack.is_finite() {
                starts.push((slack.max(0.) / scale, i, weight));
            }
        }
    }

    starts.sort_by(|a, b| a.0.total_cmp(&b.0));
    starts.truncate(STARTS);

    let mut separator = Separator {
        p,
        integer,
        x,
        columns: None,
        activity,
        links,
        coef: vec![Real::ZERO; mixed_width],
        member: vec![false; mixed_width],
        support: Vec::new(),
        rhs: Real::ZERO,
        used: Vec::new(),
    };

    let mut cuts = Vec::new();
    let mut scratch = Scratch::default();

    for (_, i, weight) in starts {
        if stop() {
            break;
        }

        if pure {
            if scratch.base.single(p, i, weight).is_some()
                && let Some(cut) = separator.cut(&mut scratch)
            {
                cuts.push(cut);
            }

            continue;
        }
        separator.start(i, weight);

        for k in 0..=AGGREGATIONS {
            if separator
                .base(&mut scratch.base, &mut scratch.terms)
                .is_some()
                && let Some(cut) = separator.cut(&mut scratch)
            {
                cuts.push(cut);
                break;
            }

            if k == AGGREGATIONS || !separator.eliminate() {
                break;
            }
        }
    }
    cuts
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Settings, Solver, Status};

    #[test]
    fn pure_rows_match_the_aggregator_with_an_unused_continuous_column() {
        let mut draw = crate::pdlp::milp::random_index(185773);
        let mut count = 0;

        for _ in 0..256 {
            let entries = (0..4)
                .flat_map(|i| (0..5).map(move |j| (i, j)))
                .map(|(i, j)| (i, j, (draw(29) as f64 - 14.) / 2.));

            let p = Problem::maximize(
                vec![1.; 6],
                Csr::from_triplets(4, 6, entries).unwrap(),
                Bounds::new(vec![-5.25, -2., -3., -4.], vec![2.75, 4., 7.5, 8.]).unwrap(),
                Bounds::new(
                    vec![-1., -0.5, -1., 0., 0., 0.],
                    vec![1., 2., 2.5, 1., 2., 1.],
                )
                .unwrap(),
            )
            .unwrap();

            let x: Vec<_> = (0..6).map(|_| draw(19) as f64 / 19.).collect();
            let fast = candidates(&p, &[true; 6], &x, 4, &|| false);
            let mixed = candidates(&p, &[true, true, true, true, true, false], &x, 4, &|| false);
            assert_eq!(fast, mixed);
            count += fast.len();
        }
        assert!(count > 100);
    }

    #[test]
    fn links_compare_variable_distances_and_preserve_ties() {
        let x = [1., 2., 3.];
        let mut chosen = None;
        let upper = Link {
            side: 1.,
            rhs: 4.,
            ax: 2.,
            y: 0,
            ay: 1.,
        };
        // At v = 1, the first three links are half a unit away.
        upper.keep(&mut chosen, 1., &x);

        let lower = Link {
            side: -1.,
            rhs: 3.,
            ax: 2.,
            y: 1,
            ay: 1.,
        };
        lower.keep(&mut chosen, 1., &x);
        upper.keep(&mut chosen, 1., &x);
        assert_eq!(chosen.as_ref().unwrap().y, 1);
        let other = Link {
            rhs: 5.,
            ax: 4.,
            y: 2,
            ..lower
        };
        other.keep(&mut chosen, 1., &x);
        assert_eq!(chosen.as_ref().unwrap().y, 2);
        // A larger slack can still imply a closer variable bound.
        let closer = Link {
            side: -1.,
            rhs: -9.,
            ax: -8.,
            y: 0,
            ay: 1.,
        };
        closer.keep(&mut chosen, 1., &x);
        other.keep(&mut chosen, 1., &x);
        assert_eq!(chosen.unwrap().rank(1., &x), (0.25, true));
    }

    #[test]
    fn estimated_violation_tracks_the_complemented_endpoint() {
        // With divisor 3, 3x <= 4.5 rounds to x <= 1 from either end.
        let base = Base {
            rhs: Real::exact(4.5),
            ints: vec![Int {
                col: 0,
                coef: Real::exact(3.),
                lower: -1.,
                upper: 2.,
            }],
            conts: Vec::new(),
        };

        for upper in [false, true] {
            let shift = base.ints[0].shift(1.25, upper);
            let beta = base.translated(&[shift]);
            assert_eq!(base.estimate(&[shift], beta, 3.), Some(0.25));
            // An integral translated right side offers no rounding.
            assert_eq!(base.estimate(&[shift], beta, 1.5), None);
        }
    }

    // Vertices of {(u, v) in box : lo_i <= a_i u + b_i v <= hi_i}. A linear
    // function attains its maximum over the bounded slice at one of them.
    fn vertices(rows: &[(f64, f64, f64, f64)], bounds: [(f64, f64); 2]) -> Vec<[f64; 2]> {
        let mut lines: Vec<(f64, f64, f64)> = Vec::new();

        for &(a, b, lo, hi) in rows {
            for side in [lo, hi] {
                if side.is_finite() && (a != 0. || b != 0.) {
                    lines.push((a, b, side));
                }
            }
        }
        lines.extend([
            (1., 0., bounds[0].0),
            (1., 0., bounds[0].1),
            (0., 1., bounds[1].0),
            (0., 1., bounds[1].1),
        ]);
        let feasible = |u: f64, v: f64| {
            let tol = 1e-9;
            (bounds[0].0 - tol..=bounds[0].1 + tol).contains(&u)
                && (bounds[1].0 - tol..=bounds[1].1 + tol).contains(&v)
                && rows.iter().all(|&(a, b, lo, hi)| {
                    let s = a * u + b * v;
                    s >= lo - tol * (1. + lo.abs()) && s <= hi + tol * (1. + hi.abs())
                })
        };

        let mut points = Vec::new();

        for (k, &(a, b, c)) in lines.iter().enumerate() {
            for &(d, e, f) in &lines[k + 1..] {
                let det = a * e - b * d;

                if det.abs() < 1e-12 {
                    continue;
                }
                let (u, v) = ((c * e - b * f) / det, (a * f - c * d) / det);

                if feasible(u, v) {
                    points.push([u, v]);
                }
            }
        }
        points
    }

    #[test]
    fn cuts_hold_at_every_integer_point_of_seeded_mixed_models() {
        // Two binaries, two integers in [-1, 2] and two continuous columns,
        // with fractional coefficients and variable bound rows linking each
        // continuous column to a binary.
        let mut seed = 7919_u32;
        let mut draw = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            f64::from((seed >> 16) % 41) / 8. - 2.5
        };

        let (lower, upper) = ([0., 0., -1., -1., 0., -2.25], [1., 1., 2., 2., 6.5, 4.]);
        let mut cuts = 0;
        let mut checked = 0;

        for _ in 0..200 {
            let mut entries = Vec::new();
            let mut rows = Vec::new();

            for i in 0..3 {
                for j in 0..6 {
                    let v = draw();

                    if v != 0. && (j < 4 || draw() > -1.) {
                        entries.push((i, j, v));
                    }
                }

                let high = 2. + draw().abs() * 1.7;
                let low = if draw() > 1. {
                    high - 1.25
                } else {
                    f64::NEG_INFINITY
                };
                rows.push((low, high));
            }
            // u <= 6.5 y0, v <= 3.75 y1 + 0.25 and v >= 1.5 y1 - 2.25.
            entries.extend([(3, 4, 1.), (3, 0, -6.5), (4, 5, 1.), (4, 1, -3.75)]);
            entries.extend([(5, 5, -1.), (5, 1, 1.5)]);
            rows.extend([
                (f64::NEG_INFINITY, 0.),
                (f64::NEG_INFINITY, 0.25),
                (f64::NEG_INFINITY, 2.25),
            ]);
            let p = Problem::maximize(
                (0..6).map(|_| draw()).collect(),
                Csr::from_triplets(6, 6, entries).unwrap(),
                Bounds::new(
                    rows.iter().map(|r| r.0).collect(),
                    rows.iter().map(|r| r.1).collect(),
                )
                .unwrap(),
                Bounds::new(lower.to_vec(), upper.to_vec()).unwrap(),
            )
            .unwrap();
            let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
            let lp = solver.solve();

            if lp.status != Status::Optimal {
                continue;
            }

            let integer = [true, true, true, true, false, false];
            let found = candidates(&p, &integer, &lp.x, p.num_rows(), &|| false);
            cuts += found.len();

            for ((js, vs), rhs) in &found {
                assert_eq!(js.len(), vs.len());
                assert!(js.windows(2).all(|pair| pair[0] < pair[1]));
                assert!(vs.iter().all(|&v| v != 0. && v.is_finite()));
                let at = |x: &[f64; 6]| {
                    js.iter()
                        .zip(vs)
                        .map(|(&j, v)| v * x[j as usize])
                        .sum::<f64>()
                };

                let mut x = lp.x.clone().try_into().unwrap();
                assert!(at(&x) > *rhs, "the cut separates the relaxation");

                for mask in 0..64 {
                    x[0] = f64::from(mask & 1);
                    x[1] = f64::from(mask >> 1 & 1);
                    x[2] = f64::from(mask >> 2 & 3) - 1.;
                    x[3] = f64::from(mask >> 4 & 3) - 1.;
                    let slice: Vec<_> = (0..p.num_rows())
                        .map(|i| {
                            let (cols, values) = p.constraints().row(i);
                            let mut row =
                                (0., 0., p.row_bounds().lower()[i], p.row_bounds().upper()[i]);

                            for (&j, &a) in cols.iter().zip(values) {
                                match j {
                                    4 => row.0 = a,
                                    5 => row.1 = a,
                                    _ => {
                                        row.2 -= a * x[j as usize];
                                        row.3 -= a * x[j as usize];
                                    }
                                }
                            }
                            row
                        })
                        .collect();

                    for [u, v] in vertices(&slice, [(lower[4], upper[4]), (lower[5], upper[5])]) {
                        x[4] = u;
                        x[5] = v;
                        assert!(
                            at(&x) <= rhs + 1e-9 * (1. + rhs.abs()),
                            "cut {js:?} {vs:?} <= {rhs} at {x:?}"
                        );
                        checked += 1;
                    }
                }
            }
        }
        assert!(
            cuts >= 50 && checked >= 10_000,
            "{cuts} cuts, {checked} checks"
        );
    }
}
