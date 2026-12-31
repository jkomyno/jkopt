//! Minimize a priced maximum and the individual coordinates under
//! disjunctions of affine inequalities. Enumerate small arrangements or
//! bound the full continuous domain around a suggested point.

use super::super::{
    Incumbent, Problem, candidate,
    rounding::{product, quotient, sum},
    units,
};
use std::ops::Range;

mod grid;
mod proof;
mod raise;
mod vertices;

#[cfg(test)]
mod tests;

const AXES: usize = 32;
const GROUPS: usize = 128;
const VISITS: usize = 32_768;
const WIDTH: usize = 4;
const LIMIT: f64 = (1_u64 << 40) as f64;

#[derive(Clone, Copy)]
struct Axis {
    column: usize,
    cost: f64,
    lo: f64,
    hi: f64,
    // T >= x + tail. Negative infinity means no link to T.
    tail: f64,
}

struct Group {
    axes: [usize; WIDTH],
    support: u32,
    arms: Range<usize>,
}

struct Arm {
    switch: usize,
    on: f64,
    off: f64,
    faces: Range<usize>,
}

// Once an arm is selected each face requires a.x >= rhs. The
// coefficients follow the order of the axes within this group.
struct Face {
    difference: Option<(u8, u8)>,
    a: [f64; WIDTH],
    rhs: f64,
}

struct Extent {
    peak: Axis,
    axes: Vec<Axis>,
    groups: Vec<Group>,
    arms: Vec<Arm>,
    faces: Vec<Face>,
}

#[derive(Clone, Copy, PartialEq)]
enum Role {
    Fixed,
    Axis(usize),
    Peak,
    Switch,
    Arm(usize, usize),
}

fn bounded(x: f64) -> bool {
    x == 0. || (1. / LIMIT..=LIMIT).contains(&x.abs())
}

impl Face {
    fn new(mut a: [f64; WIDTH], mut rhs: f64) -> Self {
        // Make translated differences cheap and preserve every bit of
        // a slope that is only approximately a small integer ratio.
        let unit = a
            .iter()
            .filter(|v| **v != 0.)
            .map(|v| v.abs())
            .fold(f64::INFINITY, f64::min);

        if unit != 1.
            && let Some(bound) = units::quotient(rhs, unit)
            && bounded(bound)
            && a.iter()
                .all(|&v| units::quotient(v, unit).is_some_and(bounded))
        {
            a = a.map(|v| v / unit);
            rhs = bound;
        }

        let difference = if a.iter().filter(|&&v| v != 0.).count() == 2 {
            a.iter()
                .position(|&x| x == 1.)
                .zip(a.iter().position(|&x| x == -1.))
                .map(|(i, j)| (i as u8, j as u8))
        } else {
            None
        };

        Self { a, rhs, difference }
    }
}

impl Extent {
    fn incident(&self) -> [u128; AXES] {
        let mut incident = [0_u128; AXES];

        for (t, g) in self.groups.iter().enumerate() {
            for &j in &g.axes[..g.support.count_ones() as usize] {
                incident[j] |= 1 << t;
            }
        }
        incident
    }

    // Upper price without the common offset and fixed terms.
    fn upper(&self, point: &Incumbent) -> f64 {
        let mut target = product(self.peak.cost, point.x[self.peak.column]).1;

        for v in &self.axes {
            target = sum(target, product(v.cost, point.x[v.column]).1).1;
        }
        target
    }

    fn columns(p: &Problem, ids: &[usize]) -> Option<(Self, Vec<Role>)> {
        let n = p.num_vars();
        let bounds = p.var_bounds();
        let cost = p.objective();
        let sign = p.sense().sign();

        if ids.len() < 2
            || !(3..=AXES + 2).contains(&n.saturating_sub(ids.len()))
            || n > 4096
            || p.num_rows() > 4096
            || p.constraints().nnz() > 32768
            || ids.iter().any(|&j| j >= n || cost[j] != 0.)
            || !(0..n).any(|j| bounds.upper()[j].is_infinite() && sign * cost[j] > 0.)
        {
            return None;
        }

        // Every switch occurs in exactly one choice equation, and
        // every term of a choice equation must be a switch. Check
        // the total before reserving any per-column storage.
        let rows = p.row_bounds();
        let mut count = 0;
        let mut terms = 0;

        for r in 0..p.num_rows() {
            if rows.lower()[r] == rows.upper()[r] {
                count += 1;
                let size = p.constraints().row(r).0.len();
                terms += size;

                if !(2..=32).contains(&size) || count > GROUPS || terms > ids.len() {
                    return None;
                }
            }
        }
        if terms != ids.len() {
            return None;
        }

        let axis = |j| Axis {
            column: j,
            cost: sign * cost[j],
            lo: bounds.lower()[j],
            hi: bounds.upper()[j],
            tail: f64::NEG_INFINITY,
        };

        // The small magnitude window keeps the operations in the box
        // proof finite, including divisions by prices and coefficients.
        let mut roles = vec![Role::Fixed; n];

        for &j in ids {
            let v = axis(j);

            if roles[j] != Role::Fixed || !bounded(v.lo) || v.lo.fract() != 0. || v.lo + 1. != v.hi
            {
                return None;
            }
            roles[j] = Role::Switch;
        }

        // Locate the common output by a difference between two
        // continuous columns. Its coefficient is positive after orienting
        // the lower bound. Check every link in inequalities().
        let peak = (0..p.num_rows()).find_map(|r| {
            let (cols, values) = p.constraints().row(r);
            let &[j, k] = cols else {
                return None;
            };
            let (j, k) = (j as usize, k as usize);

            if rows.lower()[r] == rows.upper()[r]
                || roles[j] == Role::Switch
                || roles[k] == Role::Switch
                || values[0] != -values[1]
            {
                return None;
            }

            Some(if (values[0] > 0.) == rows.lower()[r].is_finite() {
                j
            } else {
                k
            })
        })?;

        if bounds.upper()[peak].is_finite() || sign * cost[peak] <= 0. {
            return None;
        }

        let mut axes = Vec::with_capacity(n - ids.len() - 1);

        for (j, role) in roles.iter_mut().enumerate() {
            if *role == Role::Switch {
                continue;
            }

            let v = axis(j);

            if !bounded(v.lo)
                || !bounded(v.cost)
                || v.cost < 0.
                || (v.hi.is_finite() && !bounded(v.hi))
            {
                return None;
            }

            if j == peak {
                *role = Role::Peak;
            } else if v.lo != v.hi {
                *role = Role::Axis(axes.len());
                axes.push(v);
            }
        }

        if !(2..=AXES).contains(&axes.len()) {
            return None;
        }

        let model = Self {
            peak: axis(peak),
            axes,
            groups: Vec::with_capacity(count),
            arms: Vec::with_capacity(ids.len()),
            faces: Vec::new(),
        };
        Some((model, roles))
    }

    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let (mut model, mut roles) = Self::columns(p, ids)?;
        let rows = p.row_bounds();

        for r in 0..p.num_rows() {
            if rows.lower()[r] == rows.upper()[r] {
                model.group(p, r, &mut roles)?;
            }
        }
        debug_assert_eq!(model.arms.len(), ids.len());

        let mut assigned = model.inequalities(p, &roles)?;

        if model
            .axes
            .iter()
            .any(|x| !x.hi.is_finite() && !x.tail.is_finite())
            || !model.axes.iter().any(|x| x.tail.is_finite())
        {
            return None;
        }

        for g in &mut model.groups {
            if !(1..=WIDTH as u32).contains(&g.support.count_ones()) {
                return None;
            }
            let mut mask = g.support;

            for j in &mut g.axes {
                if mask == 0 {
                    break;
                }

                *j = mask.trailing_zeros() as usize;
                mask &= mask - 1;
            }
        }

        // Pack the faces of one alternative together for the propagation loop.
        assigned.sort_unstable_by_key(|&(k, _, _)| k);
        model.faces.reserve_exact(assigned.len());

        for (k, g, r) in assigned {
            let arm = &mut model.arms[k];
            let (cols, values) = p.constraints().row(r);
            let lo = rows.lower()[r];
            let dir = if lo.is_finite() { 1. } else { -1. };
            let mut rhs = if lo.is_finite() { lo } else { -rows.upper()[r] };
            let mut a = [0.; WIDTH];

            for (&j, &coef) in cols.iter().zip(values) {
                let v = dir * coef;

                if let Role::Axis(t) = roles[j as usize] {
                    let earlier = model.groups[g].support & ((1_u32 << t) - 1);
                    a[earlier.count_ones() as usize] = v;
                } else {
                    // Relax the active row outwards. Inactive rows are
                    // checked only when validating the complete point.
                    rhs = sum(rhs, -product(v, arm.on).1).0;
                }
            }

            if arm.faces.is_empty() {
                arm.faces.start = model.faces.len();
            }
            model.faces.push(Face::new(a, rhs));
            arm.faces.end = model.faces.len();
        }

        model
            .arms
            .iter()
            .all(|a| !a.faces.is_empty())
            .then_some(model)
    }

    // Record (alternative, group, row) for every gated inequality,
    // accumulating its group's coordinate set before local numbering.
    fn inequalities(&mut self, p: &Problem, roles: &[Role]) -> Option<Vec<(usize, usize, usize)>> {
        let rows = p.row_bounds();
        let mut assigned = Vec::with_capacity(p.num_rows());

        for r in 0..p.num_rows() {
            let lo = rows.lower()[r];
            let hi = rows.upper()[r];

            if lo == hi {
                continue;
            }

            let (cols, values) = p.constraints().row(r);
            let side = if lo.is_finite() { lo } else { -hi };
            let sign = if lo.is_finite() { 1. } else { -1. };

            if !bounded(side) || values.iter().any(|&a| !bounded(a)) {
                return None;
            }

            let mut arm = None;
            let mut support = 0;
            let mut link = None;

            for (&j, &a) in cols.iter().zip(values) {
                match roles[j as usize] {
                    Role::Axis(k) => support |= 1_u32 << k,
                    Role::Peak => link = Some(a * sign),
                    Role::Arm(g, k) if arm.is_none() => arm = Some((g, k, a * sign)),
                    _ => return None,
                }
            }

            match (arm, link) {
                (Some((g, k, a)), None) if support != 0 => {
                    // For a pair of alternatives, complementing both
                    // switches leaves the equality unchanged. Prefer
                    // the convention in which the first gate tightens.
                    let group = &mut self.groups[g];
                    let gate = &self.arms[k];

                    if group.support == 0 && group.arms.len() == 2 && a * (gate.on - gate.off) > 0.
                    {
                        for arm in &mut self.arms[group.arms.clone()] {
                            std::mem::swap(&mut arm.on, &mut arm.off);
                        }
                    }
                    group.support |= support;
                    assigned.push((k, g, r));
                }
                (None, Some(a))
                    if support != 0 && cols.len() == 2 && a > 0. && values[0] == -values[1] =>
                {
                    let axis = &mut self.axes[support.trailing_zeros() as usize];
                    let tail = units::quotient(side, a)?;

                    if !bounded(tail) {
                        return None;
                    }
                    axis.tail = axis.tail.max(tail);
                }
                _ => return None,
            }
        }

        Some(assigned)
    }

    fn group(&mut self, p: &Problem, r: usize, roles: &mut [Role]) -> Option<()> {
        let (cols, values) = p.constraints().row(r);

        // Normalize to unit increments. Endpoint sums fit in 46 bits
        // and the equality side must divide exactly.
        let scale = values[0].abs();
        let total = units::quotient(p.row_bounds().lower()[r], scale)?;
        let mut base = 0.;
        let vars = p.var_bounds();

        for (&j, &a) in cols.iter().zip(values) {
            let j = j as usize;

            if a.abs() != scale || roles[j] != Role::Switch {
                return None;
            }
            base += if a > 0. {
                vars.lower()[j]
            } else {
                -vars.upper()[j]
            };
        }
        let reverse = if total == base + 1. {
            false
        } else if total == base + cols.len() as f64 - 1. {
            true
        } else {
            return None;
        };

        let start = self.arms.len();

        for (&j, &a) in cols.iter().zip(values) {
            let j = j as usize;
            let (l, h) = (vars.lower()[j], vars.upper()[j]);
            let (on, off) = if (a > 0.) ^ reverse { (h, l) } else { (l, h) };
            roles[j] = Role::Arm(self.groups.len(), self.arms.len());
            self.arms.push(Arm {
                switch: j,
                on,
                off,
                faces: 0..0,
            });
        }
        self.groups.push(Group {
            axes: [0; WIDTH],
            support: 0,
            arms: start..self.arms.len(),
        });
        Some(())
    }
}

fn choice(m: &Extent, g: &Group, at: [f64; WIDTH]) -> Option<usize> {
    g.arms.clone().find(|&k| {
        m.faces[m.arms[k].faces.clone()]
            .iter()
            .all(|face| face.a.iter().zip(at).map(|(a, x)| a * x).sum::<f64>() >= face.rhs)
    })
}

fn point(
    m: &Extent,
    p: &Problem,
    ids: &[usize],
    value: impl Fn(usize) -> f64,
) -> Option<Incumbent> {
    let mut x = p.var_bounds().lower().to_vec();
    let mut peak = m.peak.lo;

    for (j, v) in m.axes.iter().enumerate() {
        x[v.column] = value(j);
        peak = peak.max(x[v.column] + v.tail);
    }
    x[m.peak.column] = peak;

    for arm in &m.arms {
        x[arm.switch] = arm.off;
    }

    for g in &m.groups {
        let k = choice(m, g, g.axes.map(|j| x[m.axes[j].column]))?;
        let arm = &m.arms[k];
        x[arm.switch] = arm.on;
    }

    // Recompute the price and check even the inactive faces on
    // the input matrix. The proposal may have used rounded arithmetic.
    candidate(p, x, ids, 0.)
}

pub(in super::super) fn solve(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: impl Fn() -> bool,
    found: impl FnOnce(),
) -> Option<(Incumbent, f64)> {
    if stop() {
        return None;
    }

    let m = Extent::read(p, ids)?;
    let sign = p.sense().sign();
    let tolerance = tolerance.min(1e-8);

    if let Some((point, lower)) = vertices::solve(&m, p, ids, tolerance, &stop) {
        let cost = sign * point.objective;

        if (cost - lower).abs() <= tolerance * cost.abs().max(1.) {
            found();
            return (!stop()).then_some((point, lower.min(cost)));
        }
    }

    // Both proof searches charge one visit per branch, including
    // leaves. The second search inherits all unused visits.
    let mut remaining = VISITS;
    let mut exhausted = || {
        if remaining == 0 {
            return true;
        }
        remaining -= 1;
        stop()
    };
    let (point, lower) = raise::find(&m, p, ids, &mut exhausted)
        .or_else(|| grid::find(&m, p, ids, &stop).map(|p| (p, f64::NEG_INFINITY)))?;

    found();

    let cost = sign * point.objective;
    // A downward price can equal the rounded cost of a strictly
    // more expensive point. Compare with its upward price instead.
    ((lower >= m.upper(&point) || proof::prove(&m, &point, exhausted)) && !stop())
        .then_some((point, cost))
}
