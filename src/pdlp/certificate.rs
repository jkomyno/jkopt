//! Solver termination witnesses, always checked in the original coordinates.

pub(super) mod balance;
pub(super) mod integer;
mod price;

pub(super) use price::BoxPrices;
use price::box_minimum;

use super::{Bounds, Point, Problem, Status, presolve};

/// A numerical certificate checked in the original problem units.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
///
/// let a = Csr::from_triplets(1, 1, [(0, 0, 1.0)])?;
/// let p = Problem::minimize(vec![0.0], a, Bounds::at_most(vec![-1.0])?, Bounds::nonnegative(1))?;
/// let result = Solver::new(&p, Settings::default())?.solve();
/// assert_eq!(result.status, Status::Infeasible);
/// assert!(result.certificate.is_some_and(|ray| ray.verify(&p)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Certificate {
    /// A Farkas ray. Its sign is independent of the objective sense.
    Infeasible {
        /// Row multipliers whose minimum over the row set exceeds
        /// max (Aᵀy)ᵀx over the variable box. A cone row block with
        /// offset b requires a dual cone multiplier and contributes −bᵀy.
        /// Verification can tighten the variable box on an LP by
        /// replaying bound propagation.
        y: Vec<f64>,
    },
    /// A feasible half-line along which the objective improves strictly.
    Unbounded {
        /// A feasible point.
        feasible: Vec<f64>,
        /// An improving recession direction.
        direction: Vec<f64>,
    },
    /// A feasible half-line on an LP, checked with integer arithmetic.
    /// The point at parameter `t >= 0` is `numerators / denominator + t * direction`.
    /// Replay uses the exact binary64 coefficients and finite bounds.
    /// It rejects a nonpositive denominator or a non-improving direction.
    ///
    /// ```
    /// use jkopt::{Bounds, Certificate, Csr, Problem};
    /// let p = Problem::minimize(vec![0., -1.],
    ///     Csr::from_triplets(1, 2, [(0, 0, 3.)])?,
    ///     Bounds::equal_to(vec![1.])?, Bounds::nonnegative(2))?;
    /// let proof = Certificate::RationalUnbounded {
    ///     numerators: vec![1, 0], denominator: 3, direction: vec![0, 1],
    /// };
    /// assert!(proof.verify(&p));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    RationalUnbounded {
        /// Numerators of the feasible starting point.
        numerators: Vec<i128>,
        /// Positive common denominator of the starting point.
        denominator: i128,
        /// Integer improving direction.
        direction: Vec<i128>,
    },
}

impl Certificate {
    pub(super) fn status(&self) -> Status {
        match self {
            Self::Infeasible { .. } => Status::Infeasible,
            Self::Unbounded { .. } | Self::RationalUnbounded { .. } => Status::Unbounded,
        }
    }

    /// Checks the witness against the original model, independently of
    /// the solver's optimality tolerance. Affine and conic constraints admit
    /// separators regardless of the objective. A conic half-line requires
    /// both `Ax + b` and `Ad` in the cone. For a QP, an improving
    /// direction must also satisfy `Qd = 0` exactly. Verification declines
    /// the direction if checked dyadic accumulation overflows.
    /// Rejects dimension mismatches and non-finite entries.
    #[must_use]
    pub fn verify(&self, problem: &Problem) -> bool {
        match self {
            Self::Infeasible { y }
                if !problem.cones().is_empty() || problem.quadratic().is_some() =>
            {
                separates(problem, problem.var_bounds(), y)
            }
            Self::Infeasible { y } => {
                separates(problem, problem.var_bounds(), y)
                    || balance::verifies(problem, y)
                    || matches!(presolve::propagate(problem, None, || false),
                             presolve::Reduction::Tightened(vars) if separates(problem, &vars, y))
                    || presolve::paired_box(problem, || false)
                        .is_some_and(|vars| separates(problem, &vars, y))
            }
            Self::RationalUnbounded {
                numerators,
                denominator,
                direction,
            } => {
                problem.cones().is_empty()
                    && problem.quadratic().is_none()
                    && integer::verifies(problem, numerators, *denominator, direction).is_some()
            }
            Self::Unbounded {
                feasible,
                direction,
            } => improves(problem, direction) && is_feasible(problem, feasible),
        }
    }
}

// At an infinite endpoint the sign of a dot product matters even after
// cancellation. Retain both the multiplication and addition remainders.
pub(super) use crate::scalar::Dot;

impl Dot {
    pub(super) fn add(&mut self, a: f64, b: f64) {
        if a != 0.0 && b != 0.0 && !(a * b).is_normal() {
            self.error = f64::NAN;
            return;
        }
        self.accumulate(a, b);
    }

    // At a large row side, rounding Ax before the subtraction can hide a
    // violation smaller than one ulp. Use the rounded value only to choose
    // the side, then subtract it from the original compensated accumulator.
    pub(super) fn bound_residual(self, lo: f64, hi: f64) -> f64 {
        let value = self.value();

        if !value.is_finite() {
            return f64::INFINITY;
        }
        if lo < value && value < hi {
            return 0.;
        }
        let side = if value <= lo { lo } else { hi };
        let residual = self.minus(side);

        if lo != hi && ((side == lo && residual > 0.) || (side == hi && residual < 0.)) {
            return 0.;
        }

        residual
    }

    fn minus(mut self, rhs: f64) -> f64 {
        if rhs != 0. {
            self.accumulate(-1., rhs);
        }
        self.value()
    }
}

pub(super) fn linear_objective(problem: &Problem, x: &[f64]) -> f64 {
    let mut dot = Dot::default();
    dot.add(1., problem.offset());

    for (&c, &v) in problem.objective().iter().zip(x) {
        dot.add(c, v);
    }
    dot.value()
}

fn row_dot(problem: &Problem, row: usize, x: &[f64]) -> Dot {
    let (indices, values) = problem.constraints().row(row);
    let mut dot = Dot::default();

    for (&col, &a) in indices.iter().zip(values) {
        dot.add(a, x[col as usize]);
    }
    dot
}

pub(super) fn activity_minus(problem: &Problem, row: usize, x: &[f64], rhs: f64) -> f64 {
    row_dot(problem, row, x).minus(rhs)
}

pub(super) fn row_residual(problem: &Problem, rows: &Bounds, i: usize, x: &[f64]) -> f64 {
    row_dot(problem, i, x).bound_residual(rows.lower()[i], rows.upper()[i])
}

pub(super) fn row_violation(problem: &Problem, rows: &Bounds, i: usize, x: &[f64]) -> f64 {
    row_residual(problem, rows, i, x).abs()
}

fn separates(problem: &Problem, vars: &Bounds, y: &[f64]) -> bool {
    if y.len() != problem.num_rows() {
        return false;
    }
    if !problem.cones().is_empty() || problem.quadratic().is_some() {
        return super::socp_certificate::separates(problem, y)
            || (problem.cones().is_empty() && balance::verifies(problem, y));
    }
    separation_gap(box_minimum(problem, vars, y, &[], None))
}

fn separation_gap((gap, magnitude): (f64, f64)) -> bool {
    gap.is_finite() && gap > 1e-10 * magnitude
}

pub(super) fn lower_bound(problem: &Problem, vars: &Bounds, y: &[f64]) -> Option<f64> {
    refined_bound(problem, vars, y, &[])
}

pub(super) fn refined_bound(
    problem: &Problem,
    vars: &Bounds,
    y: &[f64],
    tail: &[f64],
) -> Option<f64> {
    let (bound, _) = box_minimum(problem, vars, y, tail, Some(problem.sense().sign()));
    bound.is_finite().then_some(bound)
}

// A nearly tight dual inequality at an infinite endpoint can fail by a
// few ulps. Try prices slightly closer to zero and dyadic prices to restore
// cancellations. Every trial must pass the unchanged box minimum check.
pub(super) fn repair_prices(problem: &Problem, vars: &Bounds, y: &[f64]) -> Option<f64> {
    let mut trial = vec![0.; y.len()];
    let grid = (1u64 << 36) as f64;

    for (step, snap) in [
        (1e-12, false),
        (0., true),
        (1e-10, true),
        (1e-9, false),
        (5e-9, false),
    ] {
        for (a, &b) in trial.iter_mut().zip(y) {
            let scaled = b * (1. - step);
            *a = if snap {
                (scaled * grid).round() / grid
            } else {
                scaled
            };
        }
        if let Some(b) = lower_bound(problem, vars, &trial) {
            return Some(b);
        }
    }

    rational_bound(problem, vars, y)
}

// Three times the f64 nearest 10/3 is not 10, so with such a price a
// free column still prices an infinite endpoint. Scale the prices and
// costs by a common denominator up to 2^20 to make integer data cancel.
// Then divide the scaled box minimum by it, rounding down.
pub(super) fn rational_bound(problem: &Problem, vars: &Bounds, y: &[f64]) -> Option<f64> {
    let tolerance = 1e-9 * y.iter().fold(0., |m: f64, v| m.max(v.abs()));
    let mut q = 1.;

    for &v in y {
        q *= denominator(v * q, tolerance * q, (1 << 20) as f64 / q)?;
    }

    let scaled: Vec<_> = y.iter().map(|v| (v * q).round()).collect();
    let (scaled_bound, _) = box_minimum(
        problem,
        vars,
        &scaled,
        &[],
        Some(q * problem.sense().sign()),
    );

    let bound = scaled_bound / q;
    let bound = if bound.mul_add(q, -scaled_bound) > 0. {
        bound.next_down()
    } else {
        bound
    };

    bound.is_finite().then_some(bound)
}

// The denominator of the first continued fraction convergent of v within
// the tolerance, if it is at most the limit.
fn denominator(v: f64, tolerance: f64, limit: f64) -> Option<f64> {
    if !v.is_finite() {
        return None;
    }

    let (mut x, mut h, mut k, mut h0, mut k0) = (v.abs(), 1., 0., 0., 1.);

    loop {
        let a = x.floor();
        (h, h0) = (a.mul_add(h, h0), h);
        (k, k0) = (a.mul_add(k, k0), k);

        if k > limit {
            return None;
        }
        if (v.abs() - h / k).abs() <= tolerance {
            return Some(k);
        }

        x = (x - a).recip();
    }
}

// Scale all components together so that rounding preserves rational ratios.
// This proposes a trial only. The original model still decides validity.
fn round_ratios(trial: &mut [f64]) -> Option<f64> {
    let mut scale = 1.;

    for &v in trial.iter() {
        scale *= denominator(v * scale, 1e-9 * scale, (1u64 << 24) as f64 / scale)?;
    }

    for value in trial {
        *value = (*value * scale).round();
    }

    Some(scale)
}

// A simplex ray has arbitrary scale. Normalize its smallest significant
// entry to one, then look for a common denominator of the remaining
// components. Only the original box, rows and slope can accept a trial.
fn rescale_direction(
    problem: &Problem,
    ray: &[f64],
    expired: &impl Fn() -> bool,
) -> Option<Vec<f64>> {
    if ray.len() != problem.num_vars()
        || ray.len() > 4096
        || expired()
        || !ray.iter().all(|v| v.is_finite())
    {
        return None;
    }

    let norm = ray.iter().map(|v| v.abs()).fold(0., f64::max);
    let unit = ray
        .iter()
        .map(|v| v.abs())
        .filter(|&v| v > norm * 1e-10)
        .fold(f64::INFINITY, f64::min);

    if !unit.is_finite() {
        return None;
    }

    let mut trial: Vec<_> = ray
        .iter()
        .map(|&v| if v.abs() < unit { 0. } else { v / unit })
        .collect();

    if improves(problem, &trial) {
        return Some(trial);
    }

    round_ratios(&mut trial)?;
    improves(problem, &trial).then_some(trial)
}

/// Certifies a simplex ray from the first candidate point that is
/// feasible in exact arithmetic, possibly after a step along the ray,
/// which adds slack to every row the ray leaves. A ray such as
/// (-1, 0.2, 1.6) cannot be tangent to an integer row exactly in f64,
/// but its multiple (-5, 1, 8) can.
pub(super) fn unbounded(
    problem: &Problem,
    points: impl IntoIterator<Item = Vec<f64>>,
    direction: Vec<f64>,
    expired: impl Fn() -> bool,
) -> Option<Certificate> {
    let direction = if improves(problem, &direction) {
        direction
    } else {
        rescale_direction(problem, &direction, &expired)
            .or_else(|| short_ratio(problem, &direction, |d| improves(problem, d), expired))?
    };

    let length = direction.iter().fold(0., |m: f64, v| m.max(v.abs()));
    let feasible = points
        .into_iter()
        .flat_map(|x| {
            let step = x.iter().fold(1., |m: f64, v| m.max(v.abs())) / length;
            let moved = x
                .iter()
                .zip(&direction)
                .map(|(v, d)| step.mul_add(*d, *v))
                .collect();
            [x, moved]
        })
        .find(|x| is_feasible(problem, x))?;

    let proof = Certificate::Unbounded {
        feasible,
        direction,
    };

    proof.verify(problem).then_some(proof)
}

fn recedes(bounds: &Bounds, i: usize, d: f64) -> bool {
    d.is_finite()
        && (d >= 0.0 || bounds.lower()[i].is_infinite())
        && (d <= 0.0 || bounds.upper()[i].is_infinite())
}

// A compensated sum can still round a nonzero row residual to zero.
// The caller has already checked that every coordinate is finite.
fn linear_rows_hold(problem: &Problem, point: &[f64], homogeneous: bool) -> bool {
    let rows = problem.row_bounds();
    (0..problem.num_rows()).all(|i| {
        let (cols, values) = problem.constraints().row(i);
        let compare = |side: f64| {
            let terms = cols
                .iter()
                .zip(values)
                .map(|(&j, &a)| [a, point[j as usize]]);

            let rhs = if homogeneous { 0. } else { side };
            crate::scalar::products::product_sum_sign(terms.chain([[-rhs, 1.]]))
        };

        let (lo, hi) = (rows.lower()[i], rows.upper()[i]);

        if lo.is_finite() && hi.is_finite() && (homogeneous || lo == hi) {
            compare(lo).is_eq()
        } else {
            (lo.is_infinite() || !compare(lo).is_lt()) && (hi.is_infinite() || !compare(hi).is_gt())
        }
    })
}

pub(super) fn improves(problem: &Problem, direction: &[f64]) -> bool {
    if direction.len() != problem.num_vars() {
        return false;
    }

    if !problem.cones().is_empty() || problem.quadratic().is_some() {
        return super::socp_certificate::descends(problem, direction)
            && problem
                .quadratic()
                .is_none_or(|q| balance::null_direction(q, direction));
    }

    let mut slope = Dot::default();
    let mut magnitude = 0.0;

    for (col, (&d, &cost)) in direction.iter().zip(problem.objective()).enumerate() {
        if !recedes(problem.var_bounds(), col, d) {
            return false;
        }
        slope.add(cost, d);
        magnitude += (cost * d).abs();
    }
    let slope = slope.value();

    slope.is_finite()
        && problem.sense().sign() * slope < -1e-10 * magnitude
        && linear_rows_hold(problem, direction, true)
}

pub(super) fn is_feasible(problem: &Problem, x: &[f64]) -> bool {
    if !problem.cones().is_empty() || problem.quadratic().is_some() {
        return super::socp_certificate::feasible(problem, x);
    }

    let inside = |bounds: &Bounds, i: usize, value: f64| {
        value.is_finite() && value >= bounds.lower()[i] && value <= bounds.upper()[i]
    };
    x.len() == problem.num_vars()
        && x.iter()
            .enumerate()
            .all(|(i, &v)| inside(problem.var_bounds(), i, v))
        && linear_rows_hold(problem, x, false)
}

fn box_price(bounds: &Bounds, i: usize, price: f64) -> f64 {
    if (price > 0. && bounds.lower()[i].is_infinite())
        || (price < 0. && bounds.upper()[i].is_infinite())
    {
        0.
    } else {
        price
    }
}

fn displacement(before: &[f64], after: &[f64], bounds: &Bounds) -> Vec<f64> {
    after
        .iter()
        .zip(before)
        .enumerate()
        .map(|(i, (end, start))| box_price(bounds, i, end - start))
        .collect()
}

/// Try simpler representatives of a noisy ray. Even a tiny coefficient
/// with the wrong sign on an unbounded variable invalidates a certificate.
pub(super) fn checked_ray(
    mut ray: Vec<f64>,
    mut valid: impl FnMut(&[f64]) -> bool,
) -> Option<Vec<f64>> {
    let norm = ray.iter().map(|v| v.abs()).fold(0.0, f64::max);

    if norm == 0.0 || ray.iter().any(|v| !v.is_finite()) {
        return None;
    }
    if valid(&ray) {
        return Some(ray);
    }

    for threshold in [1e-12, 1e-10, 1e-8, 1e-5] {
        let mut changed = false;

        for v in &mut ray {
            if *v != 0.0 && v.abs() < threshold * norm {
                *v = 0.0;
                changed = true;
            }
        }
        if changed && valid(&ray) {
            return Some(ray);
        }
    }

    let mut trial = vec![0.0; ray.len()];

    for scale in [1.0, 10.0, 100.0] {
        for (price, &v) in trial.iter_mut().zip(&ray) {
            *price = (v / norm * scale).round();
        }

        if valid(&trial) {
            return Some(trial);
        }
    }
    None
}

// A basis row for integer data can be a multiple of a short integer
// vector. Normalizing by the largest entry obscures ratios such as 3:5:7.
// Try the smallest significant entry as a unit, allowing small denominators.
// Only the original separation test decides whether the result is a proof.
pub(super) fn recover_ratio(
    problem: &Problem,
    y: &[f64],
    expired: impl Fn() -> bool,
) -> Option<Certificate> {
    short_ratio(
        problem,
        y,
        |trial| separates(problem, problem.var_bounds(), trial),
        expired,
    )
    .map(|y| Certificate::Infeasible { y })
}

fn short_ratio(
    problem: &Problem,
    ray: &[f64],
    valid: impl Fn(&[f64]) -> bool,
    expired: impl Fn() -> bool,
) -> Option<Vec<f64>> {
    const DIRECT_SCALES: u32 = 64;

    if problem.num_rows() > 4096
        || problem.num_vars() > 16384
        || problem.constraints().nnz() > 65536
    {
        return None;
    }

    let norm = ray.iter().map(|v| v.abs()).fold(0., f64::max);
    let unit = ray
        .iter()
        .map(|v| v.abs())
        .filter(|&v| v > norm * 1e-8)
        .fold(f64::INFINITY, f64::min);

    if !unit.is_finite() {
        return None;
    }

    let mut trial = vec![0.; ray.len()];

    for k in 1..=DIRECT_SCALES {
        if expired() {
            return None;
        }

        for (v, &a) in trial.iter_mut().zip(ray) {
            *v = (a / unit * f64::from(k)).round();
        }
        if valid(&trial) {
            return Some(trial);
        }
    }

    // A chain of small ratios can need a much larger common denominator.
    // Try at most one more scale, skipping those already checked above.
    if expired() {
        return None;
    }

    for (v, &a) in trial.iter_mut().zip(ray) {
        *v = a / unit;
    }
    let scale = round_ratios(&mut trial)?;
    (scale > f64::from(DIRECT_SCALES) && !expired() && valid(&trial)).then_some(trial)
}

pub(super) fn farkas(problem: &Problem, vars: &Bounds, ray: Vec<f64>) -> Option<Certificate> {
    checked_ray(ray, |y| separates(problem, vars, y)).map(|y| Certificate::Infeasible { y })
}

// A free column needs exact cancellation. Choose two rows whose
// displacements have opposite contributions a*y_i and b*y_j. The
// coefficients (b, -a) cancel without dividing rounded prices.
fn balance_pair(p: &Problem, prices: &[f64]) -> Option<Vec<f64>> {
    let a = p.constraints();
    let bounds = p.var_bounds();
    let (i, col, first) = prices.iter().enumerate().find_map(|(i, &v)| {
        if v == 0. {
            return None;
        }

        let (cols, values) = a.row(i);
        cols.iter().zip(values).find_map(|(&j, &c)| {
            let k = j as usize;
            (c != 0. && bounds.lower()[k].is_infinite() && bounds.upper()[k].is_infinite())
                .then_some((i, j, c))
        })
    })?;

    let sign = prices[i].signum() * first.signum();
    let (j, second) = prices
        .iter()
        .enumerate()
        .skip(i + 1)
        .find_map(|(j, &price)| {
            if price == 0. {
                return None;
            }

            let (cols, values) = a.row(j);
            let b = values[cols.binary_search(&col).ok()?];
            (b != 0. && b.signum() * price.signum() != sign).then_some((j, b))
        })?;

    let mut trial = vec![0.; p.num_rows()];
    trial[i] = second.abs().copysign(prices[i]);
    trial[j] = first.abs().copysign(prices[j]);

    // A selected cone tail needs a price on its head as well.
    for cone in p.cones() {
        let span = cone.rows();

        for row in [i, j] {
            if span.contains(&row) && span.start != row {
                trial[span.start] = trial[span.start].max(trial[row].abs());
            }
        }
    }
    Some(trial)
}

pub(super) fn step_prices(
    p: &Problem,
    prices: &[f64],
    expired: impl Fn() -> bool,
) -> Option<Certificate> {
    let valid = |y: &[f64]| !expired() && separates(p, p.var_bounds(), y);
    let y = checked_ray(prices.to_vec(), valid).or_else(|| {
        if expired() {
            return None;
        }

        balance_pair(p, prices).filter(|trial| valid(trial))
    })?;
    Some(Certificate::Infeasible { y })
}

// A finite PDHG step only estimates the negative infimal displacement.
// Either component can suggest a witness. A nonzero primal movement on
// its own cannot establish that the feasible set is nonempty.
pub(super) fn from_step(
    p: &Problem,
    step: &mut Point,
    center: &Point,
    candidate: &Point,
    check_separator: bool,
    expired: impl Fn() -> bool,
) -> Option<Certificate> {
    if step.x.iter().chain(&step.y).any(|v| !v.is_finite()) {
        return None;
    }

    if check_separator {
        // Cone rows have free box bounds and a separate dual cone.
        let mut clip = |start: usize, end: usize| {
            for (i, y) in step.y[start..end].iter_mut().enumerate() {
                *y = box_price(p.row_bounds(), start + i, *y);
            }
        };

        let mut start = 0;

        for cone in p.cones() {
            clip(start, cone.rows().start);
            start = cone.rows().end;
        }

        clip(start, p.num_rows());

        if let Some(proof) = step_prices(p, &step.y, &expired) {
            return Some(proof);
        }
    }

    let bounds = p.var_bounds();

    for (j, d) in step.x.iter_mut().enumerate() {
        if !recedes(bounds, j, *d) {
            *d = 0.;
        }
    }

    if expired()
        || !step
            .x
            .iter()
            .zip(p.objective())
            .any(|(&d, &c)| p.sense().sign() * d * c < 0.)
    {
        return None;
    }

    let direction = checked_ray(step.x.clone(), |d| !expired() && improves(p, d))?;
    let origin = std::iter::once_with(|| {
        bounds
            .lower()
            .iter()
            .zip(bounds.upper())
            .map(|(&l, &u)| 0_f64.clamp(l, u))
            .collect()
    });
    let bases = [&center.x, &candidate.x].into_iter().cloned().chain(origin);

    unbounded(p, bases, direction, expired)
}

pub(super) fn detect(
    problem: &Problem,
    previous: &Point,
    x: &[f64],
    y: &[f64],
) -> Option<Certificate> {
    let ray = displacement(&previous.y, y, problem.row_bounds());

    if let Some(proof) = farkas(problem, problem.var_bounds(), ray) {
        return Some(proof);
    }

    let direction: Vec<_> = x
        .iter()
        .zip(&previous.x)
        .enumerate()
        .map(|(i, (end, start))| {
            let d = end - start;

            if recedes(problem.var_bounds(), i, d) {
                d
            } else {
                0.0
            }
        })
        .collect();
    let direction = checked_ray(direction, |d| improves(problem, d))?;
    let feasible = if let Some(point) = [previous.x.as_slice(), x]
        .into_iter()
        .find(|v| is_feasible(problem, v))
    {
        point.to_vec()
    } else {
        let vars = problem.var_bounds();
        let origin: Vec<_> = vars
            .lower()
            .iter()
            .zip(vars.upper())
            .map(|(&l, &u)| 0.0_f64.clamp(l, u))
            .collect();

        if !is_feasible(problem, &origin) {
            return None;
        }
        origin
    };

    Some(Certificate::Unbounded {
        feasible,
        direction,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    #[test]
    fn rational_scaling_requires_an_improving_direction_on_every_row() {
        let p = Problem::minimize(
            vec![-1., 0., 0.],
            Csr::from_triplets(2, 3, [(0, 0, 200.), (0, 1, -1.), (1, 1, 1.), (1, 2, -7.)]).unwrap(),
            Bounds::equal_to(vec![0.; 2]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();

        let noisy = [0.005, 1., 1. / 7.];
        assert!(!improves(&p, &noisy));
        assert!(rescale_direction(&p, &noisy, &|| true).is_none());
        assert!(rescale_direction(&p, &[0.005, 1., 0.], &|| false).is_none());
        assert!(rescale_direction(&p, &noisy.map(|v| -v), &|| false).is_none());
        let d = rescale_direction(&p, &noisy, &|| false).unwrap();
        assert_eq!(d, [7., 1400., 200.]);
        assert!(improves(&p, &d));
    }

    #[test]
    fn an_unbounded_ray_needs_a_feasible_start_even_below_one_ulp() {
        let side = 1e12;

        for sign in [-1., 1.] {
            let rows = if sign > 0. {
                Bounds::at_most(vec![side])
            } else {
                Bounds::at_least(vec![side])
            };

            let p = Problem::minimize(
                vec![0., 0., -1.],
                Csr::from_triplets(1, 3, [(0, 0, side), (0, 1, 1.)]).unwrap(),
                rows.unwrap(),
                Bounds::free(3),
            )
            .unwrap();

            let ray = |delta| Certificate::Unbounded {
                feasible: vec![1., delta, 0.],
                direction: vec![0., 0., 1.],
            };
            assert!(ray(-sign * 1e-6).verify(&p));
            assert!(!ray(sign * 1e-6).verify(&p));
        }
    }

    #[test]
    fn finer_rounding_recovers_only_a_separating_multiplier() {
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(2, 1, [(0, 0, 37.), (1, 0, 100.)]).unwrap(),
            Bounds::equal_to(vec![1., 0.]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();

        // Only the finest grid cancels the free column, with prices (100, -37).
        let proof = farkas(&p, p.var_bounds(), vec![1., -0.371]).unwrap();
        assert!(proof.verify(&p));
        assert!(farkas(&p, p.var_bounds(), vec![1., -0.381]).is_none());
        assert!(farkas(&p, p.var_bounds(), vec![-1., 0.371]).is_none());
    }

    #[test]
    fn recover_a_short_ratio_only_if_it_separates() {
        // A free variable requires exact cancellation, 7*3 - 3*7 = 0.
        let model = |rhs| {
            Problem::minimize(
                vec![0.],
                Csr::from_triplets(2, 1, [(0, 0, 7.), (1, 0, -3.)]).unwrap(),
                Bounds::at_least(vec![rhs, 0.]).unwrap(),
                Bounds::free(1),
            )
            .unwrap()
        };
        let p = model(1.);
        let noisy = [0.3, 0.7_f64.next_up()];
        assert!(farkas(&p, p.var_bounds(), noisy.to_vec()).is_none());
        assert!(recover_ratio(&p, &noisy, || true).is_none());
        let proof = recover_ratio(&p, &noisy, || false).unwrap();
        assert!(proof.verify(&p));
        assert!(!proof.verify(&model(-1.)));
        assert!(recover_ratio(&model(-1.), &noisy, || false).is_none());
    }

    #[test]
    fn coprime_price_denominators_require_a_common_multiplier() {
        // The last two rows imply x ≤ 1 and z ≤ 1. Cancelling both free
        // variables requires multipliers proportional to (143, 169, 187).
        let model = |rhs| {
            Problem::minimize(
                vec![0.; 2],
                Csr::from_triplets(3, 2, [(0, 0, 13.), (0, 1, 17.), (1, 0, -11.), (2, 1, -13.)])
                    .unwrap(),
                Bounds::at_least(vec![rhs, -11., -13.]).unwrap(),
                Bounds::free(2),
            )
            .unwrap()
        };
        let conflict = model(30. + 2.0_f64.powi(-20));
        let ray = [1., (13.0_f64 / 11.).next_up(), (17.0_f64 / 13.).next_down()];
        assert!(farkas(&conflict, conflict.var_bounds(), ray.to_vec()).is_none());
        assert!(recover_ratio(&conflict, &ray, || true).is_none());
        let proof = recover_ratio(&conflict, &ray, || false).unwrap();
        assert!(proof.verify(&conflict));

        for rhs in [30., 30.0_f64.next_down()] {
            let feasible = model(rhs);
            assert!(is_feasible(&feasible, &[1., 1.]));
            assert!(!proof.verify(&feasible));
            assert!(recover_ratio(&feasible, &ray, || false).is_none());
        }
    }

    #[test]
    fn repair_small_dual_errors_without_discarding_an_unbounded_direction() {
        // min x for x >= 2. Overpricing the row even by one ulp
        // makes the original Lagrangian unbounded below.
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::at_least(vec![2.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();

        let y = [1f64.next_up()];
        assert_eq!(lower_bound(&p, p.var_bounds(), &y), None);
        let bound = repair_prices(&p, p.var_bounds(), &y).unwrap();
        assert!((2. - 1e-10..=2.).contains(&bound));
        let larger = repair_prices(&p, p.var_bounds(), &[1. + 3e-9]).unwrap();
        assert!((2. - 1e-8..=2.).contains(&larger));
        assert_eq!(repair_prices(&p, p.var_bounds(), &[1.1]), None);
    }
}
