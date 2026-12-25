//! Check primal and dual witnesses independently of iteration and scaling.

use super::rounding::{product, sum};
use super::{Bounds, Certificate, Problem};

/// A feasible point and row prices for a linear objective with Lorentz cones.
///
/// Prices use the same sign as [`super::Solution::y`]. Verification uses
/// outward rounding on the original f64 coefficients. A failed check is
/// inconclusive, including when a point is too close to a cone boundary.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, Problem, SecondOrderCone, SocpCertificate};
/// let p = Problem::minimize(vec![1.], Csr::from_triplets(2, 1, [(0, 0, 1.)])?,
///                           Bounds::free(2), Bounds::free(1))?
///     .with_cones(vec![SecondOrderCone::new(0, vec![0., 2.])?])?;
/// let proof = SocpCertificate::recover(&p, &[2.], &[1., -1.], 0.).unwrap();
/// assert_eq!(proof.verify(&p, 0.), Some((2., 2.)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct SocpCertificate {
    /// Primal coordinates in the original variable order.
    pub x: Vec<f64>,
    /// Multipliers in the original row order.
    pub y: Vec<f64>,
}

impl SocpCertificate {
    /// Returns objective bounds in increasing order if the point and prices
    /// are feasible and their absolute gap is at most `tolerance`.
    /// Rejects negative or nonfinite tolerances, malformed vectors, models
    /// without cones and quadratic objectives.
    pub fn verify(&self, problem: &Problem, tolerance: f64) -> Option<(f64, f64)> {
        if !tolerance.is_finite() || tolerance < 0. {
            return None;
        }

        let sign = problem.sense().sign();
        let lower = dual(problem, &self.y, sign)?;
        let upper = primal(problem, &self.x)?;

        let gap = sum(upper, -lower).1;

        if lower > upper || !gap.is_finite() || gap > tolerance {
            return None;
        }

        Some(if sign > 0. {
            (lower, upper)
        } else {
            (-upper, -lower)
        })
    }

    /// Tries the supplied solution and rounded coordinates and prices.
    /// Returns only witnesses accepted by [`Self::verify`]. Recovery can
    /// change the point, so use the returned coordinates for replay.
    pub fn recover(problem: &Problem, x: &[f64], y: &[f64], tolerance: f64) -> Option<Self> {
        if !valid(x, problem.num_vars())
            || !valid(y, problem.num_rows())
            || !tolerance.is_finite()
            || tolerance < 0.
            || !supported(problem)
        {
            return None;
        }

        let mut best = Self {
            x: x.to_vec(),
            y: y.to_vec(),
        };

        let mut upper = f64::INFINITY;
        let mut lower = f64::NEG_INFINITY;

        // Rounding can restore exact equalities and zero reduced costs on
        // free columns. No rounded value enters the model being checked.
        for grid in [0., 1e9, 1e7, 1e6, 1e5, 1e4, 1e3, 100., 10., 1.] {
            let snap = |v: &f64| {
                if grid == 0. {
                    *v
                } else {
                    (v * grid).round() / grid
                }
            };
            let mut point: Vec<_> = x.iter().map(snap).collect();
            let prices: Vec<_> = y.iter().map(snap).collect();

            let feasible = primal(problem, &point).or_else(|| {
                lift_heads(problem, &mut point);
                primal(problem, &point)
            });

            if let Some(value) = feasible
                && value < upper
            {
                upper = value;
                best.x = point;
            }

            // Equal and opposite prices stay paired when truncated on
            // the same binary grid. This can move a rounded tail inward.
            for bits in [None, Some(30), Some(22)] {
                let mut trial = prices.clone();

                if let Some(bits) = bits {
                    let scale = f64::from(1 << bits);

                    for value in &mut trial {
                        *value = (*value * scale).trunc() / scale;
                    }
                }

                let bound = dual(problem, &trial, problem.sense().sign()).or_else(|| {
                    balance_prices(problem, &mut trial);
                    dual(problem, &trial, problem.sense().sign())
                });

                if let Some(value) = bound
                    && value > lower
                {
                    lower = value;
                    best.y = trial;
                }
            }

            if upper - lower <= tolerance && best.verify(problem, tolerance).is_some() {
                return Some(best);
            }
        }

        None
    }
}

// These are proposals only. Moving a column to satisfy one cone can
// violate another row, so always replay the entire problem afterwards.
fn lift_heads(p: &Problem, x: &mut [f64]) {
    for cone in p.cones() {
        let first = cone.rows().start;
        let ([j], [a]) = p.constraints().row(first) else {
            continue;
        };

        let norm = cone
            .rows()
            .zip(cone.offset())
            .skip(1)
            .map(|(row, b)| p.constraints().row_dot(row, x) + b)
            .fold(0., f64::hypot);

        if *a != 0. && a * x[*j as usize] + cone.offset()[0] <= norm {
            let lifted = (norm.next_up() - cone.offset()[0]) / a;
            x[*j as usize] = if *a > 0. {
                lifted.next_up()
            } else {
                lifted.next_down()
            };
        }
    }
}

// Repair stationarity on free columns using box rows. Singleton rows
// can then absorb the remaining reduced costs without undoing that work.
fn balance_prices(p: &Problem, y: &mut [f64]) {
    let mut residual = p.objective().to_vec();

    for (row, &price) in y.iter().enumerate() {
        let (cols, values) = p.constraints().row(row);

        for (&j, &a) in cols.iter().zip(values) {
            residual[j as usize] -= a * price;
        }
    }

    for singleton in [false, true] {
        for (row, price) in y.iter_mut().enumerate() {
            if !p.row_bounds().lower()[row].is_finite() && !p.row_bounds().upper()[row].is_finite()
            {
                continue;
            }

            let (cols, values) = p.constraints().row(row);

            if (cols.len() == 1) != singleton {
                continue;
            }

            let Some((&j, &a)) = cols.iter().zip(values).find(|&(&j, &a)| {
                let i = j as usize;
                a != 0.
                    && (singleton
                        || (p.var_bounds().lower()[i].is_infinite()
                            && p.var_bounds().upper()[i].is_infinite()))
            }) else {
                continue;
            };
            let correction = residual[j as usize] / a;
            *price += correction;

            for (&k, &v) in cols.iter().zip(values) {
                residual[k as usize] -= v * correction;
            }
        }
    }
}

impl Certificate {
    /// Recover a separating ray from a dual iterate or a difference of iterates.
    ///
    /// The direction uses minimization signs independent of objective sense.
    /// Returns `None` if no trial proves infeasibility. An iteration or time
    /// limit alone is never evidence of infeasibility.
    ///
    /// ```
    /// use jkopt::{Bounds, Certificate, Csr, Problem, SecondOrderCone};
    /// // |x − 2| ≤ 1 and |x + 2| ≤ 1 are disjoint.
    /// let a = Csr::from_triplets(4, 1, [(1, 0, 1.), (3, 0, 1.)])?;
    /// let p = Problem::minimize(vec![0.], a, Bounds::free(4), Bounds::free(1))?
    ///     .with_cones(vec![
    ///         SecondOrderCone::new(0, vec![1., -2.])?,
    ///         SecondOrderCone::new(2, vec![1., 2.])?,
    ///     ])?;
    /// let ray = Certificate::recover_conic_ray(&p, &[1., 1., 1., -1.]).unwrap();
    /// assert!(ray.verify(&p));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn recover_conic_ray(problem: &Problem, direction: &[f64]) -> Option<Self> {
        if problem.cones().is_empty() || !valid(direction, problem.num_rows()) {
            return None;
        }

        super::certificate::step_prices(problem, direction, || false)
    }
}

pub(super) fn separates(problem: &Problem, ray: &[f64]) -> bool {
    dual(problem, ray, 0.).is_some_and(|margin| margin > 0.)
}

fn supported(problem: &Problem) -> bool {
    problem.quadratic().is_none() && !problem.cones().is_empty()
}

fn valid(values: &[f64], length: usize) -> bool {
    values.len() == length && values.iter().all(|v| v.is_finite())
}

#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
}

impl Interval {
    fn exact(v: f64) -> Self {
        Self { lo: v, hi: v }
    }

    fn add_product(&mut self, a: f64, b: f64) {
        let (lo, hi) = product(a, b);
        self.lo = sum(self.lo, lo).0;
        self.hi = sum(self.hi, hi).1;
    }

    fn inside(self, bounds: &Bounds, i: usize, homogeneous: bool) -> bool {
        let lower = bounds.lower()[i];
        let upper = bounds.upper()[i];
        self.lo.is_finite()
            && self.hi.is_finite()
            && (lower.is_infinite() || self.lo >= if homogeneous { 0. } else { lower })
            && (upper.is_infinite() || self.hi <= if homogeneous { 0. } else { upper })
    }

    // The minimum of a linear form over a box is concave in the
    // multiplier. Its minimum over this enclosure occurs at an endpoint.
    fn minimum(self, bounds: &Bounds, i: usize) -> Option<f64> {
        let price = |v: f64| {
            let side = if v > 0. {
                bounds.lower()[i]
            } else {
                bounds.upper()[i]
            };

            let cost = product(v, side).0;
            (v.is_finite() && cost.is_finite()).then_some(cost)
        };

        Some(price(self.lo)?.min(price(self.hi)?))
    }
}

fn lorentz(mut values: impl ExactSizeIterator<Item = Interval>) -> bool {
    let Some(head) = values.next() else {
        return false;
    };

    if !head.lo.is_finite() || head.lo < 0. || !head.hi.is_finite() {
        return false;
    }

    // Squaring equal coordinates can create an artificial gap when
    // the square is inexact. A two-dimensional cone needs no products.
    if values.len() == 1 {
        return values
            .next()
            .is_some_and(|tail| tail.lo >= -head.lo && tail.hi <= head.lo);
    }

    let square = product(head.lo, head.lo).0;

    if !square.is_finite() {
        return false;
    }

    let mut norm = 0.;

    for value in values {
        if !value.lo.is_finite() || !value.hi.is_finite() {
            return false;
        }

        let v = value.lo.abs().max(value.hi.abs());
        norm = sum(norm, product(v, v).1).1;
    }

    norm <= square
}

fn primal(p: &Problem, x: &[f64]) -> Option<f64> {
    if !supported(p) {
        return None;
    }
    linear_bound(p, x, false, p.sense().sign())
}

pub(super) fn feasible(p: &Problem, x: &[f64]) -> bool {
    linear_bound(p, x, false, 0.).is_some()
}

// For every t >= 0, Ax + b + t Ad stays in the cone if both Ax + b
// and Ad do. The caller checks Qd = 0 separately.
pub(super) fn descends(p: &Problem, d: &[f64]) -> bool {
    linear_bound(p, d, true, p.sense().sign()).is_some_and(|slope| slope < 0.)
}

fn linear_bound(p: &Problem, x: &[f64], homogeneous: bool, sign: f64) -> Option<f64> {
    if !valid(x, p.num_vars()) {
        return None;
    }

    let mut cost = Interval::exact(if homogeneous { 0. } else { sign * p.offset() });

    for (j, &v) in x.iter().enumerate() {
        if !Interval::exact(v).inside(p.var_bounds(), j, homogeneous) {
            return None;
        }

        cost.add_product(sign * p.objective()[j], v);
    }

    let activity = |row, offset| {
        let mut value = Interval::exact(if homogeneous { 0. } else { offset });
        let (indices, coefficients) = p.constraints().row(row);

        for (&j, &a) in indices.iter().zip(coefficients) {
            value.add_product(a, x[j as usize]);
        }

        value
    };

    let inside = |i| {
        activity(i, 0.).inside(p.row_bounds(), i, homogeneous)
            || super::certificate::balance::row_inside(p, i, x, homogeneous)
    };

    let mut cursor = 0;

    for cone in p.cones() {
        if !(cursor..cone.rows().start).all(inside)
            || !lorentz(cone.rows().zip(cone.offset()).map(|(i, &b)| activity(i, b)))
        {
            return None;
        }

        cursor = cone.rows().end;
    }

    (cost.hi.is_finite() && (cursor..p.num_rows()).all(inside)).then_some(cost.hi)
}

// For z = Ax + b in K, the Lagrangian adds yᵀ(z - Ax - b).
// Cone rows contribute -bᵀy. Box rows and columns price their finite
// endpoints. Setting sign to zero removes the objective for a Farkas ray.
fn dual(p: &Problem, y: &[f64], sign: f64) -> Option<f64> {
    if (sign != 0. && !supported(p)) || !valid(y, p.num_rows()) {
        return None;
    }

    let mut bound = sign * p.offset();
    let mut reduced: Vec<_> = p
        .objective()
        .iter()
        .map(|&c| Interval::exact(sign * c))
        .collect();

    let orientation = if sign < 0. { -1. } else { 1. };
    let mut cones = p.cones().iter().peekable();

    for (i, &price) in y.iter().enumerate() {
        let value = orientation * price;

        if let Some(cone) = cones.peek().filter(|c| c.rows().contains(&i)) {
            if i == cone.rows().start
                && !lorentz(
                    y[cone.rows()]
                        .iter()
                        .map(|v| Interval::exact(orientation * v)),
                )
            {
                return None;
            }

            bound = sum(
                bound,
                product(-value, cone.offset()[i - cone.rows().start]).0,
            )
            .0;

            if i + 1 == cone.rows().end {
                cones.next();
            }
        } else {
            bound = sum(bound, Interval::exact(value).minimum(p.row_bounds(), i)?).0;
        }

        let (indices, coefficients) = p.constraints().row(i);

        for (&j, &a) in indices.iter().zip(coefficients) {
            reduced[j as usize].add_product(-value, a);
        }
    }

    for (j, cost) in reduced.into_iter().enumerate() {
        bound = sum(bound, cost.minimum(p.var_bounds(), j)?).0;
    }

    bound.is_finite().then_some(bound)
}
