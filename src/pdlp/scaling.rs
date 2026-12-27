//! Diagonal preconditioning.
//!
//! The solver iterates on a rescaled problem and reports results in the
//! original units. With row scale `r`, column scale `d`, bound scale `β` and
//! objective scale `γ`, the scaled data are
//!
//! ```text
//! A' = diag(r) A diag(d)      c' = γ d∘c
//! row bounds' = β r∘bounds    variable bounds' = β bounds/d
//! x' = β x/d                  y' = γ y/r
//! ```
//!
//! The pipeline follows cuPDLPx: Ruiz equilibration in the infinity norm,
//! one Pock–Chambolle pass with α = 1, then scalar bound and objective
//! normalization.

use crate::problem::{Bounds, SecondOrderCone};
use crate::scalar::Dot;
use crate::sparse::Csr;

const RUIZ_ITERATIONS: usize = 10;
/// Passes of geometric-mean scaling before the Ruiz passes.
const GEOMETRIC_ITERATIONS: usize = 12;

/// The scale factors that map between original and scaled coordinates.
pub(crate) struct Scaling {
    row: Vec<f64>,
    col: Vec<f64>,
    bound: f64,
    objective: f64,
}

impl Scaling {
    /// Equilibrates `matrix` and returns the factors with the scaled matrix.
    ///
    /// `rows` and `objective` only determine the two scalar factors.
    pub(crate) fn new(
        matrix: &Csr<f64>,
        rows: &Bounds,
        objective: &[f64],
        cones: &[SecondOrderCone],
    ) -> (Self, Csr<f64>) {
        Self::from_owned(matrix.clone(), rows, objective, cones)
    }

    /// Reuse the transformed sparse storage when a cone boost already
    /// produced a private matrix.
    pub(super) fn from_owned(
        scaled: Csr<f64>,
        rows: &Bounds,
        objective: &[f64],
        cones: &[SecondOrderCone],
    ) -> (Self, Csr<f64>) {
        Self::from_owned_until(scaled, rows, objective, cones, || false)
            .expect("unconditional scaling completes every pass")
    }

    /// A fallback can start late in a solve. Discard its private matrix if
    /// the deadline passes before equilibration and normalization finish.
    pub(super) fn from_owned_until(
        mut scaled: Csr<f64>,
        rows: &Bounds,
        objective: &[f64],
        cones: &[SecondOrderCone],
        expired: impl Fn() -> bool,
    ) -> Option<(Self, Csr<f64>)> {
        if expired() {
            return None;
        }

        let mut row = vec![1.0; scaled.nrows()];

        let mut col = vec![1.0; scaled.ncols()];
        geometric(&mut scaled, &mut row, &mut col, cones, &expired)?;

        for _ in 0..RUIZ_ITERATIONS {
            if expired() {
                return None;
            }

            let (mut row_max, col_max) = abs_reduce(&scaled, f64::max);
            equalize_cone_rows(&mut row_max, cones);

            if !apply(&mut scaled, &mut row, &mut col, row_max, col_max) {
                break;
            }
        }

        if expired() {
            return None;
        }

        let (mut row_sum, col_sum) = abs_reduce(&scaled, |a, b| a + b);
        equalize_cone_rows(&mut row_sum, cones);
        apply(&mut scaled, &mut row, &mut col, row_sum, col_sum);

        let mut scaling = Self {
            row,
            col,
            bound: 1.0,
            objective: 1.0,
        };
        let lower = scaling.rows(rows.lower().iter().copied());
        let upper = scaling.rows(rows.upper().iter().copied());
        let offsets = cones.iter().flat_map(|cone| {
            scaling.row[cone.rows()]
                .iter()
                .zip(cone.offset())
                .map(|(row, offset)| row * offset)
        });
        let offset_norm = offsets.fold(0.0_f64, f64::hypot);
        let mut magnitude = bound_norm(&lower, &upper).hypot(offset_norm);

        // A remote, inactive side can suppress all dual updates for the
        // rows violated at the origin. In the extreme case normalize by
        // the distance from zero to the box of row activities instead.
        if cones.is_empty() && magnitude > 1e6 {
            let distance = lower
                .iter()
                .zip(&upper)
                .map(|(&l, &u)| 0_f64.clamp(l, u).powi(2))
                .sum::<f64>()
                .sqrt();

            if distance > 0. && magnitude > 1e6 * distance {
                magnitude = distance;
            }
        }
        scaling.bound = 1.0 / (1.0 + magnitude);
        let c_norm = scaling.objective(objective.iter().copied());
        scaling.objective = 1.0 / (1.0 + norm(&c_norm));
        Some((scaling, scaled))
    }

    /// Fixed LP columns contribute a constant. Including their costs can
    /// shrink every movable coordinate's step below working precision.
    pub(super) fn scale_lp_costs(&mut self, costs: &[f64], vars: &Bounds) {
        let squared = costs
            .iter()
            .zip(&self.col)
            .enumerate()
            .filter(|(j, _)| vars.lower()[*j] != vars.upper()[*j])
            .map(|(_, (c, d))| (c * d).powi(2))
            .sum::<f64>();
        self.objective = 1. / (1. + squared.sqrt());
    }

    /// Rebuilds the scaled operator only if an f64 correction is needed.
    pub(super) fn constraints(&self, mut scaled: Csr<f64>) -> Csr<f64> {
        scaled.scale(&self.row, &self.col);
        scaled
    }

    /// Scales the minimization Hessian so its gradient uses the same units as `c'`.
    pub(crate) fn quadratic(&self, matrix: &Csr<f64>, sign: f64) -> Csr<f64> {
        let mut scaled = matrix.clone();
        let rows: Vec<_> = self
            .col
            .iter()
            .map(|col| sign * self.objective * col / self.bound)
            .collect();
        scaled.scale(&rows, &self.col);
        scaled
    }

    /// Scales objective coefficients given in minimization form.
    pub(crate) fn objective(&self, c: impl Iterator<Item = f64>) -> Vec<f64> {
        c.zip(&self.col)
            .map(|(c, d)| self.scaled_cost(c, *d))
            .collect()
    }

    /// Scales row quantities such as row bounds; infinities are preserved.
    pub(crate) fn rows(&self, values: impl Iterator<Item = f64>) -> Vec<f64> {
        self.scaled_rows(values).collect()
    }

    pub(super) fn scaled_rows(
        &self,
        values: impl Iterator<Item = f64>,
    ) -> impl Iterator<Item = f64> {
        values
            .zip(&self.row)
            .map(|(value, r)| self.bound * r * value)
    }

    /// Scales variable quantities such as variable bounds; infinities are
    /// preserved.
    pub(crate) fn vars(&self, values: impl Iterator<Item = f64>) -> Vec<f64> {
        self.scaled_vars(values).collect()
    }

    pub(super) fn scaled_vars(
        &self,
        values: impl Iterator<Item = f64>,
    ) -> impl Iterator<Item = f64> {
        values
            .zip(&self.col)
            .map(|(value, d)| self.bound * value / d)
    }

    /// Scales row multipliers.
    #[cfg(any(test, feature = "direct"))]
    pub(crate) fn duals(&self, values: impl Iterator<Item = f64>) -> Vec<f64> {
        values
            .zip(&self.row)
            .map(|(value, r)| self.scaled_price(value, *r))
            .collect()
    }

    fn scaled_cost(&self, cost: f64, col: f64) -> f64 {
        self.objective * col * cost
    }

    fn scaled_price(&self, price: f64, row: f64) -> f64 {
        self.objective * price / row
    }

    /// Scale the boosted restart vectors in their existing buffers.
    pub(super) fn scale_center(&self, objective: &mut [f64], dual: &mut [f64], shift: &mut [f64]) {
        for (c, d) in objective.iter_mut().zip(&self.col) {
            *c = self.scaled_cost(*c, *d);
        }

        for (y, r) in dual.iter_mut().zip(&self.row) {
            *y = self.scaled_price(*y, *r);
        }

        for (value, r) in shift.iter_mut().zip(&self.row) {
            *value *= self.bound * r;
        }
    }

    /// Maps the products `A'x'` and `A'ᵀy'` with the scaled matrix to `Ax`
    /// and `Aᵀy` for the points that [`Self::to_original`] maps `x'` and
    /// `y'` to, in place.
    pub(super) fn original_products(&self, ax: &mut [f64], aty: &mut [f64]) {
        for (v, r) in ax.iter_mut().zip(&self.row) {
            *v /= self.bound * r;
        }

        for (v, d) in aty.iter_mut().zip(&self.col) {
            *v /= self.objective * d;
        }
    }

    /// Maps scaled primal and dual points back to original units, in place.
    pub(crate) fn to_original(&self, x: &mut [f64], y: &mut [f64]) {
        for (x, d) in x.iter_mut().zip(&self.col) {
            *x *= d / self.bound;
        }

        for (y, r) in y.iter_mut().zip(&self.row) {
            *y *= r / self.objective;
        }
    }
}

fn equalize_cone_rows(magnitudes: &mut [f64], cones: &[SecondOrderCone]) {
    for cone in cones {
        let block = &mut magnitudes[cone.rows()];
        let largest = block.iter().copied().fold(0.0, f64::max);
        block.fill(largest);
    }
}

/// Reduces the absolute values of every row and every column with `combine`.
fn abs_reduce(matrix: &Csr<f64>, combine: impl Fn(f64, f64) -> f64) -> (Vec<f64>, Vec<f64>) {
    let mut rows = vec![0.0; matrix.nrows()];

    let mut cols = vec![0.0; matrix.ncols()];

    for (row, row_acc) in rows.iter_mut().enumerate() {
        let (indices, values) = matrix.row(row);

        for (&col, value) in indices.iter().zip(values) {
            *row_acc = combine(*row_acc, value.abs());
            cols[col as usize] = combine(cols[col as usize], value.abs());
        }
    }
    (rows, cols)
}

// Each update also measures the opposite axis for the next update.
// Keep the two multiplications separate to preserve rounding.
fn geometric(
    matrix: &mut Csr<f64>,
    row: &mut [f64],
    col: &mut [f64],
    cones: &[SecondOrderCone],
    expired: impl Fn() -> bool,
) -> Option<()> {
    let mut rows: Vec<_> = (0..matrix.nrows())
        .map(|i| range_product(matrix.row(i).1.iter().copied()))
        .collect();

    let mut columns = vec![0.; col.len()];

    let mut low = vec![f64::INFINITY; col.len()];

    for _ in 0..GEOMETRIC_ITERATIONS {
        if expired() {
            return None;
        }

        equalize_cone_rows(&mut rows, cones);
        let rows_changed = factors(&mut rows, row);
        low.fill(f64::INFINITY);
        columns.fill(0.0);

        for (i, &scale) in rows.iter().enumerate() {
            let (indices, values) = matrix.row_mut(i);

            for (&j, v) in indices.iter().zip(values) {
                *v *= scale;

                if *v != 0. {
                    let j = j as usize;
                    low[j] = low[j].min(v.abs());
                    columns[j] = f64::max(columns[j], v.abs());
                }
            }
        }

        for (high, &min) in columns.iter_mut().zip(&low) {
            if *high > 0. {
                *high *= min;
            }
        }

        let cols_changed = factors(&mut columns, col);

        if !rows_changed && !cols_changed {
            break;
        }

        for (i, range) in rows.iter_mut().enumerate() {
            let (indices, values) = matrix.row_mut(i);
            *range = range_product(indices.iter().zip(values).map(|(&j, v)| {
                *v *= columns[j as usize];
                *v
            }));
        }
    }

    Some(())
}

fn range_product(values: impl Iterator<Item = f64>) -> f64 {
    let mut min = f64::INFINITY;
    let mut max = 0.0_f64;

    for v in values {
        if v != 0. {
            min = min.min(v.abs());
            max = max.max(v.abs());
        }
    }
    if max > 0. { min * max } else { 0. }
}

// Reuse the magnitude buffer for the next matrix update. Empty
// lines retain unit scale. Check the rounded factors for convergence.
fn factors(magnitudes: &mut [f64], accumulated: &mut [f64]) -> bool {
    for v in magnitudes.iter_mut() {
        *v = if *v > 0. { v.sqrt().recip() } else { 1. };
    }

    if magnitudes.iter().all(|&x| x == 1.) {
        return false;
    }

    for (scale, &factor) in accumulated.iter_mut().zip(magnitudes.iter()) {
        *scale *= factor;
    }
    true
}

fn apply(
    matrix: &mut Csr<f64>,
    row: &mut [f64],
    col: &mut [f64],
    mut row_magnitude: Vec<f64>,
    mut col_magnitude: Vec<f64>,
) -> bool {
    let rows_changed = factors(&mut row_magnitude, row);
    let cols_changed = factors(&mut col_magnitude, col);

    if rows_changed || cols_changed {
        matrix.scale(&row_magnitude, &col_magnitude);
    }
    rows_changed || cols_changed
}

/// Cosine between two cost vectors, undefined if either is zero.
pub(super) fn cosine(previous: &[f64], current: &[f64]) -> Option<f64> {
    let scale = |v: &[f64]| v.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
    let (a, b) = (scale(previous), scale(current));

    if a == 0. || b == 0. {
        return None;
    }

    let (mut xy, mut xx, mut yy) = (Dot::default(), Dot::default(), Dot::default());

    for (&x, &y) in previous.iter().zip(current) {
        let (x, y) = (x / a, y / b);
        xy.accumulate(x, y);
        xx.accumulate(x, x);
        yy.accumulate(y, y);
    }
    Some((xy.value() / (xx.value() * yy.value()).sqrt()).clamp(-1., 1.))
}

pub(crate) fn norm(values: &[f64]) -> f64 {
    let sum = values.iter().map(|v| v * v).sum::<f64>();

    if sum.is_infinite() || (sum == 0. && values.iter().any(|&v| v != 0.)) {
        return values.iter().copied().fold(0., f64::hypot);
    }
    sum.sqrt()
}

/// The inequality `‖A‖₂ ≤ √(‖A‖₁ ‖A‖∞)` bounds the quadratic step size.
pub(super) fn spectral_bound(matrix: &Csr<f64>) -> f64 {
    let (rows, cols) = abs_reduce(matrix, |a, b| a + b);
    let largest = |entries: Vec<f64>| entries.into_iter().fold(0.0, f64::max).sqrt();
    largest(rows) * largest(cols)
}

/// The norm of the finite row bounds, counting an equality row once.
pub(crate) fn bound_norm(lower: &[f64], upper: &[f64]) -> f64 {
    let mut sum = 0.0;

    for (&lo, &hi) in lower.iter().zip(upper) {
        if hi.is_finite() {
            sum += hi * hi;
        }
        if lo.is_finite() && lo != hi {
            sum += lo * lo;
        }
    }

    if sum.is_infinite() {
        return lower
            .iter()
            .zip(upper)
            .fold(0., |mut length: f64, (&lo, &hi)| {
                if hi.is_finite() {
                    length = length.hypot(hi);
                }
                if lo.is_finite() && lo != hi {
                    length = length.hypot(lo);
                }
                length
            });
    }
    sum.sqrt()
}

/// The last scaling pass divides each entry by sqrt(r_i c_j), where r
/// and c are absolute row and column sums. Cauchy-Schwarz gives
/// (Ax)_i² ≤ Σ_j |a_ij| x_j² / c_j for the scaled product. Summing over
/// rows bounds the norm by one, even if power iteration converges slowly.
pub(super) fn scaled_norm(matrix: &Csr<f64>) -> f64 {
    scaled_norm_until(matrix, || false)
}

pub(super) fn scaled_norm_until(matrix: &Csr<f64>, expired: impl Fn() -> bool) -> f64 {
    let passes = if matrix.nnz() >= 500_000 { 64 } else { 5000 };
    power_iteration_until(matrix, passes, expired).unwrap_or(1.0)
}

/// Estimates the largest singular value, returning None on exhaustion.
pub(super) fn power_iteration(matrix: &Csr<f64>, passes: usize) -> Option<f64> {
    power_iteration_until(matrix, passes, || false)
}

pub(super) fn power_iteration_until(
    matrix: &Csr<f64>,
    passes: usize,
    expired: impl Fn() -> bool,
) -> Option<f64> {
    if expired() {
        return None;
    }

    power_iteration_on(matrix, &matrix.transpose(), passes, expired)
}

pub(super) fn power_iteration_on(
    matrix: &Csr<f64>,
    transpose: &Csr<f64>,
    passes: usize,
    expired: impl Fn() -> bool,
) -> Option<f64> {
    const TOLERANCE: f64 = 1e-4;

    // A fixed pseudo-random start in [-1, 1] keeps the estimate deterministic.
    // Mixed signs matter: an all-positive start is orthogonal to the leading
    // singular vector of some flow matrices.
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut v: Vec<f64> = (0..matrix.ncols())
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            #[allow(clippy::cast_precision_loss)]
            let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
            2.0 * unit - 1.0
        })
        .collect();

    let mut av = vec![0.0; matrix.nrows()];

    let mut atav = vec![0.0; matrix.ncols()];

    for _ in 0..passes {
        if expired() {
            return None;
        }

        let v_norm = norm(&v);

        if v_norm == 0.0 {
            return Some(0.0);
        }

        for value in &mut v {
            *value /= v_norm;
        }
        matrix.mul_vec(&v, &mut av);
        transpose.mul_vec(&av, &mut atav);
        let sigma_sq = v.iter().zip(&atav).map(|(v, u)| v * u).sum::<f64>();
        let residual = v
            .iter()
            .zip(&atav)
            .map(|(v, u)| (u - sigma_sq * v).powi(2))
            .sum::<f64>()
            .sqrt();
        v.copy_from_slice(&atav);

        if residual <= TOLERANCE * sigma_sq {
            return Some(sigma_sq.max(0.0).sqrt());
        }
    }

    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cosine_handles_extreme_scales_and_the_default_boundary() {
        let tiny = f64::from_bits(1);
        assert_eq!(cosine(&[4., 3.], &[1., 0.]), Some(0.8));
        assert_eq!(cosine(&[tiny, tiny], &[f64::MAX; 2]), Some(1.));
        assert_eq!(cosine(&[f64::MAX; 2], &[tiny, -tiny]), Some(0.));
        assert_eq!(cosine(&[-tiny], &[tiny]), Some(-1.));
        assert_eq!(cosine(&[0.], &[tiny]), None);
        assert_eq!(cosine(&[tiny], &[0.]), None);
    }

    #[test]
    fn geometric_ranges_follow_the_updated_axis_and_keep_empty_lines() {
        let mut a = Csr::from_triplets(2, 3, [(0, 0, -2.), (0, 2, 8.)]).unwrap();
        let mut r = [1.; 2];
        let mut c = [1.; 3];
        geometric(&mut a, &mut r, &mut c, &[], || false).unwrap();
        assert_eq!(r, [0.25, 1.]);
        assert_eq!(c, [2., 1., 0.5]);
        assert_eq!(a.values(), &[-1., 1.]);
        assert!(!apply(&mut a, &mut r, &mut c, vec![1., 0.], vec![1.; 3]));
    }

    #[test]
    fn fused_scaling_matches_alternating_passes_with_cone_rows() {
        let cones = [SecondOrderCone::new(1, vec![0.; 3]).unwrap()];
        let mut a = Csr::from_triplets(
            4,
            5,
            [
                (0, 0, -0.03),
                (0, 2, 7.),
                (1, 1, 1e4),
                (1, 2, -0.5),
                (2, 2, 0.07),
                (2, 3, 200.),
            ],
        )
        .unwrap();
        let mut expected = a.clone();
        let mut r = [1.; 4];
        let mut c = [1.; 5];
        geometric(&mut a, &mut r, &mut c, &cones, || false).unwrap();

        let mut rows = [1.; 4];
        let mut cols = [1.; 5];

        for _ in 0..GEOMETRIC_ITERATIONS {
            let mut range = (0..4)
                .map(|i| range_product(expected.row(i).1.iter().copied()))
                .collect::<Vec<_>>();
            equalize_cone_rows(&mut range, &cones);
            factors(&mut range, &mut rows);
            expected.scale(&range, &[1.; 5]);

            let transpose = expected.transpose();
            let mut range = (0..5)
                .map(|i| range_product(transpose.row(i).1.iter().copied()))
                .collect::<Vec<_>>();
            factors(&mut range, &mut cols);
            expected.scale(&[1.; 4], &range);
        }

        assert_eq!(a, expected);
        assert_eq!(r, rows);
        assert_eq!(c, cols);
    }

    #[test]
    fn scaling_round_trips_points_and_equilibrates_rows() {
        let a = Csr::from_triplets(
            2,
            3,
            [(0, 0, 100.0), (0, 1, 1.0), (1, 1, 0.01), (1, 2, 4.0)],
        )
        .unwrap();

        let rows = Bounds::equal_to(vec![3.0, 4.0]).unwrap();
        let (scaling, scaled) = Scaling::new(&a, &rows, &[1.0, 2.0, 3.0], &[]);
        let (row_max, col_max) = abs_reduce(&scaled, f64::max);

        for magnitude in row_max.iter().chain(&col_max) {
            assert!((0.2..=2.0).contains(magnitude), "{magnitude} is not near 1");
        }

        let mut x = scaling.vars([1.0, -2.0, 3.0].into_iter());
        let mut costs = [1.0, -2.0, 3.0];
        let mut prices = [0.5, -4.0];
        let objective = scaling.objective(costs.into_iter());
        let mut y = scaling.duals(prices.into_iter());
        let mut shift = [-2., 4.];
        let expected = scaling.rows(shift.into_iter());
        scaling.scale_center(&mut costs, &mut prices, &mut shift);
        assert_eq!(shift.as_slice(), expected.as_slice());
        assert_eq!(costs.as_slice(), objective.as_slice());
        assert_eq!(prices.as_slice(), y.as_slice());

        scaling.to_original(&mut x, &mut y);

        for (got, want) in x.iter().zip([1.0, -2.0, 3.0]) {
            assert!((got - want).abs() < 1e-12);
        }

        for (got, want) in y.iter().zip([0.5, -4.0]) {
            assert!((got - want).abs() < 1e-12);
        }
    }

    #[test]
    fn fallback_passes_can_stop_after_setup_has_started() {
        let a = Csr::from_triplets(2, 2, [(0, 0, 3.0), (1, 1, 4.0)]).unwrap();
        let cones = [SecondOrderCone::new(0, vec![0., 0.]).unwrap()];
        let checks = core::cell::Cell::new(0);
        let expired = || {
            checks.set(checks.get() + 1);
            checks.get() >= 3
        };
        let interrupted =
            Scaling::from_owned_until(a.clone(), &Bounds::free(2), &[1., 0.], &cones, expired);
        assert!(interrupted.is_none());
        checks.set(0);
        assert!(power_iteration_until(&a, 64, expired).is_none());
        assert!((power_iteration(&a, 64).unwrap() - 4.0).abs() < 1e-3);
    }

    #[test]
    fn power_iteration_finds_the_largest_singular_value() {
        // diag(3, 4) padded with a zero column.
        let a = Csr::from_triplets(2, 3, [(0, 0, 3.0), (1, 1, 4.0)]).unwrap();
        assert!((power_iteration(&a, 64).unwrap() - 4.0).abs() < 1e-3);
        let empty = Csr::<f64>::from_triplets(2, 2, []).unwrap();
        assert_eq!(power_iteration(&empty, 64), Some(0.0));
        assert_eq!(power_iteration(&a, 1), None);
    }
}
