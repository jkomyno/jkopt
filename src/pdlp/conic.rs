//! Centered Condat–Vũ steps for a smooth quadratic and affine cone blocks.

pub(super) mod assignment;
#[cfg(feature = "direct")]
pub(super) mod dense;
pub(super) mod ellipsoids;
pub(super) mod epigraph;

use core::ops::Range;

use super::engine::{
    CenterVectors, Centered, DeviceFailure, DualSnapshot, Engine, Movement, Pending, Steps,
    TimedBatch, copy_to_f64, halpern_weight,
};
use super::{Instant, Scaling, Settings};
use crate::scalar::Dot;
use crate::{Csr, Problem, Real, SecondOrderCone};

pub(super) fn exhausted(settings: &Settings, start: Instant, used: u64) -> bool {
    trial_exhausted(settings, start.elapsed(), used, false)
}

// Reserve half the iterations for PDHG. A nearly converged Newton trial
// can use up to three quarters of the wall time.
pub(super) fn trial_exhausted(
    settings: &Settings,
    elapsed: std::time::Duration,
    used: u64,
    finishing: bool,
) -> bool {
    used >= settings.iteration_limit / 2
        || settings.cancelled()
        || settings.time_limit.is_some_and(|limit| {
            let cutoff = if finishing {
                limit - limit / 4
            } else {
                limit / 2
            };
            elapsed >= cutoff
        })
}

/// A slack or multiplier whose `h ± p` falls below this fraction of its norm
/// is too close to the boundary to estimate a boost from.
const BALANCE_FLOOR: f64 = 1e-8;
/// Relative cross product below which a row reads a boost's variables along
/// one of its eigenvectors.
const ALIGNED: f64 = 1e-12;

pub(super) struct ConicEngine<T> {
    matrix: Csr<T>,
    transpose: Csr<T>,
    quadratic: Option<Csr<T>>,
    cones: Vec<Range<usize>>,
    reflection: T,
    center: CenterVectors<Vec<T>>,
    x: Vec<T>,
    y: Vec<T>,
    extrapolated: Vec<T>,
    candidate_x: Vec<T>,
    candidate_y: Vec<T>,
    delta_x: Vec<T>,
    previous_y: DualSnapshot<T>,
    inner: u32,
}

impl<T: Real> ConicEngine<T> {
    pub(super) fn new(
        matrix: Csr<T>,
        quadratic: Option<Csr<T>>,
        cones: &[SecondOrderCone],
    ) -> Self {
        Self::with_transpose(matrix.transpose(), matrix, quadratic, cones)
    }

    pub(super) fn with_transpose(
        transpose: Csr<T>,
        matrix: Csr<T>,
        quadratic: Option<Csr<T>>,
        cones: &[SecondOrderCone],
    ) -> Self {
        let (rows, cols) = (matrix.nrows(), matrix.ncols());
        // The smooth step can have an averagedness constant above 1/2.
        // Anchor the map itself for QP. A pure SOCP still allows reflection.
        let reflection = T::from_f64(if quadratic.is_some() { 1.0 } else { 2.0 });
        Self {
            transpose,
            matrix,
            quadratic,
            cones: cones.iter().map(SecondOrderCone::rows).collect(),
            reflection,
            center: CenterVectors::default(),
            x: vec![T::ZERO; cols],
            y: vec![T::ZERO; rows],
            extrapolated: vec![T::ZERO; cols],
            candidate_x: vec![T::ZERO; cols],
            candidate_y: vec![T::ZERO; rows],
            delta_x: vec![T::ZERO; cols],
            previous_y: DualSnapshot::default(),
            inner: 0,
        }
    }

    fn step(&mut self, steps: Steps, record: bool) -> Movement {
        let weight: T = halpern_weight(self.inner + 1);
        let tau = T::from_f64(steps.primal);
        let sigma = T::from_f64(steps.dual);
        let inverse_sigma = T::from_f64(1.0 / steps.dual);
        let two = T::ONE + T::ONE;

        for (col, &old) in self.x.iter().enumerate() {
            let curvature = self
                .quadratic
                .as_ref()
                .map_or(T::ZERO, |q| q.row_dot(col, &self.x));

            let gradient =
                self.center.objective[col] + curvature - self.transpose.row_dot(col, &self.y);
            let proximal = (old - tau * gradient)
                .max(self.center.var_lower[col])
                .min(self.center.var_upper[col]);
            self.candidate_x[col] = proximal;
            self.delta_x[col] = proximal - old;
            self.extrapolated[col] = two * proximal - old;
        }

        let mut cursor = 0;

        for i in 0..self.cones.len() {
            let block = self.cones[i].clone();
            self.box_rows(cursor..block.start, sigma, inverse_sigma);

            // Keep the head and both tail coordinates of a three-dimensional
            // cone local until projection and recentering are complete.
            if block.len() == 3 {
                let mut values = [T::ZERO; 3];

                for (i, value) in values.iter_mut().enumerate() {
                    let row = block.start + i;
                    let activity =
                        self.matrix.row_dot(row, &self.extrapolated) + self.center.cone_shift[row];
                    *value = self.y[row] + self.center.dual_center[row] - sigma * activity;
                }
                project_cone(&mut values);

                for (i, value) in values.iter().enumerate() {
                    let row = block.start + i;
                    self.candidate_y[row] = *value - self.center.dual_center[row];
                }

                cursor = block.end;
                continue;
            }
            for row in block.clone() {
                let activity =
                    self.matrix.row_dot(row, &self.extrapolated) + self.center.cone_shift[row];
                self.candidate_y[row] =
                    self.y[row] + self.center.dual_center[row] - sigma * activity;
            }
            project_cone(&mut self.candidate_y[block.clone()]);

            for row in block.clone() {
                self.candidate_y[row] -= self.center.dual_center[row];
            }
            cursor = block.end;
        }
        self.box_rows(cursor..self.y.len(), sigma, inverse_sigma);

        let mut movement = Movement {
            primal_sq: 0.0,
            dual_sq: 0.0,
            cross: 0.0,
            auxiliary_sq: 0.0,
            auxiliary_cross: 0.0,
        };

        for (x, &delta) in self.x.iter_mut().zip(&self.delta_x) {
            *x = weight * (*x + self.reflection * delta);

            if record {
                movement.primal_sq += delta.to_f64().powi(2);
            }
        }

        self.previous_y.set(record.then_some(&self.y));

        for (row, (y, &proximal)) in self.y.iter_mut().zip(&self.candidate_y).enumerate() {
            let delta = proximal - *y;
            *y = weight * (*y + self.reflection * delta);

            if record {
                movement.dual_sq += delta.to_f64().powi(2);
                movement.cross += delta.to_f64() * self.matrix.row_dot(row, &self.delta_x).to_f64();
            }
        }
        self.inner += 1;

        movement
    }

    fn box_rows(&mut self, rows: Range<usize>, sigma: T, inverse_sigma: T) {
        for row in rows {
            let old = self.y[row];
            let center = self.center.dual_center[row];
            let activity = self.matrix.row_dot(row, &self.extrapolated);
            let target = activity - (center + old) * inverse_sigma;
            let projected = target
                .max(self.center.row_lower[row])
                .min(self.center.row_upper[row]);

            self.candidate_y[row] = if projected == target {
                -center
            } else {
                old - sigma * (activity - projected)
            };
        }
    }
}

impl<T: Real> Engine for ConicEngine<T> {
    fn recenter(&mut self, problem: &Centered<'_>) {
        self.center.load(problem);
        self.x.fill(T::ZERO);
        self.y.fill(T::ZERO);
        self.previous_y.set(None);
        self.inner = 0;
    }

    fn advance(
        &mut self,
        steps: Steps,
        iterations: u32,
    ) -> Pending<'_, Result<Movement, DeviceFailure>> {
        for _ in 1..iterations {
            self.step(steps, false);
        }
        Box::pin(core::future::ready(Ok(self.step(steps, true))))
    }

    fn advance_until(
        &mut self,
        steps: Steps,
        iterations: u32,
        expired: &dyn Fn() -> bool,
    ) -> Option<TimedBatch> {
        let last = iterations - 1;

        for done in 0..last {
            if expired() {
                return Some(TimedBatch::Stopped(done));
            }

            self.step(steps, false);
        }

        Some(if expired() {
            TimedBatch::Stopped(last)
        } else {
            TimedBatch::Measured(self.step(steps, true))
        })
    }

    #[cfg(feature = "hooks")]
    fn observed_step(&mut self, steps: Steps, record: bool, x: &mut [f64]) -> Option<Movement> {
        let movement = self.step(steps, record);

        copy_to_f64(&self.candidate_x, x);

        Some(movement)
    }

    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) {
        copy_to_f64(&self.candidate_x, x);
        copy_to_f64(&self.candidate_y, y);
    }

    fn read_displacement(&self, dx: &mut [f64], dy: &mut [f64]) -> bool {
        self.previous_y
            .displacement(&self.delta_x, &self.candidate_y, dx, dy)
    }
}

/// A hyperbolic rotation, or boost, of one Lorentz cone block in the plane
/// of its head `h` and one tail coordinate `p`, carried into the two
/// variables that rows `h` and `p` read.
///
/// The boost `B` maps `(h + p, h − p)` to `(eᶿ(h + p), e⁻ᶿ(h − p))` and
/// keeps the other coordinates, so it maps the cone onto itself. The solver
/// iterates on `x = T x'` with `T = M⁻¹B⁻¹M`, where `M` is the 2 × 2 block
/// of rows `h, p` on those variables. Rows `h` and `p` then still read
/// `M x'`, their offsets become `B b`, every other row reads `A T x'`, and
/// the cone multipliers are `y' = B⁻¹y`.
///
/// When `h ± p` differ by orders of magnitude at the solution, as for a
/// rotated cone `2uv ≥ ‖w‖²` with `u` fixed and `v` large, PDHG must resolve
/// two directions whose scales differ by that ratio. Scaling sees only the
/// matrix, where the two look alike, and gives a cone's rows one factor. A
/// boost by the rapidity of the solution evens out the two directions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct LorentzBoost {
    head: usize,
    partner: usize,
    columns: [usize; 2],
    rapidity: f64,
    /// `T`, row-major.
    transform: [[f64; 2]; 2],
}

impl LorentzBoost {
    /// The boost that balances `h + p` against `h − p` for both the slack
    /// `s = A x + b` and the multiplier `y` of `cone`, given over all rows,
    /// pairing the head with the largest tail coordinate of `s`. `readers`
    /// is `Aᵀ`.
    ///
    /// At a complementary pair on the boundary both balances agree. This
    /// takes the mean of their two rapidities. Returns `None` when either
    /// point is too close to the boundary of the half planes `h ± p ≥ 0` to
    /// tell, or when the boost would not only rescale, as `pair_block` checks.
    pub(super) fn balancing(
        problem: &Problem,
        readers: &Csr<f64>,
        cone: &SecondOrderCone,
        activity: &[f64],
        y: &[f64],
    ) -> Option<Self> {
        let rows = cone.rows();
        let slack: Vec<f64> = activity[rows.clone()]
            .iter()
            .zip(cone.offset())
            .map(|(a, b)| a + b)
            .collect();
        let partner =
            (1..slack.len()).max_by(|&i, &j| slack[i].abs().total_cmp(&slack[j].abs()))?;

        let plane = |values: &[f64]| {
            let norm = values.iter().fold(0.0_f64, |a, v| a.hypot(*v));
            let (h, p) = (values[0], values[partner]);
            let floor = BALANCE_FLOOR * norm;
            (h + p > floor && h - p > floor).then_some((h + p) / (h - p))
        };
        let ratio = plane(&y[rows.clone()])? / plane(&slack)?;
        let (head, partner) = (rows.start, rows.start + partner);
        let (columns, block) = pair_block(problem, readers, head, partner)?;
        let rapidity = 0.25 * ratio.ln();
        // B⁻¹ in the original coordinates of the plane.
        let (cosh, sinh) = (rapidity.cosh(), rapidity.sinh());
        let unboost = [[cosh, -sinh], [-sinh, cosh]];
        let determinant = block[0][0] * block[1][1] - block[0][1] * block[1][0];

        if !determinant.is_finite() || determinant == 0. {
            return None;
        }
        let inverse = [
            [block[1][1] / determinant, -block[0][1] / determinant],
            [-block[1][0] / determinant, block[0][0] / determinant],
        ];
        let transform = product(inverse, product(unboost, block));

        transform
            .iter()
            .flatten()
            .all(|v| v.is_finite())
            .then_some(Self {
                head,
                partner,
                columns,
                rapidity,
                transform,
            })
    }

    /// Whether both variables this boost mixes are still free in `problem`.
    pub(super) fn applies(&self, problem: &Problem) -> bool {
        self.columns.iter().all(|&col| mixable(problem, col))
    }

    /// The first row of the cone this boost acts on.
    pub(super) fn head(&self) -> usize {
        self.head
    }

    /// The hyperbolic angle θ.
    pub(super) fn rapidity(&self) -> f64 {
        self.rapidity
    }

    /// Marks this boost's variables in `mixed` unless another boost
    /// already mixes one of them, and returns whether it did.
    pub(super) fn claim(&self, mixed: &mut [bool]) -> bool {
        let free = self.columns.iter().all(|&col| !mixed[col]);

        if free {
            self.columns.iter().for_each(|&col| mixed[col] = true);
        }
        free
    }

    /// How far apart two boosts of one cone are, in rapidity.
    pub(super) fn distance(a: Option<&Self>, b: Option<&Self>) -> f64 {
        let rapidity = |boost: Option<&Self>| boost.map_or(0.0, |b| b.rapidity);

        match (a, b) {
            (Some(a), Some(b)) if a.partner == b.partner => (a.rapidity - b.rapidity).abs(),
            _ => rapidity(a).abs() + rapidity(b).abs(),
        }
    }

    /// Applies `B`, or `B⁻¹`, to a vector over all rows.
    pub(super) fn rows(boosts: &[Self], values: &mut [f64], inverse: bool) {
        for boost in boosts {
            let rapidity = if inverse {
                -boost.rapidity
            } else {
                boost.rapidity
            };

            let (h, p) = (values[boost.head], values[boost.partner]);
            let sum = rapidity.exp() * (h + p);
            let difference = (-rapidity).exp() * (h - p);
            values[boost.head] = 0.5 * (sum + difference);
            values[boost.partner] = 0.5 * (sum - difference);
        }
    }

    /// Applies `T`, or `Tᵀ`, to a vector over all variables.
    pub(super) fn columns(boosts: &[Self], values: &mut [f64], transpose: bool) {
        for boost in boosts {
            let [[a, b], [c, d]] = boost.transform;
            let (b, c) = if transpose { (c, b) } else { (b, c) };
            let [i, j] = boost.columns;
            let (u, v) = (values[i], values[j]);
            values[i] = a * u + b * v;
            values[j] = c * u + d * v;
        }
    }

    /// Optional preconditioning must leave the original solver usable
    /// when a finite input would overflow in the new coordinates.
    pub(super) fn scaled(boosts: &[Self], problem: &Problem) -> Option<(Scaling, Csr<f64>)> {
        if boosts.is_empty() {
            return None;
        }

        let mut objective = problem.objective().to_vec();
        Self::columns(boosts, &mut objective, true);

        if !objective.iter().all(|v| v.is_finite()) {
            return None;
        }

        let cones = Self::cones(boosts, problem.cones())?;
        let matrix = Self::matrix(boosts, problem.constraints())?;
        Some(Scaling::from_owned(
            matrix,
            problem.row_bounds(),
            &objective,
            &cones,
        ))
    }

    /// The constraint matrix `B A T` in the boosted variables.
    pub(super) fn matrix(boosts: &[Self], matrix: &Csr<f64>) -> Option<Csr<f64>> {
        if boosts.is_empty() {
            return Some(matrix.clone());
        }

        // Each column of a pair maps to its new value in both columns.
        let mut mixed = vec![None; matrix.ncols()];

        let mut kept = vec![false; matrix.nrows()];

        for boost in boosts {
            let [[a, b], [c, d]] = boost.transform;
            let [i, j] = boost.columns;
            mixed[i] = Some([(i, a), (j, b)]);
            mixed[j] = Some([(i, c), (j, d)]);
            kept[boost.head] = true;
            kept[boost.partner] = true;
        }

        let entries = (0..matrix.nrows()).flat_map(|row| {
            let (indices, values) = matrix.row(row);
            let (mixed, keep) = (&mixed, kept[row]);
            indices.iter().zip(values).flat_map(move |(&col, &value)| {
                let col = col as usize;
                let targets = match mixed[col] {
                    Some(targets) if !keep => targets,
                    _ => [(col, 1.0), (col, 0.0)],
                };
                targets
                    .into_iter()
                    .filter(|&(_, weight)| weight != 0.0)
                    .map(move |(target, weight)| (row, target, weight * value))
            })
        });

        let result = Csr::from_triplets(matrix.nrows(), matrix.ncols(), entries).ok()?;

        result
            .values()
            .iter()
            .all(|v| v.is_finite())
            .then_some(result)
    }

    /// The cones with their offsets `B b`.
    fn cones(boosts: &[Self], cones: &[SecondOrderCone]) -> Option<Vec<SecondOrderCone>> {
        let end = cones.last().map_or(0, |cone| cone.rows().end);
        let mut offsets = vec![0.0; end];

        for cone in cones {
            offsets[cone.rows()].copy_from_slice(cone.offset());
        }
        Self::rows(boosts, &mut offsets, false);

        cones
            .iter()
            .map(|cone| SecondOrderCone::new(cone.rows().start, offsets[cone.rows()].to_vec()).ok())
            .collect()
    }
}

/// The two variables that rows `head` and `partner` read and the 2 × 2
/// block `M` of those rows on them, when the boost only rescales the rest
/// of the problem.
///
/// Both variables must be free and without quadratic terms, and every other
/// row and the objective must read them through `h + p` or `h − p` alone,
/// which the boost multiplies by `e∓ᶿ`. A row that reads both would have
/// them `e²ᶿ` apart in scale after the boost, which a diagonal scaling
/// cannot undo. `readers` is `Aᵀ`.
fn pair_block(
    problem: &Problem,
    readers: &Csr<f64>,
    head: usize,
    partner: usize,
) -> Option<([usize; 2], [[f64; 2]; 2])> {
    let a = problem.constraints();
    let mut columns: Vec<usize> = a
        .row(head)
        .0
        .iter()
        .chain(a.row(partner).0)
        .map(|&col| col as usize)
        .collect();
    columns.sort_unstable();
    columns.dedup();
    let &[i, j] = columns.as_slice() else {
        return None;
    };

    if !mixable(problem, i) || !mixable(problem, j) {
        return None;
    }

    let entry = |row: usize, col: usize| {
        let (indices, values) = a.row(row);
        indices
            .iter()
            .zip(values)
            .filter(|&(&c, _)| c as usize == col)
            .map(|(_, v)| v)
            .sum::<f64>()
    };
    let block = [
        [entry(head, i), entry(head, j)],
        [entry(partner, i), entry(partner, j)],
    ];

    // How a row reads the pair when it reads `h + p` or `h − p` alone.
    let along = [1.0, -1.0].map(|sign| {
        [
            block[0][0] + sign * block[1][0],
            block[0][1] + sign * block[1][1],
        ]
    });

    let aligned = |read: [f64; 2]| {
        along.iter().any(|v| {
            let cross = read[0] * v[1] - read[1] * v[0];
            cross.abs() <= ALIGNED * read[0].hypot(read[1]) * v[0].hypot(v[1])
        })
    };

    let mut reads: Vec<(u32, [f64; 2])> = [i, j]
        .into_iter()
        .enumerate()
        .flat_map(|(side, col)| {
            let (rows, values) = readers.row(col);
            rows.iter().zip(values).map(move |(&row, &value)| {
                let mut read = [0.0; 2];
                read[side] = value;
                (row, read)
            })
        })
        .collect();
    reads.sort_unstable_by_key(|&(row, _)| row);
    let objective = problem.objective();
    let rows_aligned = reads
        .chunk_by(|a, b| a.0 == b.0)
        .filter(|chunk| ![head, partner].contains(&(chunk[0].0 as usize)))
        .all(|chunk| {
            aligned([
                chunk.iter().map(|r| r.1[0]).sum(),
                chunk.iter().map(|r| r.1[1]).sum(),
            ])
        });

    (rows_aligned && aligned([objective[i], objective[j]])).then_some(([i, j], block))
}

/// Whether variable `col` is free and has no quadratic terms, so a boost
/// can mix it with another.
fn mixable(problem: &Problem, col: usize) -> bool {
    let vars = problem.var_bounds();
    let free = vars.lower()[col] == f64::NEG_INFINITY && vars.upper()[col] == f64::INFINITY;

    free && problem.quadratic().is_none_or(|q| q.row(col).0.is_empty())
}

fn product(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> [[f64; 2]; 2] {
    core::array::from_fn(|i| core::array::from_fn(|j| a[i][0] * b[0][j] + a[i][1] * b[1][j]))
}

pub(super) fn cone_norm(values: impl Iterator<Item = f64> + Clone) -> f64 {
    // Use one square root at ordinary magnitudes. Recompute with scaled
    // hypot if squaring overflows or loses the tail to underflow.
    let squared = values.clone().map(|x| x * x).sum::<f64>();

    if squared.is_normal() {
        squared.sqrt()
    } else {
        values.filter(|&x| x != 0.0).fold(0.0_f64, f64::hypot)
    }
}

// Accumulating a long tail can lose more than a handful of ulps, even
// when each product is exact. Use the cheap norm only away from a face.
fn near_boundary(head: f64, tail: f64, length: usize) -> bool {
    head > 0. && (tail - head).abs() <= (8. + length as f64) * f64::EPSILON * head
}

fn scalar(value: f64) -> Dot {
    Dot {
        sum: value,
        error: 0.,
    }
}

// Rationalize norm - head near equality. Use a power of two that
// preserves small tail entries while keeping all squares finite.
fn boundary_difference(head: Dot, tail: f64, values: impl Iterator<Item = Dot>) -> f64 {
    let exponent = head.value().max(f64::MIN_POSITIVE).to_bits() >> 52;
    // Keep h below 2^510 so h² and the sum of squares have headroom.
    // Tiny heads are scaled up to the binade of one.
    let shift = if exponent < 1023 {
        exponent
    } else {
        (exponent - 509).max(1023)
    };

    let unit = f64::from_bits(shift << 52);
    let mut difference = Dot::default();

    let mut square = |sign: f64, x: Dot| {
        // Keep the low part of an affine coordinate even when adding it
        // to the high part rounds back to the same floating-point value.
        let high = x.value();
        let rounded = high - x.sum;
        let low = (x.sum - (high - rounded)) + (x.error - rounded);
        let v = high / unit;
        difference.accumulate(sign * v, v);

        if low != 0. {
            let w = low / unit;
            difference.accumulate(2. * sign * v, w);
            difference.accumulate(sign * w, w);
        }
    };
    square(-1., head);

    for v in values {
        square(1., v);
    }

    let divisor = tail / unit + head.value() / unit;

    if unit > 1. {
        difference.value() / (divisor / unit)
    } else {
        (difference.value() / divisor) * unit
    }
}

pub(super) fn cone_distance(values: impl ExactSizeIterator<Item = f64> + Clone) -> f64 {
    affine_distance(values.map(scalar))
}

pub(super) fn affine_distance(mut values: impl ExactSizeIterator<Item = Dot> + Clone) -> f64 {
    let first = values.next().expect("cone dimension validated");
    let head = first.value();
    let tail = cone_norm(values.clone().map(Dot::value));

    if !head.is_finite() {
        f64::NAN
    } else if !tail.is_finite() {
        if !values.clone().all(|v| v.value().is_finite()) {
            return f64::NAN;
        }

        // The norm may overflow even when the distance fits.
        let unit = f64::from_bits(2046_u64 << 52);
        let scaled = cone_norm(values.map(|v| v.value() / unit));
        (scaled - head / unit) * core::f64::consts::FRAC_1_SQRT_2 * unit
    } else if near_boundary(head, tail, values.len()) {
        boundary_difference(first, tail, values).max(0.) * core::f64::consts::FRAC_1_SQRT_2
    } else if tail <= head {
        0.
    } else if tail <= -head {
        head.hypot(tail)
    } else {
        let scale = core::f64::consts::FRAC_1_SQRT_2;
        let gap = tail - head;

        if gap.is_finite() {
            gap * scale
        } else {
            tail * scale - head * scale
        }
    }
}

#[inline]
fn project_cone<T: Real>(values: &mut [T]) {
    let (head, tail) = values.split_first_mut().expect("cone dimension validated");
    let mut t = head.to_f64();
    let mut norm = cone_norm(tail.iter().map(|x| x.to_f64()));
    let mut unit = 1.;

    if !t.is_finite() || !norm.is_finite() {
        if !t.is_finite() || tail.iter().any(|v| !v.to_f64().is_finite()) {
            *head = T::from_f64(f64::NAN);
            return;
        }

        unit = f64::from_bits(2046_u64 << 52);
        norm = cone_norm(tail.iter().map(|v| v.to_f64() / unit));
        t /= unit;
    }

    // A long sum can round either way. Near the positive face the
    // rounded norm can lie inside the cone, and near the negative face
    // even an apparent zero projection can have a nonzero head.
    let new_head = if near_boundary(t.abs(), norm, tail.len()) {
        let delta = boundary_difference(
            scalar(t.abs()),
            norm,
            tail.iter().map(|v| scalar(v.to_f64() / unit)),
        )
        .max(0.);

        if t > 0. && delta == 0. {
            return;
        }
        norm = t.abs() + delta;
        t.max(0.) + 0.5 * delta
    } else if norm <= t {
        return;
    } else if norm <= -t {
        0.
    } else {
        norm.midpoint(t)
    };
    *head = T::from_f64(new_head * unit);

    // A small factor may underflow in the working precision even
    // when the projected components are representable.
    if new_head == 0. {
        tail.fill(T::ZERO);
        return;
    }
    let factor = new_head / norm;

    for value in tail {
        let v = value.to_f64();
        *value = T::from_f64(if !factor.is_normal() {
            (v / norm) * new_head
        } else {
            v * factor
        });
    }
}

#[cfg(test)]
mod tests {
    use super::super::engine::block_on;
    use super::super::engine::testing::Random;
    use super::*;

    #[test]
    fn an_interrupted_batch_retains_exactly_the_completed_cone_steps() {
        let matrix = Csr::from_triplets(3, 1, [(1, 0, 1.)]).unwrap();
        let cones = [SecondOrderCone::new(0, vec![1., 0., 0.]).unwrap()];
        let make = || {
            let mut engine = ConicEngine::<f64>::new(matrix.clone(), None, &cones);
            engine.recenter(&Centered {
                objective: &[-1.],
                row_lower: &[f64::NEG_INFINITY; 3],
                row_upper: &[f64::INFINITY; 3],
                var_lower: &[f64::NEG_INFINITY],
                var_upper: &[f64::INFINITY],
                dual_center: &[0.; 3],
                cone_shift: &[1., 0., 0.],
            });
            engine
        };

        let steps = Steps {
            primal: 0.4,
            dual: 0.5,
            auxiliary: 0.,
        };

        for cutoff in [0, 1, 3, 7, 8] {
            let mut timed = make();
            let polls = core::cell::Cell::new(0);
            let expired = || {
                let completed = polls.get();
                polls.set(completed + 1);
                completed == cutoff
            };
            let result = timed.advance_until(steps, 8, &expired).unwrap();
            let mut ordinary = make();
            let mut dx = [0.];
            let mut dy = [0.; 3];

            match result {
                TimedBatch::Stopped(done) => {
                    assert!(cutoff < 8);
                    assert_eq!(done, cutoff);
                    assert!(!timed.read_displacement(&mut dx, &mut dy));

                    if done > 0 {
                        block_on(ordinary.advance(steps, done)).unwrap();
                    }
                }
                TimedBatch::Measured(movement) => {
                    assert_eq!(cutoff, 8);
                    assert!(timed.read_displacement(&mut dx, &mut dy));
                    let measured = block_on(ordinary.advance(steps, 8)).unwrap();
                    assert_eq!(movement.primal_sq, measured.primal_sq);
                    assert_eq!(movement.dual_sq, measured.dual_sq);
                    assert_eq!(movement.cross, measured.cross);
                }
            }

            assert_eq!(timed.candidate_x, ordinary.candidate_x);
            assert_eq!(timed.candidate_y, ordinary.candidate_y);
        }
    }

    #[test]
    fn conic_displacement_precedes_reflection_and_anchoring() {
        // The linear row rounds to one only in single precision.
        const LOWER: f64 = 1.0 + f32::EPSILON as f64 / 4.0;

        fn check<T: Real>(box_delta: f64) {
            let matrix = Csr::from_triplets(4, 1, []).unwrap();
            let quadratic = Csr::from_triplets(1, 1, [(0, 0, 2.0)]).unwrap();
            let cones = [SecondOrderCone::new(1, vec![-2.0, 1.0, 0.0]).unwrap()];
            let problem = Centered {
                objective: &[4.0],
                row_lower: &[LOWER, 0.0, 0.0, 0.0],
                row_upper: &[f64::INFINITY; 4],
                var_lower: &[f64::NEG_INFINITY],
                var_upper: &[f64::INFINITY],
                dual_center: &[1.0, 4.0, 1.0, 0.0],
                cone_shift: &[0.0, -2.0, 1.0, 0.0],
            };

            let steps = Steps {
                primal: 0.25,
                dual: 1.0,
                auxiliary: 0.0,
            };

            // The first step leaves x at −1 with reflection or −1/2
            // with smooth curvature. The cone price stays interior.
            for (q, expected) in [(None, -1.0), (Some(&quadratic), -0.75)] {
                let mut engine = ConicEngine::<T>::new(matrix.clone(), q.map(Csr::cast), &cones);
                let (mut dx, mut dy) = ([0.0], [0.0; 4]);

                engine.recenter(&problem);
                let movement = block_on(engine.advance(steps, 2)).unwrap();
                assert!(engine.read_displacement(&mut dx, &mut dy));
                assert_eq!(dx, [expected]);
                assert_eq!(dy, [box_delta, 2.0, -1.0, 0.0]);
                assert_eq!(movement.primal_sq, dx[0].powi(2));
                assert_eq!(movement.dual_sq, dy.iter().map(|d| d * d).sum::<f64>());
                engine.step(steps, false);
                assert!(!engine.read_displacement(&mut dx, &mut dy));
                block_on(engine.advance(steps, 1)).unwrap();
                assert!(engine.read_displacement(&mut dx, &mut dy));
                engine.recenter(&problem);
                assert!(!engine.read_displacement(&mut dx, &mut dy));
            }
        }

        check::<f32>(1.0);
        check::<f64>(LOWER);
    }

    #[test]
    fn long_tail_energy_survives_rounding_on_both_faces() {
        let base = 2f64.powi(53);
        let mut v = vec![2f64.powi(26); 4098];
        v[0] = base + 512.;
        v[1] = base;
        let miss = cone_distance(v.iter().copied());
        assert!(
            (miss - 512. * core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-9,
            "distance={miss}"
        );
        let mut projected = v.clone();
        project_cone(&mut projected);
        assert_eq!(projected[0], base + 768.);
        assert_eq!(projected[1], base - 256.);
        v[0] = -v[0];
        project_cone(&mut v);
        assert!((v[0] - 256.).abs() < 1e-9, "head={}", v[0]);
    }

    #[test]
    fn distance_remains_finite_when_the_unscaled_difference_overflows() {
        let miss = cone_distance([-1e308, 1.25e308].into_iter());
        assert!(
            (miss / 1e308 - 2.25 * core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-14,
            "distance={miss}"
        );
    }

    #[test]
    fn narrow_projection_retains_tail_when_factor_underflows() {
        let mut tiny = [f64::from_bits(1), f64::from_bits(5)];
        project_cone(&mut tiny);
        assert_eq!(tiny, [f64::from_bits(3); 2]);

        let s = 2f32.powi(120);
        let mut point = [-s, s, 1.];
        project_cone(&mut point);
        assert_eq!(point, [2f32.powi(-122), 2f32.powi(-122), 0.]);
    }

    #[test]
    fn reject_overflow_in_optional_cone_transforms() {
        let boosts = [LorentzBoost {
            head: 0,
            partner: 1,
            columns: [0, 1],
            rapidity: 2.,
            transform: [[2., 1.], [1., 2.]],
        }];

        let cone = SecondOrderCone::new(0, vec![f64::MAX, 0.]).unwrap();
        assert!(LorentzBoost::cones(&boosts, &[cone]).is_none());
        let matrix = Csr::from_triplets(3, 2, [(2, 0, f64::MAX)]).unwrap();
        assert!(LorentzBoost::matrix(&boosts, &matrix).is_none());
    }

    #[test]
    fn projection_handles_extreme_tail_magnitudes() {
        for scale in [1e-250, 1., 1e250] {
            let mut point = [0., 3. * scale, 4. * scale];
            project_cone(&mut point);

            for (value, expected) in point.into_iter().zip([2.5, 1.5, 2.]) {
                assert!((value / scale - expected).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn projection_keeps_small_positive_heads_and_scales_overflowing_norms() {
        for scale in [1e-200, 1., 1e200] {
            let mut x = [-scale, scale, scale * 1e-8];
            project_cone(&mut x);
            assert!((x[0] / scale - 2.5e-17).abs() < 2e-32);
            assert!((x[1] / scale - 2.5e-17).abs() < 2e-32);
        }

        let mut x = [0., f64::MAX, f64::MAX];
        project_cone(&mut x);
        assert!((x[0] / f64::MAX - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15);
        assert_eq!(x[1], 0.5 * f64::MAX);
        let d = cone_distance([f64::MAX, f64::MAX, f64::MAX].into_iter());
        assert!((d / f64::MAX - (1. - core::f64::consts::FRAC_1_SQRT_2)).abs() < 1e-15);
    }

    #[test]
    fn lorentz_projection_is_firmly_nonexpansive() {
        let mut random = Random(117);

        for _ in 0..100 {
            let a: [f64; 4] = core::array::from_fn(|_| random.symmetric());
            let b: [f64; 4] = core::array::from_fn(|_| random.symmetric());
            let (mut pa, mut pb) = (a, b);
            project_cone(&mut pa);
            project_cone(&mut pb);
            assert!(cone_distance(pa.into_iter()) < 1e-14);
            assert!(cone_distance(pb.into_iter()) < 1e-14);
            let mut distance = 0.0;
            let mut projected_plus_remainder = 0.0;

            for i in 0..a.len() {
                let input = a[i] - b[i];
                let projected = pa[i] - pb[i];
                distance += input.powi(2);
                projected_plus_remainder += projected.powi(2) + (input - projected).powi(2);
            }
            assert!(projected_plus_remainder <= distance + 1e-14);
        }
    }

    #[test]
    fn consecutive_box_rows_between_cones_use_their_own_limits() {
        let a = Csr::from_triplets(9, 1, []).unwrap();
        let cones = [
            SecondOrderCone::new(0, vec![0.; 3]).unwrap(),
            SecondOrderCone::new(6, vec![0.; 3]).unwrap(),
        ];
        let mut engine = ConicEngine::<f32>::new(a, None, &cones);
        engine.recenter(&Centered {
            objective: &[0.],
            row_lower: &[0., 0., 0., 2., -3., -1., 0., 0., 0.],
            row_upper: &[0., 0., 0., 5., -2., 4., 0., 0., 0.],
            var_lower: &[0.],
            var_upper: &[1.],
            dual_center: &[0., 0., 0., 0., 0., 0.5, 0., 0., 0.],
            cone_shift: &[0.; 9],
        });
        engine.step(
            Steps {
                primal: 1.,
                dual: 1.,
                auxiliary: 0.,
            },
            true,
        );
        assert_eq!(engine.candidate_y, [0., 0., 0., 2., -2., -0.5, 0., 0., 0.]);
    }

    #[test]
    fn short_and_long_cones_recenter_between_box_rows() {
        let a = Csr::from_triplets(9, 1, [(1, 0, 1.), (4, 0, 1.)]).unwrap();
        let cones = [
            SecondOrderCone::new(1, vec![0.; 3]).unwrap(),
            SecondOrderCone::new(4, vec![0.; 4]).unwrap(),
        ];
        let mut engine = ConicEngine::<f64>::new(a, None, &cones);
        engine.recenter(&Centered {
            objective: &[-1.],
            row_lower: &[0.; 9],
            row_upper: &[0.; 9],
            var_lower: &[0.],
            var_upper: &[1.],
            dual_center: &[1.; 9],
            cone_shift: &[0., -1., -2., -3., -1., -2., -3., 1., 0.],
        });
        engine.step(
            Steps {
                primal: 1.,
                dual: 1.,
                auxiliary: 0.0,
            },
            true,
        );
        // Both translated vectors have head 0 and tail norm 5.
        assert_eq!(
            engine.candidate_y,
            [0., 1.5, 0.5, 1., 1.5, 0.5, 1., -1., 0.]
        );
    }

    #[test]
    fn quadratic_step_is_averaged_in_the_pdhg_metric() {
        let matrix = Csr::from_triplets(2, 2, [(0, 0, 1.0), (1, 1, 1.0)]).unwrap();
        let hessian =
            Csr::from_triplets(2, 2, [(0, 0, 2.0), (0, 1, 0.5), (1, 0, 0.5), (1, 1, 1.0)]).unwrap();

        let steps = Steps {
            primal: 0.2,
            dual: 0.8,
            auxiliary: 0.0,
        };

        let a = matrix.values().as_ptr();
        let q = hessian.values().as_ptr();
        let transpose = matrix.transpose();
        let at = transpose.values().as_ptr();
        let mut engine = ConicEngine::<f64>::with_transpose(transpose, matrix, Some(hessian), &[]);
        assert_eq!(engine.transpose.values().as_ptr(), at);
        assert_eq!(engine.matrix.values().as_ptr(), a);
        assert_eq!(engine.quadratic.as_ref().unwrap().values().as_ptr(), q);
        engine.recenter(&Centered {
            objective: &[0.0; 2],
            row_lower: &[-1.0; 2],
            row_upper: &[1.0; 2],
            var_lower: &[-1.5; 2],
            var_upper: &[1.5; 2],
            dual_center: &[0.0; 2],
            cone_shift: &[],
        });
        let mut apply = |p: [f64; 4]| {
            engine.x.copy_from_slice(&p[..2]);
            engine.y.copy_from_slice(&p[2..]);
            engine.step(steps, false);
            [
                engine.candidate_x[0],
                engine.candidate_x[1],
                engine.candidate_y[0],
                engine.candidate_y[1],
            ]
        };

        let norm_sq = |[x0, x1, y0, y1]: [f64; 4]| {
            (x0 * x0 + x1 * x1) / steps.primal
                + (y0 * y0 + y1 * y1) / steps.dual
                + 2.0 * (x0 * y0 + x1 * y1)
        };

        let mut random = Random(74);

        for _ in 0..100 {
            let a = core::array::from_fn(|_| 4.0 * random.symmetric());
            let b = core::array::from_fn(|_| 4.0 * random.symmetric());
            let (ta, tb) = (apply(a), apply(b));
            let original: [f64; 4] = core::array::from_fn(|i| a[i] - b[i]);
            let mapped: [f64; 4] = core::array::from_fn(|i| ta[i] - tb[i]);
            let remainder = core::array::from_fn(|i| original[i] - mapped[i]);
            // At these steps, 0.8 is above the averagedness constant. Its
            // defining coefficient on the remainder is (1 - 0.8) / 0.8.
            assert!(norm_sq(mapped) + 0.25 * norm_sq(remainder) <= norm_sq(original) + 1e-12);
        }
    }
}
