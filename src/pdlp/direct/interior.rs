//! Mehrotra predictor-corrector steps for min ½xᵀQx + cᵀx with Ax ≥ b.

use faer::sparse::SparseColMat;

mod normal;
mod schur;
mod separator;
pub(super) mod sparse;

use super::{Factorization, SymmetricOrdering, Upper};
use crate::pdlp::Scaling;
use crate::{Csr, Problem};
use normal::Normal;

pub(in crate::pdlp) const COLD_MARGIN: f64 = 0.1;

pub(in crate::pdlp) enum Mode<'a> {
    PhaseOne,
    Polish(&'a Scaling),
}

pub(in crate::pdlp) struct Inequalities {
    pub(in crate::pdlp) matrix: Csr<f64>,
    pub(in crate::pdlp) bounds: Vec<f64>,
    pub(in crate::pdlp) hessian: Option<Csr<f64>>,
    prices: Vec<(usize, f64)>,
    fixed: Vec<bool>,
    phase_one: bool,
}

/// Accumulate one row of Aᵀy and return the corresponding entry of Ax.
/// Variable bounds contribute just one term to each product.
#[inline(always)]
fn products(matrix: &Csr<f64>, i: usize, x: &[f64], price: f64, target: &mut [f64]) -> f64 {
    let (indices, values) = matrix.row(i);

    if let ([col], [a]) = (indices, values) {
        let j = *col as usize;
        target[j] += a * price;
        // Preserve the dot product's initial positive zero.
        return 0.0 + a * x[j];
    }

    let mut activity = 0.0;

    for (&col, &a) in indices.iter().zip(values) {
        let j = col as usize;
        target[j] += a * price;
        activity += a * x[j];
    }
    activity
}

fn reserved<T>(capacity: usize) -> Option<Vec<T>> {
    let mut values = Vec::new();
    values.try_reserve_exact(capacity).ok()?;
    Some(values)
}

fn storage_size(problem: &Problem, phase_one: bool, limit: usize) -> Option<(usize, usize)> {
    let m = problem.num_rows();
    let (rows, vars) = (problem.row_bounds(), problem.var_bounds());
    let lower = rows.lower().iter().chain(vars.lower());
    let upper = rows.upper().iter().chain(vars.upper());
    let side_count = |lo: f64, hi: f64| {
        usize::from(lo.is_finite()) + usize::from(hi.is_finite() && (phase_one || hi != lo))
    };

    let mut count = 0;
    let mut capacity = 0;
    let starts = problem.constraints().row_ptr();

    // Reserve once for both sides, bound rows and the Phase I column.
    // Explicit zeros may leave unused slots, but no row needs to grow.
    for (i, (&lo, &hi)) in lower.zip(upper).enumerate() {
        let sides = side_count(lo, hi);

        let width = if i < m {
            (starts[i + 1] - starts[i]) as usize
        } else {
            1
        };

        count += sides;
        capacity += sides * (width + usize::from(phase_one));
    }

    // A stored zero never contributes a coefficient. Only scan
    // values when the structural estimate would overflow the offsets.
    if capacity > limit {
        for (i, (&lo, &hi)) in rows.lower().iter().zip(rows.upper()).enumerate() {
            let sides = side_count(lo, hi);

            let zeros = problem
                .constraints()
                .row(i)
                .1
                .iter()
                .filter(|&&v| v == 0.)
                .count();

            capacity = capacity.checked_sub(sides * zeros)?;
        }

        (capacity <= limit).then_some(())?;
    }

    (count <= limit).then_some((count, capacity))
}

impl Inequalities {
    pub(in crate::pdlp) fn new(problem: &Problem, mode: Mode<'_>) -> Option<Self> {
        let (n, m) = (problem.num_vars(), problem.num_rows());
        let (rows, vars) = (problem.row_bounds(), problem.var_bounds());
        let scales = match mode {
            Mode::PhaseOne => None,
            Mode::Polish(scaling) => Some((
                scaling.rows(std::iter::repeat(1.0)),
                scaling.vars(std::iter::repeat(1.0)),
            )),
        };

        // Each side preserves the sorted source columns. The optional
        // Phase I variable always comes last, so no triplet sort is needed.
        let lower = rows.lower().iter().chain(vars.lower());
        let upper = rows.upper().iter().chain(vars.upper());
        let (count, capacity) = storage_size(problem, scales.is_none(), u32::MAX as usize)?;
        let mut offsets = reserved(count.checked_add(1)?)?;
        offsets.push(0);

        let mut columns = reserved(capacity)?;
        let mut coefficients = reserved(capacity)?;
        let mut bounds = reserved(count)?;
        let mut prices = reserved(count)?;
        let mut fixed = reserved(count)?;

        for (i, (&lo, &hi)) in lower.zip(upper).enumerate() {
            for (side, bound) in [(1.0, lo), (-1.0, hi)] {
                if !bound.is_finite() {
                    continue;
                }

                // A fixed row has a free multiplier. In Phase I the shared
                // violation variable turns it into two distinct inequalities.
                let equality = scales.is_some() && lo == hi;

                if equality && side < 0.0 {
                    continue;
                }
                fixed.push(equality);

                let mut push = |col, value| {
                    if value != 0. {
                        columns.push(col);
                        coefficients.push(value);
                    }
                };

                let mut scale = side;

                if i < m {
                    let (indices, values) = problem.constraints().row(i);

                    if let Some((row_scale, var_scale)) = &scales {
                        scale *= row_scale[i];

                        for (&col, &a) in indices.iter().zip(values) {
                            push(col, a * scale / var_scale[col as usize]);
                        }
                    } else {
                        let largest = values.iter().map(|a| a.abs()).fold(1e-8, f64::max);
                        scale /= largest.max(0.01 * bound.abs());

                        for (&col, &a) in indices.iter().zip(values) {
                            push(col, a * scale);
                        }
                    }
                } else {
                    push((i - m) as u32, side);

                    if let Some((_, var_scale)) = &scales {
                        scale *= var_scale[i - m];
                    }
                }

                if scales.is_none() {
                    push(n as u32, 1.0);
                }

                offsets.push(u32::try_from(columns.len()).ok()?);
                bounds.push(scale * bound);
                prices.push((i, if scales.is_some() { side } else { scale }));
            }
        }

        debug_assert_eq!(count, bounds.len());
        if scales.is_none() {
            let norm = bounds.iter().map(|b| b.abs()).fold(1.0, f64::max);

            for b in &mut bounds {
                *b /= norm;
            }
        }
        let matrix = Csr::from_raw_parts(
            bounds.len(),
            n + usize::from(scales.is_none()),
            offsets,
            columns,
            coefficients,
        )
        .ok()?;
        Some(Self {
            matrix,
            bounds,
            prices,
            fixed,
            hessian: None,
            phase_one: scales.is_none(),
        })
    }

    /// Yields the original row or variable index and whether its lower
    /// bound is active. Scaled inactive inequalities have small prices.
    pub(in crate::pdlp) fn active<'a>(
        &'a self,
        it: &'a Iterate,
    ) -> impl Iterator<Item = (usize, bool)> + 'a {
        self.prices
            .iter()
            .enumerate()
            .filter_map(move |(i, &(j, side))| {
                (self.fixed[i] || it.slack[i] < it.y[i]).then_some((j, side > 0.0))
            })
    }

    pub(in crate::pdlp) fn multipliers(&self, y: &[f64], rows: usize) -> Vec<f64> {
        let mut result = vec![0.0; rows];
        self.add_multipliers(y, &mut result);
        result
    }

    pub(in crate::pdlp) fn add_multipliers(&self, y: &[f64], result: &mut [f64]) {
        for (&(row, scale), &value) in self.prices.iter().zip(y) {
            if row >= result.len() {
                break;
            }
            result[row] += scale * value;
        }
    }

    pub(in crate::pdlp) fn warm_start(&self, x: Vec<f64>, prices: &[f64], floor: f64) -> Iterate {
        // For a zero primal start with partial, large curvature,
        // bias the initial margins toward prices. This reduces the
        // slack/price ratio for sides at both floors. Other sides may
        // start with larger complementarity. Use the same full symmetric
        // entry count as for_trial and the peak range from qp_start.
        let skew = !self.phase_one
            && floor == COLD_MARGIN
            && self.hessian.as_ref().is_some_and(|q| {
                q.nrows() <= 4096
                    && q.nnz() >= q.nrows().div_ceil(2)
                    && q.nnz() < q.nrows()
                    && (100.0..1e3).contains(&q.values().iter().map(|v| v.abs()).fold(0., f64::max))
            })
            && x.iter().all(|&v| v == 0.);

        let (slack_floor, price_floor) = if skew { (0.05, 0.15) } else { (floor, floor) };

        self.start_with_margins(x, prices, slack_floor, price_floor)
    }

    pub(in crate::pdlp) fn start_with_margins(
        &self,
        x: Vec<f64>,
        prices: &[f64],
        slack_floor: f64,
        price_floor: f64,
    ) -> Iterate {
        // Start each inequality strictly inside the positive orthant.
        let slack = self
            .bounds
            .iter()
            .enumerate()
            .map(|(i, b)| {
                if self.fixed[i] {
                    0.0
                } else {
                    (self.matrix.row_dot(i, &x) - b).max(slack_floor)
                }
            })
            .collect();

        let y = self
            .prices
            .iter()
            .zip(&self.fixed)
            .map(|(&(i, side), &eq)| {
                if eq {
                    prices[i]
                } else {
                    (side * prices[i]).max(price_floor)
                }
            })
            .collect();

        Iterate { x, slack, y }
    }
}

pub(in crate::pdlp) struct Iterate {
    pub(in crate::pdlp) x: Vec<f64>,
    pub(in crate::pdlp) slack: Vec<f64>,
    pub(in crate::pdlp) y: Vec<f64>,
}

/// The Newton matrix changes only on its diagonal between steps.
/// Retain the sparse ordering, symbolic factorization and storage.
pub(in crate::pdlp) struct NewtonSystem<'a> {
    problem: &'a Inequalities,
    // A reduced solve needs only the fallback pattern until it fails.
    reduced: Option<(schur::Schur, super::SymbolicCholesky<usize>)>,
    upper: SparseColMat<usize, f64>,
    factor: Option<Factorization>,
    augmented_fill: usize,
    pattern: Option<sparse::Pattern>,
    normal: Option<Normal>,
    signs: Option<Vec<i8>>,
    bound_weights: Vec<f64>,
    curvature: Vec<f64>,
    hessian_rows: Option<Vec<usize>>,
    primal_shift: f64,
    dual_shift: f64,
    inequalities: usize,
    centering_floor: f64,
    pub(in crate::pdlp) refine_corrector_only: bool,
    refinement_threshold: f64,
    work: Work,
}

// Both predictor and corrector overwrite the same direction. Only the
// optional extra correction needs a second direction to compare against.
struct Work {
    rhs: Vec<f64>,
    corrected: Vec<f64>,
    residual: Vec<f64>,
    step: Vec<f64>,
    extra: Vec<f64>,
}

impl<'a> NewtonSystem<'a> {
    pub(in crate::pdlp) fn new(
        problem: &'a Inequalities,
        primal_shift: f64,
        dual_shift: f64,
    ) -> Option<Self> {
        let limit = if problem.phase_one {
            super::MAX_REFINEMENT_VALUES
        } else {
            super::MAX_POLISH_VALUES
        };
        Self::build(problem, primal_shift, dual_shift, limit, None)
    }

    // On larger problems with very sparse curvature, trade early
    // direction refinements for one optional final Newton step.
    pub(in crate::pdlp) fn sparse_polish(&self) -> bool {
        self.pattern.is_some()
            && self
                .problem
                .hessian
                .as_ref()
                .is_some_and(|q| q.nrows() >= 512 && q.nnz() > 0 && q.nnz() < q.nrows().div_ceil(2))
    }

    pub(in crate::pdlp) fn for_trial(problem: &'a Inequalities, limit: usize) -> Option<Self> {
        if let Some(q) = &problem.hessian {
            // A shift on the dual block softens equalities and active
            // bounds. Keep it small for ill-conditioned difference rows
            // and refine both directions against the unshifted system.
            let mut system = Self::bound_start(problem, limit)
                .and_then(|core| Self::assemble(problem, 1e-10, 1e-15, limit, None, core))
                .or_else(|| Self::build(problem, 1e-10, 1e-15, limit, None))?;

            // Count stored entries in the full scaled Hessian, including
            // both halves. Below half an entry per column, faster centering
            // often changes the final residuals without saving any steps.
            if !problem.phase_one
                && limit == super::TRIAL_VALUES
                && q.nrows() <= 4096
                && q.nnz() >= q.nrows().div_ceil(2)
            {
                if q.nnz() < q.nrows() && q.values().iter().all(|v| v.abs() < 1e3) {
                    system.centering_floor = 0.005;
                }

                // For short sparse factors, checking both unshifted
                // directions can cost as much as the triangular solves.
                // Delay refinement until complementarity is small.
                if system.pattern.is_some() && q.nnz() <= 2 * q.nrows() {
                    system.refinement_threshold = 1e-6;
                }
            }

            if limit == super::TRIAL_VALUES && system.sparse_polish() {
                system.refinement_threshold = 1e-6;
            }
            return Some(system);
        }
        Self::build(problem, 1e-7, 1e-9, limit, Normal::new(problem))
    }

    // Keep dense curvature and diagonal Schur candidates on their usual paths.
    // For coupled sparse QPs, a trailing signed identity removes n pivots
    // without introducing off-diagonal fill. Never eliminate fixed rows.
    fn bound_start(problem: &Inequalities, limit: usize) -> Option<usize> {
        let q = problem.hessian.as_ref()?;
        let matrix = &problem.matrix;
        let n = matrix.ncols();
        let start = matrix.nrows().checked_sub(n)?;

        if problem.phase_one
            || limit != super::TRIAL_VALUES
            || !(512..=4096).contains(&n)
            || q.nnz() >= n.div_ceil(2)
            || !(0..n).any(|j| q.row(j).0.iter().any(|&i| i as usize != j))
        {
            return None;
        }

        (0..n)
            .all(|j| {
                let i = start + j;
                let (cols, values) = matrix.row(i);
                !problem.fixed[i] && cols == [j as u32] && matches!(values, [1.] | [-1.])
            })
            .then_some(start)
    }

    fn build(
        problem: &'a Inequalities,
        primal_shift: f64,
        dual_shift: f64,
        limit: usize,
        normal: Option<Normal>,
    ) -> Option<Self> {
        Self::assemble(
            problem,
            primal_shift,
            dual_shift,
            limit,
            normal,
            problem.matrix.nrows(),
        )
    }

    fn assemble(
        problem: &'a Inequalities,
        primal_shift: f64,
        dual_shift: f64,
        limit: usize,
        normal: Option<Normal>,
        core: usize,
    ) -> Option<Self> {
        let matrix = &problem.matrix;
        let (n, m) = (matrix.ncols(), matrix.nrows());
        let inequalities = problem.fixed.iter().filter(|&&eq| !eq).count();

        if inequalities == 0 && problem.hessian.is_none() {
            return None;
        }

        // Scaling the two sides can round symmetric entries differently.
        // Read the original upper triangle even after diagonal scaling.
        let qt = problem.hessian.as_ref().map(Csr::transpose);
        let mut upper = Upper::new(
            n + core,
            matrix.row_ptr()[core] as usize + qt.as_ref().map_or(0, |q| q.nnz() / 2),
        );

        let mut curvature = Vec::new();

        for j in 0..n {
            let mut diagonal = 0.;

            if let Some(q) = &qt {
                let (indices, values) = q.row(j);

                for (&i, &value) in indices.iter().zip(values) {
                    let i = i as usize;

                    if i > j {
                        break;
                    }
                    if i == j {
                        diagonal = value;
                    } else {
                        upper.push(i, value);
                    }
                }
                curvature.push(diagonal);
            }
            upper.diagonal(primal_shift + diagonal);
        }

        drop(qt);

        for i in 0..core {
            let (indices, values) = matrix.row(i);

            for (&col, &a) in indices.iter().zip(values) {
                upper.push(col as usize, -a);
            }
            upper.diagonal(-dual_shift);
        }

        let upper = upper.finish();
        let symbolic = Factorization::symbolic(&upper, limit, SymmetricOrdering::Amd).ok()?;

        // The inverse primal block stays diagonal exactly when the first
        // n columns contain only the n mandatory diagonal entries.
        let fill = symbolic.len_val();
        let diagonal = n > 0 && upper.col_range(n - 1).end == n;
        let threshold = if problem.hessian.is_some() {
            8192
        } else {
            200_000
        };

        // Only one numeric factor lives at a time. For a large LP try
        // a graph separator ordering if AMD left a very dense factor.
        let reduced = if !problem.phase_one
            && limit > super::MAX_POLISH_VALUES
            && core == m
            && fill >= threshold
            && diagonal
            && normal.is_none()
        {
            let separate = problem.hessian.is_none() && fill > super::MAX_POLISH_VALUES;
            let cap = if separate {
                fill * 9 / 10
            } else {
                (limit - fill).min(fill * 9 / 10)
            };
            schur::Schur::new(matrix, cap, separate)
        } else {
            None
        };

        let (reduced, factor, pattern) = if let Some(step) = reduced {
            (Some((step, symbolic)), None, None)
        } else {
            let factor = Factorization::allocate(symbolic);
            let pattern = if problem.hessian.is_some() && !problem.phase_one {
                sparse::Pattern::new(&factor, &upper, limit - fill)
            } else {
                None
            };
            (None, Some(factor), pattern)
        };

        Some(Self {
            pattern,
            problem,
            upper,
            bound_weights: vec![0.; m - core],
            curvature,
            // With fewer than n/2 entries, most rows are guaranteed empty.
            // Reuse the same row list for the gradient and refinement.
            hessian_rows: problem
                .hessian
                .as_ref()
                .filter(|q| q.nnz() < n / 2)
                .map(|q| {
                    q.row_ptr()
                        .windows(2)
                        .enumerate()
                        .filter_map(|(i, p)| (p[0] != p[1]).then_some(i))
                        .collect()
                }),
            reduced,
            factor,
            augmented_fill: fill,
            normal,
            primal_shift,
            dual_shift,
            signs: (!problem.phase_one).then(|| {
                let mut signs = vec![1; n + core];
                signs[n..].fill(-1);
                signs
            }),
            inequalities,
            refine_corrector_only: false,
            refinement_threshold: 1e-3,
            centering_floor: if problem.phase_one { 0. } else { 0.02 },
            work: Work {
                rhs: vec![0.; n + m],
                corrected: Vec::new(),
                residual: Vec::new(),
                step: vec![0.; n + 2 * m],
                extra: Vec::new(),
            },
        })
    }

    // Nearly dependent equality and active inequality normals can
    // destabilize the final pivots. A stronger shift on the retry still
    // refines both Newton equations against the unshifted matrix.
    pub(in crate::pdlp) fn regularize(&mut self) {
        self.primal_shift = 1e-8;
        self.dual_shift = 1e-9;
    }

    /// Returns mean complementarity over inequalities before the step.
    pub(in crate::pdlp) fn step(&mut self, state: &mut Iterate, objective: &[f64]) -> Option<f64> {
        if !self.bound_weights.is_empty() {
            if let Some(mu) = self.try_step(state, objective) {
                return Some(mu);
            }

            // Build the full system only on failure, before changing the iterate.
            let mut full = Self::build(
                self.problem,
                self.primal_shift,
                self.dual_shift,
                super::TRIAL_VALUES,
                None,
            )?;
            full.refinement_threshold = self.refinement_threshold;
            *self = full;
        }
        if self.normal.is_some() || self.reduced.is_some() {
            if let Some(mu) = self.try_step(state, objective) {
                return Some(mu);
            }
            // Failed directions leave the iterate unchanged.
            self.normal = None;

            if let Some((reduced, symbolic)) = self.reduced.take() {
                drop(reduced);

                self.factor = Some(Factorization::allocate(symbolic));
            }
        }
        self.try_step(state, objective)
    }

    fn try_step(&mut self, state: &mut Iterate, objective: &[f64]) -> Option<f64> {
        let Inequalities {
            matrix,
            bounds,
            fixed,
            ..
        } = self.problem;
        let (n, m) = (matrix.ncols(), matrix.nrows());
        let Iterate { x, slack, y } = state;

        let Work {
            rhs,
            corrected,
            residual,
            step,
            extra,
        } = &mut self.work;

        debug_assert_eq!(objective.len(), n);
        debug_assert_eq!(x.len(), n);

        for (value, &cost) in rhs[..n].iter_mut().zip(objective) {
            *value = -cost;
        }

        let subtract_hessian = |values: &mut [f64], point: &[f64]| {
            if let Some(q) = &self.problem.hessian {
                if let Some(rows) = &self.hessian_rows {
                    for &j in rows {
                        values[j] -= q.row_dot(j, point);
                    }
                } else {
                    for (j, value) in values[..n].iter_mut().enumerate() {
                        *value -= q.row_dot(j, point);
                    }
                }
            }
        };
        subtract_hessian(rhs, x);

        // A constant shift can stall progress on large coordinates.
        // Regularize the relative step, retaining a small absolute floor.
        if !self.problem.phase_one && self.bound_weights.is_empty() {
            for (j, &value) in x.iter().enumerate() {
                let diagonal = self.upper.col_range(j).end - 1;
                self.upper.val_mut()[diagonal] = self.curvature.get(j).copied().unwrap_or(0.0)
                    + (self.primal_shift / (1.0 + value.abs()).powi(2)).max(1e-13);
            }
        }

        let core = m - self.bound_weights.len();
        let mut mu = 0.0;

        let sides = &matrix.values()[matrix.row_ptr()[core] as usize..];

        for i in 0..core {
            let activity = products(matrix, i, x, y[i], rhs);

            let ratio = if fixed[i] { 0.0 } else { slack[i] / y[i] };

            if !ratio.is_finite() || (!fixed[i] && ratio <= 0.0) {
                return None;
            }
            // The diagonal is last in each sorted upper-triangular column.
            let diagonal = self.upper.col_range(n + i).end - 1;
            self.upper.val_mut()[diagonal] = -ratio - self.dual_shift;
            rhs[n + i] = activity - bounds[i];
            mu += slack[i] * y[i];
        }

        // For a signed bound a, eliminating the pivot -r adds a²/r = 1/r
        // to the primal diagonal. Apply the signed LDLᵀ safeguard to this pivot.
        for (j, weight) in self.bound_weights.iter_mut().enumerate() {
            let i = core + j;
            let ratio = slack[i] / y[i];

            if !ratio.is_finite() || ratio <= 0. {
                return None;
            }

            let r = ratio + self.dual_shift;
            *weight = if r <= super::PIVOT_EPSILON {
                super::PIVOT_DELTA
            } else {
                r
            }
            .recip();

            let diagonal = self.upper.col_range(j).end - 1;
            let shift = (self.primal_shift / (1.0 + x[j].abs()).powi(2)).max(1e-13);
            self.upper.val_mut()[diagonal] = self.curvature[j] + shift + *weight;
            rhs[j] += sides[j] * y[i];
            rhs[n + i] = sides[j] * x[j] - bounds[i];
            mu += slack[i] * y[i];
        }

        let count = self.inequalities as f64;
        mu /= count.max(1.0);

        if !mu.is_finite() || (self.inequalities > 0 && mu <= 0.0) {
            return None;
        }

        let fill = self.augmented_fill;
        let signs = self.signs.as_deref();

        if let Some(normal) = &mut self.normal {
            normal.prepare(matrix, &self.upper);
        } else if let Some((s, _)) = &mut self.reduced {
            s.prepare(matrix, &self.upper)?;
        } else {
            let factor = self.factor.as_mut()?;

            if self
                .pattern
                .as_ref()
                // The predictor overwrites the entire direction after factorization.
                .is_none_or(|plan| {
                    plan.factor(factor, &self.upper, n, &mut step[..n + core])
                        .is_none()
                })
                && factor.refactor(&self.upper, signs).is_err()
            {
                // Retry an unstable relative step with the original uniform shift.
                signs?;

                if core < m {
                    // A uniform shift would overwrite the bound contributions.
                    return None;
                }

                for j in 0..n {
                    let diagonal = self.upper.col_range(j).end - 1;
                    self.upper.val_mut()[diagonal] =
                        self.curvature.get(j).copied().unwrap_or(0.0) + self.primal_shift;
                }

                factor.refactor(&self.upper, signs).ok()?;
            }
        }
        // Early polishing steps only need to identify the active set.
        // Refine the unshifted equations near complementarity and throughout
        // Phase I, where small errors can invalidate the certificate.
        // On QPs with affordable factors, start refinement earlier to
        // resolve small changes in the quadratic gradient.
        let refinements = if (self.problem.hessian.is_some()
            && fill <= super::TRIAL_VALUES
            && mu < self.refinement_threshold)
            || self.problem.phase_one
            || mu <= f64::EPSILON.sqrt()
        {
            2
        } else {
            0
        };

        // Reuse particularly expensive factors for extra triangular solves.
        // Both Phase I and ordinary polishing retain their original directions.
        let correct = !self.problem.phase_one && fill > super::MAX_POLISH_VALUES;
        let mut solve = |rhs: &mut [f64]| {
            if let Some(normal) = &mut self.normal {
                normal.solve(matrix, rhs, (0.01 * mu.sqrt()).clamp(1e-11, 1e-4))
            } else if let Some((s, _)) = &mut self.reduced {
                s.solve(matrix, rhs)
            } else {
                // Eliminate -a dx - r dy = b for every predictor, corrector
                // and refinement RHS, then recover dy in the original order.
                let (main, tail) = rhs.split_at_mut(n + core);

                for (((v, b), a), w) in main
                    .iter_mut()
                    .zip(tail.iter())
                    .zip(sides)
                    .zip(&self.bound_weights)
                {
                    *v -= (a * w) * b;
                }

                let factor = self.factor.as_mut()?;
                factor.solve_in_place(main);

                for (((b, v), a), w) in tail
                    .iter_mut()
                    .zip(main)
                    .zip(sides)
                    .zip(&self.bound_weights)
                {
                    *b = -(*b + a * *v) * w;
                }
                Some(())
            }
        };

        let mut direction = |base: &[f64], output: &mut [f64], passes: usize| {
            let (delta, ds) = output.split_at_mut(n + m);
            delta.copy_from_slice(base);
            solve(delta)?;

            for _ in 0..passes {
                residual.clear();
                residual.extend_from_slice(base);

                let (dx, dy) = delta.split_at(n);

                subtract_hessian(residual, dx);

                for i in 0..core {
                    let activity = products(matrix, i, dx, dy[i], residual);
                    residual[n + i] += activity
                        + if fixed[i] {
                            0.0
                        } else {
                            (slack[i] / y[i]) * dy[i]
                        };
                }

                for (j, &side) in sides.iter().enumerate() {
                    let i = core + j;
                    residual[j] += side * dy[i];
                    residual[n + i] += (0.0 + side * dx[j]) + (slack[i] / y[i]) * dy[i];
                }

                // On QP trials, stop correcting a direction when every
                // unshifted equation already agrees with its own RHS.
                // Keep Phase I and LP polishing on their fixed schedule.
                if self.problem.hessian.is_some()
                    && !self.problem.phase_one
                    && residual
                        .iter()
                        .zip(base)
                        .all(|(&r, &b)| r.abs() <= 1e-12 * (1. + b.abs()))
                {
                    break;
                }
                solve(residual)?;

                for (value, correction) in delta.iter_mut().zip(residual.iter()) {
                    *value += correction;
                }
            }

            if core < m && !delta.iter().all(|v| v.is_finite()) {
                return None;
            }

            let (dx, dy) = delta.split_at(n);

            let mut alpha = 1.0_f64;
            let mut beta = 1.0_f64;

            // Limit both step lengths while the row data is hot.
            // Fixed rows have zero slack steps and unrestricted prices.
            for (i, d) in ds[..core].iter_mut().enumerate() {
                *d = if fixed[i] {
                    0.0
                } else if slack[i] < y[i] {
                    // Near an active bound, forming A dx + Ax - b - s
                    // loses the small slack. Use S dy + Y ds instead.
                    (rhs[n + i] - base[n + i]) - slack[i] * (1.0 + dy[i] / y[i])
                } else {
                    matrix.row_dot(i, dx) + rhs[n + i] - slack[i]
                };

                if *d < 0. {
                    alpha = alpha.min(-slack[i] / *d);
                }

                if !fixed[i] && dy[i] < 0. {
                    beta = beta.min(-y[i] / dy[i]);
                }
            }

            for (j, &side) in sides.iter().enumerate() {
                let i = core + j;
                let d = if slack[i] < y[i] {
                    (rhs[n + i] - base[n + i]) - slack[i] * (1.0 + dy[i] / y[i])
                } else {
                    (0.0 + side * dx[j]) + rhs[n + i] - slack[i]
                };
                ds[i] = d;

                // Only divide when this bound can shorten the step.
                if -alpha * d >= slack[i] && d < 0. {
                    alpha = alpha.min(-slack[i] / d);
                }

                if -beta * dy[i] >= y[i] && dy[i] < 0. {
                    beta = beta.min(-y[i] / dy[i]);
                }
            }

            Some((alpha, beta))
        };

        // For small cold QPs with spare polishing steps, the predictor only
        // estimates centering. Spend a single residual solve on the direction
        // that actually updates the iterate, using the same numeric factor.
        let (predictor, corrector) = if self.refine_corrector_only && self.inequalities > 0 {
            (0, refinements.min(1))
        } else {
            (refinements, refinements)
        };

        let (alpha, beta) = direction(rhs, step, predictor)?;
        let (affine, ds) = step.split_at(n + m);

        if self.inequalities == 0 {
            // Equality QPs have no complementarity to center. The full
            // Newton step solves the linear KKT equations directly.
            for (value, step) in x.iter_mut().chain(y).zip(affine) {
                *value += step;
            }
            return Some(0.0);
        }

        let dy = &affine[n..];
        let predicted = (0..m)
            .map(|i| (slack[i] + alpha * ds[i]) * (y[i] + beta * dy[i]))
            .sum::<f64>()
            / count;

        // Maintain centrality during polishing. Phase I needs to drive
        // multipliers on inactive inequalities all the way to zero.
        // When the affine predictor nearly reaches the boundary on
        // both sides and removes almost all complementarity, let the
        // cubic rule drive the final QP step. Keep a positive margin
        // against roundoff even when the predicted gap vanishes.
        let finish = self.problem.hessian.as_ref().is_some_and(|q| q.nnz() > 0)
            && !self.problem.phase_one
            && mu < 1e-3
            && alpha.min(beta) >= 0.99
            && predicted < 0.01 * mu;

        let floor = if finish { 0. } else { self.centering_floor };
        let target = mu * (predicted / mu).clamp(0.0, 1.0).powi(3).max(floor);

        corrected.clone_from(rhs);

        for i in 0..core {
            if !fixed[i] {
                corrected[n + i] += (ds[i] * dy[i] - target) / y[i];
            }
        }

        for (((v, s), d), price) in corrected[n + core..]
            .iter_mut()
            .zip(&ds[core..])
            .zip(&dy[core..])
            .zip(&y[core..])
        {
            *v += (s * d - target) / price;
        }
        let (mut alpha, mut beta) = direction(corrected, step, corrector)?;

        // Project the predicted complementarity products into a neighborhood
        // of the central path just beyond the feasible step. Keep a correction
        // only when it increases the combined primal and dual step lengths.
        if correct && target.is_finite() {
            for _ in 0..3 {
                if alpha.min(beta) > 0.95 {
                    break;
                }
                let a = (alpha * 1.08 + 0.08).min(1.);
                let b = (beta * 1.08 + 0.08).min(1.);

                for i in 0..m {
                    if !fixed[i] {
                        let product = (slack[i] + a * step[n + m + i]) * (y[i] + b * step[n + i]);
                        let shift = (product.clamp(0.1 * target, 10. * target) - product)
                            .max(-10. * target);
                        corrected[n + i] -= shift / y[i];
                    }
                }

                extra.resize(step.len(), 0.);
                let next = direction(corrected, extra, refinements)?;

                if next.0 + next.1 < alpha + beta + 0.02 || !extra.iter().all(|v| v.is_finite()) {
                    break;
                }
                std::mem::swap(step, extra);

                (alpha, beta) = next;
            }
        }

        let (step, ds) = step.split_at(n + m);
        let (dx, dy) = step.split_at(n);

        // The second-order correction can change which side blocks.
        // Check the actual products before spending the safety margin.
        let fraction = if finish && alpha.min(beta) >= 0.99 {
            let full = 1. - f64::EPSILON.sqrt();
            let next = (0..m)
                .map(|i| (slack[i] + full * alpha * ds[i]) * (y[i] + full * beta * dy[i]))
                .sum::<f64>();

            if next > 0. && next < 0.01 * mu * count {
                full
            } else {
                0.995
            }
        } else {
            0.995
        };

        for j in 0..n {
            x[j] += fraction * alpha * dx[j];
        }

        for (s, d) in slack.iter_mut().zip(ds) {
            *s += fraction * alpha * d;
        }

        for (v, d) in y.iter_mut().zip(dy) {
            *v += fraction * beta * d;
        }

        Some(mu)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    #[test]
    fn accurate_predictor_closes_a_qp_gap_without_crossing_the_bound() {
        // Minimize x + x²/2 for x >= 0. Start on the feasible
        // primal-dual path y = 1 + x, near its endpoint (0, 1).
        let mut qp = Inequalities {
            matrix: Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            bounds: vec![0.],
            hessian: Some(Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap()),
            prices: vec![(0, 1.)],
            fixed: vec![false],
            phase_one: false,
        };

        for regularize in [false, true] {
            let mut trial = NewtonSystem::for_trial(&qp, super::super::TRIAL_VALUES).unwrap();

            if regularize {
                trial.regularize();
            }

            let mut point = qp.warm_start(vec![1e-5], &[1. + 1e-5], 1e-8);
            trial.step(&mut point, &[1.]).unwrap();
            assert!(point.slack[0] > 0. && point.y[0] > 0.);
            assert!(point.slack[0] * point.y[0] < 1e-11);
            assert!((point.x[0] - point.slack[0]).abs() < 1e-12);
            assert!((1. + point.x[0] - point.y[0]).abs() < 1e-12);
        }

        // A linear objective keeps the ordinary fraction even when
        // its affine predictor reaches the solution exactly.
        qp.hessian = Some(Csr::from_triplets(1, 1, []).unwrap());
        let mut lp = NewtonSystem::for_trial(&qp, super::super::TRIAL_VALUES).unwrap();
        let mut point = qp.warm_start(vec![1e-5], &[1.], 1e-8);
        lp.step(&mut point, &[1.]).unwrap();
        assert!(point.slack[0] >= 4.9e-8);
    }

    #[test]
    fn cold_margins_bias_prices_without_changing_fixed_rows() {
        let mut qp = Inequalities {
            matrix: Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap(),
            bounds: vec![0.; 2],
            hessian: Some(Csr::from_triplets(2, 2, [(0, 0, 100.)]).unwrap()),
            prices: vec![(0, 1.), (1, 1.)],
            fixed: vec![true, false],
            phase_one: false,
        };

        let prices = [-2., 0.];
        let sparse = qp.start_with_margins(vec![0., 0.], &prices, 0.1, 1e-4);
        assert_eq!(sparse.slack, [0., 0.1]);
        assert_eq!(sparse.y, [-2., 1e-4]);

        let cold = qp.warm_start(vec![0., 0.], &prices, 0.1);
        assert_eq!(cold.slack, [0., 0.05]);
        assert_eq!(cold.y, [-2., 0.15]);

        let warm = qp.warm_start(vec![0., 0.01], &prices, 0.1);
        assert_eq!(warm.slack, [0., 0.1]);
        assert_eq!(warm.y, [-2., 0.1]);

        assert_eq!(qp.warm_start(vec![0., 0.], &prices, 1.).y, [-2., 1.]);

        qp.phase_one = true;
        assert_eq!(qp.warm_start(vec![0., 0.], &prices, 0.1).y, [-2., 0.1]);

        qp.phase_one = false;

        for entries in [vec![(0, 0, 1e3)], vec![(0, 0, 100.), (1, 1, 100.)]] {
            qp.hessian = Some(Csr::from_triplets(2, 2, entries).unwrap());
            assert_eq!(qp.warm_start(vec![0., 0.], &prices, 0.1).y, [-2., 0.1]);
        }

        qp.hessian = None;
        let lp = qp.warm_start(vec![0., 0.], &prices, 0.1);
        assert_eq!(lp.slack, [0., 0.1]);
        assert_eq!(lp.y, [-2., 0.1]);
    }

    #[test]
    fn centering_and_refinement_follow_curvature_and_factor_budget() {
        let n = 5;
        let mut qp = Inequalities {
            matrix: Csr::from_triplets(n, n, (0..n).map(|i| (i, i, 1.))).unwrap(),
            bounds: vec![0.; n],
            hessian: None,
            prices: Vec::new(),
            fixed: vec![false; n],
            phase_one: false,
        };

        let limit = super::super::TRIAL_VALUES;

        for (count, value, budget, floor, threshold) in [
            (1, 1., limit, 0.02, 1e-3),
            (2, 1., limit, 0.02, 1e-3),
            (3, 1., limit, 0.005, 1e-6),
            (4, 1., limit, 0.005, 1e-6),
            (5, 1., limit, 0.02, 1e-6),
            (3, 1e3, limit, 0.02, 1e-6),
            (3, 1., 2 * limit, 0.02, 1e-3),
        ] {
            qp.hessian = Some(Csr::from_triplets(n, n, (0..count).map(|j| (j, j, value))).unwrap());
            let trial = NewtonSystem::for_trial(&qp, budget).unwrap();
            assert_eq!(trial.centering_floor, floor);
            assert_eq!(trial.refinement_threshold, threshold);
        }

        let diagonal = (0..n).map(|j| (j, j, 4.));
        let links = (1..n).flat_map(|j| [(j - 1, j, 1.), (j, j - 1, 1.)]);
        qp.hessian = Some(Csr::from_triplets(n, n, diagonal.chain(links)).unwrap());
        let coupled = NewtonSystem::for_trial(&qp, limit).unwrap();
        assert_eq!(coupled.refinement_threshold, 1e-3);

        qp.phase_one = true;
        let phase = NewtonSystem::for_trial(&qp, limit).unwrap();
        assert_eq!(phase.centering_floor, 0.);
        assert_eq!(phase.refinement_threshold, 1e-3);
    }

    #[test]
    fn signed_bound_elimination_matches_full_newton_steps() {
        const N: usize = 512;
        let entries = [(0, 0, 1.), (0, 1, 1.)]
            .into_iter()
            .chain((0..N).map(|j| (j + 1, j, if j % 2 == 0 { 1. } else { -1. })));

        let mut qp = Inequalities {
            matrix: Csr::from_triplets(N + 1, N, entries).unwrap(),
            bounds: vec![-1.; N + 1],
            hessian: Some(
                Csr::from_triplets(N, N, [(0, 0, 2.), (0, 1, 1.), (1, 0, 1.), (1, 1, 2.)]).unwrap(),
            ),
            prices: (0..=N).map(|i| (i, 1.)).collect(),
            fixed: vec![false; N + 1],
            phase_one: false,
        };
        qp.fixed[0] = true;
        qp.bounds[0] = 0.25;

        let limit = super::super::TRIAL_VALUES;
        let mut reduced = NewtonSystem::for_trial(&qp, limit).unwrap();
        let mut full = NewtonSystem::build(&qp, 1e-10, 1e-15, limit, None).unwrap();
        assert_eq!(reduced.upper.ncols(), N + 1);
        assert_eq!(full.upper.ncols(), 2 * N + 1);
        // Every finite mu lies below this threshold, enabling refinement.
        reduced.refinement_threshold = f64::INFINITY;
        full.refinement_threshold = f64::INFINITY;

        let start = || qp.warm_start(vec![0.1; N], &[0.5; N + 1], 0.1);
        let mut a = start();
        let mut b = start();
        let cost: Vec<_> = (0..N)
            .map(|j| if j % 2 == 0 { 0.4 } else { -0.3 })
            .collect();

        for _ in 0..2 {
            reduced.step(&mut a, &cost).unwrap();
            full.step(&mut b, &cost).unwrap();
            assert_eq!(reduced.bound_weights.len(), N);

            for (u, v) in [(&a.x, &b.x), (&a.slack, &b.slack), (&a.y, &b.y)] {
                for (x, y) in u.iter().zip(v) {
                    assert!((x - y).abs() <= 1e-9 * (1. + y.abs()), "{x} {y}");
                }
            }
        }

        // Near an active bound, use the signed pivot floor and recover
        // the slack step through complementarity.
        let mut active = start();
        active.x[4] = -1.;
        active.slack[5] = 1e-16;
        reduced.step(&mut active, &cost).unwrap();
        assert_eq!(reduced.bound_weights[4], super::super::PIVOT_DELTA.recip());
        assert!(active.slack[5] > 0. && active.y[5] > 0.);

        // A failed compressed factor must rebuild from the unchanged problem.
        reduced.curvature[0] = f64::NAN;
        let mut retry = start();
        reduced.step(&mut retry, &cost).unwrap();
        assert!(reduced.bound_weights.is_empty());
        let mut expected = start();
        full.step(&mut expected, &cost).unwrap();
        assert_eq!(retry.x, expected.x);
        assert_eq!(retry.slack, expected.slack);
        assert_eq!(retry.y, expected.y);

        qp.phase_one = true;
        assert_eq!(NewtonSystem::bound_start(&qp, limit), None);
        qp.phase_one = false;
        qp.fixed[N] = true;
        assert_eq!(NewtonSystem::bound_start(&qp, limit), None);
    }

    #[test]
    fn skipping_empty_hessian_rows_preserves_refined_directions() {
        const N: usize = 12;
        let qp = Inequalities {
            matrix: Csr::from_triplets(N, N, (0..N).map(|i| (i, i, -1.))).unwrap(),
            bounds: vec![-1.; N],
            hessian: Some(
                Csr::from_triplets(N, N, [(1, 1, 2.), (1, 10, -1.), (10, 1, -1.), (10, 10, 3.)])
                    .unwrap(),
            ),
            prices: (0..N).map(|i| (i, 1.)).collect(),
            fixed: vec![false; N],
            phase_one: false,
        };
        let mut trial = NewtonSystem::for_trial(&qp, super::super::TRIAL_VALUES).unwrap();
        assert_eq!(trial.hessian_rows.as_deref(), Some([1, 10].as_slice()));
        let solve = |system: &mut NewtonSystem<'_>| {
            // Refine whenever mu is below this threshold.
            system.refinement_threshold = f64::INFINITY;
            let mut point = qp.warm_start(vec![0.25; N], &[0.; N], 0.1);
            system.step(&mut point, &[1.; N]).unwrap();
            (point.x, point.slack, point.y)
        };
        let sparse = solve(&mut trial);
        let mut reference = NewtonSystem::for_trial(&qp, super::super::TRIAL_VALUES).unwrap();
        reference.hessian_rows = None;
        assert_eq!(sparse, solve(&mut reference));
    }

    #[test]
    fn sorted_sides_append_violation_only_in_phase_one() {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_raw_parts(1, 3, vec![0, 3], vec![0, 1, 2], vec![1., 0., -2.]).unwrap(),
            Bounds::new(vec![-1.], vec![3.]).unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, 2., f64::NEG_INFINITY],
                vec![f64::INFINITY, 2., f64::INFINITY],
            )
            .unwrap(),
        )
        .unwrap();
        // A narrow offset limit forces the explicit-zero recount.
        assert_eq!(storage_size(&p, true, 10), Some((4, 10)));
        assert_eq!(storage_size(&p, true, 9), None);
        assert_eq!(storage_size(&p, false, 5), Some((3, 5)));
        assert_eq!(storage_size(&p, false, 4), None);
        assert!(reserved::<f64>(usize::MAX).is_none());
        let system = Inequalities::new(&p, Mode::PhaseOne).unwrap();
        assert_eq!(system.matrix.row_ptr(), [0, 3, 6, 8, 10]);
        assert_eq!(system.matrix.row(0).0, [0, 2, 3]);
        assert_eq!(system.matrix.row(0).1, [0.5, -1., 1.]);
        assert_eq!(system.matrix.row(1).1, [-0.5, 1., 1.]);
        assert_eq!(system.matrix.row(2).0, [1, 3]);
        assert_eq!(system.matrix.row(3).1, [-1., 1.]);

        let (scale, _) = Scaling::new(p.constraints(), p.row_bounds(), p.objective(), &[]);
        let polish = Inequalities::new(&p, Mode::Polish(&scale)).unwrap();
        assert_eq!(polish.fixed, [false, false, true]);
        assert_eq!(polish.matrix.row_ptr(), [0, 2, 4, 5]);
        assert_eq!(polish.matrix.row(0).0, [0, 2]);
        assert_eq!(polish.matrix.row(1).0, [0, 2]);
        assert_eq!(polish.matrix.row(2).0, [1]);
        assert_eq!(polish.matrix.row(2).1, [1.]);
        let mut y = [0.];
        polish.add_multipliers(&[2., 3., 9.], &mut y);
        assert_eq!(y, [-1.]);
    }
}
