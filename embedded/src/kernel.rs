//! Fixed-step primal-dual kernels and independent residual measures.

use core::fmt;

use crate::plan::{Cone, Inputs, Interval, Plan, Point, Workspace};
use crate::scalar::{ArithmeticError, Scalar};

/// A failure reported by a kernel run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KernelError {
    /// Checked arithmetic failed.
    Arithmetic(ArithmeticError),
    /// The tick source reported no remaining budget.
    Deadline,
    /// The underlying compute device failed.
    Device,
}

impl fmt::Display for KernelError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Arithmetic(error) => write!(formatter, "{error}"),
            Self::Deadline => formatter.write_str("deadline exhausted"),
            Self::Device => formatter.write_str("device failure"),
        }
    }
}

impl core::error::Error for KernelError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Arithmetic(error) => Some(error),
            Self::Deadline | Self::Device => None,
        }
    }
}

impl From<ArithmeticError> for KernelError {
    fn from(error: ArithmeticError) -> Self {
        Self::Arithmetic(error)
    }
}

/// How many iterations a completed kernel run performed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Progress {
    /// The number of completed iterations.
    pub iterations: u32,
}

/// Independent primal, dual, and gap measures for a point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Measures<S> {
    /// Maximum normalized primal violation.
    pub primal: S,
    /// Maximum normalized dual fixed-point residual.
    pub dual: S,
    /// Maximum normalized complementarity error.
    pub gap: S,
}

impl<S: PartialOrd> Measures<S> {
    pub(crate) fn within(&self, tolerance: S) -> bool {
        self.primal <= tolerance && self.dual <= tolerance && self.gap <= tolerance
    }
}

/// A reusable optimization kernel over fixed problem dimensions.
pub trait Kernel<const N: usize, const M: usize> {
    /// The scalar word used by the kernel.
    type Word: Copy + PartialOrd;

    /// Maximum iterations one run asks for.
    const MAX_ITERATIONS: u32;

    /// Runs from `start` and writes the final point to `candidate`.
    ///
    /// # Errors
    ///
    /// Returns [`KernelError::Deadline`] when the tick source reaches zero,
    /// [`KernelError::Arithmetic`] for checked arithmetic failure, or
    /// [`KernelError::Device`] for a device failure.
    fn run<C: FnMut() -> u32>(
        &mut self,
        inputs: &Inputs<'_, Self::Word, N, M>,
        start: &Point<Self::Word, N, M>,
        candidate: &mut Point<Self::Word, N, M>,
        remaining_ticks: &mut C,
    ) -> Result<Progress, KernelError>;

    /// Runs at most [`Self::MAX_ITERATIONS`] steps and measures the final candidate.
    ///
    /// The default runs a fixed batch. [`Mcu`] checks the warm start and each
    /// subsequent point against the positive, finite session tolerance.
    /// `progress` records completed steps, including on interruption when known.
    ///
    /// # Errors
    ///
    /// Propagates [`Self::run`] and [`Self::residuals`] errors.
    fn run_until<C: FnMut() -> u32>(
        &mut self,
        inputs: &Inputs<'_, Self::Word, N, M>,
        start: &Point<Self::Word, N, M>,
        candidate: &mut Point<Self::Word, N, M>,
        _tolerance: Self::Word,
        remaining_ticks: &mut C,
        progress: &mut Progress,
    ) -> Result<Measures<Self::Word>, KernelError> {
        progress.iterations = 0;
        *progress = self.run(inputs, start, candidate, remaining_ticks)?;
        self.residuals(inputs, candidate)
    }

    /// Evaluates independent residual measures at `point`.
    ///
    /// Implementations may reuse kernel workspace for scratch, so this method
    /// takes exclusive access.
    ///
    /// # Errors
    ///
    /// Returns [`KernelError::Arithmetic`] when checked evaluation fails.
    fn residuals(
        &mut self,
        inputs: &Inputs<'_, Self::Word, N, M>,
        point: &Point<Self::Word, N, M>,
    ) -> Result<Measures<Self::Word>, KernelError>;
}

/// An allocation-free microcontroller kernel using fixed Condat-Vu steps.
pub struct Mcu<
    'plan,
    'work,
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
    const LIMIT: u32,
> {
    plan: &'plan Plan<S, N, M, A, Q, B>,
    work: &'work mut Workspace<S, N, M>,
}

impl<
    'plan,
    'work,
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
    const LIMIT: u32,
> Mcu<'plan, 'work, S, N, M, A, Q, B, LIMIT>
{
    /// Binds a validated plan and reusable workspace into a kernel.
    pub fn new(plan: &'plan Plan<S, N, M, A, Q, B>, work: &'work mut Workspace<S, N, M>) -> Self {
        Self { plan, work }
    }

    /// Runs up to `LIMIT` fixed-step iterations from `start`.
    ///
    /// # Errors
    ///
    /// Returns [`KernelError::Deadline`] when the tick source reaches zero, or
    /// [`KernelError::Arithmetic`] for checked arithmetic failure.
    pub fn run<C: FnMut() -> u32>(
        &mut self,
        inputs: &Inputs<'_, S, N, M>,
        start: &Point<S, N, M>,
        candidate: &mut Point<S, N, M>,
        remaining_ticks: &mut C,
    ) -> Result<Progress, KernelError> {
        self.work.current.x = start.x;
        self.work.current.y = start.y;

        for _ in 0..LIMIT {
            if remaining_ticks() == 0 {
                return Err(KernelError::Deadline);
            }

            self.step(inputs, candidate)?;
        }

        candidate.x = self.work.current.x;
        candidate.y = self.work.current.y;

        Ok(Progress { iterations: LIMIT })
    }

    fn step(
        &mut self,
        inputs: &Inputs<'_, S, N, M>,
        candidate: &mut Point<S, N, M>,
    ) -> Result<(), ArithmeticError> {
        let plan = self.plan;
        let two = S::ONE.add(S::ONE)?;

        primal_step(plan, inputs, self.work, candidate, plan.primal_step(), two)?;
        update_dual(plan, inputs, self.work, plan.dual_step())
    }

    /// Checks an integer candidate returned by a host on this plan.
    ///
    /// Tests exact integrality in the stored precision and the same normalized
    /// primal violation as [`Self::residuals`]. Does not inspect duals, solve
    /// the integer problem, or establish optimality.
    ///
    /// # Errors
    /// Returns [`KernelError::Arithmetic`] for an invalid index, nonfinite
    /// point, invalid tolerance or failure of checked arithmetic.
    pub fn integer_feasible(
        &mut self,
        inputs: &Inputs<'_, S, N, M>,
        point: &Point<S, N, M>,
        columns: &[usize],
        tolerance: S,
    ) -> Result<bool, KernelError>
    where
        S: core::ops::Rem<Output = S>,
    {
        if tolerance.validate()? < S::ZERO || columns.iter().any(|&j| j >= N) {
            return Err(ArithmeticError::InvalidValue.into());
        }

        for &v in &point.x {
            v.validate()?;
        }

        if columns.iter().any(|&j| point.x[j] % S::ONE != S::ZERO) {
            return Ok(false);
        }

        Ok(primal_residual(self.plan, inputs, point, self.work)? <= tolerance)
    }

    /// Evaluates independent residual measures at `point`.
    ///
    /// # Errors
    ///
    /// Returns [`KernelError::Arithmetic`] when checked evaluation fails.
    pub fn residuals(
        &mut self,
        inputs: &Inputs<'_, S, N, M>,
        point: &Point<S, N, M>,
    ) -> Result<Measures<S>, KernelError> {
        let plan = self.plan;
        let work = &mut *self.work;
        let primal = primal_residual(plan, inputs, point, work)?;
        let dual = dual_residual(plan, inputs, point, work)?;
        let gap = gap_residual(plan, inputs, point, work)?;

        Ok(Measures { primal, dual, gap })
    }
}

impl<
    'plan,
    'work,
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
    const LIMIT: u32,
> Kernel<N, M> for Mcu<'plan, 'work, S, N, M, A, Q, B, LIMIT>
{
    type Word = S;

    const MAX_ITERATIONS: u32 = LIMIT;

    fn run<C: FnMut() -> u32>(
        &mut self,
        inputs: &Inputs<'_, Self::Word, N, M>,
        start: &Point<Self::Word, N, M>,
        candidate: &mut Point<Self::Word, N, M>,
        remaining_ticks: &mut C,
    ) -> Result<Progress, KernelError> {
        Mcu::run(self, inputs, start, candidate, remaining_ticks)
    }

    fn run_until<C: FnMut() -> u32>(
        &mut self,
        inputs: &Inputs<'_, S, N, M>,
        start: &Point<S, N, M>,
        candidate: &mut Point<S, N, M>,
        tolerance: S,
        remaining_ticks: &mut C,
        progress: &mut Progress,
    ) -> Result<Measures<S>, KernelError> {
        progress.iterations = 0;
        self.work.current.x = start.x;
        self.work.current.y = start.y;
        candidate.x = start.x;

        loop {
            if remaining_ticks() == 0 {
                return Err(KernelError::Deadline);
            }

            candidate.y = self.work.current.y;
            let measures = self.residuals(inputs, candidate)?;

            if progress.iterations == LIMIT || measures.within(tolerance) {
                return Ok(measures);
            }

            if remaining_ticks() == 0 {
                return Err(KernelError::Deadline);
            }

            self.step(inputs, candidate)?;
            progress.iterations += 1;
        }
    }

    fn residuals(
        &mut self,
        inputs: &Inputs<'_, Self::Word, N, M>,
        point: &Point<Self::Word, N, M>,
    ) -> Result<Measures<Self::Word>, KernelError> {
        Mcu::residuals(self, inputs, point)
    }
}

fn primal_step<
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
>(
    plan: &Plan<S, N, M, A, Q, B>,
    inputs: &Inputs<'_, S, N, M>,
    work: &mut Workspace<S, N, M>,
    candidate: &mut Point<S, N, M>,
    tau: S,
    two: S,
) -> Result<(), ArithmeticError> {
    for variable in 0..N {
        let old = *work
            .current
            .x
            .get(variable)
            .ok_or(ArithmeticError::InvalidValue)?;

        let gradient =
            plan.gradient(inputs.objective, &work.current.x, &work.current.y, variable)?;
        let shifted = old.sub(gradient.mul(tau)?)?;
        let interval = inputs
            .variables
            .get(variable)
            .ok_or(ArithmeticError::InvalidValue)?;
        let proximal = clip(shifted, interval);
        *candidate
            .x
            .get_mut(variable)
            .ok_or(ArithmeticError::InvalidValue)? = proximal;

        let extrapolated = two.mul(proximal)?.sub(old)?;
        *work
            .extrapolated
            .get_mut(variable)
            .ok_or(ArithmeticError::InvalidValue)? = extrapolated;
    }

    for variable in 0..N {
        let value = *candidate
            .x
            .get(variable)
            .ok_or(ArithmeticError::InvalidValue)?;
        *work
            .current
            .x
            .get_mut(variable)
            .ok_or(ArithmeticError::InvalidValue)? = value;
    }

    Ok(())
}

fn update_dual<
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
>(
    plan: &Plan<S, N, M, A, Q, B>,
    inputs: &Inputs<'_, S, N, M>,
    work: &mut Workspace<S, N, M>,
    sigma: S,
) -> Result<(), ArithmeticError> {
    let mut cursor = 0_usize;

    for cone in plan.cones() {
        let (first, len) = cone_bounds(cone, M)?;

        if first < cursor {
            return Err(ArithmeticError::InvalidValue);
        }

        for row in cursor..first {
            update_box_dual(plan, inputs, work, row, sigma)?;
        }

        for row in first..first + len {
            let activity = plan.constraint_activity(row, &work.extrapolated)?;
            let offset = *inputs
                .cone_offset
                .get(row)
                .ok_or(ArithmeticError::InvalidValue)?;
            let residual = activity.add(offset)?;
            let shift = residual.mul(sigma)?;
            let old = *work
                .current
                .y
                .get(row)
                .ok_or(ArithmeticError::InvalidValue)?;
            let shifted = old.sub(shift)?;
            *work
                .activity
                .get_mut(row)
                .ok_or(ArithmeticError::InvalidValue)? = shifted;
        }

        let values = work
            .activity
            .get_mut(first..first + len)
            .ok_or(ArithmeticError::InvalidValue)?;
        project_cone(values)?;

        for row in first..first + len {
            let projected = *work
                .activity
                .get(row)
                .ok_or(ArithmeticError::InvalidValue)?;
            *work
                .current
                .y
                .get_mut(row)
                .ok_or(ArithmeticError::InvalidValue)? = projected;
        }

        cursor = first + len;
    }

    for row in cursor..M {
        update_box_dual(plan, inputs, work, row, sigma)?;
    }

    Ok(())
}

fn update_box_dual<
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
>(
    plan: &Plan<S, N, M, A, Q, B>,
    inputs: &Inputs<'_, S, N, M>,
    work: &mut Workspace<S, N, M>,
    row: usize,
    sigma: S,
) -> Result<(), ArithmeticError> {
    let activity = plan.constraint_activity(row, &work.extrapolated)?;
    let old = *work
        .current
        .y
        .get(row)
        .ok_or(ArithmeticError::InvalidValue)?;

    let interval = inputs.rows.get(row).ok_or(ArithmeticError::InvalidValue)?;
    let new_value = box_dual_value(activity, old, sigma, interval)?;
    *work
        .current
        .y
        .get_mut(row)
        .ok_or(ArithmeticError::InvalidValue)? = new_value;

    Ok(())
}

fn box_dual_value<S: Scalar>(
    activity: S,
    old: S,
    sigma: S,
    interval: &Interval<S>,
) -> Result<S, ArithmeticError> {
    let target = activity.sub(old.div(sigma)?)?;
    let projected = clip(target, interval);

    if projected == target {
        Ok(S::ZERO)
    } else {
        let difference = activity.sub(projected)?;
        old.sub(difference.mul(sigma)?)
    }
}

fn clip<S: Scalar>(value: S, interval: &Interval<S>) -> S {
    let mut clipped = value;

    if let Some(lower) = interval.lower
        && clipped < lower
    {
        clipped = lower;
    }

    if let Some(upper) = interval.upper
        && clipped > upper
    {
        clipped = upper;
    }

    clipped
}

fn cone_bounds(cone: &Cone, rows: usize) -> Result<(usize, usize), ArithmeticError> {
    let first = usize::try_from(cone.first).map_err(|_| ArithmeticError::InvalidValue)?;
    let len = usize::try_from(cone.len).map_err(|_| ArithmeticError::InvalidValue)?;

    if len < 2 {
        return Err(ArithmeticError::InvalidValue);
    }

    let end = first
        .checked_add(len)
        .ok_or(ArithmeticError::InvalidValue)?;

    if end > rows {
        return Err(ArithmeticError::InvalidValue);
    }

    Ok((first, len))
}

fn half<S: Scalar>() -> Result<S, ArithmeticError> {
    let two = S::ONE.add(S::ONE)?;
    S::ONE.div(two)
}

fn max_value<S: Scalar>(left: S, right: S) -> S {
    if right > left { right } else { left }
}

fn normalized<S: Scalar>(amount: S, scale: S) -> Result<S, ArithmeticError> {
    let denominator = S::ONE.add(scale)?;
    amount.div(denominator)
}

fn cone_norm<S: Scalar>(values: &[S]) -> Result<S, ArithmeticError> {
    let mut scale = S::ZERO;

    for &value in values {
        let magnitude = value.abs()?;

        if magnitude > scale {
            scale = magnitude;
        }
    }

    if scale == S::ZERO {
        return Ok(S::ZERO);
    }

    let mut sum = S::WIDE_ZERO;

    for &value in values {
        let unit = value.div(scale)?;
        sum = S::mac(sum, unit, unit)?;
    }

    let root = S::sqrt_sum(sum)?;
    scale.mul(root)
}

/// Projects a slice onto the Lorentz cone in place.
fn project_cone<S: Scalar>(values: &mut [S]) -> Result<(), ArithmeticError> {
    if values.len() < 2 {
        return Err(ArithmeticError::InvalidValue);
    }

    for &value in values.iter() {
        value.validate()?;
    }

    let Some((head, tail)) = values.split_first_mut() else {
        return Err(ArithmeticError::InvalidValue);
    };
    let head_value = *head;
    let norm = cone_norm(tail)?;

    if norm <= head_value {
        return Ok(());
    }

    let negative_head = S::ZERO.sub(head_value)?;

    if norm <= negative_head {
        *head = S::ZERO;

        for value in tail.iter_mut() {
            *value = S::ZERO;
        }

        return Ok(());
    }

    let half = half::<S>()?;
    let new_head = norm.mul(half)?.add(head_value.mul(half)?)?;
    let factor = new_head.div(norm)?;
    *head = new_head;

    for value in tail.iter_mut() {
        let scaled = value.mul(factor)?;
        *value = scaled;
    }

    Ok(())
}

fn cone_distance<S: Scalar>(values: &[S]) -> Result<S, ArithmeticError> {
    if values.len() < 2 {
        return Err(ArithmeticError::InvalidValue);
    }

    let head = *values.first().ok_or(ArithmeticError::InvalidValue)?;
    let tail = values.get(1..).ok_or(ArithmeticError::InvalidValue)?;
    let norm = cone_norm(tail)?;

    if norm <= head {
        return Ok(S::ZERO);
    }

    let negative_head = S::ZERO.sub(head)?;

    if norm <= negative_head {
        return cone_norm(&[head, norm]);
    }

    let difference = norm.sub(head)?;
    let inverse_root_two = half::<S>()?.sqrt()?;
    difference.mul(inverse_root_two)
}

fn primal_residual<
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
>(
    plan: &Plan<S, N, M, A, Q, B>,
    inputs: &Inputs<'_, S, N, M>,
    point: &Point<S, N, M>,
    work: &mut Workspace<S, N, M>,
) -> Result<S, ArithmeticError> {
    let mut worst = S::ZERO;

    for variable in 0..N {
        let value = *point.x.get(variable).ok_or(ArithmeticError::InvalidValue)?;
        let interval = inputs
            .variables
            .get(variable)
            .ok_or(ArithmeticError::InvalidValue)?;

        if let Some(lower) = interval.lower {
            let violation = lower.sub(value)?;

            if violation > S::ZERO {
                let scale = value.abs()?.add(lower.abs()?)?;
                worst = max_value(worst, normalized(violation, scale)?);
            }
        }

        if let Some(upper) = interval.upper {
            let violation = value.sub(upper)?;

            if violation > S::ZERO {
                let scale = value.abs()?.add(upper.abs()?)?;
                worst = max_value(worst, normalized(violation, scale)?);
            }
        }
    }

    let mut cursor = 0_usize;

    for cone in plan.cones() {
        let (first, len) = cone_bounds(cone, M)?;

        if first < cursor {
            return Err(ArithmeticError::InvalidValue);
        }

        for row in cursor..first {
            worst = max_value(worst, box_primal_residual(plan, inputs, point, row)?);
        }

        for row in first..first + len {
            let activity = plan.constraint_activity(row, &point.x)?;
            let offset = *inputs
                .cone_offset
                .get(row)
                .ok_or(ArithmeticError::InvalidValue)?;
            let value = activity.add(offset)?;
            *work
                .activity
                .get_mut(row)
                .ok_or(ArithmeticError::InvalidValue)? = value;
        }

        let (head, tail_norm, distance) = {
            let slice = work
                .activity
                .get(first..first + len)
                .ok_or(ArithmeticError::InvalidValue)?;

            let head = *slice.first().ok_or(ArithmeticError::InvalidValue)?;
            let tail = slice.get(1..).ok_or(ArithmeticError::InvalidValue)?;
            let tail_norm = cone_norm(tail)?;
            let distance = cone_distance(slice)?;
            (head, tail_norm, distance)
        };

        if distance > S::ZERO {
            let scale = head.abs()?.add(tail_norm)?;
            worst = max_value(worst, normalized(distance, scale)?);
        }

        cursor = first + len;
    }

    for row in cursor..M {
        worst = max_value(worst, box_primal_residual(plan, inputs, point, row)?);
    }

    Ok(worst)
}

fn box_primal_residual<
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
>(
    plan: &Plan<S, N, M, A, Q, B>,
    inputs: &Inputs<'_, S, N, M>,
    point: &Point<S, N, M>,
    row: usize,
) -> Result<S, ArithmeticError> {
    let activity = plan.constraint_activity(row, &point.x)?;
    let interval = inputs.rows.get(row).ok_or(ArithmeticError::InvalidValue)?;
    let mut worst = S::ZERO;

    if let Some(lower) = interval.lower {
        let violation = lower.sub(activity)?;

        if violation > S::ZERO {
            let scale = activity.abs()?.add(lower.abs()?)?;
            worst = max_value(worst, normalized(violation, scale)?);
        }
    }

    if let Some(upper) = interval.upper {
        let violation = activity.sub(upper)?;

        if violation > S::ZERO {
            let scale = activity.abs()?.add(upper.abs()?)?;
            worst = max_value(worst, normalized(violation, scale)?);
        }
    }

    Ok(worst)
}

fn dual_residual<
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
>(
    plan: &Plan<S, N, M, A, Q, B>,
    inputs: &Inputs<'_, S, N, M>,
    point: &Point<S, N, M>,
    work: &mut Workspace<S, N, M>,
) -> Result<S, ArithmeticError> {
    let mut worst = S::ZERO;
    let tau = plan.primal_step();
    let sigma = plan.dual_step();

    for variable in 0..N {
        let value = *point.x.get(variable).ok_or(ArithmeticError::InvalidValue)?;
        let interval = inputs
            .variables
            .get(variable)
            .ok_or(ArithmeticError::InvalidValue)?;

        let gradient = plan.gradient(inputs.objective, &point.x, &point.y, variable)?;
        let shifted = value.sub(gradient.mul(tau)?)?;
        let proximal = clip(shifted, interval);
        let residual = value.sub(proximal)?.abs()?;
        let scale = value.abs()?.add(proximal.abs()?)?;
        worst = max_value(worst, normalized(residual, scale)?);
    }

    let mut cursor = 0_usize;

    for cone in plan.cones() {
        let (first, len) = cone_bounds(cone, M)?;

        if first < cursor {
            return Err(ArithmeticError::InvalidValue);
        }

        for row in cursor..first {
            worst = max_value(worst, box_dual_residual(plan, inputs, point, row, sigma)?);
        }

        for row in first..first + len {
            let activity = plan.constraint_activity(row, &point.x)?;
            let offset = *inputs
                .cone_offset
                .get(row)
                .ok_or(ArithmeticError::InvalidValue)?;
            let residual = activity.add(offset)?;
            let shift = residual.mul(sigma)?;
            let value = *point.y.get(row).ok_or(ArithmeticError::InvalidValue)?;
            let shifted = value.sub(shift)?;
            *work
                .activity
                .get_mut(row)
                .ok_or(ArithmeticError::InvalidValue)? = shifted;
        }

        let (shifted_norm, y_norm) = {
            let shifted_slice = work
                .activity
                .get(first..first + len)
                .ok_or(ArithmeticError::InvalidValue)?;
            let shifted_norm = cone_norm(shifted_slice)?;
            let y_slice = point
                .y
                .get(first..first + len)
                .ok_or(ArithmeticError::InvalidValue)?;
            let y_norm = cone_norm(y_slice)?;
            (shifted_norm, y_norm)
        };

        let projected_slice = work
            .activity
            .get_mut(first..first + len)
            .ok_or(ArithmeticError::InvalidValue)?;
        project_cone(projected_slice)?;

        for row in first..first + len {
            let y_value = *point.y.get(row).ok_or(ArithmeticError::InvalidValue)?;
            let projected = *work
                .activity
                .get(row)
                .ok_or(ArithmeticError::InvalidValue)?;
            let difference = y_value.sub(projected)?;
            *work
                .activity
                .get_mut(row)
                .ok_or(ArithmeticError::InvalidValue)? = difference;
        }

        let difference_norm = {
            let difference_slice = work
                .activity
                .get(first..first + len)
                .ok_or(ArithmeticError::InvalidValue)?;
            cone_norm(difference_slice)?
        };

        let scale = shifted_norm.add(y_norm)?;
        worst = max_value(worst, normalized(difference_norm, scale)?);
        cursor = first + len;
    }

    for row in cursor..M {
        worst = max_value(worst, box_dual_residual(plan, inputs, point, row, sigma)?);
    }

    Ok(worst)
}

fn box_dual_residual<
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
>(
    plan: &Plan<S, N, M, A, Q, B>,
    inputs: &Inputs<'_, S, N, M>,
    point: &Point<S, N, M>,
    row: usize,
    sigma: S,
) -> Result<S, ArithmeticError> {
    let activity = plan.constraint_activity(row, &point.x)?;
    let value = *point.y.get(row).ok_or(ArithmeticError::InvalidValue)?;
    let interval = inputs.rows.get(row).ok_or(ArithmeticError::InvalidValue)?;
    let projected = box_dual_value(activity, value, sigma, interval)?;
    let residual = value.sub(projected)?.abs()?;
    let scale = value.abs()?.add(projected.abs()?)?;
    normalized(residual, scale)
}

fn gap_residual<
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
>(
    plan: &Plan<S, N, M, A, Q, B>,
    inputs: &Inputs<'_, S, N, M>,
    point: &Point<S, N, M>,
    work: &mut Workspace<S, N, M>,
) -> Result<S, ArithmeticError> {
    let mut worst = S::ZERO;

    for variable in 0..N {
        let value = *point.x.get(variable).ok_or(ArithmeticError::InvalidValue)?;
        let interval = inputs
            .variables
            .get(variable)
            .ok_or(ArithmeticError::InvalidValue)?;

        let gradient = plan.gradient(inputs.objective, &point.x, &point.y, variable)?;
        let slack = if gradient > S::ZERO {
            match interval.lower {
                Some(lower) => value.sub(lower)?,
                None => value.abs()?,
            }
        } else if gradient < S::ZERO {
            match interval.upper {
                Some(upper) => upper.sub(value)?,
                None => value.abs()?,
            }
        } else {
            S::ZERO
        };

        let product = gradient.abs()?.mul(slack.abs()?)?;
        worst = max_value(worst, normalized(product, product)?);
    }

    let mut cursor = 0_usize;

    for cone in plan.cones() {
        let (first, len) = cone_bounds(cone, M)?;

        if first < cursor {
            return Err(ArithmeticError::InvalidValue);
        }

        for row in cursor..first {
            worst = max_value(worst, box_gap_residual(plan, inputs, point, row)?);
        }

        for row in first..first + len {
            let activity = plan.constraint_activity(row, &point.x)?;
            let offset = *inputs
                .cone_offset
                .get(row)
                .ok_or(ArithmeticError::InvalidValue)?;
            let value = activity.add(offset)?;
            *work
                .activity
                .get_mut(row)
                .ok_or(ArithmeticError::InvalidValue)? = value;
        }

        let (z_norm, y_norm, dot) = {
            let z_slice = work
                .activity
                .get(first..first + len)
                .ok_or(ArithmeticError::InvalidValue)?;
            let z_norm = cone_norm(z_slice)?;
            let y_slice = point
                .y
                .get(first..first + len)
                .ok_or(ArithmeticError::InvalidValue)?;
            let y_norm = cone_norm(y_slice)?;
            let mut dot = S::WIDE_ZERO;

            for row in first..first + len {
                let y_value = *point.y.get(row).ok_or(ArithmeticError::InvalidValue)?;
                let z_value = *work
                    .activity
                    .get(row)
                    .ok_or(ArithmeticError::InvalidValue)?;
                dot = S::mac(dot, y_value, z_value)?;
            }

            (z_norm, y_norm, S::narrow(dot)?.abs()?)
        };

        let product = y_norm.mul(z_norm)?;
        let measure = normalized(dot, product)?;
        worst = max_value(worst, measure);
        cursor = first + len;
    }

    for row in cursor..M {
        worst = max_value(worst, box_gap_residual(plan, inputs, point, row)?);
    }

    Ok(worst)
}

fn box_gap_residual<
    S: Scalar,
    const N: usize,
    const M: usize,
    const A: usize,
    const Q: usize,
    const B: usize,
>(
    plan: &Plan<S, N, M, A, Q, B>,
    inputs: &Inputs<'_, S, N, M>,
    point: &Point<S, N, M>,
    row: usize,
) -> Result<S, ArithmeticError> {
    let activity = plan.constraint_activity(row, &point.x)?;
    let value = *point.y.get(row).ok_or(ArithmeticError::InvalidValue)?;
    let interval = inputs.rows.get(row).ok_or(ArithmeticError::InvalidValue)?;
    let slack = if value > S::ZERO {
        match interval.lower {
            Some(lower) => activity.sub(lower)?,
            None => activity.abs()?,
        }
    } else if value < S::ZERO {
        match interval.upper {
            Some(upper) => upper.sub(activity)?,
            None => activity.abs()?,
        }
    } else {
        S::ZERO
    };

    let product = value.abs()?.mul(slack.abs()?)?;
    normalized(product, product)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plan::Cone;

    fn projection(values: &mut [f64]) {
        project_cone(values).expect("projection succeeds");
    }

    #[test]
    fn cone_projection_keeps_interior_points() {
        let mut point = [2.0_f64, 1.0, 1.0];
        projection(&mut point);
        assert_eq!(point, [2.0, 1.0, 1.0]);
    }

    #[test]
    fn cone_projection_maps_polar_points_to_zero() {
        let mut point = [-2.0_f64, 0.5, -0.5];
        projection(&mut point);
        assert_eq!(point, [0.0, 0.0, 0.0]);
    }

    #[test]
    fn cone_projection_projects_onto_the_boundary() {
        let mut point = [0.0_f64, 3.0, 4.0];
        projection(&mut point);
        assert!((point[0] - 2.5).abs() < 1e-12);
        assert!((point[1] - 1.5).abs() < 1e-12);
        assert!((point[2] - 2.0).abs() < 1e-12);
    }

    #[test]
    fn cone_projection_scales_to_small_and_large_tails() {
        for scale in [1e-30_f64, 1.0, 1e30] {
            let mut point = [0.0, 3.0 * scale, 4.0 * scale];
            projection(&mut point);
            assert!((point[0] / scale - 2.5).abs() < 1e-12);
            assert!((point[1] / scale - 1.5).abs() < 1e-12);
            assert!((point[2] / scale - 2.0).abs() < 1e-12);
        }
    }

    #[test]
    fn cone_distance_uses_both_sides_of_the_boundary() {
        let inside = [2.0_f64, 1.0, 1.0];
        assert_eq!(cone_distance(&inside).expect("distance"), 0.0);

        let behind = [-2.0_f64, 1.0];
        let distance = cone_distance(&behind).expect("distance");
        assert!((distance - 5.0_f64.sqrt()).abs() < 1e-12);

        let beside = [0.0_f64, 2.0];
        let distance = cone_distance(&beside).expect("distance");
        assert!((distance - 2.0_f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn cone_projection_rejects_short_and_non_finite_inputs() {
        assert_eq!(
            project_cone(&mut [1.0_f64]),
            Err(ArithmeticError::InvalidValue)
        );
        assert_eq!(
            project_cone(&mut [f64::NAN, 1.0]),
            Err(ArithmeticError::InvalidValue)
        );
    }

    #[test]
    fn empty_cone_plan_type_is_constructible() {
        let plan = Plan::<f64, 1, 1, 1, 0, 0>::try_new([1], [0], [1.0], [0], [], [], [], 1.0, 1.0)
            .expect("valid plan");

        assert!(plan.cones().is_empty());
        assert_eq!(plan.primal_step(), 1.0);
        assert_eq!(plan.dual_step(), 1.0);
        let _ = Cone { first: 0, len: 2 };
    }
}
