//! Branch and bound with reusable simplex bases.

use super::{
    Bounds, Control, Device, Duration, Instant, Problem, Progress, Settings, SettingsError, Solver,
    Status, auto, certificate, presolve, rounding,
};
use crate::scalar::products::rounded_dot;
use core::fmt;

mod activation;
mod allocation;
mod assignment;
mod backlog;
mod batch;

pub use batch::{BatchError, relaxation_batch};

mod bins;
mod blocks;
mod branching;
mod budget;
mod bundles;
mod capacity;
mod cardinality;
mod chains;
mod conflict;
mod congestion;
mod cover;
mod cuboids;
mod degrees;
mod depots;
mod differences;
mod discount;
mod disjoint;
mod disjunction;
mod dispatch;
mod distance;
mod dive;
mod domains;
mod eliminate;
mod flow;
mod graceful;
mod grid;
mod independent;
mod indicator;

pub use indicator::Indicator;

mod integral;
mod jump;
mod kernel;
mod league;
mod links;
mod load;
mod margins;
mod matching;
mod mir;
mod multicover;
mod neighborhood;
mod network;
mod nodes;
mod nogood;
mod odd_cycle;
mod ordered;
mod overflow;
mod packing;
mod parity;
mod partition;
mod paths;
mod patterns;
mod peak;
mod peak_partition;
mod penalties;
mod periodic;
mod placement;
mod planning;
mod pool;
mod precedence;
mod prices;
mod pricing;
mod products;
mod propagator;
mod proportional;
mod pump;
mod purchases;
mod quota;
mod ramp;
mod recourse;
mod rectangles;
mod reduce;
mod renewal;
mod repair;
mod rins;
mod roster;
mod routes;
mod schedule;
mod set_cover;
mod siblings;
mod slices;
mod spacing;
mod tension;
mod threshold;
mod units;
mod warm;
mod width;

pub use warm::MilpWarmState;

/// Why a mixed-integer solve stopped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MilpStatus {
    /// The incumbent and the global bound agree to the requested tolerance.
    Optimal,
    /// Integer domains are empty or every leaf is infeasible.
    Infeasible,
    /// The search still has open nodes.
    NodeLimit,
    /// The shared relaxation iteration budget was exhausted.
    IterationLimit,
    /// The search reached its wall-clock limit.
    TimeLimit,
    /// The caller cancelled the search through [`Settings::control`].
    Interrupted,
    /// An LP was unbounded. Integer feasibility remains unresolved.
    UnboundedRelaxation,
    /// A relaxation, bound or integer candidate could not be verified.
    NumericalError,
}

/// A feasible mixed-integer point in original coordinates.
#[derive(Clone, Debug)]
pub struct Incumbent {
    /// One value per variable, with exactly integral discrete coordinates.
    pub x: Vec<f64>,
    /// Objective including the offset.
    pub objective: f64,
    /// Largest absolute violation of a row or variable bound.
    pub violation: f64,
}

// A complete presolve answer. Failure to recognize or finish a
// subproblem is distinct from a proof that no feasible point exists.
enum Presolve {
    Optimal(Incumbent),
    Infeasible,
}

/// Algorithm that produced the reported search state.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MilpMethod {
    /// Validation, propagation, exact block decomposition, assignment or root cuts.
    Presolve,
    /// Exact bounded-state dynamic programming on disjoint flow paths.
    FixedChargeFlow(Device),
    /// Exact meet-in-the-middle search over weighted unused capacity.
    BinaryPacking,
    /// Packing into the minimum number of unit-cost bins by total load.
    BinPacking,
    /// Enumerate permutations with lower bounds on pair costs.
    QuadraticAssignment,
    /// Branch and bound using reusable CPU simplex bases.
    BranchAndBound,
}

/// Search progress, including when a limit interrupts the solve.
#[derive(Clone, Debug)]
pub struct MilpSolution {
    /// Method selected for this problem.
    pub method: MilpMethod,
    /// Reason the search ended.
    pub status: MilpStatus,
    /// Best feasible point found, if any.
    pub incumbent: Option<Incumbent>,
    /// Elapsed solver time to the first verified integer point. Later
    /// improvements leave this unchanged. Absent if no point was found.
    pub first_incumbent_time: Option<Duration>,
    /// Lower bound for minimization, upper for maximization, if finite.
    pub best_bound: Option<f64>,
    /// Absolute objective gap divided by max(1, |incumbent objective|).
    pub gap: Option<f64>,
    /// LP solves started, including the root, each round of cuts,
    /// restricted pricing problems and transportation relaxations.
    pub nodes: u64,
    /// Total simplex iterations, sequential crossover pushes, pricing passes,
    /// transport augmentations and projection sweeps.
    /// Root activation charges up to eight propagation sweeps and one
    /// demand pricing pass, including work that yields no stronger bound.
    pub iterations: u64,
    /// Elapsed time including search setup.
    pub solve_time: Duration,
}

/// Input rejected before branch and bound.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MilpError {
    /// The relaxation cannot be solved with these settings.
    Relaxation(SettingsError),
    /// This device only supports the fixed-charge path solver.
    UnsupportedDeviceModel,
    /// A zero-based integer column is missing.
    InvalidColumn(usize),
    /// The hint is incomplete, nonfinite, infeasible, or fractional in an integer column.
    InvalidHint,
    /// The pseudocost reuse threshold must be a finite cosine in [-1, 1].
    InvalidSimilarityThreshold,
    /// A finite integer bound lies beyond ±2⁵³ after reductions.
    InvalidDomain(usize),
    /// The relative gap tolerance must be finite and strictly between zero and one.
    InvalidTolerance,
    /// The zero-based indicator names a missing row, a column that is not an
    /// integer column within `[0, 1]`, or invalid bounds.
    InvalidIndicator(usize),
    /// An enforced side of the zero-based row has an unbounded activity over
    /// the variable bounds, so no finite big-M row can express it.
    UnboundedIndicator(usize),
}

impl fmt::Display for MilpError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Relaxation(error) => error.fmt(f),
            Self::UnsupportedDeviceModel => {
                f.write_str("GPU MILP requires a supported fixed-charge flow model")
            }
            Self::InvalidColumn(j) => write!(f, "integer column {j} is out of range"),
            Self::InvalidHint => {
                f.write_str("MILP hint must be a complete feasible mixed-integer point")
            }
            Self::InvalidSimilarityThreshold => {
                f.write_str("MILP similarity threshold must be finite and in [-1, 1]")
            }
            Self::InvalidDomain(j) => {
                write!(f, "integer column {j} has a finite bound beyond ±2^53")
            }
            Self::InvalidTolerance => f.write_str("MILP tolerance must be between zero and one"),
            Self::InvalidIndicator(k) => {
                write!(
                    f,
                    "indicator {k} needs a row, a binary integer column and valid bounds"
                )
            }
            Self::UnboundedIndicator(row) => {
                write!(
                    f,
                    "unsupported indicator row {row}: its activity is unbounded"
                )
            }
        }
    }
}

impl std::error::Error for MilpError {}

/// A plunge continues into the deepest open sibling while its bound lies
/// within this fraction of the gap above the weakest open bound. SCIP's
/// default `nodeselection/maxplungequot` uses the same quotient.
const PLUNGE: f64 = 0.25;

/// Early nodes available to explore alternatives to a long assignment.
const EARLY_CHOICES: u64 = 256;

struct SavedBasis {
    rows: super::simplex::PartitionBasis,
    sides: Vec<super::simplex::BasisStatus>,
}

struct Branch {
    col: usize,
    value: f64,
    original: (f64, f64),
    sibling: Option<(f64, f64)>,
    saved: Option<Box<SavedBasis>>,
    // The parent's basis, in case the sibling is parked.
    packed: Option<super::simplex::PackedBasis>,
    parent_objective: f64,
    bound: f64,
}

// Deterministic xorshift draws for bounded primal searches.
fn random_index(mut seed: u64) -> impl FnMut(usize) -> usize {
    move |n| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize % n
    }
}

// Include the empty subset even when the mask is empty.
fn subsets(mask: usize) -> impl Iterator<Item = usize> {
    std::iter::successors(Some(mask), move |&m| m.checked_sub(1).map(|k| k & mask))
}

// Keep the native width of hot masks and visit only the selected bits.
#[inline]
fn bits(mut set: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if set == 0 {
            return None;
        }
        let j = set.trailing_zeros() as usize;
        set &= set - 1;
        Some(j)
    })
}

#[inline]
fn wide_bits(mut set: u128) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if set == 0 {
            return None;
        }
        let j = set.trailing_zeros() as usize;
        set &= set - 1;
        Some(j)
    })
}

// These reductions require distinct switches with the full binary domain.
// Recognizers that also accept fixed or general integers check those separately.
fn binary_mask(vars: &Bounds, integers: &[usize]) -> Option<Vec<bool>> {
    let mut mask = vec![false; vars.len()];

    for &j in integers {
        if mask[j] || vars.lower()[j] != 0. || vars.upper()[j] != 1. {
            return None;
        }
        mask[j] = true;
    }
    Some(mask)
}

fn binary(p: &Problem, integers: &[usize]) -> bool {
    let n = p.num_vars();

    if integers.len() != n || !(1..=131072).contains(&n) {
        return false;
    }

    let vars = p.var_bounds();

    // In column order uniqueness is implicit. This check is shared
    // by the independent binary readers, most of which need no map.
    if integers.iter().copied().eq(0..n) {
        return vars
            .lower()
            .iter()
            .zip(vars.upper())
            .all(|(&lo, &hi)| lo == 0. && hi == 1.);
    }

    binary_mask(vars, integers).is_some()
}

fn gap_closed(bound: f64, cost: f64, tolerance: f64) -> bool {
    cost.is_finite() && cost - bound <= tolerance * cost.abs().max(1.)
}

// A point rediscovered by the solver must have the same price as its hint.
fn point_objective(p: &Problem, x: &[f64]) -> f64 {
    let terms = p
        .objective()
        .iter()
        .zip(x)
        .map(|(&c, &v)| [c, v])
        .chain([[p.offset(), 1.]]);

    rounding::rounded_pairs(terms)
}

// Subtract the side before rounding. Otherwise a rejected hint can
// reappear as an apparently feasible point in the LP relaxation.
fn row_distance(p: &Problem, x: &[f64], i: usize, lower: f64, upper: f64) -> f64 {
    row_distance_by(p, |j| x[j], i, lower, upper)
}

fn row_distance_by(
    p: &Problem,
    value: impl Fn(usize) -> f64 + Copy,
    i: usize,
    lower: f64,
    upper: f64,
) -> f64 {
    let (indices, values) = p.constraints().row(i);
    let terms = indices
        .iter()
        .zip(values)
        .map(|(&j, &a)| [a, value(j as usize)]);
    let dot = rounding::FilteredDot::from_terms(terms.clone().filter(|[_, v]| *v != 0.));

    // If every product and addition is exact, subtraction rounds
    // the true slack once. Two distinct binary64 values differ by
    // at least the smallest subnormal, so the sign survives.
    if dot.remainders == 0. {
        let v = dot.dot.sum;
        return (lower - v).max(v - upper).max(0.);
    }
    if let Some(value) = dot.rounded(indices.len())
        && lower < value
        && value < upper
    {
        return 0.;
    }

    for (side, sign) in [(lower, 1.), (upper, -1.)] {
        if side.is_finite() {
            let mut residual = dot;
            residual.add(-side, 1.);

            if let Some(value) = residual.rounded(indices.len() + 1) {
                if sign * value < 0. {
                    return value.abs();
                }
            } else {
                let slack = rounded_dot(
                    terms
                        .clone()
                        .map(|[a, v]| [sign * a, v])
                        .chain([[-sign * side, 1.]]),
                );

                // Strict hints must also reject a negative slack rounded to −0.
                if slack.is_sign_negative() {
                    return (-slack).max(f64::from_bits(1));
                }
            }
        }
    }
    0.
}

pub(super) fn candidate(
    problem: &Problem,
    x: Vec<f64>,
    integers: &[usize],
    tolerance: f64,
) -> Option<Incumbent> {
    candidate_on_rows(problem, problem.row_bounds(), x, integers, tolerance)
}

fn candidate_on_rows(
    problem: &Problem,
    rows: &Bounds,
    mut x: Vec<f64>,
    integers: &[usize],
    tolerance: f64,
) -> Option<Incumbent> {
    take_candidate(problem, rows, &mut x, integers, tolerance)
}

// A rejected point can lend its allocation to the next relaxation.
// Leave ownership with the caller until all feasibility checks pass.
fn take_candidate(
    problem: &Problem,
    rows: &Bounds,
    x: &mut Vec<f64>,
    integers: &[usize],
    tolerance: f64,
) -> Option<Incumbent> {
    let (objective, violation) = assess_point(problem, rows, x, integers, tolerance)?;
    Some(Incumbent {
        x: std::mem::take(x),
        objective,
        violation,
    })
}

// Return cost and violation on borrowed storage. Small searches can
// discard a failed point without allocating an incumbent first.
fn assess_point(
    problem: &Problem,
    rows: &Bounds,
    x: &mut [f64],
    integers: &[usize],
    tolerance: f64,
) -> Option<(f64, f64)> {
    for &j in integers {
        x[j] = x[j].round();
    }

    let vars = problem.var_bounds();
    let mut violation = 0.0_f64;

    for (j, &v) in x.iter().enumerate() {
        let distance = (v - v.clamp(vars.lower()[j], vars.upper()[j])).abs();

        if !distance.is_finite() || distance > tolerance {
            return None;
        }
        violation = violation.max(distance);
    }

    let needs_projection = violation > 0.;
    violation = violation.max(check_rows(problem, rows, |j| x[j], tolerance)?);

    // A small box violation can satisfy a row with a large coefficient.
    // In that case also check the projection onto the box.
    if needs_projection {
        violation = violation.max(check_rows(
            problem,
            rows,
            |j| x[j].clamp(vars.lower()[j], vars.upper()[j]),
            tolerance,
        )?);
    }

    let objective = point_objective(problem, x);

    objective.is_finite().then_some((objective, violation))
}

fn check_rows(
    problem: &Problem,
    rows: &Bounds,
    value: impl Fn(usize) -> f64 + Copy,
    tolerance: f64,
) -> Option<f64> {
    let mut violation = 0.0_f64;

    for i in 0..problem.num_rows() {
        let distance = row_distance_by(problem, value, i, rows.lower()[i], rows.upper()[i]);

        if distance == 0. {
            continue;
        }

        // Scaling can only tighten the tolerance. Only a small,
        // nonzero residual needs a second pass over the coefficients.
        if !distance.is_finite() || distance > tolerance {
            return None;
        }

        let (_, values) = problem.constraints().row(i);
        let scale = values.iter().fold(0.0_f64, |m, a| m.max(a.abs()));

        if distance > tolerance * scale {
            return None;
        }

        violation = violation.max(distance);
    }

    Some(violation)
}

// In uniform set packing, the first primal step can hit many identical
// Harris ratios. Give rows a reproducible order before pricing so that
// later factorization and summation ties use the same order as well.
fn ordered_packing(p: &Problem, integers: &[usize]) -> Option<Problem> {
    let a = p.constraints();
    let m = a.nrows();
    let b = p.row_bounds();

    if m < 128 || integers.len() != p.num_vars() || a.nnz() > 2_000_000 {
        return None;
    }
    let width = a.row(0).0.len();
    let cost = p.objective().first().copied()?;

    if width < 2
        || cost * p.sense().sign() >= 0.
        || !p.objective().iter().all(|&c| c == cost)
        || !b.lower().iter().all(|&v| v == f64::NEG_INFINITY)
        || !b.upper().iter().all(|&v| v == 1.)
        || !(0..m).all(|i| a.row(i).0.len() == width)
        || !a.values().iter().all(|&v| v == 1.)
        || a.col_idx().chunks_exact(width).is_sorted()
        || !binary(p, integers)
    {
        return None;
    }
    // Equal row lengths and unit values leave only column indices to move.
    let mut rows: Vec<_> = a.col_idx().chunks_exact(width).collect();
    rows.sort_unstable();
    let matrix = crate::Csr::from_raw_parts(
        m,
        a.ncols(),
        a.row_ptr().to_vec(),
        rows.concat(),
        a.values().to_vec(),
    )
    .ok()?;
    p.with_linear_rows(matrix, b.clone())
}

// Reduce dominant integer weights before simplex scaling. Otherwise
// normalize extreme rows only when every coefficient and endpoint
// round-trips exactly. Check incumbents on the original rows.
fn equilibrate(problem: &Problem, ids: &[usize]) -> Option<Problem> {
    let mut discrete = Vec::new();
    let mut changed = None;
    let rows = problem.row_bounds();
    let copy = || {
        (
            problem.constraints().clone(),
            rows.lower().to_vec(),
            rows.upper().to_vec(),
        )
    };

    for i in 0..problem.num_rows() {
        let values = problem.constraints().row(i).1;
        let peak = values.iter().fold(0.0_f64, |m, a| m.max(a.abs()));

        if peak >= 2f64.powi(20)
            && !ids.is_empty()
            && values.iter().any(|a| a.abs() < peak / 65536.)
        {
            if discrete.is_empty() {
                discrete.resize(problem.num_vars(), false);

                for &j in ids {
                    discrete[j] = true;
                }
            }
            if let Some((scaled, l, u)) = integral::separate(problem, i, &discrete, peak) {
                let (a, lo, hi) = changed.get_or_insert_with(copy);
                a.row_mut(i).1.copy_from_slice(&scaled);
                lo[i] = l;
                hi[i] = u;
                continue;
            }
        }
        if peak == 0. || (2f64.powi(-20)..=2f64.powi(20)).contains(&peak) {
            continue;
        }
        let shift = (3 - peak.log2().floor() as i32).clamp(-1000, 1000);
        let factor = 2f64.powi(shift);

        if values
            .iter()
            .copied()
            .chain([rows.lower()[i], rows.upper()[i]])
            .all(|v| (v * factor) / factor == v)
        {
            let (a, lo, hi) = changed.get_or_insert_with(copy);
            lo[i] *= factor;
            hi[i] *= factor;

            for v in a.row_mut(i).1 {
                *v *= factor;
            }
        }
    }

    let (a, lo, hi) = changed?;
    problem.with_linear_rows(a, Bounds::new(lo, hi).ok()?)
}

// Most batches add very few entries relative to the parent matrix.
// Reserve the final length before copying so the first push does
// not double the storage while the old basis is still live.
fn copy_prefix<T: Copy>(values: &[T], length: usize) -> Vec<T> {
    let mut buffer = Vec::with_capacity(length);
    buffer.extend_from_slice(values);
    buffer
}

// Consume each row as it is copied so its storage is released
// before constructing the new bounds and updating the basis.
fn extend_upper<C: AsRef<[u32]>, V: AsRef<[f64]>>(
    p: &Problem,
    extra: usize,
    cuts: impl ExactSizeIterator<Item = (C, V, f64)>,
) -> Option<(crate::Csr<f64>, Bounds)> {
    if cuts.len() == 0 {
        return None;
    }

    let a = p.constraints();
    let height = p.num_rows().checked_add(cuts.len())?;
    let entries = a.nnz().checked_add(extra)?;
    u32::try_from(entries).ok()?;

    u32::try_from(height).ok()?;

    let mut ptr = copy_prefix(a.row_ptr(), height + 1);
    let mut indices = copy_prefix(a.col_idx(), entries);
    let mut values = copy_prefix(a.values(), entries);
    let mut upper = copy_prefix(p.row_bounds().upper(), height);

    for (cols, weights, rhs) in cuts {
        if cols.as_ref().len() != weights.as_ref().len() {
            return None;
        }

        upper.push(rhs);
        indices.extend_from_slice(cols.as_ref());
        values.extend_from_slice(weights.as_ref());
        ptr.push(u32::try_from(indices.len()).ok()?);
    }
    let matrix = crate::Csr::from_raw_parts(height, p.num_vars(), ptr, indices, values).ok()?;
    let mut lower = copy_prefix(p.row_bounds().lower(), height);
    lower.resize(height, f64::NEG_INFINITY);
    Some((matrix, Bounds::new(lower, upper).ok()?))
}

// A root cut round either appends basic activities or drops basic
// activities with zero prices. Validate all changes before committing
// the new relaxation. No branch or sibling still needs the old factor.
fn revise_rows(
    solver: &mut Solver,
    matrix: crate::Csr<f64>,
    rows: Bounds,
    keep: Option<&[bool]>,
) -> Option<()> {
    let problem = solver.problem().with_linear_rows(matrix, rows)?;
    auto::validate_lp(&problem, &solver.settings).ok()?;

    let old = std::mem::replace(&mut solver.backend, super::Backend::Auto);
    let super::Backend::Simplex(simplex) = old else {
        solver.backend = old;
        return None;
    };

    solver.problem = problem;
    solver.backend = super::Backend::Simplex(simplex.revise_rows(&solver.problem, keep));
    Some(())
}

// A constant objective makes every feasible point optimal. Try the
// balanced point on this node's box, then project onto the row intervals
// without moving fixed variables. Failure says nothing about feasibility.
// All sweeps, including unsuccessful attempts, consume the shared budget.
fn feasible_node(
    solver: &Solver,
    iterations: &mut u64,
    limit: u64,
    stop: impl Fn() -> bool,
) -> Option<super::Solution> {
    let start = Instant::now();
    let p = solver.problem();
    let mut point = super::face::balanced(p, &stop)?;

    if stop() {
        return None;
    }

    if let Some(lp) = solver.accept(&point, 0, start) {
        return Some(lp);
    }

    let b = p.var_bounds();
    let inv = b
        .lower()
        .iter()
        .zip(b.upper())
        .map(|(l, h)| f64::from(l < h))
        .collect::<Vec<_>>();

    // Leave at least one iteration for simplex on fallback.
    let sweeps = (limit - *iterations - 1).min(32);

    for k in 1..=sweeps {
        if stop() {
            return None;
        }

        super::simplex::project_rows(p, &mut point.x, &inv);
        *iterations += 1;

        if (k % 4 == 0 || k == sweeps)
            && let Some(lp) = solver.accept(&point, 0, start)
        {
            return Some(lp);
        }
    }
    None
}

struct Instance<'a> {
    problem: &'a Problem,
    integer_columns: &'a [usize],
    indicators: &'a [Indicator],
    start: Instant,
}

impl<'a> Instance<'a> {
    fn new(
        problem: &'a Problem,
        integer_columns: &'a [usize],
        indicators: &'a [Indicator],
    ) -> Result<Self, MilpError> {
        let start = Instant::now();

        if !indicators.is_empty() {
            indicator::validate(problem, integer_columns, indicators)?;
        }

        Ok(Self {
            problem,
            integer_columns,
            indicators,
            start,
        })
    }

    fn checked_hint(&self, x: &[f64]) -> Result<Incumbent, MilpError> {
        let Self {
            problem,
            integer_columns,
            indicators,
            ..
        } = *self;

        if let Some(&j) = integer_columns.iter().find(|&&j| j >= problem.num_vars()) {
            return Err(MilpError::InvalidColumn(j));
        }

        if x.len() != problem.num_vars()
            || x.iter().any(|v| !v.is_finite())
            || integer_columns.iter().any(|&j| x[j].fract() != 0.)
        {
            return Err(MilpError::InvalidHint);
        }

        let rows = problem.row_bounds();
        let vars = problem.var_bounds();
        let inside = |i, lower, upper| row_distance(problem, x, i, lower, upper) == 0.;

        if x.iter()
            .enumerate()
            .any(|(j, &v)| v < vars.lower()[j] || v > vars.upper()[j])
            || !(0..problem.num_rows()).all(|i| inside(i, rows.lower()[i], rows.upper()[i]))
            || indicators.iter().any(|gate| {
                x[gate.column] == f64::from(gate.value) && !inside(gate.row, gate.lower, gate.upper)
            })
        {
            return Err(MilpError::InvalidHint);
        }

        let objective = point_objective(problem, x);

        if !objective.is_finite() {
            return Err(MilpError::InvalidHint);
        }

        Ok(Incumbent {
            x: x.to_vec(),
            objective,
            violation: 0.,
        })
    }
}

/// Solves a linear program with discrete columns.
///
/// To supply a feasible point, use [`solve_milp_with_hint`]. For a sequence
/// of related models, [`MilpWarmState`] checks and reprices recent points.
///
/// The CPU recognizes small fixed-charge flow paths and can solve
/// bounded integer blocks linked by up to three shared constraints
/// by enumerating local plans before branch and bound. Native Wgpu and
/// CUDA devices support only fixed-charge paths, using exact u32
/// dynamic programming and a host feasibility check.
/// Each period links production to a binary switch and carries inventory
/// to the next period. Native GPU paths allow at most 128 inventory levels.
/// CPU paths can use up to 4,194,304 period and inventory combinations
/// and can also recover a single path from cumulative production balances.
/// Demands, capacities and prices must be small nonnegative integers.
/// The production planning benchmark describes both forms.
///
/// Pass the zero-based indices from [`crate::MpsModel::integer_columns`].
/// Repeated indices count once, in order of first occurrence.
/// The search shares the time and iteration limits across nodes. The relative
/// gap target is `settings.tolerance`. LP tolerance and absolute feasibility
/// tolerance are capped at 1e-8. Bounds and feasibility are numerical.
/// With the `threads` feature the CPU can evaluate up to six candidate
/// relaxations concurrently. Each simplex solve uses one thread. Probe
/// solves and neighborhood searches count toward the shared limits.
///
/// # Errors
///
/// Requires f64 settings, tolerance in (0, 1), and finite integer
/// bounds within ±2⁵³ after propagation and finite-domain reductions,
/// otherwise [`MilpError::InvalidDomain`]. Integer and continuous bounds
/// can be infinite. One-sided domains can be restricted if every solution
/// has a representative at least as good in the finite box. Unsupported
/// GPU models return [`MilpError::UnsupportedDeviceModel`].
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, Problem, Settings, MilpStatus, solve_milp};
/// let a = Csr::from_triplets(1, 1, [(0, 0, 2.)])?;
/// let p = Problem::maximize(vec![1.], a, Bounds::at_most(vec![5.])?,
///     Bounds::new(vec![0.], vec![4.])?)?;
/// let result = solve_milp(&p, &[0], Settings::default(), 100)?;
/// assert_eq!(result.status, MilpStatus::Optimal);
/// assert_eq!(result.incumbent.unwrap().x, [2.]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn solve_milp(
    problem: &Problem,
    integer_columns: &[usize],
    settings: Settings,
    node_limit: u64,
) -> Result<MilpSolution, MilpError> {
    solve_milp_with_hint(problem, integer_columns, settings, node_limit, None)
}

/// Solves a MILP with an optional feasible point in original column order.
///
/// Pass `None` for a cold solve. The solver checks each supplied point with
/// zero feasibility tolerance and recomputes its objective with the current
/// costs and offset. A previous solution with a nonzero residual can fail
/// this check. The solver keeps the better of the hint and any point found
/// during presolve. Proving optimality still requires an independent bound.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, MilpStatus, Problem, Settings, solve_milp, solve_milp_with_hint};
/// let a = Csr::from_triplets(1, 1, [(0, 0, 2.)])?;
/// let mut p = Problem::maximize(vec![1.], a, Bounds::at_most(vec![5.])?,
///     Bounds::new(vec![0.], vec![4.])?)?;
/// let first = solve_milp(&p, &[0], Settings::default(), 100)?;
/// p.set_objective(vec![2.])?;
/// let hint = first.incumbent.as_ref().map(|point| point.x.as_slice());
/// let next = solve_milp_with_hint(&p, &[0], Settings::default(), 0, hint)?;
/// assert_eq!(next.status, MilpStatus::NodeLimit);
/// assert_eq!(next.incumbent.map(|point| point.objective), Some(4.));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns the errors of [`solve_milp`] or [`MilpError::InvalidHint`] if the
/// point has a wrong length, a nonfinite value or objective, a fractional
/// integer coordinate, or any violation.
pub fn solve_milp_with_hint(
    problem: &Problem,
    integer_columns: &[usize],
    settings: Settings,
    node_limit: u64,
    hint: Option<&[f64]>,
) -> Result<MilpSolution, MilpError> {
    solve_milp_with_indicators_and_hint(problem, integer_columns, &[], settings, node_limit, hint)
}

/// Solves a mixed-integer program whose indicator rows hold only while a
/// binary column takes one value.
///
/// To supply a feasible point, use [`solve_milp_with_indicators_and_hint`].
///
/// Fixed switches enforce or drop the row directly. For a variable switch,
/// each finite side becomes a big-M inequality rounded outwards using the
/// other variables' bounds. Unconditional rows can tighten endpoints
/// or fix switches. An auxiliary complement can keep the active side
/// representable. Free rows are left out, and the search runs as in
/// [`solve_milp`]. The incumbent is then checked against the indicator rows
/// themselves, and its objective and violation refer to `problem`. If only
/// the big-M rows accept it, the solve ends with
/// [`MilpStatus::NumericalError`] and no incumbent. Without indicators this
/// is [`solve_milp`].
///
/// # Errors
///
/// Returns the errors of [`solve_milp`], [`MilpError::InvalidIndicator`]
/// for an indicator with a missing row, a column that is not an integer
/// column within `[0, 1]`, or invalid bounds, and
/// [`MilpError::UnboundedIndicator`] when an enforced side has no finite
/// activity bound.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, Indicator, MilpStatus, Problem, Settings, solve_milp_with_indicators};
/// // Maximize x − z for x in [0, 4] and binary z, where x ≤ 1 holds while z = 0.
/// let a = Csr::from_triplets(1, 2, [(0, 0, 1.)])?;
/// let vars = Bounds::new(vec![0., 0.], vec![4., 1.])?;
/// let p = Problem::maximize(vec![1., -1.], a, Bounds::free(1), vars)?;
/// let cap = Indicator { row: 0, column: 1, value: false, lower: f64::NEG_INFINITY, upper: 1. };
/// let result = solve_milp_with_indicators(&p, &[1], &[cap], Settings::default(), 100)?;
/// assert_eq!(result.status, MilpStatus::Optimal);
/// assert_eq!(result.incumbent.unwrap().x, [4., 1.]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn solve_milp_with_indicators(
    problem: &Problem,
    integer_columns: &[usize],
    indicators: &[Indicator],
    settings: Settings,
    node_limit: u64,
) -> Result<MilpSolution, MilpError> {
    solve_milp_with_indicators_and_hint(
        problem,
        integer_columns,
        indicators,
        settings,
        node_limit,
        None,
    )
}

/// Solves an indicator MILP with a point checked against every active indicator.
///
/// The same zero-tolerance checks as [`solve_milp_with_hint`] apply to the
/// original variables and active rows. The solver constructs any auxiliary
/// columns internally. Pass `None` for a cold solve.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, Indicator, Problem, Settings, solve_milp_with_indicators_and_hint};
/// let a = Csr::from_triplets(1, 2, [(0, 0, 1.)])?;
/// let p = Problem::maximize(vec![1., -1.], a, Bounds::free(1),
///     Bounds::new(vec![0., 0.], vec![4., 1.])?)?;
/// let cap = Indicator { row: 0, column: 1, value: false, lower: f64::NEG_INFINITY, upper: 1. };
/// let result = solve_milp_with_indicators_and_hint(
///     &p, &[1], &[cap], Settings::default(), 0, Some(&[4., 1.]))?;
/// assert_eq!(result.incumbent.map(|point| point.objective), Some(3.));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns the errors of [`solve_milp_with_indicators`] and [`solve_milp_with_hint`].
/// A point that violates an active indicator returns [`MilpError::InvalidHint`].
pub fn solve_milp_with_indicators_and_hint(
    problem: &Problem,
    integer_columns: &[usize],
    indicators: &[Indicator],
    settings: Settings,
    node_limit: u64,
    hint: Option<&[f64]>,
) -> Result<MilpSolution, MilpError> {
    let instance = Instance::new(problem, integer_columns, indicators)?;
    let hint = hint.map(|x| instance.checked_hint(x)).transpose()?;
    solve(&instance, settings, node_limit, hint, None)
}

fn solve(
    instance: &Instance<'_>,
    mut settings: Settings,
    node_limit: u64,
    mut hint: Option<Incumbent>,
    learning: Option<warm::Learning<'_>>,
) -> Result<MilpSolution, MilpError> {
    let Instance {
        problem,
        integer_columns,
        indicators,
        start,
    } = *instance;

    let control = settings.control.take();
    settings.control = control.as_ref().map(Control::nested);
    let first = hint.as_ref().map(|_| start.elapsed());
    let sign = problem.sense().sign();
    let cutoff = hint.as_ref().map(|p| p.objective);

    if let Some(control) = &control {
        control.report(Progress {
            incumbent: cutoff,
            ..Progress::default()
        });
    }

    let report = |mut progress: Progress| {
        if let Some(control) = &control {
            if let Some(cost) = cutoff
                && progress
                    .incumbent
                    .is_none_or(|old| sign * cost < sign * old)
            {
                progress.incumbent = Some(cost);
            }
            control.report_milp(progress, sign, start);
        }
    };

    let tolerance = settings.tolerance.min(1e-8);
    let reformulated;
    let prepare = indicators.is_empty() && node_limit > 0 && settings.iteration_limit > 0;
    // A translated integer origin would turn a proportional identity into
    // an affine row. Recover the shared column first.
    let copies = if prepare {
        reduce::aliases(problem, integer_columns, || settings.expired(start))
    } else {
        None
    };

    let mut restricted;
    let (base, ids, seed, learning) = if let Some(r) = &copies {
        restricted = hint.as_ref().and_then(|point| r.restrict(point));
        (
            &r.problem,
            r.integers.as_slice(),
            &mut restricted,
            learning.map(|l| l.reduced(&r.columns)),
        )
    } else {
        (problem, integer_columns, &mut hint, learning)
    };

    let cold = copies.is_none() && seed.is_none() && learning.is_none();
    let translated = if prepare && (!cold || reduce::translate_early(base, ids)) {
        // A private step can start at any integer. An exact vertex in
        // the original coordinates saves a copy of every bound and row.
        // Leave device and thread normalization to search.
        if cold
            && base.num_vars() <= penalties::vertices::MAX_COLUMNS
            && validate_search(base, &settings).is_ok()
            && let Some(point) =
                penalties::vertices::solve(base, ids, || fraction_spent(&settings, start, 5))
            && !settings.expired(start)
        {
            let elapsed = start.elapsed();
            let mut result =
                MilpSolution::presolve(MilpStatus::Optimal, elapsed).presolved(point, elapsed);
            report(result.progress());
            result.solve_time = start.elapsed();
            return Ok(result);
        }

        reduce::translate(
            base,
            ids,
            seed.as_ref().map(|s| s.x.as_slice()),
            tolerance,
            || settings.expired(start),
        )
    } else {
        None
    };

    let model = if let Some(model) = &translated {
        if let Some(point) = seed.as_mut() {
            reduce::move_point(base, model, &mut point.x);
        }

        model
    } else if indicators.is_empty() {
        base
    } else {
        reformulated = match indicator::reformulate(problem, indicators, seed.as_mut(), || {
            settings.expired(start)
        }) {
            Err(MilpError::UnboundedIndicator(_)) if settings.expired(start) => {
                let status = if settings.cancelled() {
                    MilpStatus::Interrupted
                } else {
                    MilpStatus::TimeLimit
                };

                let mut stopped = MilpSolution::presolve(status, start.elapsed());
                stopped.incumbent = hint;
                stopped.first_incumbent_time = first;
                return Ok(stopped);
            }
            result => result?,
        };
        &reformulated
    };

    // Undo copies and a coarse price column together. Keep the
    // regular path for warm starts in the caller's coordinates.
    let combined = if copies.is_some() && cutoff.is_none() && learning.is_none() {
        reduce::project_discrete_total(model, ids, tolerance, || settings.expired(start))
    } else {
        None
    };

    let setup = start.elapsed();
    let mut child = settings.clone();
    child.time_limit = if copies.is_some() || translated.is_some() {
        reduce::search_time(problem, integer_columns, &settings, start)
    } else {
        settings.time_limit.map(|t| t.saturating_sub(setup))
    };
    let gates = (!indicators.is_empty() && problem.num_vars() == model.num_vars())
        .then_some((problem, indicators));

    let (active, columns) = combined
        .as_ref()
        .map_or((model, ids), |r| (&r.problem, r.integers.as_slice()));

    let mut result = search(
        active,
        columns,
        child,
        node_limit,
        &report,
        Origin::Original {
            project: combined.is_none(),
            indicators: gates,
            hint: seed.as_ref(),
            learning: learning.filter(|_| base.num_vars() == model.num_vars()),
        },
    )
    .map_err(|mut error| {
        for r in [&combined, &copies].into_iter().flatten() {
            error = r.expand_error(error);
        }
        error
    })?;

    if result.status == MilpStatus::TimeLimit && control.as_ref().is_some_and(Control::is_cancelled)
    {
        result.status = MilpStatus::Interrupted;
    }

    if translated.is_some()
        && copies.is_none()
        && let Some(seed) = &mut hint
    {
        reduce::move_point(model, problem, &mut seed.x);
    }

    result = if copies.is_some() || translated.is_some() {
        result.postsolve_projection(
            start,
            setup,
            problem,
            integer_columns,
            &settings,
            |mut x, cost| {
                let base = copies.as_ref().map_or(problem, |q| &q.problem);

                if let Some(r) = combined {
                    x = r.expand_at(translated.as_ref().unwrap_or(base), x, Some(cost));
                }

                if let Some(translated) = &translated
                    && reduce::move_point(translated, base, &mut x)
                {
                    *cost = point_objective(base, &x);
                }
                match copies {
                    Some(q) => q.expand_at(problem, x, Some(cost)),
                    None => x,
                }
            },
        )
    } else {
        result.postsolve(start, setup, |mut point| {
            if indicators.is_empty() {
                return Some(point);
            }

            point.x.truncate(problem.num_vars());
            indicator::verify(problem, integer_columns, indicators, point.x, tolerance)
        })
    };

    if let Some(mut seed) = hint {
        result.first_incumbent_time = first;

        if result.status == MilpStatus::Infeasible
            || result
                .best_bound
                .is_some_and(|bound| sign * bound > sign * seed.objective)
        {
            result.status = MilpStatus::NumericalError;
            result.best_bound = None;
            result.gap = None;
        }

        if result
            .incumbent
            .as_ref()
            .is_none_or(|p| sign * seed.objective < sign * p.objective)
        {
            seed.x.truncate(problem.num_vars());
            result.gap = result
                .best_bound
                .map(|b| (seed.objective - b).abs() / seed.objective.abs().max(1.));

            result.incumbent = Some(seed);
        }
    }

    report(result.progress());

    if result.status == MilpStatus::NumericalError
        && let Some(control) = &control
    {
        control.clear_gap_times();
    }

    result.solve_time = start.elapsed();

    Ok(result)
}

impl MilpSolution {
    fn presolve(status: MilpStatus, solve_time: Duration) -> Self {
        Self {
            method: MilpMethod::Presolve,
            status,
            incumbent: None,
            first_incumbent_time: None,
            best_bound: None,
            gap: None,
            nodes: 0,
            iterations: 0,
            solve_time,
        }
    }

    // Only replace an incumbent by a strictly better checked point
    // consistent with the current minimization bound.
    fn improves(&self, point: &Incumbent, sign: f64, bound: f64) -> bool {
        let cost = sign * point.objective;
        cost >= bound
            && self
                .incumbent
                .as_ref()
                .is_none_or(|old| cost < sign * old.objective)
    }

    fn set_incumbent(&mut self, point: Incumbent, start: Instant) {
        self.first_incumbent_time
            .get_or_insert_with(|| start.elapsed());
        self.incumbent = Some(point);
    }

    // Keep the method, any earlier incumbent time and the work spent
    // proving optimality before entering the main tree.
    fn presolved(mut self, point: Incumbent, elapsed: Duration) -> Self {
        self.status = MilpStatus::Optimal;
        self.best_bound = Some(point.objective);
        self.gap = Some(0.);
        self.incumbent = Some(point);
        self.first_incumbent_time.get_or_insert(elapsed);
        self.solve_time = elapsed;
        self
    }

    fn finish_presolve(
        mut self,
        status: MilpStatus,
        sign: f64,
        bound: f64,
        elapsed: Duration,
    ) -> Self {
        self.status = status;
        self.solve_time = elapsed;
        let cost = self.incumbent.as_ref().map(|p| sign * p.objective);

        if bound.is_finite() && cost.is_none_or(|value| bound <= value) {
            self.best_bound = Some(sign * bound);
            self.gap = cost.map(|value| (value - bound) / value.abs().max(1.));
        }

        self
    }

    // A free cost variable can skip the projected value when adding
    // an offset. Check both the reconstructed price and its distance
    // from the original bound before accepting an adjacent value.
    fn postsolve_projection(
        self,
        start: Instant,
        setup: Duration,
        problem: &Problem,
        integers: &[usize],
        settings: &Settings,
        expand: impl FnOnce(Vec<f64>, &mut f64) -> Vec<f64>,
    ) -> Self {
        let tolerance = settings.tolerance.min(1e-8);
        let bound = self.best_bound;
        let optimal = self.status == MilpStatus::Optimal;

        let limited = matches!(
            self.status,
            MilpStatus::NodeLimit | MilpStatus::IterationLimit
        ) || (self.status == MilpStatus::TimeLimit
            && settings.time_limit.is_some()
            && !settings.expired(start));

        let mut replaced = false;
        let mut adjusted = false;
        let mut answer = self.postsolve(start, setup, |point| {
            let mut cost = point.objective;
            let mut x = expand(point.x, &mut cost);
            let stop = || settings.expired(start);
            let restored =
                take_candidate(problem, problem.row_bounds(), &mut x, integers, tolerance)
                    .or_else(|| repair::balance(problem, integers, &mut x, tolerance));
            let restored = match restored {
                Some(point) => point,
                None if optimal => repair::projected(problem, integers, x, tolerance, stop)?,
                // A different integer assignment can salvage a point at
                // a work limit. It must still respect the search bound.
                None if limited => {
                    let point = reduce::alternate(problem, integers, x, tolerance, stop)?;

                    if bound.is_some_and(|b| problem.sense().sign() * (point.objective - b) < 0.) {
                        return None;
                    }

                    replaced = true;
                    adjusted = true;

                    return Some(point);
                }
                None => return None,
            };

            if restored.objective != cost {
                return None;
            }

            if cost != point.objective {
                let limit = tolerance * cost.abs().max(1.);
                let fits = |other: f64| {
                    let distance = problem.sense().sign() * (cost - other);
                    distance >= 0. && distance <= limit
                };

                if !fits(point.objective) || optimal && !fits(bound?) {
                    return None;
                }

                adjusted = true;
            }

            Some(restored)
        });

        if replaced {
            answer.first_incumbent_time = Some(answer.solve_time);
        }

        if adjusted && let Some(point) = &answer.incumbent {
            answer.gap = bound.map(|b| (point.objective - b).abs() / point.objective.abs().max(1.));
        }

        answer
    }

    fn postsolve(
        mut self,
        start: Instant,
        setup: Duration,
        expand: impl FnOnce(Incumbent) -> Option<Incumbent>,
    ) -> Self {
        if let Some(point) = self.incumbent.take() {
            self.incumbent = expand(point);

            if self.incumbent.is_none() {
                self.status = MilpStatus::NumericalError;
                self.first_incumbent_time = None;
                self.gap = None;
            } else if let Some(time) = &mut self.first_incumbent_time {
                *time += setup;
            }
        }
        self.solve_time = start.elapsed();
        self
    }

    fn progress(&self) -> Progress {
        Progress {
            iterations: self.iterations,
            nodes: self.nodes,
            incumbent: self.incumbent.as_ref().map(|p| p.objective),
            best_bound: self.best_bound,
            ..Progress::default()
        }
    }
}

enum Origin<'a> {
    Original {
        project: bool,
        indicators: Option<(&'a Problem, &'a [Indicator])>,
        hint: Option<&'a Incumbent>,
        learning: Option<warm::Learning<'a>>,
    },
    Reduced {
        // A structural retry may already have run pricing LPs on
        // the same rows before fixed columns were substituted.
        priced: bool,
        hint: Option<&'a Incumbent>,
        learning: Option<warm::Learning<'a>>,
    },
    Ordered(&'a units::Ordered),
    Projection,
    // Try the same structural solvers in exact row units without
    // starting a second branch-and-bound tree.
    Recognition,
    Neighborhood(Incumbent),
}

fn project_prices(
    lp: &Problem,
    settings: &Settings,
    start: Instant,
    node_limit: u64,
    result: &mut MilpSolution,
) -> Option<super::Solution> {
    let cap = Duration::from_millis(100);
    let remaining = settings
        .time_limit
        .map_or(cap, |t| t.saturating_sub(start.elapsed()).min(cap));

    if remaining.is_zero()
        || settings.cancelled()
        || result.nodes >= node_limit
        || result.iterations >= settings.iteration_limit
    {
        return None;
    }

    let mut solver = Solver::new_simplex(
        lp,
        Settings {
            tolerance: 1e-8,
            iteration_limit: (settings.iteration_limit - result.iterations).min(2000),
            time_limit: Some(remaining),
            control: settings.control.clone(),
            ..Settings::default()
        },
    )
    .ok()?;

    result.nodes += 1;
    let solution = solver.solve();
    result.iterations += solution.iterations;
    Some(solution)
}

fn validate_search(problem: &Problem, settings: &Settings) -> Result<(), MilpError> {
    auto::validate_lp(problem, settings).map_err(MilpError::Relaxation)?;

    if settings.tolerance >= 1.0 {
        return Err(MilpError::InvalidTolerance);
    }
    Ok(())
}

fn fraction_spent(settings: &Settings, start: Instant, divisor: u32) -> bool {
    settings.cancelled()
        || settings
            .time_limit
            .is_some_and(|t| start.elapsed() >= t / divisor)
}

fn search(
    problem: &Problem,
    integer_columns: &[usize],
    settings: Settings,
    node_limit: u64,
    report: &dyn Fn(Progress),
    origin: Origin<'_>,
) -> Result<MilpSolution, MilpError> {
    use MilpStatus::*;

    let start = Instant::now();

    let device = settings.device;
    let mut settings = settings;

    if matches!(device, Device::Wgpu | Device::Cuda) {
        settings.device = Device::Cpu;
    }

    let threads = settings.threads;

    if device == Device::Cpu && threads > 1 {
        if !cfg!(feature = "threads") {
            return Err(MilpError::Relaxation(SettingsError::ThreadsUnavailable));
        }

        settings.threads = 1;
    }

    validate_search(problem, &settings)?;

    let ordered_cover = match &origin {
        Origin::Ordered(order) => Some(*order),
        _ => None,
    };

    let main_tree = ordered_cover.is_some()
        || matches!(origin, Origin::Original { .. } | Origin::Reduced { .. });

    let recognition = matches!(origin, Origin::Recognition);

    let earlier_pricing = matches!(origin, Origin::Reduced { priced: true, .. });
    let original_search = recognition || matches!(origin, Origin::Original { .. });

    let project = matches!(origin, Origin::Original { project: true, .. });
    let (indicators, hint, incumbent, mut learning) = match origin {
        Origin::Original {
            indicators,
            hint,
            learning,
            ..
        } => (indicators, hint, None, learning),
        Origin::Reduced { hint, learning, .. } => (None, hint, None, learning),
        Origin::Projection | Origin::Recognition | Origin::Ordered(_) => (None, None, None, None),
        Origin::Neighborhood(point) => (None, None, Some(point), None),
    };

    let nested = incumbent.is_some();
    let mut result = MilpSolution::presolve(Infeasible, Duration::ZERO);
    result.incumbent = incumbent;

    let unique;
    let integer_columns = if integer_columns
        .last()
        .is_none_or(|&j| j < problem.num_vars())
        && integer_columns.windows(2).all(|pair| pair[0] < pair[1])
    {
        integer_columns
    } else {
        if let Some(&j) = integer_columns.iter().find(|&&j| j >= problem.num_vars()) {
            return Err(MilpError::InvalidColumn(j));
        }

        let mut seen = vec![false; problem.num_vars()];
        unique = integer_columns
            .iter()
            .copied()
            .filter(|&j| !std::mem::replace(&mut seen[j], true))
            .collect::<Vec<_>>();
        &unique
    };

    let expired = || settings.expired(start);
    let fraction_expired = |divisor| fraction_spent(&settings, start, divisor);

    if expired() || node_limit == 0 || settings.iteration_limit == 0 {
        result.status = if expired() {
            TimeLimit
        } else if node_limit == 0 {
            NodeLimit
        } else {
            IterationLimit
        };

        result.solve_time = start.elapsed();
        return Ok(result);
    }

    if device == Device::Cpu
        && (main_tree || recognition)
        && indicators.is_none()
        && let Some(point) = paths::branch::solve(problem, integer_columns, || fraction_expired(5))
            .or_else(|| paths::choices::solve(problem, integer_columns, || fraction_expired(2)))
            .or_else(|| ramp::profiles(problem, integer_columns, || fraction_expired(5)))
        && !expired()
    {
        return Ok(result.presolved(point, start.elapsed()));
    }

    let flow = flow::Flow::recognize(problem, integer_columns, device, expired);

    if expired() {
        result.status = TimeLimit;
        result.solve_time = start.elapsed();
        return Ok(result);
    }

    if let Some(flow) = flow {
        result.method = MilpMethod::FixedChargeFlow(device);
        flow.solve(problem, integer_columns, &mut result, device, expired)?;
        result.first_incumbent_time = result.incumbent.as_ref().map(|_| start.elapsed());
        result.solve_time = start.elapsed();
        return Ok(result);
    }

    if device != Device::Cpu {
        return Err(MilpError::UnsupportedDeviceModel);
    }

    if let Some((p, gates)) = indicators
        && let Some(point) = indicator::trial(p, integer_columns, gates, expired)
        && point.violation == 0.
    {
        return Ok(result.presolved(point, start.elapsed()));
    }

    let shared = if (main_tree || recognition) && indicators.is_none() {
        match flow::shared_inventory(
            problem,
            integer_columns,
            &mut result,
            settings.iteration_limit,
            || fraction_expired(5),
        ) {
            Some((lower, Some(point))) if lower == point.objective => {
                return Ok(result.presolved(point, start.elapsed()));
            }
            answer => answer,
        }
    } else {
        None
    };

    if original_search
        && indicators.is_none()
        && result.incumbent.is_none()
        && let Some(point) =
            penalties::vertices::solve(problem, integer_columns, || fraction_expired(5)).or_else(
                || penalties::groups::solve(problem, integer_columns, || fraction_expired(5)),
            )
        && !expired()
    {
        return Ok(result.presolved(point, start.elapsed()));
    }

    if indicators.is_none()
        && let Some(point) =
            cardinality::cover::solve(problem, integer_columns, || fraction_expired(5))
        && !expired()
    {
        return Ok(result.presolved(point, start.elapsed()));
    }

    if indicators.is_none()
        && let Some(outcome) = cardinality::select(
            problem,
            integer_columns,
            settings.iteration_limit,
            settings.tolerance.min(1e-8),
            &|| fraction_expired(5),
        )
        .or_else(|| {
            if (!main_tree && !recognition) || earlier_pricing || shared.is_some() {
                return None;
            }

            routes::loads::solve(
                problem,
                integer_columns,
                settings.tolerance.min(1e-8),
                (node_limit, settings.iteration_limit),
                &mut result,
                || fraction_expired(3),
            )
        })
    {
        match outcome {
            Presolve::Optimal(point) => {
                return Ok(result.presolved(point, start.elapsed()));
            }
            Presolve::Infeasible if result.incumbent.is_none() && hint.is_none() => {
                result.status = Infeasible;
                result.solve_time = start.elapsed();
                return Ok(result);
            }
            Presolve::Infeasible => {}
        }
    }

    if (main_tree || recognition)
        && indicators.is_none()
        && learning.is_none()
        && let Some(point) =
            purchases::solve(problem, integer_columns, settings.iteration_limit, || {
                fraction_expired(5)
            })
        && !expired()
    {
        return Ok(result.presolved(point, start.elapsed()));
    }

    if let Some(order) = ordered_cover
        && let Some(point) = order.minimum(expired)
        && !expired()
    {
        return Ok(result.presolved(point, start.elapsed()));
    }

    if original_search
        && indicators.is_none()
        && hint.is_none()
        && learning.is_none()
        && let Some(point) = units::binary_selection(problem, integer_columns, expired)
        && !expired()
    {
        return Ok(result.presolved(point, start.elapsed()));
    }

    let ordered = if original_search && indicators.is_none() {
        ordered_packing(problem, integer_columns)
    } else {
        None
    };

    let problem = ordered.as_ref().unwrap_or(problem);

    let mut pooled = f64::NEG_INFINITY;
    let mut exchange = None;

    if original_search
        && indicators.is_none()
        && let Some(point) = distance::solve(problem, integer_columns, expired)
            .or_else(|| placement::solve(problem, integer_columns, expired))
            .or_else(|| allocation::solve(problem, integer_columns, expired))
            .or_else(|| {
                backlog::solve(problem, integer_columns, settings.tolerance, || {
                    fraction_expired(5)
                })
            })
            .or_else(|| {
                flow::transport_cost(problem, integer_columns, settings.tolerance, || {
                    fraction_expired(5)
                })
            })
            .or_else(|| {
                flow::cyclic_inventory(problem, integer_columns, settings.tolerance, || {
                    fraction_expired(4)
                })
            })
            .or_else(|| {
                // Only recognized fixed-charge models run this search. Give
                // difficult schedules a short burst while reserving at least
                // a third of the deadline for the general solver.
                let budget = settings
                    .time_limit
                    .map(|t| (t / 10).max((t - t / 3).min(Duration::from_millis(175))));

                let mut probes = load::Probes {
                    settings: Settings {
                        time_limit: budget,
                        ..settings.clone()
                    },
                    start,
                    iterations: result.iterations,
                };
                let point = load::solve(
                    problem,
                    integer_columns,
                    &mut pooled,
                    &mut probes,
                    &mut exchange,
                    || settings.cancelled() || budget.is_some_and(|t| start.elapsed() >= t),
                );
                result.iterations = probes.iterations;

                point
            })
    {
        return Ok(result.presolved(point, start.elapsed()));
    }

    // Path covers are necessary conditions. Report a projected optimum
    // only after lifting its switches and checking the original model.
    if original_search
        && indicators.is_none()
        && let Some(projection) = paths::Projection::build(problem, integer_columns, expired)
    {
        let lift = |x: Vec<f64>| {
            let cost = projection.problem.objective_value(&x);
            let full = projection.expand(problem, integer_columns, x)?;
            candidate(problem, full, integer_columns, 0.).filter(|p| p.objective == cost)
        };

        let ids = (0..integer_columns.len()).collect::<Vec<_>>();
        let mut trial = settings.clone();
        trial.iteration_limit -= result.iterations;
        trial.time_limit = settings
            .time_limit
            .map(|t| t.saturating_sub(start.elapsed()) / 2);
        let mut answer = search(
            &projection.problem,
            &ids,
            trial,
            node_limit.saturating_sub(result.nodes),
            &drop,
            Origin::Projection,
        )?;

        answer.nodes += result.nodes;
        answer.iterations += result.iterations;

        if answer.status == Optimal
            && let Some(point) = answer.incumbent.take()
            && let Some(checked) = lift(point.x)
            && answer.best_bound == Some(checked.objective)
        {
            answer.first_incumbent_time = Some(start.elapsed());
            answer.incumbent = Some(checked);
            answer.solve_time = start.elapsed();
            return Ok(answer);
        }

        if recognition {
            // The caller already owns the unprojected tree. A partial
            // solution here has only the switch coordinates.
            result.nodes = answer.nodes;
            result.iterations = answer.iterations;
            result.status = NodeLimit;
            result.solve_time = start.elapsed();
            return Ok(result);
        }

        // A rounded cover can admit switches with no feasible lift.
        // Retry on the original rows, charging all the projection work.
        let setup = start.elapsed();
        settings.threads = threads;
        settings.time_limit = settings.time_limit.map(|t| t.saturating_sub(setup));
        settings.iteration_limit = settings.iteration_limit.saturating_sub(answer.iterations);
        let mut full = search(
            problem,
            integer_columns,
            settings,
            node_limit.saturating_sub(answer.nodes),
            report,
            Origin::Reduced {
                hint,
                learning,
                priced: false,
            },
        )?;
        full.nodes += answer.nodes;
        full.iterations += answer.iterations;
        return Ok(full.postsolve(start, setup, Some));
    }

    // A master has only unit costs, so it cannot itself contain the
    // zero-cost item columns needed to trigger this reformulation.
    if let Some(master) = patterns::Master::build(problem, integer_columns, expired) {
        let ids = (0..master.problem.num_vars()).collect::<Vec<_>>();
        settings.threads = threads;
        let setup = start.elapsed();
        settings.time_limit = settings.time_limit.map(|t| t.saturating_sub(setup));
        settings.iteration_limit -= result.iterations;
        let mut answer = search(
            &master.problem,
            &ids,
            settings,
            node_limit,
            report,
            Origin::Reduced {
                priced: false,
                hint: None,
                learning: None,
            },
        )?;

        answer.iterations += result.iterations;

        return Ok(answer.postsolve(start, setup, |point| {
            master.expand(problem, integer_columns, point)
        }));
    }

    if original_search
        && indicators.is_none()
        && let Some(point) =
            packing::balance::solve(problem, integer_columns, || fraction_expired(2))
    {
        result.method = MilpMethod::BinaryPacking;
        return Ok(result.presolved(point, start.elapsed()));
    }

    if let Some((method, point)) = packing::solve(problem, integer_columns, expired)
        .map(|point| (MilpMethod::BinaryPacking, point))
        .or_else(|| {
            capacity::solve(problem, integer_columns, expired)
                .or_else(|| set_cover::small(problem, integer_columns, expired))
                .or_else(|| integral::solve(problem, integer_columns, expired))
                .or_else(|| parity::solve(problem, integer_columns, expired))
                .or_else(|| pool::solve(problem, integer_columns, expired))
                .map(|point| (MilpMethod::Presolve, point))
        })
        .or_else(|| {
            bins::solve(problem, integer_columns, expired)
                .map(|point| (MilpMethod::BinPacking, point))
        })
        .or_else(|| {
            cuboids::solve(problem, integer_columns, expired)
                .or_else(|| league::solve(problem, integer_columns, expired))
                .or_else(|| graceful::solve(problem, integer_columns, expired))
                .or_else(|| precedence::solve(problem, integer_columns, expired))
                .or_else(|| ordered::solve(problem, integer_columns, expired))
                .or_else(|| {
                    multicover::quotas::solve(problem, integer_columns, || fraction_expired(3))
                })
                .or_else(|| depots::solve(problem, integer_columns, || fraction_expired(3)))
                .or_else(|| {
                    neighborhood::small_choices(problem, integer_columns, || fraction_expired(2))
                })
                .or_else(|| margins::solve(problem, integer_columns, expired))
                .or_else(|| width::solve(problem, integer_columns, expired))
                .or_else(|| threshold::solve(problem, integer_columns, expired))
                .or_else(|| {
                    if !original_search || indicators.is_some() {
                        return None;
                    }

                    tension::trial(problem, integer_columns, || fraction_expired(2)).or_else(|| {
                        rectangles::trial(problem, integer_columns, || fraction_expired(2))
                    })
                })
                .or_else(|| spacing::solve(problem, integer_columns, || fraction_expired(3)))
                .or_else(|| blocks::solve(problem, integer_columns, expired))
                .map(|point| (MilpMethod::Presolve, point))
        })
    {
        result.method = method;
        return Ok(result.presolved(point, start.elapsed()));
    }

    let mut first = None;

    if let Some((point, complete)) = assignment::solve(problem, integer_columns, expired, || {
        first = Some(start.elapsed())
    }) {
        result.method = MilpMethod::QuadraticAssignment;
        result.first_incumbent_time = first;

        if complete {
            return Ok(result.presolved(point, start.elapsed()));
        }

        // All accepted placement and interaction costs are nonnegative.
        result.best_bound = Some(problem.offset());
        result.gap = Some((point.objective - problem.offset()) / point.objective.abs().max(1.));
        result.status = TimeLimit;
        result.incumbent = Some(point);
        result.solve_time = start.elapsed();
        return Ok(result);
    }
    let sign = problem.sense().sign();
    let mut bound = f64::NEG_INFINITY;

    let mut gate_cut = None;
    let mut routed = false;
    let priced = if let Some((lower, point)) = shared {
        result.best_bound = Some(lower);
        result.first_incumbent_time = point.as_ref().map(|_| start.elapsed());
        result.incumbent = point;
        true
    } else if original_search
        && indicators.is_none()
        && tension::circuit::solve(
            problem,
            integer_columns,
            &settings,
            start,
            node_limit,
            &mut result,
        )
    {
        routed = true;
        true
    } else if let Some(model) = planning::Model::read(problem, integer_columns, expired) {
        model.strengthen(start, &settings, node_limit, &mut result, &report);
        true
    } else if !nested
        && let Some(graph) = independent::Graph::read(problem, integer_columns, expired)
    {
        graph.strengthen(
            problem,
            integer_columns,
            start,
            &settings,
            &mut result,
            &report,
        );
        true
    } else if !nested && let Some(model) = disjoint::Packing::read(problem, integer_columns) {
        model.strengthen(
            problem,
            integer_columns,
            start,
            &settings,
            &mut result,
            &report,
        );
        true
    } else if let Some(mut model) = pricing::Model::read(problem, integer_columns, expired) {
        gate_cut = model.strengthen(start, &settings, &mut result, &report);

        if let Some(cut) = &gate_cut {
            model.ranked(cut, start, &settings, node_limit, &mut result, &report);
        }
        true
    } else if original_search
        && indicators.is_none()
        && problem.num_vars() == integer_columns.len()
        && let Some(outcome) = renewal::trial(
            problem,
            integer_columns,
            settings.tolerance.min(1e-8),
            |incumbent| {
                // Reserve three quarters for ordinary search until
                // the equipment model produces a checked schedule.
                expired()
                    || settings.time_limit.is_some_and(|t| {
                        let budget = if incumbent { t - t / 4 } else { t / 4 };
                        start.elapsed() >= budget
                    })
            },
            || first = Some(start.elapsed()),
        )
    {
        let renewal::Outcome::Schedule(point, lower) = outcome else {
            result.status = Infeasible;
            result.solve_time = start.elapsed();
            return Ok(result);
        };
        result.incumbent = Some(point);
        result.first_incumbent_time = first;
        result.best_bound = Some(lower);
        true
    } else if original_search
        && indicators.is_none()
        && !expired()
        && let Some((point, lower)) = congestion::trial(
            problem,
            integer_columns,
            settings.tolerance.min(1e-8),
            || fraction_expired(2),
            || first = Some(start.elapsed()),
            |lp| project_prices(lp, &settings, start, node_limit, &mut result),
        )
        .or_else(|| {
            recourse::trial(
                problem,
                integer_columns,
                settings.tolerance.min(1e-8),
                || fraction_expired(2),
                || first = Some(start.elapsed()),
                |lp| project_prices(lp, &settings, start, node_limit, &mut result),
            )
        })
        && lower.is_finite()
        && lower <= point.objective + settings.tolerance * point.objective.abs().max(1.)
    {
        result.best_bound = Some(lower.min(point.objective));
        result.first_incumbent_time = first;
        result.incumbent = Some(point);
        routed = true;
        true
    } else {
        false
    };

    if priced {
        bound = result.best_bound.map_or(f64::NEG_INFINITY, |v| sign * v);
        let done = result.incumbent.as_ref().is_some_and(|point| {
            let cost = sign * point.objective;
            cost == bound
                || ((gate_cut.is_some() || routed)
                    && cost >= bound
                    && cost - bound <= settings.tolerance * cost.abs().max(1.))
        });

        if done
            || expired()
            || result.nodes >= node_limit
            || result.iterations >= settings.iteration_limit
        {
            result.status = if done {
                Optimal
            } else if expired() {
                TimeLimit
            } else if result.nodes >= node_limit {
                NodeLimit
            } else {
                IterationLimit
            };

            if let Some(point) = &result.incumbent {
                result.gap = Some((sign * point.objective - bound) / point.objective.abs().max(1.));
            }

            result.solve_time = start.elapsed();
            return Ok(result);
        }
    } else if !expired()
        && let Some((point, lower)) = activation::trial(problem, integer_columns, expired)
            .or_else(|| {
                if !original_search || indicators.is_some() {
                    return None;
                }

                peak_partition::trial(problem, integer_columns, expired, || {
                    first = Some(start.elapsed())
                })
            })
            .or_else(|| chains::trial(problem, integer_columns, expired))
            .or_else(|| {
                if !original_search || indicators.is_some() {
                    return None;
                }

                proportional::trial(
                    problem,
                    integer_columns,
                    settings.tolerance.min(1e-8),
                    || {
                        expired()
                            || settings
                                .time_limit
                                .is_some_and(|t| start.elapsed() >= t / 4)
                    },
                    || first = Some(start.elapsed()),
                )
                .or_else(|| {
                    products::trial(
                        problem,
                        integer_columns,
                        settings.tolerance.min(1e-8),
                        expired,
                        || first = Some(start.elapsed()),
                    )
                })
            })
            .or_else(|| {
                bundles::trial(
                    problem,
                    integer_columns,
                    settings.tolerance.min(1e-8),
                    expired,
                )
            })
            .or_else(|| {
                network::trial(
                    problem,
                    integer_columns,
                    expired,
                    settings
                        .time_limit
                        .map(|t| t.saturating_sub(start.elapsed())),
                    || first = Some(start.elapsed()),
                )
            })
            .or_else(|| {
                schedule::trial(problem, integer_columns, expired, || {
                    first = Some(start.elapsed())
                })
            })
            .or_else(|| {
                cardinality::solve(problem, integer_columns, || fraction_expired(5)).map(|point| {
                    let bound = sign * point.objective;
                    (point, Some(bound))
                })
            })
            .or_else(|| {
                if !recognition {
                    return None;
                }

                let (lower, point) = overflow::evaluate(problem, integer_columns, expired)?;
                Some((point?, Some(lower)))
            })
    {
        bound = lower.unwrap_or(f64::NEG_INFINITY);

        if bound <= sign * point.objective {
            result.first_incumbent_time = Some(first.unwrap_or_else(|| start.elapsed()));
            let cost = sign * point.objective;
            // A structural lower bound may round down in the last few
            // bits. If the root would close before solving the first LP,
            // keep the actual bound and gap without building a basis.
            let closed = cost == bound
                || (cost - bound <= settings.tolerance.min(1e-8) * cost.abs().max(1.)
                    && !expired()
                    && hint.is_none_or(|h| cost <= sign * h.objective));

            result.incumbent = Some(point);

            if closed {
                return Ok(result.finish_presolve(Optimal, sign, bound, start.elapsed()));
            }
        }
    }

    if (main_tree || recognition)
        && let Some((lower, point)) = schedule::batches::evaluate(problem, integer_columns, expired)
    {
        bound = bound.max(lower);

        if let Some(point) = point
            && result.improves(&point, sign, bound)
        {
            if sign * point.objective == bound {
                return Ok(result.presolved(point, start.elapsed()));
            }
            result.set_incumbent(point, start);
        }
    }

    if original_search
        && indicators.is_none()
        && result.incumbent.is_none()
        && let Some(point) = routes::trial(
            problem,
            integer_columns,
            || fraction_expired(4),
            |lp| project_prices(lp, &settings, start, node_limit, &mut result),
        )
        && sign * point.objective >= bound
    {
        result.first_incumbent_time = Some(start.elapsed());

        if let Some(lower) = routes::two_vehicles(problem, integer_columns, expired, |lp| {
            project_prices(lp, &settings, start, node_limit, &mut result)
        }) && lower <= sign * point.objective
        {
            bound = bound.max(lower);
        }
        result.incumbent = Some(point);
    }

    if let Some((p, gates)) = indicators
        && result.incumbent.is_none()
        && let Some((point, proven)) = indicator::project::trial(
            p,
            integer_columns,
            gates,
            || fraction_expired(4),
            expired,
            || first = Some(start.elapsed()),
            |lp| project_prices(lp, &settings, start, node_limit, &mut result),
        )
        && point.violation == 0.
        && sign * point.objective >= bound
    {
        result.first_incumbent_time = first;

        if proven {
            return Ok(result.presolved(point, start.elapsed()));
        }

        result.incumbent = Some(point);
    }

    let mut placed = None;

    if !nested
        && indicators.is_none()
        && result.incumbent.is_none()
        && let Some((point, lower)) = disjunction::solve(
            problem,
            integer_columns,
            settings.tolerance,
            || fraction_expired(2),
            || placed = Some(start.elapsed()),
        )
        && sign * point.objective >= bound.max(pooled)
        && hint.is_none_or(|h| sign * point.objective <= sign * h.objective)
    {
        result.first_incumbent_time = placed;
        result.incumbent = Some(point);
        return Ok(result.finish_presolve(
            Optimal,
            sign,
            lower.max(bound).max(pooled),
            start.elapsed(),
        ));
    }

    if !nested
        && indicators.is_none()
        && result.incumbent.is_none()
        && let Some(proof) = eliminate::solve(problem, integer_columns, expired)
    {
        match proof {
            eliminate::Proof::Empty => {
                result.status = Infeasible;
                result.solve_time = start.elapsed();
                return Ok(result);
            }
            eliminate::Proof::Optimal(point) if sign * point.objective >= bound.max(pooled) => {
                return Ok(result.presolved(point, start.elapsed()));
            }
            _ => {}
        }
    }

    if original_search
        && result.incumbent.is_none()
        && (slices::conflict(problem, integer_columns, expired)
            || kernel::conflict(problem, integer_columns, expired))
    {
        result.status = Infeasible;
        result.solve_time = start.elapsed();
        return Ok(result);
    }

    if expired() {
        return Ok(result.finish_presolve(TimeLimit, sign, bound.max(pooled), start.elapsed()));
    }

    if recognition {
        // Restoring row units can expose assignment sums and a common
        // peak. Only an attaining placement settles this retry. Its
        // objective and every original row are checked on expansion.
        if let Some((lower, Some(point))) = peak::evaluate(problem, integer_columns, expired)
            && point.violation == 0.
            && lower == sign * point.objective
            && lower >= bound.max(pooled)
            && !expired()
        {
            return Ok(result.presolved(point, start.elapsed()));
        }

        if let Some(point) = spacing::trial(problem, integer_columns, || fraction_expired(3))
            && sign * point.objective >= bound.max(pooled)
        {
            return Ok(result.presolved(point, start.elapsed()));
        }

        // An exact fleet assignment may need the recovered units
        // or gate directions. Carry its LP charges through the retry.
        if result.incumbent.is_none()
            && result.nodes < node_limit
            && result.iterations < settings.iteration_limit
        {
            let proof = backlog::run(
                problem,
                integer_columns,
                (&settings, node_limit),
                start,
                &mut result,
                true,
            );

            if let (Some(value), Some(point)) = (proof.price, proof.point)
                && value.max(bound).max(pooled) <= sign * point.objective
                && !expired()
            {
                result.first_incumbent_time = result.first_incumbent_time.or(proof.first);

                if value == sign * point.objective {
                    return Ok(result.presolved(point, start.elapsed()));
                }
                bound = bound.max(value);
                result.incumbent = Some(point);
            }
        }
        // A retry has no budget for a generic tree. Its bound is
        // still valid when the original search resumes.
        return Ok(result.finish_presolve(NodeLimit, sign, bound.max(pooled), start.elapsed()));
    }

    // A removable slack can hide a common divisor or two parallel
    // inequalities. Normalize the projected rows on re-entry, avoiding
    // both a second sort and a search on incomplete structure.
    let can_reduce = original_search && !priced && !integer_columns.is_empty();
    let projection = if can_reduce && project && indicators.is_none() && result.incumbent.is_none()
    {
        reduce::project(problem, integer_columns, expired)
    } else {
        None
    };

    // A lower bound on every other choice is also a cap on what
    // this restricted tree can prove about the original problem.
    if can_reduce
        && !recognition
        && projection.is_none()
        && indicators.is_none()
        && hint.is_none()
        && learning.is_none()
        && result.incumbent.is_none()
        && result.nodes == 0
        && result.iterations == 0
        && let Some(split) = penalties::split(problem, integer_columns, || fraction_expired(5))
    {
        let setup = start.elapsed();
        let mut child = settings.clone();
        child.threads = threads;
        child.time_limit = settings.time_limit.map(|t| {
            let left = t.saturating_sub(setup);
            left - left / 3
        });
        let answer = search(
            &split.problem,
            integer_columns,
            child,
            node_limit,
            &|mut progress| {
                progress.best_bound = progress
                    .best_bound
                    .map(|b| sign * (sign * b).min(split.outside));
                report(progress);
            },
            Origin::Reduced {
                hint: None,
                learning: None,
                priced: true,
            },
        )?;

        result.nodes = answer.nodes;
        result.iterations = answer.iterations;
        bound = bound.max(split.floor);
        let mut checked = answer.postsolve(start, setup, |point| {
            candidate(
                problem,
                point.x,
                integer_columns,
                settings.tolerance.min(1e-8),
            )
            .filter(|p| p.objective == point.objective)
        });

        if checked.status == Infeasible {
            bound = bound.max(split.outside);
        } else if checked.status != NumericalError {
            if let Some(b) = checked.best_bound {
                bound = bound.max((sign * b).min(split.outside));
            }
            if let Some(point) = checked.incumbent.as_ref()
                && sign * point.objective >= bound
            {
                if checked.status == Optimal && sign * point.objective <= split.outside {
                    return Ok(checked);
                }

                result.incumbent = checked.incumbent.take();
                result.first_incumbent_time = checked.first_incumbent_time;
            }
        }
        if expired() || result.nodes >= node_limit || result.iterations >= settings.iteration_limit
        {
            let reason = if expired() {
                TimeLimit
            } else if result.nodes >= node_limit {
                NodeLimit
            } else {
                IterationLimit
            };
            return Ok(result.finish_presolve(reason, sign, bound.max(pooled), start.elapsed()));
        }
    }

    // When every bit has both a count and a price, settle equivalent
    // representations before choosing the LP basis and branching ties.
    if can_reduce
        && projection.is_none()
        && indicators.is_none()
        && hint.is_none()
        && learning.is_none()
        && result.incumbent.is_none()
        && result.nodes == 0
        && result.iterations == 0
        && let Some(order) = units::Ordered::build(problem, integer_columns, expired)
    {
        let setup = start.elapsed();
        let mut child = settings.clone();
        child.time_limit = settings.time_limit.map(|t| t.saturating_sub(setup));
        child.threads = threads;
        let answer = search(
            &order.problem,
            &order.ids,
            child,
            node_limit,
            report,
            Origin::Ordered(&order),
        )?;

        return Ok(answer.postsolve_projection(
            start,
            setup,
            problem,
            integer_columns,
            &settings,
            |x, cost| order.expand(x, cost),
        ));
    }

    // A block of private slacks can expose the whole order problem.
    // Try its actual prices before allocating normalized and repriced
    // copies, using the same postsolve checks as a projected search.
    let shared_prices = projection.is_some() && units::shared_costs(problem);

    if shared_prices
        && learning.is_none()
        && result.nodes == 0
        && result.iterations == 0
        && let Some(r) = &projection
        && let Some(point) =
            units::orders(&r.problem, &r.integers, settings.iteration_limit, || {
                fraction_expired(5)
            })
        && !expired()
        && let Some(smaller) = projection
    {
        return Ok(result
            .presolved(point, start.elapsed())
            .postsolve_projection(
                start,
                Duration::ZERO,
                problem,
                integer_columns,
                &settings,
                |x, cost| smaller.expand_at(problem, x, Some(cost)),
            ));
    }
    // Keep the native basis and cuts for the general LP when only
    // changing units. Even a failed retry must debit all budgets.
    // A price transfer can cancel the cost of a private slack.
    // Inspect its balance before projection erases the equality.
    if can_reduce
        && indicators.is_none()
        && (projection.is_none() || shared_prices)
        && result.nodes < node_limit
        && result.iterations < settings.iteration_limit
    {
        if units::trial(
            problem,
            integer_columns,
            units::Retry {
                settings: &settings,
                node_limit,
                start,
                tree: if hint.is_some() || learning.is_some() {
                    units::Tree::Disabled
                } else if projection.is_some() {
                    units::Tree::Coupled
                } else {
                    units::Tree::Any
                },
            },
            &mut result,
            &mut bound,
            report,
        )? {
            result.solve_time = start.elapsed();
            return Ok(result);
        }
        if expired() {
            return Ok(result.finish_presolve(TimeLimit, sign, bound.max(pooled), start.elapsed()));
        }
    }

    // Reduce large integer coefficients before eliminating fixed columns.
    // Substituting a fixed switch first can destroy the small residual.
    let scaled = if projection.is_none() {
        equilibrate(problem, integer_columns)
    } else {
        None
    };

    // Preserve specialized bounds and incumbent searches. Re-enter once
    // so that the smaller matrix can expose a specialized solver too.
    if can_reduce
        && result.incumbent.is_none()
        && !expired()
        && let Some(smaller) = projection.or_else(|| {
            let p = scaled.as_ref().unwrap_or(problem);

            // Warm branch prices refer to individual columns, while a
            // signed total can have several distinct representatives.
            if indicators.is_none()
                && learning.is_none()
                && let Some(r) = reduce::aggregate(p, integer_columns, expired)
            {
                return Some(r);
            }
            reduce::compress(p, integer_columns, expired)
        })
    {
        let tolerance = settings.tolerance.min(1e-8);
        let setup = start.elapsed();

        if smaller.problem.num_vars() == 0 {
            result.incumbent = candidate(
                problem,
                smaller.expand(problem, Vec::new()),
                integer_columns,
                tolerance,
            );

            if let Some(point) = result.incumbent.take() {
                return Ok(result.presolved(point, start.elapsed()));
            }

            result.status = NumericalError;
            result.solve_time = start.elapsed();
            return Ok(result);
        }

        let mut child = settings.clone();
        child.threads = threads;
        child.time_limit = reduce::search_time(problem, integer_columns, &settings, start);
        child.iteration_limit -= result.iterations;
        let reduced_hint = hint.and_then(|point| smaller.restrict(point));

        let hint = reduced_hint.as_ref();
        let learning = learning.map(|l| l.reduced(&smaller.columns));
        // An aggregate price may hide a block of private bills. Allow
        // a second projection only after the free total disappears.
        // Chains of free aliases cannot restart this pass.
        let origin = if smaller.removed_singletons() {
            Origin::Original {
                project: project
                    && smaller.integers.len() < smaller.problem.num_vars()
                    && reduce::total_column(problem).is_some()
                    && reduce::total_column(&smaller.problem).is_none(),
                indicators: None,
                hint,
                learning,
            }
        } else {
            Origin::Reduced {
                hint,
                learning,
                priced: result.nodes > 0,
            }
        };

        let mut answer = search(
            &smaller.problem,
            &smaller.integers,
            child,
            node_limit.saturating_sub(result.nodes),
            report,
            origin,
        )
        .map_err(|error| smaller.expand_error(error))?;

        // A pricing LP can fail to lift even when the original model
        // subsequently compresses. Charge its work exactly once.
        answer.nodes += result.nodes;
        answer.iterations += result.iterations;

        return Ok(answer.postsolve_projection(
            start,
            setup,
            problem,
            integer_columns,
            &settings,
            |x, cost| smaller.expand_at(problem, x, Some(cost)),
        ));
    }

    if result.incumbent.is_none() && grid::conflict(problem, integer_columns, expired) {
        result.solve_time = start.elapsed();
        return Ok(result);
    }

    bound = bound.max(pooled);
    let original = problem;
    let problem = scaled.as_ref().unwrap_or(original);
    let vars = problem.var_bounds();
    let mut lo = vars.lower().to_vec();
    let mut hi = vars.upper().to_vec();
    let open = lo.iter().chain(&hi).any(|v| !v.is_finite());
    // A chain through two or more integer decisions can profit
    // from rounding one side before propagating the next.
    let wide = integer_columns.len() > 1
        && integer_columns.len() < lo.len()
        && integer_columns.iter().any(|&j| hi[j] - lo[j] > 1.);

    if wide {
        domains::validate(integer_columns, &lo, &hi)?;
    }
    if open || wide {
        let possible = if wide {
            presolve::integer_box::<true>(problem, integer_columns, &mut lo, &mut hi, expired)
        } else {
            presolve::integer_box::<false>(problem, integer_columns, &mut lo, &mut hi, expired)
        };

        if expired() {
            return Ok(result.finish_presolve(TimeLimit, sign, bound, start.elapsed()));
        }

        if !possible {
            if result.incumbent.is_some() || hint.is_some() {
                result.status = NumericalError;
            }

            result.solve_time = start.elapsed();
            return Ok(result);
        }
    }

    if let (Some(cut), Some(point)) = (&gate_cut, &result.incumbent) {
        cut.fix(&mut lo, &mut hi, sign * point.objective, &point.x);
    }

    if integer_columns
        .iter()
        .any(|&j| !lo[j].is_finite() || !hi[j].is_finite())
    {
        domains::cap(problem, integer_columns, &mut lo, &mut hi, expired);
        domains::aggregate(problem, integer_columns, &lo, &mut hi, expired);

        if expired() {
            return Ok(result.finish_presolve(TimeLimit, sign, bound, start.elapsed()));
        }
    }

    if result.incumbent.is_none()
        && integer_columns.iter().any(|&j| !hi[j].is_finite())
        && !expired()
        && let Some(point) = repair::trial(original, integer_columns, &lo, &hi, expired)
    {
        domains::cutoff(original, integer_columns, &lo, &mut hi, &point.x);
        result.first_incumbent_time = Some(start.elapsed());
        result.incumbent = Some(point);
    }

    // Rounding a finite endpoint inward and the domain arithmetic in root
    // cuts need exact integers. Branching on an infinite side only rounds
    // LP values, so free and one-sided integers stay in the search.
    domains::validate(integer_columns, &lo, &hi)?;

    if presolve::integer_hull(integer_columns, &mut lo, &mut hi).is_none() {
        result.solve_time = start.elapsed();
        return Ok(result);
    }

    if wide
        && result.incumbent.is_none()
        && gate_cut.is_none()
        && hint.is_none()
        && indicators.is_none()
        && !expired()
        && let Some(point) = domains::cheapest(original, integer_columns, &mut lo, &mut hi)
    {
        return Ok(result.presolved(point, start.elapsed()));
    }
    let Some(mut cuts) =
        integral::Cuts::derive(problem, integer_columns, &mut lo, &mut hi, expired)
    else {
        result.solve_time = start.elapsed();
        return Ok(result);
    };

    // A cost step valid for each integer assignment also applies
    // to the full frontier. Coupled costs only justify the latter.
    let (node_step, global_step) = match cuts.objective_step {
        Some(integral::CostStep::Node(s)) => (Some(s), Some(s)),
        Some(integral::CostStep::Global(s)) => (None, Some(s)),
        None => (None, None),
    };

    if let Some(b) = super::face::binary_bound(original, integer_columns, expired) {
        bound = bound.max(b);
    }

    if let Some((b, point)) = peak::evaluate(original, integer_columns, expired)
        .or_else(|| quota::evaluate(original, integer_columns, expired))
        .or_else(|| overflow::evaluate(original, integer_columns, expired))
    {
        bound = bound.max(b);

        if let Some(point) = point
            && point.violation == 0.
            && result.improves(&point, sign, bound)
        {
            if sign * point.objective == bound {
                return Ok(result.presolved(point, start.elapsed()));
            }
            result.set_incumbent(point, start);
        }
    }

    let projected = cuts.matrix.take().map(|a| {
        problem
            .with_linear_rows(a, cuts.rows.clone())
            .expect("same dimensions and finite coefficients")
    });

    let problem = projected.as_ref().unwrap_or(problem);
    let linked_totals = main_tree
        && indicators.is_none()
        && hint.is_none()
        && ramp::linked_totals(problem, integer_columns);

    let mut solver = if linked_totals {
        use super::simplex::{DualPricing, Scaling, Simplex};
        super::auto::validate_lp(problem, &settings).map_err(MilpError::Relaxation)?;
        let simplex = Simplex::priced(
            problem,
            settings.iteration_limit,
            Scaling::Row,
            DualPricing::Exact,
        )
        .map_err(MilpError::Relaxation)?;
        Solver::with_simplex(problem, settings.clone(), simplex)
    } else {
        Solver::new_simplex(problem, settings.clone()).map_err(MilpError::Relaxation)?
    };
    solver
        .set_row_bounds(cuts.rows.clone())
        .expect("same number of rows");
    solver.settings.tolerance = settings.tolerance.min(1e-8);
    let dive_start = start.elapsed();
    let dive_stop = || {
        settings.cancelled()
            || settings
                .time_limit
                .is_some_and(|t| start.elapsed() >= dive_start + t.saturating_sub(dive_start) / 10)
    };

    let partition = partition::recognize(original, integer_columns);

    if result.incumbent.is_none()
        && !dive_stop()
        && let super::Backend::Simplex(simplex) = &solver.backend
        && let Some(x) = (if partition {
            partition::intervals(original, simplex)
        } else {
            dive::trial(original, simplex, integer_columns, &[], dive_stop)
        })
        && !dive_stop()
        && let Some(point) = candidate(original, x, integer_columns, settings.tolerance.min(1e-8))
    {
        // A primal hint can only improve the incumbent. Obtain a separate
        // box bound if the binary probe did not apply.
        if !bound.is_finite()
            && let Some(b) = prices::unpriced(original, original.var_bounds())
        {
            bound = b;
        }

        if bound - sign * point.objective
            <= solver.settings.tolerance * point.objective.abs().max(1.)
        {
            result.first_incumbent_time = Some(start.elapsed());
            let pricing_stop = || fraction_expired(2);

            let mut point = point;

            let exchange_stop = || {
                settings.cancelled()
                    || settings
                        .time_limit
                        .is_some_and(|t| start.elapsed() >= t - t / 3)
            };

            if !partition
                && bound < sign * point.objective
                && let Some(trial) =
                    roster::improve(original, simplex, &point, pricing_stop, exchange_stop)
            {
                if let Some(fixed) = trial.fixed
                    && let Some(x) =
                        dive::trial(original, simplex, integer_columns, &fixed, expired)
                    && let Some(better) =
                        candidate(original, x, integer_columns, solver.settings.tolerance)
                    && sign * better.objective < sign * point.objective
                    && bound <= sign * better.objective
                {
                    point = better;
                }
                if let Some(lower) = trial.lower
                    && lower <= sign * point.objective
                {
                    bound = bound.max(lower);
                }
            }
            result.incumbent = Some(point);
        }
    }

    // Let structure-specific dives run first on bounded models.
    let mut reserve = None;
    let mut postponed = false;
    let mixed = !partition && neighborhood::mixed_binary(original, integer_columns);
    let sparse_dive =
        !partition && (integer_columns.len() >= 16 || (integer_columns.len() >= 8 && mixed));

    if result.incumbent.is_none()
        && sparse_dive
        && let Some(point) = disjunction::trial(original, integer_columns, dive_stop, || {
            first = Some(start.elapsed())
        })
        .or_else(|| {
            periodic::trial(
                original,
                integer_columns,
                solver.settings.tolerance,
                dive_stop,
                || first = Some(start.elapsed()),
            )
        })
        .or_else(|| repair::trial(original, integer_columns, &lo, &hi, dive_stop))
        .or_else(|| {
            // Repair a first incumbent now. When prices can settle
            // the entire problem we can skip the exchange passes.
            if linked_totals {
                postponed = true;
                return jump::feasible(original, integer_columns, &lo, &hi, None, dive_stop);
            }

            jump::trial(
                original,
                integer_columns,
                (&lo, &hi),
                settings.tolerance,
                dive_stop,
                || first = Some(start.elapsed()),
                |point| reserve = Some((point, start.elapsed())),
            )
        })
        && sign * point.objective >= bound
    {
        result.first_incumbent_time = Some(first.unwrap_or_else(|| start.elapsed()));
        result.incumbent = Some(point);
    }

    if main_tree
        && indicators.is_none()
        && let Some(point) = flow::shipments(
            original,
            integer_columns,
            solver.settings.tolerance,
            dive_stop,
        )
        && result.improves(&point, sign, bound)
    {
        result.set_incumbent(point, start);
    }

    if !nested
        && let Some(seed) = &result.incumbent
        && sign * seed.objective > bound
        && let Some(point) = periodic::shift::improve(original, integer_columns, seed, dive_stop)
        && sign * point.objective >= bound
    {
        result.incumbent = Some(point);
    }

    if !nested && !priced && !expired() {
        let mut advance = || {
            if result.iterations >= settings.iteration_limit / 10
                || settings.cancelled()
                || settings
                    .time_limit
                    .is_some_and(|t| start.elapsed() >= t / 5)
            {
                return false;
            }
            result.iterations += 1;
            true
        };

        if let Some((lower, unit)) = multicover::trial(original, node_step, &mut advance) {
            bound = bound.max(lower);

            if let Some(seed) = &result.incumbent
                && sign * seed.objective > bound
                && let Some(point) =
                    multicover::improve(original, integer_columns, seed, unit, bound, || {
                        fraction_expired(3)
                    })
                && sign * point.objective >= bound
                && sign * point.objective < sign * seed.objective
            {
                result.incumbent = Some(point);
            }
        } else if let Some(lower) = cover::demand(original, integer_columns, &mut advance) {
            bound = bound.max(lower);

            if result
                .incumbent
                .as_ref()
                .is_none_or(|v| sign * v.objective > bound)
                && let Some(point) =
                    discount::trial(original, integer_columns, || fraction_expired(2))
                && result.improves(&point, sign, bound)
            {
                result.set_incumbent(point, start);
            }
        } else if result
            .incumbent
            .as_ref()
            .is_none_or(|v| sign * v.objective > bound)
            && let Some((lower, point)) =
                set_cover::trial(original, integer_columns, &mut advance, || {
                    fraction_expired(2)
                })
        {
            if let Some(lower) = lower {
                bound = bound.max(lower);
            }

            if let Some(point) = point
                && result.improves(&point, sign, bound)
            {
                result.set_incumbent(point, start);
            }
        }
    }

    if let Some(point) = &result.incumbent
        && point.violation == 0.
        && (matching::proves(original, integer_columns, point.objective, expired)
            || spacing::proves(original, integer_columns, point.objective, expired))
    {
        result.best_bound = Some(point.objective);
        result.gap = Some(0.);
        result.status = Optimal;
        result.solve_time = start.elapsed();
        return Ok(result);
    }

    if scaled.is_some()
        && let Some(point) = &result.incumbent
    {
        domains::bound_cost(original, &lo, &mut hi, point);
    }

    // In a unit partition every column incident to a row is at most one.
    // Keep the finite box for branching and certificates, but let dual
    // simplex pivot without flipping unfixed columns to redundant upper bounds.
    let wide = (problem.num_rows() > 128 || (partition && problem.num_vars() > 10000))
        && problem.num_rows() < problem.num_vars()
        && problem.objective().iter().all(|&x| sign * x >= 0.)
        && lo.iter().all(|&v| v == 0.);

    let mut implied_upper = wide
        && partition
        && match &solver.backend {
            super::Backend::Simplex(simplex) => {
                (0..problem.num_vars()).all(|j| !simplex.column_rows(j).is_empty())
            }
            _ => false,
        };

    let mut retained_rows = None;

    if implied_upper
        && let super::Backend::Simplex(simplex) = &solver.backend
        && let Some((small, kept)) = partition::reduce(problem, simplex, &mut hi, expired)
    {
        solver =
            Solver::new_simplex(&small, solver.settings.clone()).map_err(MilpError::Relaxation)?;

        retained_rows = Some(kept);
    }

    // A feasible point on the cheapest box face may not be a vertex.
    // Cross it over before the root so children inherit a reusable basis.
    // Only attempt this on tall systems, and reserve time for the tree.
    let stop = || {
        settings.cancelled()
            || settings
                .time_limit
                .is_some_and(|limit| start.elapsed() >= limit / 3)
    };

    let tall = problem.num_rows() > problem.num_vars();
    let feasibility =
        tall && problem.objective().iter().all(|&c| c == 0.) && super::face::candidate(problem);

    if tall
        && !feasibility
        && let Some(point) = super::face::trial(&solver.problem, stop)
        && !stop()
        && super::kkt::evaluate(&solver.problem, &point.x, &point.y, &mut Default::default())
            .worst()
            <= solver.settings.tolerance
        && let super::Backend::Simplex(simplex) = &mut solver.backend
    {
        let remaining = settings.iteration_limit - result.iterations;
        result.iterations += simplex.crossover(&solver.problem, &point, remaining / 3, stop);
    }

    let mut partition_rows = solver.problem().num_rows();

    if wide
        && !partition
        && let Some((reordered, units)) =
            partition::with_side_rows(solver.problem(), integer_columns)
    {
        solver = Solver::new_simplex(&reordered, solver.settings.clone())
            .map_err(MilpError::Relaxation)?;

        partition_rows = units;
        implied_upper = true;
    }

    let linked = if !implied_upper {
        links::aggregate(solver.problem(), integer_columns)
    } else {
        None
    };
    if let Some(ref p) = linked {
        solver = Solver::new_simplex(p, solver.settings.clone()).map_err(MilpError::Relaxation)?;
    }
    let mut graph = if wide && !implied_upper {
        conflict::Conflicts::probe(solver.problem(), integer_columns, &mut hi, expired)
    } else {
        None
    };

    let unit_covered = graph.is_some()
        || linked.as_ref().is_some_and(|p| {
            let mut covered = vec![false; p.num_vars()];

            for i in 0..p.num_rows() {
                let (js, vs) = p.constraints().row(i);

                if p.row_bounds().upper()[i] == 1. && vs.iter().all(|&v| v == 1.) {
                    for &j in js {
                        covered[j as usize] = true;
                    }
                }
            }

            covered.iter().all(|&b| b)
        });

    let original_rows = solver.problem().num_rows();
    let mut rounds = mir::Rounds::new(!partition && !implied_upper && !unit_covered);
    // Root cuts may use a fifth of the time limit.
    let cut_stop = || fraction_expired(5);

    let mut separating = implied_upper;
    let learn = !partition
        && !implied_upper
        && !unit_covered
        && integer_columns.len() >= 8
        && problem.num_vars() <= 20_000
        && problem.num_rows() <= 4096
        && problem.constraints().nnz() <= 500_000;

    // General integer domains can require repeated splits of the
    // same column. Preserve edge weights across these bound edits.
    let reoptimize = learn
        && integer_columns.len() == original.num_vars()
        && lo.iter().zip(&hi).any(|(l, h)| h - l > 1.);

    // When all charges come from continuous totals, the LP can
    // underprice every integer completion. Round at each level.
    let completion = node_step.is_some()
        && integer_columns
            .iter()
            .all(|&j| problem.objective()[j] == 0.);

    let mut brancher =
        branching::Brancher::new(if learn { problem.num_vars() } else { 0 }, threads)?;

    if learn && let Some(l) = &mut learning {
        l.import(&mut brancher);
    }

    if reoptimize {
        brancher.damp_short_steps();
    }

    let mut conflicts = learn.then(|| nogood::Conflicts::new(&lo, &hi, integer_columns));
    let rules = learn.then(|| cardinality::Rules::read(problem, integer_columns, &lo, &hi));
    let neighborhoods = !nested
        && !partition
        && !implied_upper
        && (16..=20_000).contains(&original.num_vars())
        && original.num_rows() <= 4096;

    let mut prepared = None;
    let mut choice_step = None;
    let mut root_hint = None;
    let mut improved = false;
    let mut pumped = false;
    let mut retried = false;
    let mut path = Vec::<Branch>::new();
    let mut queue = partition::Queue::default();
    // The partition queue keeps its own frontier.
    let mut pool = (!implied_upper && !unit_covered).then(nodes::Pool::default);
    let mut closed = f64::INFINITY;

    let backlog::Dispatch {
        price: dispatch,
        point: schedule,
        extra: repacked,
        first,
    } = backlog::run(
        original,
        integer_columns,
        (&settings, if earlier_pricing { 0 } else { node_limit }),
        start,
        &mut result,
        false,
    );

    if let Some(point) = schedule
        && result.improves(&point, sign, bound)
    {
        result.first_incumbent_time = result.first_incumbent_time.or(first);
        result.set_incumbent(point, start);
    }

    let mut priced_capacity = None;

    let mut root_start = hint.filter(|point| {
        result
            .incumbent
            .as_ref()
            .is_none_or(|old| sign * point.objective < sign * old.objective)
    });
    if let Some(point) = root_start {
        result.incumbent = Some(point.clone());
    }

    let mut best = result
        .incumbent
        .as_ref()
        .map_or(f64::INFINITY, |p| sign * p.objective);

    let dominated = |b, cost| gap_closed(b, cost, settings.tolerance);

    // A dispatch price applies to the whole tree. Keep local LP
    // prices distinct for ordering nodes and testing improvements.
    let floor = |best: f64| {
        dispatch
            .filter(|&b| b <= best || b - best <= settings.tolerance * best.abs().max(1.))
            .map_or(f64::NEG_INFINITY, |b| b.min(best))
    };

    // The weakest bound among the current node and every open one.
    let lowest = |bound: f64,
                  closed: f64,
                  best: f64,
                  path: &[Branch],
                  queue: &partition::Queue,
                  pool: &Option<nodes::Pool>| {
        let parked = pool.as_ref().map_or(f64::INFINITY, nodes::Pool::lower);
        let open = path
            .iter()
            .filter(|b| b.sibling.is_some())
            .fold(bound.min(closed).min(best).min(parked), |b, branch| {
                b.min(branch.bound)
            });

        let lower = queue.lower(open).max(floor(best));

        lower.is_finite().then(|| match global_step {
            Some(step) => prices::objective_cut(lower, sign * original.offset(), step).min(best),
            None => lower,
        })
    };

    let watched = settings.control.is_some();
    let observer = settings.control.as_ref().filter(|_| main_tree);
    let mut at_root = true;
    let mut cover_queue = false;
    let (mut lower, mut upper) = (Vec::new(), Vec::new());
    let mut spare = Default::default();
    let mut rins = (!nested && rins::Rins::available(node_limit))
        .then(|| rins::Rins::new(&lo, &hi, start, node_limit));

    // Give the tree time to close easy schedules. On short deadlines
    // use the last eighth for pair moves on any remaining incumbents.
    let exchange_after = settings
        .time_limit
        .map(|t| (t - t / 8).min(Duration::from_millis(250)));

    result.method = MilpMethod::BranchAndBound;
    result.status = 'search: loop {
        if let Some(exchange) = &mut exchange
            && let Some(point) = &result.incumbent
            && !dominated(pooled, best)
            && (result.nodes >= node_limit || exchange_after.is_none_or(|t| start.elapsed() >= t))
            && !expired()
            && let Some(next) = exchange.improve(original, integer_columns, point, pooled, expired)
        {
            best = sign * next.objective;
            result.incumbent = Some(next);
        }

        if dispatch.is_some() && dominated(floor(best), best) && !expired() {
            break Optimal;
        }

        // A global price step can close the gap even when this node's
        // unrounded price cannot prune it. Scan the rest of the frontier
        // only within one step of the incumbent, before charging a new node.
        let near = global_step.is_some_and(|step| best.is_finite() && best - bound <= step);

        if watched || near {
            let global = lowest(bound, closed, best, &path, &queue, &pool);

            if watched {
                report(Progress {
                    best_bound: global.map(|b| sign * b),
                    ..result.progress()
                });
            }

            if near && global == Some(best) && !expired() {
                break Optimal;
            }
        }

        let mut deferred = None;

        if bound != f64::INFINITY && !dominated(bound, best) {
            if result.nodes >= node_limit {
                break NodeLimit;
            }

            if expired() {
                break TimeLimit;
            }

            if result.iterations >= settings.iteration_limit {
                break IterationLimit;
            }

            // Propagate only on the LP copy. A parked sibling must
            // never inherit a fixing justified by this path.
            lower.clone_from(&lo);
            upper.clone_from(&hi);

            if !path.is_empty()
                && (conflicts
                    .as_ref()
                    .is_some_and(|pool| !pool.propagate(&mut lower, &mut upper))
                    || rules
                        .as_ref()
                        .is_some_and(|rules| !rules.propagate(problem, &mut lower, &mut upper)))
            {
                bound = f64::INFINITY;
                continue;
            }

            // On the retry the solver still holds this child's failed LP.
            // Its row implications apply to this copy alone. Leave the
            // special unbounded-column relaxations on their cold restart.
            if retried
                && !path.is_empty()
                && !implied_upper
                && !unit_covered
                && let presolve::Reduction::Tightened(vars) =
                    presolve::propagate(solver.problem(), None, expired)
            {
                if !domains::apply_implied(&vars, integer_columns, &mut lower, &mut upper) {
                    retried = false;
                    bound = f64::INFINITY;
                    continue;
                }

                // Rebuild from the parent instead of repeating the failed
                // pivot sequence. A singular refactor resets the basis.
                if let Some(parent) = path.last().and_then(|b| b.packed.as_ref())
                    && let super::Backend::Simplex(simplex) = &mut solver.backend
                {
                    simplex.restore_packed(&solver.problem, parent);
                }
            }

            let vars = Bounds::new(lower, upper).expect("nonempty branch");

            // Auxiliary LPs count toward the node budget but can finish
            // before the root. Keep the root pricing passes in that case.
            if at_root
                && !retried
                && let Some(b) = prices::activation(
                    original,
                    integer_columns,
                    bound,
                    &mut result.iterations,
                    settings.iteration_limit,
                    expired,
                )
                && b <= best
            {
                bound = bound.max(b);
            }

            if at_root
                && !retried
                && let Some(b) = prices::trial(original, &vars, node_step, expired)
                && b <= best
            {
                bound = bound.max(b);

                if dominated(bound, best) {
                    break Optimal;
                }
            }

            let (vars, certificate_box) = if implied_upper || unit_covered {
                let upper = hi
                    .iter()
                    .zip(&lo)
                    .map(|(&u, &l)| if u > l { f64::INFINITY } else { u })
                    .collect();
                (
                    Bounds::new(lo.clone(), upper).expect("relaxed upper bounds"),
                    Some(vars),
                )
            } else {
                (vars, None)
            };

            // All node relaxations use simplex. Refill the previous LP
            // vectors on the next branch, leaving this LP intact.
            (lower, upper) = solver
                .problem
                .replace_var_bounds(vars)
                .expect("same number of variables");

            if reoptimize
                && result.nodes == 0
                && root_start.is_none()
                && let Some(network) = purchases::network(&solver.problem)
                && let super::Backend::Simplex(simplex) = &mut solver.backend
            {
                let left = settings.iteration_limit - result.iterations;
                let pivots = simplex.start_capacity(&solver.problem, left.saturating_sub(1));
                result.iterations += pivots;
                priced_capacity = (pivots != 0).then_some(network);
            }

            if let Some(seed) = root_start.take()
                && let super::Backend::Simplex(simplex) = &mut solver.backend
            {
                simplex.warm_start(&solver.problem, &seed.x);
            }

            // Allow the standard dual degeneracy handling at this
            // root. Preserve the edge weights across later branches.
            if reoptimize
                && (priced_capacity.is_none() || !at_root)
                && let super::Backend::Simplex(simplex) = &mut solver.backend
            {
                simplex.retain_pricing();
            }

            result.nodes += 1;
            let lp_start = observer.map(|_| Instant::now());
            let mut lp = if feasibility
                && !stop()
                && let Some(lp) = feasible_node(
                    &solver,
                    &mut result.iterations,
                    settings.iteration_limit,
                    stop,
                ) {
                lp
            } else {
                solver.settings.time_limit = settings
                    .time_limit
                    .map(|t| t.saturating_sub(start.elapsed()));

                if solver.settings.time_limit == Some(Duration::ZERO) {
                    break TimeLimit;
                }

                solver.settings.iteration_limit = settings.iteration_limit - result.iterations;
                solver.solve_reusing(std::mem::take(&mut spare))
            };

            if let (Some(control), Some(begin)) = (observer, lp_start) {
                control.record_lp(begin.elapsed());
            }

            result.iterations += lp.iterations;

            // A cold root can repeat the same unstable pivots after a reset.
            // Change its units on the one budgeted retry. Children can
            // recover from a bad warm basis with the usual cold restart.
            if !retried && lp.status == Status::NumericalError {
                let restart = if result.nodes == 1 {
                    super::simplex::Simplex::unscaled
                } else {
                    super::simplex::Simplex::new
                };

                let simplex = restart(solver.problem()).map_err(MilpError::Relaxation)?;
                solver.backend = super::Backend::Simplex(simplex);
                retried = true;
                continue;
            }
            retried = false;
            let node = &solver.problem;

            // Otherwise retain fractional bounds for ordering siblings.
            // The LP estimate only selects a rounding opportunity. The
            // independent box minimum supplies the bound.
            let step = node_step.filter(|&step| {
                completion
                    || result.nodes == 1
                    || (learn && path.iter().all(|branch| branch.sibling.is_none()))
                    || (best.is_finite() && best - sign * lp.objective <= step)
            });

            let domain = certificate_box.as_ref().unwrap_or(node.var_bounds());

            if matches!(
                lp.status,
                Status::Optimal
                    | Status::TimeLimit
                    | Status::IterationLimit
                    | Status::NumericalError
            ) {
                prices::project(node, &mut lp.y);
            }

            let mut checked = || {
                let work = match &mut solver.backend {
                    super::Backend::Simplex(simplex) => Some(simplex.price_work()),
                    _ => None,
                };
                prices::bound_with(work, node, domain, &lp.y, step)
            };

            match lp.status {
                Status::TimeLimit | Status::IterationLimit => {
                    // An unfinished simplex iterate can still certify a dual
                    // bound. Its primal point need not satisfy the rows.
                    if let Some(b) = checked().or_else(|| prices::unpriced(node, domain)) {
                        bound = bound.max(b);
                    }

                    // Try the unfinished primal independently. Only the
                    // price check above contributes to the bound.
                    let tolerance = settings.tolerance.min(1e-8);

                    if at_root
                        && lp.x.len() == original.num_vars()
                        && result.incumbent.is_none()
                        && !expired()
                        && let Some(point) = take_candidate(
                            original,
                            original.row_bounds(),
                            &mut lp.x,
                            integer_columns,
                            tolerance,
                        )
                        .or_else(|| {
                            let super::Backend::Simplex(simplex) = &mut solver.backend else {
                                return None;
                            };
                            repair::coordinate(
                                original,
                                integer_columns,
                                &mut lp.x,
                                tolerance,
                                simplex.price_work(),
                                1,
                                expired,
                            )
                        })
                        && result.improves(&point, sign, bound)
                    {
                        best = sign * point.objective;
                        result.set_incumbent(point, start);
                    }

                    break if lp.status == Status::TimeLimit {
                        TimeLimit
                    } else {
                        IterationLimit
                    };
                }
                Status::Unbounded => break UnboundedRelaxation,
                Status::Infeasible if lp.certificate.as_ref().is_some_and(|c| c.verify(node)) => {
                    if let Some(pool) = &mut conflicts
                        && let Some(super::Certificate::Infeasible { y }) = &lp.certificate
                        && !path.is_empty()
                    {
                        pool.learn(node, y);
                    }

                    bound = f64::INFINITY;
                }
                Status::Optimal => {
                    if let Some(b) = checked()
                        .or_else(|| certificate::repair_prices(node, domain, &lp.y))
                        .or_else(|| {
                            // A tiny reduced cost can price an infinite endpoint.
                            // Retry only with bounds implied by the node's rows.
                            if let presolve::Reduction::Tightened(vars) =
                                presolve::propagate(node, None, expired)
                            {
                                certificate::lower_bound(node, &vars, &lp.y)
                            } else {
                                None
                            }
                        })
                        .or_else(|| {
                            presolve::sublevel_bound(
                                node,
                                domain,
                                &lp.y,
                                sign * lp.objective,
                                expired,
                            )
                        })
                    {
                        bound = bound.max(b);
                    }

                    if at_root && let Some(control) = observer {
                        control.record_root(sign * bound);
                    }

                    // A cold restart still produces the first usable
                    // prices at this root. Extra cut rows do not belong
                    // to the output model.
                    if at_root
                        && lp.y.len() == original.num_rows()
                        && main_tree
                        && indicators.is_none()
                        && !dominated(bound, best)
                        && let Some(point) = ramp::solve(
                            original,
                            integer_columns,
                            &lp.y,
                            settings.tolerance.min(1e-8),
                            || fraction_expired(2),
                        )
                        && sign * point.objective >= bound
                        && sign * point.objective <= best
                        && !expired()
                    {
                        best = sign * point.objective;
                        bound = best;
                        result.set_incumbent(point, start);
                        break Optimal;
                    }

                    // Resume the deferred dive only if the first
                    // usable prices did not settle the root.
                    if at_root
                        && std::mem::take(&mut postponed)
                        && !dominated(bound, best)
                        && !dive_stop()
                        && let Some(point) = jump::trial(
                            original,
                            integer_columns,
                            (&lo, &hi),
                            settings.tolerance,
                            dive_stop,
                            || {},
                            |point| reserve = Some((point, start.elapsed())),
                        )
                        && sign * point.objective >= bound
                        && sign * point.objective < best
                    {
                        best = sign * point.objective;
                        result.set_incumbent(point, start);
                    }

                    let split = cuts
                        .split(integer_columns, &lp.x, &lo, &hi)
                        .map(|(j, l, r)| (j, l, r, lp.x[j]));

                    let split = if unit_covered && split.is_some() {
                        conflict::pivot(&lp.x, &lo, &hi).or(split)
                    } else {
                        split
                    };

                    if result.nodes == 1
                        && tall
                        && !learn
                        && split.is_some()
                        && !dominated(bound, best)
                        && let Some(point) =
                            set_cover::long_sets(original, integer_columns, bound, || {
                                fraction_expired(2)
                            })
                    {
                        // These binary models skip sibling probes. An early
                        // cover lets the queue price both sides of a split.
                        cover_queue = true;

                        if result.improves(&point, sign, bound) {
                            best = sign * point.objective;
                            result.set_incumbent(point, start);
                        }
                    }

                    if result.nodes == 1
                        && split.is_some()
                        && result.incumbent.is_none()
                        && let Some(point) = dispatch::trial(
                            original,
                            integer_columns,
                            &lp.x,
                            settings.tolerance.min(1e-8),
                            expired,
                        )
                        .or_else(|| {
                            budget::trial(original, integer_columns, &lp.x, || fraction_expired(4))
                        })
                        && sign * point.objective >= bound
                    {
                        result.first_incumbent_time = Some(start.elapsed());
                        best = sign * point.objective;
                        result.incumbent = Some(point);
                    }

                    if result.nodes == 1
                        && split.is_some()
                        && !dominated(bound, best)
                        && let Some(point) = if reoptimize {
                            repair::roundings(original, integer_columns, &lp.x, best, expired)
                        } else {
                            repair::choices(original, integer_columns, &lp.x, expired).or_else(
                                || repair::neighbors(original, integer_columns, &lp, best, expired),
                            )
                        }
                        && sign * point.objective < best
                        && sign * point.objective >= bound
                    {
                        best = sign * point.objective;
                        result.set_incumbent(point, start);
                    }

                    // Only retry models eligible for the initial sparse dive.
                    if result.nodes == 1
                        && sparse_dive
                        && result.incumbent.is_none()
                        && split.is_some()
                        && !expired()
                    {
                        let now = start.elapsed();
                        let deadline = settings
                            .time_limit
                            .map(|t| now + t.saturating_sub(now) / 50);

                        let stop = || {
                            settings.cancelled() || deadline.is_some_and(|t| start.elapsed() >= t)
                        };

                        if let Some(point) =
                            jump::feasible(original, integer_columns, &lo, &hi, Some(&lp.x), stop)
                            && sign * point.objective >= bound
                        {
                            result.first_incumbent_time = Some(start.elapsed());
                            best = sign * point.objective;
                            result.incumbent = Some(point);
                        }
                    }

                    if result.nodes == 1
                        && sparse_dive
                        && split.is_some()
                        && result.incumbent.is_none()
                        && !expired()
                    {
                        let remaining = settings
                            .time_limit
                            .map(|t| t.saturating_sub(start.elapsed()));
                        let deadline = remaining.map(|t| Instant::now() + t / 10);
                        let spendable = settings.iteration_limit.saturating_sub(result.iterations);
                        let room = node_limit.saturating_sub(result.nodes);
                        let mut limits = pump::Limits {
                            tree_steps: (room / 2).min(spendable),
                            deadline,
                            iterations: spendable / 10,
                            control: settings.control.clone(),
                            tolerance: settings.tolerance.min(1e-8),
                        };

                        let stop = || {
                            settings.cancelled() || deadline.is_some_and(|t| Instant::now() >= t)
                        };

                        // Prefer the projected assignment when it can be checked
                        // after separation. It never supplies a bound.
                        if neighborhoods && mixed && original.constraints().nnz() <= 1_000_000 {
                            let room = room.min(spendable);
                            prepared = neighborhood::prepare(original, integer_columns, room, stop);

                            if node_step.is_none()
                                && prepared
                                    .as_ref()
                                    .is_some_and(|p| p.linked_alternatives() > EARLY_CHOICES)
                            {
                                choice_step = global_step;
                            }
                        }
                        let found = if prepared.is_none() {
                            pump::trial(
                                original,
                                integer_columns,
                                &lo,
                                &hi,
                                &lp.x,
                                &mut limits,
                                stop,
                            )
                        } else {
                            None
                        };
                        result.iterations += spendable / 10 - limits.iterations;

                        if let Some((point, first)) = found
                            && sign * point.objective >= bound
                        {
                            result.first_incumbent_time =
                                Some(first.saturating_duration_since(start));

                            best = sign * point.objective;
                            result.incumbent = Some(point);
                        }
                    }

                    if result.nodes == 1
                        && partition
                        && implied_upper
                        && split.is_some()
                        && !dominated(bound, best)
                        && let Some(incumbent) = &result.incumbent
                        && let super::Backend::Simplex(simplex) = &solver.backend
                        && let Some(x) = partition::improve(node, simplex, &lp, incumbent, expired)
                        && let Some(point) = candidate(original, x, integer_columns, 0.)
                        && sign * point.objective < best
                        && sign * point.objective >= bound
                    {
                        best = sign * point.objective;
                        result.incumbent = Some(point);
                    }

                    if result.nodes == 1
                        && split.is_some()
                        && let Some(rows) = &retained_rows
                    {
                        let mut y = vec![0.; problem.num_rows()];

                        for (&i, &v) in rows.iter().zip(&lp.y) {
                            y[i] = v;
                        }
                        lp.y = y;
                    }

                    if result.nodes == 1
                        && split.is_some()
                        && !dominated(bound, best)
                        && let Some(trial) =
                            partition::solve(original, integer_columns, &lp.y, expired)
                    {
                        bound = bound.max(trial.bound);

                        if let Some(point) = trial.point
                            && sign * point.objective < best
                        {
                            best = sign * point.objective;
                            result.set_incumbent(point, start);
                        }
                    }

                    if split.is_some()
                        && rounds.proceed(sign * lp.objective)
                        && result.nodes < node_limit
                        && result.iterations < settings.iteration_limit
                        && !dominated(bound, best)
                    {
                        let begin = observer.map(|_| Instant::now());
                        let half = if ordered_cover.is_some() && result.nodes <= mir::half::ROUNDS {
                            mir::half::separate(
                                &mut solver,
                                integer_columns,
                                &lp.x,
                                original_rows,
                                cut_stop,
                            )
                        } else {
                            None
                        };

                        let next = half.or_else(|| {
                            mir::separate(
                                &mut solver,
                                integer_columns,
                                &lp.x,
                                original_rows,
                                priced_capacity == Some(purchases::Network::Coupled),
                                cut_stop,
                            )
                        });

                        if let (Some(control), Some(begin)) = (observer, begin) {
                            control.record_mir(begin.elapsed(), next.is_some());
                        }

                        if next.is_some() {
                            continue;
                        }
                    }

                    if rounds.stop() && mir::prune(&mut solver, original_rows).is_some() {
                        continue;
                    }

                    if let Some(g) = graph.take()
                        && result.nodes <= 8
                        && result.iterations < settings.iteration_limit
                        && result.nodes < node_limit
                        && split.is_some()
                        && !dominated(bound, best)
                        && g.strengthen(&mut solver, &lp.x, expired).is_some()
                    {
                        graph = Some(g);
                        continue;
                    }
                    // Each strengthened root is another LP solve. Keep the
                    // previous bound if its reoptimization is interrupted.
                    if separating
                        && result.nodes <= 8
                        && result.nodes < node_limit
                        && result.iterations < settings.iteration_limit
                        && split.is_some()
                        && !dominated(bound, best)
                        && !expired()
                        && partition::strengthen(
                            &mut solver,
                            partition_rows,
                            original_rows,
                            &lp.x,
                            expired,
                        )
                        .is_some()
                    {
                        continue;
                    }
                    separating = false;
                    let node = &solver.problem;

                    if at_root && let Some(control) = observer {
                        control.record_root(sign * bound);
                    }
                    let root_round = std::mem::take(&mut at_root);

                    if root_hint.is_none()
                        && neighborhoods
                        && split.is_some()
                        && !dominated(bound, best)
                        && ((!wide && binary(original, integer_columns))
                            || (path.is_empty() && mixed))
                    {
                        root_hint = Some(lp.x.clone());
                    }

                    if let Some(parent) = path.last() {
                        brancher.observe(
                            parent.col,
                            parent.value,
                            lo[parent.col] > parent.value,
                            sign * (lp.objective - parent.parent_objective),
                        );
                    }

                    let mut children = [f64::NEG_INFINITY; 2];
                    let split = if learn
                        && split.is_some_and(|(_, l, r, _)| r - l == 1.)
                        && !dominated(bound, best)
                        && let super::Backend::Simplex(simplex) = &solver.backend
                        && let Some(decision) = brancher.choose(
                            node,
                            simplex,
                            &lp,
                            integer_columns,
                            branching::Limits {
                                collect_history: learning.is_some(),
                                original,
                                bound,
                                objective_step: node_step,
                                start,
                                settings: &settings,
                                nodes: node_limit,
                                result: &mut result,
                            },
                        ) {
                        if let Some(point) = decision.incumbent {
                            best = sign * point.objective;
                            result.set_incumbent(point, start);
                        }

                        bound = bound.max(decision.lower);

                        if bound == f64::INFINITY || dominated(bound, best) {
                            continue;
                        }
                        if !decision.forced.is_empty() {
                            // These implications are local to this parent.
                            // Undo them on backtracking, without a sibling LP.
                            for (j, up) in decision.forced {
                                let value = lp.x[j];
                                path.push(Branch {
                                    col: j,
                                    value,
                                    original: (lo[j], hi[j]),
                                    sibling: None,
                                    saved: None,
                                    packed: None,
                                    parent_objective: lp.objective,
                                    bound,
                                });

                                if up {
                                    lo[j] = value.ceil();
                                } else {
                                    hi[j] = value.floor();
                                }
                            }

                            continue;
                        }

                        children = decision.children;
                        let j = decision.column;
                        Some((j, lp.x[j].floor(), lp.x[j].ceil(), lp.x[j]))
                    } else {
                        split
                    };

                    let pair = if implied_upper
                        && split.is_some()
                        && path.is_empty()
                        && (best.is_finite() || !partition)
                        && !dominated(bound, best)
                        && result.nodes < node_limit
                    {
                        queue.propose(&solver, partition_rows, &lp.x, expired)
                    } else {
                        None
                    };

                    if split.is_some()
                        && let Some(rins) = &mut rins
                        && rins.due(result.nodes)
                        && !dominated(bound, best)
                        && !expired()
                        && rins.improve(
                            original,
                            integer_columns,
                            &lp.x,
                            &settings,
                            &mut result,
                            &solver,
                        )
                    {
                        best = sign * result.incumbent.as_ref().expect("improved").objective;
                    }

                    // Rounding integers can expose a few ulps of drift in
                    // continuous values on a tightly scaled or big-M active row.
                    let retry = split.is_none().then(|| lp.x.clone());

                    if let Some(point) = take_candidate(
                        node,
                        node.row_bounds(),
                        &mut lp.x,
                        integer_columns,
                        solver.settings.tolerance,
                    )
                    .and_then(|point| {
                        if scaled.is_some() || implied_upper || unit_covered || linked.is_some() {
                            candidate(
                                original,
                                point.x,
                                integer_columns,
                                solver.settings.tolerance,
                            )
                        } else {
                            Some(point)
                        }
                    })
                    .or_else(|| {
                        let mut x = retry?;

                        if scaled.is_some()
                            && integer_columns.len() < original.num_vars()
                            && let Some(point) = repair::continuous(
                                original,
                                integer_columns,
                                x.clone(),
                                solver.settings.tolerance,
                            )
                        {
                            return Some(point);
                        }

                        for v in &mut x {
                            if (*v - v.round()).abs() <= 1e-6 {
                                *v = v.round();
                            }
                        }
                        candidate(original, x, integer_columns, solver.settings.tolerance)
                    }) && sign * point.objective < best
                        && bound - sign * point.objective
                            <= solver.settings.tolerance * point.objective.abs().max(1.0)
                    {
                        best = sign * point.objective;
                        result.set_incumbent(point, start);
                    }

                    // Allow up to four sparse scans after a finished LP.
                    // Keep the repaired point in reserve so it
                    // cannot displace another heuristic's better assignment.
                    if root_round
                        && split.is_some()
                        && result.incumbent.is_none()
                        && let super::Backend::Simplex(simplex) = &mut solver.backend
                        && let Some(point) = repair::coordinate(
                            original,
                            integer_columns,
                            &mut lp.x,
                            settings.tolerance.min(1e-8),
                            simplex.price_work(),
                            4,
                            expired,
                        )
                        && result.improves(&point, sign, bound)
                    {
                        if dominated(bound, sign * point.objective) {
                            best = sign * point.objective;
                            result.set_incumbent(point, start);
                        } else if reserve
                            .as_ref()
                            .is_none_or(|(old, _)| sign * point.objective < sign * old.objective)
                        {
                            reserve = Some((point, start.elapsed()));
                        }
                    }

                    if let Some(root) = root_hint.as_ref()
                        && !improved
                        && !dominated(bound, best)
                        && (!pumped || result.incumbent.is_some())
                        && result.nodes < node_limit
                        && !expired()
                    {
                        let had = result.incumbent.is_some();
                        improved = had;
                        pumped = true;
                        let deadline = settings
                            .time_limit
                            .map(|t| start.elapsed() + t.saturating_sub(start.elapsed()) / 10);

                        // The regular and the sibling search share one budget.
                        let mut budget = neighborhood::Budget {
                            calls: neighborhood::CALLS,
                            nodes: &mut result.nodes,
                            node_limit,
                            iterations: &mut result.iterations,
                            settings: &settings,
                            start,
                            deadline,
                        };

                        let mut limits = settings.clone();
                        limits.time_limit = deadline.map(|t| t.saturating_sub(start.elapsed()));

                        let mut found = neighborhood::run(
                            prepared.take(),
                            original,
                            integer_columns,
                            root,
                            result.incumbent.as_ref(),
                            &limits,
                            &mut |lp| budget.ask(lp),
                        );

                        // Without a point this block does not run again, so
                        // each search probes the two children at most once.
                        if cfg!(feature = "sibling-probes")
                            && found.is_none()
                            && result.incumbent.is_none()
                        {
                            found = neighborhood::probe(
                                original,
                                integer_columns,
                                root,
                                &limits,
                                &mut budget,
                            );
                        }

                        if let Some(trial) = found
                            && sign * trial.objective < best
                        {
                            best = sign * trial.objective;
                            result.set_incumbent(trial, start);
                        }
                    }

                    // A finite box can amplify a one-ulp reduced cost as
                    // severely as a free column. Try a common denominator
                    // before retaining a weak bound on an integral leaf.
                    if split.is_none()
                        && !dominated(bound, best)
                        && !expired()
                        && let Some(repaired) = certificate::rational_bound(
                            node,
                            certificate_box.as_ref().unwrap_or(node.var_bounds()),
                            &lp.y,
                        )
                    {
                        bound = bound.max(repaired);
                    }

                    // Reuse a single tableau row for both branches. A root
                    // repair can supply a target without changing the order
                    // of a search that still has an open gap.
                    let target = if root_round {
                        reserve
                            .as_ref()
                            .map_or(best, |(p, _)| best.min(sign * p.objective))
                    } else {
                        best
                    };

                    let last_node = result.nodes >= node_limit;

                    if pair.is_none()
                        && (last_node || target.is_finite())
                        && children.contains(&f64::NEG_INFINITY)
                        && !dominated(bound, best)
                        && !expired()
                        && let Some(branch) = split
                        && settings.iteration_limit.saturating_sub(result.iterations) >= 2
                        && let super::Backend::Simplex(simplex) = &mut solver.backend
                        && let Some(direction) =
                            simplex.price_direction(&solver.problem, &lp.y, branch.0)
                    {
                        let pricing = prices::Split {
                            gap: target - bound,
                            last_node,
                            step: node_step,
                        };
                        let side = pricing.price(
                            &mut solver.problem,
                            &lp.y,
                            branch,
                            direction,
                            &mut result.iterations,
                            expired,
                        );

                        for (child, b) in children.iter_mut().zip(side) {
                            *child = child.max(b);
                        }
                        // A feasible point and a price can round in opposite
                        // directions. Weakening a lower bound is always safe.
                        bound = bound.max(children[0].min(children[1]).min(target));

                        if root_round
                            && let Some((point, _)) = &reserve
                            && dominated(bound, sign * point.objective)
                            && result.improves(point, sign, bound)
                        {
                            let (point, when) = reserve.take().expect("checked reserved point");
                            best = sign * point.objective;
                            result.first_incumbent_time =
                                Some(result.first_incumbent_time.map_or(when, |t| t.min(when)));
                            result.set_incumbent(point, start);
                        }
                    }

                    let node = &solver.problem;

                    if !dominated(bound, best)
                        && let Some((j, floor, ceil, value)) = split
                    {
                        if let Some(pair) = pair
                            && let super::Backend::Simplex(simplex) = &solver.backend
                        {
                            queue.split(pair, bound, simplex);
                            bound = queue
                                .next(&mut lo, &mut hi, &mut solver)
                                .expect("two queued children");
                            continue;
                        }

                        // Continue a few early dives if the incumbent is still
                        // far from this node's bound. This changes only the
                        // visit order. Both children stay in the search.
                        let dive = !best.is_finite()
                            || (!cover_queue
                                && result.nodes < 128
                                && best - bound > 0.02 * best.abs().max(1.));

                        if (unit_covered || cover_queue)
                            && path.is_empty()
                            && let super::Backend::Simplex(simplex) = &solver.backend
                            && queue.column(j, value >= 0.5, dive, bound, simplex)
                        {
                            if !dive {
                                bound = queue
                                    .next(&mut lo, &mut hi, &mut solver)
                                    .expect("queued children");
                            } else if value >= 0.5 {
                                lo[j] = 1.;
                            } else {
                                hi[j] = 0.;
                            }

                            continue;
                        }

                        spare = (lp.x, lp.y);

                        // Only the chosen split inherits its directional bounds.
                        // Backtracking must restore the sibling's own bound.
                        if let Some(cut) = &gate_cut {
                            let priced = cut.children(&lo, &hi, j);

                            for (child, price) in children.iter_mut().zip(priced) {
                                *child = child.max(price);
                            }
                        }

                        let left = ((lo[j], floor), bound.max(children[0]));
                        let right = ((ceil, hi[j]), bound.max(children[1]));
                        let (first, second) = if value - floor < ceil - value {
                            (left, right)
                        } else {
                            (right, left)
                        };
                        // On wide problems a distant descendant can leave thousands
                        // of nonbasic columns on the wrong side for a sibling.
                        // Bound saved basis storage to four MiB per search.
                        let saved = if learn
                            && node.num_vars() >= 2048
                            && node.num_vars() / 8 >= node.num_rows()
                            && path.len()
                                < (4 << 20)
                                    / (size_of::<SavedBasis>()
                                        + node.num_vars()
                                        + 24 * node.num_rows())
                            && let super::Backend::Simplex(simplex) = &solver.backend
                        {
                            Some(Box::new(SavedBasis {
                                rows: simplex.partition_basis(),
                                sides: simplex.basis().0.to_vec(),
                            }))
                        } else {
                            None
                        };

                        // Count the bases still held on the path against the budget.
                        let packed = if let Some(pool) = &pool
                            && let super::Backend::Simplex(simplex) = &solver.backend
                            && pool.keeps((path.len() + 1) * simplex.packed_bytes())
                        {
                            Some(simplex.pack_basis())
                        } else {
                            None
                        };

                        path.push(Branch {
                            saved,
                            packed,
                            col: j,
                            value,
                            original: (lo[j], hi[j]),
                            sibling: Some(second.0),
                            parent_objective: lp.objective,
                            bound: second.1,
                        });
                        ((lo[j], hi[j]), bound) = first;

                        // A wide assignment can descend hundreds of levels
                        // before closing its first leaf. Revisit weaker
                        // branches early when only the global price has
                        // a known step. Never round a child bound here.
                        if result.nodes < EARLY_CHOICES
                            && best.is_finite()
                            && let Some(step) = choice_step
                            && pool
                                .as_ref()
                                .is_some_and(|p| p.should_defer(&path, bound, step))
                        {
                            deferred = Some(bound);
                        } else {
                            continue;
                        }
                    }
                }
                Status::NumericalError if best.is_finite() => {
                    // The LP failed to produce a certified solution. The
                    // Lagrangian box minimum is valid for *any* row prices.
                    // Retain the inherited bound if the price check fails.
                    if let Some(b) =
                        checked().or_else(|| certificate::repair_prices(node, domain, &lp.y))
                    {
                        bound = bound.max(b);
                    }
                }
                _ => break NumericalError,
            }
        }

        // An integral LP point can have a weak certified bound. Keep the
        // entire leaf in the global gap while exploring its siblings. A
        // better incumbent can close it later without another LP solve.
        if deferred.is_none() {
            closed = closed.min(bound);
        }

        // Without this, depth-first backtracking leaves the root's other
        // child open until the first subtree is exhausted, so the global
        // bound cannot rise. Plunge while the deepest sibling is close to
        // the weakest open bound, otherwise park the path and resume there.
        if let Some(pool) = &mut pool {
            let open = path.iter().filter(|b| b.sibling.is_some()).map(|b| b.bound);
            let deepest = open.clone().next_back();
            let lower = open.fold(pool.lower(), f64::min);

            if deferred.is_some()
                || deepest.is_none_or(|b| !pool.full() && b - lower > PLUNGE * (best - lower))
            {
                pool.park(&mut path, &mut lo, &mut hi, deferred);

                if let Some((next, basis)) = pool.resume(&mut path, &mut lo, &mut hi) {
                    if let Some(basis) = basis
                        && let super::Backend::Simplex(simplex) = &mut solver.backend
                    {
                        simplex.restore_packed(&solver.problem, &basis);
                    }

                    bound = next;
                    continue;
                }
            }
        }

        while let Some(branch) = path.last_mut() {
            let j = branch.col;

            if let Some(sibling) = branch.sibling.take() {
                (lo[j], hi[j]) = sibling;

                if let Some(saved) = branch.saved.take()
                    && let super::Backend::Simplex(simplex) = &mut solver.backend
                {
                    simplex.restore_branch(&solver.problem, &saved.rows, &saved.sides);
                }

                bound = branch.bound;
                continue 'search;
            }
            (lo[j], hi[j]) = branch.original;
            path.pop();
        }

        if let Some(next) = queue.next(&mut lo, &mut hi, &mut solver) {
            bound = next;
            continue;
        }

        break if dominated(closed, best) {
            Optimal
        } else if closed == f64::INFINITY && result.incumbent.is_none() {
            Infeasible
        } else {
            NumericalError
        };
    };

    if learn && let Some(l) = learning {
        l.export(brancher);
    }

    let global = lowest(bound, closed, best, &path, &queue, &pool);

    // Keep this fallback out of branching and pruning. It may improve
    // an interrupted result only after checking the entire frontier.
    if let Some((point, when)) = reserve
        && sign * point.objective >= global.unwrap_or(f64::NEG_INFINITY)
    {
        if matches!(result.status, TimeLimit | NodeLimit | IterationLimit)
            && sign * point.objective < best
        {
            best = sign * point.objective;
            result.incumbent = Some(point);
        }

        if result.incumbent.is_some() {
            result.first_incumbent_time =
                Some(result.first_incumbent_time.map_or(when, |t| t.min(when)));
        }
    }

    if let Some(global) = global {
        // A stronger start can change the plunge order and lose a
        // proof under a fixed node budget. Keep the repacked schedule
        // for the final comparison against the entire frontier.
        if let Some(point) = repacked
            && result.improves(&point, sign, global)
        {
            best = sign * point.objective;
            result.set_incumbent(point, start);

            if matches!(result.status, NodeLimit | IterationLimit) && dominated(global, best) {
                result.status = Optimal;
            }
        }
        result.best_bound = Some(sign * global);

        if best.is_finite() {
            result.gap = Some((best - global) / best.abs().max(1.0));
        }
    }

    result.solve_time = start.elapsed();
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sparse::Csr;

    #[test]
    fn improvements_respect_sense_bound_and_first_point_time() {
        let mut result = MilpSolution::presolve(MilpStatus::NodeLimit, Duration::ZERO);
        let point = |objective| Incumbent {
            x: vec![1.],
            objective,
            violation: 0.,
        };

        let start = Instant::now();
        result.set_incumbent(point(4.), start);
        let first = result.first_incumbent_time;
        assert!(first.is_some());
        assert!(!result.improves(&point(4.), 1., 3.));
        assert!(!result.improves(&point(2.), 1., 3.));
        assert!(result.improves(&point(3.), 1., 3.));
        assert!(!result.improves(&point(7.), -1., -6.));
        assert!(result.improves(&point(5.), -1., -6.));
        result.set_incumbent(point(5.), start);
        assert_eq!(result.first_incumbent_time, first);
        assert_eq!(result.incumbent.unwrap().objective, 5.);
    }

    #[test]
    fn set_bits_in_order_include_the_last_position() {
        for word in [0_u64, 1, 0x401404, 1 << 63, u64::MAX] {
            assert!(bits(word).eq((0..64).filter(|i| word >> i & 1 != 0)));
            let wide = u128::from(word) << 64 | u128::from(word.reverse_bits());
            assert!(wide_bits(wide).eq((0..128).filter(|i| wide >> i & 1 != 0)));
        }
    }

    #[test]
    fn switch_mask_requires_distinct_full_binary_domains() {
        let vars = Bounds::new(vec![0., 0., 1., 0.], vec![1., 2., 1., 1.]).unwrap();
        assert_eq!(
            binary_mask(&vars, &[3, 0]),
            Some(vec![true, false, false, true])
        );

        for columns in [[0, 0], [1, 0], [2, 3]] {
            assert!(binary_mask(&vars, &columns).is_none());
        }
    }

    #[test]
    fn sparse_point_checks_match_exact_products_at_the_row_sides() {
        let tiny = f64::from_bits(1);
        let check = |a: &[f64], x: &[f64]| {
            let terms = a.iter().zip(x).map(|(&c, &v)| [c, v]);
            let entries = a.iter().enumerate().map(|(j, &c)| (0, j, c));
            let mut p = Problem::minimize(
                a.to_vec(),
                Csr::from_triplets(1, a.len(), entries).unwrap(),
                Bounds::free(1),
                Bounds::free(a.len()),
            )
            .unwrap();

            let center = rounded_dot(terms.clone());

            for side in [0., -tiny, center, center.next_down(), center.next_up()] {
                if !side.is_finite() {
                    continue;
                }
                p.set_offset(-side).unwrap();

                for sign in [1., -1.] {
                    let slack = rounded_dot(
                        terms
                            .clone()
                            .map(|[a, x]| [sign * a, x])
                            .chain([[-sign * side, 1.]]),
                    );

                    if sign == 1. {
                        assert_eq!(point_objective(&p, x).to_bits(), slack.to_bits());
                    }
                    let (lo, hi) = if sign == 1. {
                        (side, f64::INFINITY)
                    } else {
                        (f64::NEG_INFINITY, side)
                    };
                    let distance = if slack.is_sign_negative() {
                        (-slack).max(tiny)
                    } else {
                        0.
                    };
                    assert_eq!(row_distance(&p, x, 0, lo, hi), distance);
                }
            }
        };
        check(&[1., 0., -1.], &[-0., f64::MAX, 0.]);
        check(&[tiny], &[-0.5]);
        check(&[1., f64::EPSILON], &[1., 0.5]);
        check(&[f64::MAX, 1., -f64::MAX], &[2., 1., 2.]);
        check(&[f64::MAX], &[1.]);

        let mut next = random_index(387315);

        for _ in 0..512 {
            let a: [f64; 12] =
                std::array::from_fn(|_| (next(17) as f64 - 8.) * 2_f64.powi(next(121) as i32 - 60));

            let x: [f64; 12] = std::array::from_fn(|_| match next(4) {
                0 | 1 => 0.,
                2 => 1.,
                _ => (next(1000) as f64 - 500.) / 99.,
            });
            check(&a, &x);
        }
    }

    #[test]
    fn ordered_and_permuted_binary_lists_require_the_same_domains() {
        let mut p = Problem::minimize(
            vec![1.; 4],
            Csr::from_triplets(1, 4, [(0, 1, 1.)]).unwrap(),
            Bounds::at_least(vec![0.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();

        let ordered = [0, 1, 2, 3];
        let shuffled = [2, 3, 1, 0];
        assert!(binary(&p, &ordered) && binary(&p, &shuffled));
        assert!(!binary(&p, &[0, 1, 3, 3]));
        assert!(!binary(&p, &[0, 1, 2]));

        for ids in [[0, 1, 4, 5], [0, 4, 2, 3], [4, 4, 2, 0]] {
            assert_eq!(
                solve_milp(&p, &ids, Settings::default(), 0).unwrap_err(),
                MilpError::InvalidColumn(4)
            );
        }

        for j in 0..4 {
            let mut hi = vec![1.; 4];
            hi[j] = 2.;
            p.set_var_bounds(Bounds::new(vec![0.; 4], hi).unwrap())
                .unwrap();
            assert!(!binary(&p, &ordered) && !binary(&p, &shuffled));
        }
    }

    #[test]
    fn interrupted_presolve_retains_the_bound_in_the_original_sense() {
        let time = Duration::from_millis(40);
        let initial = || MilpSolution::presolve(MilpStatus::Infeasible, Duration::ZERO);
        let open = initial().finish_presolve(MilpStatus::TimeLimit, 1., -7., time);
        assert_eq!(open.best_bound, Some(-7.));
        assert_eq!(open.gap, None);

        for sign in [1., -1.] {
            let mut found = initial();
            found.incumbent = Some(Incumbent {
                x: vec![1.],
                objective: sign * 8.,
                violation: 0.,
            });

            found.first_incumbent_time = Some(Duration::ZERO);

            let stopped = found.finish_presolve(MilpStatus::TimeLimit, sign, 6., time);
            assert_eq!(stopped.status, MilpStatus::TimeLimit);
            assert_eq!(stopped.first_incumbent_time, Some(Duration::ZERO));
            assert_eq!(stopped.best_bound, Some(sign * 6.));
            assert_eq!(stopped.gap, Some(0.25));
            assert_eq!(stopped.solve_time, time);
        }

        let unknown = initial().finish_presolve(MilpStatus::TimeLimit, 1., f64::NEG_INFINITY, time);
        assert_eq!(unknown.best_bound, None);
        assert_eq!(unknown.gap, None);
    }

    #[test]
    fn packing_order_preserves_columns_offset_and_row_restrictions() {
        let n = 128;
        let columns = (0..n).collect::<Vec<_>>();
        let matrix = Csr::from_triplets(
            n,
            n,
            (0..n).flat_map(|i| {
                let j = n - i - 1;
                [(i, j, 1.), (i, (j + 1) % n, 1.)]
            }),
        )
        .unwrap();

        let mut p = Problem::maximize(
            vec![1.; n],
            matrix,
            Bounds::at_most(vec![1.; n]).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap()
        .with_offset(7.)
        .unwrap();
        let sorted = ordered_packing(&p, &columns).unwrap();
        assert_eq!(sorted.offset(), 7.);
        assert_eq!(sorted.sense(), p.sense());
        assert_eq!(sorted.constraints().row(0).0, &[0, 1]);
        assert!(ordered_packing(&sorted, &columns).is_none());
        let x = columns
            .iter()
            .map(|&j| f64::from(j % 2 == 0))
            .collect::<Vec<_>>();
        assert_eq!(
            candidate(&sorted, x.clone(), &columns, 0.)
                .unwrap()
                .objective,
            71.
        );
        assert_eq!(candidate(&p, x, &columns, 0.).unwrap().objective, 71.);
        let mut rhs = vec![1.; n];
        rhs[0] = 0.;
        p.set_row_bounds(Bounds::at_most(rhs).unwrap()).unwrap();
        assert!(ordered_packing(&p, &columns).is_none());
    }

    #[test]
    fn a_large_row_side_does_not_hide_a_small_violation() {
        // The activity rounds to exactly 2^30 even when x misses the
        // equality by twice the requested tolerance.
        let side = (1_u64 << 30) as f64;
        let p = Problem::minimize(
            vec![0., 1.],
            Csr::from_triplets(1, 2, [(0, 0, side), (0, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![side]).unwrap(),
            Bounds::new(vec![0., -1.], vec![1., 1.]).unwrap(),
        )
        .unwrap();

        for sign in [-1., 1.] {
            assert!(candidate(&p, vec![1., sign * 2e-8], &[0], 1e-8).is_none());
            let point = candidate(&p, vec![1., sign * 5e-9], &[0], 1e-8).unwrap();
            assert_eq!(point.violation, 5e-9);
        }
    }

    #[test]
    fn small_row_coefficients_tighten_only_the_row_tolerance() {
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(1, 1, [(0, 0, 0.125)]).unwrap(),
            Bounds::at_most(vec![0.]).unwrap(),
            Bounds::new(vec![0.], vec![1.]).unwrap(),
        )
        .unwrap();

        // The unscaled residual is below tolerance in both cases.
        assert!(candidate(&p, vec![2e-8], &[], 1e-8).is_none());
        let point = candidate(&p, vec![8e-9], &[], 1e-8).unwrap();
        assert_eq!(point.violation, 1e-9);
        let point = candidate(&p, vec![-8e-9], &[], 1e-8).unwrap();
        assert_eq!(point.violation, 8e-9);

        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(candidate(&p, vec![v], &[], 1e-8).is_none());
        }
    }

    #[test]
    fn projected_row_checks_keep_the_original_point_and_price() {
        let step = 1. / (1_u64 << 30) as f64;
        // Both coordinates miss their box in opposite directions. The
        // projected point has the larger row residual but a different cost.
        let p = Problem::minimize(
            vec![1., -1.],
            Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, -2.)]).unwrap(),
            Bounds::equal_to(vec![-4. * step]).unwrap(),
            Bounds::new(vec![0., -1.], vec![1., 0.]).unwrap(),
        )
        .unwrap();

        let x = vec![-step, step];
        let accepted = candidate(&p, x.clone(), &[], 4. * step).unwrap();
        assert_eq!(accepted.x, x);
        assert_eq!(accepted.objective, -2. * step);
        assert_eq!(accepted.violation, 4. * step);
        assert!(candidate(&p, x, &[], 3. * step).is_none());
    }

    #[test]
    fn a_bound_violation_cannot_stand_in_for_a_big_m_row() {
        // y + 1e9 s >= 1 with y binary and the slack s fixed at 0, so min y
        // is 1. Rounding y to 0 leaves s = 1e-9, within the tolerance of its
        // bound, to satisfy the row. At s = 0 the row misses by 1.
        let problem = Problem::minimize(
            vec![1.0, 0.0],
            Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1e9)]).unwrap(),
            Bounds::at_least(vec![1.0]).unwrap(),
            Bounds::new(vec![0.0, 0.0], vec![1.0, 0.0]).unwrap(),
        )
        .unwrap();
        assert!(candidate(&problem, vec![2e-10, 1e-9], &[0], 1e-8).is_none());

        let point = candidate(&problem, vec![1.0 - 2e-10, 0.0], &[0], 1e-8).unwrap();
        assert_eq!((point.x, point.objective), (vec![1.0, 0.0], 1.0));
    }
}
