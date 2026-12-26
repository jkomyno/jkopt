//! Cancellation and progress of a running solve, shared between threads.

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
use std::time::Duration;

use super::{Instant, Settings};

/// A handle to stop a running solve and to watch its progress.
///
/// Clones refer to the same handle. Put one in [`Settings::control`] and keep
/// another, for example on the thread that handles user input. A cancelled
/// solve stops where an expired time limit would stop it. It reports
/// [`Status::Interrupted`](crate::Status::Interrupted) or
/// [`MilpStatus::Interrupted`](crate::MilpStatus::Interrupted) with the best
/// point it has. Setting up a [`Solver`](crate::Solver) cannot be interrupted.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Control, Csr, Problem, Settings, Solver, Status};
///
/// let lp = Problem::minimize(vec![1.], Csr::from_triplets(1, 1, [(0, 0, 1.)])?,
///     Bounds::at_least(vec![2.])?, Bounds::nonnegative(1))?;
/// let control = Control::new();
/// let settings = Settings { control: Some(control.clone()), ..Settings::default() };
/// let mut solver = Solver::new_simplex(&lp, settings)?;
///
/// control.cancel(); // Usually called from another thread.
/// assert_eq!(solver.solve().status, Status::Interrupted);
/// control.reset();
/// assert_eq!(solver.solve().status, Status::Optimal);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, Default)]
pub struct Control {
    shared: Arc<Shared>,
    // Held by solves inside another solve. Their caller reports for them.
    nested: bool,
}

#[derive(Debug)]
struct Shared {
    cancelled: AtomicBool,
    iterations: AtomicU64,
    nodes: AtomicU64,
    // Bits of an `f64`, NaN while unknown.
    incumbent: AtomicU64,
    root_bound: AtomicU64,
    strengthened_bound: AtomicU64,
    tree_lps: AtomicU64,
    tree_lp_time: AtomicU64,
    mir_rounds: AtomicU64,
    mir_time: AtomicU64,
    best_bound: AtomicU64,
    gap_times: [AtomicU64; 4],
}

const UNKNOWN: u64 = f64::NAN.to_bits();
const UNREACHED: u64 = u64::MAX;

impl Default for Shared {
    fn default() -> Self {
        Self {
            cancelled: AtomicBool::new(false),
            iterations: AtomicU64::new(0),
            nodes: AtomicU64::new(0),
            incumbent: AtomicU64::new(UNKNOWN),
            root_bound: AtomicU64::new(UNKNOWN),
            strengthened_bound: AtomicU64::new(UNKNOWN),
            tree_lps: AtomicU64::new(0),
            tree_lp_time: AtomicU64::new(0),
            mir_rounds: AtomicU64::new(0),
            mir_time: AtomicU64::new(0),
            best_bound: AtomicU64::new(UNKNOWN),
            gap_times: std::array::from_fn(|_| AtomicU64::new(UNREACHED)),
        }
    }
}

/// How far a solve has come. Fields are read one at a time while the solve
/// runs, so they can belong to neighboring steps.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Progress {
    /// Iterations of the current method, or of the whole mixed-integer search.
    pub iterations: u64,
    /// LP solves started by a mixed-integer search.
    pub nodes: u64,
    /// Objective of the best verified integer point.
    pub incumbent: Option<f64>,
    /// Global bound on the optimal objective of a mixed-integer search.
    pub best_bound: Option<f64>,
    /// Time spent looking for mixed-integer rounding cuts, including failed rounds.
    pub mir_time: Duration,
    /// Rounds that added mixed-integer rounding cuts.
    pub mir_rounds: u64,
    /// Time in the main search LP calls, including root reoptimizations.
    pub tree_lp_time: Duration,
    /// Completed LP calls in the main search, excluding probes and nested solves.
    pub tree_lps: u64,
    /// Latest certified root bound before branching, including root cuts.
    pub strengthened_bound: Option<f64>,
    /// Certified bound after the first optimal root relaxation, including presolve.
    pub root_bound: Option<f64>,
    /// First observed times to MILP relative gaps of 10%, 1%, 0.1% and 0.01%.
    /// Each uses a verified incumbent and a finite global bound from the
    /// same node report or the final answer. The denominator is the larger
    /// of one and the absolute incumbent objective. An unobserved gap is
    /// `None`, including when the solve returns only a feasible point.
    pub gap_times: [Option<Duration>; 4],
}

impl Control {
    /// Creates a handle that has not been cancelled.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Asks the solve to stop at its next check. Later solves with this handle
    /// stop too, until [`reset`](Self::reset).
    pub fn cancel(&self) {
        self.shared.cancelled.store(true, Relaxed);
    }

    /// Withdraws a cancellation, so that the next solve can run.
    pub fn reset(&self) {
        self.shared.cancelled.store(false, Relaxed);
    }

    /// Whether [`cancel`](Self::cancel) is in effect.
    #[must_use]
    pub fn is_cancelled(&self) -> bool {
        self.shared.cancelled.load(Relaxed)
    }

    /// The latest progress of the solve that uses this handle. A
    /// mixed-integer search updates it before each node.
    #[must_use]
    pub fn progress(&self) -> Progress {
        let known = |bits: &AtomicU64| {
            let value = f64::from_bits(bits.load(Relaxed));
            (!value.is_nan()).then_some(value)
        };
        Progress {
            iterations: self.shared.iterations.load(Relaxed),
            nodes: self.shared.nodes.load(Relaxed),
            incumbent: known(&self.shared.incumbent),
            root_bound: known(&self.shared.root_bound),
            strengthened_bound: known(&self.shared.strengthened_bound),
            tree_lps: self.shared.tree_lps.load(Relaxed),
            tree_lp_time: Duration::from_nanos(self.shared.tree_lp_time.load(Relaxed)),
            mir_rounds: self.shared.mir_rounds.load(Relaxed),
            mir_time: Duration::from_nanos(self.shared.mir_time.load(Relaxed)),
            best_bound: known(&self.shared.best_bound),
            gap_times: std::array::from_fn(|i| {
                let ns = self.shared.gap_times[i].load(Relaxed);
                (ns != UNREACHED).then(|| Duration::from_nanos(ns))
            }),
        }
    }

    pub(crate) fn report(&self, progress: Progress) {
        if progress.nodes == 0 {
            self.shared.root_bound.store(UNKNOWN, Relaxed);
            self.shared.strengthened_bound.store(UNKNOWN, Relaxed);
            self.shared.tree_lps.store(0, Relaxed);
            self.shared.tree_lp_time.store(0, Relaxed);
            self.shared.mir_rounds.store(0, Relaxed);
            self.shared.mir_time.store(0, Relaxed);
            self.clear_gap_times();
        }
        self.publish(progress);
    }

    pub(super) fn clear_gap_times(&self) {
        for time in &self.shared.gap_times {
            time.store(UNREACHED, Relaxed);
        }
    }

    fn publish(&self, progress: Progress) {
        let bits = |value: Option<f64>| value.map_or(UNKNOWN, f64::to_bits);
        self.shared.iterations.store(progress.iterations, Relaxed);
        self.shared.nodes.store(progress.nodes, Relaxed);
        self.shared
            .incumbent
            .store(bits(progress.incumbent), Relaxed);
        self.shared
            .best_bound
            .store(bits(progress.best_bound), Relaxed);
    }

    // Sample the pair on the solver thread. A concurrent reader could
    // otherwise combine the cost and bound from different search nodes.
    pub(super) fn report_milp(&self, progress: Progress, sign: f64, start: Instant) {
        self.publish(progress);
        let (Some(cost), Some(bound)) = (progress.incumbent, progress.best_bound) else {
            return;
        };
        let gap = sign * (cost - bound) / cost.abs().max(1.);

        if !(0.0..=0.1).contains(&gap) {
            return;
        }

        let mut elapsed = None;

        for (limit, time) in [0.1, 0.01, 0.001, 0.0001]
            .into_iter()
            .zip(&self.shared.gap_times)
        {
            if gap > limit {
                break;
            }

            if time.load(Relaxed) == UNREACHED {
                let ns = elapsed.get_or_insert_with(|| start.elapsed().as_nanos() as u64);
                time.store(*ns, Relaxed);
            }
        }
    }

    // Node reports publish incumbent and global bound. Update these
    // counters independently so nested probes cannot replace root work.
    pub(super) fn record_root(&self, bound: f64) {
        if bound.is_finite() {
            let _ =
                self.shared
                    .root_bound
                    .compare_exchange(UNKNOWN, bound.to_bits(), Relaxed, Relaxed);
            self.shared
                .strengthened_bound
                .store(bound.to_bits(), Relaxed);
        }
    }

    pub(super) fn record_lp(&self, elapsed: Duration) {
        self.shared.tree_lps.fetch_add(1, Relaxed);
        self.shared
            .tree_lp_time
            .fetch_add(elapsed.as_nanos() as u64, Relaxed);
    }

    pub(super) fn record_mir(&self, elapsed: Duration, added: bool) {
        self.shared.mir_rounds.fetch_add(u64::from(added), Relaxed);
        self.shared
            .mir_time
            .fetch_add(elapsed.as_nanos() as u64, Relaxed);
    }

    /// A handle for the solves inside a search. It stops them without
    /// replacing the progress of the search or the status they report to it.
    pub(crate) fn nested(&self) -> Self {
        Self {
            nested: true,
            ..self.clone()
        }
    }
}

/// Handles are equal when they control the same solves.
impl PartialEq for Control {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.shared, &other.shared)
    }
}

impl Eq for Control {}

impl Settings {
    /// Whether the caller asked to stop.
    pub(super) fn cancelled(&self) -> bool {
        self.control.as_ref().is_some_and(Control::is_cancelled)
    }

    /// Whether a solve begun at `start` has to stop.
    pub(super) fn expired(&self, start: Instant) -> bool {
        self.cancelled()
            || self
                .time_limit
                .is_some_and(|limit| start.elapsed() >= limit)
    }

    /// Whether the solve reporting to the caller stopped at its request.
    pub(super) fn interrupted(&self) -> bool {
        self.control
            .as_ref()
            .is_some_and(|control| !control.nested && control.is_cancelled())
    }

    /// Publishes the iterations of a continuous solve.
    pub(super) fn report(&self, iterations: u64) {
        if let Some(control) = &self.control
            && !control.nested
        {
            control.report(Progress {
                iterations,
                ..Progress::default()
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_node_reports_use_unit_scale_and_keep_presolve_milestones() {
        let control = Control::new();
        let start = Instant::now();
        let mut progress = Progress {
            incumbent: Some(0.),
            best_bound: Some(-0.1),
            ..Progress::default()
        };
        control.report_milp(progress, 1., start);
        let first = control.progress().gap_times[0];
        assert!(first.is_some());
        progress.best_bound = Some(-0.01);
        control.report_milp(progress, 1., start);
        let times = control.progress().gap_times;
        assert_eq!(times[0], first);
        assert!(times[1].is_some());
        assert_eq!(times[2..], [None; 2]);
    }

    #[test]
    fn gap_times_require_a_consistent_interval_and_keep_the_first_crossing() {
        for sign in [1., -1.] {
            let control = Control::new();
            let start = Instant::now();
            let report = |bound: Option<f64>| {
                control.report_milp(
                    Progress {
                        nodes: 1,
                        incumbent: Some(-100. * sign),
                        best_bound: bound.map(|b| sign * b),
                        ..Progress::default()
                    },
                    sign,
                    start,
                );
                control.progress().gap_times
            };

            for bound in [None, Some(-99.), Some(-111.), Some(f64::NEG_INFINITY)] {
                assert_eq!(report(bound), [None; 4]);
            }

            let first = report(Some(-110.));
            assert!(first[0].is_some());
            assert_eq!(first[1..], [None; 3]);
            let second = report(Some(-100.0625));
            assert_eq!(second[0], first[0]);
            assert!(second[1].is_some());
            assert_eq!(second[1], second[2]);
            assert_eq!(second[3], None);
            assert_eq!(report(None), second);
            let last = report(Some(-100.));
            assert_eq!(last[..3], second[..3]);
            assert!(last[3] >= second[2]);
        }
    }
}
