//! Per-thread timings for the trajectory benchmark.

use super::Instant;
use std::cell::Cell;
use std::time::Duration;

/// Accumulated wall time in the two measured phases.
#[derive(Clone, Copy, Debug, Default)]
pub struct Timings {
    /// Time in the complete derivative callback, including Newton probes.
    pub jacobian: Duration,
    /// Number of derivative callbacks.
    pub evaluations: usize,
    /// Time in active, sparse and general QP routines.
    pub qp: Duration,
    /// Number of QP calls, including retries.
    pub subproblems: usize,
}

/// Override the automatic threshold for matched measurements.
#[derive(Clone, Copy, Debug)]
pub enum Path {
    /// One horizon sweep per variable.
    Forward,
    /// Stage blocks and adjoints.
    Structured,
}

/// Counts from one solve with automatic derivative selection.
#[derive(Clone, Copy, Debug, Default)]
pub struct Counts {
    /// All active, sparse and general QP calls, including corrections.
    pub subproblems: usize,
    /// Accepted steps of the feasibility subproblem.
    pub restorations: usize,
}

#[derive(Clone, Copy, Default)]
struct Record {
    path: Option<Path>,
    timings: Timings,
    restorations: usize,
}

pub(super) fn forced() -> Option<bool> {
    CURRENT
        .get()?
        .path
        .map(|path| matches!(path, Path::Structured))
}

pub(crate) fn restored() {
    if let Some(mut record) = CURRENT.get() {
        record.restorations += 1;
        CURRENT.set(Some(record));
    }
}

thread_local! {
    static CURRENT: Cell<Option<Record>> = const { Cell::new(None) };
}

/// Measure calls made on this thread during `run`.
pub fn measure<T>(path: Path, run: impl FnOnce() -> T) -> (T, Timings) {
    let (result, record) = record(Some(path), run);
    (result, record.timings)
}

/// Count subproblems on this thread without forcing a derivative path.
pub fn measure_auto<T>(run: impl FnOnce() -> T) -> (T, Counts) {
    let (result, record) = record(None, run);
    (
        result,
        Counts {
            subproblems: record.timings.subproblems,
            restorations: record.restorations,
        },
    )
}

fn record<T>(path: Option<Path>, run: impl FnOnce() -> T) -> (T, Record) {
    struct Restore(Option<Record>);

    impl Drop for Restore {
        fn drop(&mut self) {
            CURRENT.set(self.0);
        }
    }

    let _previous = Restore(CURRENT.replace(Some(Record {
        path,
        ..Record::default()
    })));

    let result = run();
    (result, CURRENT.get().expect("a measurement is active"))
}

pub(crate) enum Phase {
    Jacobian,
    Qp,
}

impl Phase {
    pub(crate) fn start(self) -> Option<impl Drop> {
        CURRENT.get().map(|_| Timer(self, Instant::now()))
    }
}

struct Timer(Phase, Instant);

impl Drop for Timer {
    fn drop(&mut self) {
        let elapsed = self.1.elapsed();

        if let Some(mut record) = CURRENT.get() {
            let t = &mut record.timings;

            match self.0 {
                Phase::Jacobian => {
                    t.evaluations += 1;
                    t.jacobian += elapsed;
                }
                Phase::Qp => {
                    t.subproblems += 1;
                    t.qp += elapsed;
                }
            }

            CURRENT.set(Some(record));
        }
    }
}
