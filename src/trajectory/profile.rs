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

pub(super) fn forced() -> Option<bool> {
    CURRENT
        .get()
        .map(|(path, _)| matches!(path, Path::Structured))
}

thread_local! {
    static CURRENT: Cell<Option<(Path, Timings)>> = const { Cell::new(None) };
}

/// Measure calls made on this thread during `run`.
pub fn measure<T>(path: Path, run: impl FnOnce() -> T) -> (T, Timings) {
    struct Restore(Option<(Path, Timings)>);

    impl Drop for Restore {
        fn drop(&mut self) {
            CURRENT.set(self.0);
        }
    }

    let _previous = Restore(CURRENT.replace(Some((path, Timings::default()))));
    let result = run();
    (result, CURRENT.get().expect("a measurement is active").1)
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

        if let Some((path, mut t)) = CURRENT.get() {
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
            CURRENT.set(Some((path, t)));
        }
    }
}
