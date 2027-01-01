//! Restore an exactly priced point after projecting singleton rows.
//! A shared variable moves by an integer number of local spacings.
//! Eliminate each private movement immediately, keeping the intervals
//! of shared activity it can accommodate. Only original row checks
//! decide whether a proposal is feasible.

use super::super::super::random_index;
use super::{DIM, Goal, Incumbent, Lift, activity_minus, spacing, take_candidate};

mod project;

// The shared columns are bounded in Lift::new. Private slacks do
// not need a search column, even at very coarse spacings.

const BUCKETS: usize = u128::BITS as usize;
const STEPS: f64 = 32768.;

struct Grid<'a> {
    center: &'a [f64],
    step: &'a [f64],
    scale: f64,
    radius: f64,
    price: f64,
}

#[derive(Clone, Copy, Default)]
struct Interval {
    lo: i32,
    hi: i32,
}

impl Interval {
    fn center(self) -> i32 {
        // At most STEPS times the ratio of the two spacing limits.
        (self.lo + self.hi) / 2
    }
}

// Accept x if start + k * period <= x <= end + k * period
// for some integer k. Endpoints guide search only. In particular,
// a failed test can never certify infeasibility.
#[derive(Clone, Copy)]
struct Window {
    start: f64,
    end: f64,
    period: f64,
    inv: f64,
}

impl Window {
    fn contains(self, x: f64) -> bool {
        x <= self.end + self.period * ((x - self.start) * self.inv).floor()
    }

    fn narrow(self, lo: &mut f64, hi: &mut f64) {
        let first = ((*lo - self.end) * self.inv).ceil();
        let last = ((*hi - self.start) * self.inv).floor();
        *lo = lo.max(self.start + first * self.period);
        *hi = hi.min(self.end + last * self.period);
    }
}

struct Row {
    terms: std::ops::Range<usize>,
    windows: std::ops::Range<usize>,
    low: f64,
    high: f64,
    weight: f64,
    failures: usize,
}

struct Search {
    rows: Vec<Row>,
    terms: Vec<(usize, f64)>,
    windows: Vec<Window>,
    active: [u128; DIM],
    left: usize,
    phase: usize,
}

impl Search {
    // When a bound moves, revisit its incident rows. Very large
    // systems can share a bucket. This only causes extra visits.
    fn propagate(
        &mut self,
        bounds: &mut [Interval],
        mut queue: u128,
        stop: &impl Fn() -> bool,
    ) -> bool {
        while queue != 0 {
            let first = queue.trailing_zeros() as usize;
            queue &= queue - 1;

            for i in (first..self.rows.len()).step_by(BUCKETS) {
                if self.left == 0 || self.left.is_multiple_of(1024) && stop() {
                    return false;
                }

                self.left -= 1;
                let row = &mut self.rows[i];
                let terms = &self.terms[row.terms.clone()];
                let mut min = 0.;
                let mut max = 0.;

                for &(j, c) in terms {
                    let a = c * f64::from(bounds[j].lo);
                    let b = c * f64::from(bounds[j].hi);
                    min += a.min(b);
                    max += a.max(b);
                }

                // A later window can move an endpoint into an
                // earlier gap. Cap these passes for near misses
                // between two incommensurate periods.
                let mut lo = row.low.max(min);
                let mut hi = row.high.min(max);
                let windows = &self.windows[row.windows.clone()];

                for _ in 0..if windows.len() <= 1 { 1 } else { 12 } {
                    let prev = (lo, hi);

                    for w in windows {
                        w.narrow(&mut lo, &mut hi);
                    }
                    if lo > hi || prev == (lo, hi) {
                        break;
                    }
                }
                if lo > hi {
                    row.failures += 1;
                    return false;
                }
                if min == lo && max == hi {
                    continue;
                }

                // Measure the distance from each extreme in
                // whole steps of the variable being tightened.
                let lower = max - lo;
                let upper = hi - min;

                for &(j, c) in terms {
                    let v = &mut bounds[j];

                    if f64::from(v.hi - v.lo) * c.abs() <= lower.min(upper) {
                        continue;
                    }
                    let (dl, du) = if c > 0. {
                        (lower, upper)
                    } else {
                        (upper, lower)
                    };

                    let l = v.hi.saturating_sub((dl / c.abs() + 1e-8) as i32).max(v.lo);
                    let h = v.lo.saturating_add((du / c.abs() + 1e-8) as i32).min(v.hi);

                    if l > h {
                        row.failures += 1;
                        return false;
                    }

                    if l != v.lo || h != v.hi {
                        *v = Interval { lo: l, hi: h };
                        queue |= self.active[j];
                    }
                }
            }
        }
        true
    }

    // Give extra weight to rows that have closed branches and to
    // directions with little freedom left. Vary their relative
    // importance when restarting in a different box.
    fn choose(&self, bounds: &[Interval], rng: &mut impl FnMut(usize) -> usize) -> Option<usize> {
        let mut score = [0.; DIM];
        let mut best = 0.;
        let mut pick = None;

        for row in &self.rows {
            let terms = &self.terms[row.terms.clone()];
            let mut x = 0.;
            let mut width = 0.;

            for &(j, c) in terms {
                let v = bounds[j];
                width += f64::from(v.hi - v.lo) * c.abs();
                x += f64::from(v.center()) * c;
            }

            if x >= row.low
                && x <= row.high
                && self.windows[row.windows.clone()]
                    .iter()
                    .all(|w| w.contains(x))
            {
                continue;
            }

            let p = 1. + row.weight * width;
            let f = row.failures as f64;
            let pressure = match self.phase % 4 {
                1 => (1. + f.sqrt()) / p,
                2 => (1. + f) / p.sqrt(),
                3 => ((1. + f) / p).sqrt(),
                _ => (1. + f.sqrt()) / p.sqrt(),
            };

            for &(j, _) in terms {
                if bounds[j].lo == bounds[j].hi {
                    continue;
                }
                score[j] += pressure * (1. + rng(21) as f64 / 64.);

                if score[j] > best {
                    best = score[j];
                    pick = Some(j);
                }
            }
        }

        pick
    }

    fn dive(
        &mut self,
        bounds: &mut [Interval],
        depth: usize,
        queue: u128,
        rng: &mut impl FnMut(usize) -> usize,
        stop: &impl Fn() -> bool,
    ) -> bool {
        if depth >= 160 || stop() || !self.propagate(bounds, queue, stop) {
            return false;
        }
        let Some(j) = self.choose(bounds, rng) else {
            return true;
        };
        let v = bounds[j];
        let mid = if self.phase % 2 == 1 && v.lo < 0 && v.hi > 0 {
            0
        } else {
            v.lo + (v.hi - v.lo) * (24 + rng(17) as i32) / 64
        };

        let mut parts = [Interval { hi: mid, ..v }, Interval { lo: mid + 1, ..v }];

        if (v.lo.abs() > v.hi.abs()) ^ (rng(4) == 0) {
            parts.reverse();
        }

        let mut copy = [Interval::default(); DIM];
        let saved = &mut copy[..bounds.len()];
        saved.copy_from_slice(bounds);

        for part in parts {
            bounds.copy_from_slice(saved);
            bounds[j] = part;

            if self.dive(bounds, depth + 1, self.active[j], rng, stop) {
                return true;
            }
            if self.left == 0 || stop() {
                break;
            }
        }
        false
    }

    fn find(
        &mut self,
        lift: &Lift<'_>,
        grid: &Grid<'_>,
        mut budget: usize,
        stop: &impl Fn() -> bool,
        mut check: impl FnMut(&[Interval]) -> Option<Incumbent>,
    ) -> Option<Incumbent> {
        let vars = lift.p.var_bounds();
        let polish = lift.goal == Goal::Polish;
        let mut saved = [Interval::default(); DIM];
        let bounds = &mut saved[..grid.step.len()];
        let mut rng = random_index(73);
        let queue = u128::MAX >> (BUCKETS - self.rows.len().min(BUCKETS));

        for phase in 0..5 {
            self.phase = phase;

            for r in &mut self.rows {
                r.failures = 0;
            }
            for w in [4096., 16384., 2048., 8192., STEPS, 1024.] {
                for _ in 0..if polish { 1 } else { 3 } {
                    let width = if phase == 0 {
                        w
                    } else {
                        w * (0.6 + rng(401) as f64 / 500.)
                    };
                    let work = if phase == 0 { 165_000 } else { 220_000 };

                    if stop() || budget == 0 {
                        return None;
                    }

                    for (k, &unit) in grid.step.iter().enumerate() {
                        let size = ((width * grid.scale).min(grid.radius) / unit).floor();
                        let j = lift.shared[k];
                        bounds[k] = Interval {
                            lo: ((vars.lower()[j] - grid.center[j]) / unit)
                                .ceil()
                                .max(-size) as i32,
                            hi: ((vars.upper()[j] - grid.center[j]) / unit)
                                .floor()
                                .min(size) as i32,
                        };
                    }

                    let cap = work.min(budget);
                    self.left = cap;

                    if self.dive(bounds, 0, queue, &mut rng, stop)
                        && let Some(point) = check(bounds)
                    {
                        return Some(point);
                    }
                    // Bound repeated work even when every trial is
                    // rejected near the root or at final verification.
                    budget = budget.saturating_sub((cap - self.left).max(cap / 8));
                }
            }
        }
        None
    }
}

// The alternate switch assignment and final polish can use
// the same projection storage. Scores are dead before we need
// space to assemble a new point.
#[derive(Default)]
pub(super) struct Probes {
    search: Option<Search>,
    scratch: Vec<f64>,
}

impl Probes {
    pub(super) fn probe(
        &mut self,
        lift: &Lift<'_>,
        mut x: Vec<f64>,
        ids: &[usize],
        price: f64,
        stop: &impl Fn() -> bool,
    ) -> Option<Incumbent> {
        if stop() {
            return None;
        }

        let switches = lift.slot.contains(&super::SWITCH);

        if switches {
            lift.exchange(&mut x, &mut self.scratch, stop);
        }

        let p = lift.p;
        let tol = lift.tol;

        if stop() {
            return None;
        }

        let polish = lift.goal == Goal::Polish;

        if (!polish || lift.has_margin(&x))
            && let Some(point) = take_candidate(p, p.row_bounds(), &mut x, ids, tol)
        {
            return (point.objective == price).then_some(point);
        }

        if lift.shared.is_empty() || x.iter().any(|v| !v.is_finite()) {
            return None;
        }

        let largest = lift.shared.iter().map(|&j| x[j].abs()).fold(1., f64::max);
        let scale = spacing(largest);

        if !scale.is_finite() || scale / 32. > tol {
            return None;
        }

        let mut unit = [0.; DIM];
        let step = &mut unit[..lift.shared.len()];

        let search = self.search.get_or_insert_with(|| Search::new(lift));
        let trial = &mut self.scratch;

        // Reserve room on active sides before using all the tolerance.
        // A retry can change the active rows by exchanging switches.
        // If a narrow window repeatedly splits a box, spend the last
        // part of the row budget on a coarser grid. This reduces the
        // number of small moves between comparable private steps.
        // Each entry gives the margin rule, row visits and maximum
        // ratio of the largest spacing to a movement step.
        let stages: &[(Goal, usize, f64)] = match lift.goal {
            Goal::Interior => &[
                (Goal::Interior, 10_000_000, 32.),
                (Goal::Polish, 1_000_000, 32.),
            ],
            Goal::Full if switches => &[
                (Goal::Interior, 8_500_000, 32.),
                (Goal::Full, 1_000_000, 32.),
                (Goal::Full, 3_500_000, 16.),
            ],
            Goal::Full => &[(Goal::Full, 10_000_000, 32.)],
            Goal::Polish => &[(Goal::Polish, 550_000, 32.)],
        };

        for &(goal, budget, levels) in stages {
            if stop() {
                return None;
            }

            for (unit, &j) in step.iter_mut().zip(&lift.shared) {
                *unit = spacing(x[j]).max(scale / levels);
            }
            let grid = Grid {
                center: &x,
                step,
                scale,
                radius: tol.min(scale * STEPS),
                price,
            };

            if search.project(lift, &grid, goal).is_none() {
                continue;
            }

            let answer = search.find(lift, &grid, budget, stop, |bounds| {
                trial.clone_from(&x);

                for (k, &j) in lift.shared.iter().enumerate() {
                    trial[j] += step[k] * f64::from(bounds[k].center());
                }
                for i in 0..p.num_rows() {
                    lift.set_slack(i, trial);
                }

                if stop() || (polish && !lift.has_margin(trial)) {
                    return None;
                }

                let point = take_candidate(p, p.row_bounds(), trial, ids, tol)?;

                if point.objective == price {
                    Some(point)
                } else {
                    *trial = point.x;
                    None
                }
            });

            if answer.is_some() {
                return answer;
            }
        }
        None
    }
}
