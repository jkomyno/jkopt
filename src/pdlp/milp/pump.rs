//! A feasibility pump whose projections run on warm-started PDHG.
//!
//! PDFP (arXiv 2611.03629, Alg. 1) alternates rounding a relaxation point to
//! an integer target with projecting the target back onto the relaxation in
//! ℓ1 distance over the integer columns. PDFP solves the projection in a
//! saddle form with a box on extra multipliers, which `Problem` cannot
//! express. Here a column whose target is at an end of its domain contributes
//! a linear term, and only a general integer with an interior target uses an
//! auxiliary column `d ≥ |x − t|` with two rows. The structure is built once.
//! Each target changes only the objective and the bounds of those rows.
//!
//! Several trajectories pump at once, as in the multi-trajectory pump of
//! arXiv 2612.07691. Their projections are lanes of one problem in the
//! `relaxation_batch` layout, so one PDHG solve advances all of them over a
//! shared matrix. That solve has one stopping test for every lane, where
//! MT-FP stops each column on its own. After finding a point, hand the
//! search back to the tree if the remaining budget can cover a dive.
//! Otherwise continue with an objective cutoff row, as in cuOpt's
//! improvement mode, and return the best point found.
//!
//! Only points that pass the original-row check leave the pump. A failure
//! says nothing about feasibility, so it never prunes or bounds the search.

use super::propagator::{Domain, Propagator};
use super::{
    Bounds, Control, Duration, Incumbent, Instant, Problem, Settings, Solver, Status, candidate,
    certificate, jump, repair,
};
use crate::Csr;
use std::collections::{HashSet, VecDeque};

// PDFP Table 1: the projection tolerance starts loose and tightens by 2%
// per projection down to a floor.
const START_TOLERANCE: f64 = 1e-2;
const DECAY: f64 = 0.98;
const FLOOR: f64 = 1e-4;
// cuOpt caps every projection at one second of the remaining budget.
const PROJECTION_TIME: Duration = Duration::from_secs(1);
// Even with time left the root search can make better use of more
// iterations after two full redraws.
const MAX_ROUNDS: usize = 50;
// Fischetti, Glover and Lodi's T and R: a stalled round flips between T/2
// and 3T/2 columns, and a perturbation is forced after R quiet rounds.
const FLIPS: u64 = 20;
const RESTART: u32 = 100;
const RETRIES: usize = 10;
// MT-FP: four trajectories, each remembering its last eight targets. A
// repeat flips up to ten random columns, and every trajectory is redrawn
// every twenty rounds.
const TRAJECTORIES: usize = 4;
const RECENT: usize = 8;
const KICKS: usize = 10;
const REDRAW: usize = 20;
// Improvements below the default relative gap of 1e-4 rarely change when
// the search can stop.
const IMPROVEMENT: f64 = 1e-4;
const SEED: u64 = 0x5eed_f1ea_5b1e_0001;
// The projection copies the matrix once per trajectory.
const MAX_NONZEROS: usize = 2_000_000;
// Completing the continuous columns builds a simplex session. Keep it to the
// sizes the neighborhood search accepts.
const COMPLETION_SIZE: usize = 20_000;
const COMPLETION_ITERATIONS: u64 = 4096;
// Nonzero visits of one rounding, as in the first propagation dive of the
// feasibility jump.
const PROPAGATION_BUDGET: usize = 4_000_000;

/// What the pump may spend and how strictly it checks its points.
pub(super) struct Limits {
    /// End of the pump's share of the time limit.
    pub(super) deadline: Option<Instant>,
    /// Remaining capacity for branch decisions and their siblings.
    pub(super) tree_steps: u64,
    /// Iterations left to spend. Every projection and completion LP draws on it.
    pub(super) iterations: u64,
    pub(super) control: Option<Control>,
    /// Absolute feasibility tolerance of an accepted point.
    pub(super) tolerance: f64,
}

/// Pumps from the root relaxation point `root` inside the node box `lo`, `hi`.
///
/// Pumps until the budget, `stop` or the projection gives out. Returns the
/// best point that passed the original rows and when the first one did.
pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    lo: &[f64],
    hi: &[f64],
    root: &[f64],
    limits: &mut Limits,
    stop: impl Fn() -> bool,
) -> Option<(Incumbent, Instant)> {
    if stop() {
        return None;
    }

    let mut pump = Pump::new(p, ids, lo, hi, root, limits)?;
    pump.run(root, &stop)
}

// A small deterministic generator (SplitMix64).
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn fingerprint(values: &[f64]) -> u64 {
    // Adding zero maps -0 to +0, which compares equal.
    values
        .iter()
        .fold(SEED, |h, &v| Rng(h ^ (v + 0.).to_bits()).next())
}

// Integer columns, by position in `ids`, with their node domains.
struct Domains {
    lo: Vec<f64>,
    hi: Vec<f64>,
    general: Vec<usize>,
}

impl Domains {
    fn new(ids: &[usize], lo: &[f64], hi: &[f64]) -> Option<Self> {
        let lo: Vec<_> = ids.iter().map(|&j| lo[j]).collect();
        let hi: Vec<_> = ids.iter().map(|&j| hi[j]).collect();

        if !lo.iter().zip(&hi).all(|(l, h)| l <= h) {
            return None;
        }

        let general = (0..lo.len()).filter(|&i| hi[i] - lo[i] >= 2.).collect();

        Some(Self { lo, hi, general })
    }

    // Each down or up branch removes at least one integer from this
    // path. The sum of domain widths therefore bounds the depth of a
    // dive. Use it to schedule heuristics only. LP work can vary widely.
    fn dive_fits(&self, steps: u64) -> bool {
        self.lo
            .iter()
            .zip(&self.hi)
            .try_fold(steps, |left, (&l, &h)| {
                let width = h - l;

                if !width.is_finite() {
                    return None;
                }
                left.checked_sub(width as u64)
            })
            .is_some()
    }

    fn nearest(&self, x: &[f64]) -> Vec<f64> {
        x.iter()
            .enumerate()
            .map(|(i, v)| v.round().clamp(self.lo[i], self.hi[i]))
            .collect()
    }

    // One unit toward `x`, or away from it at the end of the domain.
    fn shift(&self, target: &mut [f64], i: usize, x: f64) {
        let t = target[i];
        let step = if x >= t { 1. } else { -1. };

        if let Some(v) = [t + step, t - step]
            .into_iter()
            .find(|v| (self.lo[i]..=self.hi[i]).contains(v))
        {
            target[i] = v;
        }
    }
}

struct Trajectory {
    // One integer value per integer column, by position in `ids`.
    target: Vec<f64>,
    visited: HashSet<u64>,
    // The fingerprints of the last `RECENT` targets, oldest first.
    recent: VecDeque<u64>,
    rounds_since_perturb: u32,
    rng: Rng,
}

impl Trajectory {
    fn new(index: usize, target: Vec<f64>) -> Self {
        Self {
            target,
            visited: HashSet::new(),
            recent: VecDeque::with_capacity(RECENT),
            rounds_since_perturb: 0,
            rng: Rng(SEED ^ (index as u64).wrapping_mul(0xd6e8_feb8_6659_fd93)),
        }
    }

    // FP's next target from the rounding `next` of the projection `x`.
    fn step(&mut self, d: &Domains, x: &[f64], mut next: Vec<f64>) {
        if next == self.target {
            let flips = FLIPS / 2 + self.rng.below(FLIPS + 1);
            let mut far: Vec<_> = (0..x.len()).filter(|&i| x[i] != next[i]).collect();
            far.sort_by(|&a, &b| (x[b] - next[b]).abs().total_cmp(&(x[a] - next[a]).abs()));

            for &i in far.iter().take(flips as usize) {
                d.shift(&mut next, i, x[i]);
            }
        }
        self.rounds_since_perturb += 1;
        let h = fingerprint(&next);

        if self.recent.contains(&h) {
            self.rounds_since_perturb = 0;
            self.kick(d, &mut next);
        } else if self.visited.contains(&h) || self.rounds_since_perturb >= RESTART {
            self.rounds_since_perturb = 0;

            for _ in 0..RETRIES {
                self.perturb(d, x, &mut next);
                let h = fingerprint(&next);

                if next != self.target && !self.visited.contains(&h) {
                    break;
                }
            }
        }
        let old = fingerprint(&self.target);
        self.visited.insert(old);

        if self.recent.len() == RECENT {
            self.recent.pop_front();
        }
        self.recent.push_back(old);
        self.target = next;
    }

    // MT-FP: flip ν distinct random unfixed columns, with ν uniform on
    // 1..=min(10, unfixed).
    fn kick(&mut self, d: &Domains, target: &mut [f64]) {
        let mut open: Vec<_> = (0..target.len()).filter(|&i| d.lo[i] < d.hi[i]).collect();

        if open.is_empty() {
            return;
        }
        let count = 1 + self.rng.below(open.len().min(KICKS) as u64) as usize;

        for k in 0..count {
            let pick = k + self.rng.below((open.len() - k) as u64) as usize;
            open.swap(k, pick);
            let i = open[k];
            let toward = if self.rng.unit() < 0.5 { -1. } else { 1. };
            d.shift(target, i, target[i] + toward);
        }
    }

    // Draws every binary target, as one with the given probability.
    fn draw(&mut self, d: &Domains, probability: impl Fn(usize) -> f64) {
        for i in 0..self.target.len() {
            if d.hi[i] - d.lo[i] == 1. {
                self.target[i] = d.lo[i] + f64::from(u8::from(self.rng.unit() < probability(i)));
            }
        }
        self.rounds_since_perturb = 0;
    }

    // Fischetti, Glover and Lodi: a binary moves when its distance plus
    // max(r, 0) exceeds one half, with r uniform on [-0.3, 0.7]. Up to a
    // tenth of the general integers are redrawn over their domains.
    fn perturb(&mut self, d: &Domains, x: &[f64], target: &mut [f64]) {
        let draws = d.general.len().min((d.general.len() / 10).max(10));

        for _ in 0..draws {
            let i = d.general[self.rng.below(d.general.len() as u64) as usize];
            let t = target[i];
            // Infinite or huge domains are redrawn near the current target.
            let (lo, hi) = if d.hi[i] - d.lo[i] < 1e9 {
                (d.lo[i], d.hi[i])
            } else {
                let w = FLIPS as f64;
                ((t - w).max(d.lo[i]), (t + w).min(d.hi[i]))
            };
            target[i] = (lo + (self.rng.unit() * (hi - lo + 1.)).floor()).min(hi);
        }

        for i in 0..target.len() {
            if d.hi[i] - d.lo[i] == 1.
                && (x[i] - target[i]).abs() + (self.rng.unit() - 0.3).max(0.) > 0.5
            {
                d.shift(target, i, x[i]);
            }
        }
    }
}

struct Pump<'a> {
    p: &'a Problem,
    ids: &'a [usize],
    lo: &'a [f64],
    hi: &'a [f64],
    limits: &'a mut Limits,
    domains: Domains,
    // The auxiliary column of each integer position that has one.
    aux: Vec<Option<usize>>,
    // Columns and rows of one trajectory's projection.
    width: usize,
    trajectories: Vec<Trajectory>,
    tolerance: f64,
    // Rows with integer columns only, checked before a completion LP.
    pure: Vec<usize>,
    integer: Vec<bool>,
    // The transpose for propagation, absent when a bound is infinite.
    columns: Option<Csr<f64>>,
    completion: Option<Solver>,
    jump_visits: usize,
    checked: HashSet<u64>,
    best: Option<Incumbent>,
    first: Option<Instant>,
    // Upper bound of every lane's objective row.
    cutoff: f64,
}

impl<'a> Pump<'a> {
    fn new(
        p: &'a Problem,
        ids: &'a [usize],
        lo: &'a [f64],
        hi: &'a [f64],
        root: &[f64],
        limits: &'a mut Limits,
    ) -> Option<Self> {
        let (n, m) = (p.num_vars(), p.num_rows());
        let a = p.constraints();

        if ids.is_empty()
            || a.nnz() > MAX_NONZEROS
            || root.len() != n
            || root.iter().any(|v| !v.is_finite())
        {
            return None;
        }
        let domains = Domains::new(ids, lo, hi)?;

        let mut aux = vec![None; ids.len()];

        for (k, &i) in domains.general.iter().enumerate() {
            aux[i] = Some(n + k);
        }
        let g = domains.general.len();
        let width = n + g;

        let mut integer = vec![false; n];

        for &j in ids {
            integer[j] = true;
        }

        let pure = (0..m)
            .filter(|&i| a.row(i).0.iter().all(|&j| integer[j as usize]))
            .collect();

        let mixed = ids.len() < n;
        let completion = (mixed && n <= COMPLETION_SIZE && m <= COMPLETION_SIZE)
            .then(|| {
                let settings = Settings {
                    tolerance: limits.tolerance,
                    control: limits.control.clone(),
                    ..Settings::default()
                };
                Solver::new_simplex(p, settings).ok()
            })
            .flatten();

        let x: Vec<_> = ids.iter().map(|&j| root[j]).collect();
        let first = domains.nearest(&x);
        let trajectories = (0..TRAJECTORIES)
            .map(|k| Trajectory::new(k, first.clone()))
            .collect();

        Some(Self {
            p,
            ids,
            lo,
            hi,
            limits,
            domains,
            aux,
            width,
            trajectories,
            tolerance: START_TOLERANCE,
            pure,
            integer,
            columns: lo
                .iter()
                .chain(hi)
                .all(|v| v.is_finite())
                .then(|| a.transpose()),
            completion,
            jump_visits: 0,
            checked: HashSet::new(),
            best: None,
            first: None,
            cutoff: f64::INFINITY,
        })
    }

    // Round and check the root before we allocate the batched relaxation.
    // Charge construction and scaling to the same budget as the passes.
    fn start(&self, root: &[f64]) -> Option<Solver> {
        let p = self.p;
        let (lo, hi, ids, domains) = (self.lo, self.hi, self.ids, &self.domains);
        let (n, m, g, width) = (
            p.num_vars(),
            p.num_rows(),
            domains.general.len(),
            self.width,
        );

        let a = p.constraints();
        let over = || {
            self.limits.deadline.is_some_and(|t| Instant::now() >= t)
                || self
                    .limits
                    .control
                    .as_ref()
                    .is_some_and(Control::is_cancelled)
        };

        if self.limits.iterations == 0 || over() {
            return None;
        }

        // Row m + 2k bounds x - d from above and row m + 2k + 1 bounds x + d
        // from below, both at the target.
        let mut ptr = Vec::with_capacity(m + 2 * g + 2);
        let nonzero = p.objective().iter().filter(|&&c| c != 0.).count();
        let mut idx = Vec::with_capacity(a.nnz() + 4 * g + nonzero);
        let mut val = Vec::with_capacity(idx.capacity());

        ptr.extend_from_slice(a.row_ptr());
        idx.extend_from_slice(a.col_idx());
        val.extend_from_slice(a.values());

        for (k, &i) in domains.general.iter().enumerate() {
            for sign in [-1., 1.] {
                idx.extend([ids[i] as u32, (n + k) as u32]);
                val.extend([1., sign]);
                ptr.push(u32::try_from(val.len()).ok()?);
            }
        }

        // The last row bounds the objective in minimization form once a
        // point is known.
        let sign = p.sense().sign();

        for (j, &c) in p.objective().iter().enumerate() {
            if c != 0. {
                idx.push(j as u32);
                val.push(sign * c);
            }
        }
        ptr.push(u32::try_from(val.len()).ok()?);
        let matrix = Csr::from_raw_parts(m + 2 * g + 1, width, ptr, idx, val).ok()?;

        let extend = |source: &[f64], extra, value| {
            source
                .iter()
                .copied()
                .chain(std::iter::repeat_n(value, extra))
                .collect()
        };
        let rows = Bounds::new(
            extend(p.row_bounds().lower(), 2 * g + 1, f64::NEG_INFINITY),
            extend(p.row_bounds().upper(), 2 * g + 1, f64::INFINITY),
        )
        .ok()?;

        let vars = Bounds::new(extend(lo, g, 0.), extend(hi, g, f64::INFINITY)).ok()?;

        if over() {
            return None;
        }

        let single = Problem::minimize(vec![0.; width], matrix, rows, vars).ok()?;
        let projection = super::batch::lanes(
            &single,
            std::iter::repeat_n(single.var_bounds(), TRAJECTORIES),
        )
        .ok()?;

        drop(single);

        let now = Instant::now();
        let settings = Settings {
            tolerance: START_TOLERANCE,
            control: self.limits.control.clone(),
            time_limit: self
                .limits
                .deadline
                .map(|d| d.saturating_duration_since(now)),
            ..Settings::default()
        };

        if settings.expired(now) {
            return None;
        }
        let mut solver = Solver::projection(projection, settings, now)?;

        #[cfg(feature = "direct")]
        if let super::super::Backend::Pdhg(pdhg) = &mut solver.backend {
            pdhg.polish_restarts = false;
        }
        self.load(&mut solver);

        let k = TRAJECTORIES;
        // Initialize all lanes at the root with the auxiliary columns
        // at their target distances and zero prices.
        let mut start = vec![0.; self.width * k];

        for (lane, t) in self.trajectories.iter().enumerate() {
            for (j, &v) in root.iter().enumerate() {
                start[j * k + lane] = v;
            }

            for (i, &col) in self.aux.iter().enumerate() {
                if let Some(col) = col {
                    start[col * k + lane] = (root[self.ids[i]] - t.target[i]).abs();
                }
            }
        }

        let duals = vec![0.; solver.problem().num_rows()];

        solver.warm_start(&start, &duals).ok()?;
        Some(solver)
    }

    // The projected lane is dead after this attempt. Seed the walk
    // directly in its buffer, retaining the continuous coordinates.
    fn jump(
        &mut self,
        target: &[f64],
        x: &mut [f64],
        rounding: Duration,
        stop: &impl Fn() -> bool,
    ) -> Option<Incumbent> {
        if self.jump_visits == 0 {
            return None;
        }

        let deadline = self.limits.deadline.map(|_| Instant::now() + rounding / 5);

        for (&j, &v) in self.ids.iter().zip(target) {
            x[j] = v;
        }

        jump::Projection {
            integer: &self.integer,
            columns: self.columns.as_ref(),
            visits: &mut self.jump_visits,
        }
        .repair(self.p, self.ids, (self.lo, self.hi), x, || {
            stop() || deadline.is_some_and(|t| Instant::now() >= t)
        })
    }

    // Writes every trajectory's ℓ1 distance into the projection: the
    // objective, the constant that makes it the distance itself, and the
    // auxiliary rows of interior targets.
    fn load(&self, solver: &mut Solver) {
        let k = TRAJECTORIES;
        let m = self.p.num_rows();

        let mut cost = vec![0.; self.width * k];
        let rows = solver.problem().row_bounds();
        let (mut lower, mut upper) = (rows.lower().to_vec(), rows.upper().to_vec());
        let mut offset = 0.;

        for (lane, t) in self.trajectories.iter().enumerate() {
            for (i, &j) in self.ids.iter().enumerate() {
                let (lo, hi, v) = (self.domains.lo[i], self.domains.hi[i], t.target[i]);
                let interior = v > lo && v < hi;

                if let Some((col, aux)) = self.aux[i].map(|c| (c - self.p.num_vars(), c)) {
                    let (below, above) = ((m + 2 * col) * k + lane, (m + 2 * col + 1) * k + lane);
                    (lower[below], upper[below]) = (f64::NEG_INFINITY, f64::INFINITY);
                    (lower[above], upper[above]) = (f64::NEG_INFINITY, f64::INFINITY);

                    if interior {
                        cost[aux * k + lane] = 1.;
                        upper[below] = v;
                        lower[above] = v;
                        continue;
                    }
                }

                if lo == hi {
                    continue;
                }

                if v == lo {
                    cost[j * k + lane] = 1.;
                    offset -= v;
                } else {
                    cost[j * k + lane] = -1.;
                    offset += v;
                }
            }
        }

        let objective = (m + 2 * self.domains.general.len()) * k;
        upper[objective..objective + k].fill(self.cutoff);
        let rows = Bounds::new(lower, upper).expect("auxiliary rows keep valid bounds");
        solver.set_row_bounds(rows).expect("same number of rows");
        solver.set_objective(cost).expect("finite unit costs");
        solver
            .problem
            .set_offset(offset)
            .expect("finite integer targets");
    }

    // Solves the projections of all trajectories together. Returns each
    // lane's original columns, or `None` once the relaxation is infeasible,
    // the iterate breaks down or nothing is left to spend.
    fn project(&mut self, solver: &mut Solver) -> Option<Vec<Vec<f64>>> {
        let time = self.limits.deadline.map(|t| {
            t.saturating_duration_since(Instant::now())
                .min(PROJECTION_TIME)
        });

        if self.limits.iterations == 0 || time == Some(Duration::ZERO) {
            return None;
        }

        let settings = &mut solver.settings;
        settings.tolerance = self.tolerance;
        settings.time_limit = time;
        // The next target changes the objective. Reuse this pass as its
        // warm start instead of solving the temporary relaxation to high
        // accuracy. Only a separate, checked completion may be returned.
        settings.iteration_limit = self.limits.iterations.min(u64::from(settings.check_every));
        self.tolerance = (self.tolerance * DECAY).max(FLOOR);

        let lp = solver.solve();
        self.limits.iterations = self.limits.iterations.saturating_sub(lp.iterations);

        if matches!(
            lp.status,
            Status::Infeasible | Status::Unbounded | Status::NumericalError | Status::DeviceError
        ) {
            return None;
        }

        // Timed walks get a fifth of rounding time. Also cap total
        // repair work relative to the preceding projection, even for
        // untimed solves. Count two sparse passes and one vector update
        // per side, with a single pass for a zero-iteration projection.
        let k = TRAJECTORIES;
        let work = self.p.num_vars() + self.p.num_rows() + 2 * self.p.constraints().nnz();
        let passes = usize::try_from(lp.iterations.max(1)).unwrap_or(usize::MAX);
        self.jump_visits = work.saturating_mul(k).saturating_mul(passes) / 5;

        Some(
            (0..k)
                .map(|lane| (0..self.p.num_vars()).map(|j| lp.x[j * k + lane]).collect())
                .collect(),
        )
    }

    // Checks the integer assignment `target` once, keeping the continuous
    // columns of `x` or reoptimizing them with the integers fixed.
    fn complete(&mut self, target: &[f64], x: &[f64]) -> Option<Incumbent> {
        if !self.checked.insert(fingerprint(target)) {
            return None;
        }

        let mut point = x.to_vec();

        for (&j, &v) in self.ids.iter().zip(target) {
            point[j] = v;
        }

        let rows = self.p.row_bounds();

        if self
            .pure
            .iter()
            .any(|&i| certificate::row_violation(self.p, rows, i, &point) > 1e-6)
        {
            return None;
        }

        let tolerance = self.limits.tolerance;

        if self.ids.len() == self.p.num_vars() {
            return candidate(self.p, point, self.ids, tolerance);
        }

        // Projection minimizes distance to an integer target. Even a feasible
        // point may pay arbitrarily much for a continuous slack.
        let feasible = candidate(self.p, point.clone(), self.ids, tolerance)
            .or_else(|| repair::continuous(self.p, self.ids, point, tolerance));

        let sign = self.p.sense().sign();

        if let Some(ref seed) = feasible {
            self.first.get_or_insert_with(Instant::now);

            if !self.p.objective().iter().enumerate().any(|(j, &c)| {
                !self.integer[j]
                    && ((sign * c > 0. && seed.x[j] > self.lo[j])
                        || (sign * c < 0. && seed.x[j] < self.hi[j]))
            }) {
                return feasible;
            }
        }

        let Some(refined) = self.optimize(target) else {
            return feasible;
        };

        if feasible
            .as_ref()
            .is_some_and(|p| sign * p.objective <= sign * refined.objective)
        {
            feasible
        } else {
            Some(refined)
        }
    }

    fn optimize(&mut self, target: &[f64]) -> Option<Incumbent> {
        let solver = self.completion.as_mut()?;
        let (mut lo, mut hi) = (self.lo.to_vec(), self.hi.to_vec());

        for (&j, &v) in self.ids.iter().zip(target) {
            (lo[j], hi[j]) = (v, v);
        }
        solver.set_var_bounds(Bounds::new(lo, hi).ok()?).ok()?;
        solver.settings.iteration_limit = self.limits.iterations.min(COMPLETION_ITERATIONS);
        solver.settings.time_limit = self.limits.deadline.map(|t| {
            t.saturating_duration_since(Instant::now())
                .min(PROJECTION_TIME)
        });

        if solver.settings.iteration_limit == 0
            || solver.settings.time_limit == Some(Duration::ZERO)
        {
            return None;
        }
        let lp = solver.solve();
        self.limits.iterations = self.limits.iterations.saturating_sub(lp.iterations);

        if lp.status != Status::Optimal {
            return None;
        }

        candidate(self.p, lp.x, self.ids, self.limits.tolerance)
    }

    // PDFP §6, guarded two-phase constraint-propagation rounding: fix every
    // integer column the projection left integral in one propagation, then
    // round the rest one at a time, binaries first and the most fractional
    // last, each to the nearest value its propagated domain still allows. A
    // batch that propagation refutes is discarded for a sequential pass from
    // the node box. Columns left after a refuted fixing, or every column
    // when a bound is infinite, take the nearest rounding.
    fn round(&self, x: &[f64], stop: &impl Fn() -> bool) -> Vec<f64> {
        let d = &self.domains;
        let value = |i: usize| x[self.ids[i]];
        let nearest = |i: usize| value(i).round().clamp(d.lo[i], d.hi[i]);
        let mut out: Vec<_> = (0..self.ids.len()).map(nearest).collect();

        let Some(columns) = &self.columns else {
            return out;
        };

        let order: Vec<_> = (0..self.p.num_rows() as u32).collect();
        let mut state = Propagator::<()>::new(
            self.p,
            columns,
            &self.integer,
            self.lo,
            self.hi,
            &order,
            PROPAGATION_BUDGET,
        );

        if !state.propagate(stop) {
            return out;
        }

        let key = |i: usize| {
            let binary = if d.hi[i] - d.lo[i] == 1. { 10. } else { 0. };
            (value(i) - value(i).round()).abs() - binary
        };

        let mut ranked: Vec<_> = (0..self.ids.len()).collect();
        ranked.sort_unstable_by(|&a, &b| key(a).total_cmp(&key(b)).then(a.cmp(&b)));

        // Restore the nearest rounding before retrying a refuted batch.
        // Ties still use the original order of the integer columns.
        let integral = |i: usize| value(i) == value(i).round();

        for &i in &ranked {
            if integral(i) {
                let j = self.ids[i];
                let v = state.vars[j];
                let fixed = out[i].clamp(v.lo, v.hi);
                out[i] = fixed;
                state.set(
                    j,
                    Domain {
                        lo: fixed,
                        hi: fixed,
                    },
                    true,
                );
            }
        }

        let batch = state.propagate(stop);

        if !batch {
            for (i, y) in out.iter_mut().enumerate() {
                *y = nearest(i);
            }

            state.restart(self.lo, self.hi, &order, PROPAGATION_BUDGET);

            if !state.propagate(stop) {
                return out;
            }
        }

        for i in ranked {
            let j = self.ids[i];
            let v = state.vars[j];

            if batch && integral(i) {
                continue;
            }
            out[i] = value(i).round().clamp(v.lo, v.hi);

            if v.lo < v.hi {
                state.set(
                    j,
                    Domain {
                        lo: out[i],
                        hi: out[i],
                    },
                    true,
                );

                if !state.propagate(stop) {
                    break;
                }
            }
        }
        out
    }

    // cuOpt's improvement mode: keep a point only if it strictly improves
    // the best one, then cut every later projection off below it.
    fn offer(&mut self, point: Option<Incumbent>) -> bool {
        let Some(point) = point else {
            return false;
        };

        let sign = self.p.sense().sign();

        if self
            .best
            .as_ref()
            .is_some_and(|b| sign * point.objective >= sign * b.objective)
        {
            return false;
        }

        let delta = (IMPROVEMENT * point.objective.abs()).max(1e-6);
        self.cutoff = sign * (point.objective - self.p.offset()) - delta;
        self.first.get_or_insert_with(Instant::now);
        self.best = Some(point);
        true
    }

    fn run(&mut self, root: &[f64], stop: &impl Fn() -> bool) -> Option<(Incumbent, Instant)> {
        let first_only = self.domains.dive_fits(self.limits.tree_steps)
            || self.p.objective().iter().all(|&c| c == 0.);

        let first = self.round(root, stop);
        let found = self.complete(&first, root);

        if self.offer(found) && first_only {
            return self.best();
        }

        // MT-FP rounds the root at random in every lane but the first,
        // which keeps the propagated rounding.
        let (d, ids, lo) = (&self.domains, self.ids, &self.domains.lo);

        for (lane, t) in self.trajectories.iter_mut().enumerate() {
            t.target.clone_from(&first);

            if lane > 0 {
                t.draw(d, |i| (root[ids[i]] - lo[i]).clamp(0., 1.));
            }
        }

        if stop() {
            return self.best();
        }
        let Some(mut solver) = self.start(root) else {
            return self.best();
        };

        let mut rounds = 0;

        let mut improved = 0;

        while !stop() && rounds < MAX_ROUNDS {
            rounds += 1;
            let Some(mut projected) = self.project(&mut solver) else {
                break;
            };

            for (lane, x) in projected.iter_mut().enumerate() {
                let integers: Vec<_> = self.ids.iter().map(|&j| x[j]).collect();
                // PDFP §7.3: the nearest rounding of the projection itself
                // is often feasible before the targets converge.
                let nearest = self.domains.nearest(&integers);
                let mut found = self.complete(&nearest, x);

                if found.is_none() {
                    let started = Instant::now();
                    let next = self.round(x, stop);
                    let rounding = started.elapsed();

                    self.trajectories[lane].step(&self.domains, &integers, next);
                    let target = self.trajectories[lane].target.clone();
                    found = self.complete(&target, x);

                    if found.is_none() {
                        found = self.jump(&target, x, rounding, stop);
                    }
                }

                if self.offer(found) {
                    improved = rounds;

                    if first_only {
                        return self.best();
                    }

                    self.trajectories[lane].draw(&self.domains, |_| 0.5);
                }
            }

            // Once a feasible point exists, return to the search after a
            // full history of targets without a better solution.
            if self.best.is_some() && rounds - improved >= RECENT {
                break;
            }

            if rounds % REDRAW == 0 {
                for t in &mut self.trajectories {
                    t.draw(&self.domains, |_| 0.5);
                }
            }

            self.load(&mut solver);
        }

        self.best()
    }

    fn best(&mut self) -> Option<(Incumbent, Instant)> {
        Some((self.best.take()?, self.first?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn limits() -> Limits {
        Limits {
            deadline: None,
            tree_steps: 0,
            iterations: u64::MAX,
            control: None,
            tolerance: 1e-8,
        }
    }

    // max x0 + x1 + x2 subject to xi + xj <= 1 on a triangle. The LP
    // optimum puts every column at one half, and rounding it up breaks
    // every row.
    fn triangle() -> Problem {
        let a = Csr::from_triplets(
            3,
            3,
            [
                (0, 0, 1.),
                (0, 1, 1.),
                (1, 1, 1.),
                (1, 2, 1.),
                (2, 0, 1.),
                (2, 2, 1.),
            ],
        )
        .unwrap();
        Problem::maximize(
            vec![1.; 3],
            a,
            Bounds::at_most(vec![1.; 3]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn pump_a_fractional_root_to_a_verified_packing() {
        let p = triangle();
        let b = p.var_bounds();
        let (point, _) = trial(
            &p,
            &[0, 1, 2],
            b.lower(),
            b.upper(),
            &[0.5; 3],
            &mut limits(),
            || false,
        )
        .expect("a feasible packing");

        assert!(point.x.iter().all(|&v| v == 0. || v == 1.));
        assert!(
            [(0, 1), (1, 2), (0, 2)]
                .iter()
                .all(|&(i, j)| point.x[i] + point.x[j] <= 1.)
        );
    }

    #[test]
    fn use_domain_widths_to_decide_when_the_tree_can_take_over() {
        let d = Domains::new(&[2, 0, 1], &[-2., 1., 9.], &[1., 1., 10.]).unwrap();
        assert!(!d.dive_fits(3));
        assert!(d.dive_fits(4));
        let open = Domains::new(&[0], &[0.], &[f64::INFINITY]).unwrap();
        assert!(!open.dive_fits(u64::MAX));

        let p = triangle();
        let b = p.var_bounds();
        let mut budget = limits();
        budget.iterations = 128;

        // The all-zero root is already feasible but has a nonconstant
        // objective. With three steps available, spend no projection LP.
        for steps in [3, 2] {
            budget.tree_steps = steps;
            let (point, _) = trial(
                &p,
                &[0, 1, 2],
                b.lower(),
                b.upper(),
                &[0.; 3],
                &mut budget,
                || false,
            )
            .unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(budget.iterations == 128, steps == 3);
        }
    }

    #[test]
    fn an_interrupted_projection_keeps_the_first_checked_rounding() {
        let p = triangle();
        let b = p.var_bounds();
        let root = [0.; 3];
        let mut limits = limits();
        let mut pump = Pump::new(&p, &[0, 1, 2], b.lower(), b.upper(), &root, &mut limits).unwrap();
        pump.limits.iterations = 0;
        assert!(pump.start(&root).is_none());
        let (point, _) = pump.run(&root, &|| false).unwrap();
        assert_eq!(point.x, root);
        assert_eq!(pump.limits.iterations, 0);
        pump.limits.iterations = 64;
        pump.limits.deadline = Some(Instant::now());
        assert!(pump.start(&root).is_none());
        pump.limits.deadline = None;
        let control = Control::new();
        pump.limits.control = Some(control.clone());
        control.cancel();
        assert!(pump.start(&root).is_none());
        control.reset();
        assert!(pump.start(&root).is_some());
        assert_eq!(pump.limits.iterations, 64);
    }

    #[test]
    fn failed_and_successful_repairs_draw_from_one_projection() {
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::at_least(vec![1.]).unwrap(),
            Bounds::new(vec![0.], vec![1.]).unwrap(),
        )
        .unwrap();
        let b = p.var_bounds();
        let mut limits = limits();
        let mut pump = Pump::new(&p, &[0], b.lower(), b.upper(), &[0.5], &mut limits).unwrap();

        // A move examines one row coefficient and one column coefficient.
        pump.jump_visits = 3;
        let mut lane = [0.5];
        let good = pump
            .jump(&[0.], &mut lane, Duration::ZERO, &|| false)
            .unwrap();
        assert_eq!(good.x, [1.]);
        assert_eq!(pump.jump_visits, 1);
        assert!(
            pump.jump(&[0.], &mut lane, Duration::ZERO, &|| false)
                .is_none()
        );
        assert_eq!(pump.jump_visits, 0);
        lane[0] = 0.5;
        assert!(
            pump.jump(&[0.], &mut lane, Duration::ZERO, &|| false)
                .is_none()
        );
        assert_eq!(lane, [0.5]);
    }

    #[test]
    fn projections_reuse_short_passes_within_the_shared_budget() {
        let p = triangle();
        let b = p.var_bounds();
        let mut limits = limits();
        let root = [0.5; 3];
        let mut pump = Pump::new(&p, &[0, 1, 2], b.lower(), b.upper(), &root, &mut limits).unwrap();
        let mut solver = pump.start(&root).unwrap();

        let pass = u64::from(solver.settings.check_every);

        for budget in [2 * pass, 1, 0] {
            pump.limits.iterations = budget;
            let x = pump.project(&mut solver);
            assert_eq!(x.is_some(), budget != 0);
            assert!(budget - pump.limits.iterations <= budget.min(pass));

            if budget > 0 {
                assert_eq!(solver.settings.iteration_limit, budget.min(pass));
                let steps = (budget - pump.limits.iterations).max(1);
                assert_eq!(pump.jump_visits, 18 * TRAJECTORIES * steps as usize / 5);
                assert!(x.unwrap().iter().flatten().all(|v| v.is_finite()));
            }
        }
        // A short projection can violate an original row.
        assert!(pump.complete(&[1.; 3], &root).is_none());
    }

    #[test]
    fn project_each_lane_onto_its_own_interior_target() {
        // x in [0, 10] with 2.5 <= x + y <= 8 and a continuous y in [0, 1].
        let p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::new(vec![2.5], vec![8.]).unwrap(),
            Bounds::new(vec![0.; 2], vec![10., 1.]).unwrap(),
        )
        .unwrap();
        let b = p.var_bounds();
        let mut limits = limits();
        let mut pump = Pump::new(&p, &[0], b.lower(), b.upper(), &[2.5, 0.], &mut limits).unwrap();

        // Without the distance to an interior target the start at the root
        // would already be optimal.
        for (lane, t) in pump.trajectories.iter_mut().enumerate() {
            t.target = vec![3. + lane as f64];
        }
        let mut solver = pump.start(&[2.5, 0.]).unwrap();

        for (lane, x) in pump.project(&mut solver).unwrap().iter().enumerate() {
            assert!((x[0] - 3. - lane as f64).abs() < 0.05, "{lane}: {x:?}");
        }
    }

    #[test]
    fn a_stopped_pump_returns_nothing() {
        let p = triangle();
        let b = p.var_bounds();
        let mut limits = limits();
        assert!(
            trial(
                &p,
                &[0, 1, 2],
                b.lower(),
                b.upper(),
                &[0.5; 3],
                &mut limits,
                || true
            )
            .is_none()
        );
        assert_eq!(limits.iterations, u64::MAX);
    }

    #[test]
    fn a_repeated_target_is_perturbed_to_an_unvisited_one() {
        let d = Domains::new(&[0, 1, 2, 3, 4, 5], &[0.; 6], &[1.; 6]).unwrap();
        let mut t = Trajectory::new(0, vec![0.; 6]);
        let cycle = vec![1., 0., 1., 0., 1., 0.];
        t.visited.insert(fingerprint(&cycle));
        t.step(&d, &[0.5; 6], cycle.clone());

        assert_ne!(t.target, cycle);
        assert_ne!(t.target, vec![0.; 6]);
        assert!(!t.visited.contains(&fingerprint(&t.target)));
    }

    #[test]
    fn a_stalled_target_flips_its_farthest_columns() {
        let d = Domains::new(&[0, 1, 2], &[0.; 3], &[1.; 3]).unwrap();
        let mut t = Trajectory::new(0, vec![1.; 3]);
        t.step(&d, &[0.6, 0.9, 1.], vec![1.; 3]);
        assert_eq!(t.target, [0., 0., 1.]);
    }

    fn binaries(rows: Bounds, entries: &[(usize, usize, f64)]) -> Problem {
        Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(rows.len(), 3, entries.iter().copied()).unwrap(),
            rows,
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap()
    }

    fn rounded(p: &Problem, x: &[f64]) -> Vec<f64> {
        let b = p.var_bounds();
        let mut limits = limits();
        let pump = Pump::new(p, &[0, 1, 2], b.lower(), b.upper(), x, &mut limits).unwrap();
        pump.round(x, &|| false)
    }

    #[test]
    fn a_refuted_batch_falls_back_to_sequential_rounding() {
        // Both integral coordinates sit at one, which x0 + x1 <= 1 refutes.
        let p = binaries(
            Bounds::at_most(vec![1.]).unwrap(),
            &[(0, 0, 1.), (0, 1, 1.)],
        );
        let t = rounded(&p, &[1., 1., 0.5]);
        assert_eq!(t[0] + t[1], 1.);
        assert_eq!(t[2], 1.);
    }

    #[test]
    fn sequential_rounding_takes_the_value_left_by_propagation() {
        // After x0 = 1 and x1 = 0, the equality leaves only x2 = 1,
        // although x2 itself is nearer to zero.
        let p = binaries(
            Bounds::equal_to(vec![2.]).unwrap(),
            &[(0, 0, 1.), (0, 1, 1.), (0, 2, 1.)],
        );
        assert_eq!(rounded(&p, &[1., 0.4, 0.4]), [1., 0., 1.]);
    }

    #[test]
    fn improvement_only_replaces_a_point_with_a_better_one() {
        // The root itself is feasible with value zero. Every later point
        // must beat it and stay within the capacity.
        let w = [3., 4., 5., 6., 7., 8.];
        let p = Problem::maximize(
            w.to_vec(),
            Csr::from_triplets(1, 6, w.iter().enumerate().map(|(j, &v)| (0, j, v))).unwrap(),
            Bounds::at_most(vec![10.]).unwrap(),
            Bounds::new(vec![0.; 6], vec![1.; 6]).unwrap(),
        )
        .unwrap();
        let b = p.var_bounds();
        let ids = [0, 1, 2, 3, 4, 5];
        let (point, _) = trial(
            &p,
            &ids,
            b.lower(),
            b.upper(),
            &[0.; 6],
            &mut limits(),
            || false,
        )
        .expect("the root is feasible");

        assert!(point.objective > 0. && point.objective <= 10.);
        assert!(candidate(&p, point.x, &ids, 0.).is_some());
    }

    #[test]
    fn reprice_continuous_delay_without_losing_a_feasible_projection() {
        let matrix = Csr::from_triplets(1, 2, [(0, 0, 3.), (0, 1, -1.)]).unwrap();
        let rows = Bounds::at_most(vec![0.]).unwrap();
        let b = Bounds::new(vec![0.; 2], vec![1., f64::INFINITY]).unwrap();
        let root = [0.5, 30_000.];

        for sign in [1., -1.] {
            let p = if sign > 0. {
                Problem::minimize(vec![0., 1.], matrix.clone(), rows.clone(), b.clone())
            } else {
                Problem::maximize(vec![0., -1.], matrix.clone(), rows.clone(), b.clone())
            }
            .unwrap();

            for (budget, delay) in [(0, root[1]), (4096, 3.)] {
                let mut limits = Limits {
                    iterations: budget,
                    ..limits()
                };
                let mut pump =
                    Pump::new(&p, &[0], b.lower(), b.upper(), &root, &mut limits).unwrap();
                let point = pump.complete(&[1.], &root).unwrap();

                assert_eq!(point.x, [1., delay]);
                assert_eq!(point.objective, sign * delay);
                assert!(pump.complete(&[1.], &root).is_none());
            }
        }
    }
}
