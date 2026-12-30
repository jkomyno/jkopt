//! Fix rounded switches and reoptimize the continuous variables.
//! Local branching counts changes only on binary columns. Pure binary
//! models also use a feasibility pump and RINS. Callers receive only
//! verified points and keep the original tree bounds.

use super::super::{Backend, BasisStatus, Solution};
use super::{
    Bounds, Duration, Incumbent, Instant, Problem, Settings, Solver, Status, candidate, certificate,
};
use crate::Csr;
use std::collections::BTreeSet;

mod project;

pub(super) use project::small::solve as small_choices;

/// LP calls in one pass of the regular and the sibling search together.
pub(super) const CALLS: u32 = 32;
const PUMP_LPS: usize = 24;
const DIVE_LPS: usize = 16;
const ROUNDS: usize = 4;
const RADIUS: usize = 10;
const INTEGRAL: f64 = 1e-6;

type Oracle<'a> = dyn FnMut(&mut Solver) -> Option<Solution> + 'a;

// What the primal searches of a node may still spend. Every LP call or PDHG
// lane takes one call and one node. The search counters are borrowed, so
// spending updates them directly.
pub(super) struct Budget<'a> {
    pub(super) calls: u32,
    pub(super) nodes: &'a mut u64,
    pub(super) node_limit: u64,
    pub(super) iterations: &'a mut u64,
    // Supplies the iteration limit and cancellation.
    pub(super) settings: &'a Settings,
    pub(super) start: Instant,
    // Measured from `start`.
    pub(super) deadline: Option<Duration>,
}

impl Budget<'_> {
    fn time_left(&self) -> Option<Duration> {
        self.deadline
            .map(|t| t.saturating_sub(self.start.elapsed()))
    }

    fn stopped(&self) -> bool {
        self.settings.cancelled() || self.time_left() == Some(Duration::ZERO)
    }

    fn iterations_left(&self) -> u64 {
        self.settings
            .iteration_limit
            .saturating_sub(*self.iterations)
    }

    // Whether `lps` more calls fit, each with a node and an iteration.
    fn fits(&self, lps: u32) -> bool {
        let lps = u64::from(lps);

        u64::from(self.calls) >= lps
            && self.node_limit.saturating_sub(*self.nodes) >= lps
            && self.iterations_left() >= lps
            && !self.stopped()
    }

    pub(super) fn ask(&mut self, lp: &mut Solver) -> Option<Solution> {
        if !self.fits(1) {
            return None;
        }
        lp.settings.iteration_limit = self.iterations_left().min(4096);
        lp.settings.time_limit = self.time_left();
        self.calls -= 1;
        *self.nodes += 1;
        let trial = lp.solve();
        *self.iterations += trial.iterations;
        Some(trial)
    }
}

pub(super) fn mixed_binary(p: &Problem, ids: &[usize]) -> bool {
    let vars = p.var_bounds();
    !ids.is_empty()
        && ids.len() < p.num_vars()
        && ids
            .iter()
            .all(|&j| vars.lower()[j] == 0. && vars.upper()[j] == 1.)
}

// Keep disjoint equations with a positive integral quota. Columns in
// skipped rows remain available for the next candidate group.
fn visit_quotas<'a>(
    p: &'a Problem,
    integers: &[usize],
    mut take: impl FnMut(usize, &'a [u32]) -> Option<()>,
) -> Option<()> {
    let mut available = super::binary_mask(p.var_bounds(), integers)?;

    for (i, &b) in p.row_bounds().lower().iter().enumerate() {
        if b != p.row_bounds().upper()[i] || b.fract() != 0. || b < 1. {
            continue;
        }
        let (cols, a) = p.constraints().row(i);

        if b >= cols.len() as f64
            || a.iter().any(|&v| v != 1.)
            || cols.iter().any(|&j| !available[j as usize])
        {
            continue;
        }

        for &j in cols {
            available[j as usize] = false;
        }
        take(b as usize, cols)?;
    }
    Some(())
}

fn owned_group(count: usize, cols: &[u32]) -> (usize, Vec<usize>) {
    (count, cols.iter().map(|&j| j as usize).collect())
}

fn quota_groups(p: &Problem, integers: &[usize]) -> Option<Vec<(usize, Vec<usize>)>> {
    let mut groups = Vec::new();
    visit_quotas(p, integers, |count, cols| {
        groups.push(owned_group(count, cols));
        Some(())
    })?;
    (!groups.is_empty()).then_some(groups)
}

pub(super) struct QuotaPlan {
    groups: Vec<(usize, Vec<usize>)>,
    assignment: project::Assignment,
}

impl QuotaPlan {
    pub(super) fn linked_alternatives(&self) -> u64 {
        self.assignment.linked_alternatives(&self.groups)
    }
}

// Do the work that does not need a root solution once, and use the
// strengthened relaxation later to guide the final exchanges.
pub(super) fn prepare(
    p: &Problem,
    ids: &[usize],
    room: u64,
    stop: impl Fn() -> bool,
) -> Option<QuotaPlan> {
    // Verifying a plan takes nodes after separation. Keep the root pump
    // when the remaining budget cannot cover one neighborhood search.
    if room < u64::from(CALLS) || ids.iter().any(|&j| p.objective()[j] != 0.) || stop() {
        return None;
    }
    let mut groups = quota_groups(p, ids)?;
    let assignment = project::trial(p, ids, &mut groups, true, stop)?;
    Some(QuotaPlan { groups, assignment })
}

pub(super) fn run(
    plan: Option<QuotaPlan>,
    p: &Problem,
    integers: &[usize],
    root: &[f64],
    incumbent: Option<&Incumbent>,
    settings: &Settings,
    solve: &mut Oracle<'_>,
) -> Option<Incumbent> {
    let n = p.num_vars();

    // Every round can build a simplex session, which the LP budget does not
    // interrupt. Keep that setup small.
    if n > 20_000
        || !(1..=20_000).contains(&p.num_rows())
        || p.constraints().nnz() > 1_000_000
        || root.len() != n
        || root.iter().any(|v| !v.is_finite())
        || !(super::binary(p, integers) || mixed_binary(p, integers))
    {
        return None;
    }

    let constant = p.objective().iter().all(|&c| c == 0.);

    if constant && incumbent.is_some() {
        return None;
    }

    let sign = p.sense().sign();
    let mut settings = settings.clone();
    settings.tolerance = settings.tolerance.min(1e-8);
    let mut s = Search {
        p,
        integers,
        spent: false,
        solve,
    };

    let mixed = integers.len() < n;
    let Some(point) = incumbent else {
        // Return the first point immediately for its timestamp. The
        // caller can improve it with any remaining LP allowance.
        let mut base = Solver::new_simplex(p, settings).ok()?;
        return if mixed {
            s.fix_switches(&mut base, root, plan)
        } else {
            s.pump(&mut base, root)
        };
    };

    let mut found = None;
    let mut base = None;

    if mixed {
        found = s.reweight(&mut base, &settings, root, point);

        if found.is_some() || s.spent {
            return found;
        }
    } else {
        base = Some(Solver::new_simplex(p, settings.clone()).ok()?);
    }

    let mut radius = if mixed { 2 } else { RADIUS };
    let mut moved = true;

    for _ in 0..ROUNDS {
        if s.spent {
            break;
        }

        // RINS depends only on the incumbent. Repeating it without a new
        // one would solve the same LPs.
        let current = found.as_ref().unwrap_or(point);
        let x = &current.x;
        let cost = sign * current.objective;
        let mut next = if moved && !mixed {
            s.rins(base.as_mut()?, root, x, cost)
        } else {
            None
        };

        if next.is_none() && !s.spent {
            next = s.local(base.as_ref(), &settings, x, cost, radius);
        }

        moved = next.is_some();

        if moved {
            found = next;
        } else if radius >= integers.len() {
            // The ball already covered the whole cube.
            break;
        } else {
            radius *= 2;
        }
    }

    found
}

// Branch on the most fractional switch and let the paired PDHG kernel
// approach both children from the root point. Returns its completed paired
// sweeps and, if any, each child's hint clamped into that child's box.
fn split(
    p: &Problem,
    integers: &[usize],
    root: &[f64],
    limit: u64,
    stop: impl Fn() -> bool,
) -> (u64, Option<[Vec<f64>; 2]>) {
    let n = p.num_vars();

    if limit == 0 || root.len() != n || p.constraints().nnz() > 1_000_000 || stop() {
        return (0, None);
    }

    let distance = |j: usize| root[j].min(1. - root[j]);
    let Some(j) = integers
        .iter()
        .copied()
        .filter(|&j| distance(j) > INTEGRAL)
        .max_by(|&a, &b| distance(a).total_cmp(&distance(b)))
    else {
        return (0, None);
    };

    let vars = p.var_bounds();
    let child = |v: f64| {
        let (mut lo, mut hi) = (vars.lower().to_vec(), vars.upper().to_vec());
        (lo[j], hi[j]) = (v, v);
        Bounds::new(lo, hi).ok()
    };
    let (Some(down), Some(up)) = (child(0.), child(1.)) else {
        return (0, None);
    };

    super::siblings::trial(p, [&down, &up], root, limit, stop)
}

// Split the root and complete both child hints. The pair takes two calls
// and two nodes, and each paired sweep two iterations. Nothing more is
// spent once the budget stops.
pub(super) fn probe(
    p: &Problem,
    integers: &[usize],
    root: &[f64],
    settings: &Settings,
    budget: &mut Budget<'_>,
) -> Option<Incumbent> {
    if !budget.fits(2) {
        return None;
    }

    let limit = (budget.iterations_left() / 2).min(32);
    let (sweeps, hints) = split(p, integers, root, limit, || budget.stopped());

    if sweeps > 0 {
        budget.calls -= 2;
        *budget.nodes += 2;
    }

    *budget.iterations += 2 * sweeps;

    let hints = hints.filter(|_| !budget.stopped())?;
    let lps = budget.fits(1);
    let ask: &mut Oracle<'_> = &mut |lp| budget.ask(lp);

    complete(p, integers, hints, settings, lps.then_some(ask))
}

// Verify each child's rounded hint on the original rows. If a mixed model
// misses them, reoptimize its continuous columns with the switches fixed.
// Keep the better point. Without `solve`, no simplex session is built.
fn complete(
    p: &Problem,
    integers: &[usize],
    hints: [Vec<f64>; 2],
    settings: &Settings,
    solve: Option<&mut Oracle<'_>>,
) -> Option<Incumbent> {
    let sign = p.sense().sign();
    let mut settings = settings.clone();
    settings.tolerance = settings.tolerance.min(1e-8);
    let tolerance = settings.tolerance;
    let mut fixed = solve
        .filter(|_| integers.len() < p.num_vars())
        .and_then(|solve| {
            let solver = Solver::new_simplex(p, settings).ok()?;
            let search = Search {
                p,
                integers,
                spent: false,
                solve,
            };
            Some((solver, search))
        });

    let mut best: Option<Incumbent> = None;

    for x in hints {
        let mut point = candidate(p, x.clone(), integers, tolerance);

        if point.is_none()
            && let Some((solver, s)) = &mut fixed
            && !s.spent
        {
            point = s.fixed_lp(solver, &x, 0.5);
        }

        if let Some(point) = point
            && best
                .as_ref()
                .is_none_or(|b| sign * point.objective < sign * b.objective)
        {
            best = Some(point);
        }
    }

    best
}

struct Search<'a, 'b> {
    p: &'a Problem,
    integers: &'a [usize],
    spent: bool,
    solve: &'a mut Oracle<'b>,
}

impl Search<'_, '_> {
    fn ask(&mut self, solver: &mut Solver) -> Option<Solution> {
        let lp = (self.solve)(solver);
        self.spent |= lp.is_none();
        lp
    }

    // Keep an unpriced packing choice fixed during slope scaling.
    // Only the private LP is restricted. An overlapping group must
    // agree on the fixing, and all unpriced switches must be covered.
    fn fix_free_choices(&self, solver: &mut Solver, root: &[f64]) -> Option<()> {
        let p = self.p;
        let mut free = vec![false; p.num_vars()];

        for &j in self.integers {
            free[j] = p.objective()[j] == 0.;
        }
        let mut lo = p.var_bounds().lower().to_vec();
        let mut hi = p.var_bounds().upper().to_vec();

        for i in 0..p.num_rows() {
            let (cols, values) = p.constraints().row(i);
            let unit = if p.row_bounds().upper()[i] == 1. {
                1.
            } else if p.row_bounds().lower()[i] == -1. {
                -1.
            } else {
                continue;
            };

            if cols.len() < 2
                || values.iter().any(|&a| a != unit)
                || cols.iter().any(|&j| !free[j as usize])
            {
                continue;
            }

            let mut first = cols[0] as usize;

            for &j in cols {
                let j = j as usize;

                if root[j] > root[first] {
                    first = j;
                }
            }
            for &j in cols {
                let j = j as usize;
                let v = f64::from(j == first);
                lo[j] = lo[j].max(v);
                hi[j] = hi[j].min(v);
            }
        }

        if self.integers.iter().any(|&j| free[j] && lo[j] != hi[j]) {
            return None;
        }

        solver.set_var_bounds(Bounds::new(lo, hi).ok()?).ok()
    }

    // Charge each open switch its full fixed cost at the previous
    // usage. Cap the multiplier to let closed switches reopen. The
    // second LP always uses the original objective and fixed switches.
    fn reweight(
        &mut self,
        base: &mut Option<Solver>,
        settings: &Settings,
        root: &[f64],
        point: &Incumbent,
    ) -> Option<Incumbent> {
        let p = self.p;
        let sign = p.sense().sign();

        let (mut priced, mut fees) = (0, 0.);

        for &j in self.integers {
            let cost = sign * p.objective()[j];

            if cost < 0. {
                return None;
            }
            priced += usize::from(cost > 0.);
            fees += cost;
        }
        if priced == 0 {
            return None;
        }
        if priced < self.integers.len() {
            // Fixing free choices can take an entire pass of LPs.
            // Prefer a local exchange when the relaxed saving is
            // smaller than one average activation fee.
            let saving = sign * (point.objective - certificate::linear_objective(p, root));

            if saving < fees / priced as f64 {
                return None;
            }
        }

        // Mixed models with no useful activation fees go directly to
        // local branching. Only a pricing pass needs a parent LP.
        let solver = base.insert(Solver::new_simplex(p, settings.clone()).ok()?);

        if priced < self.integers.len() {
            self.fix_free_choices(solver, root)?;
        }

        let mut x = root.to_vec();
        let mut best = sign * point.objective;
        let mut found = None;
        let mut fixed = Solver::new_simplex(p, solver.settings.clone()).ok()?;

        for _ in 0..8 {
            let mut cost = p.objective().to_vec();

            for &j in self.integers {
                cost[j] /= x[j].max(1. / 256.);
            }
            if solver.set_objective(cost).is_err() {
                break;
            }
            let Some(lp) = self.ask(solver) else { break };

            if lp.status != Status::Optimal {
                break;
            }

            let stable = self.integers.iter().all(|&j| x[j] == lp.x[j]);
            x = lp.x;

            if let Some(point) = self.fixed_lp(&mut fixed, &x, INTEGRAL)
                && sign * point.objective < best
            {
                best = sign * point.objective;
                found = Some(point);
            }
            if stable || self.spent {
                break;
            }
        }

        found
    }

    fn fixed_lp(&mut self, solver: &mut Solver, x: &[f64], threshold: f64) -> Option<Incumbent> {
        let vars = self.p.var_bounds();
        let mut lo = vars.lower().to_vec();
        let mut hi = vars.upper().to_vec();

        for &j in self.integers {
            lo[j] = f64::from(x[j] > threshold);
            hi[j] = lo[j];
        }
        solver.set_var_bounds(Bounds::new(lo, hi).ok()?).ok()?;
        let lp = self.ask(solver)?;

        if lp.status != Status::Optimal {
            return None;
        }

        candidate(self.p, lp.x, self.integers, solver.settings.tolerance)
    }

    // Threshold rounding can switch every variable in a quota row
    // on or off. Rank each disjoint set and keep exactly its quota.
    fn quotas(
        &mut self,
        solver: &mut Solver,
        root: &[f64],
        plan: Option<QuotaPlan>,
    ) -> Option<Incumbent> {
        let p = self.p;
        let start = Instant::now();

        let limits = solver.settings.clone();
        let stop = || limits.expired(start);

        let (mut groups, assignment) = if let Some(plan) = plan {
            (plan.groups, Some(plan.assignment))
        } else {
            let mut groups = quota_groups(p, self.integers)?;
            let assignment = project::trial(p, self.integers, &mut groups, false, stop);
            (groups, assignment)
        };

        if let Some(mut assignment) = assignment {
            let first = self.fixed_lp(solver, &assignment.point(), 0.5);

            if !self.spent
                && assignment.guide(&groups, root, stop)
                && let Some(point) = self.fixed_lp(solver, &assignment.point(), 0.5)
                && first
                    .as_ref()
                    .is_none_or(|old| p.sense().sign() * (point.objective - old.objective) < 0.)
            {
                return Some(point);
            }
            if first.is_some() || self.spent {
                return first;
            }
        }

        let mut x = root.to_vec();
        let mut seed = 17_u64;

        for noise in [0., 0.25, 0.5, 1., 2., 4.] {
            for (count, ids) in &mut groups {
                for &j in ids.iter() {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    x[j] = root[j] + noise * ((seed >> 32) as f64 / 4294967296.);
                }

                ids.sort_unstable_by(|&i, &j| x[j].total_cmp(&x[i]));

                for (rank, &j) in ids.iter().enumerate() {
                    x[j] = f64::from(rank < *count);
                }
            }

            if let Some(point) = self.fixed_lp(solver, &x, 0.5) {
                return Some(point);
            }
            if self.spent {
                break;
            }
        }
        None
    }

    // A fractional switch can carry essential flow even when its value
    // is far below one half. Try the LP support before nearest rounding.
    fn fix_switches(
        &mut self,
        solver: &mut Solver,
        root: &[f64],
        plan: Option<QuotaPlan>,
    ) -> Option<Incumbent> {
        let point = self.quotas(solver, root, plan);

        if point.is_some() || self.spent {
            return point;
        }

        let mut tried = BTreeSet::new();

        for threshold in [INTEGRAL, 0.5, 1. - INTEGRAL, f64::NEG_INFINITY] {
            // Thresholds give nested sets. Equal counts imply identical fixings.
            let switches = self
                .integers
                .iter()
                .filter(|&&j| root[j] > threshold)
                .count();

            if !tried.insert(switches) {
                continue;
            }

            if let Some(point) = self.fixed_lp(solver, root, threshold) {
                return Some(point);
            }
            if self.spent {
                break;
            }
        }
        None
    }

    // Alternate between rounding and the LP point closest to the rounding.
    // The original costs fade out so early points still favor good ones.
    fn pump(&mut self, solver: &mut Solver, root: &[f64]) -> Option<Incumbent> {
        let p = self.p;
        let sign = p.sense().sign();
        let norm = p.objective().iter().map(|c| c * c).sum::<f64>().sqrt();
        let scale = if norm > 0. && norm.is_finite() {
            (p.num_vars() as f64).sqrt() / norm
        } else {
            0.
        };

        let mut target = root.iter().map(|&v| v >= 0.5).collect::<Vec<_>>();
        let mut seen = BTreeSet::new();
        let mut repeats = 0;
        let mut weight = 1.;

        for k in 0..=PUMP_LPS {
            let x = target.iter().map(|&on| f64::from(on)).collect();

            if let Some(point) = candidate(p, x, self.integers, 0.) {
                return Some(point);
            }

            if k == PUMP_LPS {
                break;
            }

            weight *= 0.7;
            let costs = p.objective().iter().zip(&target).map(|(c, &on)| {
                weight * scale * c + sign * (1. - weight) * if on { -1. } else { 1. }
            });
            solver.set_objective(costs.collect()).ok()?;
            let lp = self.ask(solver)?;

            if lp.status != Status::Optimal {
                return None;
            }

            seen.insert(target);
            target = lp.x.iter().map(|&v| v >= 0.5).collect();

            if seen.contains(&target) {
                repeats += 1;
                perturb(&mut target, &lp.x, 8 * repeats);
            }
        }

        None
    }

    // Fix the variables on which the relaxation and the incumbent agree.
    fn rins(
        &mut self,
        solver: &mut Solver,
        root: &[f64],
        x: &[f64],
        cost: f64,
    ) -> Option<Incumbent> {
        let mut lo = vec![0.; x.len()];

        let mut hi = vec![1.; x.len()];
        let mut fixed = 0;

        for (j, (&r, &v)) in root.iter().zip(x).enumerate() {
            if (r - v).abs() <= INTEGRAL {
                (lo[j], hi[j]) = (v, v);
                fixed += 1;
            }
        }

        // With few fixings this is the root again. With none left open the
        // box contains only the incumbent.
        if fixed * 10 < x.len() * 3 || fixed == x.len() {
            return None;
        }

        solver.set_var_bounds(Bounds::new(lo, hi).ok()?).ok()?;
        self.dive(solver, cost)
    }

    fn local(
        &mut self,
        base: Option<&Solver>,
        settings: &Settings,
        x: &[f64],
        cost: f64,
        radius: usize,
    ) -> Option<Incumbent> {
        let mut solver =
            Solver::new_simplex(&ball(self.p, self.integers, x, radius)?, settings.clone()).ok()?;

        // An unsolved parent has only slacks in its basis. Leave the child
        // cold in that case so simplex can choose its own start.
        if let Some(base) = base
            && let Backend::Simplex(parent) = &base.backend
            && parent.basis().0.contains(&BasisStatus::Basic)
            && let Backend::Simplex(child) = &mut solver.backend
        {
            child.extend_basis(&solver.problem, parent);
        }

        self.dive(&mut solver, cost)
    }

    // Round a batch of variables after each LP. If that closes the box, undo
    // the batch and try the opposite value of its least certain member once.
    fn dive(&mut self, solver: &mut Solver, cost: f64) -> Option<Incumbent> {
        let p = self.p;
        let sign = p.sense().sign();
        let whole = self.integers.len() == p.num_vars()
            && p.objective()
                .iter()
                .all(|c| c.fract() == 0. && c.abs() <= 1e6);

        let below = |cost: f64| {
            if whole {
                cost - 1. + INTEGRAL
            } else {
                cost - INTEGRAL * cost.abs().max(1.)
            }
        };

        let mut cutoff = if cost.is_finite() { below(cost) } else { cost };
        let mut found = None;
        let mut batch = Vec::new();

        for _ in 0..DIVE_LPS {
            let Some(lp) = self.ask(solver) else { break };
            let value = sign * certificate::linear_objective(p, &lp.x);

            match lp.status {
                Status::Optimal if value <= cutoff => {
                    batch = roundings(self.integers, &lp.x, solver.problem.var_bounds());

                    if let Some(point) =
                        candidate(p, lp.x, self.integers, solver.settings.tolerance)
                        && sign * point.objective <= cutoff
                    {
                        cutoff = below(sign * point.objective);
                        found = Some(point);
                    }

                    if batch.is_empty() || value > cutoff {
                        break;
                    }

                    solver
                        .problem
                        .update_binary_bounds(batch.iter().map(|&(j, v)| (j, Some(v))));
                }
                Status::Optimal | Status::Infeasible => {
                    let Some((last, v)) = batch.pop() else {
                        break;
                    };
                    let reset = batch.drain(..).map(|(j, _)| (j, None));
                    solver
                        .problem
                        .update_binary_bounds(reset.chain([(last, Some(!v))]));
                }
                _ => break,
            }
        }

        found
    }
}

// Keep selected variables, then round the fifth of the fractional ones that
// are closest to an integer. Ties go up, since a one propagates further.
fn roundings(ids: &[usize], x: &[f64], bounds: &Bounds) -> Vec<(usize, bool)> {
    let open = |j: &usize| bounds.lower()[*j] < bounds.upper()[*j];
    let distance = |j: usize| x[j].min(1. - x[j]);
    let mut fractional = ids
        .iter()
        .copied()
        .filter(open)
        .filter(|&j| distance(j) > INTEGRAL)
        .collect::<Vec<_>>();

    if fractional.is_empty() {
        return Vec::new();
    }

    fractional.sort_by(|&j, &k| {
        distance(j)
            .total_cmp(&distance(k))
            .then(x[k].total_cmp(&x[j]))
    });
    fractional.truncate(fractional.len().div_ceil(5));

    ids.iter()
        .copied()
        .filter(open)
        .filter(|&j| x[j] >= 1. - INTEGRAL)
        .chain(fractional)
        .map(|j| (j, x[j] >= 0.5))
        .collect()
}

// Leave a cycle by flipping the roundings that moved furthest from the LP.
fn perturb(target: &mut [bool], x: &[f64], count: usize) {
    let mut order = (0..x.len()).collect::<Vec<_>>();
    let distance = |j: usize| (x[j] - f64::from(target[j])).abs();
    order.sort_by(|&j, &k| distance(k).total_cmp(&distance(j)));

    for j in order.into_iter().take(count) {
        target[j] = !target[j];
    }
}

// Append the Hamming ball sum(x: center=0) + sum(1-x: center=1) <= radius.
fn ball(p: &Problem, ids: &[usize], center: &[f64], radius: usize) -> Option<Problem> {
    use super::copy_prefix;

    let a = p.constraints();
    let height = p.num_rows() + 1;
    let entries = a.nnz().checked_add(ids.len())?;
    let end = u32::try_from(entries).ok()?;
    let mut ptr = copy_prefix(a.row_ptr(), height + 1);
    ptr.push(end);

    let mut cols = copy_prefix(a.col_idx(), entries);
    let mut values = copy_prefix(a.values(), entries);

    // Search has validated and deduplicated the integer columns.
    // The existing rows are already ordered. Sort only the new one.
    cols.extend(ids.iter().map(|&j| j as u32));
    let row = &mut cols[a.nnz()..];

    if !row.is_sorted() {
        row.sort_unstable();
    }

    values.extend(row.iter().map(|&j| 1. - 2. * center[j as usize]));
    let matrix = Csr::from_raw_parts(height, p.num_vars(), ptr, cols, values).ok()?;

    let mut lo = copy_prefix(p.row_bounds().lower(), height);
    let mut hi = copy_prefix(p.row_bounds().upper(), height);

    lo.push(f64::NEG_INFINITY);
    hi.push(radius as f64 - ids.iter().map(|&j| center[j]).sum::<f64>());

    p.with_linear_rows(matrix, Bounds::new(lo, hi).ok()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unit(n: usize) -> Bounds {
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap()
    }

    // Vertex cover on an odd cycle: the LP is one half everywhere.
    fn cycle(n: usize) -> Problem {
        let edges = (0..n).flat_map(|i| [(i, i, 1.), (i, (i + 1) % n, 1.)]);
        Problem::minimize(
            vec![1.; n],
            Csr::from_triplets(n, n, edges).unwrap(),
            Bounds::at_least(vec![1.; n]).unwrap(),
            unit(n),
        )
        .unwrap()
    }

    #[test]
    fn slope_scaling_can_fix_a_free_packing_choice() {
        // Exactly one shipment. The first pair selects an unpriced
        // route and the second pair pays to activate the chosen lane.
        for (sign, build) in [
            (1., Problem::minimize as fn(_, _, _, _) -> _),
            (-1., Problem::maximize),
        ] {
            let p = build(
                vec![0., 0., 5. * sign, sign, 0., 0.],
                Csr::from_triplets(
                    7,
                    6,
                    [
                        (0, 0, 1.),
                        (0, 1, 1.),
                        (1, 0, -1.),
                        (1, 1, -1.),
                        (2, 4, 1.),
                        (2, 0, -1.),
                        (3, 5, 1.),
                        (3, 1, -1.),
                        (4, 4, 1.),
                        (4, 2, -1.),
                        (5, 5, 1.),
                        (5, 3, -1.),
                        (6, 4, 1.),
                        (6, 5, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![
                        f64::NEG_INFINITY,
                        -1.,
                        f64::NEG_INFINITY,
                        f64::NEG_INFINITY,
                        f64::NEG_INFINITY,
                        f64::NEG_INFINITY,
                        1.,
                    ],
                    vec![1., f64::INFINITY, 0., 0., 0., 0., 1.],
                )
                .unwrap(),
                unit(6),
            )
            .unwrap();

            let ids = [0, 1, 2, 3];
            let old = candidate(&p, vec![1., 0., 1., 0., 1., 0.], &ids, 0.).unwrap();
            let mut base = None;
            let settings = Settings::default();
            let near = [0.8, 0.2, 0.8, 0.2, 0.8, 0.2];
            assert!(
                Search {
                    p: &p,
                    integers: &ids,
                    spent: false,
                    solve: &mut |_| panic!("reserve these calls for local exchanges"),
                }
                .reweight(&mut base, &settings, &near, &old)
                .is_none()
            );
            assert!(base.is_none());
            let root = [0.2, 0.8, 0.2, 0.8, 0.2, 0.8];
            let mut calls = 0;
            let found = Search {
                p: &p,
                integers: &ids,
                spent: false,
                solve: &mut |lp| {
                    calls += 1;
                    Some(lp.solve())
                },
            }
            .reweight(&mut base, &settings, &root, &old)
            .unwrap();
            assert!(base.is_some());
            assert_eq!(found.x, [0., 1., 0., 1., 0., 1.]);
            assert_eq!(found.objective, sign);
            assert_eq!(found.violation, 0.);
            assert!((2..=16).contains(&calls));
            assert_eq!(p.var_bounds().lower(), &[0.; 6]);
            assert_eq!(p.var_bounds().upper(), &[1.; 6]);
        }
    }

    #[test]
    fn quotas_keep_partial_groups_disjoint() {
        let p = Problem::minimize(
            vec![0.; 7],
            Csr::from_triplets(
                4,
                7,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (1, 1, 1.),
                    (1, 2, 1.),
                    (2, 2, 1.),
                    (2, 3, 1.),
                    (2, 4, 1.),
                    (3, 5, 1.),
                    (3, 6, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![1., 1., 2., 1.]).unwrap(),
            Bounds::new(vec![0.; 7], vec![1.; 7]).unwrap(),
        )
        .unwrap();
        // The second row overlaps the first. Its other switch is
        // still available to the third row. Column six is continuous.
        let groups = quota_groups(&p, &[0, 1, 2, 3, 4, 5]).unwrap();
        assert_eq!(groups, [(1, vec![0, 1]), (2, vec![2, 3, 4])]);
        assert!(quota_groups(&p, &[0, 2, 4, 5]).is_none());
    }

    #[test]
    fn a_guided_swap_must_improve_the_completed_objective() {
        // The first assignment has s=1. The guide prefers the second
        // switch, which raises s to 2. Keep the better completed point.
        for (price, expected) in [(1., 1.), (-1., 2.)] {
            let p = Problem::minimize(
                vec![0., 0., price],
                Csr::from_triplets(
                    2,
                    3,
                    [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 2.), (1, 2, -1.)],
                )
                .unwrap(),
                Bounds::equal_to(vec![1., 0.]).unwrap(),
                Bounds::new(vec![0., 0., 1.], vec![1., 1., 2.]).unwrap(),
            )
            .unwrap();

            let solve = |limit: usize| {
                let mut calls = 0;
                run(
                    None,
                    &p,
                    &[0, 1],
                    &[0., 1., 2.],
                    None,
                    &Settings::default(),
                    &mut |solver| {
                        calls += 1;
                        (calls <= limit).then(|| solver.solve())
                    },
                )
                .unwrap()
            };
            assert_eq!(solve(1).x[2], 1.);
            assert_eq!(solve(2).x[2], expected);
        }
    }

    #[test]
    fn projected_choices_favor_the_more_costly_delay_before_the_first_lp() {
        // Only one job can start early. Postponing it costs either two or nine.
        for shared in [false, true] {
            let other = if shared { 6 } else { 7 };
            let p = Problem::minimize(
                vec![0., 0., 0., 0., 0., 0., 1., 1., 0.],
                Csr::from_triplets(
                    7,
                    9,
                    [
                        (0, 0, 1.),
                        (0, 1, 1.),
                        (1, 2, 1.),
                        (1, 3, 1.),
                        (2, 4, 1.),
                        (2, 0, -1.),
                        (2, 1, -3.),
                        (3, 5, 1.),
                        (3, 2, -1.),
                        (3, 3, -10.),
                        (4, 6, 1.),
                        (4, 4, -1.),
                        (5, other, 1.),
                        (5, 5, -1.),
                        (6, 8, 1.),
                        (6, 0, -1.),
                        (6, 2, -1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![1., 1., 0., 0., -1., -1., 0.],
                    vec![1., 1., 0., 0., f64::INFINITY, f64::INFINITY, 0.],
                )
                .unwrap(),
                Bounds::new(vec![0.; 9], vec![1., 1., 1., 1., 3., 10., 10., 10., 1.]).unwrap(),
            )
            .unwrap();

            let ids = [0, 1, 2, 3];
            let root = [0.5; 9];
            let room = u64::from(CALLS);
            assert!(prepare(&p, &ids, room - 1, || false).is_none());
            assert!(prepare(&p, &ids, room, || true).is_none());
            assert!(prepare(&p, &ids[..3], room, || false).is_none());
            let plan = prepare(&p, &ids, room, || false).unwrap();

            for prepared in [None, Some(plan)] {
                let mut calls = 0;
                let point = run(
                    prepared,
                    &p,
                    &ids,
                    &root,
                    None,
                    &Settings::default(),
                    &mut |solver| {
                        calls += 1;
                        (calls == 1).then(|| solver.solve())
                    },
                )
                .unwrap();
                assert_eq!(point.violation, 0.);
                assert_eq!(point.objective, 2.);
            }
        }
    }

    #[test]
    fn swaps_resolve_a_chain_of_continuous_equalities_before_the_first_lp() {
        // s = 1 + 2a and t = s + 3b - 2. Only (a,b) = (0,1)
        // produces t = 2. The dependent row comes first.
        let p = Problem::minimize(
            vec![0., 0., 0., 0., 1., 0.],
            Csr::from_triplets(
                4,
                6,
                [
                    (0, 5, 1.),
                    (0, 4, -1.),
                    (0, 2, -3.),
                    (1, 4, 1.),
                    (1, 0, -2.),
                    (2, 0, 1.),
                    (2, 1, 1.),
                    (3, 2, 1.),
                    (3, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![-2., 1., 1., 1.]).unwrap(),
            Bounds::new(vec![0., 0., 0., 0., 0., 2.], vec![1., 1., 1., 1., 4., 2.]).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2, 3];
        let mut calls = 0;
        let point = run(
            None,
            &p,
            &ids,
            &[0.5; 6],
            None,
            &Settings::default(),
            &mut |solver| {
                calls += 1;
                (calls == 1).then(|| solver.solve())
            },
        )
        .unwrap();
        assert_eq!(point.x, [0., 1., 1., 0., 1., 2.]);
        assert_eq!(point.violation, 0.);
        let mut groups = [(1, vec![0, 1]), (1, vec![2, 3])];
        assert!(project::trial(&p, &ids, &mut groups, false, || true).is_none());
    }

    #[test]
    fn tied_switches_can_require_opposite_roundings_beside_continuous_flow() {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 2, 1.), (1, 1, 1.), (1, 2, -0.5)]).unwrap(),
            Bounds::new(vec![1., 0.], vec![1., 0.]).unwrap(),
            unit(3),
        )
        .unwrap();

        let mut calls = 0;
        let point = run(
            None,
            &p,
            &[0, 2],
            &[0.5, 0.25, 0.5],
            None,
            &Settings::default(),
            &mut |s| {
                calls += 1;
                (calls <= 1).then(|| s.solve())
            },
        )
        .unwrap();
        assert_eq!(point.x[0] + point.x[2], 1.);
        assert_eq!(point.x[1], 0.5 * point.x[2]);
    }

    #[test]
    fn small_switch_values_can_supply_essential_continuous_flow() {
        // The relaxed point opens each plant at 10%. Opening both
        // plants consumes capacity, so the two shipments must change.
        let p = Problem::minimize(
            vec![1., 1., 0., 1.],
            Csr::from_triplets(
                4,
                4,
                [
                    (0, 0, 1.),
                    (0, 1, -10.),
                    (1, 2, 1.),
                    (1, 3, -10.),
                    (2, 0, 1.),
                    (2, 2, 1.),
                    (3, 0, 1.),
                    (3, 1, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 2., f64::NEG_INFINITY],
                vec![0., 0., 2., 1.5],
            )
            .unwrap(),
            Bounds::new(vec![0.; 4], vec![10., 1., 10., 1.]).unwrap(),
        )
        .unwrap();

        let settings = Settings::default();
        let root = [1., 0.1, 1., 0.1];
        let mut calls = 0;
        let point = run(None, &p, &[1, 3], &root, None, &settings, &mut |s| {
            calls += 1;
            Some(s.solve())
        })
        .unwrap();
        assert_eq!(calls, 1);
        assert_eq!(point.x, [0., 1., 2., 1.]);
        assert_eq!(point.violation, 0.);
        assert!(run(None, &p, &[1, 3], &root, None, &settings, &mut |_| None).is_none());

        let mut remaining = 2;
        let better = run(
            None,
            &p,
            &[1, 3],
            &root,
            Some(&point),
            &settings,
            &mut |solver| {
                if remaining == 0 {
                    return None;
                }
                remaining -= 1;
                Some(solver.solve())
            },
        )
        .unwrap();

        assert_eq!(better.objective, 1.);
        assert_eq!(better.x, [0., 0., 2., 1.]);
        assert_eq!(better.violation, 0.);
    }

    #[test]
    fn sibling_hints_complete_continuous_columns_and_keep_the_cheaper_child() {
        // Minimize 3z + y with 2z + y >= 2. The z = 0 hint leaves y short of
        // the row, so only the fixed LP verifies it. The z = 1 hint is feasible.
        let p = Problem::minimize(
            vec![3., 1.],
            Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, 1.)]).unwrap(),
            Bounds::at_least(vec![2.]).unwrap(),
            Bounds::new(vec![0., 0.], vec![1., 4.]).unwrap(),
        )
        .unwrap();

        let hints = || [vec![0., 1.9], vec![1., 0.]];
        let settings = Settings::default();
        let mut calls = 0;
        let point = complete(
            &p,
            &[0],
            hints(),
            &settings,
            Some(&mut |s| {
                calls += 1;
                Some(s.solve())
            }),
        )
        .unwrap();
        assert_eq!((calls, point.x, point.objective), (1, vec![0., 2.], 2.));

        let spent = complete(&p, &[0], hints(), &settings, Some(&mut |_| None)).unwrap();
        assert_eq!(spent.x, [1., 0.]);
        let skipped = complete(&p, &[0], hints(), &settings, None).unwrap();
        assert_eq!(skipped.x, [1., 0.]);

        let (sweeps, hints) = split(&p, &[0], &[0.5, 1.], 4, || false);
        assert_eq!(sweeps, 4);
        assert_eq!(hints.unwrap().map(|x| x[0]), [0., 1.]);

        // Without a fractional switch or a sweep, nothing is debited.
        assert_eq!(split(&p, &[0], &[1., 0.5], 32, || false), (0, None));
        assert_eq!(split(&p, &[0], &[0.5, 1.], 0, || false), (0, None));
    }

    // Probe the root z = 1/2 of: minimize 3z + y with 2z + y >= 2. Returns the
    // point and the calls left, nodes and iterations after the probe.
    fn probed(
        settings: &Settings,
        calls: u32,
        nodes: u64,
        iterations: u64,
    ) -> (Option<Incumbent>, (u32, u64, u64)) {
        let p = Problem::minimize(
            vec![3., 1.],
            Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, 1.)]).unwrap(),
            Bounds::at_least(vec![2.]).unwrap(),
            Bounds::new(vec![0., 0.], vec![1., 4.]).unwrap(),
        )
        .unwrap();

        let (mut n, mut i) = (nodes, iterations);
        let mut budget = Budget {
            calls,
            nodes: &mut n,
            node_limit: 10,
            iterations: &mut i,
            settings,
            start: Instant::now(),
            deadline: None,
        };
        let point = probe(&p, &[0], &[0.5, 1.], settings, &mut budget);
        let calls = budget.calls;

        (point, (calls, n, i))
    }

    #[test]
    fn paired_probe_debits_each_lane_within_the_remaining_budget() {
        let settings = Settings {
            iteration_limit: 1_000,
            ..Settings::default()
        };

        // Each lane and each completion LP take one call and one node.
        let (point, (calls, nodes, iterations)) = probed(&settings, CALLS, 0, 0);
        assert_eq!(point.unwrap().x[0], 0.);
        assert_eq!(nodes, u64::from(CALLS - calls));
        assert!(nodes >= 2 && iterations >= 2 * 32);

        // The pair uses the last two calls, so the hints are only verified.
        let (point, spent) = probed(&settings, 2, 0, 0);
        assert!(point.is_some());
        assert_eq!(spent, (0, 2, 2 * 32));

        // Seven iterations allow three paired sweeps. The pair takes the
        // last two nodes, which leaves none for completion.
        assert_eq!(probed(&settings, CALLS, 8, 993).1, (CALLS - 2, 10, 999));

        // A pair needs two calls, two nodes and two iterations.
        for (calls, nodes, iterations) in [(1, 0, 0), (CALLS, 9, 0), (CALLS, 0, 999)] {
            let (point, spent) = probed(&settings, calls, nodes, iterations);
            assert!(point.is_none());
            assert_eq!(spent, (calls, nodes, iterations));
        }
    }

    #[test]
    fn budget_spends_nothing_past_a_limit_or_after_cancellation() {
        let control = crate::Control::new();
        let settings = Settings {
            iteration_limit: 50,
            control: Some(control.clone()),
            ..Settings::default()
        };

        let p = cycle(3);
        let mut solver = Solver::new_simplex(&p, settings.clone()).unwrap();

        let mut ask = |calls: u32, nodes: u64, iterations: u64| {
            let (mut n, mut i) = (nodes, iterations);
            let mut budget = Budget {
                calls,
                nodes: &mut n,
                node_limit: 10,
                iterations: &mut i,
                settings: &settings,
                start: Instant::now(),
                deadline: None,
            };
            let lp = budget.ask(&mut solver);
            let calls = budget.calls;

            (lp.is_some(), (calls, n, i))
        };

        for limit in [(0, 0, 0), (1, 10, 0), (1, 0, 50)] {
            assert_eq!(ask(limit.0, limit.1, limit.2), (false, limit));
        }

        let (solved, (calls, nodes, iterations)) = ask(1, 9, 47);
        assert!(solved);
        assert_eq!((calls, nodes), (0, 10));
        assert!(iterations >= 47);

        control.cancel();
        assert_eq!(ask(CALLS, 0, 0), (false, (CALLS, 0, 0)));
        assert_eq!(probed(&settings, CALLS, 0, 0).1, (CALLS, 0, 0));
        // Only the call that ran set a limit: the iterations left.
        assert_eq!(solver.settings.iteration_limit, 3);
    }

    #[test]
    fn local_search_can_gain_less_than_one_with_integral_cost_coefficients() {
        // Exactly one switch is on. Changing both lets the continuous
        // variable rise by a quarter, outside the unit interval.
        let p = Problem::maximize(
            vec![0., 1., 0.],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 2, 1.), (1, 1, 1.), (1, 2, -0.25)]).unwrap(),
            Bounds::equal_to(vec![1., 5.]).unwrap(),
            Bounds::new(vec![0., 5., 0.], vec![1., 6., 1.]).unwrap(),
        )
        .unwrap();
        let start = candidate(&p, vec![1., 5., 0.], &[0, 2], 0.).unwrap();
        let point = run(
            None,
            &p,
            &[0, 2],
            &[0., 5.25, 1.],
            Some(&start),
            &Settings::default(),
            &mut |solver| Some(solver.solve()),
        )
        .unwrap();
        assert_eq!(point.x, [0., 5.25, 1.]);
        assert_eq!(point.objective, 5.25);
    }

    #[test]
    fn improves_an_incumbent_within_the_lp_limit() {
        let p = cycle(5);
        let all = [0, 1, 2, 3, 4];
        let start = candidate(&p, vec![1.; 5], &all, 0.).unwrap();
        let mut calls = 0;
        let mut solve = |s: &mut Solver| {
            calls += 1;
            Some(s.solve())
        };

        let settings = Settings::default();
        let point = run(
            None,
            &p,
            &all,
            &[0.5; 5],
            Some(&start),
            &settings,
            &mut solve,
        )
        .unwrap();

        assert_eq!(point.objective, 3.);
        assert!(candidate(&p, point.x, &all, 0.).is_some());
        assert!(calls <= 2 * ROUNDS * DIVE_LPS);

        let spent = run(
            None,
            &p,
            &all,
            &[0.5; 5],
            Some(&start),
            &settings,
            &mut |_| None,
        );
        assert!(spent.is_none());
    }

    #[test]
    fn pumps_a_first_point_and_improves_a_maximum() {
        let a = Csr::from_triplets(1, 3, (0..3).map(|j| (0, j, 1.))).unwrap();
        let rows = Bounds::equal_to(vec![1.]).unwrap();
        let p = Problem::maximize(vec![1., 2., 3.], a, rows, unit(3)).unwrap();
        let root = [1. / 3.; 3];
        let settings = Settings::default();
        let mut solve = |s: &mut Solver| Some(s.solve());
        let point = run(None, &p, &[0, 1, 2], &root, None, &settings, &mut solve).unwrap();

        assert_eq!(point.x, [0., 0., 1.]);
    }

    #[test]
    fn undo_a_batch_in_the_same_private_box() {
        let p = cycle(6);
        let mut q = p.clone();
        q.update_binary_bounds([(1, Some(true)), (5, Some(false)), (3, Some(true))].into_iter());
        let storage = q.var_bounds().lower().as_ptr();
        assert_eq!(q.var_bounds().lower(), &[0., 1., 0., 1., 0., 0.]);
        assert_eq!(q.var_bounds().upper(), &[1., 1., 1., 1., 1., 0.]);
        q.update_binary_bounds([(1, None), (5, None), (3, Some(false))].into_iter());
        assert_eq!(storage, q.var_bounds().lower().as_ptr());
        assert_eq!(q.var_bounds().lower(), &[0.; 6]);
        assert_eq!(q.var_bounds().upper(), &[1., 1., 1., 0., 1., 1.]);
        assert_eq!(p.var_bounds(), &unit(6));
    }

    #[test]
    fn dive_reverses_an_infeasible_rounding() {
        let a = Csr::from_triplets(1, 1, [(0, 0, 5.)]).unwrap();
        let rows = Bounds::at_most(vec![4.]).unwrap();
        let p = Problem::maximize(vec![1.], a, rows, unit(1)).unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let mut s = Search {
            p: &p,
            integers: &[0],
            spent: false,
            solve: &mut |s| Some(s.solve()),
        };
        let point = s.dive(&mut solver, f64::INFINITY);
        assert_eq!(p.var_bounds(), &unit(1));
        assert_eq!(solver.problem.var_bounds().upper(), &[0.]);

        assert_eq!(point.unwrap().x, [0.]);
    }

    #[test]
    fn ball_preserves_parent_and_counts_only_unsorted_integer_subset() {
        let p = cycle(6).with_offset(13.).unwrap();
        let center = [0., 1., 0.25, 1., 0., 0.5];
        let near = ball(&p, &[4, 1, 3], &center, 1).unwrap();
        assert_eq!(
            near.constraints().row(6),
            (&[1, 3, 4][..], &[-1., -1., 1.][..])
        );
        assert_eq!(near.row_bounds().upper()[6], -1.);
        assert_eq!(near.offset(), p.offset());
        assert!(std::ptr::eq(p.objective(), near.objective()));
        assert_eq!(p.num_rows(), 6);

        for i in 0..6 {
            assert_eq!(p.constraints().row(i), near.constraints().row(i));
        }
    }

    #[test]
    fn ball_counts_flips_in_both_directions() {
        let p = cycle(5);
        let near = ball(&p, &[0, 1, 2, 3, 4], &[1., 1., 1., 1., 0.], 2).unwrap();
        let inside = |x: [f64; 5]| candidate(&near, x.to_vec(), &[0, 1, 2, 3, 4], 0.).is_some();

        assert!(inside([1., 0., 1., 1., 1.]));
        assert!(!inside([0., 1., 0., 1., 1.]));
    }
}
