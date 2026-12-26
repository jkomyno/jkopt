//! Iterative mixed-integer outer approximation of affine Lorentz cones.

mod allocation;
mod dispatch;
mod facility;
mod portfolio;
mod queue;
mod ratios;
mod seed;

use super::{
    Control, Device, Duration, Instant, Precision, Problem, Progress, Settings, SettingsError,
    Solver, certificate, milp, validate_settings,
};
use crate::{Bounds, Csr, Incumbent, MilpError, MilpStatus, Sense, solve_milp};

/// Which linear inequalities to add to the mixed-integer relaxation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum MisocpMethod {
    /// Try structured CPU reductions, then use outer approximation.
    #[default]
    Auto,
    /// Start with the coordinate bounds, then add a supporting plane per violated cone.
    OuterApproximation,
    /// Also cut each quadratic perspective separately using auxiliary columns.
    Separated,
}

/// Result of a mixed-integer second-order cone solve.
#[derive(Clone, Debug)]
pub struct MisocpSolution {
    /// Termination of the search. An unbounded relaxation is inconclusive.
    pub status: MilpStatus,
    /// Best original-model point found, with cone excess included in its violation.
    pub incumbent: Option<Incumbent>,
    /// Best numerical relaxation bound including the objective offset.
    pub best_bound: Option<f64>,
    /// Structured search nodes and MILP nodes, including at least one per relaxation.
    pub nodes: u64,
    /// Combined continuous and integer iterations.
    pub iterations: u64,
    /// Supporting inequalities added after the initial linear model.
    pub cuts: usize,
}

// Recognize a rotated cone in the Lorentz coordinates used by the CBF
// adapter. The product constraint is (2a)^2 x y >= z^2.
fn rotated(p: &Problem, cone: &crate::SecondOrderCone) -> Option<(usize, usize, usize, f64)> {
    if cone.offset() != [0.; 3] {
        return None;
    }
    let r = cone.rows().start;
    let (cols, a) = p.constraints().row(r);
    let (other, b) = p.constraints().row(r + 1);
    let ([j, k], [v, w]) = (cols, a) else {
        return None;
    };

    let ([t], [1.]) = p.constraints().row(r + 2) else {
        return None;
    };

    if cols != other
        || v != w
        || *v <= 0.
        || b[0].abs() != *v
        || b[0] != -b[1]
        || !(2. * v).is_normal()
    {
        return None;
    }

    Some((*j as usize, *k as usize, *t as usize, 2. * v))
}

// Keep the affine coordinates explicit. A dense first row then appears
// only once, even for a cone with thousands of coordinate bounds.
struct Master {
    lower: Vec<f64>,
    upper: Vec<f64>,
    var_lo: Vec<f64>,
    var_hi: Vec<f64>,
    entries: Vec<(usize, usize, f64)>,
    blocks: Vec<Block>,
}

#[derive(Clone, Copy)]
struct Block {
    head: usize,
    weights: Option<usize>,
}

impl Master {
    fn new(p: &Problem, method: MisocpMethod) -> Self {
        let mut m = Self {
            lower: p.row_bounds().lower().to_vec(),
            upper: p.row_bounds().upper().to_vec(),
            var_lo: p.var_bounds().lower().to_vec(),
            var_hi: p.var_bounds().upper().to_vec(),
            entries: Vec::with_capacity(p.constraints().nnz()),
            blocks: Vec::new(),
        };

        for i in 0..p.num_rows() {
            let (cols, vals) = p.constraints().row(i);
            m.entries
                .extend(cols.iter().zip(vals).map(|(&j, &a)| (i, j as usize, a)));
        }

        for cone in p.cones() {
            let head = m.var_lo.len();
            let d = cone.offset().len() - 1;

            for (k, (i, &b)) in cone.rows().zip(cone.offset()).enumerate() {
                m.var_lo.push(if k == 0 { 0. } else { f64::NEG_INFINITY });
                m.var_hi.push(f64::INFINITY);
                m.lower[i] = -b;
                m.upper[i] = -b;
                m.entries.push((i, head + k, -1.));
            }

            let weights = (method == MisocpMethod::Separated && d > 1).then(|| {
                let w = m.var_lo.len();
                m.var_lo.resize(w + d, 0.);
                m.var_hi.resize(w + d, f64::INFINITY);
                m.cut(head, 1., (w..w + d).map(|j| (j, 1.)));

                w
            });

            for k in 0..d {
                for sign in [-1., 1.] {
                    if let Some(w) = weights {
                        m.perspective(head, k, w, sign);
                    } else {
                        m.cut(head, 1., [(head + 1 + k, sign)]);
                    }
                }
            }
            m.blocks.push(Block { head, weights });
        }

        m
    }

    fn cut(&mut self, head: usize, scale: f64, terms: impl IntoIterator<Item = (usize, f64)>) {
        let i = self.lower.len();
        self.lower.push(f64::NEG_INFINITY);
        self.upper.push(0.);
        self.entries.push((i, head, -scale));
        self.entries.extend(
            terms
                .into_iter()
                .filter(|&(_, a)| a != 0.)
                .map(|(j, a)| (i, j, a)),
        );
    }

    // 2*g*y_j - g²*t <= w_j is valid whenever y_j² <= w_j*t.
    fn perspective(&mut self, head: usize, k: usize, w: usize, g: f64) {
        self.cut(
            head,
            (g * g).next_up(),
            [(head + k + 1, 2. * g), (w + k, -1.)],
        );
    }

    fn problem(&self, p: &Problem) -> Result<Problem, MilpError> {
        let mut cost = p.objective().to_vec();
        cost.resize(self.var_lo.len(), 0.);
        let a = Csr::from_triplets(self.lower.len(), cost.len(), self.entries.iter().copied())
            .map_err(|_| MilpError::Relaxation(SettingsError::SimplexTooLarge))?;
        let rows = Bounds::new(self.lower.clone(), self.upper.clone())
            .map_err(|_| MilpError::Relaxation(SettingsError::ProblemMismatch))?;
        let vars = Bounds::new(self.var_lo.clone(), self.var_hi.clone())
            .map_err(|_| MilpError::Relaxation(SettingsError::ProblemMismatch))?;

        match p.sense() {
            Sense::Minimize => Problem::minimize(cost, a, rows, vars),
            Sense::Maximize => Problem::maximize(cost, a, rows, vars),
        }
        .and_then(|model| model.with_offset(p.offset()))
        .map_err(|_| MilpError::Relaxation(SettingsError::ProblemMismatch))
    }

    // Recompute in original coordinates, never trusting the auxiliary variables.
    fn separate(&mut self, p: &Problem, x: &[f64], tol: f64) -> Option<f64> {
        let mut violation = 0_f64;
        let mut y = Vec::new();

        for (index, cone) in p.cones().iter().enumerate() {
            y.clear();
            y.extend(
                cone.rows()
                    .zip(cone.offset())
                    .map(|(i, &b)| certificate::activity_minus(p, i, x, -b)),
            );
            let (&t, tail) = y.split_first()?;
            let norm = tail.iter().fold(0_f64, |v, &a| v.hypot(a));

            if !norm.is_finite() || !t.is_finite() {
                return None;
            }
            violation = violation.max(norm - t);

            if norm - t <= tol || !norm.is_normal() {
                continue;
            }

            let Block { head, weights } = self.blocks[index];
            // Round outward so the computed direction stays inside the dual ball.
            let shrink = 1. - 4. * f64::EPSILON * (tail.len() + 1) as f64;
            let directions = tail
                .iter()
                .enumerate()
                .map(|(k, &a)| (head + 1 + k, shrink * (a / norm)));
            self.cut(head, 1., directions);

            if let Some(w) = weights {
                for (k, &a) in tail.iter().enumerate() {
                    if a != 0. {
                        self.perspective(head, k, w, a / norm);
                    }
                }
            }
        }

        Some(violation)
    }
}

// The continuous feasibility tolerance must never expand an integer domain.
fn candidate(p: &Problem, x: Vec<f64>, integers: &[usize], tol: f64) -> Option<Incumbent> {
    let bounds = p.var_bounds();

    if integers
        .iter()
        .any(|&j| x[j].fract() != 0. || x[j] < bounds.lower()[j] || x[j] > bounds.upper()[j])
    {
        return None;
    }
    milp::candidate(p, x, integers, tol.min(1e-8))
}

// Verify a proposed lift without adding any cuts to the master.
fn lift(p: &Problem, integers: &[usize], x: Vec<f64>, tol: f64) -> Option<Incumbent> {
    let mut pt = candidate(p, x, integers, tol)?;

    for cone in p.cones() {
        let mut values = cone
            .rows()
            .zip(cone.offset())
            .map(|(i, &b)| certificate::activity_minus(p, i, &pt.x, -b));
        let head = values.next()?;
        let norm = values.fold(0_f64, f64::hypot);

        if !head.is_finite() || !norm.is_finite() || norm - head > tol {
            return None;
        }
        pt.violation = pt.violation.max(norm - head);
    }

    Some(pt)
}

struct Search {
    point: Option<Vec<f64>>,
    bound: Option<f64>,
    nodes: u64,
}

const MAX_EXPORT_RESERVE: Duration = Duration::from_millis(150);

// Constructing the first outer-approximation master copies the model
// before simplex can observe the deadline. Once a point has been checked,
// keep the structured solver's reserve for that setup and final export.
fn reserve_setup(limit: Option<Duration>, elapsed: Duration, checked: bool) -> bool {
    checked && limit.is_some_and(|t| elapsed >= t - (t / 6).min(MAX_EXPORT_RESERVE))
}

fn structured(
    p: &Problem,
    ints: &[usize],
    settings: &Settings,
    start: Instant,
    limit: u64,
    r: &mut MisocpSolution,
) {
    let tol = settings.tolerance;
    let expired = || settings.expired(start);
    let enough = || {
        expired()
            || settings
                .time_limit
                .is_some_and(|t| start.elapsed() >= t / 3)
    };

    let reserve = || {
        expired()
            || settings
                .time_limit
                .is_some_and(|t| start.elapsed() >= t - t / 6)
    };

    let steps = settings.iteration_limit;
    let budget = limit.min(steps);
    let (point, bound) = if steps >= ints.len() as u64
        && let Some((pt, lb)) = allocation::solve(p, ints, tol, expired)
    {
        r.nodes = 1;
        r.iterations = ints.len() as u64;
        (Some(pt.x), Some(lb))
    } else if let Some(search) = facility::detect(p, ints)
        .and_then(|net| net.solve(p, ints, budget, expired))
        .or_else(|| portfolio::solve(p, ints, tol, budget, reserve))
        .or_else(|| queue::solve(p, ints, budget, reserve))
        .or_else(|| dispatch::commitment(p, ints, tol, budget, reserve))
    {
        r.nodes = search.nodes;
        r.iterations = search.nodes.max(1);
        (search.point, search.bound)
    } else if !enough()
        && let Some(x) = seed::select(p, ints, enough).or_else(|| dispatch::solve(p, ints, enough))
    {
        r.iterations = 1;
        (Some(x), None)
    } else {
        return;
    };

    let Some(point) = point else {
        // Pricing can finish before the first feasible schedule.
        r.best_bound = bound.filter(|b| b.is_finite());
        return;
    };
    let Some(pt) = lift(p, ints, point, tol) else {
        return;
    };
    let objective = pt.objective;
    let gap = tol * objective.abs().max(1.);
    r.incumbent = Some(pt);
    let bound = bound.or_else(|| {
        if steps <= r.iterations || r.nodes >= limit || reserve() {
            return None;
        }

        let (lb, it, nodes) = ratios::bound(
            p,
            ints,
            objective - gap * 0.9,
            steps - r.iterations,
            limit - r.nodes,
            reserve,
        )?;
        r.nodes += nodes;
        r.iterations += it;

        Some(lb)
    });

    let sign = p.sense().sign();

    if let Some(lb) = bound.filter(|b| b.is_finite() && sign * (objective - b) >= 0.) {
        r.best_bound = Some(lb);

        if sign * (objective - lb) <= gap {
            r.status = MilpStatus::Optimal;
        }
    }
}

/// Solves a linear objective with integer columns and affine second-order cones.
///
/// Each MILP relaxation bounds the original objective. A point is accepted
/// only after checking the original bounds, rows and absolute cone excess
/// against `settings.tolerance`. Bounds are numerical, not exact certificates.
/// Each master costs at least one node. All solves share the time, iteration
/// and node budgets. Use a finite node limit to bound cut generation.
///
/// CPU masters use f64. Requesting Wgpu, CUDA or f32 first runs up to 256
/// continuous iterations on that backend to propose cuts and a rounded
/// incumbent. The integer search and all stopping decisions stay on the CPU.
/// [`MisocpMethod::Auto`] in CPU f64 first tries resource allocation,
/// quadratic shipping, sparse portfolios, service assignment, unit
/// commitment, sparse ratio bounds and primal heuristics. A resource
/// allocation counts as one node and one step per item. A shipping, support,
/// cover or ratio search node costs one step. Each service catalog round,
/// commitment pricing pass or schedule sweep costs one node and one step.
/// Ratio pricing sweeps and primal constructions each cost a step.
/// With a checked incumbent, the MILP budget reserves up to 10% (at most
/// 150 ms) for cooperative stopping and final checks.
/// Use [`MisocpMethod::OuterApproximation`] to force the general method.
/// Repeated infeasible proposals stop with [`MilpStatus::NumericalError`].
///
/// # Errors
/// Returns [`MilpError`] for invalid MILP settings, integer indices or domains,
/// unavailable devices, a quadratic objective, or missing cones.
///
/// # Panics
/// Like [`Solver::new`] for a synchronous GPU solve in a browser.
///
/// # Examples
/// ```
/// use jkopt::{Bounds, Csr, Problem, SecondOrderCone, Settings, MisocpMethod, MilpStatus, solve_misocp};
/// let a = Csr::from_triplets(3, 1, [(1, 0, 1.)])?;
/// let p = Problem::maximize(vec![1.], a, Bounds::free(3),
///     Bounds::new(vec![0.], vec![5.])?)?
///     .with_cones(vec![SecondOrderCone::new(0, vec![5., 0., 3.])?])?;
/// let r = solve_misocp(&p, &[0], Settings::default(), 100, MisocpMethod::default())?;
/// assert_eq!(r.status, MilpStatus::Optimal);
/// assert_eq!(r.incumbent.unwrap().x, [4.]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn solve_misocp(
    p: &Problem,
    integers: &[usize],
    mut settings: Settings,
    node_limit: u64,
    method: MisocpMethod,
) -> Result<MisocpSolution, MilpError> {
    use MilpStatus::*;
    let start = Instant::now();

    validate_settings(&settings).map_err(MilpError::Relaxation)?;

    if p.cones().is_empty() || p.quadratic().is_some() {
        return Err(MilpError::Relaxation(SettingsError::ProblemMismatch));
    }

    if settings.tolerance >= 1. {
        return Err(MilpError::InvalidTolerance);
    }

    if let Some(&j) = integers.iter().find(|&&j| j >= p.num_vars()) {
        return Err(MilpError::InvalidColumn(j));
    }

    if matches!(
        settings.device,
        Device::CpuGrid { .. } | Device::CudaGrid { .. }
    ) {
        return Err(MilpError::Relaxation(SettingsError::ConicDeviceUnsupported));
    }

    let control = settings.control.take();
    settings.control = control.as_ref().map(Control::nested);
    let mut r = MisocpSolution {
        status: NumericalError,
        incumbent: None,
        best_bound: None,
        nodes: 0,
        iterations: 0,
        cuts: 0,
    };

    let report = |r: &MisocpSolution| {
        if let Some(handle) = &control {
            handle.report(Progress {
                nodes: r.nodes,
                iterations: r.iterations,
                incumbent: r.incumbent.as_ref().map(|pt| pt.objective),
                best_bound: r.best_bound,
                ..Progress::default()
            });
        }
    };
    report(&r);
    let stop = |r: &MisocpSolution| {
        if settings.cancelled() {
            Some(Interrupted)
        } else if settings.expired(start) {
            Some(TimeLimit)
        } else if r.nodes >= node_limit {
            Some(NodeLimit)
        } else if r.iterations >= settings.iteration_limit {
            Some(IterationLimit)
        } else {
            None
        }
    };

    if let Some(status) = stop(&r) {
        r.status = status;
        return Ok(r);
    }

    if method == MisocpMethod::Auto
        && settings.device == Device::Cpu
        && settings.precision == Precision::F64
    {
        structured(p, integers, &settings, start, node_limit, &mut r);
        report(&r);

        if r.status == Optimal && !settings.expired(start) {
            return Ok(r);
        }
        if let Some(status) = stop(&r) {
            r.status = status;
            return Ok(r);
        }
        if reserve_setup(settings.time_limit, start.elapsed(), r.incumbent.is_some()) {
            r.status = TimeLimit;
            return Ok(r);
        }
    }

    let mut master = Master::new(p, method);
    let initial = master.lower.len();
    let mut previous = Vec::new();
    let remaining = |has_incumbent: bool| {
        settings.time_limit.map(|t| {
            // Leave time to export an already checked point after cooperative
            // simplex stopping and the final original-model checks.
            let reserve = if has_incumbent {
                (t / 10).min(MAX_EXPORT_RESERVE)
            } else {
                Duration::ZERO
            };
            t.saturating_sub(start.elapsed()).saturating_sub(reserve)
        })
    };

    let tol = settings.tolerance;
    let polish_tol = (tol / 8.).max(f64::EPSILON).min(tol);
    let mut polishing = false;
    let sign = p.sense().sign();

    if (settings.device != Device::Cpu || settings.precision != Precision::F64)
        && stop(&r).is_none()
    {
        let mut solver = Solver::new_socp(
            p,
            Settings {
                iteration_limit: settings.iteration_limit.min(256),
                time_limit: remaining(r.incumbent.is_some()),
                ..settings.clone()
            },
        )
        .map_err(MilpError::Relaxation)?;
        let solution = solver.solve();
        r.iterations = solution.iterations;
        let mut x = solution.x;

        for &j in integers {
            x[j] = x[j].round();
        }

        if let Some(excess) = master.separate(p, &x, tol)
            && excess <= tol
            && let Some(mut pt) = candidate(p, x, integers, tol)
        {
            pt.violation = pt.violation.max(excess);
            r.incumbent = Some(pt);
        }
        r.cuts = master.lower.len() - initial;
        report(&r);
    }

    loop {
        if let Some(status) = stop(&r) {
            r.status = status;
            break;
        }

        let model = master.problem(p)?;
        let options = Settings {
            tolerance: if polishing { polish_tol } else { tol },
            device: Device::Cpu,
            precision: Precision::F64,
            time_limit: remaining(r.incumbent.is_some()),
            iteration_limit: settings.iteration_limit - r.iterations,
            ..settings.clone()
        };
        let result = solve_milp(&model, integers, options, node_limit - r.nodes)?;
        r.nodes += result.nodes.max(1);
        r.iterations += result.iterations;
        r.status = result.status;

        if polishing && result.status != Optimal {
            if result.status == Infeasible {
                r.status = NumericalError;
            }

            break;
        }

        if let Some(bound) = result.best_bound.filter(|v| v.is_finite())
            && r.best_bound.is_none_or(|old| sign * (bound - old) > 0.)
        {
            r.best_bound = Some(bound);
        }

        let Some(mut point) = result.incumbent else {
            if r.status == Optimal || (r.status == Infeasible && r.incumbent.is_some()) {
                r.status = NumericalError;
            }

            break;
        };
        point.x.truncate(p.num_vars());
        let Some(excess) = master.separate(p, &point.x, polish_tol) else {
            r.status = NumericalError;
            break;
        };
        let added = master.lower.len() - initial - r.cuts;
        r.cuts += added;

        if excess <= tol {
            if let Some(mut checked) = candidate(p, point.x, integers, tol) {
                checked.violation = checked.violation.max(excess);

                // A near-boundary cone residual can move the cost by more
                // than the requested gap. Keep the checked point while
                // trying one tighter master with its new supporting cuts.
                if r.incumbent.as_ref().is_none_or(|old| {
                    sign * (checked.objective - old.objective) < 0.
                        || (polishing && checked.violation < old.violation)
                }) {
                    r.incumbent = Some(checked);

                    if !polishing && r.status == Optimal && added > 0 && stop(&r).is_none() {
                        polishing = true;

                        report(&r);
                        continue;
                    }
                }
            } else {
                r.status = NumericalError;
            }

            break;
        }

        if r.status != Optimal || polishing {
            break;
        }
        r.status = NumericalError;

        if added == 0 || point.x == previous {
            break;
        }
        previous = point.x;

        report(&r);
    }

    if settings.expired(start) {
        r.status = if settings.cancelled() {
            Interrupted
        } else {
            TimeLimit
        };
    }

    if r.status == Optimal
        && !r
            .incumbent
            .as_ref()
            .zip(r.best_bound)
            .is_some_and(|(pt, bound)| {
                (pt.objective - bound).abs() <= tol * pt.objective.abs().max(1.)
            })
    {
        r.status = NumericalError;
    }
    report(&r);

    Ok(r)
}

#[cfg(test)]
mod tests {
    use super::{Bounds, Csr, Duration, Master, MisocpMethod, Problem, reserve_setup};
    use crate::SecondOrderCone;

    #[test]
    fn setup_reserve_only_protects_checked_points_and_has_a_cap() {
        let ms = Duration::from_millis;

        assert!(!reserve_setup(None, ms(1000), true));
        assert!(!reserve_setup(Some(ms(60)), ms(59), false));
        assert!(!reserve_setup(Some(ms(60)), ms(49), true));
        assert!(reserve_setup(Some(ms(60)), ms(50), true));
        assert!(!reserve_setup(Some(ms(3000)), ms(2849), true));
        assert!(reserve_setup(Some(ms(3000)), ms(2850), true));
    }

    #[test]
    fn subnormal_tail_cannot_generate_an_invalid_direction() {
        let m = f64::from_bits(1);
        let a = Csr::from_triplets(3, 3, [(0, 0, 1.), (1, 1, 1.), (2, 2, 1.)]).unwrap();
        let p = Problem::minimize(vec![0.; 3], a, Bounds::free(3), Bounds::free(3))
            .unwrap()
            .with_cones(vec![SecondOrderCone::new(0, vec![-1., m, m]).unwrap()])
            .unwrap();
        let mut master = Master::new(&p, MisocpMethod::OuterApproximation);
        let initial = master.lower.len();
        assert_eq!(master.separate(&p, &[0.; 3], 1e-6), Some(1.));
        assert_eq!(master.lower.len(), initial);
    }
}
