//! A regularized Newton correction on the current LP face.

use faer::sparse::Triplet;

use super::direct::{
    Factorization,
    interior::{COLD_MARGIN, Inequalities, Mode, NewtonSystem},
};
use super::{Instant, Point, Products, Scaling, Settings, kkt};
use crate::Problem;

// A sparse system can fill to a dense triangle during elimination.
const MAX_ORDER: usize = 32_768;
const MAX_ATTEMPTS: usize = 6;
const REGULARIZATION: f64 = 1e-6;
const MAX_CORRECTIONS: usize = 32;
const MAX_RELAX_STEPS: usize = 96;
const MAX_RELAX_NONZEROS: usize = 200_000;

#[derive(Clone, Copy, PartialEq)]
enum Side {
    Lower,
    Upper,
    Free,
}

#[derive(Default)]
pub(super) struct Boost {
    previous: Vec<Side>,
    attempts: usize,
    relaxed: bool,
}

impl Boost {
    pub(super) fn attempt(
        &mut self,
        problem: &Problem,
        candidate: &Point,
        products: &Products,
        scaling: &Scaling,
        settings: &Settings,
        start: Instant,
    ) -> Option<Point> {
        if self.attempts >= MAX_ATTEMPTS
            || problem.constraints().nnz() > 1_000_000
            || settings.expired(start)
        {
            return None;
        }
        // A changing face may never meet the Newton stability test. Allow
        // one bounded interior solve before waiting for identification.
        if !self.relaxed
            && problem.num_rows() + problem.num_vars() <= MAX_ORDER
            && problem.constraints().nnz() <= MAX_RELAX_NONZEROS
        {
            self.relaxed = true;
            return relax_face(problem, candidate, products, scaling, settings, start, None);
        }
        let vars = problem.var_bounds();
        let rows = problem.row_bounds();
        let mut face = Vec::with_capacity(problem.num_vars() + problem.num_rows());

        for (col, &x) in candidate.x.iter().enumerate() {
            face.push(if x == vars.lower()[col] {
                Side::Lower
            } else if x == vars.upper()[col] {
                Side::Upper
            } else {
                Side::Free
            });
        }
        for (row, &y) in candidate.y.iter().enumerate() {
            let (lo, hi) = (rows.lower()[row], rows.upper()[row]);
            face.push(if lo == hi || (y > 0.0 && lo.is_finite()) {
                Side::Lower
            } else if y < 0.0 && hi.is_finite() {
                Side::Upper
            } else {
                Side::Free
            });
        }

        // Degenerate optima can keep a few bounds switching indefinitely.
        let changed = face
            .iter()
            .zip(&self.previous)
            .filter(|(a, b)| a != b)
            .count();
        let stable = !self.previous.is_empty() && changed <= face.len() / 100;
        self.previous = face;

        if !stable {
            return None;
        }

        self.attempts += 1;

        refine(
            problem,
            candidate,
            &self.previous,
            settings.tolerance,
            settings,
            start,
        )
        .map(|(_, point)| point)
    }
}

// Fix the variables on their bounds and zero the inactive multipliers.
// For the remaining submatrix B, solve B dx = b - Ax and Bᵀ dy = c - Aᵀy
// independently with one regularized [δI Bᵀ; B -δI] factor. A joint solve
// can amplify inconsistent residuals by 1/δ on a rank-deficient face.
fn refine(
    problem: &Problem,
    candidate: &Point,
    face: &[Side],
    mut error: f64,
    settings: &Settings,
    start: Instant,
) -> Option<(f64, Point)> {
    let (vars, rows) = (problem.var_bounds(), problem.row_bounds());
    let (columns, constraints) = face.split_at(problem.num_vars());
    let size = columns.iter().filter(|&&side| side == Side::Free).count()
        + constraints
            .iter()
            .filter(|&&side| side != Side::Free)
            .count();

    if size > MAX_ORDER || settings.expired(start) {
        return None;
    }

    let mut point = candidate.clone();

    let mut free = vec![None; columns.len()];
    let mut n = 0;

    for (j, side) in columns.iter().enumerate() {
        match side {
            Side::Free => {
                free[j] = Some(n);
                n += 1;
            }
            Side::Lower => point.x[j] = vars.lower()[j],
            Side::Upper => point.x[j] = vars.upper()[j],
        }
    }

    let delta = REGULARIZATION;
    let mut entries: Vec<_> = (0..n).map(|j| Triplet::new(j, j, delta)).collect();
    let mut active = Vec::new();

    for (i, side) in constraints.iter().enumerate() {
        let b = match side {
            Side::Free => {
                point.y[i] = 0.;
                continue;
            }
            Side::Lower => rows.lower()[i],
            Side::Upper => rows.upper()[i],
        };

        let k = n + active.len();
        active.push((i, b));
        entries.push(Triplet::new(k, k, -delta));

        let (indices, values) = problem.constraints().row(i);

        for (&j, &a) in indices.iter().zip(values) {
            if let Some(c) = free[j as usize] {
                entries.push(Triplet::new(c, k, a));
            }
        }
    }
    if active.is_empty() || n == 0 {
        return None;
    }

    let mut factor = Factorization::factor(size, &entries).ok()?;
    let mut products = Products::default();
    let mut best = None;

    let mut primal = vec![0.0; size];

    let mut dual = vec![0.0; size];
    let mut improved_at = 0;

    for step in 0..=MAX_CORRECTIONS {
        let err = kkt::evaluate(problem, &point.x, &point.y, &mut products).worst();

        if !err.is_finite() {
            break;
        }
        if err < error {
            error = err;
            improved_at = step;
            best = Some((err, point.clone()));
        }

        if step == MAX_CORRECTIONS
            || step - improved_at >= 8
            || error == 0.0
            || settings.expired(start)
        {
            break;
        }

        primal[..n].fill(0.0);
        dual[n..].fill(0.0);

        for (j, c) in free.iter().enumerate() {
            if let Some(c) = c {
                dual[*c] = problem.sense().sign() * problem.objective()[j] - products.aty[j];
            }
        }

        for (k, &(i, b)) in active.iter().enumerate() {
            primal[n + k] = b - products.activity[i];
        }
        factor.solve_in_place(&mut primal);
        factor.solve_in_place(&mut dual);

        for (j, c) in free.iter().enumerate() {
            if let Some(c) = c {
                point.x[j] = (point.x[j] + primal[*c]).clamp(vars.lower()[j], vars.upper()[j]);
            }
        }

        for (k, &(i, _)) in active.iter().enumerate() {
            point.y[i] += dual[n + k];
        }
    }

    best
}

// Project LP row prices onto the halfspaces imposed by missing variable
// bounds. The primal point stays fixed, so a change in the dual objective
// can invalidate a previously small gap. Always check both again.
fn repair_prices(
    problem: &Problem,
    point: &mut Point,
    columns: &crate::Csr<f64>,
    scratch: &mut Products,
    target: f64,
    expired: impl Fn() -> bool,
) -> bool {
    let rows = problem.row_bounds();
    let vars = problem.var_bounds();
    let mut rounded = false;
    let mut previous = f64::INFINITY;
    let mut reflect = false;

    for sweep in 1_usize..=64 {
        if expired() {
            return false;
        }

        for j in 0..problem.num_vars() {
            let lower = vars.lower()[j].is_infinite();
            let upper = vars.upper()[j].is_infinite();

            if !lower && !upper {
                continue;
            }

            let cost = problem.sense().sign() * problem.objective()[j];
            let aty = columns.compensated_row_dot(j, &point.y);
            let reduced = cost - aty;

            if (lower && reduced > 0.) || (upper && reduced < 0.) {
                let (indices, values) = columns.row(j);

                // A full reflection can move large, cancelling prices
                // when a projection rounds away. Keep free variables
                // on the boundary because they require equality.
                let weight = if reflect && lower != upper { 2. } else { 1. };
                let step = weight * (reduced / values.iter().map(|a| a * a).sum::<f64>());

                if !step.is_finite() {
                    return false;
                }

                let outside =
                    lower != upper && reduced.abs() > target * (1. + cost.abs().max(aty.abs()));

                for (&i, &a) in indices.iter().zip(values) {
                    let i = i as usize;
                    let y = &mut point.y[i];
                    let old = *y;
                    *y += step * a;
                    rounded |= outside && *y == old;

                    if (*y > 0. && rows.lower()[i].is_infinite())
                        || (*y < 0. && rows.upper()[i].is_infinite())
                    {
                        *y = 0.;
                    }
                }
            }
        }

        if sweep.is_power_of_two() {
            let check = kkt::evaluate(problem, &point.x, &point.y, scratch);

            // Prices on absent bounds can offset genuine slack costs.
            if check.worst() <= target && check.complementarity <= target {
                return true;
            }

            // Opposing constraints can cycle under reflection. Resume
            // projections whenever the dual residual stops decreasing.
            reflect = rounded && check.dual < previous;
            previous = check.dual;
        }
    }

    false
}

pub(super) fn interior(
    problem: &Problem,
    center: &Point,
    settings: &Settings,
    start: Instant,
    steps: &mut u64,
    factor_limit: usize,
) -> Option<Point> {
    interior_with_margin(problem, center, settings, start, steps, factor_limit, 0.01)
}

pub(super) fn interior_with_margin(
    problem: &Problem,
    center: &Point,
    settings: &Settings,
    start: Instant,
    steps: &mut u64,
    factor_limit: usize,
    margin: f64,
) -> Option<Point> {
    let (scaling, _) = Scaling::new(
        problem.constraints(),
        problem.row_bounds(),
        problem.objective(),
        &[],
    );

    let mut products = Products::default();
    kkt::evaluate(problem, &center.x, &center.y, &mut products);
    let mut attempt = |mode| {
        if *steps >= settings.iteration_limit || settings.expired(start) {
            return None;
        }
        relax_face(
            problem,
            center,
            &products,
            &scaling,
            settings,
            start,
            Some(Trial {
                steps,
                mode,
                factor_limit,
                margin,
            }),
        )
    };

    // A QP can have curvature many orders larger than its scaled linear
    // term. Retry from the original point with balanced objective units
    // and a wider initial margin. All passes debit the same budget.
    let point = attempt(TrialMode::Standard);

    if problem.quadratic().is_none() || point.is_some() {
        return point;
    }

    let point = attempt(TrialMode::Normalized);

    if point.is_none() && mixed_rows(problem) {
        return attempt(TrialMode::Regularized);
    }

    point
}

pub(super) fn mixed_rows(p: &Problem) -> bool {
    let rows = p.row_bounds();
    let mut pairs = rows.lower().iter().zip(rows.upper());
    pairs.clone().any(|(l, u)| l == u) && pairs.any(|(l, u)| l != u)
}

// Variable coupling or mixed row types often make the ADMM
// warmup more expensive than a cold predictor-corrector solve. Bound
// the size here because the trial uses a fixed sparse fill budget.
pub(super) fn cold_qp(p: &Problem) -> bool {
    let n = p.num_vars();
    (32..=4096).contains(&n)
        && p.num_rows() > 0
        && p.constraints().nnz() <= MAX_RELAX_NONZEROS
        && p.quadratic().is_some_and(|q| {
            q.nnz() <= MAX_RELAX_NONZEROS
                && ((n >= 256 && q.nnz() > n) || small_equalities(p) || mixed_rows(p))
        })
}

// With many equalities, an ADMM warmup can cost more than a complete
// Newton solve. Keep the small-model exception sparse and coupled.
fn small_equalities(p: &Problem) -> bool {
    let n = p.num_vars();
    (32..256).contains(&n)
        && p.num_rows() >= n.div_ceil(2)
        && p.row_bounds().lower() == p.row_bounds().upper()
        && p.quadratic()
            .is_some_and(|q| q.nnz() > n && q.nnz() <= 16 * n)
}

enum TrialMode {
    Standard,
    Normalized,
    Regularized,
}

struct Trial<'a> {
    steps: &'a mut u64,
    mode: TrialMode,
    factor_limit: usize,
    margin: f64,
}

// The maxima are floored at one during scaling. The entry count is
// a structural proxy for coupling, including any explicitly stored zeros.
// The second attempt always keeps the original normalization policy.
fn qp_start(
    problem: &Problem,
    entries: usize,
    scale: f64,
    peak: f64,
    normalize: bool,
) -> (f64, Option<f64>) {
    if normalize {
        return (peak, None);
    }

    let n = problem.num_vars();

    if peak >= 1e3 {
        if scale > 1e3 {
            // Distant bounds already shrink the primal coordinates.
            let equalities = problem.num_rows() > 0
                && problem.row_bounds().lower() == problem.row_bounds().upper();

            let margin = if entries > n && equalities {
                0.3
            } else {
                0.001
            };
            return (1., Some(margin));
        }

        // Split the imbalance between curvature and linear costs.
        return (peak.sqrt(), Some(1.));
    }

    let margin =
        if scale == 1. && (peak == 1. || (peak >= 100. && entries < n)) && mixed_rows(problem) {
            Some(COLD_MARGIN)
        } else if scale == 1. && peak > 1. && peak < 100. && entries > n {
            Some(0.2)
        } else if peak >= 100. && entries > n {
            Some(1.)
        } else {
            None
        };

    (1., margin)
}

fn relax_face(
    problem: &Problem,
    candidate: &Point,
    products: &Products,
    scaling: &Scaling,
    settings: &Settings,
    start: Instant,
    mut trial: Option<Trial<'_>>,
) -> Option<Point> {
    let sign = problem.sense().sign();
    let mut objective = scaling.objective(problem.objective().iter().map(|c| sign * c));
    let mut x = scaling.vars(candidate.x.iter().copied());
    let mut prices = scaling.duals(candidate.y.iter().copied());
    prices.extend(
        scaling.objective(
            problem
                .objective()
                .iter()
                .zip(&products.aty)
                .enumerate()
                .map(|(j, (c, aty))| sign * c + products.qx.get(j).copied().unwrap_or(0.0) - aty),
        ),
    );
    let vars = problem.var_bounds();
    let mut system = Inequalities::new(problem, Mode::Polish(scaling))?;
    // The row RHS can be zero even when variable bounds span many orders
    // of magnitude. Normalize the whole inequality system before seeding slacks.
    let scale = system.bounds.iter().map(|b| b.abs()).fold(1.0, f64::max);

    // The extra substitution x' = x / scale leaves linear costs unchanged
    // after dividing the objective by scale, but multiplies Q by scale.
    system.hessian = problem
        .quadratic()
        .map(|q| scaling.quadratic(q, sign * scale));

    let normalize = trial
        .as_ref()
        .is_some_and(|t| matches!(t.mode, TrialMode::Normalized));

    let mut magnitude = 1.0;
    let mut initial_margin = None;

    if let Some(q) = &mut system.hessian
        && (normalize || (trial.is_some() && (mixed_rows(problem) || cold_qp(problem))))
    {
        let peak = q.values().iter().fold(1.0_f64, |z, v| z.max(v.abs()));

        if !peak.is_finite() {
            return None;
        }

        (magnitude, initial_margin) = qp_start(problem, q.nnz(), scale, peak, normalize);

        if magnitude > 1. {
            q.scale(&vec![magnitude.recip(); q.nrows()], &vec![1.0; q.ncols()]);
        }
    } else if trial.is_some()
        && system.hessian.is_none()
        && problem.row_bounds().lower() == problem.row_bounds().upper()
    {
        // Euclidean normalization can put every cost near the initial
        // price floor on wide LPs. Put the largest cost in (0.5, 1]
        // with an exact binary rescaling and restore the row prices below.
        let peak = objective.iter().map(|v| v.abs()).fold(0., f64::max);

        if peak.is_normal() && peak < 0.5 {
            magnitude = peak.log2().ceil().exp2();
        }
    }

    if magnitude != 1. {
        for value in objective.iter_mut().chain(&mut prices) {
            *value /= magnitude;
        }
    }

    for value in system.bounds.iter_mut().chain(&mut x) {
        *value /= scale;
    }

    let rows = problem.row_bounds();
    // Equality multipliers are free. Give the remaining bound slacks
    // and prices a wider initial margin on cold equality models.
    let floor = trial.as_ref().map_or(0.01, |t| {
        if normalize || rows.lower() == rows.upper() {
            t.margin.max(COLD_MARGIN)
        } else {
            t.margin
        }
    });

    // When scaling down large curvature on a small fraction of variables,
    // a unit price floor overwhelms the scaled costs of the linear variables.
    // Keep a wider primal margin and preserve fixed and warm prices.
    let sparse_start = trial.is_some()
        && !normalize
        && problem.num_vars() < 512
        && magnitude > 1.
        && mixed_rows(problem)
        && system
            .hessian
            .as_ref()
            .is_some_and(|q| q.nnz() > 0 && q.nnz() < q.nrows().div_ceil(2));

    let corrector_only =
        sparse_start || (trial.is_some() && !normalize && small_equalities(problem));

    let mut iterate = if sparse_start {
        system.start_with_margins(x, &prices, COLD_MARGIN, 1e-4)
    } else {
        system.warm_start(x, &prices, initial_margin.unwrap_or(floor))
    };

    // Optional PDHG polishing retains its smaller budget.
    let extended = trial
        .as_ref()
        .is_some_and(|t| t.factor_limit > super::direct::TRIAL_VALUES);

    let mut newton = if let Some(options) = &trial {
        let mut newton = NewtonSystem::for_trial(&system, options.factor_limit)?;

        if matches!(options.mode, TrialMode::Regularized) {
            newton.regularize();
        }

        newton
    } else {
        NewtonSystem::new(&system, 1e-7, 1e-9)?
    };

    newton.refine_corrector_only = corrector_only;
    let polish = corrector_only || (system.hessian.is_some() && settings.tolerance <= 1e-8);

    let mut scratch = Products::default();
    let mut columns = None;
    // A loose early iterate can mask a small inconsistency before the
    // displacement settles. Require a tighter check or let PDHG continue.
    let target = settings.tolerance.min(1e-6);
    let mut best = None;
    let mut best_error = if system.hessian.is_some() {
        settings.tolerance
    } else {
        target
    };

    // Try once on the first acceptable face and again closer to the
    // solution, where slack and multiplier magnitudes separate more clearly.
    let mut thresholds = [target, target.min(1e-9)].into_iter().peekable();
    let mut stop = MAX_RELAX_STEPS;
    // Keep the accepted point intact while recycling rejected iterates.
    let mut spare = None;

    for step in 0..MAX_RELAX_STEPS {
        if step >= stop {
            break;
        }

        if settings.expired(start) {
            break;
        }

        if let Some(count) = trial.as_mut().map(|t| &mut *t.steps) {
            if *count >= settings.iteration_limit {
                break;
            }

            *count += 1;
        }

        if newton.step(&mut iterate, &objective).is_none() {
            break;
        }

        let mut point = spare.take().unwrap_or_else(|| Point::zero(problem));
        debug_assert_eq!(point.x.len(), iterate.x.len());
        debug_assert_eq!(point.y.len(), problem.num_rows());

        for (x, v) in point.x.iter_mut().zip(&iterate.x) {
            *x = v * scale;
        }

        point.y.fill(0.);
        system.add_multipliers(&iterate.y, &mut point.y);

        if magnitude != 1. {
            for y in &mut point.y {
                *y *= magnitude;
            }
        }

        scaling.to_original(&mut point.x, &mut point.y);

        for (col, x) in point.x.iter_mut().enumerate() {
            *x = x.clamp(vars.lower()[col], vars.upper()[col]);
        }
        let check = kkt::evaluate(problem, &point.x, &point.y, &mut scratch);
        let error = check.worst();

        if !error.is_finite() {
            break;
        }
        // On large factors, stop at requested accuracy. The caller checks
        // this candidate again in original units before accepting it.
        if extended && error <= settings.tolerance {
            return Some(point);
        }

        if error > target {
            // Only work on rejected LP iterates close to dual feasibility.
            if system.hessian.is_none()
                && check.primal.max(check.gap) <= target
                && check.dual <= target.sqrt()
                && repair_prices(
                    problem,
                    &mut point,
                    columns.get_or_insert_with(|| problem.constraints().transpose()),
                    &mut scratch,
                    target,
                    || settings.expired(start),
                )
            {
                return Some(point);
            }

            // Preserve a verified point while seeking higher accuracy.
            if error < best_error {
                spare = best.replace(point);
                best_error = error;
            } else {
                spare = Some(point);
            }

            continue;
        }
        // Keep the accepted point if a final step fails or is worse.
        // Sparse QPs that delayed refinement can spend one saved step
        // improving a loose result within the original trial budget.
        let extra = if trial.is_some() {
            if polish && error > 1e-13 {
                // A few more predictor-corrector steps close the gap on
                // nearly degenerate faces without fixing an active set.
                4
            } else if error > target * 0.01 && newton.sparse_polish() {
                2
            } else {
                1
            }
        } else if error <= 1e-8 {
            6
        } else {
            12
        };
        stop = stop.min(step + extra);
        let mut trial = (error, point);

        // The active-face correction below solves an LP stationarity system.
        if system.hessian.is_none()
            && thresholds
                .next_if(|&threshold| error <= threshold)
                .is_some()
        {
            let (m, n) = (problem.num_rows(), problem.num_vars());
            let mut face = vec![Side::Free; n + m];

            // Inequalities list rows before variables, the face uses the
            // primal-dual order of the reduced system.
            for (j, lower) in system.active(&iterate) {
                let index = if j < m { n + j } else { j - m };
                face[index] = if lower { Side::Lower } else { Side::Upper };
            }
            if let Some(refined) = refine(
                problem,
                &trial.1,
                &face,
                error.min(best_error),
                settings,
                start,
            ) {
                trial = refined;
            }
        }

        if trial.0 <= best_error {
            best_error = trial.0;
            spare = best.replace(trial.1);

            if best_error <= 2.0 * f64::EPSILON || (polish && best_error <= 1e-13) {
                break;
            }
        } else {
            spare = Some(trial.1);
        }
    }

    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn interior_recovers_equality_prices_after_cost_scaling() {
        let n = 64;
        let problem = Problem::minimize(
            vec![8.; n],
            Csr::from_triplets(1, n, (0..n).map(|j| (0, j, 1.))).unwrap(),
            Bounds::equal_to(vec![3.]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap();

        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };

        let mut steps = 0;
        let point = interior(
            &problem,
            &Point::zero(&problem),
            &settings,
            Instant::now(),
            &mut steps,
            crate::pdlp::direct::TRIAL_VALUES,
        )
        .unwrap();
        let check = kkt::evaluate(&problem, &point.x, &point.y, &mut Products::default());
        assert!(check.worst() <= settings.tolerance);
        assert!((point.y[0] - 8.).abs() <= 1e-6);
        assert!((check.primal_objective - 24.).abs() <= 1e-6);
    }

    #[test]
    fn price_repair_recovers_when_large_prices_round_away_a_projection() {
        let large = 2_f64.powi(30);
        let target = 1e-10;

        for (bounds, sign) in [
            (Bounds::nonnegative(1), 1.),
            (Bounds::at_most(vec![0.]).unwrap(), -1.),
        ] {
            let p = Problem::minimize(
                vec![0.],
                Csr::from_triplets(4, 1, [(0, 0, 1.), (1, 0, 1.), (2, 0, -1.), (3, 0, -1.)])
                    .unwrap(),
                Bounds::equal_to(vec![0.; 4]).unwrap(),
                bounds,
            )
            .unwrap();
            // The four shares of this price difference are each too small
            // to change any stored multiplier.
            let price = sign * large;
            let mut point = Point {
                x: vec![0.],
                y: vec![price, price, price, sign * large.next_down()],
            };
            let mut products = Products::default();
            let before = kkt::evaluate(&p, &point.x, &point.y, &mut products);
            assert!(before.dual > target);
            assert!(repair_prices(
                &p,
                &mut point,
                &p.constraints().transpose(),
                &mut products,
                target,
                || false,
            ));
            let after = kkt::evaluate(&p, &point.x, &point.y, &mut products);
            assert!(after.worst() <= target && after.complementarity <= target);
        }
    }

    #[test]
    fn price_repair_converges_with_opposing_columns() {
        // Reflecting across two opposite normals returns the same price.
        // Oblique normals can also slow down a converging projection.
        for (columns, y) in [
            ([(-1., 0.), (1., 0.), (1., 1.)], vec![0., 1.]),
            ([(-2., -1.), (1., 0.), (-1., 1.)], vec![1., 1.]),
        ] {
            let entries = columns
                .into_iter()
                .enumerate()
                .flat_map(|(j, (a, b))| [(0, j, a), (1, j, b)]);
            let p = Problem::minimize(
                vec![0.; 3],
                Csr::from_triplets(2, 3, entries).unwrap(),
                Bounds::equal_to(vec![0.; 2]).unwrap(),
                Bounds::nonnegative(3),
            )
            .unwrap();
            let mut point = Point { x: vec![0.; 3], y };
            let mut products = Products::default();
            let target = 1e-8;

            assert!(repair_prices(
                &p,
                &mut point,
                &p.constraints().transpose(),
                &mut products,
                target,
                || false,
            ));
            let after = kkt::evaluate(&p, &point.x, &point.y, &mut products);
            assert!(after.worst() <= target && after.complementarity <= target);
        }
    }

    #[test]
    fn price_repair_checks_the_gap_and_the_sign_of_each_row() {
        let p = Problem::minimize(
            vec![1., -1.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap(),
            Bounds::new(vec![2., f64::NEG_INFINITY], vec![f64::INFINITY, 3.]).unwrap(),
            Bounds::free(2),
        )
        .unwrap();
        let columns = p.constraints().transpose();
        let repair = |point: &mut Point| {
            repair_prices(&p, point, &columns, &mut Products::default(), 1e-10, || {
                false
            })
        };

        let mut point = Point {
            x: vec![2., 3.],
            y: vec![-0.1, 0.1],
        };
        assert!(repair(&mut point));
        assert_eq!(point.y, [1., -1.]);
        point.x[0] = 3.;
        point.y.fill(0.);
        assert!(!repair(&mut point));

        // One small unsupported price offsets the entire slack cost.
        let p = Problem::minimize(
            vec![1., -2_f64.powi(-40)],
            Csr::from_triplets(0, 2, []).unwrap(),
            Bounds::free(0),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let check = kkt::evaluate(&p, &[1., 2_f64.powi(40)], &[], &mut Products::default());
        assert_eq!(check.gap, 0.);
        assert_eq!(check.complementarity, 2.);
    }

    #[test]
    fn small_mixed_qp_recovers_active_lower_side() {
        let base = Problem::minimize(
            vec![1., 0.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.)]).unwrap(),
            Bounds::new(vec![1., 0.75], vec![1., f64::INFINITY]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();

        // Both costs put the minimizer at (.75, .25). The second
        // leaves one coordinate linear and has much larger curvature.
        for (entries, prices) in [
            (vec![(0, 0, 0.5), (1, 1, 0.5)], [0.125, 1.25]),
            (vec![(0, 0, 200.)], [0., 151.]),
        ] {
            let p = base
                .clone()
                .with_quadratic(Csr::from_triplets(2, 2, entries).unwrap())
                .unwrap();

            assert_eq!(qp_start(&p, 4, 1e5, 4e5, false), (1., Some(0.001)));

            let mut used = 0;
            let point = interior(
                &p,
                &Point::zero(&p),
                &Settings {
                    tolerance: 1e-9,
                    ..Settings::default()
                },
                Instant::now(),
                &mut used,
                crate::pdlp::direct::TRIAL_VALUES,
            )
            .unwrap();
            assert!((point.x[0] - 0.75).abs() < 1e-8);
            assert!((point.x[1] - 0.25).abs() < 1e-8);
            assert!((point.y[0] - prices[0]).abs() < 1e-6);
            assert!((point.y[1] - prices[1]).abs() < 1e-6);
        }
    }

    #[test]
    fn mixed_qp_recovers_prices_in_original_units() {
        // At x=(1,2), the gradient (1e5,2e5) is the sum of the
        // equality normal and the binding lower normal, each times 1e5.
        let problem = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 1, 1.)]).unwrap(),
            Bounds::new(vec![3., 2.], vec![3., f64::INFINITY]).unwrap(),
            Bounds::free(2),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, 1e5), (1, 1, 1e5)]).unwrap())
        .unwrap();

        let settings = Settings::default();
        let mut steps = 0;
        let point = interior(
            &problem,
            &Point::zero(&problem),
            &settings,
            Instant::now(),
            &mut steps,
            crate::pdlp::direct::TRIAL_VALUES,
        )
        .unwrap();
        let check = kkt::evaluate(&problem, &point.x, &point.y, &mut Products::default());
        assert!(check.worst() <= settings.tolerance);
        assert!(point.y.iter().all(|v| (v / 1e5 - 1.).abs() < 1e-5));
    }

    #[test]
    fn coupled_equality_trials_recover_prices_across_bound_scales() {
        let n = 32;
        let a = Csr::from_triplets(n / 2, n, (0..n).map(|j| (j / 2, j, 1.))).unwrap();
        let q =
            Csr::from_triplets(n, n, (0..n).flat_map(|j| [(j, j, 4.), (j, j ^ 1, 1.)])).unwrap();

        for upper in [1., 1e5] {
            let p = Problem::minimize(
                vec![0.; n],
                a.clone(),
                Bounds::equal_to(vec![1.; n / 2]).unwrap(),
                Bounds::new(vec![0.; n], vec![upper; n]).unwrap(),
            )
            .unwrap()
            .with_quadratic(q.clone())
            .unwrap();

            let (scale, peak, margin) = if upper == 1. {
                (1., 4., 0.2)
            } else {
                (1e5, 4e5, 0.3)
            };
            assert_eq!(
                qp_start(&p, q.nnz(), scale, peak, false),
                (1., Some(margin))
            );
            assert_eq!(qp_start(&p, q.nnz(), scale, peak, true), (peak, None));
            assert_ne!(qp_start(&p, n, scale, peak, false).1, Some(margin));

            let mut steps = 0;
            let point = interior(
                &p,
                &Point::zero(&p),
                &Settings {
                    tolerance: 1e-6,
                    ..Settings::default()
                },
                Instant::now(),
                &mut steps,
                crate::pdlp::direct::TRIAL_VALUES,
            )
            .unwrap();
            assert!(point.x.iter().all(|v| (v - 0.5).abs() < 1e-6));
            assert!(point.y.iter().all(|v| (v - 2.5).abs() < 1e-5));
        }
    }

    #[test]
    fn coupled_qp_polishes_active_bounds_within_the_trial_budget() {
        check_coupled_bounds(32, 1e-6);
        check_coupled_bounds(1024, 1e-8);
    }

    fn check_coupled_bounds(n: usize, tolerance: f64) {
        // Each pair sums to one. The even column's cost pushes it to
        // its lower bound, leaving a row price of four.
        let p = Problem::minimize(
            (0..n)
                .map(|j| if j % 2 == 0 { 4. + j as f64 } else { 0. })
                .collect(),
            Csr::from_triplets(n / 2, n, (0..n).map(|j| (j / 2, j, 1.))).unwrap(),
            Bounds::equal_to(vec![1.; n / 2]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap()
        .with_quadratic(
            Csr::from_triplets(n, n, (0..n).flat_map(|j| [(j, j, 4.), (j, j ^ 1, 1.)])).unwrap(),
        )
        .unwrap();
        assert!(cold_qp(&p));

        let run = |iteration_limit| {
            let settings = Settings {
                tolerance,
                iteration_limit,
                ..Settings::default()
            };

            let mut steps = 0;
            let point = interior(
                &p,
                &Point::zero(&p),
                &settings,
                Instant::now(),
                &mut steps,
                crate::pdlp::direct::TRIAL_VALUES,
            )?;
            assert!(steps <= iteration_limit);
            let error = kkt::evaluate(&p, &point.x, &point.y, &mut Products::default()).worst();
            Some((steps, error))
        };
        let (first, error) = (1..=MAX_RELAX_STEPS as u64).find_map(run).unwrap();
        let (steps, polished) = run(u64::MAX).unwrap();
        assert!(steps <= first + 3);
        assert!(
            polished <= error && polished < 1e-13,
            "{error:e} {polished:e}"
        );
    }

    #[test]
    fn quadratic_newton_directions_include_curvature_and_respect_limits() {
        // The off-diagonal term couples the coordinates. At (1, 2) the
        // signed gradient is (1, 1), the price of x + y >= 3.
        for sign in [1.0, -1.0] {
            for equality in [false, true] {
                let make = if sign > 0.0 {
                    Problem::minimize
                } else {
                    Problem::maximize
                };

                let rows = if equality {
                    Bounds::equal_to(vec![3.0])
                } else {
                    Bounds::new(vec![3.0], vec![f64::INFINITY])
                }
                .unwrap();

                let problem = make(
                    vec![-3.0 * sign, -4.0 * sign],
                    Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)]).unwrap(),
                    rows,
                    Bounds::free(2),
                )
                .unwrap()
                .with_quadratic(
                    Csr::from_triplets(
                        2,
                        2,
                        [
                            (0, 0, 2.0 * sign),
                            (1, 1, 2.0 * sign),
                            (0, 1, sign),
                            (1, 0, sign),
                        ],
                    )
                    .unwrap(),
                )
                .unwrap();

                let center = Point::zero(&problem);
                let opts = Settings {
                    tolerance: 1e-9,
                    ..Settings::default()
                };

                let ordinary = crate::pdlp::direct::TRIAL_VALUES;

                for budget in [ordinary, 2 * ordinary] {
                    let run = |steps: &mut u64| {
                        interior(&problem, &center, &opts, Instant::now(), steps, budget)
                    };

                    let mut steps = opts.iteration_limit;
                    assert!(run(&mut steps).is_none());
                    steps = 0;
                    let point = run(&mut steps).unwrap();
                    assert!(steps > 0 && steps <= opts.iteration_limit);
                    assert!((point.x[0] - 1.0).abs() < 1e-7);
                    assert!((point.x[1] - 2.0).abs() < 1e-7);
                    assert!((point.y[0] - 1.0).abs() < 1e-7);
                }
            }
        }
    }

    #[test]
    fn sparse_trial_keeps_the_first_acceptable_point_when_budget_runs_out() {
        let n = 512;
        let p = Problem::minimize(
            vec![1.; n],
            Csr::from_triplets(1, n, (0..n).map(|j| (0, j, 1.))).unwrap(),
            Bounds::at_most(vec![10.]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, [(0, 0, 1.)]).unwrap())
        .unwrap();

        let run = |iteration_limit| {
            let settings = Settings {
                iteration_limit,
                tolerance: 1e-6,
                ..Settings::default()
            };

            let mut steps = 0;
            let point = interior(
                &p,
                &Point::zero(&p),
                &settings,
                Instant::now(),
                &mut steps,
                crate::pdlp::direct::TRIAL_VALUES,
            )?;
            let check = kkt::evaluate(&p, &point.x, &point.y, &mut Products::default());
            assert!(check.worst() <= settings.tolerance);
            assert!(steps <= iteration_limit);

            Some((steps, check.worst()))
        };
        let (first, error) = (1..=MAX_RELAX_STEPS as u64).find_map(run).unwrap();
        let (steps, polished) = run(u64::MAX).unwrap();
        assert!(steps <= first + 1);
        assert!(polished <= error);
    }

    #[test]
    fn a_trial_stops_at_its_first_point_within_tolerance() {
        // Each column ends at the bound its cost favors and the row stays
        // slack. With no free column the face correction cannot end the
        // trial early. The optimum takes the four negative costs.
        let cols = 8;
        let costs = (0..cols)
            .map(|j| {
                if j % 2 == 0 {
                    1.0 + j as f64
                } else {
                    -1.0 - j as f64
                }
            })
            .collect();

        let entries = (0..cols).map(|j| (0, j, 1.0 + 0.5 * j as f64));
        let problem = Problem::minimize(
            costs,
            Csr::from_triplets(1, cols, entries).unwrap(),
            Bounds::at_most(vec![1e3]).unwrap(),
            Bounds::new(vec![0.0; cols], vec![1.0; cols]).unwrap(),
        )
        .unwrap();
        let center = Point::zero(&problem);
        let tolerance = 1e-6;

        let run = |limit, margin| {
            let settings = Settings {
                tolerance,
                iteration_limit: limit,
                ..Settings::default()
            };

            let mut steps = 0;
            let point = interior_with_margin(
                &problem,
                &center,
                &settings,
                Instant::now(),
                &mut steps,
                crate::pdlp::direct::TRIAL_VALUES,
                margin,
            );
            (point, steps)
        };

        for margin in [0.01, 0.2] {
            // The caller checks only the tolerance, so any later step is wasted.
            let fewest = (1..=MAX_RELAX_STEPS as u64)
                .find(|&limit| run(limit, margin).0.is_some())
                .expect("the trial converges");

            let (point, steps) = run(u64::MAX, margin);
            assert_eq!(steps, fewest);

            let point = point.expect("an unlimited trial converges");
            let check = kkt::evaluate(&problem, &point.x, &point.y, &mut Products::default());
            assert!(check.worst() <= tolerance);
            assert!((check.primal_objective + 20.0).abs() <= 1e-4);
        }
    }

    #[test]
    fn refine_recovers_a_vertex_despite_redundant_active_rows() {
        // Minimize x - z with x + z = 3 repeated at two scales, z <= 2.
        // Only the sum of the equality prices is determined (after scaling).
        let problem = Problem::minimize(
            vec![1., -1.],
            Csr::from_triplets(
                3,
                2,
                [(0, 0, 1.), (0, 1, 1.), (1, 0, 2.), (1, 1, 2.), (2, 0, 1.)],
            )
            .unwrap(),
            Bounds::new(vec![3., 6., 0.], vec![3., 6., f64::INFINITY]).unwrap(),
            Bounds::new(vec![0., 0.], vec![f64::INFINITY, 2.]).unwrap(),
        )
        .unwrap();

        let point = Point {
            x: vec![1.1, 1.9],
            y: vec![0.2, 0.3, 0.01],
        };

        let face = [
            Side::Free,
            Side::Upper,
            Side::Lower,
            Side::Lower,
            Side::Free,
        ];
        let (error, refined) = refine(
            &problem,
            &point,
            &face,
            1e-4,
            &Settings::default(),
            Instant::now(),
        )
        .unwrap();
        assert!(error < 1e-14);
        assert!((refined.x[0] - 1.).abs() < 1e-14);
        assert_eq!(refined.x[1], 2.);
        assert_eq!(refined.y[2], 0.);
        assert!((refined.y[0] + 2. * refined.y[1] - 1.).abs() < 1e-14);
    }

    #[test]
    fn relaxing_the_face_releases_a_wrongly_active_bound() {
        let problem = Problem::maximize(
            vec![1.0, 2.0],
            Csr::from_triplets(1, 2, [(0, 0, 2.0), (0, 1, 2.0)]).unwrap(),
            Bounds::new(vec![2.0], vec![8.0]).unwrap(),
            Bounds::new(vec![0.0, 0.0], vec![3.0, 3.0]).unwrap(),
        )
        .unwrap();
        let (scaling, _) = Scaling::new(
            problem.constraints(),
            problem.row_bounds(),
            problem.objective(),
            &[],
        );

        let candidate = Point {
            x: vec![3.0, 1.0],
            y: vec![-0.5],
        };

        let mut products = Products::default();
        kkt::evaluate(&problem, &candidate.x, &candidate.y, &mut products);
        let polished = relax_face(
            &problem,
            &candidate,
            &products,
            &scaling,
            &Settings::default(),
            Instant::now(),
            None,
        )
        .expect("the better vertex releases x0");
        assert!((polished.x[0] - 1.0).abs() < 1e-3);
        assert!((polished.x[1] - 3.0).abs() < 1e-3);
        assert!((polished.y[0] + 0.5).abs() < 1e-3);
    }
}
