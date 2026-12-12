//! Recover a separating ray when a displacement still prices an infinite bound.
//! Relax every finite inequality with one shared violation variable t.
//! A small cost perturbation encourages strict signs on one-sided columns.
//! Only a ray verified against the unperturbed problem can end the solve.

use super::direct::interior::{Inequalities, Iterate, Mode, NewtonSystem};
use super::{Certificate, Instant, Problem, Settings, certificate};

const MAX_STEPS: usize = 80;
const MAX_ORDER: usize = 32_768;
const MAX_NONZEROS: usize = 250_000;

pub(super) fn recover(
    problem: &Problem,
    settings: &Settings,
    start: Instant,
) -> Option<Certificate> {
    let expired = || {
        settings
            .time_limit
            .is_some_and(|limit| start.elapsed() >= limit)
    };

    if expired()
        || problem.num_vars().checked_add(problem.num_rows())? > MAX_ORDER
        || problem.constraints().nnz() > MAX_NONZEROS
    {
        return None;
    }
    let system = Inequalities::new(problem, Mode::PhaseOne)?;
    let (n, m) = (system.matrix.ncols(), system.matrix.nrows());

    if m == 0 || n + m > MAX_ORDER {
        return None;
    }

    let mut objective = vec![0.0; n];
    objective[n - 1] = 1.0;
    let vars = problem.var_bounds();
    // A large primal shift can erase the sign margin on an ill-conditioned
    // orthant. Mixed boxes need more regularization for the free columns.
    let orthant = vars
        .lower()
        .iter()
        .zip(vars.upper())
        .all(|(lo, hi)| lo.is_infinite() != hi.is_infinite());
    let (tilt, primal_shift) = if orthant {
        (1e-12, 1e-15)
    } else {
        (1e-14, 1e-7)
    };

    for ((cost, lo), hi) in objective.iter_mut().zip(vars.lower()).zip(vars.upper()) {
        if lo.is_finite() {
            *cost = -tilt;
        } else if hi.is_finite() {
            *cost = tilt;
        }
    }

    let reduction = super::presolve::propagate(problem, None, expired);
    let price_box = match &reduction {
        super::presolve::Reduction::Tightened(bounds) => bounds,
        _ => vars,
    };

    let mut state = Iterate {
        x: vec![0.0; n],
        slack: vec![1.0; m],
        y: vec![1.0 / m as f64; m],
    };

    let mut newton = NewtonSystem::new(&system, primal_shift, 1e-7)?;

    for _ in 0..MAX_STEPS {
        if expired() {
            return None;
        }

        let mu = newton.step(&mut state, &objective)?;
        let ray = system.multipliers(&state.y, problem.num_rows());

        if let Some(proof) = certificate::farkas(problem, price_box, ray) {
            return Some(proof);
        }

        if mu < 1e-24 {
            break;
        }
    }
    None
}
