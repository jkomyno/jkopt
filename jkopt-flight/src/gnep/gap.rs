//! Bound improvements from the original QP rows and prices. The QPs in the
//! inner maximization are independent, so each column belongs to one player.

use jkopt::{Problem, Solution, Status};

use super::{CLEARANCE_BUFFER, Controller, Error, FEASIBILITY, Game, Report, Role, Rollout};

impl<const D: usize> Controller<D> {
    pub(super) fn bounds(
        &self,
        joint: &Solution,
        players: &Solution,
        trajectory: &Rollout<D>,
        rounds: usize,
        iterations: u64,
    ) -> Result<Report, Error> {
        let n = trajectory.costs.len();
        let effort = self.game.effort;
        let inner = self.players.problem();
        let mut gains = errors(&self.game, Role::Players, inner, &joint.x, &players.y)?;
        let outer = errors(
            &self.game,
            Role::Joint,
            self.joint.problem(),
            &joint.x,
            &joint.y,
        )?[0];

        // For each player compute J_i(u) − J_i(v_i, u_{−i}) from the
        // change in its own latent state. The initial state cancels.
        let mut improvement = 0.;
        let mut mismatch = 0.;

        for (j, (&u, &v)) in joint.x.iter().zip(&players.x).enumerate() {
            let axis = j % (3 * D);
            let weight = if axis < 2 * D {
                let i = j / (3 * D) % n;
                let state = trajectory.states[j / (3 * D * n) + 1][i];
                let actual = if axis < D {
                    state.position[axis] - self.game.goals[i][axis]
                } else {
                    state.velocity[axis - D]
                };

                let expected = u + inner.objective()[j];

                if (actual - expected).abs() > FEASIBILITY {
                    return Err(Error::Numerical);
                }
                mismatch += 0.5 * ((actual - expected) * (actual + expected)).abs();
                1.
            } else {
                effort
            };
            improvement += (u - v) * (0.5 * weight * (u + v) + inner.objective()[j]);
        }

        let alpha = self.game.alpha;
        let total = trajectory.costs.iter().sum::<f64>();
        let roundoff = mismatch + f64::EPSILON * joint.x.len() as f64 * total;
        let base = alpha * total;
        let upper = base + (1. - alpha) * gains.iter().sum::<f64>() + roundoff;
        let lower = base + (1. - alpha) * improvement - outer - roundoff;
        let saddle_gap = (upper - lower).max(outer);

        if !lower.is_finite()
            || !upper.is_finite()
            || !saddle_gap.is_finite()
            || !roundoff.is_finite()
            || roundoff >= self.options.tolerance
        {
            return Err(Error::Numerical);
        }

        for gain in &mut gains {
            *gain += roundoff;
        }
        let residual = gains.iter().copied().fold(0., f64::max);
        Ok(Report {
            rounds,
            iterations,
            constrained_check: false,
            roundoff,
            residual,
            gains,
            saddle_gap,
            lower: lower.min(upper),
            upper,
        })
    }

    /// The box is a superset of every feasible switch. Only tighten its
    /// bound when needed. This changes neither response map nor the value.
    pub(super) fn check_deviations(
        &mut self,
        start: &[f64],
        x: &[f64],
        report: &mut Report,
    ) -> Result<(), Error> {
        let solver = match &mut self.deviations {
            Some(solver) => solver,
            slot @ None => slot.insert(
                self.game
                    .session(Role::FeasibleDeviations, self.options.settings())?,
            ),
        };
        self.game.deviation_limits(solver, start, x)?;
        solver
            .set_objective(self.players.problem().objective().to_vec())
            .map_err(|_| Error::Numerical)?;
        let response = solver.solve();

        if response.status != Status::Optimal {
            return Err(Error::Qp(response.status));
        }

        let constrained = errors(
            &self.game,
            Role::FeasibleDeviations,
            solver.problem(),
            x,
            &response.y,
        )?;

        for (gain, bound) in report.gains.iter_mut().zip(constrained) {
            *gain = gain.min(bound + report.roundoff);
        }
        report.residual = report.gains.iter().copied().fold(0., f64::max);
        report.iterations += response.iterations;
        report.constrained_check = true;
        Ok(())
    }
}

/// For any feasible displacement d the decrease is at most the row
/// complementarity plus −gᵀd − dᵀMd/2, with g = Qx + c − Aᵀy and M ≤ Q.
/// Maximizing over the remaining box separates by coordinate.
fn errors<const D: usize>(
    game: &Game<D>,
    role: Role,
    problem: &Problem,
    x: &[f64],
    prices: &[f64],
) -> Result<Vec<f64>, Error> {
    let (players, curvature) = match role {
        Role::Joint => (1, 1. - 2. * game.coupling),
        Role::Players | Role::FeasibleDeviations => (game.goals.len(), 1.),
    };

    let q = problem.quadratic().ok_or(Error::Numerical)?;

    let mut bounds = vec![0.; players];
    let mut g = problem.objective().to_vec();

    for (j, value) in g.iter_mut().enumerate() {
        let (cols, coefficients) = q.row(j);

        for (&col, &a) in cols.iter().zip(coefficients) {
            *value = a.mul_add(x[col as usize], *value);
        }
    }

    let rows = problem.row_bounds();

    for (i, &price) in prices.iter().enumerate() {
        if !price.is_finite() {
            return Err(Error::Numerical);
        }
        let mut b = if price > 0. {
            rows.lower()[i]
        } else {
            rows.upper()[i]
        };

        if !b.is_finite() || price == 0. {
            continue;
        }
        // Price clearance against the original (or a weaker) requirement.
        if role == Role::Joint && rows.lower()[i] != rows.upper()[i] {
            b -= CLEARANCE_BUFFER;
        }
        let (cols, coefficients) = problem.constraints().row(i);
        let mut slack = -b;

        for (&col, &a) in cols.iter().zip(coefficients) {
            let j = col as usize;
            slack = a.mul_add(x[j], slack);
        }
        if !slack.is_finite() {
            return Err(Error::Numerical);
        }
        // Interior-point solvers can leave small positive prices on
        // inactive inequalities. Zero is also a valid multiplier.
        if rows.lower()[i] != rows.upper()[i]
            && slack.abs() > f64::EPSILON.sqrt()
            && price.abs() < f64::EPSILON.sqrt()
        {
            continue;
        }
        for (&col, &a) in cols.iter().zip(coefficients) {
            let j = col as usize;
            g[j] = a.mul_add(-price, g[j]);
        }
        bounds[cols[0] as usize / (3 * D) % players] += (price * slack).max(0.);
    }

    let vars = problem.var_bounds();

    for (j, gradient) in g.into_iter().enumerate() {
        let mu = if j % (3 * D) < 2 * D {
            curvature
        } else {
            game.effort
        };

        let d = (-gradient / mu).clamp(vars.lower()[j] - x[j], vars.upper()[j] - x[j]);
        let reduction = -d * (gradient + 0.5 * mu * d);

        if !reduction.is_finite() {
            return Err(Error::Numerical);
        }
        bounds[j / (3 * D) % players] += reduction.max(0.);
    }

    if bounds.iter().any(|b| !b.is_finite()) {
        return Err(Error::Numerical);
    }

    Ok(bounds)
}
