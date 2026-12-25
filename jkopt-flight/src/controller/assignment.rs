use super::{Budget, Error, Model, Scenario, State, difference, dot};
use jkopt::{Bounds, Csr, Precision, Settings, Solver, Status};

fn reach(model: Model, state: State, horizon: usize) -> f64 {
    // Ignoring drag and turns gives an upper bound on the distance forgone by holding.
    let mut speed = state.speed;
    let mut distance = 0.;

    for _ in 0..horizon {
        speed = (speed + model.dt * model.max_thrust).min(model.max_speed);
        distance += model.dt * speed;
    }
    distance
}

pub(super) fn assign(
    model: Model,
    states: &[State],
    paths: &[Scenario],
    budget: &Budget<'_>,
) -> Result<Vec<Option<usize>>, Error> {
    let n = states.len();
    let m = paths[0].positions[0].len();

    if m == 0 {
        return Ok(vec![None; n]);
    }

    if n == 1 && m == 1 {
        return Ok(vec![Some(0)]);
    }

    let invalid = Error::Invalid("assignment");
    let slack = if n == m { 0 } else { n.max(m) };
    let pairs = n.checked_mul(m).ok_or_else(|| invalid.clone())?;
    let size = pairs
        .checked_add(slack)
        .filter(|&s| s <= u32::MAX as usize / 2)
        .ok_or_else(|| invalid.clone())?;
    let mut costs = Vec::with_capacity(size);

    for agent in states {
        for j in 0..m {
            let cost = paths
                .iter()
                .map(|s| {
                    let d = difference(agent.position, s.positions[0][j]);
                    dot(d, d)
                })
                .fold(0., f64::max);
            costs.push(cost);
        }
    }

    if n > m {
        let horizon = paths[0].positions.len();
        costs.extend(states.iter().map(|&s| reach(model, s, horizon).powi(2)));
    } else {
        costs.resize(size, 0.);
    }

    let first = if n > m { 0 } else { n };
    let entries = (0..pairs)
        .flat_map(|k| [(k / m, k, 1.), (n + k % m, k, 1.)])
        .chain((0..slack).map(|k| (first + k, pairs + k, 1.)));
    let matrix = Csr::from_triplets(n + m, size, entries).map_err(|_| invalid.clone())?;
    let rows = Bounds::equal_to(vec![1.; n + m]).map_err(|_| invalid.clone())?;
    let problem = jkopt::Problem::minimize(costs, matrix, rows, Bounds::nonnegative(size))
        .map_err(|_| invalid.clone())?;

    let solution = Solver::new_auto(
        &problem,
        Settings {
            precision: Precision::F64,
            tolerance: 1e-9,
            time_limit: budget.remaining()?,
            control: budget.settings.control.clone(),
            ..Settings::default()
        },
    )
    .map_err(|_| invalid)?
    .solve();

    if solution.status != Status::Optimal {
        return Err(Error::Assignment(solution.status));
    }

    decode(n, m, &solution.x[..pairs], &solution.x[pairs..])
}

fn decode(n: usize, m: usize, pairs: &[f64], slack: &[f64]) -> Result<Vec<Option<usize>>, Error> {
    let integral = |x: f64, expected: bool| (x - f64::from(expected)).abs() <= 1e-6;
    let failed = Error::Assignment(Status::NumericalError);

    let mut used = vec![false; m];
    let mut roles = Vec::with_capacity(n);

    for (i, row) in pairs.chunks_exact(m).enumerate() {
        let role = row.iter().position(|&x| x > 0.5);

        if row
            .iter()
            .enumerate()
            .any(|(j, &x)| !integral(x, role == Some(j)))
            || (n > m && !integral(slack[i], role.is_none()))
        {
            return Err(failed);
        }

        if let Some(j) = role {
            if used[j] {
                return Err(failed);
            }
            used[j] = true;
        }
        roles.push(role);
    }

    if used.iter().filter(|&&b| b).count() != n.min(m)
        || (m > n
            && slack
                .iter()
                .zip(used)
                .any(|(&s, taken)| !integral(s, !taken)))
    {
        return Err(failed);
    }

    Ok(roles)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_fractional_and_duplicate_matches_or_inconsistent_slack() {
        for x in [
            [1., 0., 1., 0.],
            [0.6, 0.4, 0.4, 0.6],
            [1., 0., 0., f64::NAN],
        ] {
            assert!(decode(2, 2, &x, &[]).is_err());
        }

        assert!(decode(1, 2, &[1., 0.], &[0., 0.]).is_err());
        assert!(decode(2, 1, &[1., 0.], &[1., 0.]).is_err());
    }
}
