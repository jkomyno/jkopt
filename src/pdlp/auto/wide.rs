//! Remove dominated variables before a wide separable QP trial.

use super::{Instant, Point, Problem, Settings};
use crate::{Bounds, Csr};

pub(super) fn candidate(p: &Problem) -> bool {
    let n = p.num_vars();
    (1..=64).contains(&p.num_rows())
        && n >= 8 * p.num_rows()
        && n <= 16384
        && p.constraints().nnz() >= n * p.num_rows().div_ceil(2)
        && p.quadratic().is_some_and(|q| q.nnz() <= n)
}

// Moving a nonnegative coordinate to zero decreases a separable
// nondecreasing cost and must relax every finite side of every row.
// Retain row indices and prices so recovery only scatters the primal.
fn reduce(p: &Problem) -> Option<(Problem, Vec<usize>)> {
    let q = p.quadratic()?;
    let vars = p.var_bounds();
    let rows = p.row_bounds();
    let sign = p.sense().sign();
    let mut keep: Vec<_> = p
        .objective()
        .iter()
        .enumerate()
        .map(|(j, c)| vars.lower()[j] != 0. || sign * c < 0.)
        .collect();

    for j in 0..p.num_vars() {
        if q.row(j).0.iter().any(|&col| col as usize != j) {
            return None;
        }
    }
    for i in 0..p.num_rows() {
        let (cols, values) = p.constraints().row(i);

        for (&j, &a) in cols.iter().zip(values) {
            if (a > 0. && rows.lower()[i].is_finite()) || (a < 0. && rows.upper()[i].is_finite()) {
                keep[j as usize] = true;
            }
        }
    }

    let columns: Vec<_> = (0..p.num_vars()).filter(|&j| keep[j]).collect();
    let n = columns.len();

    if n == 0 || n > p.num_vars() / 2 {
        return None;
    }
    let mut index = vec![0; p.num_vars()];

    for (k, &j) in columns.iter().enumerate() {
        index[j] = k;
    }

    let mut entries = Vec::new();

    for i in 0..p.num_rows() {
        let (cols, values) = p.constraints().row(i);

        for (&j, &v) in cols.iter().zip(values) {
            if keep[j as usize] {
                entries.push((i, index[j as usize], v));
            }
        }
    }

    let gather = |v: &[f64]| columns.iter().map(|&j| v[j]).collect::<Vec<_>>();
    let diag = columns
        .iter()
        .enumerate()
        .filter_map(|(k, &j)| q.row(j).1.first().map(|v| (k, k, sign * v)));

    let small = Problem::minimize(
        columns.iter().map(|&j| sign * p.objective()[j]).collect(),
        Csr::from_triplets(p.num_rows(), n, entries).ok()?,
        rows.clone(),
        Bounds::new(gather(vars.lower()), gather(vars.upper())).ok()?,
    )
    .ok()?
    .with_quadratic(Csr::from_triplets(n, n, diag).ok()?)
    .ok()?;

    Some((small, columns))
}

pub(super) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    steps: &mut u64,
) -> Option<Point> {
    if settings.expired(start) || settings.iteration_limit < 2 {
        return None;
    }

    let (small, columns) = reduce(p)?;
    let mut opts = settings.clone();
    opts.iteration_limit /= 2;
    // Keep headroom for the original dual residual after scattering.
    opts.tolerance = opts.tolerance.min(1e-9);
    opts.time_limit = opts.time_limit.map(|t| t / 2);
    let point = crate::pdlp::boost::interior(
        &small,
        &Point::zero(&small),
        &opts,
        start,
        steps,
        crate::pdlp::direct::TRIAL_VALUES,
    )?;

    let mut x = vec![0.; p.num_vars()];

    for (&j, v) in columns.iter().zip(point.x) {
        x[j] = v;
    }
    Some(Point { x, y: point.y })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Solver, Status};

    #[test]
    fn zeroing_must_relax_both_row_sides_and_preserve_signed_prices() {
        let n = 16;
        let entries = [(0, 0, 1.), (1, 1, 1.)]
            .into_iter()
            .chain((2..n).flat_map(|j| [(0, j, 1.), (1, j, -1.)]));

        let mut costs = vec![0.; n];
        costs[0] = 3.;
        let mut p = Problem::maximize(
            costs,
            Csr::from_triplets(2, n, entries).unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY, 2.], vec![1., f64::INFINITY]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|i| (i, i, -1.))).unwrap())
        .unwrap();
        assert_eq!(reduce(&p).unwrap().1, [0, 1]);
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!(matches!(solver.backend, crate::pdlp::Backend::Auto));
        assert!((result.y[0] - 2.).abs() < 1e-6);
        assert!((result.y[1] + 2.).abs() < 1e-6);
        assert!(result.x[2..].iter().all(|&x| x == 0.));

        let mut costs = vec![0.; n];
        costs[2] = 10.;
        solver.set_objective(costs).unwrap();
        let edited = solver.solve();
        assert_eq!(edited.status, Status::Optimal);
        assert!(matches!(solver.backend, crate::pdlp::Backend::Auto));
        assert!((edited.x[2] - 1.).abs() < 1e-5);

        let coupled = (0..n)
            .map(|i| (i, i, -1.))
            .chain([(2, 3, 0.5), (3, 2, 0.5)]);
        p.set_quadratic(Csr::from_triplets(n, n, coupled).unwrap())
            .unwrap();
        assert!(reduce(&p).is_none());
    }
}
