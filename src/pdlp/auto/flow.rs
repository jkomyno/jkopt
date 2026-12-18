//! Active lower bounds in separable quadratic flows with disposal arcs.

use super::{Instant, Point, Problem, Settings, kkt};
use crate::pdlp::direct::Factorization;
use faer::sparse::Triplet;

pub(super) fn candidate(p: &Problem) -> bool {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints();
    let rows = p.row_bounds();

    (128..=16_384).contains(&m)
        && (m..=4 * m).contains(&n)
        && (n + 1..2 * n).contains(&a.nnz())
        && p.quadratic()
            .is_some_and(|q| (n / 2..=n).contains(&q.nnz()))
        && rows.lower() == rows.upper()
        && rows.lower().iter().all(|v| v.is_finite())
        && p.var_bounds().upper().iter().all(|&v| v == f64::INFINITY)
        && a.values().iter().all(|v| v.abs() == 1.)
}

pub(super) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints().transpose();
    let q = p.quadratic()?;
    let sign = p.sense().sign();
    let lower = p.var_bounds().lower();

    let mut exits = vec![false; m];
    let mut inverse = Vec::with_capacity(n);
    let mut peak = 0.0_f64;

    for j in 0..n {
        let (rows, vals) = a.row(j);

        match vals {
            [1.] => exits[rows[0] as usize] = true,
            [u, v] if *u == -*v => (),
            _ => return None,
        }

        let d = match q.row(j) {
            ([i], [d]) if *i as usize == j && sign * d > 0. => sign * d,
            ([], []) if rows.len() == 1 && p.objective()[j] == 0. => 0.,
            _ => return None,
        };
        peak = peak.max(d);
        inverse.push(d);
    }

    // A small positive cost selects a split among equivalent free exits.
    // Acceptance always uses the unperturbed model.
    for d in &mut inverse {
        *d = if *d == 0. { 1e12 / peak } else { d.recip() };

        if !d.is_normal() {
            return None;
        }
    }

    // Nodes with an exit can dispose of surplus locally. Try clamping
    // arcs from such nodes into the interior, then revise from prices.
    let mut active = vec![false; n];

    for (j, bound) in active.iter_mut().enumerate() {
        let (rows, vals) = a.row(j);

        if let [i, k] = rows {
            let from = exits[*i as usize];
            let to = exits[*k as usize];
            *bound = lower[j].is_finite() && from != to && (vals[0] > 0.) == from;
        }
    }

    let mut x = vec![0.; n];

    let mut y = vec![0.; m];

    let mut diagonal = vec![0.; m];
    let mut entries = Vec::with_capacity(n + m);
    let mut products = kkt::Products::default();

    for step in 0..6 {
        if *used >= settings.iteration_limit / 4
            || settings.expired(start)
            || settings
                .time_limit
                .is_some_and(|limit| start.elapsed() >= limit / 4)
        {
            return None;
        }

        *used += 1;
        settings.report(*used);

        y.copy_from_slice(p.row_bounds().lower());
        entries.clear();
        diagonal.fill(0.);

        // Free arcs have x = D (Aᵀy - c). Assemble A D Aᵀ directly
        // from arc endpoints, omitting columns fixed at their lower side.
        for j in 0..n {
            let (rows, vals) = a.row(j);
            let d = if active[j] { 0. } else { inverse[j] };
            let base = if active[j] {
                lower[j]
            } else {
                -sign * p.objective()[j] * d
            };

            for (&i, &v) in rows.iter().zip(vals) {
                y[i as usize] -= v * base;
                diagonal[i as usize] += d;
            }

            if d > 0.
                && let [i, k] = rows
            {
                entries.push(Triplet::new(*i as usize, *k as usize, -d));
            }
        }
        for (i, &d) in diagonal.iter().enumerate() {
            entries.push(Triplet::new(i, i, d));
        }
        let Ok(mut factor) = Factorization::factor(m, &entries) else {
            // The initial guess can disconnect an entire component from
            // all exits. Retry once with every arc free. Both attempts
            // consume the ordinary time and iteration budgets.
            if step == 0 && active.contains(&true) {
                active.fill(false);
                continue;
            }
            return None;
        };
        factor.solve_in_place(&mut y);

        let mut changed = false;

        for j in 0..n {
            let free = inverse[j] * (a.row_dot(j, &y) - sign * p.objective()[j]);

            if !free.is_finite() {
                return None;
            }
            x[j] = if active[j] { lower[j] } else { free };
            let next = free < lower[j];
            changed |= next != active[j];
            active[j] = next;
        }
        if kkt::evaluate(p, &x, &y, &mut products).worst() <= settings.tolerance {
            return Some(Point { x, y });
        }

        if !changed {
            break;
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Solver, Status};

    #[test]
    fn parallel_arcs_recover_after_a_singular_price_system() {
        for isolated in [false, true] {
            // A pair of parallel arcs carries two units. With an exit at
            // the first node, clamping both isolates the second node.
            // A separate exit leaves the arcs free from the start, but
            // the free system is singular and needs the direct fallback.
            let groups = 64;
            let n = 3 * groups;
            let stride = if isolated { 3 } else { 2 };
            let m = stride * groups;
            let entries = (0..groups).flat_map(|k| {
                let i = stride * k;
                let j = 3 * k;
                let exit = if isolated { i + 2 } else { i };
                [
                    (i, j, 1.),
                    (i + 1, j, -1.),
                    (i, j + 1, 1.),
                    (i + 1, j + 1, -1.),
                    (exit, j + 2, 1.),
                ]
            });

            let rhs = if isolated {
                [2., -2., 1.].repeat(groups)
            } else {
                [3., -2.].repeat(groups)
            };

            let p = Problem::maximize(
                vec![0.; n],
                Csr::from_triplets(m, n, entries).unwrap(),
                Bounds::equal_to(rhs).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap()
            .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|j| (j, j, -1.))).unwrap())
            .unwrap();

            assert!(candidate(&p));
            let short = Settings {
                iteration_limit: 4,
                ..Settings::default()
            };

            let mut spent = 0;
            assert!(solve(&p, &short, Instant::now(), &mut spent).is_none());
            assert_eq!(spent, 1);

            let mut used = 0;
            let point = solve(&p, &Settings::default(), Instant::now(), &mut used);
            assert_eq!(point.is_none(), isolated);
            let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
            let solution = solver.solve();
            assert_eq!(solution.status, Status::Optimal);

            if isolated {
                assert!(solution.iterations > used);
            } else {
                assert_eq!(solution.iterations, 2);
            }

            assert!(solution.x.iter().all(|v| (v - 1.).abs() < 1e-5));
        }
    }

    #[test]
    fn free_arcs_allow_reverse_flow_and_unpenalized_exits() {
        let groups = 64;
        let n = 2 * groups;
        let entries = (0..groups).flat_map(|k| {
            let i = 2 * k;
            [(i, i, 1.), (i + 1, i, -1.), (i, i + 1, 1.)]
        });

        let p = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(n, n, entries).unwrap(),
            Bounds::equal_to([1., 2.].repeat(groups)).unwrap(),
            Bounds::free(n),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (0..n).step_by(2).map(|j| (j, j, 1.))).unwrap())
        .unwrap();

        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let solution = solver.solve();
        assert_eq!(solution.status, Status::Optimal);
        assert_eq!(solution.iterations, 1);

        for &[arc, exit] in solution.x.as_chunks::<2>().0 {
            assert!((arc + 2.).abs() < 1e-8);
            assert!((exit - 3.).abs() < 1e-8);
        }
    }

    #[test]
    fn release_an_arc_between_two_exits_and_recover_original_prices() {
        // Each component sends one unit through the middle node.
        // Clamping the first arc is feasible but costs an extra two units.
        let groups = 48;
        let n = 4 * groups;
        let m = 3 * groups;
        let columns = (0..groups).flat_map(|k| {
            let i = 3 * k;
            let j = 4 * k;
            [
                (i, j, 1.),
                (i + 1, j, -1.),
                (i + 1, j + 1, 1.),
                (i + 2, j + 1, -1.),
                (i, j + 2, 1.),
                (i + 2, j + 3, 1.),
            ]
        });

        let p = Problem::minimize(
            [-1., -1., -1., -2.].repeat(groups),
            Csr::from_triplets(m, n, columns).unwrap(),
            Bounds::equal_to([2., 0., 1.].repeat(groups)).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|j| (j, j, 1.))).unwrap())
        .unwrap();
        assert!(candidate(&p));
        let mut used = 0;
        let point = solve(&p, &Settings::default(), Instant::now(), &mut used).unwrap();
        assert_eq!(used, 2);
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.iterations, used);
        assert_eq!(result.x, point.x);
        assert!(result.y.iter().all(|v| v.abs() < 1e-10));

        for (x, c) in result.x.iter().zip(p.objective()) {
            assert!((x + c).abs() < 1e-10);
        }

        let short = Settings {
            iteration_limit: 4,
            ..Settings::default()
        };

        let mut spent = 0;
        assert!(solve(&p, &short, Instant::now(), &mut spent).is_none());
        assert_eq!(spent, 1);
    }
}
