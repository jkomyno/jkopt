//! Bounded active-set trial for QPs small enough for a stack-resident KKT matrix.

use super::{Instant, Point, Problem, Settings};

const N: usize = 8;
const SIZE: usize = 2 * N;

pub(super) fn candidate(p: &Problem) -> bool {
    p.num_vars() <= N && p.num_rows() <= N && p.quadratic().is_some_and(|q| q.nnz() > 0)
}

// Solve [Q A' | -c; A 0 | b] with partial pivoting. The last
// coordinates are negative prices in the solver's minimization convention.
// The caller checks the resulting point against the original problem.
fn eliminate(a: &mut [[f64; SIZE + 1]; SIZE], size: usize) -> Option<[f64; SIZE]> {
    // Dependent faces need not leave an exactly zero pivot. Scale
    // the cutoff by the coefficient matrix, excluding the RHS.
    let scale = a[..size]
        .iter()
        .flat_map(|r| &r[..size])
        .fold(0.0_f64, |s, v| s.max(v.abs()));

    let cutoff = size as f64 * f64::EPSILON * scale;

    for k in 0..size {
        let pivot = (k..size).max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))?;
        a.swap(pivot, k);
        let row = a[k];

        if row[k].abs() <= cutoff || !row[k].is_finite() {
            return None;
        }

        for r in &mut a[k + 1..size] {
            let ratio = r[k] / row[k];

            for j in k + 1..=size {
                r[j] -= ratio * row[j];
            }
        }
    }

    let mut z = [0.; SIZE];

    for i in (0..size).rev() {
        let mut b = a[i][size];

        for j in i + 1..size {
            b -= a[i][j] * z[j];
        }
        z[i] = b / a[i][i];

        if !z[i].is_finite() {
            return None;
        }
    }
    Some(z)
}

pub(super) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    steps: &mut u64,
) -> Option<Point> {
    let n = p.num_vars();
    let m = p.num_rows();
    let q = p.quadratic()?;
    let sign = p.sense().sign();
    let bounds = |i: usize| {
        let (b, j) = if i < m {
            (p.row_bounds(), i)
        } else {
            (p.var_bounds(), i - m)
        };
        (b.lower()[j], b.upper()[j])
    };

    // Index rows first, then variable bounds. Keep equalities throughout.
    let mut faces = [None; SIZE];

    for (i, face) in faces[..m + n].iter_mut().enumerate() {
        let (lo, hi) = bounds(i);

        if lo == hi {
            *face = Some(lo);
        }
    }

    // A purely linear coordinate leaves the initial system singular
    // unless some active constraint fixes it. Seed the finite side
    // first encountered along the coordinate descent ray from zero.
    for j in 0..n {
        let c = sign * p.objective()[j];

        if c == 0. || !q.row(j).0.is_empty() || faces[m + j].is_some() {
            continue;
        }
        let direction = -c.signum();
        let mut nearest = f64::INFINITY;
        let mut side = None;

        for i in 0..=m {
            let (index, slope) = if i == m {
                (m + j, direction)
            } else {
                let (cols, values) = p.constraints().row(i);
                let Ok(k) = cols.binary_search(&(j as u32)) else {
                    continue;
                };
                (i, direction * values[k])
            };

            let (lo, hi) = bounds(index);
            let b = if slope > 0. { hi } else { lo };
            let distance = b / slope;

            if distance >= 0. && distance < nearest {
                nearest = distance;
                side = Some((index, b));
            }
        }
        if let Some((i, b)) = side {
            faces[i] = Some(b);
        }
    }

    // Adding the most violated side can cycle or select dependent
    // faces. Leave the remaining budget to the ordinary direct solver.
    for _ in 0..=2 * n {
        if settings.expired(start) {
            return None;
        }

        let size = n + faces.iter().flatten().count();

        if size > 2 * n {
            return None;
        }

        *steps += 1;
        let mut a = [[0.; SIZE + 1]; SIZE];

        for (i, row) in a[..n].iter_mut().enumerate() {
            let (cols, values) = q.row(i);

            for (&j, &v) in cols.iter().zip(values) {
                row[j as usize] = sign * v;
            }
            row[size] = -sign * p.objective()[i];
        }

        let mut k = n;

        for (i, face) in faces.iter().enumerate() {
            let Some(b) = face else { continue };

            if i < m {
                let (cols, values) = p.constraints().row(i);

                for (&j, &v) in cols.iter().zip(values) {
                    a[k][j as usize] = v;
                    a[j as usize][k] = v;
                }
            } else {
                a[k][i - m] = 1.;
                a[i - m][k] = 1.;
            }
            a[k][size] = *b;
            k += 1;
        }

        let z = eliminate(&mut a, size)?;
        let mut y = [0.; N];
        let mut worst = 0.;
        let mut change = None;
        k = n;

        for (i, &face) in faces[..m + n].iter().enumerate() {
            let (lo, hi) = bounds(i);
            let (miss, next) = if let Some(b) = face {
                let price = -z[k];
                k += 1;

                if i < m {
                    y[i] = price;
                }

                if lo == hi {
                    continue;
                }

                (if b == lo { -price } else { price }, None)
            } else {
                let value = if i < m {
                    p.constraints().row_dot(i, &z[..n])
                } else {
                    z[i - m]
                };

                let b = value.clamp(lo, hi);
                ((value - b).abs(), Some(b))
            };

            if miss > worst {
                worst = miss;
                change = Some((i, next));
            }
        }
        if let Some((i, next)) = change {
            faces[i] = next;
        } else {
            return Some(Point {
                x: z[..n].to_vec(),
                y: y[..m].to_vec(),
            });
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use crate::{Bounds, Csr, Problem, Settings, Solver, Status};

    #[test]
    fn row_prices_follow_edits_and_variable_bounds() {
        let p = Problem::minimize(
            vec![0., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::at_least(vec![5.]).unwrap(),
            Bounds::new(vec![-1., -5.], vec![1., 5.]).unwrap(),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 1, 1.)]).unwrap())
        .unwrap();
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let lower = solver.solve();
        assert_eq!(lower.status, Status::Optimal);
        assert_eq!(lower.x, [1., 4.]);
        assert_eq!(lower.y, [4.]);
        assert_eq!(lower.iterations, 3);

        solver
            .set_row_bounds(Bounds::at_most(vec![-5.]).unwrap())
            .unwrap();
        let upper = solver.solve();
        assert_eq!(upper.status, Status::Optimal);
        assert_eq!(upper.x, [-1., -4.]);
        assert_eq!(upper.y, [-4.]);
    }

    #[test]
    fn linear_coordinate_can_be_limited_by_a_row() {
        let p = Problem::maximize(
            vec![1., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, -1.)]).unwrap(),
            Bounds::at_most(vec![3.]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(2, 2, [(1, 1, -1.)]).unwrap())
        .unwrap();
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.x, [4., 1.]);
        assert_eq!(result.y, [1.]);
        assert_eq!(result.iterations, 1);
    }

    #[test]
    fn rounding_noise_cannot_supply_a_missing_pivot() {
        let mut a = [[0.; super::SIZE + 1]; super::SIZE];
        a[0][..3].copy_from_slice(&[0.1, 0.3, 1.]);
        a[1][..3].copy_from_slice(&[0.3, 0.9, 3.]);
        assert!(super::eliminate(&mut a, 2).is_none());
    }

    #[test]
    fn coupled_cost_and_equality_recover_the_original_price() {
        let p = Problem::minimize(
            vec![-1., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![3.]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_quadratic(
            Csr::from_triplets(2, 2, [(0, 0, 2.), (0, 1, 1.), (1, 0, 1.), (1, 1, 2.)]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!((result.x[0] - 2.).abs() < 1e-12);
        assert!((result.x[1] - 1.).abs() < 1e-12);
        assert!((result.y[0] - 4.).abs() < 1e-12);
    }

    #[test]
    fn dependent_equalities_fall_back_to_direct() {
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(2, 1, [(0, 0, 1.), (1, 0, 2.)]).unwrap(),
            Bounds::equal_to(vec![1., 2.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap())
        .unwrap();
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!(result.iterations > 1);
        assert!((result.x[0] - 1.).abs() < 1e-5);
    }
}
