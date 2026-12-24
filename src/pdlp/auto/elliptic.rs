//! Boundary control of a square five-point Laplacian. Eliminate the
//! states and their adjoints with the same separable symmetric operator.

use super::{Instant, Point, Problem, Settings, separable};
use faer::{Col, Mat, Side, linalg::solvers::Solve};

pub(super) fn candidate(p: &Problem) -> bool {
    let n = p.num_vars().saturating_sub(p.num_rows());
    (3..=512).contains(&n)
        && p.num_rows() == n * (n + 3)
        && p.constraints().nnz() == 5 * n * n + 6 * n
        && p.row_bounds().lower() == p.row_bounds().upper()
        && separable::diagonal(p)
}

fn row(n: usize, i: usize, j: usize) -> usize {
    n + (n + 1) * i + j + 1
}

struct Grid {
    state: Mat<usize>,
    control: Vec<usize>,
    left: Vec<usize>,
    edges: Vec<usize>,
    scale: f64,
}

impl Grid {
    fn read(p: &Problem, n: usize) -> Option<Self> {
        let a = p.constraints();
        let mut state = Mat::from_fn(n, n, |_, _| 0usize);

        for i in 0..n {
            for j in 0..n {
                let (ids, v) = a.row(row(n, i, j));

                if ids.len() != 5 || v.iter().filter(|&&x| x == -1.).count() != 4 {
                    return None;
                }

                state[(i, j)] = ids[v.iter().position(|&x| x == 4.)?] as usize;
            }
        }

        let edge = |r: usize, center: usize| {
            let (ids, v) = a.row(r);
            let k = ids.iter().position(|&j| j as usize == center)?;
            (ids.len() == 2 && v[k] == -1. && v[1 - k] > 0.)
                .then(|| (ids[1 - k] as usize, v[1 - k]))
        };

        let mut edges = Vec::new();
        let scale = edge(0, state[(0, 0)])?.1;

        for (i, base) in [(0, 0), (n - 1, p.num_rows() - n)] {
            for j in 0..n {
                let (id, s) = edge(base + j, state[(i, j)])?;

                if s != scale {
                    return None;
                }

                edges.push(id);
            }
        }

        let mut left = Vec::new();
        let mut control = Vec::new();

        for i in 0..n {
            let (id, s) = edge(row(n, i, 0) - 1, state[(i, 0)])?;

            if s != 1. {
                return None;
            }

            left.push(id);

            for j in 0..n {
                let ids = a.row(row(n, i, j)).0;
                let neighbors = [
                    if i == 0 { edges[j] } else { state[(i - 1, j)] },
                    if i + 1 == n {
                        edges[n + j]
                    } else {
                        state[(i + 1, j)]
                    },
                    if j == 0 { id } else { state[(i, j - 1)] },
                    state[(i, j)],
                ];

                if !neighbors.iter().all(|&k| ids.contains(&(k as u32))) {
                    return None;
                }

                let right = *ids.iter().find(|&&k| !neighbors.contains(&(k as usize)))? as usize;

                if j + 1 == n {
                    control.push(right);
                } else if right != state[(i, j + 1)] {
                    return None;
                }
            }
        }

        Some(Self {
            state,
            control,
            left,
            edges,
            scale,
        })
    }
}

// Diagonalize the vertical stencil. Each mode now has a tridiagonal
// horizontal system. Store its inverse pivots for repeated solves.
struct Modes {
    scale: f64,
    u: Mat<f64>,
    pivot: Mat<f64>,
    transfer: Mat<f64>,
}

impl Modes {
    fn new(n: usize, scale: f64) -> Option<Self> {
        let vertical = Mat::from_fn(n, n, |i, j| match i.abs_diff(j) {
            0 if i == 0 || i + 1 == n => 4. - 1. / scale,
            0 => 4.,
            1 => -1.,
            _ => 0.,
        });
        let eigen = vertical.self_adjoint_eigen(Side::Lower).ok()?;
        let mut pivot = Mat::zeros(n, n);
        let mut transfer = Mat::zeros(n, n);

        for i in 0..n {
            let mut last = 1.;

            for j in 0..n {
                last = 1. / (eigen.S()[i] - last);

                if !last.is_normal() {
                    return None;
                }
                pivot[(i, j)] = last;
            }

            let mut gain = 1.;

            for j in (0..n).rev() {
                gain *= pivot[(i, j)];
                transfer[(i, j)] = gain;
            }
        }
        Some(Self {
            scale,
            u: eigen.U().to_owned(),
            pivot,
            transfer,
        })
    }

    // An eigenvalue error can dominate the weakest mode. Refine once
    // using the five-point stencil in the original coordinates.
    fn solve(&self, rhs: &Mat<f64>) -> Mat<f64> {
        let n = self.u.nrows();
        let x = self.apply(rhs);
        let residual = Mat::from_fn(n, n, |i, j| {
            let v = x[(i, j)];
            let up = if i == 0 {
                v / self.scale
            } else {
                x[(i - 1, j)]
            };
            let down = if i + 1 == n {
                v / self.scale
            } else {
                x[(i + 1, j)]
            };

            let left = x[(i, j.saturating_sub(1))];
            let right = if j + 1 == n { 0. } else { x[(i, j + 1)] };
            rhs[(i, j)] + ((up - v) + (down - v)) + ((left - v) + (right - v))
        });
        x + self.apply(&residual)
    }

    fn apply(&self, rhs: &Mat<f64>) -> Mat<f64> {
        let n = self.u.nrows();
        let mut y = self.u.transpose() * rhs;

        for i in 0..n {
            for j in 1..n {
                let t = y[(i, j - 1)] * self.pivot[(i, j - 1)];
                y[(i, j)] += t;
            }

            let mut next = 0.;

            for j in (0..n).rev() {
                next = (next + y[(i, j)]) * self.pivot[(i, j)];
                y[(i, j)] = next;
            }
        }
        &self.u * y
    }

    // For a repeated vertical observation profile W, the reduced
    // curvature is (Uᵀ W U) elementwise multiplied by the Gram matrix
    // of the horizontal transfer functions on the observed columns.
    fn hessian(&self, q: &Mat<f64>) -> Option<Mat<f64>> {
        let n = q.nrows();
        let j = (0..n).find(|&j| q.col_as_slice(j).iter().any(|&v| v != 0.))?;
        let weights = q.col_as_slice(j);
        let mut t = self.transfer.clone();

        for k in 0..n {
            if q.col_as_slice(k).iter().all(|&v| v == 0.) {
                t.col_as_slice_mut(k).fill(0.);
            } else if q.col_as_slice(k) != weights {
                return None;
            }
        }

        let mut gram = &t * t.transpose();
        let obs = self.u.transpose() * Mat::from_fn(n, n, |i, j| weights[i] * self.u[(i, j)]);

        for i in 0..n {
            for j in 0..n {
                gram[(i, j)] *= obs[(i, j)];
            }
        }
        Some(&self.u * gram * self.u.transpose())
    }
}

pub(super) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let n = p.num_vars() - p.num_rows();
    let grid = Grid::read(p, n)?;
    let q = p.quadratic()?;
    let sign = p.sense().sign();
    let curvature = |k| sign * q.row(k).1.first().copied().unwrap_or(0.);
    let weights = Mat::from_fn(n, n, |i, j| curvature(grid.state[(i, j)]));
    let rhs = p.row_bounds().lower();
    let mut load = Mat::from_fn(n, n, |i, j| rhs[row(n, i, j)]);
    let boundary = |k: usize| {
        if k < n {
            (0, k, k)
        } else {
            (n - 1, k - n, p.num_rows() - 2 * n + k)
        }
    };

    for k in 0..2 * n {
        let (i, j, r) = boundary(k);
        load[(i, j)] += rhs[r] / grid.scale;
    }
    for i in 0..n {
        load[(i, 0)] += rhs[row(n, i, 0) - 1];
    }

    if settings.expired(start) {
        return None;
    }

    let modes = Modes::new(n, grid.scale)?;
    let mut h = modes.hessian(&weights)?;

    for (i, &id) in grid.control.iter().enumerate() {
        h[(i, i)] += curvature(id);
    }
    let h = h.llt(Side::Lower).ok()?;
    let gradient = |x: &Mat<f64>| {
        Mat::from_fn(n, n, |i, j| {
            weights[(i, j)] * x[(i, j)] + sign * p.objective()[grid.state[(i, j)]]
        })
    };

    let base = modes.solve(&load);
    let g = modes.solve(&gradient(&base));
    let mut control = h.solve(Col::from_fn(n, |i| {
        -g[(i, n - 1)] - sign * p.objective()[grid.control[i]]
    }));

    let mut active = Vec::<usize>::new();
    let mut refined = false;
    let mut prices = Col::<f64>::zeros(0);

    // Add violated lower bounds on the two Robin boundaries. Other
    // active bounds or a dependent face fall back to the full solver.
    for _ in 0..=8 {
        if settings.expired(start) || *used >= settings.iteration_limit {
            return None;
        }

        *used += 1;
        settings.report(*used);

        let mut b = load.clone();

        for i in 0..n {
            b[(i, n - 1)] += control[i];
        }
        let x = modes.solve(&b);
        let mut point = Point::zero(p);
        let mut worst = -1e-10;
        let mut add = None;

        for (k, &id) in grid.edges.iter().enumerate() {
            let (i, j, r) = boundary(k);
            point.x[id] = (x[(i, j)] + rhs[r]) / grid.scale;
            let slack = point.x[id] - p.var_bounds().lower()[id];

            if slack < worst {
                worst = slack;
                add = Some(k);
            }
        }

        let mut grad = gradient(&x);

        for (l, &k) in active.iter().enumerate() {
            let (i, j, r) = boundary(k);
            grad[(i, j)] -= prices[l];
            point.y[r] = -prices[l];
        }
        let y = modes.solve(&grad);

        // Recompute the reduced gradient at the current state instead
        // of subtracting the large constant-load solution. One final
        // correction on the settled face removes that cancellation.
        if add.is_some() || !refined {
            refined = add.is_none();
            let step = h.solve(Col::from_fn(n, |i| {
                let j = grid.control[i];
                -(curvature(j) * control[i] + sign * p.objective()[j] + y[(i, n - 1)])
            }));

            if let Some(k) = add {
                active.push(k);
            }
            if active.is_empty() {
                control += step;
                continue;
            }
            let m = active.len();
            let a = Mat::from_fn(m, n, |l, t| {
                let (i, j, _) = boundary(active[l]);
                modes.u[(i, t)] * modes.transfer[(t, j)]
            }) * modes.u.transpose();
            let z = h.solve(a.transpose());
            let target = Col::from_fn(m, |l| {
                let id = grid.edges[active[l]];
                grid.scale * (p.var_bounds().lower()[id] - point.x[id])
            });
            let delta = (&a * &z).llt(Side::Lower).ok()?.solve(target - &a * &step);
            control += step + z * &delta;
            prices = Col::from_fn(m, |i| {
                delta[i] + if i < prices.nrows() { prices[i] } else { 0. }
            });

            continue;
        }

        for i in 0..n {
            point.x[grid.control[i]] = control[i];
            point.x[grid.left[i]] = x[(i, 0)] + rhs[row(n, i, 0) - 1];
            point.y[row(n, i, 0) - 1] = y[(i, 0)];

            for j in 0..n {
                point.x[grid.state[(i, j)]] = x[(i, j)];
                point.y[row(n, i, j)] = y[(i, j)];
            }
        }
        for k in 0..2 * n {
            let (i, j, r) = boundary(k);
            point.y[r] += y[(i, j)] / grid.scale;
        }
        return Some(point);
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forward_solution_replays_the_stencil_and_boundary_response() {
        let n = 7;
        let modes = Modes::new(n, 1.25).unwrap();
        let b = Mat::from_fn(n, n, |i, j| if j == n - 1 { i as f64 } else { 0. });
        let x = modes.solve(&b);
        let weights = Mat::from_fn(n, n, |i, j| if j < 4 { i as f64 } else { 0. });
        let h = modes.hessian(&weights).unwrap();
        let mut energy = 0.;
        let mut reduced = 0.;

        for i in 0..n {
            for j in 0..n {
                let v = x[(i, j)];
                let up = if i == 0 { v / 1.25 } else { x[(i - 1, j)] };
                let down = if i + 1 == n { v / 1.25 } else { x[(i + 1, j)] };
                let left = x[(i, j.saturating_sub(1))];
                let right = if j + 1 == n { b[(i, j)] } else { x[(i, j + 1)] };
                assert!((4. * v - up - down - left - right).abs() < 1e-12);
                energy += v * v * weights[(i, j)];
                reduced += i as f64 * h[(i, j)] * j as f64;
            }
        }
        assert!((energy - reduced).abs() < 1e-10);
    }
}
