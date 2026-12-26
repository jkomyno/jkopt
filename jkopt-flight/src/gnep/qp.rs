//! Each (interval, player) block holds the next latent position, next
//! latent velocity and current command. Multiplying latent states by I + S
//! recovers physical tracking errors, where S averages the other players.

use jkopt::{Bounds, Csr, Problem, Settings, Solution, Solver, Status};

use super::{CLEARANCE_BUFFER, Error, FEASIBILITY, Game, State};

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Role {
    Joint,
    Players,
    FeasibleDeviations,
}

#[derive(Default)]
struct Rows {
    entries: Vec<(usize, usize, f64)>,
    lower: Vec<f64>,
    upper: Vec<f64>,
}

impl Rows {
    fn add(&mut self, coefficients: &[(usize, f64)], lower: f64, upper: f64) {
        let row = self.lower.len();
        self.entries
            .extend(coefficients.iter().map(|&(j, a)| (row, j, a)));
        self.lower.push(lower);
        self.upper.push(upper);
    }
}

impl<const D: usize> Game<D> {
    fn weight(&self) -> f64 {
        self.coupling / (self.goals.len() - 1) as f64
    }

    pub(super) fn session(&self, role: Role, settings: Settings) -> Result<Solver, Error> {
        let n = self.goals.len();
        let stride = 3 * D * n;
        let size = self.horizon * stride;
        let mut hessian = Vec::new();
        let mut rows = Rows::default();

        let mut limits = vec![f64::INFINITY; size];
        let b = self.weight();
        let dt = self.dt;

        for k in 0..self.horizon {
            for i in 0..n {
                let base = k * stride + i * 3 * D;

                for d in 0..D {
                    let p = base + d;
                    let v = p + D;
                    let u = v + D;
                    limits[u] = self.max_control;
                    hessian.push((u, u, self.effort));

                    if role != Role::Joint {
                        hessian.push((p, p, 1.));
                        hessian.push((v, v, 1.));
                    } else {
                        // State block of I + 2S + α S².
                        for j in 0..n {
                            let col = k * stride + j * 3 * D + d;
                            let value = if i == j {
                                1. + self.alpha * b * b * (n - 1) as f64
                            } else {
                                2. * b + self.alpha * b * b * (n - 2) as f64
                            };
                            hessian.push((p, col, value));
                            hessian.push((v, col + D, value));
                        }
                    }

                    let step = (u, -0.5 * dt * dt);

                    if k == 0 {
                        rows.add(&[(p, 1.), step], 0., 0.);
                        rows.add(&[(v, 1.), (u, -dt)], 0., 0.);
                    } else {
                        rows.add(
                            &[(p, 1.), step, (p - stride, -1.), (v - stride, -dt)],
                            0.,
                            0.,
                        );
                        rows.add(&[(v, 1.), (u, -dt), (v - stride, -1.)], 0., 0.);
                    }

                    if role != Role::Players && k + 1 == self.horizon {
                        rows.add(&[(p, 1.)], 0., 0.);
                        rows.add(&[(v, 1.)], 0., 0.);
                    }
                }
            }

            // The common mode of I + S cancels in neighboring differences.
            // Check the next node and the middle control point of the next arc.
            if role == Role::Joint && k + 1 < self.horizon {
                for (i, [left, right]) in self.goals.array_windows().enumerate() {
                    let p = k * stride + i * 3 * D;
                    let q = p + 3 * D;
                    let a = 1. - b;
                    let c = 0.5 * dt * a;
                    let gap = self.separation - (right[0] - left[0]);
                    let gap = gap + CLEARANCE_BUFFER.min(-0.5 * gap);
                    rows.add(&[(q, a), (p, -a)], gap, f64::INFINITY);
                    rows.add(
                        &[(q, a), (p, -a), (q + D, c), (p + D, -c)],
                        gap,
                        f64::INFINITY,
                    );
                }
            }
        }

        if role == Role::FeasibleDeviations {
            for p in (0..size - stride).step_by(3 * D) {
                rows.add(&[(p, 1.)], f64::NEG_INFINITY, f64::INFINITY);
                rows.add(
                    &[(p, 1.), (p + D, 0.5 * dt)],
                    f64::NEG_INFINITY,
                    f64::INFINITY,
                );
            }
        }

        let vars = Bounds::new(limits.iter().map(|v| -v).collect(), limits)
            .map_err(|_| Error::Numerical)?;

        let matrix = Csr::from_triplets(rows.lower.len(), size, rows.entries)
            .map_err(|_| Error::Numerical)?;
        let bounds = Bounds::new(rows.lower, rows.upper).map_err(|_| Error::Numerical)?;
        let q = Csr::from_triplets(size, size, hessian).map_err(|_| Error::Numerical)?;
        let problem = Problem::minimize(vec![0.; size], matrix, bounds, vars)
            .and_then(|problem| problem.with_quadratic(q))
            .map_err(|_| Error::Numerical)?;

        Solver::new_qp(&problem, settings).map_err(|_| Error::Numerical)
    }

    /// Apply (I + S)⁻¹ to the initial ballistic position error and velocity.
    pub(super) fn start(&self, initial: &[State<D>]) -> Result<Vec<f64>, Error> {
        let mut rhs = Vec::with_capacity(2 * D * initial.len());
        let mut totals = vec![0.; 2 * D];

        for (state, goal) in initial.iter().zip(&self.goals) {
            for (d, &target) in goal.iter().enumerate() {
                let v = state.velocity[d];
                let p = self.dt.mul_add(v, state.position[d] - target);
                totals[2 * d] += p;
                totals[2 * d + 1] += v;
                rhs.extend([p, v]);
            }
        }

        let b = self.weight();

        for row in rhs.chunks_exact_mut(2 * D) {
            for (x, total) in row.iter_mut().zip(&totals) {
                *x = (*x - (b / (1. + self.coupling)) * total) / (1. - b);

                if !x.is_finite() {
                    return Err(Error::Numerical);
                }
            }

            // Arrival at rest fixes the sum and the centered first moment
            // of each input sequence. The absolute centered weights sum
            // to floor(H²/4), even when H is odd.
            let h = self.horizon as f64;
            let impulse = self.dt * self.max_control;
            let reach = self.dt * impulse * (0.25 * h * h).floor();

            for &[position, velocity] in row.as_chunks::<2>().0 {
                let moment = position + (0.5 * h - 1.) * self.dt * velocity;

                if velocity.abs() > h * impulse + FEASIBILITY || moment.abs() > reach + FEASIBILITY
                {
                    return Err(Error::Infeasible);
                }
            }
        }

        Ok(rhs)
    }

    /// The off-diagonal linear term, either Sz or −(1−α) Sw.
    pub(super) fn interaction(&self, x: &[f64], scale: f64) -> Vec<f64> {
        let mut c = vec![0.; x.len()];
        let stride = 3 * D * self.goals.len();
        let weight = self.weight() * scale;

        for (stage, cost) in x.chunks_exact(stride).zip(c.chunks_exact_mut(stride)) {
            for d in 0..2 * D {
                let total: f64 = stage.iter().skip(d).step_by(3 * D).sum();

                for i in (d..stride).step_by(3 * D) {
                    cost[i] = weight * (total - stage[i]);
                }
            }
        }
        c
    }

    /// Reconstruct states from the commands so an equality residual cannot
    /// masquerade as an improvement in the player's objective.
    pub(super) fn solve(
        &self,
        solver: &mut Solver,
        start: &[f64],
        role: Role,
    ) -> Result<Solution, Error> {
        let mut result = solver.solve();

        if result.status != Status::Optimal {
            return Err(Error::Qp(result.status));
        }

        let stride = 3 * D * self.goals.len();
        let x = &mut result.x;

        for (i, row) in start.chunks_exact(2 * D).enumerate() {
            for d in 0..D {
                let mut p = row[2 * d];
                let mut v = row[2 * d + 1];

                for (k, j) in (3 * D * i + d..x.len()).step_by(stride).enumerate() {
                    let mut u = x[j + 2 * D];

                    if role == Role::Joint && k + 2 >= self.horizon {
                        // The last two controls are fixed by arrival at rest.
                        // A small state error can mask a large input error for short dt.
                        let required = if k + 2 == self.horizon {
                            -(p / self.dt + 0.5 * v) / self.dt
                        } else {
                            -v / self.dt
                        };

                        if (u - required).abs() > FEASIBILITY {
                            return Err(Error::Numerical);
                        }
                        u = required;
                    }
                    if u.abs() > self.max_control + FEASIBILITY {
                        return Err(Error::Infeasible);
                    }
                    let u = u.clamp(-self.max_control, self.max_control);
                    x[j + 2 * D] = u;
                    let dv = self.dt * u;
                    x[j] = (0.5 * self.dt).mul_add(dv, p);
                    v += dv;
                    x[j + D] = v;
                    p = self.dt.mul_add(v, x[j]);
                }
            }
        }

        if x.iter().chain(&result.y).any(|v| !v.is_finite()) {
            return Err(Error::Numerical);
        }

        Ok(result)
    }

    pub(super) fn controls(&self, x: &[f64]) -> Vec<Vec<[f64; D]>> {
        x.chunks_exact(3 * D * self.goals.len())
            .map(|stage| {
                stage
                    .chunks_exact(3 * D)
                    .map(|block| std::array::from_fn(|d| block[2 * D + d]))
                    .collect()
            })
            .collect()
    }

    /// With every other player fixed, each shared gap becomes an interval
    /// for the deviating player's node or middle control point.
    pub(super) fn deviation_limits(
        &self,
        solver: &mut Solver,
        start: &[f64],
        x: &[f64],
    ) -> Result<(), Error> {
        let rows = solver.problem().row_bounds();
        let mut lower = rows.lower().to_vec();
        let mut upper = rows.upper().to_vec();

        lower[..start.len()].copy_from_slice(start);
        upper[..start.len()].copy_from_slice(start);

        let n = self.goals.len();
        let mut row = rows.len() - 2 * n * (self.horizon - 1);
        let gap = |i: usize| {
            (self.goals[i + 1][0] - self.goals[i][0] - self.separation) / (1. - self.weight())
        };

        for stage in x.chunks_exact(3 * D * n).take(self.horizon - 1) {
            for i in 0..n {
                for offset in [0., 0.5 * self.dt] {
                    let node = |i: usize| stage[3 * D * i] + offset * stage[3 * D * i + D];

                    if i > 0 {
                        lower[row] = (node(i - 1) - gap(i - 1)).min(node(i));
                    }
                    if i + 1 < n {
                        upper[row] = (node(i + 1) + gap(i)).max(node(i));
                    }

                    row += 1;
                }
            }
        }

        let bounds = Bounds::new(lower, upper).map_err(|_| Error::Numerical)?;

        solver.set_row_bounds(bounds).map_err(|_| Error::Numerical)
    }
}

pub(super) fn observe(solver: &mut Solver, start: &[f64]) -> Result<(), Error> {
    let rows = solver.problem().row_bounds();
    let mut lower = rows.lower().to_vec();
    let mut upper = rows.upper().to_vec();

    lower[..start.len()].copy_from_slice(start);
    upper[..start.len()].copy_from_slice(start);
    let bounds = Bounds::new(lower, upper).map_err(|_| Error::Numerical)?;

    solver.set_row_bounds(bounds).map_err(|_| Error::Numerical)
}
