//! Find a nonsingular structural submatrix on the estimated optimal face.
//! All omitted rows retain their identity columns. No pivot, bound or
//! optimality conclusion is accepted from the incoming point.

use super::{Basic, Interval, Phase, Simplex, Step, intervals};
use crate::pdlp::{Point, Problem};

const MAX_ORDER: usize = 256;
const MAX_WORK: usize = 16_000_000;
// Bound repeated input sweeps separately from the dense elimination.
const MAX_SCAN: usize = 64_000_000;

type Pivot = (usize, usize, Vec<f64>);

impl Simplex {
    // Called only on a fresh identity basis. The echelon rows are disposable
    // rank tests. Actual solves use a fresh factorization of the scaled input.
    pub(in crate::pdlp) fn crossover(
        &mut self,
        p: &Problem,
        point: &Point,
        limit: u64,
        expired: impl Fn() -> bool,
    ) -> u64 {
        let interior = point.x.iter().filter(|&&v| v > 0. && v < 1.).count();

        if interior > MAX_ORDER
            && p.num_vars() <= 2048
            && p.num_rows() <= 4096
            && interior as u64 <= limit
            && crate::pdlp::face::candidate(p)
            && !expired()
            && point.x.iter().all(|v| (0.0..=1.0).contains(v))
            && (0..p.num_rows()).all(|i| {
                let v = p.constraints().row_dot(i, &point.x);
                v.is_finite()
                    && (v - v.clamp(p.row_bounds().lower()[i], p.row_bounds().upper()[i])).abs()
                        <= 1e-7 * (1. + v.abs())
            })
        {
            return self.push_columns(p, &point.x, expired);
        }
        self.small_basis(p, point, expired);
        0
    }

    // For larger feasible unit boxes start with every row activity basic.
    // An interior nonbasic stays at its supplied value until its turn.
    // One ratio test puts it at a bound or trades it for a blocking basic.
    fn push_columns(&mut self, p: &Problem, x: &[f64], expired: impl Fn() -> bool) -> u64 {
        let n = p.num_vars();
        self.warm_start(p, x);
        let mut state = self.start(p, Phase::Optimize);

        for (j, &v) in x.iter().enumerate() {
            state.z[j] = v / self.matrix.scale[j];
        }
        for i in 0..p.num_rows() {
            state.z[n + i] = p.constraints().row_dot(i, x) / self.matrix.scale[n + i];
        }
        let mut direction = vec![0.; p.num_rows()];
        let mut count = 0;

        for (j, &v) in x.iter().enumerate() {
            if v == 0. || v == 1. {
                continue;
            }

            if expired() {
                self.reset(p);
                self.cold = true;
                return count;
            }

            direction.fill(0.);

            let (ids, values) = self.matrix.columns.row(j);

            for (&i, &a) in ids.iter().zip(values) {
                direction[i as usize] = a;
            }
            self.factor.solve(&mut direction);

            let cost = p.objective()[j] * p.sense().sign();
            let sign = if cost > 0. || (cost == 0. && v <= 0.5) {
                -1.
            } else {
                1.
            };

            if !direction.iter().all(|v| v.is_finite()) {
                self.reset(p);
                self.cold = true;
                return count;
            }

            count += 1;
            let (delta, pivot) = match self.primal_step(&state, &direction, &[], j, sign, 1e-10) {
                Step::Flip { to, .. } => {
                    self.status[j] = to;
                    (state.bounds[j].endpoint(to) - state.z[j], None)
                }
                Step::Pivot { row, to, .. } => {
                    let leaving = self.basic[row];
                    let d =
                        (state.z[leaving] - state.bounds[leaving].endpoint(to)) / direction[row];

                    // Match primal_step's zero distance for an already
                    // violated bound. A small pivot can amplify the noise
                    // into a large move in the opposite direction.
                    let delta = if d * sign < 0. { 0. } else { d };
                    (delta, Some((row, to)))
                }
                _ => unreachable!("finite unit box"),
            };

            if !delta.is_finite() {
                self.reset(p);
                self.cold = true;
                return count;
            }
            state.z[j] += delta;

            for (i, &col) in self.basic.iter().enumerate() {
                state.z[col] -= delta * direction[i];
            }
            if let Some((row, to)) = pivot {
                let leaving = self.basic[row];
                state.z[leaving] = state.bounds[leaving].endpoint(to);
                self.status[leaving] = to;
                self.status[j] = Basic;
                self.basic[row] = j;
                self.factor.update(row, &direction, &[]);

                if self.factor.needs_rebuild(n)
                    && !self.factor.rebuild(
                        &self.matrix.columns,
                        &mut self.basic,
                        &mut self.weights,
                    )
                {
                    self.reset(p);
                    self.cold = true;
                    return count;
                }
            }
        }

        if !self
            .factor
            .rebuild(&self.matrix.columns, &mut self.basic, &mut self.weights)
        {
            self.reset(p);
            self.cold = true;
        }

        count
    }

    fn small_basis(&mut self, p: &Problem, point: &Point, expired: impl Fn() -> bool) {
        let mut x = point.x.clone();
        let mut work = 0;
        let sweep = p.constraints().nnz().saturating_add(p.num_rows()).max(1);
        // Each push needs an active-set pass and a blocking-bound pass.
        // Keep one more pass for the final independent submatrix.
        let pushes = (MAX_SCAN / sweep).saturating_sub(1).min(16) / 2;

        for pass in 0..=pushes {
            let Some((cols, pivots)) = self.independent(p, &x, &point.y, &mut work, &expired)
            else {
                return;
            };

            if expired() {
                return;
            }
            if pass < pushes
                && pivots.len() < cols.len()
                && work < MAX_WORK
                && self.push(p, &mut x, &cols, &pivots, &expired)
            {
                continue;
            }
            if expired() {
                return;
            }

            self.warm_start(p, &x);

            if !pivots.is_empty() {
                self.install(p, &x, &cols, pivots);
            }

            return;
        }
    }

    fn independent(
        &self,
        p: &Problem,
        x: &[f64],
        y: &[f64],
        work: &mut usize,
        expired: impl Fn() -> bool,
    ) -> Option<(Vec<usize>, Vec<Pivot>)> {
        let n = p.num_vars();

        let mut cols = Vec::new();

        let mut pos = vec![usize::MAX; n];

        for (j, b) in intervals(p).take(n).enumerate() {
            let margin = 1e-7 * (1. + x[j].abs());

            if x[j] - b.lo > margin && b.hi - x[j] > margin {
                if cols.len() == MAX_ORDER {
                    return None;
                }
                pos[j] = cols.len();
                cols.push(j);
            }
        }
        let order = cols.len();

        if expired() {
            return None;
        }

        if order == 0 {
            return Some((cols, vec![]));
        }

        let rows = p.row_bounds();
        let mut active = Vec::new();

        for i in 0..p.num_rows() {
            if i % 512 == 0 && expired() {
                return None;
            }

            if !self
                .matrix
                .rows
                .row(i)
                .0
                .iter()
                .any(|&j| pos[j as usize] != usize::MAX)
            {
                continue;
            }
            let v = p.constraints().row_dot(i, x);
            let d = (v - rows.lower()[i]).abs().min((v - rows.upper()[i]).abs());

            if v.is_finite() && d <= 1e-6 * (1. + v.abs()) {
                active.push(i);
            }
        }

        // Prefer complementary constraints. Multipliers only break ties
        // in which independent rows we keep, never determine prices.
        active.sort_unstable_by(|&i, &j| y[j].abs().total_cmp(&y[i].abs()).then(i.cmp(&j)));
        let mut pivots = Vec::<(usize, usize, Vec<f64>)>::new();

        let mut row = vec![0.; order];

        'rows: for i in active {
            if expired() {
                return None;
            }

            row.fill(0.);

            let (ids, a) = self.matrix.rows.row(i);

            for (&j, &v) in ids.iter().zip(a) {
                let k = pos[j as usize];

                if k != usize::MAX {
                    row[k] = v;
                }
            }

            let row_scale = row.iter().map(|v| v.abs()).fold(0., f64::max);

            if row_scale == 0. {
                continue;
            }

            *work += order;

            for (_, k, basis) in &pivots {
                *work += 1;

                if row[*k] != 0. {
                    let t = row[*k];

                    for (v, &u) in row.iter_mut().zip(basis) {
                        *v -= t * u;
                    }
                    row[*k] = 0.;
                    *work += order;
                }

                if *work > MAX_WORK {
                    break 'rows;
                }
            }

            let k = (0..order)
                .max_by(|&u, &v| row[u].abs().total_cmp(&row[v].abs()))
                .unwrap();

            let d = row[k];

            if !d.is_finite() || d.abs() < 1e-7 * row_scale.max(1.) {
                continue;
            }

            for v in &mut row {
                *v /= d;
            }
            pivots.push((i, k, row.clone()));

            if pivots.len() == order {
                break;
            }
        }

        Some((cols, pivots))
    }

    // Choose a free coordinate, then back-substitute through the echelon
    // rows to preserve their activities. The first blocking bound can be
    // on a variable or on a row that was inactive at the previous point.
    fn push(
        &self,
        p: &Problem,
        x: &mut [f64],
        cols: &[usize],
        pivots: &[Pivot],
        expired: impl Fn() -> bool,
    ) -> bool {
        let mut d = vec![0.; cols.len()];
        let Some(free) = (0..cols.len()).find(|k| pivots.iter().all(|(_, j, _)| j != k)) else {
            return false;
        };
        d[free] = 1.;

        for (_, k, row) in pivots.iter().rev() {
            d[*k] = -row.iter().zip(&d).map(|(a, b)| a * b).sum::<f64>();
        }

        let mut delta = vec![0.; p.num_vars()];

        for (&j, &v) in cols.iter().zip(&d) {
            delta[j] = v * self.matrix.scale[j];
        }

        if delta.iter().any(|v| !v.is_finite()) {
            return false;
        }

        let derivative = p.sense().sign()
            * cols
                .iter()
                .map(|&j| p.objective()[j] * delta[j])
                .sum::<f64>();

        let mut forward = f64::INFINITY;
        let mut back = f64::INFINITY;
        let mut bound = |value: f64, slope: f64, lo: f64, hi: f64| {
            if slope > 0. {
                forward = forward.min((hi - value) / slope);
                back = back.min((value - lo) / slope);
            } else if slope < 0. {
                forward = forward.min((lo - value) / slope);
                back = back.min((value - hi) / slope);
            }
        };

        let b = p.var_bounds();

        for &j in cols {
            bound(x[j], delta[j], b.lower()[j], b.upper()[j]);
        }

        let b = p.row_bounds();

        for i in 0..p.num_rows() {
            if i % 512 == 0 && expired() {
                return false;
            }
            let slope = p.constraints().row_dot(i, &delta);

            if slope != 0. {
                bound(
                    p.constraints().row_dot(i, x),
                    slope,
                    b.lower()[i],
                    b.upper()[i],
                );
            }
        }

        // Prefer a non-increasing objective when noisy input leaves a
        // choice of signs. Simplex still recomputes all basic values.
        let step = if derivative > 0. && back.is_finite() && back > 0. {
            -back
        } else if forward.is_finite() && forward > 0. {
            forward
        } else if back.is_finite() && back > 0. {
            -back
        } else {
            return false;
        };

        if cols.iter().any(|&j| !(x[j] + step * delta[j]).is_finite()) {
            return false;
        }
        for &j in cols {
            x[j] += step * delta[j];
        }
        true
    }

    fn install(&mut self, p: &Problem, x: &[f64], cols: &[usize], pivots: Vec<Pivot>) {
        let n = p.num_vars();
        let rows = p.row_bounds();

        for (i, k, _) in pivots {
            let j = cols[k];
            self.basic[i] = j;
            self.status[j] = Basic;
            self.status[n + i] = Interval {
                lo: rows.lower()[i],
                hi: rows.upper()[i],
            }
            .nearest(p.constraints().row_dot(i, x));
        }
        if !self
            .factor
            .rebuild(&self.matrix.columns, &mut self.basic, &mut self.weights)
        {
            self.reset(p);
            self.cold = true;
        }
    }
}
