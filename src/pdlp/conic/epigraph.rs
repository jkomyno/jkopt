//! Diagonal Newton trial for squared affine losses in rotated cone form.
//! Eliminate equality-linked cone variables, differentiate through nested
//! losses and recover the duals from the final reverse pass. Only
//! the original conic KKT check can accept the resulting point.

use super::super::{Instant, Point, Problem, Settings};
use super::exhausted;
use crate::Csr;
use core::ops::Range;

struct Loss {
    cone: usize,
    fixed: usize,
    output: usize,
    value: usize,
    scale: f64,
    tails: Range<usize>,
}

struct Link {
    column: usize,
    row: usize,
}

impl Link {
    // The eliminated coordinate occurs in just this defining row.
    // Forward values and both derivatives use only the remaining terms.
    fn terms<'a>(&'a self, a: &'a Csr<f64>) -> impl Iterator<Item = (usize, f64)> + 'a {
        let (cols, values) = a.row(self.row);
        cols.iter().zip(values).filter_map(|(&j, &v)| {
            let j = j as usize;
            (j != self.column).then_some((j, v))
        })
    }
}

struct Reduction {
    losses: Vec<Loss>,
    links: Vec<Link>,
    variables: Vec<usize>,
    bounds: Vec<(usize, usize, f64)>,
}

impl Reduction {
    fn defining_rows(p: &Problem, used: &mut [bool]) -> Vec<usize> {
        let a = p.constraints();
        let rows = p.row_bounds();

        // A cone coordinate can have just one occurrence outside the
        // cones. Index its defining equality without transposing the
        // matrix. The link check below also forbids sharing coordinates
        // between cones.
        for cone in p.cones() {
            used[cone.rows()].fill(true);
        }
        // usize::MAX denotes unseen columns and num_rows() marks
        // repeated or ineligible ones.
        let mut defining = vec![usize::MAX; p.num_vars()];

        for (i, &in_cone) in used.iter().enumerate() {
            if in_cone {
                continue;
            }

            let (cols, values) = a.row(i);

            for (&j, &v) in cols.iter().zip(values) {
                let slot = &mut defining[j as usize];
                *slot = if *slot == usize::MAX && v == -1. && rows.lower()[i] == rows.upper()[i] {
                    i
                } else {
                    p.num_rows()
                };
            }
        }

        defining
    }

    fn new(p: &Problem) -> Option<Self> {
        let a = p.constraints();
        let rows = p.row_bounds();

        let mut used = vec![false; p.num_rows()];

        let mut defining = None;

        let mut auxiliary = vec![false; p.num_vars()];
        let mut losses = Vec::with_capacity(p.cones().len());
        let mut links = Vec::new();

        for cone in p.cones() {
            let block = cone.rows();
            let head = block.start;
            let (cols, values) = a.row(head);
            let (&[left, right], &[k, l]) = (cols, values) else {
                return None;
            };

            if block.len() < 3
                || (k - core::f64::consts::FRAC_1_SQRT_2).abs() > f64::EPSILON
                || k != l
                || a.row(head + 1) != (cols, &[k, -k][..])
                || cone.offset().iter().any(|&v| v != 0.)
            {
                return None;
            }

            let defining = defining.get_or_insert_with(|| Self::defining_rows(p, &mut used));

            // Each cone coordinate has a defining row a'x - z = b.
            let mut link = |column: u32| -> Option<usize> {
                let column = column as usize;

                if core::mem::replace(&mut auxiliary[column], true) {
                    return None;
                }
                let row = defining[column];

                if row >= used.len() || core::mem::replace(&mut used[row], true) {
                    return None;
                }

                let index = links.len();
                links.push(Link { column, row });

                Some(index)
            };
            let mut fixed = link(left)?;
            let mut output = link(right)?;

            let start = output + 1;

            for row in head + 2..block.end {
                let (&[col], &[1.]) = a.row(row) else {
                    return None;
                };
                link(col)?;
            }

            if a.row(links[fixed].row).0.len() != 1 {
                core::mem::swap(&mut fixed, &mut output);
            }
            let fixed_row = links[fixed].row;
            let scale = -rows.lower()[fixed_row];
            let out = &links[output];
            let (indices, coefficients) = a.row(out.row);

            if a.row(fixed_row).0.len() != 1
                || scale <= 0.
                || rows.lower()[out.row] != 0.
                || indices.len() != 2
            {
                return None;
            }

            let index = coefficients.iter().position(|&x| x == 1.)?;
            let value = indices[index] as usize;

            if core::mem::replace(&mut auxiliary[value], true) {
                return None;
            }

            losses.push(Loss {
                cone: head,
                fixed,
                output,
                value,
                scale,
                tails: start..links.len(),
            });
        }

        let mut bounds = Vec::new();

        for (i, &taken) in used.iter().enumerate() {
            if !taken {
                let (&[col], &[v]) = a.row(i) else {
                    return None;
                };
                bounds.push((i, col as usize, v));
            }
        }

        let variables = auxiliary
            .iter()
            .enumerate()
            .filter_map(|(j, &skip)| (!skip).then_some(j))
            .collect();

        Some(Self {
            losses,
            links,
            variables,
            bounds,
        })
    }

    fn forward(&self, p: &Problem, x: &mut [f64]) {
        for loss in &self.losses {
            x[self.links[loss.fixed].column] = loss.scale;
            let mut sum = 0.;

            for link in &self.links[loss.tails.clone()] {
                let v = link
                    .terms(p.constraints())
                    .map(|(j, a)| a * x[j])
                    .sum::<f64>()
                    - p.row_bounds().lower()[link.row];
                x[link.column] = v;
                sum += v * v;
            }
            let output = 0.5 * sum / loss.scale;
            x[self.links[loss.output].column] = output;
            x[loss.value] = output;
        }
    }

    fn reverse(
        &self,
        a: &Csr<f64>,
        point: &mut Point,
        g: &mut [f64],
        h: &mut [f64],
        partial: &mut Vec<f64>,
    ) {
        let Point { x, y } = point;

        for loss in self.losses.iter().rev() {
            // For t = ||r||²/(2s), the tail multiplier is -g_t r/s.
            // Propagate the diagonal Hessian approximation through t.
            let price = g[loss.value];
            let curvature = h[loss.value];
            y[self.links[loss.output].row] = price;

            let tails = &self.links[loss.tails.clone()];
            let shared = curvature != 0. && tails.len() > 1;

            if shared && partial.is_empty() {
                partial.resize(g.len(), 0.);
            }

            for link in tails {
                let d = x[link.column] / loss.scale;
                let slope = price * d;
                let weight = if shared {
                    price / loss.scale
                } else {
                    price / loss.scale + curvature * d * d
                };

                for (col, v) in link.terms(a) {
                    g[col] += slope * v;
                    h[col] += weight * v * v;

                    if shared {
                        partial[col] += d * v;
                    }
                }
            }

            // The outer curvature multiplies (∂t/∂x_j)². Sum the
            // contributions of all residuals before squaring, since
            // they may reinforce or cancel. Take each sum only once.
            if shared {
                for link in tails {
                    for (col, _) in link.terms(a) {
                        let dt = core::mem::take(&mut partial[col]);
                        h[col] += curvature * dt * dt;
                    }
                }
            }
        }
    }

    // Intermediate steps need only the derivatives. Recover the cone
    // and equality multipliers once, using the final propagated prices.
    fn recover(&self, a: &Csr<f64>, point: &mut Point) {
        let Point { x, y } = point;

        for loss in &self.losses {
            let head = loss.cone;
            let price = y[self.links[loss.output].row];
            let fixed = &self.links[loss.fixed];

            y[fixed.row] = price * x[loss.value] / loss.scale;
            let k = a.row(head).1[0];
            y[head] = (y[fixed.row] + price) / (2. * k);
            y[head + 1] = (y[fixed.row] - price) / (2. * k);

            if loss.fixed > loss.output {
                y[head + 1] = -y[head + 1];
            }

            for (i, link) in self.links[loss.tails.clone()].iter().enumerate() {
                let slope = price * (x[link.column] / loss.scale);
                y[head + 2 + i] = -slope;
                y[link.row] = -slope;
            }
        }
    }
}

// Reserve at least half the iteration budget for PDHG and stop trying
// Newton steps once half the wall-clock budget has elapsed.
pub(in crate::pdlp) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    if exhausted(settings, start, *used) {
        return None;
    }
    #[cfg(feature = "direct")]
    if let &[s, offset, _] = p.cones().first()?.offset()
        && s > 0.
        && s == offset
    {
        return affine(p, settings, start, used);
    }
    let reduction = Reduction::new(p)?;
    // The defining rows use only free variables and the values of other
    // losses. Trailing cone coordinates need no Newton workspace.
    let width = reduction
        .variables
        .last()
        .copied()
        .into_iter()
        .chain(reduction.losses.iter().map(|l| l.value))
        .max()
        .map_or(0, |j| j + 1);
    let mut point = Point::zero(p);
    let mut lo = p.var_bounds().lower()[..width].to_vec();
    let mut hi = p.var_bounds().upper()[..width].to_vec();
    let rows = p.row_bounds();

    for &(i, j, v) in &reduction.bounds {
        let (l, u) = (rows.lower()[i] / v, rows.upper()[i] / v);
        lo[j] = lo[j].max(l.min(u));
        hi[j] = hi[j].min(l.max(u));

        if lo[j] > hi[j] {
            return None;
        }
    }
    for &j in &reduction.variables {
        point.x[j] = 0_f64.clamp(lo[j], hi[j]);
    }

    let mut g = vec![0.; width];
    let mut h = g.clone();
    let mut partial = Vec::new();

    // A diagonal step can cycle on coupled residuals. Cap the trial
    // and let PDHG take over if the coordinates fail to settle.
    for _ in 0..32 {
        if exhausted(settings, start, *used) {
            return None;
        }

        *used += 1;
        settings.report(*used);

        reduction.forward(p, &mut point.x);
        h.fill(0.);

        for (v, c) in g.iter_mut().zip(p.objective()) {
            *v = p.sense().sign() * c;
        }
        reduction.reverse(p.constraints(), &mut point, &mut g, &mut h, &mut partial);

        let mut changed = false;

        for &j in &reduction.variables {
            if h[j] > 0. {
                let value = (point.x[j] - g[j] / h[j]).clamp(lo[j], hi[j]);

                if (value - point.x[j]).abs() > 1e-14 * (1. + value.abs()) {
                    point.x[j] = value;
                    changed = true;
                }
            }
        }
        if !changed {
            reduction.recover(p.constraints(), &mut point);

            for &(i, j, v) in &reduction.bounds {
                let price = g[j] / v;
                let side = if price > 0. {
                    rows.lower()[i]
                } else {
                    rows.upper()[i]
                };

                if point.x[j] == side / v {
                    point.y[i] = price;
                    g[j] = 0.;
                }
            }
            return Some(point);
        }
    }
    None
}

// An affine cone (s+t, s-t, ax+b) with s positive is a quadratic
// epigraph 4st >= (ax+b)^2. If the t's are summed into a single
// objective variable, their prices are known before factorization.
// Try the equality-constrained minimizer with all inequalities slack.
#[cfg(feature = "direct")]
fn affine(p: &Problem, settings: &Settings, start: Instant, used: &mut u64) -> Option<Point> {
    use crate::pdlp::direct::Factorization;
    use faer::sparse::Triplet;

    let n = p.num_vars();
    let a = p.constraints();
    let bounds = p.row_bounds();
    let mut costs = p.objective().iter().enumerate().filter(|&(_, c)| *c != 0.);
    let (z, &cost) = costs.next()?;

    if costs.next().is_some() || n + p.num_rows() > 4096 {
        return None;
    }

    let at = a.transpose();
    let (&[row], &[coefficient]) = at.row(z) else {
        return None;
    };
    let row = row as usize;

    if bounds.lower()[row] != bounds.upper()[row] {
        return None;
    }

    let price = cost * p.sense().sign() / coefficient;
    let equalities: Vec<_> = (0..p.num_rows())
        .filter(|&i| i != row && bounds.lower()[i] == bounds.upper()[i])
        .collect();

    let size = n + equalities.len();
    let mut rhs = vec![0.; size];
    let mut entries = Vec::new();
    let mut terms = Vec::new();

    for cone in p.cones() {
        let i = cone.rows().start;
        let &[s, offset, b] = cone.offset() else {
            return None;
        };

        let (&[t], &[1.]) = a.row(i) else { return None };
        let (&[j], &[v]) = a.row(i + 2) else {
            return None;
        };

        if s <= 0. || s != offset || a.row(i + 1) != (&[t][..], &[-1.][..]) {
            return None;
        }
        let (cols, weights) = a.row(row);
        let weight = -price * weights[cols.binary_search(&t).ok()?];

        if weight <= 0. || at.row(t as usize).0.len() != 3 {
            return None;
        }

        let j = j as usize;
        let factor = weight / (2. * s);
        entries.push(Triplet::new(j, j, factor * v * v));
        rhs[j] -= factor * v * b;
        terms.push((i, t as usize, s, b, weight));
    }
    for (r, &i) in equalities.iter().enumerate() {
        let (cols, values) = a.row(i);

        for (&j, &v) in cols.iter().zip(values) {
            entries.push(Triplet::new(j as usize, n + r, v));
        }

        rhs[n + r] = bounds.lower()[i];
    }

    // Redundant equalities and unused coordinates leave zero pivots.
    // Regularize the factor only, refining against the original system.
    let original = entries.len();

    for i in 0..size {
        entries.push(Triplet::new(i, i, if i < n { 1e-8 } else { -1e-8 }));
    }

    if exhausted(settings, start, *used) {
        return None;
    }

    let mut factor = Factorization::factor(size, &entries).ok()?;
    let mut step = rhs.clone();
    let mut point = Point::zero(p);

    let mut solution = vec![0.; size];

    for _ in 0..4 {
        if exhausted(settings, start, *used) {
            return None;
        }

        *used += 1;
        settings.report(*used);

        factor.solve_in_place(&mut step);

        for (x, d) in solution.iter_mut().zip(&step) {
            *x += d;
        }
        step.copy_from_slice(&rhs);

        for e in &entries[..original] {
            step[e.row] -= e.val * solution[e.col];

            if e.row != e.col {
                step[e.col] -= e.val * solution[e.row];
            }
        }
    }

    point.x.copy_from_slice(&solution[..n]);

    for (&i, &y) in equalities.iter().zip(&solution[n..]) {
        point.y[i] = -y;
    }
    for (i, t, s, b, weight) in terms {
        let residual = a.row_dot(i + 2, &point.x) + b;
        let value = residual * residual / (4. * s);
        point.x[t] = value;
        let factor = weight / (2. * s);
        point.y[i] = factor * (s + value);
        point.y[i + 1] = factor * (value - s);
        point.y[i + 2] = -factor * residual;
    }
    point.y[row] = price;
    point.x[z] = (bounds.lower()[row] - a.row_dot(row, &point.x)) / coefficient;
    Some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, SecondOrderCone, Solver, Status};
    use core::f64::consts::FRAC_1_SQRT_2 as K;

    #[test]
    fn interleaved_cone_coordinate_keeps_both_neighbors_and_the_last_price() {
        // max -t with t >= (x + y)^2, x >= 1 and y >= 2.
        // In the third equality the eliminated column lies between x and y.
        let inf = f64::INFINITY;
        let p = Problem::maximize(
            vec![0., 0., 0., 0., 0., -1.],
            Csr::from_triplets(
                6,
                6,
                [
                    (0, 1, -1.),
                    (1, 2, -1.),
                    (1, 5, 1.),
                    (2, 0, 1.),
                    (2, 3, -1.),
                    (2, 4, 1.),
                    (3, 1, K),
                    (3, 2, K),
                    (4, 1, K),
                    (4, 2, -K),
                    (5, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![-0.5, 0., 0., -inf, -inf, -inf],
                vec![-0.5, 0., 0., inf, inf, inf],
            )
            .unwrap(),
            Bounds::new(vec![1., -inf, -inf, -inf, 2., -inf], vec![inf; 6]).unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(3, vec![0.; 3]).unwrap()])
        .unwrap();
        let mut used = 0;
        let point = solve(&p, &Settings::default(), Instant::now(), &mut used).unwrap();
        assert_eq!(point.x, [1., 0.5, 9., 3., 2., 9.]);
        let mut products = crate::pdlp::kkt::Products::default();
        assert!(crate::pdlp::kkt::evaluate(&p, &point.x, &point.y, &mut products).worst() < 1e-14);
    }

    #[test]
    fn nested_squares_price_the_final_residuals_and_reject_shared_coordinates() {
        // min u >= t², t >= x² + (x+1)², x >= l.
        let make = |bound_column, l| {
            let inf = f64::INFINITY;
            let mut cost = vec![0.; 10];
            cost[2] = 1.;

            let mut lower = vec![-0.5, 0., 0., -1., -0.5, 0., 0., l];
            let mut upper = lower.clone();
            upper[7] = inf;
            lower.resize(15, -inf);
            upper.resize(15, inf);

            Problem::minimize(
                cost,
                Csr::from_triplets(
                    15,
                    10,
                    [
                        (0, 3, -1.),
                        (1, 1, 1.),
                        (1, 4, -1.),
                        (2, 0, 1.),
                        (2, 5, -1.),
                        (3, 0, 1.),
                        (3, 6, -1.),
                        (4, 7, -1.),
                        (5, 2, 1.),
                        (5, 8, -1.),
                        (6, 1, 1.),
                        (6, 9, -1.),
                        (7, bound_column, 1.),
                        (8, 3, K),
                        (8, 4, K),
                        (9, 3, K),
                        (9, 4, -K),
                        (10, 5, 1.),
                        (11, 6, 1.),
                        (12, 7, K),
                        (12, 8, K),
                        (13, 7, K),
                        (13, 8, -K),
                        (14, 9, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(lower, upper).unwrap(),
                Bounds::free(10),
            )
            .unwrap()
            .with_cones(vec![
                SecondOrderCone::new(8, vec![0.; 4]).unwrap(),
                SecondOrderCone::new(12, vec![0.; 3]).unwrap(),
            ])
            .unwrap()
        };
        let p = make(0, -0.25);
        let mut used = 0;
        let point = solve(&p, &Settings::default(), Instant::now(), &mut used).unwrap();
        assert!(used > 1);
        assert_eq!(&point.x[..3], &[-0.25, 0.625, 0.390625]);
        assert_eq!(point.y[7], 1.25);
        assert_eq!(&point.y[10..12], &[0.625, -1.875]);
        assert_eq!(point.y[14], -1.25);
        let mut products = crate::pdlp::kkt::Products::default();
        assert!(crate::pdlp::kkt::evaluate(&p, &point.x, &point.y, &mut products).worst() < 1e-14);

        // At the interior minimizer the two residuals have opposite
        // derivatives of their squares. Missing their cancellation
        // exhausts the Newton budget.
        let p = make(0, -1.);
        let mut used = 0;
        let point = solve(&p, &Settings::default(), Instant::now(), &mut used).unwrap();
        assert!((point.x[0] + 0.5).abs() < 1e-14);
        assert_eq!(point.y[7], 0.);
        assert!(crate::pdlp::kkt::evaluate(&p, &point.x, &point.y, &mut products).worst() < 1e-14);

        // A bound on the cone coordinate itself is a second use.
        assert!(Reduction::new(&make(5, -0.25)).is_none());
    }

    #[test]
    fn linked_square_recovers_duals_and_rejects_an_invalid_trial() {
        // min t, with t >= (x+1)^2, x >= 1. The output is first,
        // so recovery must reverse the sign on the rotated coordinate.
        let inf = f64::INFINITY;
        let problem = |lower| {
            Problem::minimize(
                vec![1., 0., 0., 0., 0.],
                Csr::from_triplets(
                    7,
                    5,
                    [
                        (0, 0, 1.),
                        (0, 2, -1.),
                        (1, 3, -1.),
                        (2, 1, 1.),
                        (2, 4, -1.),
                        (3, 1, 1.),
                        (4, 2, K),
                        (4, 3, K),
                        (5, 2, K),
                        (5, 3, -K),
                        (6, 4, 1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![0., -0.5, -1., 1., -inf, -inf, -inf],
                    vec![0., -0.5, -1., inf, inf, inf, inf],
                )
                .unwrap(),
                Bounds::new(vec![lower, -inf, -inf, -inf, -inf], vec![inf; 5]).unwrap(),
            )
            .unwrap()
            .with_cones(vec![SecondOrderCone::new(4, vec![0.; 3]).unwrap()])
            .unwrap()
        };

        let settings = Settings {
            tolerance: 1e-9,
            ..Settings::default()
        };

        let p = problem(-inf);
        let mut solver = Solver::new_socp(&p, settings.clone()).unwrap();
        let solution = solver.solve();
        assert_eq!(solution.status, Status::Optimal);
        assert_eq!(solution.objective, 4.);
        assert_eq!(solution.y[3], 4.);
        assert_eq!(solution.iterations, 1);
        assert_eq!(solver.solve().iterations, 0);

        // A separate bound on the epigraph makes the trial infeasible.
        // Original-unit verification must discard it and resume PDHG.
        let p = problem(5.);
        let solution = Solver::new_socp(&p, settings).unwrap().solve();
        assert_eq!(solution.status, Status::Optimal);
        assert!(solution.iterations > 1);
        assert!((solution.objective - 5.).abs() < 1e-7);
    }

    #[cfg(feature = "direct")]
    #[test]
    fn affine_square_with_a_redundant_equality() {
        // min z = 2t, with 4t >= (x-4)^2 and x fixed twice.
        let inf = f64::INFINITY;
        let p = Problem::minimize(
            vec![0., 0., 1.],
            Csr::from_triplets(
                6,
                3,
                [
                    (0, 0, 1.),
                    (1, 0, -1.),
                    (2, 1, 1.),
                    (3, 0, 2.),
                    (3, 2, -1.),
                    (4, 1, 1.),
                    (5, 1, 2.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![-inf, -inf, -inf, 0., 1., 2.],
                vec![inf, inf, inf, 0., 1., 2.],
            )
            .unwrap(),
            Bounds::free(3),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(0, vec![1., 1., -4.]).unwrap()])
        .unwrap();

        let settings = Settings {
            tolerance: 1e-10,
            ..Settings::default()
        };
        let answer = Solver::new_socp(&p, settings).unwrap().solve();
        assert_eq!(answer.status, Status::Optimal);
        assert_eq!(answer.iterations, 4);
        assert!((answer.objective - 4.5).abs() < 1e-9);
    }
}
