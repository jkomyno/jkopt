//! Minimize the maximum of a linear cost and a convex quadratic
//! over a product of simplices. Recover the original cone multipliers
//! and let the ordinary SOCP residual check judge the trial.

use super::super::{Instant, Point, Problem, Settings, kkt};
use crate::Csr;

struct Choice {
    column: usize,
    linear: f64,
    cost: f64,
    load: Vec<(usize, f64)>,
    curvature: f64,
}

struct Group {
    row: usize,
    choices: Vec<Choice>,
    support: Vec<usize>,
    overlap: bool,
}

enum Form {
    // (1+w, 1-w, z) in Q, w = t - cost'x.
    Direct {
        head: usize,
        second: usize,
    },
    // (h,z) and (u,v,h) in Q, u+v=1, u-v=2w.
    Nested {
        outer: usize,
        sum: usize,
        difference: usize,
        join: usize,
    },
}

struct Assignment {
    t: usize,
    price: usize,
    slack: usize,
    form: Form,
    first: usize,
    tails: Vec<(usize, usize)>,
    groups: Vec<Group>,
    columns: Csr<f64>,
}

fn entry(a: &Csr<f64>, i: usize, j: usize) -> f64 {
    let (cols, values) = a.row(i);
    cols.binary_search(&(j as u32)).map_or(0., |k| values[k])
}

impl Form {
    // The cone enforces t >= c'x + h ||Bx||² / 2.
    fn curvature(&self) -> f64 {
        match self {
            Self::Direct { .. } => 0.5,
            Self::Nested { .. } => 1.,
        }
    }

    fn cost(&self) -> (usize, f64) {
        match *self {
            Self::Direct { head, .. } => (head, -1.),
            Self::Nested { difference, .. } => (difference, 0.5),
        }
    }
}

impl Assignment {
    fn new(p: &Problem) -> Option<Self> {
        let a = p.constraints();
        let bounds = p.row_bounds();
        let vars = p.var_bounds();
        let mut costs = p.objective().iter().enumerate().filter(|(_, c)| **c != 0.);
        let (t, &cost) = costs.next()?;

        if costs.next().is_some() || cost * p.sense().sign() != 1. {
            return None;
        }
        // Each coordinate is a free variable copied into a single
        // cone row. All remaining rows must be defining equalities
        // or disjoint unit sums. Do not rely on row or column order.
        if !(1..=2).contains(&p.cones().len()) {
            return None;
        }

        if vars.upper()[t].is_finite() || (vars.lower()[t].is_finite() && vars.lower()[t] != 0.) {
            return None;
        }

        let mut used = vec![false; p.num_rows()];

        let mut taken = vec![false; p.num_vars()];
        taken[t] = true;

        for cone in p.cones() {
            if cone.offset().iter().any(|&v| v != 0.) {
                return None;
            }
            for i in cone.rows() {
                let (&[j], &[1.]) = a.row(i) else { return None };

                if std::mem::replace(&mut taken[j as usize], true)
                    || vars.lower()[j as usize].is_finite()
                    || vars.upper()[j as usize].is_finite()
                {
                    return None;
                }

                used[i] = true;
            }
        }

        let columns = a.transpose();
        let outer = |block: &crate::SecondOrderCone| {
            let (cols, _) = a.row(block.rows().start);
            block.rows().len() == 3 && cols.len() == 1 && columns.row(cols[0] as usize).0.len() == 3
        };
        let (main, small) = match p.cones() {
            [one] => (one, None),
            [a, b] if outer(b) => (a, Some(b)),
            [a, b] if outer(a) => (b, Some(a)),
            _ => return None,
        };

        if columns.row(t).0.len() != if small.is_some() { 2 } else { 3 } {
            return None;
        }

        let var = |i| a.row(i).0[0] as usize;
        let link = |i: usize| {
            let (rows, _) = columns.row(var(i));
            let &[j, k] = rows else { return None };
            Some(if j as usize == i { k } else { j } as usize)
        };

        let mut claim = |i: usize, rhs: f64| {
            (!std::mem::replace(&mut used[i], true)
                && bounds.lower()[i] == rhs
                && bounds.upper()[i] == rhs)
                .then_some(())
        };

        let mut block = main.rows();
        let first = block.next()?;
        let form = if let Some(small) = small {
            let u = small.rows().start;
            let join = link(first)?;
            let (rows, _) = columns.row(var(u));

            if columns.row(var(u + 1)).0.len() != 3
                || link(u + 2)? != join
                || a.row(join).0.len() != 2
                || entry(a, join, var(first)) != -1.
                || entry(a, join, var(u + 2)) != 1.
            {
                return None;
            }

            let [sum, difference] = {
                let mut other = rows.iter().map(|&i| i as usize).filter(|&i| i != u);
                let (i, j) = (other.next()?, other.next()?);

                if entry(a, i, t) == 0. { [i, j] } else { [j, i] }
            };

            if a.row(sum).0.len() != 2
                || entry(a, sum, var(u)) != 1.
                || entry(a, sum, var(u + 1)) != 1.
                || entry(a, difference, t) != -2.
                || entry(a, difference, var(u)) != 1.
                || entry(a, difference, var(u + 1)) != -1.
            {
                return None;
            }
            claim(sum, 1.)?;
            claim(difference, 0.)?;
            claim(join, 0.)?;

            Form::Nested {
                outer: u,
                sum,
                difference,
                join,
            }
        } else {
            let next = block.next()?;
            let (head, second) = (link(first)?, link(next)?);

            if entry(a, head, var(first)) != -1.
                || entry(a, second, var(next)) != -1.
                || entry(a, head, t) != 1.
                || entry(a, second, t) != -1.
            {
                return None;
            }
            claim(head, -1.)?;
            claim(second, -1.)?;

            Form::Direct { head, second }
        };

        let mut tails = Vec::new();

        let mut index = vec![None; p.num_rows()];

        for i in block {
            let row = link(i)?;
            claim(row, 0.)?;

            let col = var(i);
            let scale = -1. / entry(a, row, col);

            if !scale.is_finite() {
                return None;
            }
            index[row] = Some((tails.len(), scale));
            tails.push((row, col));
        }

        let price = columns
            .row(t)
            .0
            .iter()
            .map(|&i| i as usize)
            .find(|&i| !used[i])?;

        if bounds.lower()[price] != 0. || bounds.upper()[price] != 0. {
            return None;
        }
        used[price] = true;
        let d = entry(a, price, t);
        let (loss, factor) = form.cost();
        let mut groups = Vec::new();

        let mut last_group = vec![None; tails.len()];

        for (i, &skip) in used.iter().enumerate() {
            if skip {
                continue;
            }

            let (cols, values) = a.row(i);

            if bounds.lower()[i] != 1.
                || bounds.upper()[i] != 1.
                || cols.is_empty()
                || values.iter().any(|&v| v != 1.)
            {
                return None;
            }
            let mut choices = Vec::with_capacity(cols.len());
            let mut overlap = false;

            for &j in cols {
                let j = j as usize;

                if std::mem::replace(&mut taken[j], true)
                    || vars.lower()[j] != 0.
                    || vars.upper()[j] < 1.
                {
                    return None;
                }
                let (rows, values) = columns.row(j);
                let (mut linear, mut cost, mut curvature) = (0., 0., 0.);
                let mut load = Vec::with_capacity(rows.len().saturating_sub(1));

                for (&k, &v) in rows.iter().zip(values) {
                    let k = k as usize;

                    if let Some((r, scale)) = index[k] {
                        overlap |= last_group[r].replace(i) == Some(i);
                        let value = scale * v;
                        load.push((r, value));
                        curvature += value * value;
                    } else if k == price {
                        linear = -v / d;
                    } else if k == loss {
                        cost = factor * v;
                    }
                }
                if let Form::Direct { second, .. } = form
                    && entry(&columns, j, second) != cost
                {
                    return None;
                }
                if !linear.is_finite() || !cost.is_finite() || !curvature.is_finite() {
                    return None;
                }
                choices.push(Choice {
                    column: j,
                    linear,
                    cost,
                    load,
                    curvature: form.curvature() * curvature,
                });
            }
            groups.push(Group {
                row: i,
                choices,
                support: Vec::new(),
                overlap,
            });
        }

        let mut rest = taken.iter().enumerate().filter(|(_, v)| !**v);
        let slack = rest.next()?.0;

        if rest.next().is_some()
            || groups.is_empty()
            || columns.row(slack).0 != [price as u32]
            || vars.lower()[slack] != 0.
            || vars.upper()[slack].is_finite()
            || entry(a, price, slack) * d >= 0.
        {
            return None;
        }

        Some(Self {
            t,
            price,
            slack,
            form,
            first,
            tails,
            groups,
            columns,
        })
    }

    // A dense equality can lose more than the entire residual budget
    // when subtracting its two large sides. On the purely quadratic
    // branch a small mass transfer among active choices costs only
    // second order at stationarity. Keep 32 fractional bits, leaving
    // 21 bits for integer costs and their sums. Preserve the unrounded
    // supporting prices and still require the full original KKT test.
    fn round_primal(&self, p: &Problem, point: &mut Point, tolerance: f64) {
        const GRID: f64 = (1_u64 << 32) as f64;
        let mut rounded = Point::zero(p);

        for group in &self.groups {
            let mut largest = group.choices[0].column;
            let mut rest = 1.;

            for c in &group.choices {
                let j = c.column;

                if point.x[j] > point.x[largest] {
                    largest = j;
                }
                rounded.x[j] = (point.x[j] * GRID).round() / GRID;
                rest -= rounded.x[j];
            }
            rounded.x[largest] += rest;
        }
        let candidate = self.recover(p, rounded, 1.);

        if kkt::evaluate(p, &candidate.x, &point.y, &mut kkt::Products::default()).worst()
            <= tolerance
        {
            point.x = candidate.x;
        }
    }

    // eta prices the quadratic epigraph and 1-eta the linear one.
    // The cone prices are supporting normals at the recovered loads.
    fn recover(&self, p: &Problem, mut point: Point, eta: f64) -> Point {
        let a = p.constraints();
        let (x, y) = (&mut point.x, &mut point.y);
        let var = |i| a.row(i).0[0] as usize;
        let first = self.first;
        let mut norm = 0.;

        for &(i, j) in &self.tails {
            let d = entry(a, i, j);
            let v = -a.row_dot(i, x) / d;
            x[j] = v;
            norm += v * v;
            y[i] = eta * self.form.curvature() * v / d;
        }
        let d = entry(a, self.price, self.t);
        let linear = -a.row_dot(self.price, x) / d;
        let (row, factor) = self.form.cost();
        let loss = factor * a.row_dot(row, x);
        x[self.t] = linear.max(loss + self.form.curvature() * norm / 2.);
        x[self.slack] = -a.row_dot(self.price, x) / entry(a, self.price, self.slack);
        y[self.price] = (1. - eta) / d;
        let w = x[self.t] - loss;

        match self.form {
            Form::Direct { head, second } => {
                x[var(first)] = 1. + w;
                x[var(first + 1)] = 1. - w;
                y[head] = eta * (1. + norm / 4.) / 2.;
                y[second] = eta * (norm / 4. - 1.) / 2.;
            }
            Form::Nested {
                outer: u,
                sum,
                difference,
                join,
            } => {
                x[var(first)] = norm.sqrt();
                x[var(u)] = 0.5 + w;
                x[var(u + 1)] = 0.5 - w;
                x[var(u + 2)] = norm.sqrt();
                y[sum] = -eta * norm / 2.;
                y[difference] = -eta / 2.;
                y[join] = eta * norm.sqrt();
            }
        }
        for cone in p.cones() {
            for row in cone.rows() {
                y[row] = -self.columns.row_dot(var(row), y);
            }
        }

        // Each unit sum gets the smallest remaining price, keeping
        // all nonnegative choices dual feasible.
        for group in &self.groups {
            y[group.row] = -group
                .choices
                .iter()
                .map(|c| self.columns.row_dot(c.column, y))
                .fold(f64::NEG_INFINITY, f64::max);
        }

        point
    }
}

impl Choice {
    fn add(&self, z: &mut [f64], weight: f64) {
        for &(i, a) in &self.load {
            z[i] += weight * a;
        }
    }

    fn gradient(&self, z: &[f64], eta: f64, h: f64) -> f64 {
        let product = self.load.iter().map(|&(i, a)| a * z[i]).sum::<f64>();
        (1. - eta) * self.linear + eta * (self.cost + h * product)
    }
}

impl Group {
    // Transfer mass from the most expensive occupied column to the
    // cheapest candidate. Clipping preserves the unit sum. Relaxation
    // below two decreases the quadratic along a nonzero step.
    fn exchange(&self, x: &mut [f64], z: &mut [f64], eta: f64, h: f64, delta: &mut [f64]) {
        if self.support.len() < 2 {
            return;
        }

        let (mut best, mut worst) = (0, 0);
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);

        for &i in &self.support {
            let c = &self.choices[i];
            let g = c.gradient(z, eta, h);

            if g < low {
                low = g;
                best = i;
            }
            if x[c.column] > 0. && g > high {
                high = g;
                worst = i;
            }
        }
        if high <= low {
            return;
        }

        let (enter, leave) = (&self.choices[best], &self.choices[worst]);
        // The second derivative uses ||B_enter - B_leave||². Subtract
        // before squaring when columns can overlap, especially when
        // nearly equal loads would cancel in a Gram matrix.
        let curvature = eta
            * if self.overlap {
                enter.add(delta, 1.);
                leave.add(delta, -1.);

                let mut squared = 0.;

                for &(i, _) in enter.load.iter().chain(&leave.load) {
                    let v = std::mem::take(&mut delta[i]);
                    squared += v * v;
                }
                h * squared
            } else {
                enter.curvature + leave.curvature
            };

        let available = x[leave.column];
        let step = if curvature > 0. {
            let relaxation = if self.overlap { 1. } else { 1.5 };
            (relaxation * (high - low) / curvature).min(available)
        } else {
            available
        };
        x[leave.column] -= step;
        x[enter.column] += step;
        enter.add(z, step);
        leave.add(z, -step);
    }
}

// A minimizer of the weighted cost can jump as eta crosses a tie.
// Keep a primal assignment on each side so we can mix across the jump.
#[derive(Default)]
struct Endpoint {
    x: Vec<f64>,
    linear: f64,
    difference: f64,
}

impl Endpoint {
    fn save(&mut self, x: &[f64], linear: f64, loss: f64) {
        self.x.clear();
        self.x.extend_from_slice(x);
        self.linear = linear;
        self.difference = linear - loss;
    }

    fn crossing(&self, linear: f64, loss: f64, target: f64) -> Option<f64> {
        if self.x.is_empty() {
            return None;
        }

        // L and the chord of Q agree here. Convexity puts Q below
        // that chord, so L bounds both costs of the mixed assignment.
        let difference = linear - loss;
        let weight = difference / (difference - self.difference);
        let upper = (1. - weight) * linear + weight * self.linear;
        (upper <= target).then_some(weight)
    }
}

pub(in crate::pdlp) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    if super::exhausted(settings, start, *used) {
        return None;
    }

    let mut model = Assignment::new(p)?;
    let h = model.form.curvature();
    let mut point = Point::zero(p);

    let mut z = vec![0.; model.tails.len()];
    let mut delta = vec![0.; z.len()];
    let x = &mut point.x;

    for group in &model.groups {
        let c = group
            .choices
            .iter()
            .min_by(|a, b| a.cost.total_cmp(&b.cost))?;
        x[c.column] = 1.;
        c.add(&mut z, 1.);
    }

    // Minimize (1-eta) L + eta Q on the product of simplices. At
    // eta=1 the quadratic may already dominate. Otherwise bracket
    // the crossing, where the two epigraph prices can mix.
    let (mut low, mut high, mut eta) = (0., 1., 1.);
    let mut left = Endpoint::default();
    let mut right = Endpoint::default();

    let mut polish = None;

    for _ in 0..4096 {
        if super::exhausted(settings, start, *used) {
            break;
        }

        *used += 1;
        settings.report(*used);
        let norm = h * z.iter().map(|v| v * v).sum::<f64>() / 2.;
        let (mut linear, mut loss, mut lower) = (0., norm, -eta * norm);

        for g in &mut model.groups {
            // The tangent has intercept -eta*h*||Bx||²/2. Minimize
            // its linear part on each simplex to obtain a lower bound.
            let mut price = f64::INFINITY;
            let mut best = 0;

            g.support.clear();

            for (i, c) in g.choices.iter().enumerate() {
                if x[c.column] > 0. {
                    g.support.push(i);
                    linear += c.linear * x[c.column];
                    loss += c.cost * x[c.column];
                }
                let gradient = c.gradient(&z, eta, h);

                if gradient < price {
                    price = gradient;
                    best = i;
                }
            }
            if x[g.choices[best].column] == 0. {
                g.support.push(best);
            }

            lower += price;
        }
        let upper = linear.max(loss);
        let tol = settings.tolerance * (1. + upper.abs());

        if !lower.is_finite() || !upper.is_finite() || settings.expired(start) {
            break;
        }
        let gap = upper - lower;

        if gap <= tol {
            let d = entry(p.constraints(), model.price, model.t);
            let round = eta == 1. && settings.tolerance < f64::EPSILON * (d * upper).abs();

            if eta != 1. || round || settings.tolerance <= 1e-10 || gap <= 0.001 * tol {
                let mut answer = model.recover(p, point, eta);

                if round {
                    model.round_primal(p, &mut answer, settings.tolerance);
                }
                return Some(answer);
            }

            // On the purely quadratic branch keep the smallest gap
            // while trying up to eight more pricing rounds.
            let (best, assignment, first) = polish.get_or_insert_with(|| (gap, x.clone(), *used));

            if gap < *best {
                *best = gap;
                assignment.clone_from(x);
            }

            if *used - *first >= 8 {
                break;
            }
        } else if polish.is_some() {
            break;
        } else if eta * loss + (1. - eta) * linear - lower <= tol * 0.25 {
            let opposite = if linear > loss {
                high = eta;
                right.save(x, linear, loss);
                &left
            } else {
                low = eta;
                left.save(x, linear, loss);
                &right
            };

            // First localize the price. A tight objective gap alone can
            // still leave a poorly determined multiplier at a smooth crossing.
            if high - low <= settings.tolerance
                && let Some(weight) = opposite.crossing(linear, loss, lower + tol)
            {
                // Keep the supporting prices that produced the lower
                // bound. Only the primal assignment is interpolated.
                let mut mixed = Point::zero(p);

                for ((v, &a), &b) in mixed.x.iter_mut().zip(x.iter()).zip(&opposite.x) {
                    *v = (1. - weight) * a + weight * b;
                }

                let mut answer = model.recover(p, point, eta);
                answer.x = model.recover(p, mixed, eta).x;
                return Some(answer);
            }

            // The difference between the two costs is monotone in eta.
            // Interpolate inside the bracket and force progress on ties.
            let fraction = if left.x.is_empty() || right.x.is_empty() {
                0.5
            } else {
                (left.difference / (left.difference - right.difference)).clamp(0.1, 0.9)
            };
            eta = low + fraction * (high - low);

            if eta == low || eta == high {
                return None;
            }

            continue;
        }

        // Reprice all choices once per iteration. Between full passes
        // work only on the current support plus one candidate per group.
        for _ in 0..32 {
            if settings.expired(start) {
                return None;
            }

            for group in &model.groups {
                group.exchange(x, &mut z, eta, h, &mut delta);
            }
        }
    }

    let (_, values, _) = polish?;
    point.x = values;
    Some(model.recover(p, point, 1.))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, SecondOrderCone, Solver, Status};

    enum Shape {
        Nested,
        Direct,
        Close,
        Tied,
    }

    // min max(x0, (x1-x0)^2) over x0+x1=1, x>=0. The pieces meet
    // at x0=1/4, with derivatives 1 and -2, hence prices 2/3 and 1/3.
    fn example(shape: Shape, mass: f64) -> Problem {
        let inf = f64::INFINITY;
        let mut entries = vec![(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 2, -1.), (1, 3, 1.)];
        let (mut lower, coordinates) = if matches!(shape, Shape::Nested) {
            entries.extend([
                (2, 0, -1.),
                (2, 1, 1.),
                (2, 5, -1.),
                (3, 0, -1.),
                (3, 1, 1.),
                (3, 6, -1.),
                (4, 7, 1.),
                (4, 8, 1.),
                (5, 4, -1.),
                (5, 9, 1.),
                (6, 2, -2.),
                (6, 7, 1.),
                (6, 8, -1.),
            ]);
            (vec![mass, 0., 0., 0., 1., 0., 0.], vec![7, 8, 9, 4, 5, 6])
        } else {
            entries.extend([
                (2, 2, 1.),
                (2, 4, -1.),
                (3, 2, -1.),
                (3, 5, -1.),
                (4, 6, -1.),
            ]);

            match shape {
                Shape::Close => {
                    entries.extend([(4, 0, 1000.), (4, 1, 999.), (2, 0, 499.75), (3, 0, -499.75)])
                }
                Shape::Tied => entries.extend([(2, 1, -1.), (3, 1, 1.)]),
                Shape::Direct => entries.extend([(4, 0, -2.), (4, 1, 2.)]),
                Shape::Nested => unreachable!(),
            }

            (vec![mass, 0., -1., -1., 0.], vec![4, 5, 6])
        };

        let offset = lower.len();
        let n = 4 + coordinates.len();
        let m = offset + coordinates.len();
        entries.extend(
            coordinates
                .into_iter()
                .enumerate()
                .map(|(i, j)| (offset + i, j, 1.)),
        );
        let mut upper = lower.clone();
        lower.resize(m, -inf);
        upper.resize(m, inf);
        let mut cost = vec![0.; n];
        cost[2] = 1.;

        let mut lo = vec![-inf; n];
        lo[..4].fill(0.);

        Problem::minimize(
            cost,
            Csr::from_triplets(m, n, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(lo, vec![inf; n]).unwrap(),
        )
        .unwrap()
        .with_cones(
            (offset..m)
                .step_by(3)
                .map(|i| SecondOrderCone::new(i, vec![0.; 3]).unwrap())
                .collect(),
        )
        .unwrap()
    }

    #[test]
    fn both_forms_recover_mixed_prices_and_warm_start() {
        let settings = Settings {
            tolerance: 1e-8,
            iteration_limit: 64,
            ..Settings::default()
        };

        for shape in [Shape::Direct, Shape::Nested] {
            let p = example(shape, 1.);
            let mut used = 0;
            let point = solve(&p, &settings, Instant::now(), &mut used).unwrap();
            assert!((point.y[1] + 2. / 3.).abs() < 1e-6);
            let mut solver = Solver::new_socp(&p, settings.clone()).unwrap();
            let answer = solver.solve();
            assert_eq!(answer.status, Status::Optimal);
            assert_eq!(answer.iterations, used);
            assert!((answer.objective - 0.25).abs() < 1e-7);
            assert!((answer.x[0] - 0.25).abs() < 1e-7);
            assert_eq!(solver.solve().iterations, 0);
        }
    }

    #[test]
    fn almost_equal_loads_have_small_directional_curvature() {
        // Q = (999+x0)^2/4 - 499.75 x0, minimized at x0=1/2.
        let p = example(Shape::Close, 1.);
        let settings = Settings {
            tolerance: 1e-11,
            iteration_limit: 64,
            ..Settings::default()
        };
        let answer = Solver::new_socp(&p, settings).unwrap().solve();
        assert_eq!(answer.status, Status::Optimal);
        assert!(answer.iterations < 32);
        assert!((answer.x[0] - 0.5).abs() < 1e-7);
    }

    #[test]
    fn mix_tied_assignments_instead_of_oscillating_between_vertices() {
        // min max(x0,x1). Every weighted subproblem away from eta=1/2
        // picks a vertex, but the primal optimum is the midpoint.
        let p = example(Shape::Tied, 1.);
        let settings = Settings {
            tolerance: 1e-8,
            iteration_limit: 128,
            ..Settings::default()
        };
        let answer = Solver::new_socp(&p, settings).unwrap().solve();
        assert_eq!(answer.status, Status::Optimal);
        assert!(answer.iterations < 64);
        assert_eq!(&answer.x[..3], &[0.5; 3]);
        assert!((answer.y[1] + 0.5).abs() < 2e-8);
    }

    #[test]
    fn reject_other_domains_and_leave_budget_for_fallback() {
        assert!(Assignment::new(&example(Shape::Nested, 2.)).is_none());
        let p = example(Shape::Direct, 1.);
        let settings = Settings {
            iteration_limit: 2,
            ..Settings::default()
        };

        let mut used = 0;
        assert!(solve(&p, &settings, Instant::now(), &mut used).is_none());
        assert_eq!(used, 1);
    }
}
