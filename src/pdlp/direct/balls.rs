//! Newton trial for a linear load balanced by independent unit balls.
//! In minimization coordinates the equalities are Bx + Fw + at = 0,
//! with cost t, free w and each block of x in a unit ball. The dual
//! minimizes the sum of norms of Bᵢᵀy subject to Fᵀy = 0 and aᵀy = 1.
//! Its negative bounds t below. Smooth the norms, recover both sides,
//! then require the original, unsmoothed KKT check.

use super::super::{Point, conic::exhausted, kkt};
use super::{
    Factorization, Instant, MAX_REFINEMENT_VALUES, Problem, Settings, SparseColMat, Upper,
};
use core::ops::Range;

// A two-dimensional disk uses a zero third component.
type Axis = [f64; 3];

struct Ball {
    head: usize,
    fixed: usize,
    first: usize,
    tail: [usize; 3],
    rows: Range<usize>,
}

struct System {
    free: Vec<usize>,
    links: Vec<(usize, usize, f64)>,
    target: usize,
    cost: f64,
    balls: Vec<Ball>,
    entries: Vec<(usize, Axis)>,
    rows: Vec<usize>,
    load: Vec<f64>,
}

fn dot(x: Axis, y: Axis) -> f64 {
    x[0] * y[0] + x[1] * y[1] + x[2] * y[2]
}

fn product(entries: &[(usize, Axis)], y: &[f64]) -> Axis {
    let mut s = [0.; 3];

    for &(i, a) in entries {
        for k in 0..3 {
            s[k] += a[k] * y[i];
        }
    }
    s
}

impl System {
    // Recognize identity cone rows with heads fixed to one by singleton
    // equalities. Require disjoint coordinates and exactly one cost column.
    fn read(p: &Problem, expired: impl Fn() -> bool) -> Option<Self> {
        let count = p.cones().len();
        let vars = p.var_bounds();

        if expired()
            || count == 0
            || p.num_vars() < 3 * count + 1
            || p.num_vars() > 6 * count + 1
            || p.num_rows() <= 4 * count
            || p.num_rows() > 400_000
            || p.constraints().nnz() > 2_000_000
            || vars
                .lower()
                .iter()
                .chain(vars.upper())
                .any(|x| x.is_finite())
        {
            return None;
        }

        let mut costs = p.objective().iter().enumerate().filter(|&(_, &v)| v != 0.);
        let (target, &c) = costs.next()?;

        if costs.next().is_some() {
            return None;
        }

        let cost = c * p.sense().sign();
        let a = p.constraints();
        let bounds = p.row_bounds();

        let mut row_id = vec![usize::MAX; p.num_rows()];

        for cone in p.cones() {
            if !matches!(cone.offset(), [0., 0., 0.] | [0., 0., 0., 0.]) {
                return None;
            }
            row_id[cone.rows()].fill(p.num_rows());
        }

        let mut rows = Vec::new();

        let mut fixed = vec![None; p.num_vars()];

        for (i, id) in row_id.iter_mut().enumerate() {
            if *id == p.num_rows() {
                *id = usize::MAX;
                continue;
            }

            if bounds.lower()[i] != bounds.upper()[i] {
                return None;
            }

            match bounds.lower()[i] {
                0. => {
                    *id = rows.len();
                    rows.push(i);
                }
                1. => {
                    let (&[j], &[1.]) = a.row(i) else {
                        return None;
                    };

                    if fixed[j as usize].replace(i).is_some() {
                        return None;
                    }
                }
                _ => return None,
            }
        }
        let mut load = vec![0.; rows.len()];
        let transpose = a.transpose();

        let mut seen = vec![false; p.num_vars()];
        seen[target] = true;
        let mut balls = Vec::with_capacity(count);
        let mut entries: Vec<(usize, Axis)> = Vec::new();
        // Limit each dense outer product and their aggregate before
        // allocating the sparse pattern or analyzing the factor.
        let mut work = 0;

        for cone in p.cones() {
            if balls.len().is_multiple_of(512) && expired() {
                return None;
            }

            let first = cone.rows().start;
            let mut ids = [usize::MAX; 4];

            for (id, i) in ids.iter_mut().zip(cone.rows()) {
                let (&[j], &[1.]) = a.row(i) else {
                    return None;
                };
                *id = j as usize;

                if std::mem::replace(&mut seen[*id], true) {
                    return None;
                }
            }
            let [head, x, y, z] = ids;
            let tail = [x, y, z];

            if transpose.row(head).0.len() != 2 {
                return None;
            }

            let start = entries.len();

            for (k, &j) in tail.iter().enumerate().take(cone.offset().len() - 1) {
                if fixed[j].is_some() {
                    return None;
                }
                let (indices, values) = transpose.row(j);

                for (&i, &v) in indices.iter().zip(values) {
                    let row = row_id[i as usize];

                    if row == usize::MAX {
                        continue;
                    }

                    if let Some((_, b)) = entries[start..].iter_mut().find(|(r, _)| *r == row) {
                        b[k] = v;
                    } else {
                        let mut b = [0.; 3];
                        b[k] = v;
                        entries.push((row, b));

                        if entries.len() - start > 64 {
                            return None;
                        }
                    }
                }
            }

            entries[start..].sort_unstable_by_key(|e| e.0);
            work += (entries.len() - start).pow(2);

            if work > 2 * MAX_REFINEMENT_VALUES {
                return None;
            }

            balls.push(Ball {
                head,
                first,
                fixed: fixed[head]?,
                tail,
                rows: start..entries.len(),
            });
        }

        let (indices, values) = transpose.row(target);

        for (&i, &v) in indices.iter().zip(values) {
            *load.get_mut(row_id[i as usize])? = v / cost;
        }

        let mut free = Vec::new();
        let mut links = Vec::new();

        for (j, &taken) in seen.iter().enumerate() {
            if taken {
                continue;
            }

            if fixed[j].is_some() {
                return None;
            }

            let col = load.len();
            let (idx, v) = transpose.row(j);

            if idx.is_empty() {
                return None;
            }
            for (&i, &a) in idx.iter().zip(v) {
                let row = row_id[i as usize];

                if row == usize::MAX {
                    return None;
                }
                links.push((row, col, a));
            }

            free.push(j);
            load.push(0.);
        }
        if free.len() >= rows.len() || expired() {
            return None;
        }

        Some(Self {
            target,
            cost,
            balls,
            entries,
            load,
            rows,
            free,
            links,
        })
    }

    fn projection(&self, x: &[f64]) -> f64 {
        x.iter().zip(&self.load).map(|(x, a)| x * a).sum()
    }

    fn blocks(&self) -> impl Iterator<Item = &[(usize, Axis)]> {
        self.balls.iter().map(|b| &self.entries[b.rows.clone()])
    }

    // Recompute the Newton residual using B, F and the linearized
    // gradient directly. This avoids the cancellation in the assembled
    // Hessian and corrects for both diagonal regularizers.
    fn residual(&self, y: &[f64], d: &[f64], gamma: f64, mu: f64, rhs: &mut [f64]) {
        for (r, load) in rhs.iter_mut().zip(&self.load) {
            *r = -gamma * load;
        }
        for terms in self.blocks() {
            let x = linearized(product(terms, y), product(terms, d), mu);

            for &(i, a) in terms {
                rhs[i] += dot(x, a);
            }
        }
        for &(i, j, a) in &self.links {
            rhs[i] += a * d[j];
            rhs[j] += a * (y[i] + d[i]);
        }
    }

    fn recover(&self, y: &[f64], d: &[f64], gamma: f64, mu: f64, point: &mut Point) {
        point.x[self.target] = -gamma / self.cost;

        for (&j, &x) in self.free.iter().zip(&d[self.rows.len()..]) {
            point.x[j] = x;
        }

        for (b, terms) in self.balls.iter().zip(self.blocks()) {
            let s = product(terms, y);
            let ds = product(terms, d);
            let x = linearized(s, ds, mu);
            let next: Axis = std::array::from_fn(|k| s[k] + ds[k]);
            let price = dot(next, next).sqrt();
            point.x[b.head] = 1.;
            point.y[b.first] = price;
            point.y[b.fixed] = -price;

            for (k, &j) in b.tail.iter().enumerate() {
                if j == usize::MAX {
                    break;
                }
                point.x[j] = x[k];
                point.y[b.first + 1 + k] = -next[k];
            }
        }
        for ((yi, di), &i) in y.iter().zip(d).zip(&self.rows) {
            point.y[i] = yi + di;
        }
    }
}

// For r = sqrt(µ² + sᵀs), the gradient of r - µ log(µ+r) is
// g = s/(µ+r). Use g + Dg d even when s vanishes.
fn linearized(s: Axis, d: Axis, mu: f64) -> Axis {
    let r = (mu * mu + dot(s, s)).sqrt();
    let scale = 1. / (mu + r);
    let alpha = 1. - dot(s, d) * scale / r;
    std::array::from_fn(|k| scale * (alpha * s[k] + d[k]))
}

const RIDGE: f64 = 1e-6;

struct Newton {
    matrix: SparseColMat<usize, f64>,
    slots: Vec<u32>,
    signs: Vec<i8>,
    factor: Factorization,
    m: usize,
    scale: f64,
}

impl Newton {
    // Each block touches a small clique of equality rows. Store its
    // scatter indices once. Append F in the upper triangle after BDBᵀ.
    fn new(sys: &System) -> Option<Self> {
        let m = sys.rows.len();
        let n = sys.load.len();

        let mut columns = vec![Vec::new(); m];
        let mut count = 0;

        for terms in sys.blocks() {
            for (k, &(i, _)) in terms.iter().enumerate() {
                columns[i].extend(terms[..k].iter().map(|e| e.0));
                count += k + 1;
            }
        }
        let mut upper = Upper::new(n, sys.links.len());

        for mut c in columns {
            c.sort_unstable();
            c.dedup();

            for i in c {
                upper.push(i, 0.);
            }
            upper.diagonal(0.);
        }

        let mut links = sys.links.iter().peekable();

        for j in m..n {
            while let Some(&(i, _, a)) = links.next_if(|e| e.1 == j) {
                upper.push(i, a);
            }

            upper.diagonal(-RIDGE);
        }

        let matrix = upper.finish();
        let mut slots = Vec::with_capacity(count);

        for terms in sys.blocks() {
            for (k, &(i, _)) in terms.iter().enumerate() {
                let start = matrix.col_ptr()[i];
                let column = &matrix.row_idx()[start..matrix.col_ptr()[i + 1]];

                for &(j, _) in &terms[..=k] {
                    slots.push((start + column.binary_search(&j).ok()?) as u32);
                }
            }
        }

        let factor = Factorization::analyze(&matrix, 2 * MAX_REFINEMENT_VALUES).ok()?;

        let mut signs = vec![1i8; n];
        signs[m..].fill(-1);
        Some(Self {
            matrix,
            slots,
            signs,
            factor,
            m,
            scale: 1.,
        })
    }

    // A zero µ selects the initial least-squares metric B Bᵀ.
    // Otherwise Dg = (I - g sᵀ/r)/(µ+r). Scale the top equations
    // and free-variable unknowns together as the curvature grows.
    fn assemble(&mut self, sys: &System, y: &[f64], mu: f64, rhs: &mut [f64]) -> Option<()> {
        let nnz = self.matrix.col_ptr()[self.m];
        self.matrix.val_mut()[..nnz].fill(0.);
        rhs.fill(0.);

        let mut slot = 0;

        for terms in sys.blocks() {
            let s = product(terms, y);
            let r = (mu * mu + dot(s, s)).sqrt();
            let scale = if mu == 0. { 1. } else { 1. / (mu + r) };
            let x = s.map(|a| a * scale);

            for (k, &(i, a)) in terms.iter().enumerate() {
                rhs[i] += dot(x, a);
                let d = if mu == 0. {
                    a
                } else {
                    let coeff = dot(a, s) / r;
                    std::array::from_fn(|j| scale * (a[j] - x[j] * coeff))
                };

                for &(_, v) in &terms[..=k] {
                    self.matrix.val_mut()[self.slots[slot] as usize] += dot(v, d);
                    slot += 1;
                }
            }
        }

        if !sys.free.is_empty() {
            self.scale = if mu == 0. { 1. } else { mu.sqrt() };

            for a in &mut self.matrix.val_mut()[..nnz] {
                *a *= self.scale;
            }

            for i in 0..self.m {
                let k = self.matrix.col_ptr()[i + 1] - 1;
                self.matrix.val_mut()[k] += RIDGE;
            }

            for &(i, j, a) in &sys.links {
                rhs[j] += a * y[i];
            }
        }

        self.factor.refactor(&self.matrix, Some(&self.signs)).ok()
    }

    fn solve(&mut self, rhs: &mut [f64]) {
        for x in &mut rhs[..self.m] {
            *x *= self.scale;
        }
        self.factor.solve_in_place(rhs);

        for x in &mut rhs[self.m..] {
            *x /= self.scale;
        }
    }
}

// Cache the quadratic in the step for each squared norm. Backtracking
// then needs no sparse matrix products.
fn backtrack(
    sys: &System,
    y: &[f64],
    d: &[f64],
    mu: f64,
    terms: &mut Vec<Axis>,
) -> Option<(f64, f64)> {
    terms.clear();

    let mut slope = 0.;
    let mut current = 0.;

    for block in sys.blocks() {
        let s = product(block, y);
        let ds = product(block, d);
        let r = (mu * mu + dot(s, s)).sqrt();
        current += r - mu * (mu + r).ln();
        slope += dot(s, ds) / (mu + r);
        terms.push([r * r, 2. * dot(s, ds), dot(ds, ds)]);
    }
    // Restoring Fᵀy = 0 after a regularized solve can increase the
    // objective slightly. Damping such a correction stalls feasibility.
    // Allow the full correction only for a small positive slope.
    if slope > 0. && slope <= 1e-4 * current.abs() {
        return Some((1., slope));
    }

    let mut step = 1.;

    for _ in 0..30 {
        let trial = terms
            .iter()
            .map(|&[a, b, c]| {
                let r = (a + step * (b + step * c)).max(mu * mu).sqrt();
                r - mu * (mu + r).ln()
            })
            .sum::<f64>();

        if trial.is_finite() && trial <= current + 0.01 * step * slope + 1e-13 * current.abs() {
            return Some((step, slope));
        }
        step *= 0.5;
    }
    None
}

pub(in crate::pdlp) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Point> {
    let sys = System::read(p, || exhausted(settings, start, *used))?;
    let mut newton = Newton::new(&sys)?;
    let mut charge = || {
        if exhausted(settings, start, *used) {
            return None;
        }

        *used += 1;
        Some(())
    };

    let mut y = sys.load.clone();
    let mut d = vec![0.; y.len()];
    let mut v = d.clone();
    let mut residual = d.clone();
    let linked = !sys.free.is_empty();

    if linked {
        charge()?;

        newton.assemble(&sys, &y, 0., &mut d)?;
        newton.solve(&mut y);
    }
    let norm = sys.projection(&y);

    if !norm.is_normal() || norm <= 0. {
        return None;
    }

    for x in &mut y {
        *x /= norm;
    }

    let count = sys.balls.len() as f64;
    let mut mu = sys
        .blocks()
        .map(|terms| {
            let s = product(terms, &y);
            dot(s, s).sqrt()
        })
        .sum::<f64>()
        / count;

    let mut point = Point::zero(p);
    let mut products = kkt::Products::default();
    let mut slopes = Vec::with_capacity(sys.balls.len());
    let mut previous = None;
    let mut last = if linked { y.clone() } else { Vec::new() };

    for _ in 0..160 {
        charge()?;

        if !mu.is_normal() {
            return None;
        }
        newton.assemble(&sys, &y, mu, &mut d)?;

        // Keep the possibly dense load column out of the factor.
        // Two solves determine the scalar enforcing aᵀ(y + d) = 1.
        v.copy_from_slice(&sys.load);
        newton.solve(&mut d);
        newton.solve(&mut v);
        let denom = sys.projection(&v);

        if !denom.is_normal() || denom <= 0. {
            return None;
        }
        let mut gamma = (sys.projection(&d) + 1. - sys.projection(&y)) / denom;

        for (di, t) in d.iter_mut().zip(&v) {
            *di = gamma * t - *di;
        }

        if linked || mu * count < 0.001 * gamma.abs() {
            charge()?;

            sys.residual(&y, &d, gamma, mu, &mut residual);
            newton.solve(&mut residual);
            let change = (sys.projection(&residual) - sys.projection(&d)
                + (1. - sys.projection(&y)))
                / denom;
            gamma += change;

            for ((di, t), r) in d.iter_mut().zip(&v).zip(&residual) {
                *di += change * t - r;
            }
        }
        let (step, slope) = backtrack(&sys, &y, &d, mu, &mut slopes)?;

        if step == 1. {
            sys.recover(&y, &d, gamma, mu, &mut point);
            let result = kkt::evaluate(p, &point.x, &point.y, &mut products);

            if result.worst() <= settings.tolerance && !settings.expired(start) {
                return Some(point);
            }
        }

        for (yi, di) in y.iter_mut().zip(&d) {
            *yi += step * di;
        }

        if step < 1. {
            continue;
        }

        // With free columns use a more gradual decrease and extrapolate
        // from the last two centers along the smoothing path.
        if linked && slope.abs() < mu * 0.1 {
            let next = mu * 0.6;
            let rate = previous.map_or(0., |old: f64| (mu - next) / (old - mu));

            for (a, l) in y.iter_mut().zip(&mut last) {
                let diff = *a - *l;
                *l = *a;
                *a += rate * diff;
            }

            previous = Some(mu);
            mu = next;
        } else if !linked && slope.abs() < mu * count * 0.035 {
            mu *= 0.2;
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, SecondOrderCone, Solver, Status};

    // Maximize twice the projection (3,4) of a unit disk. An auxiliary
    // free column can carry the first term through a second equation.
    fn disk(linked: bool) -> Problem {
        let mut entries = vec![
            (0, 0, 1.),
            (1, 1, 1.),
            (2, 2, 1.),
            (3, 0, 1.),
            (4, 2, 4.),
            (4, 3, -1.),
        ];

        let mut objective = vec![0., 0., 0., 2.];
        let mut lower = vec![f64::NEG_INFINITY; 3];
        let mut upper = vec![f64::INFINITY; 3];
        lower.extend([1., 0.]);
        upper.extend([1., 0.]);

        if linked {
            objective.push(0.);
            entries.extend([(4, 4, 1.), (5, 1, 3.), (5, 4, -1.)]);
            lower.push(0.);
            upper.push(0.);
        } else {
            entries.push((4, 1, 3.));
        }
        let n = objective.len();

        Problem::maximize(
            objective,
            Csr::from_triplets(lower.len(), n, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::free(n),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(0, vec![0.; 3]).unwrap()])
        .unwrap()
    }

    #[test]
    fn reconstruct_both_sides_in_original_coordinates() {
        for linked in [false, true] {
            let p = disk(linked);
            let settings = Settings {
                tolerance: 1e-9,
                ..Settings::default()
            };

            let mut used = 0;
            let point = solve(&p, &settings, Instant::now(), &mut used).unwrap();
            assert!(used > 1);
            assert!((point.x[1] - 0.6).abs() < 1e-8);
            assert!((point.x[2] - 0.8).abs() < 1e-8);
            assert!(
                kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default()).worst()
                    <= settings.tolerance
            );
            let result = Solver::new_socp(&p, settings).unwrap().solve();
            assert_eq!(result.status, Status::Optimal);
            assert!((result.objective - 10.).abs() < 1e-7);
            assert_eq!(result.iterations, used);
        }
    }

    #[test]
    fn leave_budget_for_fallback_and_reject_boxed_tails() {
        let mut p = disk(true);
        let mut used = 0;
        let settings = Settings {
            iteration_limit: 4,
            ..Settings::default()
        };
        assert!(solve(&p, &settings, Instant::now(), &mut used).is_none());
        assert_eq!(used, 2);
        let mut upper = vec![f64::INFINITY; 5];
        upper[1] = 0.;
        p.set_var_bounds(Bounds::at_most(upper).unwrap()).unwrap();
        assert!(System::read(&p, || false).is_none());
        let result = Solver::new_socp(&p, Settings::default()).unwrap().solve();
        assert_eq!(result.status, Status::Optimal);
        assert!((result.objective - 8.).abs() < 0.01);
    }
}
