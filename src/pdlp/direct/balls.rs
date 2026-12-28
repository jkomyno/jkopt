//! Newton trial for a linear load balanced by independent balls.
//! Absorb each fixed radius into the corresponding columns of B.
//! In minimization coordinates the equalities are Bx + Fw + at = 0,
//! with cost t, free w and each block of x in a unit ball. The dual
//! minimizes the sum of norms of Bᵢᵀy subject to Fᵀy = 0 and aᵀy = 1.
//! Its negative bounds t below. Smooth the norms, recover both sides,
//! then require the original, unsmoothed KKT check.

use super::super::{
    Point,
    conic::{exhausted, trial_exhausted},
    kkt,
};
use super::{
    Factorization, Instant, MAX_REFINEMENT_VALUES, Problem, Settings, SparseColMat, Upper,
};
use core::ops::Range;
use elimination::Elimination;

mod elimination;

// A two-dimensional disk uses a zero third component.
type Axis = [f64; 3];

struct Ball {
    head: usize,
    fixed: usize,
    first: usize,
    radius: f64,
    cone_scale: f64,
    fixed_scale: f64,
    tail: [usize; 3],
    rows: Range<usize>,
}

struct System {
    free: Vec<usize>,
    links: Vec<(usize, usize, f64)>,
    target: usize,
    cost: f64,
    unit: f64,
    balls: Vec<Ball>,
    entries: Vec<(usize, Axis)>,
    rows: Vec<usize>,
    balance_scale: Vec<f64>,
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
    // Recognize scaled identity cone rows with positive heads fixed by singleton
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

        let mut in_cone = vec![false; p.num_rows()];

        for cone in p.cones() {
            if !matches!(cone.offset(), [0., 0., 0.] | [0., 0., 0., 0.]) {
                return None;
            }
            in_cone[cone.rows()].fill(true);
        }

        let mut rows = Vec::new();
        let mut balance_scale = Vec::new();

        // The row and cone caps above also bound all column and block
        // indices well below u32::MAX. Reuse fixed head slots as we go.
        #[derive(Clone, Copy)]
        enum Column {
            Load,
            Fixed(u32),
            Head,
            Tail(u32, u8),
            Free(u32),
        }

        let mut columns = vec![None; p.num_vars()];

        for (i, covered) in in_cone.into_iter().enumerate() {
            if covered {
                continue;
            }

            if bounds.lower()[i] != bounds.upper()[i] {
                return None;
            }

            match bounds.lower()[i] {
                0. => {
                    rows.push(i);
                    // Binary powers equilibrate homogeneous equations without
                    // perturbing significands in the normal range.
                    let largest = a.row(i).1.iter().fold(0_f64, |m, x| m.max(x.abs()));
                    let scale = if largest == 0. {
                        1.
                    } else {
                        2_f64.powi(-(largest.log2().round() as i32))
                    };

                    if !scale.is_normal() {
                        return None;
                    }
                    balance_scale.push(scale);
                }
                _ => {
                    let (&[j], &[value]) = a.row(i) else {
                        return None;
                    };

                    if value == 0.
                        || columns[j as usize]
                            .replace(Column::Fixed(i as u32))
                            .is_some()
                    {
                        return None;
                    }
                }
            }
        }
        let mut load = vec![0.; rows.len()];

        if columns[target].replace(Column::Load).is_some() {
            return None;
        }

        let mut balls = Vec::with_capacity(count);

        for cone in p.cones() {
            if balls.len().is_multiple_of(512) && expired() {
                return None;
            }

            let first = cone.rows().start;
            let &[cone_scale] = a.row(first).1 else {
                return None;
            };

            if cone_scale <= 0. {
                return None;
            }

            let mut ids = [usize::MAX; 4];

            for (id, i) in ids.iter_mut().zip(cone.rows()) {
                let (&[j], &[value]) = a.row(i) else {
                    return None;
                };

                if value != cone_scale {
                    return None;
                }

                *id = j as usize;
            }
            let [head, x, y, z] = ids;
            let tail = [x, y, z];

            let Some(Column::Fixed(fixed)) = columns[head].replace(Column::Head) else {
                return None;
            };
            let fixed = fixed as usize;

            for (k, &j) in tail.iter().enumerate().take(cone.offset().len() - 1) {
                if columns[j]
                    .replace(Column::Tail(balls.len() as u32, k as u8))
                    .is_some()
                {
                    return None;
                }
            }

            // Substitute tail = radius * unit_tail. Require the singleton
            // to admit that head exactly and keep the price scales usable.
            let fixed_scale = bounds.lower()[fixed];
            let coefficient = a.row(fixed).1[0];
            let radius = fixed_scale / coefficient;

            if !radius.is_normal()
                || radius <= 0.
                || coefficient.mul_add(radius, -fixed_scale) != 0.
            {
                return None;
            }

            balls.push(Ball {
                radius,
                head,
                first,
                fixed,
                cone_scale,
                fixed_scale: coefficient,
                tail,
                rows: 0..0,
            });
        }

        // Measure the load and free columns in units of the largest
        // radius. Uniform rescaling then leaves the Newton system unchanged,
        // including its preliminary gap test on very small disks.
        let unit = balls.iter().map(|b| b.radius).fold(0., f64::max);

        for b in &mut balls {
            let ratio = b.radius / unit;
            b.cone_scale *= ratio;
            b.fixed_scale *= ratio;

            if !b.cone_scale.is_normal() || !b.fixed_scale.is_normal() {
                return None;
            }
        }

        let mut free = Vec::new();

        for (j, column) in columns.iter_mut().enumerate() {
            if matches!(column, Some(Column::Fixed(_))) {
                return None;
            }

            if column.is_none() {
                *column = Some(Column::Free(load.len() as u32));
                free.push(j);
                load.push(0.);
            }
        }

        if free.len() >= rows.len() || expired() {
            return None;
        }

        // Count distinct (ball, balance) pairs in row order. Multiple
        // coordinates on a row share a single three-component coefficient.
        let mut last = vec![usize::MAX; count];

        let mut cursor = vec![0; free.len()];

        for (r, &i) in rows.iter().enumerate() {
            if r.is_multiple_of(512) && expired() {
                return None;
            }

            let (indices, values) = a.row(i);

            for (&j, &v) in indices.iter().zip(values) {
                match columns[j as usize]? {
                    Column::Load => load[r] = v * balance_scale[r] / cost,
                    Column::Free(col) => cursor[col as usize - rows.len()] += 1,
                    Column::Head | Column::Fixed(_) => return None,
                    Column::Tail(b, _) => {
                        let b = b as usize;

                        if last[b] != r {
                            balls[b].rows.end += 1;
                            last[b] = r;
                        }
                    }
                }
            }
        }

        let mut link_count = 0;

        for offset in &mut cursor {
            if *offset == 0 {
                return None;
            }
            link_count += std::mem::replace(offset, link_count);
        }

        let mut size = 0;
        let mut work = 0;

        for ball in &mut balls {
            let width = ball.rows.end;

            if width > 64 {
                return None;
            }
            work += width * width;
            ball.rows = size..size;
            size += width;
        }
        if work > 2 * MAX_REFINEMENT_VALUES {
            return None;
        }

        // Fill each block in increasing row order without transposing A.
        let mut links = vec![(0, 0, 0.); link_count];

        let mut entries = vec![(usize::MAX, [0.; 3]); size];
        last.fill(usize::MAX);

        for (r, &i) in rows.iter().enumerate() {
            if r.is_multiple_of(512) && expired() {
                return None;
            }

            let (indices, values) = a.row(i);

            for (&j, &v) in indices.iter().zip(values) {
                match columns[j as usize]? {
                    Column::Free(col) => {
                        let col = col as usize;
                        let next = &mut cursor[col - rows.len()];
                        links[*next] = (r, col, v * balance_scale[r]);
                        *next += 1;
                    }
                    Column::Load => {}
                    Column::Head | Column::Fixed(_) => return None,
                    Column::Tail(b, k) => {
                        let b = b as usize;
                        let value = v * balance_scale[r] * (balls[b].radius / unit);

                        if !value.is_finite() || (v != 0. && value == 0.) {
                            return None;
                        }

                        let end = &mut balls[b].rows.end;

                        if last[b] != r {
                            entries[*end].0 = r;
                            *end += 1;
                            last[b] = r;
                        }

                        entries[*end - 1].1[k as usize] = value;
                    }
                }
            }
        }

        Some(Self {
            target,
            cost,
            unit,
            balls,
            entries,
            load,
            rows,
            free,
            links,
            balance_scale,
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

    // Differentiate the stationarity equations at fixed y. Since
    // ∂g/∂µ = -g/r, the tangent system has the same Hessian and
    // right hand side (next - µ) Σ Bᵢ gᵢ/rᵢ. Fᵀdy stays zero.
    fn predict(&self, y: &[f64], mu: f64, next: f64, rhs: &mut [f64]) {
        rhs.fill(0.);

        for terms in self.blocks() {
            let s = product(terms, y);
            let r = (mu * mu + dot(s, s)).sqrt();
            let coef = (next - mu) / (r * (mu + r));

            for &(i, a) in terms {
                rhs[i] += coef * dot(s, a);
            }
        }
    }

    fn recover(&self, y: &[f64], d: &[f64], gamma: f64, mu: f64, point: &mut Point) {
        point.x[self.target] = (-gamma / self.cost) * self.unit;

        for (&j, &x) in self.free.iter().zip(&d[self.rows.len()..]) {
            point.x[j] = self.unit * x;
        }

        for (b, terms) in self.balls.iter().zip(self.blocks()) {
            let s = product(terms, y);
            let ds = product(terms, d);
            let x = linearized(s, ds, mu);
            let next: Axis = std::array::from_fn(|k| s[k] + ds[k]);
            let price = dot(next, next).sqrt();
            point.x[b.head] = b.radius;
            point.y[b.first] = price / b.cone_scale;
            point.y[b.fixed] = -price / b.fixed_scale;

            for (k, &j) in b.tail.iter().enumerate() {
                if j == usize::MAX {
                    break;
                }
                point.x[j] = b.radius * x[k];
                point.y[b.first + 1 + k] = -next[k] / b.cone_scale;
            }
        }
        for (k, &i) in self.rows.iter().enumerate() {
            point.y[i] = (y[k] + d[k]) * self.balance_scale[k];
        }
    }

    // The balance equations are homogeneous and contain no fixed heads.
    // Scaling the load, free columns and tails together preserves them.
    // Stop at the first tight ball or the estimated dual objective.
    fn expand_load(&self, x: &mut [f64], limit: f64) {
        if !limit.is_finite() || limit <= 1. {
            return;
        }

        let mut largest = 0_f64;

        for b in &self.balls {
            let mut norm = 0.;

            for &j in &b.tail {
                if j == usize::MAX {
                    break;
                }
                norm += (x[j] / b.radius).powi(2);
            }
            if norm >= 1. {
                return;
            }
            largest = largest.max(norm);
        }

        let factor = limit.min((1. - 4. * f64::EPSILON) / largest.sqrt());

        if factor > 1. && x.iter().all(|v| v.abs() <= f64::MAX / factor) {
            for v in x.iter_mut() {
                *v *= factor;
            }
            for b in &self.balls {
                x[b.head] = b.radius;
            }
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

// Both linked KKT blocks need a shift. Keep the bias small enough
// for the original row checks after undoing the balance scaling.
const RIDGE: f64 = 1e-7;
const LARGE_FACTOR: usize = 1 << 20;

struct Newton {
    matrix: SparseColMat<u32, f64>,
    slots: Vec<u32>,
    signs: Vec<i8>,
    factor: Factorization<u32>,
    elimination: Option<Elimination>,
    m: usize,
    scale: f64,
}

impl Newton {
    // Each block touches a small clique of equality rows. Store its
    // scatter indices once. Append F in the upper triangle after BDBᵀ.
    fn pattern(sys: &System) -> Option<(Upper<u32>, Vec<u32>)> {
        let m = sys.rows.len();
        let n = sys.load.len();

        // Build every column in one buffer. Once the upper triangle is
        // complete the same allocation holds the block scatter indices.
        let mut ends = vec![0; m];
        let mut count = 0;

        for terms in sys.blocks() {
            for (k, &(i, _)) in terms.iter().enumerate() {
                ends[i] += k;
                count += k + 1;
            }
        }
        // Keep all indices and scatter slots within faer's signed range.
        if count + sys.links.len() + n > i32::MAX as usize {
            return None;
        }

        let mut len = 0;

        for e in &mut ends {
            let width = *e;
            *e = len;
            len += width;
        }

        let mut slots = Vec::with_capacity(count);
        slots.resize(len, 0u32);

        for terms in sys.blocks() {
            for (k, &(i, _)) in terms.iter().enumerate() {
                for &(j, _) in &terms[..k] {
                    slots[ends[i]] = j as u32;
                    ends[i] += 1;
                }
            }
        }

        // Compact duplicate edges in place before reserving matrix values.
        let mut start = 0;
        let mut edges = 0;

        for end in &mut ends {
            slots[start..*end].sort_unstable();

            for j in start..*end {
                if j == start || slots[j] != slots[j - 1] {
                    slots[edges] = slots[j];
                    edges += 1;
                }
            }
            start = *end;
            *end = edges;
        }

        let mut upper = Upper::new(n, edges + sys.links.len());
        start = 0;

        for end in ends {
            for &i in &slots[start..end] {
                upper.push(i as usize, 0.);
            }
            upper.diagonal(0.);
            start = end;
        }

        slots.clear();

        Some((upper, slots))
    }

    fn new(sys: &System) -> Option<Self> {
        let m = sys.rows.len();
        let n = sys.load.len();
        let (mut upper, mut slots) = Self::pattern(sys)?;
        let mut links = sys.links.iter().peekable();

        for j in m..n {
            while let Some(&(i, _, a)) = links.next_if(|e| e.1 == j) {
                upper.push(i, a);
            }

            upper.diagonal(-RIDGE);
        }

        let matrix = upper.finish();

        for terms in sys.blocks() {
            for (k, &(i, _)) in terms.iter().enumerate() {
                let start = matrix.col_ptr()[i] as usize;
                let column = &matrix.row_idx()[start..matrix.col_ptr()[i + 1] as usize];

                for &(j, _) in &terms[..=k] {
                    slots.push((start + column.binary_search(&(j as u32)).ok()?) as u32);
                }
            }
        }

        let (elimination, factor) = if m < n
            && matrix.val().len() >= LARGE_FACTOR
            && let Some((plan, factor)) = Elimination::analyze(&matrix, m)
        {
            (Some(plan), factor)
        } else {
            (
                None,
                Factorization::analyze(&matrix, 2 * MAX_REFINEMENT_VALUES).ok()?,
            )
        };

        let mut signs = vec![1i8; n];
        signs[m..].fill(-1);
        Some(Self {
            matrix,
            slots,
            signs,
            factor,
            elimination,
            m,
            scale: 1.,
        })
    }

    // A zero µ selects the initial least-squares metric B Bᵀ.
    // Otherwise Dg = (I - g sᵀ/r)/(µ+r). Scale the top equations
    // and free-variable unknowns together as the curvature grows.
    fn assemble(&mut self, sys: &System, y: &[f64], mu: f64, rhs: &mut [f64]) -> Option<()> {
        let nnz = self.matrix.col_ptr()[self.m] as usize;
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
                let k = self.matrix.col_ptr()[i + 1] as usize - 1;
                self.matrix.val_mut()[k] += RIDGE;
            }

            for &(i, j, a) in &sys.links {
                rhs[j] += a * y[i];
            }
        }

        let matrix = match &mut self.elimination {
            Some(plan) => plan.condense(&mut self.matrix, &self.signs)?,
            None => &self.matrix,
        };
        self.factor
            .refactor(matrix, Some(&self.signs[..matrix.ncols()]))
            .ok()
    }

    fn solve(&mut self, rhs: &mut [f64]) {
        for x in &mut rhs[..self.m] {
            *x *= self.scale;
        }
        match &self.elimination {
            Some(plan) => plan.solve(&self.matrix, &mut self.factor, rhs),
            None => self.factor.solve_in_place(rhs),
        }

        for x in &mut rhs[self.m..] {
            *x /= self.scale;
        }
    }
}

mod dependence;

// Cache the quadratic in the step for each squared norm. Backtracking
// then needs no sparse matrix products.
fn backtrack(
    sys: &System,
    y: &[f64],
    d: &[f64],
    mu: f64,
    terms: &mut Vec<Axis>,
) -> Option<(f64, f64, f64)> {
    terms.clear();

    let mut slope = 0.;
    let mut current = 0.;
    let mut price = 0.;

    for block in sys.blocks() {
        let s = product(block, y);
        let ds = product(block, d);
        let r = (mu * mu + dot(s, s)).sqrt();
        let next = std::array::from_fn(|k| s[k] + ds[k]);
        price += dot(next, next).sqrt();
        current += r - mu * (mu + r).ln();
        slope += dot(s, ds) / (mu + r);
        terms.push([r * r, 2. * dot(s, ds), dot(ds, ds)]);
    }

    // Restoring Fᵀy = 0 after a regularized solve can increase the
    // objective slightly. Damping such a correction stalls feasibility.
    // Allow the full correction only for a small positive slope.
    if slope > 0. && slope <= 1e-4 * current.abs() {
        return Some((1., slope, price));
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
            return Some((step, slope, price));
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
    partial: &mut Option<(Point, kkt::Kkt)>,
) -> Option<(Point, kkt::Kkt)> {
    let sys = System::read(p, || exhausted(settings, start, *used))?;
    let mut newton = Newton::new(&sys)?;
    let mut charge = |finishing: bool| {
        if trial_exhausted(settings, start.elapsed(), *used, finishing) {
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
        charge(false)?;

        newton.assemble(&sys, &y, 0., &mut d)?;
        newton.solve(&mut y);

        if let Some(result) = dependence::fixed_load(p, &sys, &mut newton, &mut v, || charge(false))
        {
            return Some(result);
        }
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

    // On large factors a single refactor costs more than several
    // triangular solves. Start closer to the unsmoothed problem and
    // allow a larger centering decrement before reducing mu. Linked
    // systems need more centering to control regularization error.
    let large = newton.factor.values.len() >= LARGE_FACTOR;

    if large && !linked {
        mu *= 0.5;
    }

    let mut point = Point::zero(p);
    let mut products = kkt::Products::default();
    let mut slopes = Vec::with_capacity(sys.balls.len());

    // Advance only after a full centering step. The regularized linked
    // system needs a smaller reduction in smoothing per step. On large
    // linked factors, smaller changes avoid costly backtracking solves.
    let (rate, threshold) = if linked && large {
        (0.65, 0.002)
    } else if linked {
        (0.5, 0.001)
    } else if large {
        (0.1, 0.2)
    } else {
        (0.1, 0.035)
    };

    let mut finishing = false;
    let mut next_check = 0;

    for iter in 0..160 {
        charge(finishing)?;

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

        // The linked system regularizes both diagonal blocks. Near the
        // final center, correct the remaining bias with one more solve.
        let refine = usize::from(linked || mu * count < 0.001 * gamma.abs())
            + usize::from(linked && mu * count < 1e-5 * gamma.abs());

        for _ in 0..refine {
            charge(finishing)?;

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

        let (step, slope, price) = backtrack(&sys, &y, &d, mu, &mut slopes)?;

        // For a full step the candidate objectives are offset - gamma
        // and offset - price. Skip reconstruction far from convergence,
        // leaving slack for roundoff in this preliminary sum.
        let scale = 1. + 2. * p.offset().abs() + gamma.abs() + price;

        // A full step with a small smoothing term and a close objective
        // pair earns extra time. Only the original residual check below
        // can accept the point.
        finishing =
            step == 1. && mu * count <= 0.01 * scale && (gamma - price).abs() <= 0.01 * scale;

        // A large refactor can consume the rest of the trial budget.
        // Keep a checked iterate for comparison if PDHG also times out.
        let checkpoint = settings
            .time_limit
            .is_some_and(|t| start.elapsed() >= t / 3)
            && iter >= next_check;

        if checkpoint
            || (step == 1. && (gamma - price).abs() <= 2. * settings.tolerance.max(1e-12) * scale)
        {
            sys.recover(&y, &d, gamma, mu, &mut point);

            if checkpoint && !finishing && gamma > 0. {
                sys.expand_load(&mut point.x, price / gamma);
            }
            let result = kkt::evaluate(p, &point.x, &point.y, &mut products);

            // On small disks the absolute term in the gap denominator
            // can hide a loose solve. Also require the gap in unit-radius
            // coordinates, multiplying by (1 + costs) / (unit + costs).
            let costs = result.primal_objective.abs() + result.dual_objective.abs();
            let gap = result.gap + result.gap * (1. - sys.unit).max(0.) / (sys.unit + costs);

            if result.worst() <= settings.tolerance
                && gap <= settings.tolerance
                && !settings.expired(start)
            {
                return Some((point, result));
            }

            if checkpoint {
                // A slow first factor can consume a third of the limit.
                // Double the interval from one step up to the normal four.
                next_check = iter + (iter + 1).min(4);
            }

            if checkpoint
                && result.worst().is_finite()
                && partial
                    .as_ref()
                    .is_none_or(|(_, old)| result.worst() < old.worst())
            {
                *partial = Some((point.clone(), result));
            }
        }

        if step == 1. && slope.abs() < mu * (count * threshold).max(1.) {
            // Once the smoothing gap is small, a well-centered system
            // without free columns can advance two decades at once.
            let next = if mu * count < 1e-4 * gamma.abs() {
                mu * if linked { 0.5 } else { 0.01 }
            } else {
                mu * rate
            };
            sys.predict(&y, mu, next, &mut residual);
            newton.solve(&mut residual);

            // Project the predictor into the tangent plane aᵀdy = 0
            // using the same inverse load as the centering step.
            let alpha = sys.projection(&residual) / denom;

            for ((di, pred), vi) in d.iter_mut().zip(&residual).zip(&v) {
                *di += pred - alpha * vi;
            }

            mu = next;
        }

        for (yi, di) in y.iter_mut().zip(&d) {
            *yi += step * di;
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
        scaled_disk(linked, [1.; 6])
    }

    fn scaled_disk(linked: bool, scale: [f64; 6]) -> Problem {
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
        lower.extend([scale[3], 0.]);
        upper.extend([scale[3], 0.]);

        if linked {
            objective.push(0.);
            entries.extend([(4, 4, 1.), (5, 1, 3.), (5, 4, -1.)]);
            lower.push(0.);
            upper.push(0.);
        } else {
            entries.push((4, 1, 3.));
        }

        for (i, _, value) in &mut entries {
            *value *= scale[*i];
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
    fn retained_trial_reports_original_model_errors() {
        let p = two_disks();
        let settings = Settings {
            tolerance: 1e-10,
            iteration_limit: 2,
            time_limit: Some(std::time::Duration::from_secs(30)),
            ..Settings::default()
        };

        let mut partial = None;
        let start = Instant::now() - std::time::Duration::from_secs(11);
        assert!(solve(&p, &settings, start, &mut 0, &mut partial).is_none());
        let (point, check) = partial.unwrap();
        let actual = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
        assert!(actual.worst() > settings.tolerance);
        assert_eq!(actual.worst(), check.worst());
        assert_eq!(actual.primal_objective, check.primal_objective);

        // A single disk can reach its optimum on the same first trial.
        let p = disk(false);
        let (point, check) = solve(&p, &settings, start, &mut 0, &mut None).unwrap();
        let actual = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
        assert_eq!(check.worst(), actual.worst());
        assert!(actual.worst() <= settings.tolerance);
        assert!((point.x[3] - 5.).abs() < 1e-10);
    }

    #[test]
    fn a_partial_load_can_grow_while_the_fixed_radius_and_balances_stay_put() {
        let p = disk(true);
        let sys = System::read(&p, || false).unwrap();
        let mut x = [1., 0.3, 0.4, 2.5, 0.9];
        sys.expand_load(&mut x, 1.5);
        assert_eq!(x[3], 3.75);
        sys.expand_load(&mut x, 2.);
        assert_eq!(x[0], 1.);
        assert!(x[1].hypot(x[2]) <= 1.);
        assert!((x[3] - 5.).abs() < 1e-13);

        for i in [4, 5] {
            assert!(p.constraints().row_dot(i, &x).abs() < 1e-14);
        }

        let previous = x;
        sys.expand_load(&mut x, 0.75);
        assert_eq!(x, previous);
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
            let (point, _) = solve(&p, &settings, Instant::now(), &mut used, &mut None).unwrap();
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
    fn scaled_rows_and_cones_restore_original_prices() {
        let small = 2_f64.powi(-20);
        let big = small.recip();
        let scale = [small, small, small, -big, big, small];
        let p = scaled_disk(true, scale).with_offset(7.).unwrap();
        let settings = Settings {
            tolerance: 1e-9,
            ..Settings::default()
        };
        let (point, _) = solve(&p, &settings, Instant::now(), &mut 0, &mut None).unwrap();
        let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
        assert!(check.worst() <= settings.tolerance);
        assert!((check.primal_objective + 17.).abs() < 1e-7);
        assert!((point.y[0] * small - 10.).abs() < 1e-7);
        assert!((point.y[3] * big - 10.).abs() < 1e-7);

        for factors in [[big, small, big, 1., 1., 1.], [-1., -1., -1., 1., 1., 1.]] {
            let other = scaled_disk(true, factors);
            assert!(System::read(&other, || false).is_none());
        }
    }

    fn disk_with_radius(linked: bool, radius: f64) -> Problem {
        let mut p = disk(linked);
        let mut lower = p.row_bounds().lower().to_vec();
        let mut upper = p.row_bounds().upper().to_vec();
        lower[3] = radius;
        upper[3] = radius;
        p.set_row_bounds(Bounds::new(lower, upper).unwrap())
            .unwrap();
        p
    }

    #[test]
    fn small_disks_meet_the_gap_after_rescaling_to_unit_radius() {
        let radius = 1. / 64.;
        let p = disk_with_radius(true, radius);
        let settings = Settings {
            tolerance: 1e-8,
            time_limit: Some(std::time::Duration::from_secs(30)),
            ..Settings::default()
        };

        // A scheduled check must meet the same gap as a full Newton step.
        for elapsed in [0, 11] {
            let start = Instant::now() - std::time::Duration::from_secs(elapsed);
            let (mut point, check) = solve(&p, &settings, start, &mut 0, &mut None).unwrap();
            assert!(check.worst() <= settings.tolerance);

            for x in &mut point.x {
                *x /= radius;
            }
            let replay = kkt::evaluate(
                &disk(true),
                &point.x,
                &point.y,
                &mut kkt::Products::default(),
            );
            assert!(replay.gap <= settings.tolerance, "{}", replay.gap);
        }
    }

    #[test]
    fn extreme_disk_radii_replay_in_original_units_and_offsets_fall_back() {
        for radius in [1e-7, 1e7] {
            let p = disk_with_radius(false, radius);
            let settings = Settings {
                tolerance: 1e-9,
                ..Settings::default()
            };
            let (point, check) = solve(&p, &settings, Instant::now(), &mut 0, &mut None).unwrap();
            assert!(check.worst() <= settings.tolerance);
            assert!(
                (point.x[3] / radius - 5.).abs() < 1e-6,
                "radius={radius} x={:?}",
                point.x
            );
            let shifted = p
                .with_cones(vec![SecondOrderCone::new(0, vec![0., radius, 0.]).unwrap()])
                .unwrap();
            assert!(System::read(&shifted, || false).is_none());
        }
    }

    fn two_disks() -> Problem {
        // Maximize the sum of the first coordinates of two disks.
        Problem::maximize(
            vec![0., 0., 0., 0., 0., 0., 1.],
            Csr::from_triplets(
                9,
                7,
                (0..6).map(|i| (i, i, 1.)).chain([
                    (6, 0, -2.),
                    (7, 3, 4.),
                    (8, 1, 1.),
                    (8, 4, 1.),
                    (8, 6, -1.),
                ]),
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY; 6]
                    .into_iter()
                    .chain([-0.5, 12., 0.])
                    .collect(),
                vec![f64::INFINITY; 6]
                    .into_iter()
                    .chain([-0.5, 12., 0.])
                    .collect(),
            )
            .unwrap(),
            Bounds::free(7),
        )
        .unwrap()
        .with_cones(vec![
            SecondOrderCone::new(0, vec![0.; 3]).unwrap(),
            SecondOrderCone::new(3, vec![0.; 3]).unwrap(),
        ])
        .unwrap()
    }

    #[test]
    fn separate_radii_scale_both_tails_and_prices() {
        let mut p = two_disks();
        let settings = Settings {
            tolerance: 1e-9,
            ..Settings::default()
        };
        let (point, check) = solve(&p, &settings, Instant::now(), &mut 0, &mut None).unwrap();
        assert!(check.worst() <= settings.tolerance);
        assert!((point.x[6] - 3.25).abs() < 1e-8);
        assert!((point.y[6] - 0.5).abs() < 1e-8);
        assert!((point.y[7] + 0.25).abs() < 1e-8);
        let mut lower = p.row_bounds().lower().to_vec();
        let mut upper = p.row_bounds().upper().to_vec();
        lower[6] = 0.5;
        upper[6] = 0.5;
        p.set_row_bounds(Bounds::new(lower, upper).unwrap())
            .unwrap();
        assert!(System::read(&p, || false).is_none());
    }

    #[test]
    fn small_change_in_a_dependent_row_can_force_zero_load() {
        // x + t = w + t = a(x+w) + t = 0. Changing a from 1/2 by a
        // fraction of the feasibility tolerance forces t to zero.
        for (a, expected) in [(0.5, 1.), (0.5 + 2_f64.powi(-40), 0.)] {
            let entries = [
                (0, 0, 1.),
                (1, 1, 1.),
                (2, 2, 1.),
                (3, 0, 1.),
                (4, 1, 1.),
                (4, 3, 1.),
                (5, 4, 1.),
                (5, 3, 1.),
                (6, 1, a),
                (6, 4, a),
                (6, 3, 1.),
            ];

            let mut lower = vec![f64::NEG_INFINITY; 3];
            let mut upper = vec![f64::INFINITY; 3];
            lower.extend([1., 0., 0., 0.]);
            upper.extend([1., 0., 0., 0.]);
            let p = Problem::maximize(
                vec![0., 0., 0., 1., 0.],
                Csr::from_triplets(7, 5, entries).unwrap(),
                Bounds::new(lower, upper).unwrap(),
                Bounds::free(5),
            )
            .unwrap()
            .with_cones(vec![SecondOrderCone::new(0, vec![0.; 3]).unwrap()])
            .unwrap();

            let settings = Settings {
                tolerance: 1e-8,
                ..Settings::default()
            };
            let result = Solver::new_socp(&p, settings).unwrap().solve();
            assert_eq!(result.status, Status::Optimal);
            assert!(
                (result.objective - expected).abs() < 1e-7,
                "{a} gave {}",
                result.objective
            );
        }
    }

    #[test]
    fn balance_scan_coalesces_axes_and_orders_free_columns() {
        let compact = System::read(&disk(false), || false).unwrap();
        assert_eq!(compact.entries, [(0, [0.75, 1., 0.])]);
        assert!(compact.links.is_empty());
        let linked = System::read(&disk(true), || false).unwrap();
        assert_eq!(linked.entries, [(0, [0., 1., 0.]), (1, [0.75, 0., 0.])]);
        assert_eq!(linked.links, [(0, 2, 0.25), (1, 2, -0.25)]);
    }

    #[test]
    fn overlapping_blocks_accumulate_into_one_triangle() {
        let p = disk(true);
        let mut sys = System::read(&p, || false).unwrap();

        // Exercise duplicate edges followed by another column. Use
        // repeated contributions, as if three balls shared these rows.
        for _ in 0..2 {
            let b = &sys.balls[0];
            sys.balls.push(Ball {
                rows: b.rows.clone(),
                ..*b
            });
        }
        let mut newton = Newton::new(&sys).unwrap();

        let mut rhs = vec![0.; sys.load.len()];
        newton.assemble(&sys, &sys.load, 0., &mut rhs).unwrap();
        assert_eq!(newton.matrix.col_ptr(), &[0, 1, 3, 6]);
        assert_eq!(newton.matrix.row_idx(), &[0, 0, 1, 0, 1, 2]);
        assert_eq!(newton.slots, [0, 1, 2].repeat(3));
        assert_eq!(newton.matrix.val()[0], 3. + RIDGE);
        assert_eq!(newton.matrix.val()[2], 3. * 0.75 * 0.75 + RIDGE);
    }

    #[test]
    fn predictor_matches_derivative_of_stationarity() {
        let p = disk(true);
        let sys = System::read(&p, || false).unwrap();
        let y = [0.2, -0.5, 0.];
        let mu = 0.7;
        let h = 1e-5;
        let mut rhs = [1.; 3];
        sys.predict(&y, mu, mu + 1., &mut rhs);
        let gradient = |m| {
            let mut r = [0.; 3];
            sys.residual(&y, &[0.; 3], 0., m, &mut r);
            r
        };
        let plus = gradient(mu + h);
        let minus = gradient(mu - h);

        for i in 0..rhs.len() {
            assert!((rhs[i] + (plus[i] - minus[i]) / (2. * h)).abs() < 1e-9);
        }
    }

    #[test]
    fn finishing_extends_only_the_time_for_a_trial() {
        use std::time::Duration;
        let settings = Settings {
            iteration_limit: 64,
            time_limit: Some(Duration::from_millis(500)),
            ..Settings::default()
        };

        let stopped = |ms, used, finishing| {
            trial_exhausted(&settings, Duration::from_millis(ms), used, finishing)
        };
        assert!(stopped(250, 18, false));
        assert!(!stopped(250, 18, true));
        assert!(stopped(375, 18, true));
        assert!(stopped(250, 32, true));
    }

    #[test]
    fn leave_budget_for_fallback_and_reject_boxed_tails() {
        let mut p = disk(true);
        let mut used = 0;
        let settings = Settings {
            iteration_limit: 4,
            ..Settings::default()
        };
        assert!(solve(&p, &settings, Instant::now(), &mut used, &mut None).is_none());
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
