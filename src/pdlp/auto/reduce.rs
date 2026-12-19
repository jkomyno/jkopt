//! Equality substitution and implied bounds for cold LP trials.
//! Recover candidates in original units before the caller checks optimality.

use super::ReductionPlan;
use super::{Instant, Point, Problem, Settings, Status, simplex};
use crate::{Bounds, Csr};
use simplex::{DualPricing, Scaling};

mod polish;

type Sparse = Vec<(usize, f64)>;

fn remove_entry(row: &mut Sparse, j: usize) -> Option<f64> {
    let k = row.binary_search_by_key(&j, |&(i, _)| i).ok()?;
    Some(row.remove(k).1)
}

fn add_entry(row: &mut Sparse, j: usize, delta: f64) {
    match row.binary_search_by_key(&j, |&(i, _)| i) {
        Ok(k) => {
            let v = row[k].1 + delta;

            if v == 0. {
                row.remove(k);
            } else {
                row[k].1 = v;
            }
        }
        Err(k) => {
            if delta != 0. {
                row.insert(k, (j, delta));
            }
        }
    }
}

// Each nonzero in a one-sided row points away from its zero bound.
// Once earlier fixings have been applied, every remaining variable
// must equal zero. Save its column before any later substitutions.
struct ForcedRow {
    row: usize,
    columns: Vec<(f64, f64, Sparse)>,
}

impl ForcedRow {
    fn restore_price(&self, y: &mut [f64]) {
        let mut price = 0_f64;

        for (a, c, entries) in &self.columns {
            let reduced = entries.iter().fold(*c, |v, &(i, b)| v - b * y[i]);

            // Require c - A'y >= 0 on each variable at its lower bound.
            if *a > 0. {
                price = price.min(reduced / a);
            } else {
                price = price.max(reduced / a);
            }
        }
        y[self.row] = price;
    }
}

struct Pivot {
    row: usize,
    col: usize,
    value: f64,
    rhs: f64,
    cost: f64,
    terms: Sparse,
    prices: Sparse,
}

// A singleton can tighten either or both sides of a variable.
// Store the original row index and the reduced column index.
struct Tightening {
    row: usize,
    col: usize,
    coefficient: f64,
    lower: bool,
    upper: bool,
}

pub(super) struct Reduction {
    tightenings: Vec<Tightening>,
    pub problem: Problem,
    rows: Vec<usize>,
    cols: Vec<usize>,
    pivots: Vec<Pivot>,
    fixed: Vec<(usize, f64)>,
    original_rows: usize,
    forced: Vec<ForcedRow>,
}

pub(super) fn simplex_trial(
    p: &Problem,
    opts: &Settings,
    start: Instant,
    iterations: &mut u64,
    plan: ReductionPlan,
) -> Option<Point> {
    if let Some((bounded, witness)) = unit_bounds(p) {
        let groups = unit_groups(p, &witness);
        let (scaling, pricing) = if groups.is_empty() {
            (Scaling::Automatic, DualPricing::Exact)
        } else {
            (Scaling::Groups, DualPricing::Unit)
        };

        let mut point = solve(&bounded, opts, start, iterations, scaling, pricing, &groups)?;
        restore_prices(p, &mut point, witness);
        return Some(point);
    }

    let (m, n) = (p.num_rows(), p.num_vars());
    let reduction = Reduction::new(p, || opts.expired(start), plan)?;
    // Normalize activity rows after equality substitution. On larger
    // inequality systems balance column energy after folding bounds.
    let (scaling, pricing) = match plan {
        _ if !reduction.forced.is_empty() => (Scaling::Energy, DualPricing::SparsePhaseOne),
        ReductionPlan::Boxed => (Scaling::Row, DualPricing::Exact),
        ReductionPlan::Compact if m < 256 => (Scaling::Automatic, DualPricing::Max),
        ReductionPlan::Compact if reduction.fixed.is_empty() => {
            (Scaling::Energy, DualPricing::Exact)
        }
        ReductionPlan::Compact => (Scaling::Energy, DualPricing::Unit),
        _ if p.row_bounds().lower() == p.row_bounds().upper() => (Scaling::Row, DualPricing::Unit),
        // Frequent singleton bounds leave sparse pivots where an extra
        // solve for the exact dual weights can dominate the update.
        _ if (512..=1024).contains(&m) && super::many_singletons(p) => {
            let pricing = if 4 * n < 7 * m {
                DualPricing::Unit
            } else {
                DualPricing::Max
            };
            (Scaling::Automatic, pricing)
        }
        _ => (Scaling::Automatic, DualPricing::Exact),
    };

    let point =
        super::corner::trial(&reduction.problem, opts, start, iterations).or_else(|| {
            solve(
                &reduction.problem,
                opts,
                start,
                iterations,
                scaling,
                pricing,
                &[],
            )
        })?;

    let mut point = reduction.recover(point);

    if plan == ReductionPlan::Propagate {
        polish::polish(p, &mut point, opts, start, iterations);
    }
    Some(point)
}

// Only an optimal candidate may leave presolve. The original problem
// owns all infeasibility and unboundedness decisions.
fn solve(
    p: &Problem,
    opts: &Settings,
    start: Instant,
    iterations: &mut u64,
    scaling: Scaling,
    pricing: DualPricing,
    groups: &[(usize, usize)],
) -> Option<Point> {
    if opts.expired(start) || *iterations >= opts.iteration_limit {
        return None;
    }
    let mut basis = simplex::Simplex::priced(p, opts.iteration_limit, scaling, pricing).ok()?;

    if !groups.is_empty() && opts.iteration_limit - *iterations >= groups.len() as u64 {
        *iterations += basis.start_unit_groups(p, groups);
    } else if groups.is_empty()
        && p.num_vars() >= 2 * p.num_rows()
        && p.constraints().nnz() <= 3 * p.num_vars()
        && opts.iteration_limit - *iterations >= p.num_rows() as u64
    {
        *iterations += basis.start_triangular(p);
    }
    let result = basis.solve_after(p, opts, start, *iterations);
    *iterations = result.iterations;

    if result.status != Status::Optimal {
        return None;
    }

    let sign = p.sense().sign();

    Some(Point {
        x: result.x,
        y: result.y.into_iter().map(|v| sign * v).collect(),
    })
}

// A unit-sum row over nonnegative variables proves x_j <= 1 for
// each member. Require coverage of every improving unbounded ray
// so the box alone supplies a dual-feasible starting basis.
fn unit_bounds(p: &Problem) -> Option<(Problem, Vec<Option<usize>>)> {
    let b = p.var_bounds();

    if !b.lower().iter().all(|&l| l == 0.) || !b.upper().iter().all(|u| u.is_infinite()) {
        return None;
    }

    let mut witness = vec![None; p.num_vars()];

    for (i, &u) in p.row_bounds().upper().iter().enumerate() {
        if u != 1. {
            continue;
        }

        let (indices, values) = p.constraints().row(i);

        if values.iter().all(|&v| v == 1.) {
            for &j in indices {
                witness[j as usize] = Some(i);
            }
        }
    }

    let mut improving = false;

    for (&c, row) in p.objective().iter().zip(&witness) {
        if c * p.sense().sign() < 0. {
            row.as_ref()?;

            improving = true;
        }
    }
    if !improving {
        return None;
    }

    let upper = witness
        .iter()
        .map(|r| if r.is_some() { 1. } else { f64::INFINITY })
        .collect();

    let mut bounded = p.clone();
    bounded
        .set_var_bounds(Bounds::new(b.lower().to_vec(), upper).ok()?)
        .ok()?;
    Some((bounded, witness))
}

// Starting all improving variables at one can grossly violate a
// long unit sum. Its cheapest member alone satisfies the equality
// and sets a price that leaves all other reduced costs nonnegative.
fn unit_groups(p: &Problem, witness: &[Option<usize>]) -> Vec<(usize, usize)> {
    let mut groups = Vec::new();
    let cost = |j: usize| p.objective()[j] * p.sense().sign();

    for (i, &l) in p.row_bounds().lower().iter().enumerate() {
        if l != 1. || p.row_bounds().upper()[i] != 1. {
            continue;
        }
        let indices = p.constraints().row(i).0;

        // A shared column has only one witness. Requiring every
        // member to name this row makes selected groups disjoint.
        if indices.len() < 8 || !indices.iter().all(|&j| witness[j as usize] == Some(i)) {
            continue;
        }

        let best = indices
            .iter()
            .map(|&j| j as usize)
            .min_by(|&a, &b| cost(a).total_cmp(&cost(b)));

        if let Some(j) = best
            && cost(j) < 0.
        {
            groups.push((i, j));

            if groups.len() > 32 {
                return Vec::new();
            }
        }
    }

    groups
}

fn restore_prices(p: &Problem, point: &mut Point, witness: Vec<Option<usize>>) {
    let sign = p.sense().sign();
    let mut reduced: Vec<_> = p.objective().iter().map(|c| sign * c).collect();

    for (i, &y) in point.y.iter().enumerate() {
        let (indices, values) = p.constraints().row(i);

        for (&j, &v) in indices.iter().zip(values) {
            reduced[j as usize] -= y * v;
        }
    }
    // At x_j = 1 all other members of its witness are zero. Moving
    // the negative reduced cost to the row only raises their prices.
    for (j, row) in witness.into_iter().enumerate() {
        if let Some(i) = row
            && reduced[j] < 0.
            && point.x[j] > 0.5
        {
            point.y[i] += reduced[j];
        }
    }
}

fn gather(indices: &[usize], values: &[f64]) -> Vec<f64> {
    indices.iter().map(|&i| values[i]).collect()
}

fn implied(row: &Sparse, j: usize, pivot: f64, rhs: f64, bounds: &Bounds) -> bool {
    let (mut lo, mut hi) = (rhs, rhs);

    for &(k, a) in row {
        if k != j {
            let l = a * bounds.lower()[k];
            let u = a * bounds.upper()[k];
            lo -= l.max(u);
            hi -= l.min(u);
        }
    }
    let (x, y) = (lo / pivot, hi / pivot);
    !x.is_nan() && !y.is_nan() && x.min(y) >= bounds.lower()[j] && x.max(y) <= bounds.upper()[j]
}

impl Reduction {
    pub(super) fn new(
        p: &Problem,
        expired: impl Fn() -> bool,
        plan: ReductionPlan,
    ) -> Option<Self> {
        let compact = plan == ReductionPlan::Compact;
        // Preserve the existing boxed start when simplex can flip a
        // variable between distinct finite endpoints. Propagation also
        // changes the scaling and pivot order on these models.
        let vars = p.var_bounds();
        let propagate = plan == ReductionPlan::Propagate
            || (plan == ReductionPlan::Simplex
                && p.row_bounds().lower() != p.row_bounds().upper()
                && vars
                    .lower()
                    .iter()
                    .zip(vars.upper())
                    .any(|(&l, &u)| l == 0. && u == 0.)
                && vars
                    .lower()
                    .iter()
                    .zip(vars.upper())
                    .all(|(&l, &u)| l == u || u.is_infinite()));

        let remove_fixed = propagate || compact || plan == ReductionPlan::MixedInterior;
        let boxed = plan == ReductionPlan::Boxed;

        if expired() {
            return None;
        }

        let a = p.constraints();
        let (m, n) = (a.nrows(), a.ncols());
        let mut rows = vec![Sparse::new(); m];

        // Count each column once. Reuse these counters for the reduced
        // variable map after substitution.
        let mut index = vec![0; n];

        for &j in a.col_idx() {
            index[j as usize] += 1;
        }
        let mut cols: Vec<_> = index.iter().copied().map(Sparse::with_capacity).collect();

        // CSR columns increase within a row. Visiting rows in order
        // also builds sorted columns without searches or shifts.
        for (i, row) in rows.iter_mut().enumerate() {
            let (indices, values) = a.row(i);
            row.reserve_exact(indices.len());

            for (&j, &v) in indices.iter().zip(values) {
                if v != 0. {
                    row.push((j as usize, v));
                    cols[j as usize].push((i, v));
                }
            }
        }

        let mut rhs = p.row_bounds().lower().to_vec();
        let mut upper = p.row_bounds().upper().to_vec();
        let sign = p.sense().sign();
        let mut cost: Vec<_> = p.objective().iter().map(|v| v * sign).collect();
        let mut offset = p.offset() * sign;
        let mut pivots = Vec::new();

        let mut keep_row = vec![true; m];
        let mixed = boxed || rhs != upper;
        let mut fixed = Vec::new();

        // Fixed variables have unrestricted reduced costs. Shift both
        // row endpoints and the constant before recording any pivots.
        if remove_fixed {
            let b = p.var_bounds();

            for (j, column) in cols.iter_mut().enumerate() {
                let x = b.lower()[j];

                if x != b.upper()[j] {
                    continue;
                }
                for (i, a) in std::mem::take(column) {
                    rhs[i] -= x * a;
                    upper[i] -= x * a;
                }

                offset += cost[j] * x;
                fixed.push((j, x));
            }

            // Compact wide rows once even when many columns are fixed.
            if !fixed.is_empty() {
                for row in &mut rows {
                    row.retain(|&(j, _)| b.lower()[j] != b.upper()[j]);
                }
            }
        }

        let mut forced = Vec::new();

        if propagate {
            // A zero fixing may expose another forcing row. Stopping
            // early only leaves more work for the reduced simplex solve.
            for _ in 0..8 {
                if expired() {
                    return None;
                }

                let before = fixed.len();

                for i in 0..m {
                    if rows[i].is_empty() {
                        if rhs[i] <= 0. && upper[i] >= 0. {
                            keep_row[i] = false;
                        }

                        continue;
                    }

                    let positive = upper[i] == 0.
                        && rows[i]
                            .iter()
                            .all(|&(j, a)| a > 0. && p.var_bounds().lower()[j] == 0.);
                    let negative = rhs[i] == 0.
                        && rows[i]
                            .iter()
                            .all(|&(j, a)| a < 0. && p.var_bounds().lower()[j] == 0.);

                    if !(positive || negative) {
                        continue;
                    }

                    keep_row[i] = false;
                    let mut columns = Vec::with_capacity(rows[i].len());

                    for (j, a) in std::mem::take(&mut rows[i]) {
                        let entries = std::mem::take(&mut cols[j]);

                        for &(r, _) in &entries {
                            if r != i {
                                remove_entry(&mut rows[r], j);
                            }
                        }
                        columns.push((a, cost[j], entries));
                        fixed.push((j, 0.));
                    }
                    forced.push(ForcedRow { row: i, columns });
                }

                if fixed.len() == before {
                    break;
                }
            }
        }

        // On sparse systems also allow short rows to retain a box. Keeping
        // the row adds at most 15 entries to the no-fill substitution.
        let sparse = boxed
            || mixed
                && a.nnz() < 4 * n
                && (256..=1024).contains(&m)
                && p.var_bounds()
                    .lower()
                    .iter()
                    .zip(p.var_bounds().upper())
                    .all(|(l, u)| l != u);

        // A little more fill is cheap on very sparse systems. Restrict
        // inequality substitution to small, tall trials or improving
        // singleton columns after a cascade of zero fixings.
        let thin = plan == ReductionPlan::Simplex && a.nnz() <= 3 * n;
        let cascade = !forced.is_empty();
        let monotone = cascade || thin && mixed && n <= m && m <= 256;
        let short_boxes = compact && m < 256 && !fixed.is_empty();
        // On wide LPs with free columns, accepting limited fill in
        // short implied equalities can substantially shrink the basis.
        // Leave the nonnegative case free of fill on its long totals.
        let short_balances =
            plan == ReductionPlan::Propagate && vars.lower().iter().any(|&v| v != 0.);

        let fill_limit = if cascade && short_balances {
            20
        } else if cascade {
            0
        } else if monotone || (thin && !mixed) {
            12
        } else if short_boxes {
            6
        } else {
            2
        };

        // Long singleton totals can be charged directly to the
        // objective on nonnegative models. On boxed models limit
        // substitution to short rows to keep reduced costs sparse.
        let max_width = if plan != ReductionPlan::Propagate {
            128
        } else if short_balances {
            16
        } else {
            n
        };

        let mut order: Vec<_> = (0..m).collect();
        order.sort_by_key(|&i| rows[i].len());

        // On wide sparse equality systems, first consume singleton
        // columns in the longest balances before eliminating short rows.
        if thin && !mixed {
            order.reverse();
        } else if short_boxes {
            // Prefer a short pivot column to avoid propagating a
            // retained bound through many rows. Break ties by width.
            order.sort_by_key(|&i| {
                rows[i]
                    .iter()
                    .map(|&(j, _)| cols[j].len())
                    .min()
                    .unwrap_or(0)
            });
        }

        for _ in 0..3 {
            let before = pivots.len();

            for &i in &order {
                if expired() {
                    return None;
                }

                let row = &rows[i];
                let width = row.len();
                let inequality = rhs[i] != upper[i];
                let b = upper[i];

                if !(1..=max_width).contains(&width)
                    || (inequality && !(monotone && rhs[i] == f64::NEG_INFINITY && b.is_finite()))
                {
                    continue;
                }

                let largest = row.iter().map(|&(_, a)| a.abs()).fold(0., f64::max);
                // At worst the pivot creates (width-1)(height-1) entries
                // while removing width+height-1. Bound fill before accounting for any retained box.
                let Some((j, pivot)) = row
                    .iter()
                    .copied()
                    .filter(|&(j, pivot)| {
                        let height = cols[j].len();

                        if width > 128 && height != 1 {
                            return false;
                        }

                        // For a*x + t <= b with a>0, raising x to
                        // (b-t)/a must preserve every other row, its
                        // box and the objective or improve them.
                        if inequality && cascade && height != 1 {
                            return false;
                        }

                        if inequality
                            && !(pivot > 0.
                                && cost[j] <= 0.
                                && p.var_bounds().upper()[j] == f64::INFINITY
                                && cols[j].iter().all(|&(r, v)| {
                                    r == i
                                        || (v < 0. && rhs[r] == f64::NEG_INFINITY)
                                        || (v > 0. && upper[r] == f64::INFINITY)
                                }))
                        {
                            return false;
                        }

                        // Substitute a singleton supply into its balance
                        // equation. Leave forced assignment edges in place.
                        (mixed
                            || width > 1
                            || (height == 2
                                && cols[j].iter().any(|&(r, _)| r != i && rhs[r] == 0.)))
                            && height <= 32
                            && width.saturating_sub(2) * height.saturating_sub(2) <= fill_limit
                            && pivot.abs() >= 1e-4 * largest
                            && ((mixed
                                && (height == 1
                                    || width == 2
                                    || (sparse || short_boxes) && width <= 16))
                                || implied(row, j, pivot, b, p.var_bounds()))
                    })
                    // Each implied-bound check scans the whole row.
                    .take(if width > 128 { 1 } else { usize::MAX })
                    .min_by_key(|&(j, pivot)| {
                        (
                            mixed && !implied(row, j, pivot, b, p.var_bounds()),
                            cols[j].len(),
                        )
                    })
                else {
                    continue;
                };

                let retain = mixed && !implied(row, j, pivot, b, p.var_bounds());
                let mut terms = std::mem::take(&mut rows[i]);
                let mut prices = std::mem::take(&mut cols[j]);
                let value = remove_entry(&mut terms, j)?;
                remove_entry(&mut prices, i);

                for &(k, v) in &terms {
                    if !retain {
                        remove_entry(&mut cols[k], i);
                    }

                    cost[k] -= v * (cost[j] / value);
                }
                offset += b * (cost[j] / value);

                for &(r, entry) in &prices {
                    remove_entry(&mut rows[r], j);

                    let factor = entry / value;
                    rhs[r] -= factor * b;
                    upper[r] -= factor * b;

                    for &(k, v) in &terms {
                        let delta = -factor * v;
                        add_entry(&mut rows[r], k, delta);
                        add_entry(&mut cols[k], r, delta);
                    }
                }

                // For ax + t = b, carry the eliminated box as
                // b - max(aL,aU) <= t <= b - min(aL,aU).
                keep_row[i] = retain;

                if retain {
                    let lo = value * p.var_bounds().lower()[j];
                    let hi = value * p.var_bounds().upper()[j];
                    rhs[i] = b - lo.max(hi);
                    upper[i] = b - lo.min(hi);
                    rows[i] = terms.clone();
                }

                pivots.push(Pivot {
                    row: i,
                    col: j,
                    value,
                    rhs: b,
                    cost: cost[j],
                    terms,
                    prices,
                });
            }

            if pivots.len() == before {
                break;
            }
        }

        // A compact trial also removes fixed columns or singleton
        // rows, so it need not eliminate many equality pivots.
        if (!compact && (pivots.is_empty() || pivots.len() * 10 < m)) || expired() {
            return None;
        }

        let mut keep_col = vec![true; n];

        for pivot in &pivots {
            keep_col[pivot.col] = false;
        }

        for &(j, _) in &fixed {
            keep_col[j] = false;
        }

        let live_cols: Vec<_> = (0..n).filter(|&j| keep_col[j]).collect();

        for (k, &j) in live_cols.iter().enumerate() {
            index[j] = k;
        }

        let vars = p.var_bounds();
        let mut lo = gather(&live_cols, vars.lower());
        let mut hi = gather(&live_cols, vars.upper());
        let mut tightenings = Vec::new();

        // Repricing costs one pass through the reduced matrix. Reserve
        // it for models where a material fraction of rows disappear.
        if mixed && (!remove_fixed || compact || cascade) {
            let count = rows.iter().filter(|row| row.len() == 1).count();

            if count >= 8 && count * 16 >= keep_row.iter().filter(|&&live| live).count() {
                for (i, row) in rows.iter().enumerate() {
                    if row.len() != 1 {
                        continue;
                    }
                    let &(j, a) = row.first()?;
                    let k = index[j];
                    let (l, u) = if a > 0. {
                        (rhs[i] / a, upper[i] / a)
                    } else {
                        (upper[i] / a, rhs[i] / a)
                    };

                    if l.is_nan() || u.is_nan() {
                        return None;
                    }
                    if l > lo[k] || u < hi[k] {
                        tightenings.push(Tightening {
                            row: i,
                            col: k,
                            coefficient: a,
                            lower: l > lo[k],
                            upper: u < hi[k],
                        });
                        lo[k] = lo[k].max(l);
                        hi[k] = hi[k].min(u);
                    }

                    keep_row[i] = false;
                }
            }
        }

        let live_rows: Vec<_> = (0..m).filter(|&i| keep_row[i]).collect();
        // Sorted order survives the monotone column renumbering.
        let mut ptr = vec![0];
        let mut indices = Vec::with_capacity(a.nnz());
        let mut values = Vec::with_capacity(a.nnz());

        for &i in &live_rows {
            for &(j, v) in &rows[i] {
                indices.push(index[j] as u32);
                values.push(v);
            }
            ptr.push(u32::try_from(values.len()).ok()?);
        }

        let problem = Problem::minimize(
            gather(&live_cols, &cost),
            Csr::from_raw_parts(live_rows.len(), live_cols.len(), ptr, indices, values).ok()?,
            Bounds::new(gather(&live_rows, &rhs), gather(&live_rows, &upper)).ok()?,
            Bounds::new(lo, hi).ok()?,
        )
        .ok()?
        .with_offset(offset)
        .ok()?;
        Some(Self {
            problem,
            rows: live_rows,
            cols: live_cols,
            pivots,
            fixed,
            tightenings,
            original_rows: m,
            forced,
        })
    }

    pub fn project(&self, point: &Point) -> Point {
        Point {
            x: gather(&self.cols, &point.x),
            y: gather(&self.rows, &point.y),
        }
    }

    pub fn recover(&self, point: Point) -> Point {
        let mut x = vec![0.; self.cols.len() + self.pivots.len() + self.fixed.len()];

        let mut y = vec![0.; self.original_rows];

        for (&j, v) in self.cols.iter().zip(point.x) {
            x[j] = v;
        }
        for (&i, v) in self.rows.iter().zip(point.y) {
            y[i] = v;
        }

        for &(j, v) in &self.fixed {
            x[j] = v;
        }

        // The last row to tighten a side owns that bound multiplier.
        // Transfer each reduced cost at most once, before undoing pivots.
        if !self.tightenings.is_empty() {
            let mut costs = self.problem.objective().to_vec();

            for (i, &r) in self.rows.iter().enumerate() {
                let (indices, values) = self.problem.constraints().row(i);

                for (&j, &a) in indices.iter().zip(values) {
                    costs[j as usize] -= a * y[r];
                }
            }
            for t in self.tightenings.iter().rev() {
                let cost = costs[t.col];

                if (t.lower && cost > 0.) || (t.upper && cost < 0.) {
                    y[t.row] = cost / t.coefficient;
                    costs[t.col] = 0.;
                }
            }
        }

        for p in self.pivots.iter().rev() {
            // Undo the substitution before recovering earlier pivots.
            x[p.col] = p.terms.iter().fold(p.rhs, |b, &(k, a)| b - a * x[k]) / p.value;
            // The retained row price contributes the bound multiplier.
            // Dropped rows start at zero.
            y[p.row] += p.prices.iter().fold(p.cost, |c, &(r, a)| c - a * y[r]) / p.value;
        }

        // Earlier fixings can appear in later rows, so recover their
        // prices last. Every later multiplier is then known.
        for group in self.forced.iter().rev() {
            group.restore_price(&mut y);
        }
        Point { x, y }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_balance_substitutes_a_free_column_in_multiple_rows() {
        // w <= 0 fixes w. All three columns of x - y - z = 1 also
        // occur in both inequalities, so every pivot allows some fill.
        let rows = [(0, 0, 1.), (0, 1, -1.), (0, 2, -1.), (3, 3, 1.)];
        let entries = rows
            .into_iter()
            .chain((1..3).flat_map(|i| (0..3).map(move |j| (i, j, 1.))));

        let p = Problem::minimize(
            vec![1., 0., 0., -1.],
            Csr::from_triplets(4, 4, entries).unwrap(),
            Bounds::new(
                vec![1., 0., 0., f64::NEG_INFINITY],
                vec![1., f64::INFINITY, f64::INFINITY, 0.],
            )
            .unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY, 0., 0., 0.], vec![f64::INFINITY; 4]).unwrap(),
        )
        .unwrap();

        let reduction = Reduction::new(&p, || false, ReductionPlan::Propagate).unwrap();
        assert_eq!(reduction.problem.num_rows(), 2);
        assert_eq!(reduction.problem.objective(), [1., 1.]);
        let point = reduction.recover(Point::zero(&reduction.problem));
        assert_eq!(point.x, [1., 0., 0., 0.]);
        assert_eq!(point.y, [1., 0., 0., -1.]);
        assert_eq!(
            super::super::kkt::evaluate(&p, &point.x, &point.y, &mut Default::default()).worst(),
            0.
        );
    }

    #[test]
    fn cascading_zero_bounds_restore_both_price_signs() {
        // x <= 0, x - y >= 0, y + z <= 0. Undo in reverse so
        // the first row absorbs the price of the second.
        let mut p = Problem::minimize(
            vec![-1., -8., -3., 0., 0., 0.],
            Csr::from_triplets(
                4,
                6,
                [
                    (0, 0, 1.),
                    (1, 0, 1.),
                    (1, 1, -1.),
                    (2, 1, 1.),
                    (2, 2, 1.),
                    (3, 3, 1.),
                    (3, 4, -1.),
                    (0, 5, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, 0., f64::NEG_INFINITY, 0.],
                vec![0., f64::INFINITY, 0., 0.],
            )
            .unwrap(),
            Bounds::new(
                vec![0.; 6],
                vec![
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    0.,
                ],
            )
            .unwrap(),
        )
        .unwrap();
        let reduction = Reduction::new(&p, || false, ReductionPlan::Simplex).unwrap();
        assert_eq!(reduction.forced.len(), 3);
        let point = reduction.recover(Point::zero(&reduction.problem));
        assert_eq!(point.x, [0.; 6]);
        assert_eq!(point.y, [-6., 5., -3., 0.]);
        assert_eq!(
            super::super::kkt::evaluate(&p, &point.x, &point.y, &mut Default::default()).worst(),
            0.
        );

        let mut upper = p.var_bounds().upper().to_vec();
        upper[3] = 5.;
        p.set_var_bounds(Bounds::new(vec![0.; 6], upper).unwrap())
            .unwrap();
        let boxed = Reduction::new(&p, || false, ReductionPlan::Simplex).unwrap();
        assert!(boxed.forced.is_empty());
    }

    #[test]
    fn substitution_keeps_fill_sorted_and_drops_exact_cancellation() {
        let mut row = vec![(2, 1.), (5, -4.)];
        add_entry(&mut row, 3, 0.25);
        add_entry(&mut row, 0, 2.);
        add_entry(&mut row, 2, -1.);
        add_entry(&mut row, 5, 1.);
        add_entry(&mut row, 6, 0.);
        assert_eq!(remove_entry(&mut row, 2), None);
        assert_eq!(remove_entry(&mut row, 3), Some(0.25));
        assert_eq!(row, [(0, 2.), (5, -3.)]);
    }

    #[test]
    fn compact_trial_recovers_prices_without_any_equality_pivots() {
        let lp = Problem::minimize(
            vec![1., -2., 1.],
            Csr::from_triplets(
                3,
                3,
                [(0, 0, 1.), (0, 1, 1.), (1, 1, 1.), (1, 2, 1.), (2, 2, 1.)],
            )
            .unwrap(),
            Bounds::at_most(vec![5., 10., 4.]).unwrap(),
            Bounds::new(vec![2., 0., 0.], vec![2., f64::INFINITY, f64::INFINITY]).unwrap(),
        )
        .unwrap();

        let mut used = 0;
        let point = simplex_trial(
            &lp,
            &Settings::default(),
            Instant::now(),
            &mut used,
            ReductionPlan::Compact,
        )
        .unwrap();
        assert_eq!(point.x, [2., 3., 0.]);
        assert_eq!(point.y, [-2., 0., 0.]);
    }

    #[test]
    fn only_the_tightest_signed_singleton_receives_the_price() {
        // x = z+1 and several competing intervals on -2z. The
        // second singleton tightens both bounds to 1 <= z <= 3.
        let mut entries = vec![(0, 0, 1.), (0, 1, -1.), (9, 1, 1.), (9, 2, 1.)];
        entries.extend((1..=8).map(|i| (i, 1, -2.)));
        let mut lo = vec![-8.; 10];
        let mut hi = vec![0.; 10];
        lo[0] = 1.;
        hi[0] = 1.;
        lo[2] = -6.;
        hi[2] = -2.;
        lo[9] = 0.;
        hi[9] = 10.;

        for c in [2., -4.] {
            let lp = Problem::minimize(
                vec![1., c, 1.],
                Csr::from_triplets(10, 3, entries.clone()).unwrap(),
                Bounds::new(lo.clone(), hi.clone()).unwrap(),
                Bounds::nonnegative(3),
            )
            .unwrap();
            let r = Reduction::new(&lp, || false, ReductionPlan::Simplex).unwrap();
            assert_eq!(r.rows, [9]);
            assert_eq!(r.problem.var_bounds().lower()[0], 1.);
            assert_eq!(r.problem.var_bounds().upper()[0], 3.);
            let z = if c > 0. { 1. } else { 3. };
            let point = r.recover(Point {
                x: vec![z, 0.],
                y: vec![0.],
            });
            assert_eq!(point.x, [z + 1., z, 0.]);
            assert_eq!(point.y[1], 0.);
            assert_eq!(point.y[2], -(1. + c) / 2.);
            assert_eq!(
                super::super::kkt::evaluate(&lp, &point.x, &point.y, &mut Default::default())
                    .worst(),
                0.
            );
        }
    }

    #[test]
    fn fixed_cost_and_shifted_range_survive_equality_substitution() {
        // With f = 2 and f + x - y = 5, maximize 8 + 3y
        // over -3 <= 3y <= 6. The original upper row is active.
        let lp = Problem::maximize(
            vec![1., 2., 1.],
            Csr::from_triplets(
                2,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, -1.),
                    (1, 0, 4.),
                    (1, 1, 1.),
                    (1, 2, 2.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![5., 8.], vec![5., 17.]).unwrap(),
            Bounds::new(vec![2., 0., 0.], vec![2., f64::INFINITY, f64::INFINITY]).unwrap(),
        )
        .unwrap();
        let reduced = Reduction::new(&lp, || false, ReductionPlan::MixedInterior).unwrap();
        assert_eq!(reduced.problem.offset(), -8.);
        assert_eq!(reduced.problem.objective(), [-3.]);
        assert_eq!(reduced.problem.row_bounds().lower(), [-3.]);
        assert_eq!(reduced.problem.row_bounds().upper(), [6.]);
        let point = reduced.recover(Point {
            x: vec![2.],
            y: vec![-1.],
        });
        assert_eq!(point.x, [2., 5., 2.]);
        assert_eq!(point.y, [-1., -1.]);
        assert_eq!(
            super::super::kkt::evaluate(&lp, &point.x, &point.y, &mut Default::default()).worst(),
            0.
        );
    }

    #[test]
    fn retained_boxes_restore_prices_and_shift_both_sides() {
        for a in [-2., 2.] {
            let lp = Problem::maximize(
                vec![0.5 * a, 1.],
                Csr::from_triplets(2, 2, [(0, 0, a), (0, 1, 1.), (1, 0, 3.), (1, 1, 2.)]).unwrap(),
                Bounds::new(vec![5., 0.], vec![5., 30.]).unwrap(),
                Bounds::new(vec![0.; 2], vec![2., f64::INFINITY]).unwrap(),
            )
            .unwrap();
            // With y >= 0 the equality already implies its bound.
            let simple = Reduction::new(&lp, || false, ReductionPlan::Simplex).unwrap();
            assert_eq!(simple.cols, [0]);
            assert_eq!(simple.rows, [1]);
            // Force both pivot choices to retain a bound, keeping
            // the same optimum but exercising both signs of a.
            let mut lp = lp;
            let lower = if a > 0. { 2. } else { 6. };
            lp.set_var_bounds(Bounds::new(vec![0., lower], vec![2., f64::INFINITY]).unwrap())
                .unwrap();
            let r = Reduction::new(&lp, || false, ReductionPlan::Simplex).unwrap();
            let bounds = r.problem.row_bounds();

            assert_eq!(r.cols, [1]);
            assert_eq!(bounds.lower()[1], -15. / a);
            assert_eq!(bounds.upper()[1], 30. - 15. / a);
            let mut steps = 0;
            let point = simplex_trial(
                &lp,
                &Settings::default(),
                Instant::now(),
                &mut steps,
                ReductionPlan::Simplex,
            )
            .unwrap();
            assert_eq!(point.x, if a > 0. { [0., 5.] } else { [2., 9.] });
            assert_eq!(point.y, [-1., 0.]);
            assert_eq!(
                super::super::kkt::evaluate(&lp, &point.x, &point.y, &mut Default::default())
                    .worst(),
                0.
            );
        }
    }

    #[test]
    fn disjoint_unit_sums_start_at_the_cheapest_members() {
        let lp = Problem::maximize(
            (0..16).map(|j| (j + 1) as f64).collect(),
            Csr::from_triplets(2, 16, (0..16).map(|j| (j / 8, j, 1.))).unwrap(),
            Bounds::equal_to(vec![1.; 2]).unwrap(),
            Bounds::nonnegative(16),
        )
        .unwrap();
        let (_, mut witness) = unit_bounds(&lp).unwrap();
        assert_eq!(unit_groups(&lp, &witness), [(0, 7), (1, 15)]);
        witness[0] = Some(1);
        assert_eq!(unit_groups(&lp, &witness), [(1, 15)]);

        let mut steps = 0;
        let point = simplex_trial(
            &lp,
            &Settings::default(),
            Instant::now(),
            &mut steps,
            ReductionPlan::Simplex,
        )
        .unwrap();
        assert_eq!(steps, 2);
        assert_eq!(point.x[7] + point.x[15], 2.);
        assert_eq!(
            super::super::kkt::evaluate(&lp, &point.x, &point.y, &mut Default::default()).worst(),
            0.
        );
    }

    #[test]
    fn implied_upper_price_returns_to_the_supporting_row() {
        let lp = Problem::maximize(
            vec![3., 1., 0.],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, 1.), (1, 1, 1.), (1, 2, -1.)]).unwrap(),
            Bounds::at_most(vec![1., 1.]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        let (bounded, witness) = unit_bounds(&lp).unwrap();

        assert_eq!(bounded.var_bounds().upper(), &[1., 1., f64::INFINITY]);
        let mut point = Point {
            x: vec![1., 0., 0.],
            y: vec![-1., 0.],
        };

        let miss = |p: &Problem, q: &Point| {
            super::super::kkt::evaluate(p, &q.x, &q.y, &mut Default::default()).worst()
        };
        assert_eq!(miss(&bounded, &point), 0.);
        assert!(miss(&lp, &point) > 0.);
        restore_prices(&lp, &mut point, witness);
        assert_eq!(point.y, [-3., 0.]);
        assert_eq!(miss(&lp, &point), 0.);
    }

    #[test]
    fn reduced_trial_stops_at_the_shared_iteration_limit() {
        let lp = Problem::maximize(
            vec![1., 1.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 1, 1.)]).unwrap(),
            Bounds::new(vec![1., 0.], vec![1., 2.]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();

        let settings = Settings {
            iteration_limit: 2,
            ..Settings::default()
        };

        let mut used = 2;
        assert!(
            simplex_trial(
                &lp,
                &settings,
                Instant::now(),
                &mut used,
                ReductionPlan::Simplex
            )
            .is_none()
        );
        assert_eq!(used, 2);
    }

    #[test]
    fn undo_chained_pivots_in_reverse_for_both_sides() {
        // x = z + 1, y = 2x + 1, y + w = 8. The last equation
        // still restricts z, w after substitution.
        let lp = Problem::maximize(
            vec![1., 2., 0., 0.],
            Csr::from_triplets(
                3,
                4,
                [
                    (0, 0, -1.),
                    (0, 2, 1.),
                    (1, 0, -2.),
                    (1, 1, 1.),
                    (2, 1, 1.),
                    (2, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![-1., 1., 8.]).unwrap(),
            Bounds::nonnegative(4),
        )
        .unwrap()
        .with_offset(3.)
        .unwrap();
        let reduced = Reduction::new(&lp, || false, ReductionPlan::Simplex).unwrap();
        assert_eq!(reduced.rows, [2]);
        assert_eq!(reduced.cols, [2, 3]);
        assert_eq!(reduced.problem.objective(), [-5., 0.]);
        assert_eq!(reduced.problem.offset(), -10.);
        let point = reduced.recover(Point {
            x: vec![2.5, 0.],
            y: vec![-2.5],
        });
        assert_eq!(point.x, [3.5, 8., 2.5, 0.]);
        assert_eq!(point.y, [0., 0.5, -2.5]);
        assert_eq!(lp.objective_value(&point.x), 22.5);
    }

    #[test]
    fn monotone_upper_row_carries_the_downstream_price() {
        // Maximize y along y <= x <= z <= 4. Only x lacks a box upper bound.
        let model = |sign, limit, cost| {
            Problem::minimize(
                vec![cost, -1., 0.],
                Csr::from_triplets(
                    3,
                    3,
                    [
                        (0, 0, 1.),
                        (0, 2, -1.),
                        (1, 0, sign),
                        (1, 1, 1.),
                        (2, 2, 1.),
                    ],
                )
                .unwrap(),
                Bounds::at_most(vec![0., 0., 4.]).unwrap(),
                Bounds::new(vec![0.; 3], vec![limit, 10., 10.]).unwrap(),
            )
            .unwrap()
        };
        let lp = model(-1., f64::INFINITY, 0.);
        let reduced = Reduction::new(&lp, || false, ReductionPlan::Simplex).unwrap();
        assert_eq!(reduced.cols, [1, 2]);
        let point = reduced.recover(Point {
            x: vec![4., 4.],
            y: vec![-1., -1.],
        });
        assert_eq!(point.x, [4.; 3]);
        assert_eq!(point.y, [-1.; 3]);
        assert_eq!(
            super::super::kkt::evaluate(&lp, &point.x, &point.y, &mut Default::default()).worst(),
            0.
        );

        for blocked in [
            model(1., f64::INFINITY, 0.),
            model(-1., 2., 0.),
            model(-1., f64::INFINITY, 1.),
        ] {
            assert!(Reduction::new(&blocked, || false, ReductionPlan::Simplex).is_none());
        }
    }

    #[test]
    fn retain_a_binding_box_and_reject_inequalities() {
        let mut lp = Problem::minimize(
            vec![1., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![3.]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        assert!(Reduction::new(&lp, || false, ReductionPlan::Simplex).is_none());
        lp.set_row_bounds(Bounds::at_most(vec![3.]).unwrap())
            .unwrap();
        lp.set_var_bounds(Bounds::free(2)).unwrap();
        assert!(Reduction::new(&lp, || false, ReductionPlan::Simplex).is_none());
    }
}
