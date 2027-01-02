//! Recover common units before identifying integer structure. Normalize
//! rows only by exact divisors. No coefficient or bound is rounded to a
//! nearby integer.

use super::{
    Bounds, Instant, MilpError, MilpSolution, MilpStatus, Origin, Problem, Progress, Settings,
    purchases, reduce, search,
};

mod charges;
mod frontier;
mod ordered;
mod polarity;

pub(super) use charges::shared_costs;
pub(super) use frontier::binary_selection;
pub(super) use ordered::Ordered;

// Decompose a nonzero normal magnitude as odd * 2^exponent. The
// significand fits in 53 bits, including the implicit leading bit.
pub(super) fn parts(x: f64) -> (i64, i32) {
    let bits = x.abs().to_bits();
    let mantissa = (bits & ((1 << 52) - 1)) | (1 << 52);
    let shift = mantissa.trailing_zeros();
    (
        (mantissa >> shift) as i64,
        (bits >> 52) as i32 - 1023 - 52 + shift as i32,
    )
}

// A normal binary64 magnitude is an odd integer times a power of
// two. Compare the factors explicitly, including the exponent near
// underflow, so subnormal rounding cannot make the check pass.
pub(super) fn quotient(value: f64, scale: f64) -> Option<f64> {
    if scale == 1. && value.is_finite() {
        return Some(value);
    }
    if !scale.is_normal() {
        return None;
    }

    if value == 0. {
        return Some(0.);
    }
    let ratio = value / scale;

    if !value.is_normal() || !ratio.is_normal() {
        return None;
    }
    let (a, e) = parts(value);
    let (b, f) = parts(scale);
    let (q, r) = parts(ratio);
    (e == f + r && i128::from(a) == i128::from(b) * i128::from(q)).then_some(ratio)
}

// Add exact multiples of equalities to a test objective. Every
// feasible plan retains the same value after the offset adjustment.
#[cfg(test)]
pub(super) fn reprice(p: &Problem, mut weight: impl FnMut(usize) -> f64) -> Problem {
    let mut c = p.objective().to_vec();
    let mut base = p.offset();
    let b = p.row_bounds();

    for i in 0..p.num_rows() {
        if b.lower()[i] == b.upper()[i] {
            let w = weight(i);
            let (cols, values) = p.constraints().row(i);

            for (&j, &a) in cols.iter().zip(values) {
                c[j as usize] += w * a;
            }

            base -= w * b.lower()[i];
        }
    }
    let mut trial = p.clone();
    trial.set_objective(c).unwrap();
    trial.set_offset(base).unwrap();
    trial
}

// Largest power of two no greater than one dividing all costs and
// the offset. Shifting every nonzero input by the reciprocal is
// exact provided the caller bounds the scaled result.
pub(super) fn price_tick(p: &Problem) -> Option<f64> {
    price_unit(p.objective().iter().copied().chain([p.offset()]).map(Some))
}

// An expanded charge can fail its exact arithmetic check. Let the
// caller stream those charges without a temporary vector.
pub(super) fn price_unit(prices: impl IntoIterator<Item = Option<f64>>) -> Option<f64> {
    let mut exponent = 0;

    for v in prices {
        let v = v?;

        if v == 0. {
            continue;
        }
        if !v.is_normal() {
            return None;
        }
        exponent = exponent.min(parts(v).1);
    }

    (exponent >= f64::MIN_EXP - 1).then(|| 2f64.powi(exponent))
}

pub(super) fn divisor(values: &[f64], lo: f64, hi: f64) -> f64 {
    let mut odd = 0;
    let mut common = i32::MAX;
    let mut atom = (i64::MAX, i32::MAX);

    for &v in values {
        if v == 0. {
            continue;
        }
        if !v.is_normal() {
            return 1.;
        }
        let (part, unit) = parts(v);

        if odd != 1 {
            odd = super::integral::gcd(odd, part);
        }

        common = common.min(unit);
        atom = atom.min((part, unit));
    }
    if odd == 0 {
        return 1.;
    }
    // Including both finite endpoints in the gcd makes division exact
    // even when a rounded quotient would multiply back to the input.
    for side in [lo, hi] {
        if side != 0. && side.is_finite() {
            if !side.is_normal() {
                return 1.;
            }
            if odd != 1 {
                odd = super::integral::gcd(odd, parts(side).0);
            }
        }
    }

    // A row and its opposite side may arrive in different units.
    // Normalize compact integer ratios independently of their overall
    // power of two, even across the usual exponent window. Keep the
    // fallback for fine decimal data with large primitive coefficients.
    let compact = || {
        if common < f64::MIN_EXP - 1 {
            return false;
        }
        let unit = odd as f64 * 2f64.powi(common);
        let limit = unit * f64::from(u16::MAX);
        values.iter().all(|v| v.abs() <= limit)
    };
    let exponent = if (-10..=10).contains(&common) || compact() {
        common
    } else if (-10..=10).contains(&atom.1) {
        // With fine decimal charges the common exponent may expose
        // a huge integer. Use the exponent of the simplest coefficient
        // even if its odd part does not divide the row. The gcd above
        // still controls the entire odd factor.
        atom.1
    } else {
        return 1.;
    };

    let divisor = odd as f64 * 2f64.powi(exponent);

    if divisor == 1.
        || values
            .iter()
            .copied()
            .chain([lo, hi])
            .all(|v| v == 0. || !v.is_finite() || (v / divisor).is_normal())
    {
        divisor
    } else {
        1.
    }
}

// Prefer nonnegative loads, then upper inequalities. For a homogeneous
// equality, keep an isolated output on the positive side when possible.
fn flip(a: &[f64], lo: f64, hi: f64) -> bool {
    if a.is_empty() {
        return false;
    }

    let positives = a.iter().filter(|&&v| v > 0.).count();

    if positives == 0 || positives == a.len() {
        return positives == 0;
    }

    if lo != hi {
        return !hi.is_finite() && lo.is_finite();
    }
    if lo != 0. {
        return lo < 0.;
    }

    let negatives = a.len() - positives;
    positives > negatives || (positives == negatives && a[0] < 0.)
}

struct Row {
    index: usize,
    divisor: f64,
    lo: f64,
    hi: f64,
}

impl Row {
    fn reverse(&mut self) {
        self.divisor = -self.divisor;
        (self.lo, self.hi) = (-self.hi, -self.lo);
    }
}

// Opposite one-sided rows may be the only trace of a balance.
pub(super) fn restore_prices(
    p: &Problem,
    ids: &[usize],
    stop: &impl Fn() -> bool,
) -> Option<Problem> {
    let normal = restore(p, stop);
    charges::restore(normal.as_ref().unwrap_or(p), ids, stop)
}

fn restore(p: &Problem, stop: impl Fn() -> bool) -> Option<Problem> {
    let a = p.constraints();
    let bounds = p.row_bounds();
    let m = a.nrows();
    let mut rows = Vec::with_capacity(m);

    for i in 0..m {
        if i % 256 == 0 && stop() {
            return None;
        }
        let values = a.row(i).1;
        let (lo, hi) = (bounds.lower()[i], bounds.upper()[i]);
        let divisor = divisor(values, lo, hi);
        let mut row = Row {
            index: i,
            divisor,
            lo: lo / divisor,
            hi: hi / divisor,
        };

        // Choose a common orientation independent of which endpoint is
        // present. The lower and upper sides can be different input rows.
        if values.iter().find(|&&x| x != 0.).is_some_and(|&x| x < 0.) {
            row.reverse();
        }

        rows.push(row);
    }

    // Only identical normalized coefficients describe one expression.
    // Even a single differing bit keeps the constraints independent.
    let compare = |left: &Row, right: &Row| {
        let (x, b) = a.row(left.index);
        let (y, c) = a.row(right.index);
        x.cmp(y).then_with(|| {
            b.iter()
                .map(|x| x / left.divisor)
                .partial_cmp(c.iter().map(|y| y / right.divisor))
                .unwrap()
        })
    };
    rows.sort_unstable_by(|x, y| compare(x, y).then(x.index.cmp(&y.index)));
    rows.dedup_by(|later, first| {
        if !compare(later, first).is_eq() {
            return false;
        }
        first.lo = first.lo.max(later.lo);
        first.hi = first.hi.min(later.hi);
        true
    });
    let mut changed = rows.len() != m;
    let mut nnz = 0;

    for row in &mut rows {
        if row.lo > row.hi {
            return None;
        }

        let values = a.row(row.index).1;
        nnz += values.len();

        // Now choose the orientation used by structure recognition.
        if row.divisor < 0. {
            row.reverse();
        }
        if flip(values, row.lo, row.hi) {
            row.reverse();
        }
        changed |= row.divisor != 1.;
    }

    if !changed || stop() {
        return None;
    }

    rows.sort_unstable_by_key(|r| r.index);

    let mut lo = Vec::with_capacity(rows.len());
    let mut hi = Vec::with_capacity(rows.len());
    let mut ptr = Vec::with_capacity(rows.len() + 1);
    let mut cols = Vec::with_capacity(nnz);
    let mut values = Vec::with_capacity(nnz);

    ptr.push(0);

    for row in &rows {
        if lo.len() % 256 == 0 && stop() {
            return None;
        }

        lo.push(row.lo);
        hi.push(row.hi);

        let (indices, input) = a.row(row.index);
        cols.extend_from_slice(indices);
        values.extend(input.iter().map(|v| v / row.divisor));
        ptr.push(cols.len() as u32);
    }
    let a = crate::Csr::from_raw_parts(rows.len(), a.ncols(), ptr, cols, values).ok()?;
    p.with_linear_rows(a, Bounds::new(lo, hi).ok()?)
}

// Try a compact integer order directly. If splitting or scaling
// equalities hid the count rows, one merge can expose them. Both
// attempts must still pass the original model checks on expansion.
pub(super) fn orders(
    p: &Problem,
    ids: &[usize],
    limit: u64,
    stop: impl Fn() -> bool,
) -> Option<super::Incumbent> {
    if ids.len() != p.num_vars()
        || ids.len().max(p.num_rows()) > u128::BITS as usize
        || limit == 0
        || stop()
    {
        return None;
    }

    purchases::solve(p, ids, limit, &stop).or_else(|| {
        let q = restore(p, &stop)?;
        purchases::solve(&q, ids, limit, stop)
    })
}

// A projected model normally owns the first LP. A coupled
// capacity network can benefit from ordering after normalization.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Tree {
    Disabled,
    Coupled,
    Any,
}

pub(super) struct Retry<'a> {
    pub settings: &'a Settings,
    pub node_limit: u64,
    pub start: Instant,
    pub tree: Tree,
}

pub(super) fn trial(
    problem: &Problem,
    ids: &[usize],
    retry: Retry<'_>,
    prior: &mut MilpSolution,
    bound: &mut f64,
    report: &dyn Fn(Progress),
) -> Result<bool, MilpError> {
    let Retry {
        settings,
        node_limit,
        start,
        tree: permitted,
    } = retry;

    let expired = || settings.expired(start);
    // Projecting a price equation can remove the only obstacle to
    // an exact translation. Check the surviving sides and prices
    // before normalizing, keeping the native model for the LP tree.
    let parent = problem;
    let bounds = parent.var_bounds();
    // Polarity already translates two-point integer domains and
    // can reverse them in the same pass. Retry a separate translation
    // alongside those switches only for wider domains.
    let shifted_switch = permitted != Tree::Disabled
        && ids.iter().any(|&j| {
            bounds.lower()[j] != 0. && reduce::consecutive(bounds.lower()[j], bounds.upper()[j])
        });

    let shifted_wide = |model: &Problem| {
        let bounds = model.var_bounds();
        bounds
            .lower()
            .iter()
            .zip(bounds.upper())
            .any(|(&l, &h)| reduce::movable(l, h) && !reduce::consecutive(l, h))
    };
    let moved = if permitted == Tree::Disabled || shifted_switch && !shifted_wide(parent) {
        None
    } else {
        reduce::translate(parent, ids, None, settings.tolerance.min(1e-8), expired)
    };

    let problem = moved.as_ref().unwrap_or(parent);
    let normal = restore(problem, expired);
    let target = normal.as_ref().unwrap_or(problem);

    let mut visit = |sparse: Option<&Problem>,
                     reduced: Option<reduce::Reduced>,
                     change: Option<&polarity::Change>,
                     tree: bool|
     -> Result<bool, MilpError> {
        let target = change.map_or(sparse.unwrap_or(target), |c| &c.problem);

        if prior.nodes >= node_limit || prior.iterations >= settings.iteration_limit || expired() {
            return Ok(false);
        }

        let (model, columns) = reduced
            .as_ref()
            .map_or((target, ids), |r| (&r.problem, r.integers.as_slice()));

        // A pending projection can expose more parallel rows. Let
        // it merge them before starting the tree unless recovering a
        // sparse price here supplied information that it would lose.
        let coupled = (permitted == Tree::Any || permitted == Tree::Coupled && sparse.is_some())
            && columns.len() == model.num_vars()
            && purchases::network(model) == Some(purchases::Network::Coupled);

        let tree = tree || coupled;

        if tree && (prior.incumbent.is_some() || prior.nodes != 0 || prior.iterations != 0) {
            return Ok(false);
        }
        if !tree
            && moved.is_none()
            && normal.is_none()
            && sparse.is_none()
            && change.is_none()
            && reduced.is_none()
        {
            return Ok(false);
        }

        let sorted = if coupled {
            let Some(order) = reduce::schedule(model, columns, expired) else {
                return Ok(false);
            };
            Some(order)
        } else {
            None
        };

        let (model, columns) = sorted
            .as_ref()
            .map_or((model, columns), |q| (&q.problem, q.integers.as_slice()));

        // Reversing a shifted switch can cancel the low bits that
        // blocked an exact quantity shift. Retry that shift only
        // on the unprojected recognition pass.
        let centered = if !tree
            && reduced.is_none()
            && change.is_some()
            && shifted_switch
            && shifted_wide(target)
        {
            reduce::translate(target, ids, None, settings.tolerance.min(1e-8), expired)
        } else {
            None
        };

        let model = centered.as_ref().unwrap_or(model);
        let setup = start.elapsed();
        let mut trial = settings.clone();
        trial.iteration_limit -= prior.iterations;
        trial.time_limit = settings.time_limit.map(|t| t.saturating_sub(setup));
        let answer = search(
            model,
            columns,
            trial,
            node_limit - prior.nodes,
            &|mut progress| {
                progress.nodes += prior.nodes;
                progress.iterations += prior.iterations;
                report(progress);
            },
            if tree {
                Origin::Reduced {
                    priced: false,
                    hint: None,
                    learning: None,
                }
            } else {
                Origin::Recognition
            },
        )
        .map_err(|error| match &sorted {
            Some(q) => q.expand_error(error),
            None => error,
        })
        .map_err(|error| match &reduced {
            Some(r) => r.expand_error(error),
            None => error,
        })?;

        // Feasibility tolerances are absolute in the original row units.
        let checked =
            answer.postsolve_projection(start, setup, parent, ids, settings, |mut x, cost| {
                if let Some(source) = &centered
                    && reduce::move_point(source, target, &mut x)
                {
                    *cost = super::point_objective(target, &x);
                }

                let x = match sorted {
                    Some(q) => q.expand(reduced.as_ref().map_or(target, |r| &r.problem), x),
                    None => x,
                };

                let mut x = match reduced {
                    Some(r) => r.expand_at(target, x, Some(cost)),
                    None => x,
                };

                if let Some(c) = change {
                    c.expand(&mut x);
                }

                if let Some(q) = sparse {
                    // Price cancellation may also have exposed an
                    // exact shift. Undo it before comparing costs.
                    if reduce::move_point(q, problem, &mut x) {
                        *cost = super::point_objective(problem, &x);
                    }
                    charges::reconcile(problem, q, &mut x, cost, settings.tolerance);
                }

                if moved.is_some() && reduce::move_point(problem, parent, &mut x) {
                    *cost = super::point_objective(parent, &x);
                }

                x
            });

        Ok(merge(prior, checked, problem.sense().sign(), bound))
    };

    let mut attempt =
        |sparse: Option<&Problem>, change: Option<&polarity::Change>| -> Result<bool, MilpError> {
            // Some structures require an explicit price equation. Try them first.
            if visit(sparse, None, change, false)? {
                return Ok(true);
            }

            // Intersecting one-sided rows can expose both an objective
            // definition and now-singleton slacks in duplicate balances.
            // Substitute once, keeping the remaining budget.
            let model = change.map_or(sparse.unwrap_or(target), |c| &c.problem);

            if ids.len() < model.num_vars()
                && (sparse.is_some() && ids.len() <= u128::BITS as usize
                    || model.num_rows() < problem.num_rows()
                    || reduce::total_column(model).is_some())
                && let Some(reduced) = reduce::project(model, ids, expired)
            {
                return visit(sparse, Some(reduced), change, false);
            }
            Ok(false)
        };

    let mut inspect = |sparse: Option<&Problem>| -> Result<bool, MilpError> {
        if attempt(sparse, None)? {
            return Ok(true);
        }
        if !expired()
            && let Some(change) = polarity::restore(sparse.unwrap_or(target), ids, &expired)
        {
            return attempt(sparse, Some(&change));
        }
        Ok(false)
    };

    if inspect(None)? {
        return Ok(true);
    }

    let Some(sparse) = charges::restore(target, ids, expired) else {
        return Ok(false);
    };

    // A dense bill can round the price of changing origins even
    // when the same shift fits the equivalent sparse objective.
    // Recheck the surviving quantities after any partial translation.
    let sparse = if permitted != Tree::Disabled && shifted_wide(&sparse) {
        reduce::translate(&sparse, ids, None, settings.tolerance.min(1e-8), expired)
            .unwrap_or(sparse)
    } else {
        sparse
    };

    if inspect(Some(&sparse))? {
        return Ok(true);
    }

    // If balance prices account for every integer cost, they can
    // obscure the natural direction of the choices in a flow model.
    // Prefer the original objective. Reversing a switch can round
    // its offset even when the equivalent sparse prices admit the
    // exact reversal. In that case reconcile the prices on return.
    // Only the first tree may use either change of coordinates.
    if permitted == Tree::Any
        && normal.is_some()
        && ids.len() < problem.num_vars()
        && ids.iter().any(|&j| problem.objective()[j] != 0.)
        && ids.iter().all(|&j| sparse.objective()[j] == 0.)
        && sparse.objective().iter().any(|&price| price != 0.)
        && !expired()
    {
        if let Some(change) = polarity::restore(target, ids, &expired) {
            return visit(None, None, Some(&change), true);
        }
        // When only wider domains changed origin, keep the parent
        // tree if its prices rule out an exact reversal. Repricing
        // the switches alone would leave the quantity shift unresolved.
        if (moved.is_some() || shifted_switch || !shifted_wide(&sparse))
            && let Some(change) = polarity::restore(&sparse, ids, &expired)
        {
            return visit(Some(&sparse), None, Some(&change), true);
        }
    }
    Ok(false)
}

// Keep the earliest verified point time, the cheaper assignment and
// both attempts' LP charges. Only a completed proof can end the solve.
fn merge(result: &mut MilpSolution, mut trial: MilpSolution, sign: f64, bound: &mut f64) -> bool {
    result.nodes += trial.nodes;
    result.iterations += trial.iterations;

    if trial.status == MilpStatus::Infeasible && result.incumbent.is_none() {
        result.status = MilpStatus::Infeasible;
        return true;
    }

    // A budget stop can leave a valid bound even when the tree
    // has yet to find a point. A failed reconstruction cannot.
    let price = trial.incumbent.as_ref().map(|point| sign * point.objective);
    let previous = result.incumbent.as_ref().map(|old| sign * old.objective);
    let keep = match trial.status {
        MilpStatus::NodeLimit
        | MilpStatus::IterationLimit
        | MilpStatus::TimeLimit
        | MilpStatus::Interrupted => true,
        MilpStatus::Optimal => price.is_some(),
        MilpStatus::Infeasible | MilpStatus::UnboundedRelaxation | MilpStatus::NumericalError => {
            false
        }
    };

    if keep
        && let Some(b) = trial.best_bound.map(|b| sign * b)
        && b.is_finite()
        && price.is_none_or(|cost| b <= cost)
        && previous.is_none_or(|cost| b <= cost)
    {
        *bound = bound.max(b);
    }

    let Some(price) = price else {
        return false;
    };

    if previous.is_some_and(|old| old < price) {
        return false;
    }

    trial.first_incumbent_time = result.first_incumbent_time.or(trial.first_incumbent_time);

    if trial.status == MilpStatus::Optimal {
        trial.nodes = result.nodes;
        trial.iterations = result.iterations;
        *result = trial;
        return true;
    }

    result.incumbent = trial.incumbent;
    result.first_incumbent_time = trial.first_incumbent_time;

    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    fn retry(p: &Problem, ids: &[usize], tree: Tree, limit: u64) -> (bool, MilpSolution, f64) {
        let mut answer = MilpSolution::presolve(MilpStatus::NodeLimit, std::time::Duration::ZERO);
        let mut floor = f64::NEG_INFINITY;
        let solved = trial(
            p,
            ids,
            Retry {
                settings: &Settings::default(),
                node_limit: limit,
                start: Instant::now(),
                tree,
            },
            &mut answer,
            &mut floor,
            &|_| {},
        )
        .unwrap();
        assert!(answer.nodes <= limit);

        (solved, answer, floor)
    }

    #[test]
    fn compact_orders_use_the_merged_rows_and_keep_the_original_budget() {
        // Exact duplicates obscure a private lot. One order needs
        // four units, the other only two. The available lots hold three.
        let p = Problem::minimize(
            vec![1., 2., 4.],
            Csr::from_triplets(
                3,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (1, 0, 4.),
                    (1, 1, 2.),
                    (1, 2, -3.),
                    (2, 0, -12.),
                    (2, 1, -6.),
                    (2, 2, 9.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![1., f64::NEG_INFINITY, 0.], vec![1., 0., f64::INFINITY]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1., 1., 2.]).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2];
        assert!(purchases::solve(&p, &ids, 100, || false).is_none());
        assert!(orders(&p, &ids, 0, || false).is_none());
        assert!(orders(&p, &ids, 100, || true).is_none());
        assert!(orders(&p, &ids[..2], 100, || false).is_none());
        let point = orders(&p, &ids, 100, || false).unwrap();
        assert_eq!(point.x, [0., 1., 1.]);
        assert_eq!(point.objective, 6.);
        assert_eq!(point.violation, 0.);

        // A projected bill can expose a shift that was not exact
        // before projection. Only a fresh tree may retry it.
        let mut q = p.with_offset(-12.).unwrap();
        q.set_var_bounds(Bounds::new(vec![0., 0., 3.], vec![1., 1., 5.]).unwrap())
            .unwrap();
        q.set_row_bounds(
            Bounds::new(
                vec![1., f64::NEG_INFINITY, 27.],
                vec![1., -9., f64::INFINITY],
            )
            .unwrap(),
        )
        .unwrap();
        assert!(reduce::translate_early(&q, &ids));
        let (solved, answer, _) = retry(&q, &ids, Tree::Any, 1);
        assert!(solved, "{answer:?}");
        assert_eq!(answer.nodes, 0);
        let point = answer.incumbent.unwrap();
        assert_eq!(point.x, [0., 1., 4.]);
        assert_eq!(point.objective, 6.);
        assert_eq!(point.violation, 0.);
    }

    fn repriced_choices() -> Problem {
        // x+y=z, so at least one of the first two bits is zero.
        // Either lower envelope then forces 2w+v >= 2. Setting
        // y=z=1, w=0, v=2 attains this bound.
        Problem::minimize(
            vec![0.5, 0.5, -0.5, 2., 1.],
            Csr::from_triplets(
                4,
                5,
                [
                    (0, 0, 2.),
                    (0, 1, 2.),
                    (0, 2, -2.),
                    (1, 0, 1.),
                    (1, 3, 1.),
                    (1, 4, 0.5),
                    (2, 1, 1.),
                    (2, 3, 1.),
                    (2, 4, 0.25),
                    (3, 3, -0.25),
                    (3, 4, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![0., 1., 1., 0.],
                vec![0., f64::INFINITY, f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(vec![0.; 5], vec![1., 1., 1., 2., 2.]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn reverse_after_cancelling_a_balance_price_that_would_round_the_offset() {
        let p = repriced_choices().with_offset(f64::EPSILON / 16.).unwrap();
        let ids = [0, 1, 2];
        let normal = restore(&p, || false).unwrap();
        // Reversing z would subtract one half from the offset.
        assert!(polarity::restore(&normal, &ids, &|| false).is_none());
        let sparse = charges::restore(&normal, &ids, || false).unwrap();
        assert!(polarity::restore(&sparse, &ids, &|| false).is_some());
        let (solved, answer, _) = retry(&p, &ids, Tree::Any, 64);
        assert!(solved, "{answer:?}");
        assert_eq!(answer.status, MilpStatus::Optimal);
        let point = answer.incumbent.unwrap();
        assert_eq!(p.objective_value(&point.x), 2.);
        assert_eq!(point.objective, 2.);
        assert!(point.violation <= f64::EPSILON);

        for mode in [Tree::Coupled, Tree::Disabled] {
            let (solved, answer, _) = retry(&p, &ids, mode, 64);
            assert!(!solved);
            assert_eq!(answer.nodes, 0);
        }
    }

    #[test]
    fn cancelling_a_balance_can_make_a_quantity_shift_exact() {
        // x+y+w+z = 3. Removing a charge of -1/2 leaves just z.
        // Moving z to [0,5] first would round the constant at 1.25.
        let tail = f64::EPSILON / 2.;
        let p = Problem::minimize(
            vec![-0.5, -0.5, -0.5, 0.5],
            Csr::from_triplets(1, 4, (0..4).map(|j| (0, j, 1.))).unwrap(),
            Bounds::equal_to(vec![3.]).unwrap(),
            Bounds::new(vec![0., 0., 0., 1.], vec![1., 1., 1., 6.]).unwrap(),
        )
        .unwrap()
        .with_offset(0.75 + tail)
        .unwrap();

        let ids = [0, 1, 2];
        assert!(reduce::translate(&p, &ids, None, 1e-8, || false).is_none());
        let sparse = charges::restore(&p, &ids, || false).unwrap();
        assert_eq!(sparse.objective(), [0., 0., 0., 1.]);
        let centered = reduce::translate(&sparse, &ids, None, 1e-8, || false).unwrap();
        assert_eq!(centered.offset(), 0.25 + tail);

        for mode in [Tree::Any, Tree::Coupled] {
            let (solved, answer, _) = retry(&p, &ids, mode, 1);
            assert!(solved, "{answer:?}");
            assert_eq!(answer.status, MilpStatus::Optimal);
            assert_eq!(answer.nodes, 0);
            let point = answer.incumbent.unwrap();
            assert_eq!(point.x[3], 1.);
            assert_eq!(point.x[..3].iter().sum::<f64>(), 2.);
            assert_eq!(point.objective, 0.25 + tail);
            assert_eq!(point.violation, 0.);
        }
    }

    #[test]
    fn reversing_a_shifted_switch_exposes_the_exact_peak_origin() {
        // Choose one of 4-x, y or z. The corresponding peak h-1
        // is at least 2, 4 or 6. The last two rows are redundant,
        // but require exact cancellation at x=4 before h can move.
        let inf = f64::INFINITY;
        let p = Problem::minimize(
            vec![0., 0., 0., 1.],
            Csr::from_triplets(
                4,
                4,
                [
                    (0, 0, -1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 0, -2.),
                    (1, 1, 4.),
                    (1, 2, 6.),
                    (1, 3, -1.),
                    (2, 0, 0.1),
                    (2, 1, 1.),
                    (3, 0, 0.1),
                    (3, 3, -0.5),
                ],
            )
            .unwrap(),
            Bounds::new(vec![-3., -inf, 0., -inf], vec![-3., -9., inf, 0.4 - 0.5]).unwrap(),
            Bounds::new(vec![3., 0., 0., 1.], vec![4., 1., 1., inf]).unwrap(),
        )
        .unwrap()
        .with_offset(-1.)
        .unwrap();

        let ids = [0, 1, 2];
        assert!(reduce::translate(&p, &ids, None, 1e-8, || false).is_none());
        let (solved, answer, _) = retry(&p, &ids, Tree::Any, 1);
        assert!(solved, "{answer:?}");
        assert_eq!(answer.status, MilpStatus::Optimal);
        assert_eq!(answer.nodes, 0);
        let point = answer.incumbent.unwrap();
        assert_eq!(point.x, [3., 0., 0., 3.]);
        assert_eq!(point.objective, 2.);
        assert_eq!(point.violation, 0.);
    }

    #[test]
    fn an_inexact_quantity_shift_keeps_the_parent_tree() {
        let mut p = repriced_choices().with_offset(f64::EPSILON / 16.).unwrap();
        p.set_var_bounds(Bounds::new(vec![0., 0., 0., 0., 1.], vec![1., 1., 1., 2., 3.]).unwrap())
            .unwrap();
        let ids = [0, 1, 2];
        // Neither the shift v = 1 + v' nor the dense reversal of z
        // preserves the low bit of the offset.
        assert!(reduce::translate(&p, &ids, None, 1e-8, || false).is_none());
        let (solved, answer, _) = retry(&p, &ids, Tree::Any, 64);
        assert!(!solved);
        assert_eq!(answer.nodes, 0);
        let answer = crate::solve_milp(&p, &ids, Settings::default(), 64).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        let point = answer.incumbent.unwrap();
        // The two active bounds can intersect between binary64 values.
        assert!((p.objective_value(&point.x) - 2.).abs() <= f64::EPSILON);
        assert!(point.violation <= f64::EPSILON);
    }

    #[test]
    fn repriced_choices_can_start_one_tree_in_normalized_coordinates() {
        let p = repriced_choices();

        for (allow_tree, limit) in [(false, 64), (true, 1), (true, 64)] {
            let mode = if allow_tree {
                Tree::Any
            } else {
                Tree::Disabled
            };

            let (solved, answer, floor) = retry(&p, &[0, 1, 2], mode, limit);
            assert!(floor <= 2.);

            if !allow_tree {
                assert!(!solved, "{answer:?}");
                assert_eq!(answer.nodes, 0);
            } else {
                // Even at the one-node limit the normalized basis
                // now gives a checked bound for both children.
                assert!(solved, "{answer:?}");
                assert!((1..=limit).contains(&answer.nodes));
                assert!(floor.is_finite(), "{answer:?}");
                assert_eq!(answer.status, MilpStatus::Optimal);
                assert_eq!(answer.best_bound, Some(2.));
                let point = answer.incumbent.unwrap();
                assert_eq!(point.objective, 2.);
                // A tight pair can meet at a non-dyadic endpoint.
                assert!(point.violation <= f64::EPSILON);
                assert_eq!(point.x[0] + point.x[1], point.x[2]);
                assert_eq!(p.objective_value(&point.x), 2.);
            }
        }
    }

    #[test]
    fn exact_parallel_rows_intersect_and_nearby_coefficients_stay_separate() {
        let special = 2.0_f64.next_up();
        let p = Problem::minimize(
            vec![1., 2.],
            Csr::from_triplets(
                6,
                2,
                [
                    (0, 0, 1.),
                    (0, 1, 2.),
                    (1, 0, 1.),
                    (1, 1, special),
                    (2, 0, -4.),
                    (2, 1, -8.),
                    (3, 0, 1.),
                    (3, 1, 2.),
                    (4, 0, 1.),
                    (4, 1, 2.),
                    (5, 0, 1.),
                    (5, 1, 2.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![0., 0., -8., 0., 1., 0.],
                vec![2., 2., 0., special, 2., 2.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();
        let q = restore(&p, || false).unwrap();
        assert_eq!(q.constraints().values(), &[1., 2., 1., special]);
        assert_eq!(q.row_bounds().lower(), &[1., 0.]);
        assert_eq!(q.row_bounds().upper(), &[2., 2.]);
        assert!(restore(&q, || false).is_none());
    }

    #[test]
    fn separate_inequalities_recover_an_equality_in_both_orientations() {
        for factors in [
            [-0.5, 4., -2.],
            [8., 0.25, 1.],
            [-1.5, 8., -14.],
            [-2.5, -4., 7.],
        ] {
            let matrix = Csr::from_triplets(
                3,
                2,
                factors
                    .into_iter()
                    .enumerate()
                    .flat_map(|(i, f)| [(i, 0, f), (i, 1, -2. * f)]),
            )
            .unwrap();

            let intervals = |upper| {
                let (lo, hi) = factors
                    .into_iter()
                    .zip([(3., f64::INFINITY), (f64::NEG_INFINITY, upper), (-2., 4.)])
                    .map(|(f, (l, h))| {
                        if f < 0. {
                            (f * h, f * l)
                        } else {
                            (f * l, f * h)
                        }
                    })
                    .unzip();
                Bounds::new(lo, hi).unwrap()
            };
            let mut p =
                Problem::minimize(vec![1., 2.], matrix, intervals(3.), Bounds::nonnegative(2))
                    .unwrap();
            let q = restore(&p, || false).unwrap();
            assert_eq!(q.constraints().values(), &[1., -2.]);
            assert_eq!(q.row_bounds(), &Bounds::equal_to(vec![3.]).unwrap());
            assert!(restore(&q, || false).is_none());
            p.set_row_bounds(intervals(3.0_f64.next_down())).unwrap();
            assert!(restore(&p, || false).is_none());
        }
    }

    #[test]
    fn small_integer_ratios_recover_both_sides_across_scales() {
        for exponent in [-150, -15, -12, -11, -10, 0, 13, 51, 100] {
            let f = 7. * 2f64.powi(exponent);
            let p = Problem::minimize(
                vec![0.; 3],
                Csr::from_triplets(
                    2,
                    3,
                    [
                        (0, 0, 2048. * f),
                        (0, 1, -f),
                        (0, 2, 553. * f),
                        (1, 0, -16.),
                        (1, 1, 1. / 128.),
                        (1, 2, -553. / 128.),
                    ],
                )
                .unwrap(),
                Bounds::new(vec![f64::NEG_INFINITY; 2], vec![3. * f, -3. / 128.]).unwrap(),
                Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
            )
            .unwrap();
            let q = restore(&p, || false).unwrap();
            assert_eq!(q.constraints().values(), &[2048., -1., 553.]);
            assert_eq!(q.row_bounds().lower(), &[3.]);
            assert_eq!(q.row_bounds().upper(), &[3.]);
            assert!(restore(&q, || false).is_none());
        }

        assert_eq!(divisor(&[0.1, 1.], 0., 0.), 1.);
        assert_eq!(divisor(&[f64::MIN_POSITIVE, 2.], 0., 0.), 1.);
    }

    #[test]
    fn align_decimal_charges_without_dividing_by_the_odd_part_of_a_total() {
        for odd in [3., 5., 7., 27.] {
            for exponent in [-10, -5, 0, 3, 10] {
                let f = 2f64.powi(exponent);
                let price = 2.94_f64;
                let p = Problem::minimize(
                    vec![0.; 3],
                    Csr::from_triplets(
                        3,
                        3,
                        [
                            (0, 0, odd * f),
                            (0, 1, -price * f),
                            (0, 2, -1.07 * f),
                            (1, 0, -odd * 8.),
                            (1, 1, price * 8.),
                            (1, 2, 1.07 * 8.),
                            (2, 0, odd),
                            (2, 1, -price.next_up()),
                            (2, 2, -1.07),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(vec![f64::NEG_INFINITY; 3], vec![f, -8., 1.]).unwrap(),
                    Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
                )
                .unwrap();
                let q = restore(&p, || false).unwrap();
                assert_eq!(
                    q.constraints().values(),
                    &[odd, -price, -1.07, odd, -price.next_up(), -1.07]
                );
                assert_eq!(q.row_bounds().lower(), &[1., f64::NEG_INFINITY]);
                assert_eq!(q.row_bounds().upper(), &[1., 1.]);
                assert!(restore(&q, || false).is_none());
            }
        }

        // Scaling around an odd total cannot round a tiny bound or overflow a coefficient.
        assert_eq!(divisor(&[12., 1.07], f64::MIN_POSITIVE, 0.5), 1.);
        assert_eq!(divisor(&[0.75, f64::MAX], 0., 1.), 1.);
    }

    #[test]
    fn divisors_require_an_exact_common_odd_part() {
        assert_eq!(divisor(&[-2.25, 5.25], 3., f64::INFINITY), 0.75);
        assert_eq!(divisor(&[9., -21.], 3., 11.), 1.);
        assert_eq!(divisor(&[9., -21.], 3., 12.), 3.);
        assert_eq!(divisor(&[3., 6.], 1., f64::INFINITY), 1.);
        assert_eq!(divisor(&[3., 6.], 0., 6.0_f64.next_up()), 1.);
        assert_eq!(divisor(&[3., 6.0_f64.next_up()], 0., 6.), 1.);
        assert_eq!(divisor(&[3., 6.], 0., f64::from_bits(3)), 1.);
    }

    #[test]
    fn exact_quotient_checks_rounding_and_the_normal_boundary() {
        assert_eq!(quotient(21., -6.), Some(-3.5));
        assert_eq!(quotient(1., 3.), None);
        assert_eq!(quotient(0., 0.), None);
        assert_eq!(quotient(f64::MAX, 0.5), None);
        let twice = 2. * f64::MIN_POSITIVE;
        assert_eq!(quotient(twice, 2.), Some(f64::MIN_POSITIVE));
        assert_eq!(twice.next_down() / 2., f64::MIN_POSITIVE);
        assert_eq!(quotient(twice.next_down(), 2.), None);
    }

    #[test]
    fn normalized_dyadics_reconstruct_the_integer_significands() {
        for odd in (1..=63).step_by(2) {
            for exponent in -10..=10 {
                let f = f64::from(odd) * 2.0_f64.powi(exponent);
                let coefficients = [-13. * f, 0., 49. * f];
                let lo = -5. * f;
                let hi = 7. * f;
                let d = divisor(&coefficients, lo, hi);
                assert_eq!(d, f);
                let (m, k) = parts(d);

                for x in [-13. * f, 49. * f, lo, hi] {
                    let (q, e) = parts(x / d);
                    assert_eq!((m * q, k + e), parts(x));
                }
            }
        }

        // This exactly divisible endpoint would become subnormal.
        assert_eq!(divisor(&[28., 140.], f64::MIN_POSITIVE * 7., 280.), 1.);
    }

    #[test]
    fn signs_are_consistent_and_idempotent() {
        for (row, lo, hi) in [
            ([-2., 3., 1.], -3., f64::INFINITY),
            ([2., -3., 1.], 0., 0.),
            ([2., 3., 1.], 2., f64::INFINITY),
            ([-2., -3., 1.], -2., -2.),
        ] {
            let reversed = row.map(|v| -v);
            assert_ne!(flip(&row, lo, hi), flip(&reversed, -hi, -lo));
        }
    }

    #[test]
    fn charge_unfinished_trials_and_keep_the_earliest_point() {
        use crate::Incumbent;
        use std::time::Duration;
        let result = |cost, ms| {
            let time = Duration::from_millis(ms);
            let mut r = MilpSolution::presolve(MilpStatus::NodeLimit, time);
            r.nodes = 2;
            r.iterations = 11;
            r.first_incumbent_time = Some(time);
            r.incumbent = Some(Incumbent {
                x: vec![cost],
                objective: cost,
                violation: 0.,
            });
            r
        };
        let mut r = result(9., 1);
        let mut bound = -12.;

        for (price, best) in [(7., 9.), (10., 10.)] {
            let mut trial = result(price, 2);
            trial.best_bound = Some(11.);
            assert!(!merge(&mut r, trial, -1., &mut bound));
            assert_eq!(r.incumbent.as_ref().unwrap().objective, best);
            assert_eq!(bound, -11.);
        }

        let mut solved = result(11., 3);
        solved.status = MilpStatus::Optimal;
        solved.best_bound = Some(11.);
        assert!(merge(&mut r, solved, -1., &mut bound));
        assert_eq!(r.first_incumbent_time, Some(Duration::from_millis(1)));
        assert_eq!((r.nodes, r.iterations), (8, 44));
    }

    #[test]
    fn unfinished_tree_can_report_a_bound_before_a_point() {
        use MilpStatus::{
            Interrupted, IterationLimit, NodeLimit, NumericalError, TimeLimit, UnboundedRelaxation,
        };
        use std::time::Duration;

        for sign in [1., -1.] {
            let partial = |status, cost| {
                let mut r = MilpSolution::presolve(status, Duration::ZERO);
                r.best_bound = Some(sign * cost);
                r.nodes = 2;
                r.iterations = 11;
                r
            };

            for status in [NodeLimit, TimeLimit, IterationLimit, Interrupted] {
                let mut r = MilpSolution::presolve(NodeLimit, Duration::ZERO);
                let mut bound = f64::NEG_INFINITY;

                assert!(!merge(&mut r, partial(status, 3.), sign, &mut bound));
                assert_eq!(bound, 3.);
                assert!(r.incumbent.is_none());
                assert_eq!((r.nodes, r.iterations), (2, 11));

                for rejected in [
                    partial(status, 2.),
                    partial(status, f64::INFINITY),
                    partial(status, f64::NAN),
                    partial(NumericalError, 4.),
                    partial(UnboundedRelaxation, 5.),
                ] {
                    assert!(!merge(&mut r, rejected, sign, &mut bound));
                    assert_eq!(bound, 3.);
                }
            }
        }
    }

    #[test]
    fn only_a_consistent_bound_survives_a_less_expensive_earlier_point() {
        use crate::Incumbent;
        use std::time::Duration;
        for sign in [1., -1.] {
            let at = |cost| {
                let mut r = MilpSolution::presolve(MilpStatus::NodeLimit, Duration::ZERO);
                r.incumbent = Some(Incumbent {
                    x: vec![cost],
                    objective: sign * cost,
                    violation: 0.,
                });
                r
            };
            let mut r = at(8.);
            let mut bound = 2.;

            for bad in [9., 11., f64::INFINITY, f64::NAN] {
                let mut step = at(10.);
                step.best_bound = Some(sign * bad);
                assert!(!merge(&mut r, step, sign, &mut bound));
                assert_eq!(bound, 2.);
            }

            let mut empty = MilpSolution::presolve(MilpStatus::NodeLimit, Duration::ZERO);
            empty.best_bound = Some(sign * 9.);
            assert!(!merge(&mut r, empty, sign, &mut bound));
            assert_eq!(bound, 2.);
            let mut failed = MilpSolution::presolve(MilpStatus::NumericalError, Duration::ZERO);
            failed.best_bound = Some(sign * 5.);
            assert!(!merge(&mut r, failed, sign, &mut bound));
            assert_eq!(bound, 2.);
            let mut step = at(10.);
            step.best_bound = Some(sign * 7.);
            assert!(!merge(&mut r, step, sign, &mut bound));
            assert_eq!(bound, 7.);
            assert_eq!(r.incumbent.as_ref().unwrap().objective, sign * 8.);
        }
    }

    #[test]
    fn units_preserve_every_exact_coefficient_and_skip_lossy_scaling() {
        let tiny = f64::from_bits(1);
        let p = Problem::minimize(
            vec![1., 2.],
            Csr::from_triplets(
                4,
                2,
                [
                    (0, 0, -0.5),
                    (0, 1, 1.5),
                    (1, 0, 10.),
                    (1, 1, 6.),
                    (2, 0, 4.),
                    (2, 1, -1.2),
                    (3, 0, 8.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![0., -16., f64::NEG_INFINITY, tiny],
                vec![2.5, 26., f64::INFINITY, 8.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 2], vec![2.; 2]).unwrap(),
        )
        .unwrap();
        let q = restore(&p, || false).unwrap();
        assert_eq!(q.constraints().values(), &[-1., 3., 5., 3., 1., -0.3, 8.]);
        assert_eq!(q.row_bounds().lower(), &[0., -8., f64::NEG_INFINITY, tiny]);
        assert_eq!(q.row_bounds().upper(), &[5., 13., f64::INFINITY, 8.]);
        assert!(restore(&p, || true).is_none());
        assert!(restore(&q, || false).is_none());
    }
}
