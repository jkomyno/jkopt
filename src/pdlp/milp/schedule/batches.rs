//! Upper bound on unit production with a minimum order. On each machine
//! positive batches occupy disjoint intervals. Mixing the required product
//! with another also consumes at least one changeover. Trace back the
//! relaxed quantities and validate a full schedule in the original rows.

use super::{Incumbent, Problem, candidate};
use crate::pdlp::rounding::quotient;

mod profile;

use profile::{Pair, Profile};

// Only integer columns with exactly two occurrences can serve as
// order switches here. Record their rows in the existing matrix scan.
#[derive(Clone, Copy)]
enum Column {
    Continuous,
    Empty,
    One(u16),
    Two(u16, u16),
    Shared,
}

impl Column {
    fn record(&mut self, row: u16) {
        *self = match *self {
            Self::Continuous => return,
            Self::Empty => Self::One(row),
            Self::One(i) => Self::Two(i, row),
            _ => Self::Shared,
        };
    }

    fn integer(self) -> bool {
        !matches!(self, Self::Continuous)
    }
}

struct Batch {
    start: usize,
    active: usize,
    units: usize,
    time: f64,
    deadline: f64,
}

// Normalize the active side of a precedence row. The same order
// switch can appear in either orientation after rescaling.
fn minimum(p: &Problem, row: usize) -> (f64, f64) {
    let lower = p.row_bounds().lower()[row];

    if lower.is_finite() {
        (lower, 1.)
    } else {
        (-p.row_bounds().upper()[row], -1.)
    }
}

fn coefficient(p: &Problem, row: usize, j: usize) -> Option<f64> {
    let (cols, values) = p.constraints().row(row);
    cols.binary_search(&(j as u32))
        .ok()
        .map(|k| minimum(p, row).1 * values[k])
}

// A binary order column must imply one separation at zero and the
// opposite at one. Only the active side of each implication is needed.
fn precedes(p: &Problem, i: usize, order: usize, a: &Batch, b: &Batch, one: bool) -> Option<f64> {
    let value = |j| coefficient(p, i, j);
    let scale = value(b.start)?;

    if scale <= 0. || value(a.start)? != -scale {
        return None;
    }
    // A lower bound on both occupied time and changeover suffices.
    let setup = quotient(-value(a.active)?, scale).0;
    let rhs = if one { value(order)? } else { 0. };

    (p.constraints().row(i).0.len() == 5
        && minimum(p, i).0 >= rhs
        && quotient(-value(a.units)?, scale).0 >= a.time
        && setup >= 0.)
        .then_some(setup)
}

fn capacity(
    machine: &[usize],
    batches: &[Batch],
    gap: &[f64],
    required: &[bool],
    quota: &[f64],
    jobs: [Option<usize>; 2],
) -> Option<(Vec<usize>, Option<Pair>)> {
    let mut horizon = 0_f64;
    let mut slow = f64::INFINITY;
    let mut other = f64::INFINITY;
    let mut setup = f64::INFINITY;

    for &i in machine {
        let job = &batches[i];
        horizon = horizon.max(job.deadline);

        if required[job.units] {
            slow = slow.min(job.time);
        } else {
            other = other.min(job.time);
        }
        for &j in machine {
            if i != j {
                let separation = gap[i * batches.len() + j];

                if !separation.is_finite() {
                    return None;
                }
                if required[job.units] != required[batches[j].units] {
                    setup = setup.min(separation);
                }
            }
        }
    }

    // Round capacity up and occupied time down. Any extra slack here
    // weakens the bound but cannot remove a feasible production count.
    let count = (horizon / slow).next_up().floor() as usize;

    if count > 256 || (horizon / other).next_up() > 1e6 {
        return None;
    }
    let mut output = Vec::with_capacity(count + 1);

    for quantity in 0..=count {
        let free = if quantity == 0 {
            horizon
        } else {
            let time = (quantity as f64 * slow).next_down();
            ((horizon - time).next_up() - setup)
                .next_up()
                .clamp(0., horizon)
        };
        output.push(quantity + (free / other).next_up().floor() as usize);
    }
    // If the fastest pair can attain the relaxed rates and setup,
    // a finer production table cannot improve the bound.
    let limits = [count, output[0]];
    let enough = jobs
        .into_iter()
        .zip(limits)
        .all(|(j, cap)| j.is_none_or(|i| quota[batches[i].units] >= cap as f64));

    let cheap = match jobs {
        [Some(i), Some(j)] => gap[i * batches.len() + j].min(gap[j * batches.len() + i]) == setup,
        _ => true,
    };

    if (enough && cheap) || limits[1] > 256 {
        return Some((output, None));
    }
    let mut profiles = Pair(Profile::new(count), Profile::new(limits[1]));

    for &i in machine {
        let job = &batches[i];
        let curve = if required[job.units] {
            &mut profiles.0
        } else {
            &mut profiles.1
        };

        let change = machine
            .iter()
            .filter(|&&j| i != j)
            .map(|&j| gap[i * batches.len() + j])
            .reduce(f64::min)
            .unwrap_or(0.);
        curve.add(i, job, quota[job.units], change);
    }

    profiles.tighten(horizon, &mut output);
    Some((output, Some(profiles)))
}

// Quantities for a maximizing path through the demand table. The
// previous and ordered counts are at most 256. At most a million
// ordinary units fit in one machine.
#[derive(Clone, Copy, Default)]
struct Step {
    previous: u16,
    ordered: u16,
    ordinary: u32,
}

struct Plan {
    jobs: [Option<usize>; 2],
    trace: Vec<Step>,
    profiles: Option<Pair>,
}

// The relaxation drops shared quotas and uses optimistic setups.
// Check every original row before returning a schedule.
fn lift(
    p: &Problem,
    ids: &[usize],
    batches: &[Batch],
    gap: &[f64],
    orders: &[(usize, usize, usize)],
    plans: &[Plan],
    mut filled: usize,
) -> Option<Incumbent> {
    let mut x = vec![0.; p.num_vars()];
    let mut runs = Vec::with_capacity(batches.len());

    for plan in plans.iter().rev() {
        let step = plan.trace[filled];
        filled = usize::from(step.previous);
        runs.clear();

        if let Some(profiles) = &plan.profiles {
            profiles.schedule(usize::from(step.ordered), step.ordinary as usize, &mut runs)?;
        } else {
            for (index, count) in plan
                .jobs
                .into_iter()
                .zip([u32::from(step.ordered), step.ordinary])
            {
                if count > 0 {
                    runs.push((index?, count));
                }
            }
            if let &[(i, _), (j, _)] = runs.as_slice()
                && gap[j * batches.len() + i] < gap[i * batches.len() + j]
            {
                runs.swap(0, 1);
            }
        }

        let mut last: Option<usize> = None;
        let mut time = 0.;

        for &(i, count) in &runs {
            let job = &batches[i];

            if let Some(before) = last {
                time += gap[before * batches.len() + i];
            }
            x[job.start] = time;
            x[job.active] = 1.;
            x[job.units] = f64::from(count);
            time += f64::from(count) * job.time;
            last = Some(i);
        }
    }

    // An unused batch has zero start and processing time. It can
    // precede every active batch, including one starting at zero.
    for &(order, i, j) in orders {
        let key = |i: usize| (x[batches[i].active], x[batches[i].start]);
        x[order] = f64::from(key(i) > key(j));
    }

    candidate(p, x, ids, 0.)
}

pub(in crate::pdlp::milp) fn evaluate(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<(f64, Option<Incumbent>)> {
    if p.offset() != 0. || p.num_vars() > 2048 || ids.len() < 5 || p.num_rows() > 4096 || stop() {
        return None;
    }

    let vars = p.var_bounds();

    let products = || {
        p.objective()
            .iter()
            .enumerate()
            .filter_map(|(j, &c)| (c != 0.).then_some(j))
    };

    let mut n = 0;

    for j in products() {
        n += 1;

        if p.objective()[j] * p.sense().sign() != -1. || vars.lower()[j] != 0. || n > 64 {
            return None;
        }
    }
    if n < 2 {
        return None;
    }

    let mut columns = vec![Column::Continuous; p.num_vars()];

    for &j in ids {
        columns[j] = Column::Empty;
    }

    if products().any(|j| !columns[j].integer()) {
        return None;
    }

    let binary = |j: usize| vars.lower()[j] == 0. && vars.upper()[j] == 1.;
    let matrix = p.constraints();
    let mut batches = Vec::with_capacity(n);
    let mut demand = None;
    let mut quota = vars.upper().to_vec();

    for i in 0..p.num_rows() {
        let (cols, values) = matrix.row(i);

        for &j in cols {
            columns[j as usize].record(i as u16);
        }

        let lower = p.row_bounds().lower()[i];
        let entries = || cols.iter().zip(values).map(|(&j, &v)| (j as usize, v));

        let upper = p.row_bounds().upper()[i];

        if entries().all(|(j, v)| v == 1. && p.objective()[j] != 0.) {
            if 0. < lower && lower <= 256. {
                demand = Some((cols, lower.ceil() as usize));
            }

            if upper.is_finite() {
                for (j, _) in entries() {
                    quota[j] = quota[j].min(upper);
                }
            }
        }

        if cols.len() != 3 || lower.is_finite() || p.row_bounds().upper()[i] != 0. {
            continue;
        }

        // start + duration * quantity <= deadline * active
        if let Some((units, time)) = entries().find(|&(j, v)| p.objective()[j] != 0. && v > 0.)
            && let Some((active, neg)) =
                entries().find(|&(j, v)| columns[j].integer() && binary(j) && v < 0.)
            && let Some((start, _)) =
                entries().find(|&(j, v)| !columns[j].integer() && vars.lower()[j] >= 0. && v == 1.)
        {
            batches.push(Batch {
                start,
                active,
                units,
                time,
                deadline: -neg,
            });
        }
    }

    let (cols, need) = demand?;
    batches.sort_unstable_by_key(|b| b.units);

    if batches.iter().map(|b| b.units).ne(products()) {
        return None;
    }

    let mut required = vec![false; p.num_vars()];

    for &j in cols {
        required[j as usize] = true;
    }

    let mut gap = vec![f64::INFINITY; n * n];
    let pairs = ids
        .iter()
        .filter(|&&j| binary(j) && matches!(columns[j], Column::Two(..)))
        .count();
    let mut orders = Vec::with_capacity(pairs);

    for &order in ids {
        let Column::Two(a, b) = columns[order] else {
            continue;
        };

        if !binary(order) {
            continue;
        }

        let (r, s) = (usize::from(a), usize::from(b));
        let (zero, one) = if minimum(p, r).0 >= 0. {
            (r, s)
        } else {
            (s, r)
        };

        let find = |v| {
            batches
                .iter()
                .position(|b| coefficient(p, zero, b.start).is_some_and(|x| x.signum() == v))
        };

        if let (Some(i), Some(j)) = (find(-1.), find(1.))
            && let Some(left) = precedes(p, zero, order, &batches[i], &batches[j], false)
            && let Some(right) = precedes(p, one, order, &batches[j], &batches[i], true)
        {
            gap[i * batches.len() + j] = left;
            gap[j * batches.len() + i] = right;
            orders.push((order, i, j));
        }
    }

    // A partition into cliques suffices. Ignoring any cross-machine
    // restrictions gives an upper bound on the number of units.
    drop(columns);

    let mut machine = Vec::with_capacity(n);
    let mut used = [false; 64];

    let mut next = vec![None; need + 1];

    let mut plans = Vec::new();

    let mut best = vec![None; need + 1];
    best[0] = Some(0);

    for i in 0..n {
        if used[i] {
            continue;
        }

        if stop() {
            return None;
        }

        machine.clear();
        machine.extend(
            (i..n).filter(|&j| !used[j] && (j == i || gap[i * batches.len() + j].is_finite())),
        );

        for &j in &machine {
            used[j] = true;
        }

        let jobs = [true, false].map(|ordered| {
            machine
                .iter()
                .copied()
                .filter(|&j| required[batches[j].units] == ordered)
                .min_by(|&a, &b| {
                    let (a, b) = (&batches[a], &batches[b]);
                    a.time
                        .total_cmp(&b.time)
                        .then_with(|| quota[b.units].total_cmp(&quota[a.units]))
                })
        });

        let mut trace = vec![Step::default(); need + 1];

        next.fill(None);

        let (totals, profiles) = capacity(&machine, &batches, &gap, &required, &quota, jobs)?;

        for (quantity, total) in totals.into_iter().enumerate() {
            for (filled, &score) in best.iter().enumerate() {
                if let Some(score) = score {
                    let k = (filled + quantity).min(need);

                    if next[k].is_none_or(|old| score + total > old) {
                        next[k] = Some(score + total);
                        trace[k] = Step {
                            previous: filled as u16,
                            ordered: quantity as u16,
                            ordinary: (total - quantity) as u32,
                        };
                    }
                }
            }
        }

        plans.push(Plan {
            jobs,
            trace,
            profiles,
        });
        std::mem::swap(&mut best, &mut next);
    }

    let bound = -(best[need]? as f64);
    let point = lift(p, ids, &batches, &gap, &orders, &plans, need);
    Some((bound, point))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn bound(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<f64> {
        evaluate(p, ids, stop).map(|r| r.0)
    }

    fn model(deadline: f64, setup: f64, demand: f64, reverse: f64) -> Problem {
        // Two batches with lengths 2 and 3. The last three integer
        // variables activate the batches and choose their order.
        Problem::maximize(
            vec![1., 1., 0., 0., 0., 0., 0.],
            Csr::from_triplets(
                5,
                7,
                [
                    (0, 0, 2.),
                    (0, 2, -deadline),
                    (0, 5, 1.),
                    (1, 1, 3.),
                    (1, 3, -deadline),
                    (1, 6, 1.),
                    (2, 0, -2.),
                    (2, 2, -setup),
                    (2, 4, 50.),
                    (2, 5, -1.),
                    (2, 6, 1.),
                    (3, 1, -3.),
                    (3, 3, -setup),
                    (3, 4, reverse),
                    (3, 5, 1.),
                    (3, 6, -1.),
                    (4, 1, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 0., -50., demand],
                vec![0., 0., f64::INFINITY, f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(vec![0.; 7], vec![20., 20., 1., 1., 1., 50., 50.]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn unachievable_relaxation_never_supplies_a_schedule() {
        let ids = [0, 1, 2, 3, 4];
        let mut p = model(14., 1., 1., -50.);
        let mut upper = p.var_bounds().upper().to_vec();
        upper[5..].fill(0.);
        let vars = Bounds::new(p.var_bounds().lower().to_vec(), upper).unwrap();
        p.set_var_bounds(vars).unwrap();
        let (bound, point) = evaluate(&p, &ids, || false).unwrap();
        assert_eq!(bound, -6.);
        assert!(point.is_none());
    }

    #[test]
    fn either_precedence_row_can_use_an_upper_bound() {
        let ids = [0, 1, 2, 3, 4];

        for reverse in [-50., -49.] {
            let p = model(10., 2., 1., reverse);

            for mask in 0..4 {
                let mut a = p.constraints().clone();
                let mut lo = p.row_bounds().lower().to_vec();
                let mut hi = p.row_bounds().upper().to_vec();

                for i in [2, 3] {
                    let scale = if i == 2 { 4. } else { 0.75 };
                    let flipped = mask & (1 << (i - 2)) != 0;

                    for v in a.row_mut(i).1 {
                        *v *= if flipped { -scale } else { scale };
                    }
                    lo[i] *= scale;
                    hi[i] *= scale;

                    if flipped {
                        (lo[i], hi[i]) = (-hi[i], -lo[i]);
                    }
                }

                let q = p.with_linear_rows(a, Bounds::new(lo, hi).unwrap()).unwrap();
                let (bound, point) = evaluate(&q, &ids, || false).unwrap();

                if reverse == -50. {
                    assert_eq!(bound, -3.);
                    assert_eq!(point.unwrap().objective, 3.);
                } else {
                    assert_eq!(bound, -8.);
                    assert!(point.is_none());
                }
            }
        }
    }

    #[test]
    fn production_bound_agrees_with_enumeration() {
        let ids = [0, 1, 2, 3, 4];

        for horizon in 6i32..=20 {
            for setup in 1..=4 {
                for demand in 1..=2 {
                    let p = model(horizon as f64, setup as f64, demand as f64, -50.);
                    let best = (demand..=horizon / 3)
                        .map(|q| q + (horizon - 3 * q - setup).max(0) / 2)
                        .max()
                        .unwrap();

                    let (bound, point) = evaluate(&p, &ids, || false).unwrap();
                    assert_eq!(bound, -(best as f64));
                    assert_eq!(point.unwrap().objective, best as f64);
                }
            }
        }

        let p = model(10., 2., 1., -49.);
        assert_eq!(bound(&p, &ids, || false), Some(-8.));
        assert!(bound(&p, &ids, || true).is_none());
        assert!(bound(&p, &ids[..4], || false).is_none());
    }
}
