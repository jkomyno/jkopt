//! Upper bound on unit production with a minimum order. On each machine
//! positive batches occupy disjoint intervals. Mixing the required product
//! with another also consumes at least one changeover.

use super::Problem;

struct Batch {
    start: usize,
    active: usize,
    units: usize,
    time: f64,
    deadline: f64,
}

fn coefficient(p: &Problem, row: usize, j: usize) -> Option<f64> {
    let (cols, values) = p.constraints().row(row);
    cols.binary_search(&(j as u32)).ok().map(|k| values[k])
}

// A binary order column must imply one separation at zero and the
// opposite at one. Only the active side of each implication is needed.
fn precedes(p: &Problem, i: usize, order: usize, a: &Batch, b: &Batch, one: bool) -> Option<f64> {
    let value = |j| coefficient(p, i, j);
    let setup = -value(a.active)?;
    let rhs = if one { value(order)? } else { 0. };

    (p.constraints().row(i).0.len() == 5
        && p.row_bounds().lower()[i] >= rhs
        && value(a.start)? == -1.
        && value(b.start)? == 1.
        && value(a.units)? == -a.time
        && setup >= 0.)
        .then_some(setup)
}

fn capacity(
    machine: &[usize],
    batches: &[Batch],
    gap: &[Vec<f64>],
    required: &[bool],
) -> Option<Vec<usize>> {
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
                let separation = gap[i][j];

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
            ((horizon - time).next_up() - setup).next_up().max(0.)
        };
        output.push(quantity + (free / other).next_up().floor() as usize);
    }
    Some(output)
}

pub(in crate::pdlp::milp) fn bound(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<f64> {
    if p.offset() != 0. || p.num_vars() > 2048 || ids.len() < 5 || p.num_rows() > 4096 || stop() {
        return None;
    }

    let vars = p.var_bounds();

    let mut integer = vec![false; p.num_vars()];

    for &j in ids {
        integer[j] = true;
    }

    let switch = |j: usize| integer[j] && vars.lower()[j] == 0. && vars.upper()[j] == 1.;
    let mut products = Vec::new();

    for (j, &c) in p.objective().iter().enumerate() {
        if c != 0. {
            if c * p.sense().sign() != -1. || !integer[j] || vars.lower()[j] != 0. {
                return None;
            }
            products.push(j);
        }
    }
    if !(2..=64).contains(&products.len()) {
        return None;
    }

    let matrix = p.constraints();
    let mut batches = Vec::new();
    let mut demand = None;

    for i in 0..p.num_rows() {
        let (cols, values) = matrix.row(i);
        let lower = p.row_bounds().lower()[i];
        let entries = || cols.iter().zip(values).map(|(&j, &v)| (j as usize, v));

        if (0. < lower && lower <= 256.)
            && entries().all(|(j, v)| v == 1. && p.objective()[j] != 0.)
        {
            demand = Some((cols, lower.ceil() as usize));
        }
        if cols.len() != 3 || lower.is_finite() || p.row_bounds().upper()[i] != 0. {
            continue;
        }

        // start + duration * quantity <= deadline * active
        if let Some((units, time)) = entries().find(|&(j, v)| p.objective()[j] != 0. && v > 0.)
            && let Some((active, neg)) = entries().find(|&(j, v)| switch(j) && v < 0.)
            && let Some((start, _)) =
                entries().find(|&(j, v)| !integer[j] && vars.lower()[j] >= 0. && v == 1.)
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
    let n = products.len();
    batches.sort_unstable_by_key(|b| b.units);

    if batches.iter().map(|b| b.units).ne(products) {
        return None;
    }

    let mut required = vec![false; p.num_vars()];

    for &j in cols {
        required[j as usize] = true;
    }

    let transpose = matrix.transpose();

    let mut gap = vec![vec![f64::INFINITY; n]; n];

    for &order in ids {
        let (rows, _) = transpose.row(order);

        if !switch(order) || rows.len() != 2 {
            continue;
        }
        let [r, s] = [rows[0] as usize, rows[1] as usize];
        let (zero, one) = if p.row_bounds().lower()[r] >= 0. {
            (r, s)
        } else {
            (s, r)
        };

        let find = |v| {
            batches
                .iter()
                .position(|b| coefficient(p, zero, b.start) == Some(v))
        };

        if let (Some(i), Some(j)) = (find(-1.), find(1.))
            && let Some(left) = precedes(p, zero, order, &batches[i], &batches[j], false)
            && let Some(right) = precedes(p, one, order, &batches[j], &batches[i], true)
        {
            gap[i][j] = left.min(right);
            gap[j][i] = gap[i][j];
        }
    }

    // A partition into cliques suffices. Ignoring any cross-machine
    // restrictions gives an upper bound on the number of units.
    let mut used = vec![false; n];

    let mut best = vec![None; need + 1];
    best[0] = Some(0);

    for i in 0..n {
        if used[i] {
            continue;
        }

        if stop() {
            return None;
        }

        let machine: Vec<_> = (i..n)
            .filter(|&j| !used[j] && (j == i || gap[i][j].is_finite()))
            .collect();

        for &j in &machine {
            used[j] = true;
        }

        let mut next = vec![None; need + 1];

        for (quantity, total) in capacity(&machine, &batches, &gap, &required)?
            .into_iter()
            .enumerate()
        {
            for (filled, &score) in best.iter().enumerate() {
                if let Some(score) = score {
                    let k = (filled + quantity).min(need);
                    next[k] = next[k].max(Some(score + total));
                }
            }
        }
        best = next;
    }

    Some(-(best[need]? as f64))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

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
                    assert_eq!(bound(&p, &ids, || false), Some(-(best as f64)));
                }
            }
        }

        let p = model(10., 2., 1., -49.);
        assert_eq!(bound(&p, &ids, || false), Some(-8.));
        assert!(bound(&p, &ids, || true).is_none());
        assert!(bound(&p, &ids[..4], || false).is_none());
    }
}
