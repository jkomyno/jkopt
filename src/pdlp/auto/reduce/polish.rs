//! Correct rounding errors after equality substitution in the original LP.

use super::{Csr, Instant, Point, Problem, Settings};
use crate::{pdlp::kkt, scalar::Dot};

// Only interior coordinates can move. A zero at a bound therefore
// contributes nothing on any sweep. Keep interior zeros and preserve
// the original accumulation order of every remaining entry.
fn active_rows(p: &Problem, x: &[f64]) -> Option<Csr<f64>> {
    let vars = p.var_bounds();
    let mut offsets = Vec::with_capacity(p.num_rows() + 1);
    let mut indices = Vec::new();
    let mut values = Vec::new();

    offsets.push(0);

    for i in 0..p.num_rows() {
        let (cols, row) = p.constraints().row(i);

        for (&j, &v) in cols.iter().zip(row) {
            let k = j as usize;

            if x[k] != 0. || (vars.lower()[k] < 0. && vars.upper()[k] > 0.) {
                indices.push(j);
                values.push(v);
            }
        }
        offsets.push(u32::try_from(indices.len()).ok()?);
    }
    Csr::from_raw_parts(p.num_rows(), p.num_vars(), offsets, indices, values).ok()
}

// The ordinary check and a compensated sum can disagree after cancellation.
// Subtract the endpoint before combining the two parts of the sum, so a
// remainder smaller than one ulp of the endpoint can still drive a correction.
fn misses(p: &Problem, active: &Csr<f64>, i: usize, x: &[f64]) -> [f64; 2] {
    let (cols, values) = active.row(i);
    let mut dot = Dot::default();

    for (&j, &v) in cols.iter().zip(values) {
        dot.accumulate(v, x[j as usize]);
    }

    let rows = p.row_bounds();
    let (lo, hi) = (rows.lower()[i], rows.upper()[i]);
    let lower = (lo - dot.sum) - dot.error;
    let upper = (hi - dot.sum) - dot.error;
    let compensated = if lower > 0. {
        lower
    } else if upper < 0. {
        upper
    } else {
        0.
    };
    [dot.sum.clamp(lo, hi) - dot.sum, compensated]
}

fn loss([plain, compensated]: [f64; 2]) -> f64 {
    plain * plain + compensated * compensated
}

// Least-squares step along a single column. For signed row misses d,
// minimize sum (d - a * step)^2 on equalities and violated inequalities.
// The joint step gives ordinary and compensated sums equal weight.
fn corrections(p: &Problem, column: (&[u32], &[f64]), residual: &[[f64; 2]]) -> [f64; 3] {
    let rows = p.row_bounds();
    let mut plain = 0.;
    let mut compensated = 0.;
    let mut norm = 0.;

    for (&r, &a) in column.0.iter().zip(column.1) {
        let i = r as usize;

        if rows.lower()[i] == rows.upper()[i] || residual[i] != [0., 0.] {
            plain += a * residual[i][0];
            compensated += a * residual[i][1];
            norm += a * a;
        }
    }
    if norm == 0. || !norm.is_finite() {
        return [0.; 3];
    }

    [
        (plain + compensated) / (2. * norm),
        plain / norm,
        compensated / norm,
    ]
}

// Try both single-row and least-squares corrections. Recompute all incident
// rows in their original order, including currently satisfied inequalities.
fn best_move(
    p: &Problem,
    active: &Csr<f64>,
    columns: &Csr<f64>,
    x: &mut [f64],
    residual: &[[f64; 2]],
    i: usize,
    work: &mut usize,
) -> Option<(usize, f64)> {
    let vars = p.var_bounds();
    let (cols, values) = active.row(i);
    let mut best = None;
    let mut gain = 0.;

    for (&j, &v) in cols.iter().zip(values) {
        let j = j as usize;
        let old = x[j];
        let (lo, hi) = (vars.lower()[j], vars.upper()[j]);

        if old <= lo || old >= hi || v == 0. {
            continue;
        }

        // Even when every candidate rounds back to old, repeated scans
        // of a linking column must stay within the sweep budget.
        let column = columns.row(j);
        *work = work.saturating_sub(column.0.len());

        if *work == 0 {
            return best;
        }

        let [joint, plain, compensated] = corrections(p, column, residual);
        let candidates = [
            old + residual[i][0] / v,
            old + residual[i][1] / v,
            old + joint,
            old + plain,
            old + compensated,
        ];

        for (k, &next) in candidates.iter().enumerate() {
            if next == old
                || !next.is_finite()
                || next < lo
                || next > hi
                || candidates[..k].contains(&next)
            {
                continue;
            }
            x[j] = next;
            let mut improvement = 0.;

            for &r in column.0 {
                let r = r as usize;
                let width = p.constraints().row(r).0.len();

                if *work < width {
                    *work = 0;
                    x[j] = old;
                    return best;
                }

                *work -= width;
                improvement += loss(residual[r]) - loss(misses(p, active, r, x));
            }

            x[j] = old;

            if improvement > gain {
                best = Some((j, next));
                gain = improvement;
            }
        }
    }

    best
}

pub(super) fn polish(
    p: &Problem,
    point: &mut Point,
    opts: &Settings,
    start: Instant,
    iterations: &mut u64,
) {
    if opts.expired(start) || *iterations >= opts.iteration_limit {
        return;
    }

    let mut products = kkt::Products::default();
    let check = kkt::evaluate(p, &point.x, &point.y, &mut products);

    if !check.primal.is_finite() || check.primal <= check.dual.max(check.gap) {
        return;
    }

    let vars = p.var_bounds();
    let mut x = point.x.clone();

    for (j, v) in x.iter_mut().enumerate() {
        *v = v.clamp(vars.lower()[j], vars.upper()[j]);
    }

    let Some(active) = active_rows(p, &x) else {
        return;
    };
    let columns = active.transpose();
    let mut score = check.worst();
    let mut order = Vec::with_capacity(p.num_rows());
    let mut residual: Vec<_> = (0..p.num_rows())
        .map(|i| misses(p, &active, i, &x))
        .collect();

    let total = |rows: &[[f64; 2]]| rows.iter().copied().map(loss).sum::<f64>();
    let mut norm = total(&residual);

    for _ in 0..3 {
        if opts.expired(start) || *iterations >= opts.iteration_limit {
            break;
        }

        *iterations += 1;
        opts.report(*iterations);

        order.clear();
        order.extend((0..residual.len()).filter(|&i| loss(residual[i]) > 0.));
        order.sort_unstable_by(|&i, &j| loss(residual[j]).total_cmp(&loss(residual[i])));
        let mut changed = false;
        // Bound speculative row scans even for dense linking columns.
        let mut work = p.constraints().nnz().saturating_mul(64);

        for &i in &order {
            if opts.expired(start) {
                return;
            }

            if work == 0 {
                break;
            }

            if loss(residual[i]) == 0. {
                continue;
            }
            if let Some((j, next)) =
                best_move(p, &active, &columns, &mut x, &residual, i, &mut work)
            {
                changed = true;
                x[j] = next;

                for &r in columns.row(j).0 {
                    let r = r as usize;
                    residual[r] = misses(p, &active, r, &x);
                }
            }
        }
        if !changed {
            break;
        }

        let trial = kkt::evaluate(p, &x, &point.y, &mut products);
        let current = total(&residual);

        if trial.worst() < score && current < norm {
            norm = current;
            point.x.copy_from_slice(&x);
            score = trial.worst();
        }
        // LP dual feasibility is independent of x.
        if score <= check.dual {
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    #[test]
    fn cancellation_distinguishes_active_and_slack_bounds() {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(
                2,
                3,
                (0..2).flat_map(|i| [(i, 0, 1e16), (i, 1, 1.), (i, 2, -1e16)]),
            )
            .unwrap(),
            Bounds::new(vec![0., -2.], vec![0., 2.]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        assert_eq!(misses(&p, p.constraints(), 0, &[1.; 3]), [0., -1.]);
        assert_eq!(misses(&p, p.constraints(), 1, &[1.; 3]), [0., 0.]);
    }

    #[test]
    fn interior_zero_can_split_a_miss_between_coupled_rows() {
        // x = 1 and x - y = 0. With y at its lower bound only x may
        // move. A full step merely transfers the miss to the second row.
        let p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 0, 1.), (1, 1, -1.)]).unwrap(),
            Bounds::equal_to(vec![1., 0.]).unwrap(),
            Bounds::new(vec![-1., 0.], vec![2., 2.]).unwrap(),
        )
        .unwrap();
        let mut point = Point::zero(&p);
        let mut used = 0;
        polish(
            &p,
            &mut point,
            &Settings::default(),
            Instant::now(),
            &mut used,
        );
        assert_eq!(point.x, [0.5, 0.]);
    }

    #[test]
    fn corrects_the_uncoupled_variable_within_the_shared_budget() {
        let p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.)]).unwrap(),
            Bounds::new(vec![1., 0.5], vec![1., 0.5]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let mut point = Point::zero(&p);
        point.x = vec![0.5, 0.5 + 1e-12];
        let opts = Settings {
            iteration_limit: 2,
            ..Settings::default()
        };

        let mut used = 2;
        polish(&p, &mut point, &opts, Instant::now(), &mut used);
        assert!(point.x[1] > 0.5);
        used = 1;
        polish(&p, &mut point, &opts, Instant::now(), &mut used);
        assert_eq!(used, 2);
        assert_eq!(point.x, [0.5; 2]);
    }
}
