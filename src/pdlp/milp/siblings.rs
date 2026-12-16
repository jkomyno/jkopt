//! Two relaxation lanes that share one constraint matrix.
//!
//! A diagonally preconditioned PDHG on the linear relaxation advances both
//! lanes in lockstep, each inside its own variable box. One row pass forms
//! `A x̄` for both lanes and scatters the new `Aᵀy`, so the matrix is never
//! transposed or copied. Results are approximate primal hints, not proofs.

use crate::{Bounds, Problem};

/// Runs at most `limit` sweeps from `seed`, projected into each box.
///
/// Steps are the reciprocal absolute column and row sums, the duals start at
/// zero, and `stop` is polled before every sweep. Returns the sweeps done and
/// the last iterate of each lane in original units, or `None` once an iterate
/// or the seed is not finite. A stopped run still returns its iterates.
///
/// # Panics
///
/// Panics if `seed` or a box does not have one entry per variable.
pub(super) fn trial(
    p: &Problem,
    boxes: [&Bounds; 2],
    seed: &[f64],
    limit: u64,
    stop: impl Fn() -> bool,
) -> (u64, Option<[Vec<f64>; 2]>) {
    let (n, a, c) = (p.num_vars(), p.constraints(), p.objective());
    let (lo, hi) = (boxes.map(Bounds::lower), boxes.map(Bounds::upper));
    let (rlo, rhi) = (p.row_bounds().lower(), p.row_bounds().upper());
    let sign = p.sense().sign();

    assert!(
        seed.len() == n && boxes.iter().all(|b| b.len() == n),
        "one entry per variable"
    );
    debug_assert!(p.quadratic().is_none() && p.cones().is_empty());

    if !seed.iter().all(|v| v.is_finite()) {
        return (0, None);
    }

    let mut tau = vec![0.0; n];
    let mut sigma = Vec::with_capacity(a.nrows());

    for i in 0..a.nrows() {
        let (js, vs) = a.row(i);

        for (&j, v) in js.iter().zip(vs) {
            tau[j as usize] += v.abs();
        }

        sigma.push(step(vs.iter().map(|v| v.abs()).sum()));
    }

    for t in &mut tau {
        *t = step(*t);
    }

    let mut x: Vec<[f64; 2]> = (0..n)
        .map(|j| [0, 1].map(|k| seed[j].clamp(lo[k][j], hi[k][j])))
        .collect();
    let mut bar = x.clone();

    let mut aty = vec![[0.0; 2]; n];

    let mut y = vec![[0.0; 2]; a.nrows()];
    let mut sweeps = 0;

    while sweeps < limit && !stop() {
        let mut finite = true;

        for (j, ((xj, bj), gj)) in x.iter_mut().zip(&mut bar).zip(&aty).enumerate() {
            let new =
                [0, 1].map(|k| (xj[k] - tau[j] * (sign * c[j] + gj[k])).clamp(lo[k][j], hi[k][j]));

            *bj = [0, 1].map(|k| 2.0 * new[k] - xj[k]);
            *xj = new;
            finite &= new.iter().all(|v| v.is_finite());
        }
        aty.fill([0.0; 2]);

        for (i, yi) in y.iter_mut().enumerate() {
            let (js, vs) = a.row(i);
            let mut ax = [0.0; 2];

            for (&j, &v) in js.iter().zip(vs) {
                let b = bar[j as usize];
                ax = [ax[0] + v * b[0], ax[1] + v * b[1]];
            }

            // Moreau: the dual keeps the part of y/σ + A x̄ outside the row range.
            *yi = [0, 1].map(|k| {
                let z = yi[k] / sigma[i] + ax[k];
                sigma[i] * (z - z.clamp(rlo[i], rhi[i]))
            });

            finite &= yi.iter().all(|v| v.is_finite());

            for (&j, &v) in js.iter().zip(vs) {
                let g = &mut aty[j as usize];
                *g = [g[0] + v * yi[0], g[1] + v * yi[1]];
            }
        }

        sweeps += 1;

        if !finite {
            return (sweeps, None);
        }
    }

    let lane = |k: usize| x.iter().map(|xj| xj[k]).collect::<Vec<_>>();

    (sweeps, Some([lane(0), lane(1)]))
}

/// The diagonal step for an absolute row or column sum; empty lines take 1.
fn step(abs_sum: f64) -> f64 {
    if abs_sum > 0.0 { abs_sum.recip() } else { 1.0 }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;
    use std::cell::Cell;

    fn near(x: &[f64], target: [f64; 2]) -> bool {
        x.iter().zip(target).all(|(a, b)| (a - b).abs() < 1e-3)
    }

    fn boxed(lower: [f64; 2], upper: [f64; 2]) -> Bounds {
        Bounds::new(lower.to_vec(), upper.to_vec()).unwrap()
    }

    #[test]
    fn lanes_reach_their_own_maximum() {
        // maximize 2x + y  subject to  x + y <= 1.5
        let a = Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap();
        let rows = Bounds::at_most(vec![1.5]).unwrap();
        let p = Problem::maximize(vec![2., 1.], a, rows, Bounds::free(2)).unwrap();
        let (open, pinned) = (boxed([0.; 2], [1.; 2]), boxed([0.; 2], [0., 1.]));
        let (sweeps, lanes) = trial(&p, [&open, &pinned], &[0.5, 0.5], 20_000, || false);
        let [first, second] = lanes.unwrap();

        assert_eq!(sweeps, 20_000);
        assert!(near(&first, [1., 0.5]), "{first:?}");
        assert!(near(&second, [0., 1.]), "{second:?}");
    }

    #[test]
    fn signed_ranged_row_binds_on_either_side() {
        // minimize x + y  subject to  1 <= 2x - y <= 2
        let a = Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, -1.)]).unwrap();
        let rows = Bounds::new(vec![1.], vec![2.]).unwrap();
        let p = Problem::minimize(vec![1., 1.], a, rows, Bounds::free(2)).unwrap();
        let (low, wide) = (boxed([0.; 2], [5.; 2]), boxed([0., -5.], [5.; 2]));
        let (_, lanes) = trial(&p, [&low, &wide], &[3., 3.], 20_000, || false);
        let [first, second] = lanes.unwrap();

        assert!(near(&first, [0.5, 0.]), "{first:?}");
        assert!(near(&second, [0., -2.]), "{second:?}");
    }

    #[test]
    fn stop_limit_and_finite_guards_end_the_run() {
        let a = Csr::from_triplets(0, 1, []).unwrap();
        let p = Problem::minimize(vec![1.], a, Bounds::free(0), Bounds::free(1)).unwrap();
        let unit = Bounds::new(vec![0.], vec![1.]).unwrap();
        let polls = Cell::new(0);
        let (sweeps, lanes) = trial(&p, [&unit, &unit], &[4.], 100, || {
            polls.set(polls.get() + 1);
            polls.get() > 3
        });

        assert_eq!((sweeps, polls.get()), (3, 4));
        assert!(lanes.is_some());
        let stopped = trial(&p, [&unit, &unit], &[4.], 100, || true);

        assert_eq!(stopped, (0, Some([vec![1.], vec![1.]])));
        assert_eq!(trial(&p, [&unit, &unit], &[4.], 7, || false).0, 7);
        assert_eq!(
            trial(&p, [&unit, &unit], &[f64::NAN], 7, || false),
            (0, None)
        );
    }
}
