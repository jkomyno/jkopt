//! Fixed-point prices for nonnegative packing LPs with dominant columns.

use super::{Point, Problem};
use crate::Csr;

pub(super) fn candidate(p: &Problem) -> bool {
    let (m, n) = (p.num_rows(), p.num_vars());
    m > 0
        && n >= m
        && p.constraints().nnz() / n <= 8
        && p.row_bounds().lower().iter().all(|v| v.is_infinite())
        && p.row_bounds()
            .upper()
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
        && p.var_bounds().lower().iter().all(|&v| v == 0.)
        && p.var_bounds().upper().iter().all(|v| v.is_infinite())
}

// Normalize each row, then each column. Every column must consume one
// unit of its main resource and strictly less than one unit elsewhere.
struct Packing {
    scale: Vec<f64>,
    capacity: Vec<f64>,
    divisor: Vec<f64>,
    profit: Vec<f64>,
    owner: Vec<usize>,
    other: Csr<f64>,
}

impl Packing {
    fn new(p: &Problem) -> Option<Self> {
        let (m, n) = (p.num_rows(), p.num_vars());
        let a = p.constraints();
        let mut scale = Vec::with_capacity(m);
        let mut capacity = Vec::with_capacity(m);

        for (i, &b) in p.row_bounds().upper().iter().enumerate() {
            let row = a.row(i).1;

            if row.iter().any(|&v| v <= 0.) {
                return None;
            }
            let s = row.iter().copied().fold(0., f64::max);

            if !(b / s).is_finite() {
                return None;
            }
            scale.push(s);
            capacity.push(b / s);
        }

        let cols = a.transpose();

        let mut owner = vec![0; n];

        let mut divisor = vec![0.; n];

        let mut profit = vec![0.; n];
        let mut ptr = vec![0];
        let mut indices = Vec::with_capacity(a.nnz());
        let mut weights = Vec::with_capacity(a.nnz());

        for j in 0..n {
            let (rows, values) = cols.row(j);
            let mut sum = 0.;

            for (&i, &v) in rows.iter().zip(values) {
                let w = v / scale[i as usize];
                sum += w;

                if w > divisor[j] {
                    owner[j] = i as usize;
                    divisor[j] = w;
                }
            }
            if sum >= 2. * divisor[j] {
                return None;
            }
            profit[j] = -p.sense().sign() * p.objective()[j] / divisor[j];

            if !profit[j].is_finite() {
                return None;
            }
            for (&i, &v) in rows.iter().zip(values) {
                if i as usize != owner[j] {
                    indices.push(i);
                    weights.push(v / scale[i as usize] / divisor[j]);
                }
            }
            ptr.push(indices.len() as u32);
        }
        let other = Csr::from_raw_parts(n, m, ptr, indices, weights).ok()?;
        Some(Self {
            scale,
            capacity,
            divisor,
            profit,
            owner,
            other,
        })
    }

    // T_i(y) = max(0, max_{j owned by i} profit_j - other_j · y).
    // The largest off-diagonal row sum bounds its infinity-norm contraction.
    fn score(&self, j: usize, y: &[f64]) -> f64 {
        self.profit[j] - self.other.row_dot(j, y)
    }

    // The normalized price map reverses order, including under rounded
    // nonnegative dot products. Starting at zero, even iterates bound
    // every fixed point from below and odd iterates from above.
    // A strict loss at the lower endpoint excludes even a tie anywhere
    // in the fixed-point set. Quantities still inspect every column.
    fn screen(&self, low: &[f64]) -> Vec<usize> {
        (0..self.owner.len())
            .filter(|&j| self.score(j, low) >= low[self.owner[j]])
            .collect()
    }

    fn prices(&self, tick: &mut impl FnMut() -> Option<()>) -> Option<Vec<f64>> {
        let mut y = vec![0.; self.capacity.len()];
        let mut next = y.clone();

        for _ in 0..8 {
            tick()?;

            next.fill(0.);

            for (j, &i) in self.owner.iter().enumerate() {
                next[i] = f64::max(next[i], self.score(j, &y));
            }
            if next == y {
                return Some(y);
            }
            std::mem::swap(&mut y, &mut next);
        }

        tick()?;

        let active = self.screen(&y);

        let apply = |prices: &[f64], out: &mut [f64]| {
            out.fill(0.);

            for &j in &active {
                let i = self.owner[j];
                out[i] = out[i].max(self.score(j, prices));
            }
        };

        let mut history = None;
        let mut remaining = 96 - 9;

        while remaining > 0 {
            tick()?;

            remaining -= 1;
            apply(&y, &mut next);

            // Reserve extrapolation for slow contractions. Store one
            // residual pair and charge the independent trial evaluation.
            if remaining == 64 {
                history = Some((y.clone(), next.clone()));
            } else if let Some((old, image)) = history.take()
                && let Some(candidate) = extrapolate(&old, &image, &y, &next)
            {
                tick()?;

                remaining -= 1;
                let mut trial = image;
                apply(&candidate, &mut trial);

                if residual(&candidate, &trial) < residual(&y, &next) {
                    y = candidate;
                    next = trial;
                }
            }
            if relax(&mut y, &next) {
                return Some(y);
            }
        }
        None
    }

    // Equal shares among tied columns can overdraw another resource.
    // Keep the least demanding alternatives in each affected group.
    // This heuristic can miss feasible splits, so always verify the LP.
    fn prune(&self, tight: &mut Vec<usize>, qty: &[f64], count: &mut [f64]) -> bool {
        let deficit: Vec<_> = qty.iter().map(|v| (-v).max(0.)).collect();

        let mut penalty = vec![0.; self.owner.len()];

        let mut best = vec![f64::INFINITY; qty.len()];

        for &j in tight.iter() {
            penalty[j] = self.other.row_dot(j, &deficit);
            let i = self.owner[j];
            best[i] = best[i].min(penalty[j]);
        }
        let previous = tight.len();
        tight.retain(|&j| {
            let i = self.owner[j];

            if penalty[j] > best[i] {
                count[i] -= 1.;
                false
            } else {
                true
            }
        });

        tight.len() != previous
    }

    fn quantities(&self, y: &[f64], tick: &mut impl FnMut() -> Option<()>) -> Option<Vec<f64>> {
        let mut count = vec![0.; y.len()];
        let mut tight = Vec::new();

        for (j, &i) in self.owner.iter().enumerate() {
            let gap = self.profit[j] - self.other.row_dot(j, y) - y[i];

            if gap.abs() <= 1e-11 * (1. + y[i]) {
                count[i] += 1.;
                tight.push(j);
            }
        }
        if count.contains(&0.) {
            return None;
        }

        let mut qty = self.capacity.clone();
        let mut next = qty.clone();

        let mut x = vec![0.; self.owner.len()];
        // Each column of the cross-consumption operator sums to less
        // than one. For fixed shares this is a contraction in the 1-norm.
        // Scatter only the tight columns in their original order.
        // This preserves the per-row sum without a second matrix.

        for step in 0..96 {
            tick()?;

            next.fill(0.);

            for &j in &tight {
                let i = self.owner[j];
                let share = qty[i] / count[i];
                let (indices, weights) = self.other.row(j);

                for (&k, &w) in indices.iter().zip(weights) {
                    next[k as usize] += w * share;
                }
            }

            for (v, &b) in next.iter_mut().zip(&self.capacity) {
                *v = b - *v;
            }
            let settled = relax(&mut qty, &next);

            if qty.iter().any(|&v| v < 0.) {
                if step % 6 == 5 || settled {
                    if !self.prune(&mut tight, &qty, &mut count) && (settled || step >= 11) {
                        return None;
                    }
                }
            } else if settled {
                for j in tight {
                    let i = self.owner[j];
                    x[j] = qty[i] / count[i] / self.divisor[j];
                }
                return Some(x);
            }
        }
        None
    }
}

fn residual(y: &[f64], next: &[f64]) -> f64 {
    y.iter()
        .zip(next)
        .map(|(a, b)| (a - b).abs())
        .fold(0., f64::max)
}

// One Anderson step. Minimize the norm of the affine combination of
// two consecutive residuals. Reject ill-defined or infeasible trials.
fn extrapolate(old: &[f64], image: &[f64], y: &[f64], next: &[f64]) -> Option<Vec<f64>> {
    let (mut dot, mut norm) = (0., 0.);

    for i in 0..y.len() {
        let r = next[i] - y[i];
        let d = r - (image[i] - old[i]);
        dot += r * d;
        norm += d * d;
    }
    let alpha = dot / norm;

    if !alpha.is_finite() {
        return None;
    }

    let candidate: Vec<_> = next
        .iter()
        .zip(image)
        .map(|(&a, &b)| a + alpha * (b - a))
        .collect();

    candidate
        .iter()
        .all(|v| v.is_finite() && *v >= 0.)
        .then_some(candidate)
}

// Damp oscillations while retaining the same fixed point.
fn relax(current: &mut [f64], next: &[f64]) -> bool {
    let mut change = 0f64;

    for (v, &target) in current.iter_mut().zip(next) {
        change = change.max((*v - target).abs() / (1. + v.abs()));
        *v += 0.82 * (target - *v);
    }

    change < 1e-15
}

pub(super) fn solve(
    p: &Problem,
    iterations: &mut u64,
    limit: u64,
    expired: impl Fn() -> bool,
) -> Option<Point> {
    if expired() || !candidate(p) {
        return None;
    }
    let packing = Packing::new(p)?;
    let mut tick = || {
        if *iterations >= limit || expired() {
            return None;
        }

        *iterations += 1;
        Some(())
    };
    let mut y = packing.prices(&mut tick)?;
    let x = packing.quantities(&y, &mut tick)?;

    for (v, s) in y.iter_mut().zip(packing.scale) {
        *v = -*v / s;
    }

    Some(Point { x, y })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    #[test]
    fn slow_symmetric_price_iteration_accelerates_within_budget() {
        let p = Problem::maximize(
            vec![1.99; 2],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 0.99), (1, 0, 0.99), (1, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![1.99; 2]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let packing = Packing::new(&p).unwrap();
        let mut used = 0;
        let y = packing
            .prices(&mut || {
                used += 1;
                (used <= 40).then_some(())
            })
            .unwrap();
        assert!(y.iter().all(|v| (v - 1.).abs() < 1e-12));
        assert!(extrapolate(&[0.], &[1.], &[1.], &[2.]).is_none());
    }

    #[test]
    fn screen_keeps_ties_and_rejects_strict_losers() {
        let lp = Problem::maximize(
            vec![3., 1., 0.5, 8.],
            Csr::from_triplets(
                2,
                4,
                [(0, 0, 1.), (0, 1, 1.), (0, 2, 1.), (1, 0, 1.), (1, 3, 4.)],
            )
            .unwrap(),
            Bounds::at_most(vec![10., 2.]).unwrap(),
            Bounds::nonnegative(4),
        )
        .unwrap();
        let packing = Packing::new(&lp).unwrap();
        assert_eq!(packing.screen(&[1., 8.]), [0, 1, 3]);
        assert_eq!(packing.prices(&mut || Some(())).unwrap(), [1., 8.]);
    }
}
