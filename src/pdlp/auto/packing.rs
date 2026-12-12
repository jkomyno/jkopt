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
    groups: Csr<f64>,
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
        let groups =
            Csr::from_triplets(m, n, owner.iter().enumerate().map(|(j, &i)| (i, j, 1.))).ok()?;

        Some(Self {
            scale,
            capacity,
            divisor,
            profit,
            owner,
            groups,
            other,
        })
    }

    // T_i(y) = max(0, max_{j owned by i} profit_j - other_j · y).
    // The largest off-diagonal row sum bounds its infinity-norm contraction.
    fn prices(&self, tick: &mut impl FnMut() -> Option<()>) -> Option<Vec<f64>> {
        let mut y = vec![0.; self.capacity.len()];
        let mut next = y.clone();

        for _ in 0..96 {
            tick()?;

            for (i, value) in next.iter_mut().enumerate() {
                *value = self
                    .groups
                    .row(i)
                    .0
                    .iter()
                    .map(|&j| {
                        let j = j as usize;
                        self.profit[j] - self.other.row_dot(j, &y)
                    })
                    .fold(0., f64::max);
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
        let rows = self.other.transpose();

        for step in 0..96 {
            tick()?;

            for &j in &tight {
                let i = self.owner[j];
                x[j] = qty[i] / count[i];
            }

            for (i, v) in next.iter_mut().enumerate() {
                *v = self.capacity[i] - rows.row_dot(i, &x);
            }
            let settled = relax(&mut qty, &next);

            if qty.iter().any(|&v| v < 0.) {
                if step % 6 == 5 || settled {
                    if !self.prune(&mut tight, &qty, &mut count) && (settled || step >= 11) {
                        return None;
                    }

                    x.fill(0.);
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
