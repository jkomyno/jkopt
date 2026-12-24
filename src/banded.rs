//! Solve a sparse saddle system without squaring its condition number.
//! A trial only. The caller verifies the candidate on the original model.

use crate::Csr;

const MAX_WIDTH: usize = 16;
const MAX_ENTRIES: usize = 8_000_000;

// Breadth-first numbering keeps local interactions close even when the
// input lists all variables first, or shuffles the constraint rows.
fn ordering(a: &Csr<f64>) -> Option<(Vec<usize>, usize)> {
    let n = a.nrows();
    let mut order = Vec::with_capacity(n);

    let mut position = vec![usize::MAX; n];
    let mut width = 0;
    let mut head = 0;

    for seed in 0..n {
        if position[seed] != usize::MAX {
            continue;
        }
        position[seed] = head;
        order.push(seed);

        while head < order.len() {
            for &j in a.row(order[head]).0 {
                let p = &mut position[j as usize];

                if *p == usize::MAX {
                    *p = order.len();
                    order.push(j as usize);
                }
                width = width.max(head.abs_diff(*p));

                if width > MAX_WIDTH {
                    return None;
                }
            }
            head += 1;
        }
    }

    Some((position, width))
}

struct Factor {
    width: usize,
    data: Vec<f64>,
    pivots: Vec<usize>,
}

impl Factor {
    fn new(
        a: &Csr<f64>,
        position: &[usize],
        width: usize,
        skip: usize,
        stop: &impl Fn() -> bool,
    ) -> Option<(Self, Vec<f64>, Vec<f64>)> {
        let n = a.nrows();
        // Pivoting can double the upper bandwidth. Store multipliers below
        // the diagonal in elimination order, with the corresponding row swaps.
        let stride = 3 * width + 1;
        let len = n.checked_mul(stride)?;

        if len > MAX_ENTRIES {
            return None;
        }
        let mut data = vec![0.; len];

        let mut rows = vec![0.; n];

        let mut cols = vec![0_f64; n];

        for (i, &r) in position.iter().enumerate() {
            let (js, vs) = a.row(i);
            let first = if i < skip {
                js.partition_point(|&j| (j as usize) < skip)
            } else {
                0
            };

            let norm = vs[first..].iter().fold(0_f64, |m, v| m.max(v.abs()));

            if !norm.is_normal() {
                return None;
            }
            rows[i] = norm.recip();

            for (&j, &v) in js.iter().zip(vs).skip(first) {
                let j = j as usize;
                let value = v * rows[i];
                cols[j] = cols[j].max(value.abs());
                data[r * stride + position[j] + width - r] = value;
            }
        }

        for v in &mut cols {
            if !v.is_normal() {
                return None;
            }

            *v = v.recip();
        }
        for (i, &r) in position.iter().enumerate() {
            for &j in a.row(i).0 {
                let j = j as usize;
                data[r * stride + position[j] + width - r] *= cols[j];
            }
        }

        let mut pivots = Vec::with_capacity(n);
        let ix = |i: usize, j: usize| i * stride + j + width - i;

        for k in 0..n {
            if k % 1024 == 0 && stop() {
                return None;
            }
            let end = (k + width + 1).min(n);
            let right = (k + 2 * width + 1).min(n);
            let mut pivot = k;

            for i in k + 1..end {
                if data[ix(i, k)].abs() > data[ix(pivot, k)].abs() {
                    pivot = i;
                }
            }
            let diagonal = data[ix(pivot, k)];

            if !diagonal.is_normal() {
                return None;
            }

            pivots.push(pivot);

            if pivot != k {
                for j in k..right {
                    data.swap(ix(k, j), ix(pivot, j));
                }
            }
            for i in k + 1..end {
                let mult = data[ix(i, k)] / diagonal;

                if mult == 0. {
                    continue;
                }
                data[ix(i, k)] = mult;

                for j in k + 1..right {
                    data[ix(i, j)] = (-mult).mul_add(data[ix(k, j)], data[ix(i, j)]);
                }
            }
        }
        Some((
            Self {
                width,
                data,
                pivots,
            },
            rows,
            cols,
        ))
    }

    fn solve(&self, v: &mut [f64]) {
        let w = self.width;
        let ix = |i: usize, j: usize| i * (3 * w + 1) + j + w - i;

        for (k, &pivot) in self.pivots.iter().enumerate() {
            v.swap(k, pivot);

            for i in k + 1..(k + w + 1).min(v.len()) {
                v[i] = (-self.data[ix(i, k)]).mul_add(v[k], v[i]);
            }
        }
        for k in (0..v.len()).rev() {
            for j in k + 1..(k + 2 * w + 1).min(v.len()) {
                v[k] = (-self.data[ix(k, j)]).mul_add(v[j], v[k]);
            }
            v[k] /= self.data[ix(k, k)];
        }
    }
}

// [ H  Aᵀ ] [  x ]   [ -g ]
// [ A  0  ] [ -y ] = [  b ]
pub(crate) fn solve(
    a: &Csr<f64>,
    h: impl Iterator<Item = (usize, usize, f64)>,
    rhs: &[f64],
    stop: impl Fn() -> bool,
) -> Option<(Vec<f64>, Vec<f64>)> {
    let n = a.ncols();
    let size = rhs.len();

    if stop() || size > MAX_ENTRIES / 4 || a.nnz() > MAX_ENTRIES / 2 {
        return None;
    }

    // Bound the triplet buffer too, before allocating the factor.
    if (0..a.nrows()).any(|i| a.row(i).0.len() > 2 * MAX_WIDTH) {
        return None;
    }

    let pairs = (0..a.nrows()).flat_map(|i| {
        let (js, vs) = a.row(i);
        js.iter()
            .zip(vs)
            .flat_map(move |(&j, &v)| [(n + i, j as usize, v), (j as usize, n + i, v)])
    });
    let matrix = Csr::from_triplets(size, size, h.chain(pairs)).ok()?;
    let (pos, width) = ordering(&matrix)?;

    if stop() {
        return None;
    }

    // With square, nonsingular A the rows determine x. Factor just
    // the off-diagonal blocks to avoid losing the small pivots of A
    // in the Schur complement. The first correction then recovers
    // prices including H*x. Residuals always use the complete system.
    let skip = if n == a.nrows() { n } else { 0 };
    let (factor, rows, cols) = Factor::new(&matrix, &pos, width, skip, &stop)?;

    let mut x = vec![0.; size];

    let mut work = vec![0.; size];

    // Recover low bits after undoing scaling, including the errors of
    // cancellation in A*x and H*x - Aᵀ*y. Reuse the same LU for corrections.
    for _ in 0..4 {
        if stop() {
            return None;
        }

        for i in 0..size {
            let mut value = matrix.row_product(i, &x);
            value.accumulate(-1., rhs[i]);
            work[pos[i]] = -value.value() * rows[i];
        }
        factor.solve(&mut work);

        let mut changed = false;

        for i in 0..size {
            let next = work[pos[i]].mul_add(cols[i], x[i]);

            if !next.is_finite() {
                return None;
            }
            changed |= next != x[i];
            x[i] = next;
        }
        if !changed {
            break;
        }
    }
    let mut y = x.split_off(n);

    for v in &mut y {
        *v = -*v;
    }

    Some((x, y))
}
