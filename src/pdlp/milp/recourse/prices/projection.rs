//! Assemble the price LP one variable at a time. Two passes produce
//! sorted CSR directly without collecting triplets or transposing.

use super::super::read::{entries, rhs};
use super::super::{Bounds, Charge, Model, Problem};
use crate::Csr;

impl Model {
    // The faces often contain the same flows. Merge their sorted rows
    // before counting, even when they cancel.
    fn difference(
        &self,
        p: &Problem,
        z: &Charge,
        t: usize,
        i: usize,
        emit: &mut impl FnMut(usize, usize, f64),
    ) {
        let w = p.objective()[z.col];
        let (left, a) = z.faces[0];
        let (right, b) = z.faces[t];
        let mut first = entries(p, left).peekable();
        let mut second = entries(p, right).peekable();

        loop {
            let j = first
                .peek()
                .map_or(usize::MAX, |v| v.0)
                .min(second.peek().map_or(usize::MAX, |v| v.0));

            if j == usize::MAX {
                break;
            }

            let x = first.next_if(|v| v.0 == j).map_or(0., |v| -v.1 / a * w);
            let y = second.next_if(|v| v.0 == j).map_or(0., |v| -v.1 / b * w);

            if j != z.col && (x != y || !x.is_finite()) {
                emit(usize::from(self.slot[j]), i, x - y);
            }
        }
    }

    // Two active faces define a useful affine price. The implied
    // first weight is one minus the explicit weights. Retain every
    // other face for the residual, so even inaccurate LP weights
    // affect only search order and bound strength.
    pub(in super::super) fn choose_faces(&mut self, x: &mut [f64]) -> Option<()> {
        let (more, _) = self.additional_prices().unwrap_or_default();

        if more == 0 {
            return Some(());
        }
        let start = x.len().checked_sub(more)?;
        let (first, rest) = x.split_at_mut(start);
        let mut weights = rest.iter().copied();
        let base = first.get_mut(..self.charges.len())?;

        for (z, w) in self.charges.iter_mut().zip(base) {
            if z.faces.len() <= 2 {
                continue;
            }
            let n = z.faces.len() - 2;
            let zero = 1. - *w - weights.clone().take(n).sum::<f64>();
            let mut a = (0, zero.max(0.));
            let mut b = (1, w.max(0.));

            if b.1 > a.1 {
                std::mem::swap(&mut a, &mut b);
            }
            for (k, val) in weights.by_ref().take(n).enumerate() {
                if val > b.1 {
                    b = (k + 2, val);

                    if b.1 > a.1 {
                        std::mem::swap(&mut a, &mut b);
                    }
                }
            }
            // Preserve decreasing intercept order within the pair.
            if a.0 > b.0 {
                std::mem::swap(&mut a, &mut b);
            }

            if a.1 + b.1 > 0. {
                z.faces.swap(0, a.0);
                z.faces.swap(1, b.0);
                *w = b.1 / (a.1 + b.1);
            }
        }
        Some(())
    }

    fn projection_entries(
        &self,
        p: &Problem,
        width: usize,
        mut emit: impl FnMut(usize, usize, f64),
    ) {
        for (i, z) in self.charges.iter().enumerate() {
            self.difference(p, z, 1, i, &mut emit);
        }
        let n = self.charges.len();

        for (i, d) in self.demands.iter().enumerate() {
            for &j in &d.routes {
                emit(j, n + i, 1.);
            }
        }
        let k = n + self.demands.len();

        for (i, r) in self.responses[1..].iter().enumerate() {
            for (j, &amount) in r.takes.iter().enumerate() {
                if amount != 0 {
                    emit(j, k + i, -1.);
                }
            }

            for &j in &r.branches {
                emit(j, k + i, 1.);
            }
        }
        let m = k + self.responses.len() - 1;

        let mut col = m;

        for row in self.responses.iter().flat_map(|r| &r.limits) {
            for (j, x) in entries(p, usize::from(row.row)) {
                emit(usize::from(self.slot[j]), col, -x.abs());
            }

            col += 1;
        }

        if col < width {
            let mut row = self.routes.len();

            for (i, z) in self.charges.iter().enumerate() {
                if z.faces.len() <= 2 {
                    continue;
                }

                emit(row, i, 1.);

                for t in 2..z.faces.len() {
                    self.difference(p, z, t, col, &mut emit);
                    emit(row, col, 1.);
                    col += 1;
                }

                row += 1;
            }
        }
    }

    fn projection_matrix(&self, p: &Problem, width: usize, rows: usize) -> Option<Csr<f64>> {
        let mut offsets = vec![0u32; rows + 1];
        self.projection_entries(p, width, |j, _, _| offsets[j + 1] += 1);
        // Keep starts in the end slots. The last write to each
        // row advances its cursor to the final end offset.
        let mut nnz = 0u32;

        for count in &mut offsets[1..] {
            let end = nnz.checked_add(*count)?;
            *count = nnz;
            nnz = end;
        }
        let mut columns = vec![0; nnz as usize];

        let mut values = vec![0.; nnz as usize];
        self.projection_entries(p, width, |j, i, x| {
            let slot = offsets[j + 1] as usize;
            columns[slot] = i as u32;
            values[slot] = x;
            offsets[j + 1] += 1;
        });

        Csr::from_raw_parts(rows, width, offsets, columns, values).ok()
    }

    pub(in super::super) fn projection(&self, p: &Problem) -> Option<Problem> {
        let n = self.charges.len();
        let k = n + self.demands.len();
        let m = k + self.responses.len() - 1;
        let limits = self.responses.iter().map(|r| r.limits.len()).sum::<usize>();
        let (more, groups) = self.additional_prices().unwrap_or_default();
        let width = m + limits + more;
        let rows = self.routes.len() + groups;

        let mut cost = vec![0.; width];

        let mut upper = vec![f64::INFINITY; width];
        upper[..n].fill(1.);
        upper[width - more..].fill(1.);

        let mut base = Vec::with_capacity(rows);
        base.extend(self.routes.iter().map(|r| p.objective()[r.flow()]));

        for (i, d) in self.demands.iter().enumerate() {
            cost[n + i] = -(d.amount as f64);

            for &j in &d.routes {
                base[j] += self.routes[j].fee(p.objective()) / d.amount as f64;
            }
        }
        for (i, z) in self.charges.iter().enumerate() {
            let w = p.objective()[z.col];
            cost[i] = w * (rhs(p, z.faces[0]) - rhs(p, z.faces[1]));

            if !z.increment {
                let (row, s) = z.faces[0];

                for (j, a) in entries(p, row) {
                    if j != z.col {
                        base[usize::from(self.slot[j])] += -a / s * w;
                    }
                }
            }
        }

        for (i, row) in self.responses.iter().flat_map(|r| &r.limits).enumerate() {
            cost[m + i] = row.capacity as f64 / 256.;
        }

        // Every induced unit must take a branch. Move the cheapest
        // base price to the triggering flows before running simplex.
        for r in &self.responses[1..] {
            let least = r
                .branches
                .iter()
                .map(|&j| base[j])
                .fold(f64::INFINITY, f64::min);

            for &j in &r.branches {
                base[j] -= least;
            }

            for (price, &v) in base.iter_mut().zip(&r.takes) {
                if v != 0 {
                    *price += least;
                }
            }
        }

        // A common unit price on a fixed demand contributes a
        // constant. Remove it after charging the cheapest responses
        // so equivalent objective transfers start from the same LP.
        for d in &self.demands {
            let least = d
                .routes
                .iter()
                .map(|&j| base[j])
                .fold(f64::INFINITY, f64::min);

            for &j in &d.routes {
                base[j] -= least;
            }
        }

        if more > 0 {
            let mut extra = cost[width - more..].iter_mut();

            for z in &self.charges {
                for &face in &z.faces[2..] {
                    *extra.next()? = p.objective()[z.col] * (rhs(p, z.faces[0]) - rhs(p, face));
                }
            }

            base.resize(rows, 1.);
        }

        let b = Bounds::new(vec![f64::NEG_INFINITY; rows], base).ok()?;

        Problem::minimize(
            cost,
            self.projection_matrix(p, width, rows)?,
            b,
            Bounds::new(vec![0.; width], upper).ok()?,
        )
        .ok()
    }
}
