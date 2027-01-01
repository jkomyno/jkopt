//! Assemble the price LP one variable at a time. Two passes produce
//! sorted CSR directly without collecting triplets or transposing.

use super::super::read::{entries, rhs};
use super::super::{Bounds, Model, Problem};
use crate::Csr;

impl Model {
    fn projection_entries(&self, p: &Problem, mut emit: impl FnMut(usize, usize, f64)) {
        // The faces of a tariff often contain the same flows. Merge
        // their sorted rows before counting, even when they cancel.
        for (i, z) in self.charges.iter().enumerate() {
            let w = p.objective()[z.col];
            let (left, a) = z.faces[0];
            let (right, b) = z.faces[1];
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

        for (i, row) in self.responses.iter().flat_map(|r| &r.limits).enumerate() {
            for (j, x) in entries(p, usize::from(row.row)) {
                emit(usize::from(self.slot[j]), m + i, -x.abs());
            }
        }
    }

    fn projection_matrix(&self, p: &Problem, width: usize) -> Option<Csr<f64>> {
        let rows = self.routes.len();
        let mut offsets = vec![0u32; rows + 1];
        self.projection_entries(p, |j, _, _| offsets[j + 1] += 1);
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
        self.projection_entries(p, |j, i, x| {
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
        let mut cost = vec![0.; m + limits];

        let mut upper = vec![f64::INFINITY; m + limits];
        upper[..n].fill(1.);

        let mut base: Vec<_> = self
            .routes
            .iter()
            .map(|r| p.objective()[r.flow()])
            .collect();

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

        let width = cost.len();
        let b = Bounds::new(vec![f64::NEG_INFINITY; self.routes.len()], base).ok()?;

        Problem::minimize(
            cost,
            self.projection_matrix(p, width)?,
            b,
            Bounds::new(vec![0.; width], upper).ok()?,
        )
        .ok()
    }
}
