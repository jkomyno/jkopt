//! Sparse basis solves. Both triangular solves and subsequent basis
//! exchanges are products of single-column transformations.

use crate::Csr;
use std::{cmp::Reverse, collections::BinaryHeap};

/// The identity with column `row` replaced by (diagonal, off-diagonal).
struct Eta {
    row: usize,
    diagonal: f64,
    entries: Vec<(usize, f64)>,
}

impl Eta {
    fn solve(&self, x: &mut [f64]) {
        let t = x[self.row];
        if t != 0.0 {
            let t = t / self.diagonal;
            x[self.row] = t;
            for &(i, v) in &self.entries {
                x[i] -= t * v;
            }
        }
    }

    fn solve_transpose(&self, x: &mut [f64]) {
        let mut t = x[self.row];
        for &(i, v) in &self.entries {
            t -= x[i] * v;
        }
        x[self.row] = t / self.diagonal;
    }
}

#[derive(Default)]
pub(super) struct Factor {
    factors: Vec<Eta>,
    updates: usize,
}

impl Factor {
    pub(super) fn solve(&self, x: &mut [f64]) {
        for eta in &self.factors {
            eta.solve(x);
        }
    }

    pub(super) fn solve_transpose(&self, x: &mut [f64]) {
        for eta in self.factors.iter().rev() {
            eta.solve_transpose(x);
        }
    }

    // B' = B E where the replacement column of E is B⁻¹ a.
    pub(super) fn update(&mut self, row: usize, direction: &[f64]) {
        let entries = direction
            .iter()
            .copied()
            .enumerate()
            .filter(|&(i, v)| i != row && v != 0.0)
            .collect();
        self.factors.push(Eta {
            row,
            diagonal: direction[row],
            entries,
        });
        self.updates += 1;
    }

    // Limit both accumulated roundoff and the cost of applying a long
    // update chain. Narrow models have at most n structural basic columns.
    pub(super) fn needs_rebuild(&self, n: usize) -> bool {
        self.updates >= n.clamp(32, 100)
    }

    // Left-looking sparse LU with partial pivoting. Order the unit columns
    // first, then short columns to limit fill. Store each basic variable at
    // its pivot row so subsequent solves need no permutation vectors.
    pub(super) fn rebuild(
        &mut self,
        columns: &Csr<f64>,
        basic: &mut [usize],
        weights: &mut [f64],
    ) -> bool {
        let m = basic.len();
        let n = columns.nrows();
        let mut order: Vec<_> = basic.iter().copied().zip(weights.iter().copied()).collect();
        order.sort_by_key(|&(j, _)| {
            if j >= n {
                0
            } else {
                columns.row(j).0.len() + 1
            }
        });
        let mut used = vec![false; m];
        let mut upper = Vec::new();
        let mut work = Column {
            values: vec![0.0; m],
            lower: vec![None; m],
            touched: Vec::new(),
            seen: vec![false; m],
            pending: BinaryHeap::new(),
        };
        self.factors.clear();
        self.updates = 0;
        for (j, weight) in order {
            let row = if j >= n {
                j - n
            } else {
                work.eliminate(columns.row(j), &self.factors);
                let Some(row) = work.pivot(&used) else {
                    return false;
                };
                let diagonal = work.values[row];
                let mut below = Vec::new();
                let mut above = Vec::new();
                for i in work.touched.drain(..) {
                    work.seen[i] = false;
                    let a = std::mem::take(&mut work.values[i]);
                    if a != 0.0 && i != row {
                        if used[i] {
                            above.push((i, a));
                        } else {
                            below.push((i, a / diagonal));
                        }
                    }
                }
                if !below.is_empty() {
                    work.lower[row] = Some(self.factors.len());
                    self.factors.push(Eta {
                        row,
                        diagonal: 1.0,
                        entries: below,
                    });
                }
                if diagonal != 1.0 || !above.is_empty() {
                    upper.push(Eta {
                        row,
                        diagonal,
                        entries: above,
                    });
                }
                row
            };
            used[row] = true;
            basic[row] = j;
            weights[row] = weight;
        }
        self.factors.extend(upper.into_iter().rev());
        true
    }
}

/// Scratch for one column of LU. Only rows touched by elimination need
/// to be scanned and cleared between columns.
struct Column {
    values: Vec<f64>,
    lower: Vec<Option<usize>>,
    touched: Vec<usize>,
    seen: Vec<bool>,
    pending: BinaryHeap<Reverse<usize>>,
}

impl Column {
    fn scatter(&mut self, i: usize, value: f64) {
        self.values[i] += value;
        if !self.seen[i] {
            self.touched.push(i);
            self.seen[i] = true;
            if let Some(k) = self.lower[i] {
                self.pending.push(Reverse(k));
            }
        }
    }

    // Process reachable columns of L in elimination order. A column can
    // introduce entries only at later pivots, so each is queued once.
    fn eliminate(&mut self, (indices, values): (&[u32], &[f64]), lower: &[Eta]) {
        for (&i, &v) in indices.iter().zip(values) {
            self.scatter(i as usize, v);
        }
        while let Some(Reverse(k)) = self.pending.pop() {
            let eta = &lower[k];
            let x = self.values[eta.row];
            if x != 0.0 {
                for &(i, v) in &eta.entries {
                    self.scatter(i, -v * x);
                }
            }
        }
        self.touched.sort_unstable();
    }

    fn pivot(&self, used: &[bool]) -> Option<usize> {
        let mut row = None;
        let mut largest = 0.0;
        for &i in &self.touched {
            let v = self.values[i].abs();
            if !v.is_finite() {
                return None;
            }
            if !used[i] && v > largest {
                row = Some(i);
                largest = v;
            }
        }
        row
    }
}
