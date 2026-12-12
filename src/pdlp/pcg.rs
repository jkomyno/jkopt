//! Jacobi-preconditioned CG for reduced Newton and adjoint systems.

use crate::Csr;

pub(super) struct Operator<'a> {
    // The interior solver stores bound rows after the first m rows.
    pub a: &'a Csr<f64>,
    pub transpose: &'a Csr<f64>,
    pub weights: &'a [f64],
    pub inverse: &'a [f64],
    pub diagonal: &'a [f64],
}

pub(super) struct Workspace {
    pub scratch: Vec<f64>,
    pub residual: Vec<f64>,
    search: Vec<f64>,
    product: Vec<f64>,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

impl Workspace {
    pub fn new(m: usize, n: usize) -> Self {
        Self {
            scratch: vec![0.; n],
            residual: vec![0.; m],
            search: vec![0.; m],
            product: vec![0.; m],
        }
    }

    // Solve for a correction from the residual supplied by the caller.
    pub fn solve(
        &mut self,
        op: &Operator<'_>,
        dy: &mut [f64],
        tol: f64,
        limit: usize,
    ) -> Option<(usize, bool)> {
        let m = dy.len();

        for i in 0..m {
            self.search[i] = op.inverse[i] * self.residual[i];
        }

        dy.fill(0.);

        let mut norm = dot(&self.search, &self.residual);
        let target = norm * tol * tol;
        let mut used = 0;

        for _ in 0..limit {
            if norm <= target {
                break;
            }

            used += 1;
            // Two independent CSR gathers. Neither pass scatters to shared outputs.
            op.transpose.mul_vec(&self.search, &mut self.scratch);

            for (v, &w) in self.scratch.iter_mut().zip(op.weights) {
                *v *= w;
            }
            for i in 0..m {
                self.product[i] = op.diagonal[i] * self.search[i] + op.a.row_dot(i, &self.scratch);
            }
            let alpha = norm / dot(&self.search, &self.product);

            if !(alpha.is_finite() && alpha > 0.) {
                return None;
            }

            let mut next = 0.;

            for i in 0..m {
                dy[i] += alpha * self.search[i];
                self.residual[i] -= alpha * self.product[i];
                self.product[i] = self.residual[i] * op.inverse[i];
                next += self.residual[i] * self.product[i];
            }
            let beta = next / norm;

            for i in 0..m {
                self.search[i] = self.product[i] + beta * self.search[i];
            }

            norm = next;
        }

        if !norm.is_finite() {
            return None;
        }

        Some((used, norm <= target))
    }
}
