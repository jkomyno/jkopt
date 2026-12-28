//! Small dual simplex for duration bounds. A basis is a square
//! collection of tight inequalities B x >= b. Each column of its
//! inverse is the change in all durations when we relax one equality.
//! Retain only the inverse and the indices of its defining rows.

use super::{Budget, MAX, Model, Point, Row};

pub(super) struct Basis {
    pub(super) x: Point,
    pub(super) price: Point,
    pub(super) tight: [usize; MAX],
    inverse: Vec<f64>,
    pitch: usize,
}

impl Basis {
    pub(super) fn new(model: &Model) -> Self {
        let n = model.edges.len();
        let pitch = n.next_multiple_of(8);
        let mut inverse = vec![0.; n * pitch];
        let mut price = [0.; MAX];
        for (i, e) in model.edges.iter().enumerate() {
            inverse[i * pitch + i] = 1.;
            price[i] = f64::from(e.price);
        }
        Self {
            x: [0.; MAX],
            price,
            tight: std::array::from_fn(|i| 2 * i),
            inverse,
            pitch,
        }
    }

    // Round the multipliers, then pay every residual at its worst box
    // endpoint. Only integer arithmetic determines the resulting bound.
    pub(super) fn certify(&self, model: &Model, rows: &[Row]) -> i64 {
        const SCALE: i128 = 1 << 20;
        let mut cost = [0_i128; MAX];
        for (i, e) in model.edges.iter().enumerate() {
            cost[i] = SCALE * i128::from(e.price);
        }
        let mut bound = 0_i128;
        for i in 0..model.edges.len() {
            let y = (self.price[i] * (SCALE as f64)).round() as i64;
            if y <= 0 {
                continue;
            }
            let r = &rows[self.tight[i]];
            bound += i128::from(y) * i128::from(r.rhs);
            for t in r.entries() {
                cost[t.col as usize] -= i128::from(y) * i128::from(t.coeff);
            }
        }
        for (&c, e) in cost.iter().zip(&model.edges) {
            bound += c.min(0) * i128::from(e.width);
        }
        // Every admissible integral schedule has integral scaled cost.
        ((bound.max(0) + SCALE - 1) / SCALE) as i64
    }

    fn direction(&self, r: &Row) -> Point {
        let mut a = [0.; MAX];
        for t in r.entries() {
            let i = t.col as usize * self.pitch;
            let row = &self.inverse[i..i + self.pitch];
            for (v, &b) in a.iter_mut().zip(row) {
                *v += b * f64::from(t.coeff);
            }
        }
        a
    }

    // Two-pass ratio test. Prefer a larger pivot among the steps
    // compatible with dual feasibility up to numerical tolerances.
    fn leaving(&self, a: &[f64]) -> Option<usize> {
        let mut ratio = f64::INFINITY;
        for (&w, &q) in self.price.iter().zip(a) {
            if q > 1e-6 {
                ratio = ratio.min((w.max(0.) + 1e-7) / q);
            }
        }
        let mut best = None;
        let mut largest = 1e-6;
        for (j, &q) in a.iter().enumerate() {
            if q > largest && self.price[j] <= ratio * q {
                best = Some(j);
                largest = q;
            }
        }
        best
    }

    fn replace(&mut self, mut a: Point, delta: f64, row: usize, k: usize) {
        let cost = self.price[k];
        let scale = 1. / a[k];
        let dx = delta * scale;
        self.tight[k] = row;
        for v in &mut a[..self.pitch] {
            *v *= -scale;
        }
        a[k] = scale - 1.;
        for (w, &v) in self.price.iter_mut().zip(&a[..self.pitch]) {
            *w += cost * v;
        }

        // Separate the scan down the pivot column from the contiguous
        // row updates. Most durations are unchanged by a sparse pivot.
        let mut list = [0_u8; MAX];
        let mut count = 0;
        for (i, r) in self.inverse.chunks_exact(self.pitch).enumerate() {
            let q = r[k];
            self.x[i] += q * dx;
            list[count] = i as u8;
            count += usize::from(q.abs() >= 1e-12);
        }
        for &i in &list[..count] {
            let begin = i as usize * self.pitch;
            let r = &mut self.inverse[begin..begin + self.pitch];
            let q = r[k];
            for (v, &s) in r.iter_mut().zip(&a[..self.pitch]) {
                *v += s * q;
            }
        }
    }

    pub(super) fn solve(
        &mut self,
        model: &Model,
        rows: &[Row],
        active: &[usize],
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        budget.begin()?;
        let n = model.edges.len();
        for _ in 0..4096 {
            let mut most = 1e-6;
            let mut next = None;
            for &j in active {
                let r = &rows[j];
                let v = r.violation(&self.x);
                if v > most {
                    most = v;
                    next = Some(j);
                }
            }
            let Some(j) = next else {
                return Some(());
            };
            budget.pivot()?;
            let a = self.direction(&rows[j]);
            let k = self.leaving(&a[..n])?;
            self.replace(a, most / rows[j].norm, j, k);
        }
        None
    }
}
