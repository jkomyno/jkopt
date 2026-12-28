//! Small dual simplex for duration bounds. A basis is a square
//! collection of tight inequalities B x >= b. Each column of its
//! inverse is the change in all durations when we relax one equality.
//! Retain only the inverse and the indices of its defining rows.

use super::{Budget, MAX, Model, Point, Row};

const SCALE: i128 = 1 << 20;

#[derive(Clone)]
pub(super) struct Basis {
    pub(super) z: f64,
    stride: [u8; MAX],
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
            z: 0.,
            stride: [1; MAX],
            x: [0.; MAX],
            price,
            tight: std::array::from_fn(|i| 2 * i),
            inverse,
            pitch,
        }
    }

    pub(super) fn restore(&mut self, other: &Self) {
        self.z = other.z;
        self.stride = other.stride;
        self.x = other.x;
        self.price = other.price;
        self.tight = other.tight;
        self.inverse.clone_from(&other.inverse);
    }

    // Round the multipliers, then pay every residual at its worst box
    // endpoint. Only integer arithmetic determines the resulting bound.
    // With a proposed infeasibility ray, use objective zero and give
    // the violated row multiplier one. A positive result contradicts
    // feasibility. Fixed rows are equalities and allow signed prices.
    fn bound(&self, model: &Model, rows: &[Row], ray: Option<(&Point, &Row)>) -> i128 {
        let mut cost = [0_i128; MAX];

        if ray.is_none() {
            for (i, e) in model.edges.iter().enumerate() {
                cost[i] = SCALE * i128::from(e.price);
            }
        }

        let mut bound = 0_i128;
        let mut add = |r: &Row, y: i128| {
            bound += y * i128::from(r.rhs);

            for t in r.entries() {
                cost[t.col as usize] -= y * i128::from(t.coeff);
            }
        };

        if let Some((_, r)) = ray {
            add(r, SCALE);
        }

        for i in 0..model.edges.len() {
            let price = ray.map_or(self.price[i], |(a, _)| -a[i]);
            let y = (price * SCALE as f64).round() as i64;

            if y > 0 || (y < 0 && self.stride[i] == 0) {
                add(&rows[self.tight[i]], i128::from(y));
            }
        }
        for (&c, e) in cost.iter().zip(&model.edges) {
            bound += c.min(0) * i128::from(e.width);
        }
        bound
    }

    pub(super) fn certify(&self, model: &Model, rows: &[Row]) -> i64 {
        // Every admissible integral schedule has integral scaled cost.
        let bound = self.bound(model, rows, None);
        ((bound.max(0) + SCALE - 1) / SCALE).min(i128::from(i64::MAX)) as i64
    }

    pub(super) fn contradicts(&self, model: &Model, rows: &[Row], a: &Point, r: &Row) -> bool {
        self.bound(model, rows, Some((a, r))) > 0
    }

    // If even one step of slack rules out all costs strictly better
    // than target, keep this row tight throughout the subtree. Test
    // the exact same rounded multiplier as in the certificate.
    pub(super) fn fix(&mut self, model: &Model, rows: &[Row], target: i64) {
        let gap = target as f64 - self.z;
        let mut threshold = None;

        for i in 0..model.edges.len() {
            let g = self.stride[i];

            if g == 0 || self.price[i] * f64::from(g) <= gap {
                continue;
            }

            let need = *threshold.get_or_insert_with(|| {
                i128::from(target - 1) * SCALE - self.bound(model, rows, None)
            });

            let y = (self.price[i] * SCALE as f64).round() as i64;

            if y > 0 && i128::from(y) * i128::from(g) > need {
                self.stride[i] = 0;
            }
        }
    }

    pub(super) fn direction(&self, r: &Row) -> Point {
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
    pub(super) fn leaving(&self, a: &[f64]) -> Option<usize> {
        let mut ratio = f64::INFINITY;

        for ((&w, &s), &q) in self.price.iter().zip(&self.stride).zip(a) {
            if q > 1e-6 && s != 0 {
                ratio = ratio.min((w.max(0.) + 1e-7) / q);
            }
        }

        let mut best = None;
        let mut largest = 1e-6;

        for (j, &q) in a.iter().enumerate() {
            if q > largest && self.stride[j] != 0 && self.price[j] <= ratio * q {
                best = Some(j);
                largest = q;
            }
        }
        best
    }

    pub(super) fn replace(&mut self, mut a: Point, delta: f64, row: usize, stride: u8, k: usize) {
        let cost = self.price[k];
        let scale = 1. / a[k];
        let dx = delta * scale;
        self.z += cost * dx;
        self.tight[k] = row;
        self.stride[k] = stride;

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
            self.replace(a, most / rows[j].norm, j, rows[j].stride, k);
        }
        None
    }
}
