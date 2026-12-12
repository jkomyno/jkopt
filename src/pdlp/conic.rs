//! Centered Condat–Vũ steps for a smooth quadratic and affine cone blocks.

use core::ops::Range;

use super::engine::{
    Centered, DeviceFailure, Engine, Movement, Pending, Steps, cast, halpern_weight,
};
use crate::{Csr, Real, SecondOrderCone};

pub(super) struct ConicEngine<T> {
    matrix: Csr<T>,
    transpose: Csr<T>,
    quadratic: Option<Csr<T>>,
    cones: Vec<Range<usize>>,
    reflection: T,
    objective: Vec<T>,
    row_lower: Vec<T>,
    row_upper: Vec<T>,
    var_lower: Vec<T>,
    var_upper: Vec<T>,
    dual_center: Vec<T>,
    cone_shift: Vec<T>,
    x: Vec<T>,
    y: Vec<T>,
    extrapolated: Vec<T>,
    candidate_x: Vec<T>,
    candidate_y: Vec<T>,
    delta_x: Vec<T>,
    inner: u32,
}

impl<T: Real> ConicEngine<T> {
    pub(super) fn new(
        matrix: &Csr<f64>,
        quadratic: Option<&Csr<f64>>,
        cones: &[SecondOrderCone],
    ) -> Self {
        let matrix: Csr<T> = matrix.cast();
        let (rows, cols) = (matrix.nrows(), matrix.ncols());
        // The smooth step can have an averagedness constant above 1/2.
        // Anchor the map itself for QP. A pure SOCP still allows reflection.
        let reflection = T::from_f64(if quadratic.is_some() { 1.0 } else { 2.0 });
        Self {
            transpose: matrix.transpose(),
            matrix,
            quadratic: quadratic.map(Csr::cast),
            cones: cones.iter().map(SecondOrderCone::rows).collect(),
            reflection,
            objective: Vec::new(),
            row_lower: Vec::new(),
            row_upper: Vec::new(),
            var_lower: Vec::new(),
            var_upper: Vec::new(),
            dual_center: Vec::new(),
            cone_shift: Vec::new(),
            x: vec![T::ZERO; cols],
            y: vec![T::ZERO; rows],
            extrapolated: vec![T::ZERO; cols],
            candidate_x: vec![T::ZERO; cols],
            candidate_y: vec![T::ZERO; rows],
            delta_x: vec![T::ZERO; cols],
            inner: 0,
        }
    }

    fn step(&mut self, steps: Steps, record: bool) -> Movement {
        let weight: T = halpern_weight(self.inner + 1);
        let tau = T::from_f64(steps.primal);
        let sigma = T::from_f64(steps.dual);
        let inverse_sigma = T::from_f64(1.0 / steps.dual);
        let two = T::ONE + T::ONE;

        for (col, &old) in self.x.iter().enumerate() {
            let curvature = self
                .quadratic
                .as_ref()
                .map_or(T::ZERO, |q| q.row_dot(col, &self.x));

            let gradient = self.objective[col] + curvature - self.transpose.row_dot(col, &self.y);
            let proximal = (old - tau * gradient)
                .max(self.var_lower[col])
                .min(self.var_upper[col]);
            self.candidate_x[col] = proximal;
            self.delta_x[col] = proximal - old;
            self.extrapolated[col] = two * proximal - old;
        }

        let mut cursor = 0;

        for block in &self.cones {
            for row in cursor..block.start {
                self.candidate_y[row] = self.box_dual(row, sigma, inverse_sigma);
            }
            for row in block.clone() {
                let activity = self.matrix.row_dot(row, &self.extrapolated) + self.cone_shift[row];
                self.candidate_y[row] = self.y[row] + self.dual_center[row] - sigma * activity;
            }
            project_cone(&mut self.candidate_y[block.clone()]);

            for row in block.clone() {
                self.candidate_y[row] -= self.dual_center[row];
            }
            cursor = block.end;
        }
        for row in cursor..self.y.len() {
            self.candidate_y[row] = self.box_dual(row, sigma, inverse_sigma);
        }

        let mut movement = Movement {
            primal_sq: 0.0,
            dual_sq: 0.0,
            cross: 0.0,
        };

        for (x, &delta) in self.x.iter_mut().zip(&self.delta_x) {
            *x = weight * (*x + self.reflection * delta);

            if record {
                movement.primal_sq += delta.to_f64().powi(2);
            }
        }

        for (row, (y, &proximal)) in self.y.iter_mut().zip(&self.candidate_y).enumerate() {
            let delta = proximal - *y;
            *y = weight * (*y + self.reflection * delta);

            if record {
                movement.dual_sq += delta.to_f64().powi(2);
                movement.cross += delta.to_f64() * self.matrix.row_dot(row, &self.delta_x).to_f64();
            }
        }
        self.inner += 1;

        movement
    }

    fn box_dual(&self, row: usize, sigma: T, inverse_sigma: T) -> T {
        let old = self.y[row];
        let center = self.dual_center[row];
        let activity = self.matrix.row_dot(row, &self.extrapolated);
        let target = activity - (center + old) * inverse_sigma;
        let projected = target.max(self.row_lower[row]).min(self.row_upper[row]);

        if projected == target {
            -center
        } else {
            old - sigma * (activity - projected)
        }
    }
}

impl<T: Real> Engine for ConicEngine<T> {
    fn recenter(&mut self, problem: &Centered<'_>) {
        self.objective = cast(problem.objective);
        self.row_lower = cast(problem.row_lower);
        self.row_upper = cast(problem.row_upper);
        self.var_lower = cast(problem.var_lower);
        self.var_upper = cast(problem.var_upper);
        self.dual_center = cast(problem.dual_center);
        self.cone_shift = cast(problem.cone_shift);
        self.x.fill(T::ZERO);
        self.y.fill(T::ZERO);
        self.inner = 0;
    }

    fn advance(
        &mut self,
        steps: Steps,
        iterations: u32,
    ) -> Pending<'_, Result<Movement, DeviceFailure>> {
        for _ in 1..iterations {
            self.step(steps, false);
        }
        Box::pin(core::future::ready(Ok(self.step(steps, true))))
    }

    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) {
        for (out, value) in x.iter_mut().zip(&self.candidate_x) {
            *out = value.to_f64();
        }

        for (out, value) in y.iter_mut().zip(&self.candidate_y) {
            *out = value.to_f64();
        }
    }
}

pub(super) fn cone_distance(mut values: impl Iterator<Item = f64>) -> f64 {
    let head = values.next().expect("cone dimension validated");
    let tail = values.fold(0.0_f64, f64::hypot);

    if !head.is_finite() || !tail.is_finite() {
        f64::NAN
    } else if tail <= head {
        0.0
    } else if tail <= -head {
        head.hypot(tail)
    } else {
        (tail - head) * core::f64::consts::FRAC_1_SQRT_2
    }
}

fn project_cone<T: Real>(values: &mut [T]) {
    let (head, tail) = values.split_first_mut().expect("cone dimension validated");
    let t = head.to_f64();
    let norm = tail.iter().map(|x| x.to_f64()).fold(0.0_f64, f64::hypot);

    if !t.is_finite() || !norm.is_finite() {
        *head = T::from_f64(f64::NAN);
        return;
    }
    if norm <= t {
        return;
    }

    if norm <= -t {
        *head = T::ZERO;
        tail.fill(T::ZERO);
    } else {
        let new_head = 0.5 * norm + 0.5 * t;
        *head = T::from_f64(new_head);
        let factor = T::from_f64(new_head / norm);

        for value in tail {
            *value *= factor;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::engine::testing::Random;
    use super::*;

    #[test]
    fn lorentz_projection_is_firmly_nonexpansive() {
        let mut random = Random(117);

        for _ in 0..100 {
            let a: [f64; 4] = core::array::from_fn(|_| random.symmetric());
            let b: [f64; 4] = core::array::from_fn(|_| random.symmetric());
            let (mut pa, mut pb) = (a, b);
            project_cone(&mut pa);
            project_cone(&mut pb);
            assert!(cone_distance(pa.into_iter()) < 1e-14);
            assert!(cone_distance(pb.into_iter()) < 1e-14);
            let mut distance = 0.0;
            let mut projected_plus_remainder = 0.0;

            for i in 0..a.len() {
                let input = a[i] - b[i];
                let projected = pa[i] - pb[i];
                distance += input.powi(2);
                projected_plus_remainder += projected.powi(2) + (input - projected).powi(2);
            }
            assert!(projected_plus_remainder <= distance + 1e-14);
        }
    }

    #[test]
    fn quadratic_step_is_averaged_in_the_pdhg_metric() {
        let matrix = Csr::from_triplets(2, 2, [(0, 0, 1.0), (1, 1, 1.0)]).unwrap();
        let hessian =
            Csr::from_triplets(2, 2, [(0, 0, 2.0), (0, 1, 0.5), (1, 0, 0.5), (1, 1, 1.0)]).unwrap();

        let steps = Steps {
            primal: 0.2,
            dual: 0.8,
        };

        let mut engine = ConicEngine::<f64>::new(&matrix, Some(&hessian), &[]);
        engine.recenter(&Centered {
            objective: &[0.0; 2],
            row_lower: &[-1.0; 2],
            row_upper: &[1.0; 2],
            var_lower: &[-1.5; 2],
            var_upper: &[1.5; 2],
            dual_center: &[0.0; 2],
            cone_shift: &[],
        });
        let mut apply = |p: [f64; 4]| {
            engine.x.copy_from_slice(&p[..2]);
            engine.y.copy_from_slice(&p[2..]);
            engine.step(steps, false);
            [
                engine.candidate_x[0],
                engine.candidate_x[1],
                engine.candidate_y[0],
                engine.candidate_y[1],
            ]
        };

        let norm_sq = |[x0, x1, y0, y1]: [f64; 4]| {
            (x0 * x0 + x1 * x1) / steps.primal
                + (y0 * y0 + y1 * y1) / steps.dual
                + 2.0 * (x0 * y0 + x1 * y1)
        };

        let mut random = Random(74);

        for _ in 0..100 {
            let a = core::array::from_fn(|_| 4.0 * random.symmetric());
            let b = core::array::from_fn(|_| 4.0 * random.symmetric());
            let (ta, tb) = (apply(a), apply(b));
            let original: [f64; 4] = core::array::from_fn(|i| a[i] - b[i]);
            let mapped: [f64; 4] = core::array::from_fn(|i| ta[i] - tb[i]);
            let remainder = core::array::from_fn(|i| original[i] - mapped[i]);
            // At these steps, 0.8 is above the averagedness constant. Its
            // defining coefficient on the remainder is (1 - 0.8) / 0.8.
            assert!(norm_sq(mapped) + 0.25 * norm_sq(remainder) <= norm_sq(original) + 1e-12);
        }
    }
}
