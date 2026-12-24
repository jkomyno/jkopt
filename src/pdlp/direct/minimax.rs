//! Sparse minimax norms. Eliminate cone copies before factoring the
//! Newton system. The reduced problem minimizes x[0] subject to Ex = 0
//! and z = Ax + b in a product of Lorentz cones with z_head = x[0].

use super::super::{
    Point,
    conic::{
        dense::{Block, transform},
        trial_exhausted,
    },
    kkt,
};
use super::{
    Factorization, Instant, MAX_REFINEMENT_VALUES, Problem, Settings, SparseColMat, Upper,
};

// Short blocks share a fixed workspace. Zero padding preserves the
// Lorentz product, determinant and step limits of smaller blocks.
const DIM: usize = 5;

type Axis = [f64; DIM];

const RIDGE: f64 = 1e-8;
const FRACTION: f64 = 0.99;

type Equality = (usize, Vec<(usize, f64)>);

fn dot(a: Axis, b: Axis) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

struct Column {
    index: usize,
    values: Axis,
    scaled: Axis,
}

#[derive(Default)]
struct Cone {
    columns: Vec<Column>,
    offset: Axis,
}

impl Cone {
    fn insert(&mut self, axis: usize, j: usize, value: f64) -> Option<()> {
        let k = match self.columns.binary_search_by_key(&j, |a| a.index) {
            Ok(k) => k,
            Err(k) => {
                if self.columns.len() >= 16 {
                    return None;
                }
                self.columns.insert(
                    k,
                    Column {
                        index: j,
                        values: [0.; DIM],
                        scaled: [0.; DIM],
                    },
                );
                k
            }
        };
        self.columns[k].values[axis] = value;
        Some(())
    }

    fn evaluate(&self, x: &[f64]) -> Axis {
        let mut z = self.offset;

        for a in &self.columns {
            for (zi, v) in z.iter_mut().zip(a.values) {
                *zi += v * x[a.index];
            }
        }

        z
    }
}

enum Form {
    Affine,
    // Each auxiliary column has one defining equality.
    Lifted(Vec<usize>),
    // A copy of each cone price appears in the transposed equations.
    Dual(Vec<usize>),
}

struct Model {
    n: usize,
    cones: Vec<Cone>,
    equalities: Vec<Equality>,
    form: Form,
}

mod model;

struct Newton {
    matrix: SparseColMat<u32, f64>,
    factor: Factorization<u32>,
    slots: Vec<usize>,
    signs: Vec<i8>,
    end: usize,
    refinements: usize,
    scales: Vec<f64>,
}

impl Newton {
    fn new(model: &Model, tolerance: f64) -> Option<Self> {
        let n = model.n;
        let size = n + model.equalities.len();

        // Every block contributes a small clique. Coalesce overlaps and
        // cache the scatter locations shared by all Newton iterations.
        let mut order = vec![Vec::new(); n];
        let mut count = 0;

        for cone in &model.cones {
            for (k, a) in cone.columns.iter().enumerate() {
                count += k + 1;

                if count > MAX_REFINEMENT_VALUES {
                    return None;
                }

                order[a.index].extend(cone.columns[..k].iter().map(|b| b.index));
            }
        }

        let mut upper = Upper::<u32>::new(size, count);

        for col in &mut order {
            col.sort_unstable();
            col.dedup();

            for &i in col.iter() {
                upper.push(i, 0.);
            }
            upper.diagonal(0.);
        }
        let end = upper.rows.len();

        for (_, eq) in &model.equalities {
            for &(j, v) in eq {
                upper.push(j, v);
            }
            upper.diagonal(-RIDGE);
        }
        let matrix = upper.finish();
        let mut slots = Vec::with_capacity(count);

        for cone in &model.cones {
            for (k, a) in cone.columns.iter().enumerate() {
                let range = matrix.col_range(a.index);
                let js = &matrix.row_idx()[range.clone()];

                for b in &cone.columns[..=k] {
                    slots.push(range.start + js.binary_search(&(b.index as u32)).ok()?);
                }
            }
        }

        let factor = Factorization::analyze(&matrix, MAX_REFINEMENT_VALUES).ok()?;

        let mut signs = vec![1; size];
        signs[n..].fill(-1);

        // With substantial fill, repeated triangular solves dominate
        // small blocks. Keep full refinement for tighter tolerances.
        let refinements = if tolerance < RIDGE {
            4
        } else if factor.values.len() > 8 * matrix.val().len() {
            1
        } else {
            2
        };

        Some(Self {
            matrix,
            factor,
            slots,
            signs,
            end,
            refinements,
            scales: vec![1.; size],
        })
    }

    fn assemble(&mut self, model: &Model) -> Option<()> {
        let vals = &mut self.matrix.val_mut()[..self.end];
        vals.fill(0.);

        let mut slot = 0;

        for cone in &model.cones {
            for (k, a) in cone.columns.iter().enumerate() {
                for b in &cone.columns[..=k] {
                    vals[self.slots[slot]] += dot(a.scaled, b.scaled);
                    slot += 1;
                }
            }
        }

        // Equilibrate BᵀB to unit diagonal and the equality rows to
        // unit maximum before regularizing both signs of the saddle point.
        for j in 0..model.n {
            let end = self.matrix.col_ptr()[j + 1] as usize;
            self.scales[j] = self.matrix.val()[end - 1].max(1e-16).sqrt().recip();

            for k in self.matrix.col_range(j) {
                let i = self.matrix.row_idx()[k] as usize;
                self.matrix.val_mut()[k] *= self.scales[i] * self.scales[j];
            }

            self.matrix.val_mut()[end - 1] += RIDGE;
        }

        for (i, (_, eq)) in model.equalities.iter().enumerate() {
            let col = model.n + i;
            let scale = eq
                .iter()
                .map(|&(j, v)| v.abs() * self.scales[j])
                .fold(0., f64::max)
                .recip();

            if !scale.is_normal() {
                return None;
            }
            self.scales[col] = scale;
            let range = self.matrix.col_range(col);
            self.matrix.val_mut()[range.end - 1] = -RIDGE;

            for (k, &(j, v)) in range.zip(eq) {
                self.matrix.val_mut()[k] = v * self.scales[j] * scale;
            }
        }

        if self.matrix.val().iter().any(|v| !v.is_finite()) {
            return None;
        }

        self.factor.refactor(&self.matrix, Some(&self.signs)).ok()
    }

    // Residual solves reduce the regularization bias in the
    // predictor and corrector without another factorization.
    fn solve(&mut self, rhs: &mut [f64], charge: &mut impl FnMut() -> Option<()>) -> Option<()> {
        for (v, s) in rhs.iter_mut().zip(&self.scales) {
            *v *= s;
        }
        let b = rhs.to_vec();
        self.factor.solve_in_place(rhs);
        let mut r = vec![0.; b.len()];

        for _ in 0..self.refinements {
            charge()?;

            r.copy_from_slice(&b);

            for (j, &x) in rhs.iter().enumerate() {
                r[j] += RIDGE * (self.signs[j] as f64) * x;

                for k in self.matrix.col_range(j) {
                    let i = self.matrix.row_idx()[k] as usize;
                    let v = self.matrix.val()[k];
                    r[i] -= x * v;

                    if i != j {
                        r[j] -= rhs[i] * v;
                    }
                }
            }
            self.factor.solve_in_place(&mut r);

            for (x, &dx) in rhs.iter_mut().zip(&r) {
                *x += dx;
            }
        }

        for (v, s) in rhs.iter_mut().zip(&self.scales) {
            *v *= s;
        }

        rhs.iter().all(|v| v.is_finite()).then_some(())
    }

    // The same weighted factor can remove equality drift in x.
    // Recompute the common head from all the corrected tails.
    fn project(
        &mut self,
        model: &Model,
        x: &[f64],
        charge: &mut impl FnMut() -> Option<()>,
    ) -> Option<Vec<f64>> {
        charge()?;

        let mut rhs = vec![0.; self.scales.len()];

        for (i, (_, eq)) in model.equalities.iter().enumerate() {
            rhs[model.n + i] = -eq.iter().map(|&(j, a)| x[j] * a).sum::<f64>();
        }

        self.solve(&mut rhs, charge)?;
        let mut z: Vec<_> = x.iter().zip(rhs).map(|(v, d)| v + d).collect();
        z[0] = 0.;
        let mut head = 0_f64;

        for cone in &model.cones {
            let u = cone.evaluate(&z);
            head = head.max(dot(u, u).sqrt());
        }
        z[0] = head;
        Some(z)
    }

    // The normal equations eventually lose accuracy near an active face.
    // Weight corrections by head price so nearly inactive cones stay
    // nearly inactive. Then put each head on the boundary
    // and normalize the common epigraph price.
    fn reprice(
        &mut self,
        model: &mut Model,
        y: &[f64],
        s: &[Axis],
        charge: &mut impl FnMut() -> Option<()>,
    ) -> Option<(Vec<f64>, Vec<Axis>)> {
        charge()?;

        let mut rhs = vec![0.; model.n + y.len()];
        rhs[0] = 1.;

        for (c, &price) in model.cones.iter_mut().zip(s) {
            for a in &mut c.columns {
                a.scaled = a.values.map(|v| v * price[0].sqrt());
                rhs[a.index] -= dot(a.values, price);
            }
        }

        for ((_, eq), &v) in model.equalities.iter().zip(y) {
            for &(j, a) in eq {
                rhs[j] -= v * a;
            }
        }
        self.assemble(model)?;
        self.solve(&mut rhs, charge)?;

        let mut prices = s.to_vec();
        let mut total = 0.;

        for (c, price) in model.cones.iter().zip(&mut prices) {
            let weight = price[0];

            for a in &c.columns {
                for (u, v) in price.iter_mut().zip(a.values) {
                    *u += weight * v * rhs[a.index];
                }
            }

            price[0] = 0.;
            price[0] = dot(*price, *price).sqrt();
            total += price[0];
        }

        if !total.is_normal() {
            return None;
        }

        for price in &mut prices {
            for v in price {
                *v /= total;
            }
        }

        let lifted = y
            .iter()
            .zip(&rhs[model.n..])
            .map(|(v, d)| (v + d) / total)
            .collect();

        Some((lifted, prices))
    }
}

struct State {
    block: Block,
    w: Axis,
    z: Axis,
    v: Axis,
    rhs: Axis,
    dz: Axis,
    ds: Axis,
}

impl State {
    fn apply(&self, mut a: Axis, inverse: bool) -> Axis {
        transform(std::slice::from_ref(&self.block), &self.w, &mut a, inverse);
        a
    }
}

pub(in crate::pdlp) fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
    partial: &mut Option<(Point, kkt::Kkt)>,
) -> Option<Point> {
    // A failed polishing step must not discard an earlier verified
    // point. Preserve sub-tolerance progress for the timeout comparison.
    let _ = iterate(p, settings, start, used, partial);

    if !settings.cancelled()
        && !settings.expired(start)
        && partial
            .as_ref()
            .is_some_and(|(_, check)| check.worst() <= settings.tolerance)
    {
        return partial.take().map(|(point, _)| point);
    }
    None
}

fn iterate(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
    partial: &mut Option<(Point, kkt::Kkt)>,
) -> Option<()> {
    let expired = |n, finishing| trial_exhausted(settings, start.elapsed(), n, finishing);

    if expired(*used, false) {
        return None;
    }

    let mut model = Model::read(p)?;

    if expired(*used, false) {
        return None;
    }

    let mut newton = Newton::new(&model, settings.tolerance)?;
    let n = model.n;
    let count = model.cones.len();

    let mut x = vec![0.; n];

    let mut y = vec![0.; model.equalities.len()];

    // A strict primal and dual start exists by construction. The
    // common head dominates all offsets and the prices sum to one.
    let mut s = vec![[0.; DIM]; count];
    let mut state: Vec<_> = model
        .cones
        .iter()
        .map(|_| State {
            block: Block {
                cols: 0..DIM,
                eta: 1.,
            },
            w: [0.; DIM],
            v: [0.; DIM],
            z: [0.; DIM],
            rhs: [0.; DIM],
            dz: [0.; DIM],
            ds: [0.; DIM],
        })
        .collect();

    x[0] = 1.
        + model
            .cones
            .iter()
            .map(|a| dot(a.offset, a.offset).sqrt())
            .fold(0., f64::max);

    for (st, cone) in state.iter_mut().zip(&model.cones) {
        st.z = cone.evaluate(&x);
    }

    for a in &mut s {
        a[0] = 1. / count as f64;
    }

    let mut rhs = vec![0.; n + y.len()];
    let mut residual = vec![0.; rhs.len()];
    let mut products = kkt::Products::default();
    let mut finishing = false;
    let high_fill = newton.refinements == 1;
    let polish_limit = if high_fill { 1 } else { 4 };
    let mut polish = 0;

    for _ in 0..64 {
        let mut charge = || {
            if expired(*used, finishing) {
                return None;
            }

            *used += 1;
            settings.report(*used);
            Some(())
        };
        charge()?;

        let mut gap = 0.;

        residual.fill(0.);
        residual[0] = -1.;

        for ((st, cone), &price) in state.iter_mut().zip(&mut model.cones).zip(&s) {
            gap += dot(st.z, price);
            st.block.scale(&st.z, &price, &mut st.w)?;
            st.v = st.apply(price, false);

            if !st.v[0].is_normal()
                || st.v[0] * st.v[0] <= st.v[1..].iter().map(|x| x * x).sum::<f64>()
            {
                return None;
            }

            st.rhs = st.v.map(|v| -v);

            for a in &mut cone.columns {
                a.scaled = st.apply(a.values, true);
                residual[a.index] += dot(a.values, price);
            }
        }

        for (i, (_, eq)) in model.equalities.iter().enumerate() {
            for &(j, v) in eq {
                residual[j] += v * y[i];
                residual[n + i] -= v * x[j];
            }
        }
        // B = W⁻¹A. Eliminate the scaled slack and price updates,
        // solving [BᵀB Eᵀ; E 0] for (dx, -dy) with both right sides.
        newton.assemble(&model)?;

        let mut sigma = 0.;

        for correct in [false, true] {
            rhs.copy_from_slice(&residual);

            for (st, cone) in state.iter_mut().zip(&model.cones) {
                if correct {
                    st.block.center(
                        &st.v,
                        &st.dz,
                        &st.ds,
                        sigma * gap / count as f64,
                        &mut st.rhs,
                    );
                }
                for a in &cone.columns {
                    rhs[a.index] += dot(a.scaled, st.rhs);
                }
            }
            newton.solve(&mut rhs, &mut charge)?;

            let (mut ap, mut ad) = (1., 1.);

            for (st, cone) in state.iter_mut().zip(&model.cones) {
                st.dz.fill(0.);

                for a in &cone.columns {
                    for (z, v) in st.dz.iter_mut().zip(a.scaled) {
                        *z += v * rhs[a.index];
                    }
                }

                st.ds = std::array::from_fn(|k| st.rhs[k] - st.dz[k]);
                ap = st.block.limit(&st.v, &st.dz, ap);
                ad = st.block.limit(&st.v, &st.ds, ad);
            }

            if !correct {
                let affine: f64 = state
                    .iter()
                    .map(|st| {
                        (0..DIM)
                            .map(|k| (st.v[k] + ap * st.dz[k]) * (st.v[k] + ad * st.ds[k]))
                            .sum::<f64>()
                    })
                    .sum();
                sigma = (affine / gap).clamp(0., 1.).powi(3);
            } else {
                for (price, st) in s.iter().zip(&mut state) {
                    st.dz = st.apply(st.dz, false);
                    st.ds = st.apply(st.ds, true);
                    ap = st.block.limit(&st.z, &st.dz, ap);
                    ad = st.block.limit(price, &st.ds, ad);
                }

                for (u, &du) in x.iter_mut().zip(&rhs) {
                    *u += FRACTION * ap * du;
                }

                for (v, &dv) in y.iter_mut().zip(&rhs[n..]) {
                    *v -= FRACTION * ad * dv;
                }

                for (price, st) in s.iter_mut().zip(&mut state) {
                    let dz = st.dz;

                    for (u, du) in st.z.iter_mut().zip(dz) {
                        *u += FRACTION * ap * du;
                    }

                    for (u, du) in price.iter_mut().zip(st.ds) {
                        *u += FRACTION * ad * du;
                    }
                }
            }
        }

        let scale = 1. + x[0].abs();

        // Use the previous complementarity to decide when to reconstruct
        // a candidate. Only the original equations can establish optimality.
        if gap < 256. * settings.tolerance.max(1e-9) * scale {
            let mut consider = |point: Point| {
                let check = kkt::evaluate(p, &point.x, &point.y, &mut products);

                if check.worst().is_finite()
                    && partial.as_ref().is_none_or(|(_, old)| {
                        check.worst() < old.worst()
                            && (old.worst() > settings.tolerance || check.gap <= old.gap)
                    })
                {
                    *partial = Some((point, check));
                }
                check.worst()
            };
            let error = consider(model.recover(p, &x, &y, &s));

            // Repricing needs another numeric factorization. When that
            // is expensive, reserve it for a nearly closed gap with
            // residuals still outside the requested tolerance.
            if (!high_fill || (error > settings.tolerance && gap < 4. * settings.tolerance * scale))
                && let Some((new_y, new_s)) = newton.reprice(&mut model, &y, &s, &mut charge)
                && consider(model.recover(p, &x, &new_y, &new_s)) > settings.tolerance
                && let Some(projected) = newton.project(&model, &x, &mut charge)
            {
                consider(model.recover(p, &projected, &new_y, &new_s));
            }
            if let Some((_, best)) = partial
                && best.worst() <= settings.tolerance
            {
                // Prices on a curved face can converge more slowly than
                // the objective. Keep a few extra steps within budget.
                if polish == polish_limit || best.worst() <= 1e-14 || expired(*used, false) {
                    return Some(());
                }
                polish += 1;
            }
        }
        finishing = gap < 0.01 * scale;
    }
    None
}
