//! Sparse infeasible-start predictor-corrector for linear objectives with
//! affine Lorentz cones, ranged rows and bounds. Keep equality prices free
//! and factor the augmented system to avoid forming a dense normal matrix.

mod copies;
mod prices;

use super::super::{
    Point,
    conic::{
        dense::{Block, transform},
        trial_exhausted,
    },
    kkt,
};
use super::interior::sparse::Pattern;
use super::{
    Factorization, Instant, MAX_REFINEMENT_VALUES, Problem, Settings, SparseColMat,
    SymbolicCholesky, SymmetricOrdering, Upper,
};
use copies::Copies;
pub(in crate::pdlp) use prices::solve_with_origin;

// Static regularization in equilibrated coordinates. Only increase it
// after a rejected factorization, and refine against the unshifted system.
const RIDGE: f64 = 1e-8;
const MAX_SYSTEM: usize = 600_000;
const MAX_COEFFICIENTS: usize = 2_000_000;

// An axis represents a row of Gx + h = z or Ex + h = 0. Indices after
// the original rows refer to identity rows for variable bounds.
struct Axis {
    source: usize,
    weight: f64,
    offset: f64,
}

struct Model {
    axes: Vec<Axis>,
    zero_columns: Vec<usize>,
    blocks: Vec<Block>,
    scales: Vec<f64>,
    // The nonnegative orthant follows the Lorentz cones and precedes equalities.
    linear: core::ops::Range<usize>,
}

impl Model {
    fn new(p: &Problem) -> Option<(Self, SparseColMat<u32, f64>)> {
        let n = p.num_vars();
        let m = p.num_rows();

        // Bound symbolic work before allocating the KKT sparsity pattern.
        if n == 0
            || p.cones().is_empty()
            || p.quadratic().is_some()
            || n.saturating_add(m) > MAX_SYSTEM
            || p.constraints().nnz() > MAX_COEFFICIENTS
        {
            return None;
        }
        let mut entries = 2 * p.constraints().nnz() + 2 * n;
        let mut axes = Vec::new();
        let mut blocks = Vec::new();

        for cone in p.cones() {
            let start = axes.len();
            let dim = cone.rows().len();
            entries = entries.checked_add(dim.checked_mul(dim - 1)? / 2)?;

            if entries > MAX_REFINEMENT_VALUES {
                return None;
            }

            axes.extend(cone.rows().zip(cone.offset()).map(|(i, &offset)| Axis {
                source: i,
                weight: 1.,
                offset,
            }));
            blocks.push(Block {
                cols: start..axes.len(),
                eta: 1.,
            });
        }

        let linear_start = axes.len();
        let mut equalities = Vec::new();

        for (base, bounds) in [(0, p.row_bounds()), (m, p.var_bounds())] {
            for (i, (&lo, &hi)) in bounds.lower().iter().zip(bounds.upper()).enumerate() {
                let source = base + i;

                if lo == hi {
                    equalities.push(Axis {
                        source,
                        weight: 1.,
                        offset: -lo,
                    });
                    continue;
                }
                for (weight, offset) in [(1., -lo), (-1., hi)] {
                    if offset.is_finite() {
                        axes.push(Axis {
                            source,
                            weight,
                            offset,
                        });
                    }
                }
            }
        }
        let linear = linear_start..axes.len();
        axes.extend(equalities);
        let mut upper = Upper::<u32>::new(n + axes.len(), entries);

        let mut scales = vec![0_f64; n];

        for _ in 0..n {
            upper.diagonal(-RIDGE);
        }

        // Normalize a whole cone at once. Append the triangle of W²
        // after each column's coefficients, leaving its pattern fixed.
        let fixed_zero =
            |j: usize| p.var_bounds().lower()[j] == 0. && p.var_bounds().upper()[j] == 0.;

        let mut zero_columns = Vec::new();
        let mut start = 0;

        for end in blocks
            .iter()
            .map(|b| b.cols.end)
            .chain(linear_start + 1..=axes.len())
        {
            let cone = start < linear_start;
            let mut norm = 0_f64;

            for a in &axes[start..end] {
                norm = norm.max(a.offset.abs());

                if a.source < m {
                    // A fixed zero does not contribute to any cone
                    // coordinate, even when its coefficient dominates.
                    let (ids, vals) = p.constraints().row(a.source);

                    for (&j, &v) in ids.iter().zip(vals) {
                        if !cone || !fixed_zero(j as usize) {
                            norm = norm.max(v.abs());
                        }
                    }
                } else {
                    norm = norm.max(1.);
                }
            }
            if norm == 0. {
                norm = 1.;
            }
            if !norm.recip().is_finite() {
                return None;
            }
            for (k, a) in axes[start..end].iter_mut().enumerate() {
                a.weight /= norm;
                a.offset /= norm;

                if a.source < m {
                    let (cols, vals) = p.constraints().row(a.source);

                    for (&j, &v) in cols.iter().zip(vals) {
                        let j = j as usize;

                        if cone && fixed_zero(j) {
                            zero_columns.push(j);
                            continue;
                        }

                        let value = a.weight * v;
                        upper.push(j, value);
                        scales[j] = scales[j].max(value.abs());
                    }
                } else {
                    let j = a.source - m;
                    upper.push(j, a.weight);
                    scales[j] = scales[j].max(a.weight.abs());
                }
                for i in 0..k {
                    upper.push(n + start + i, 0.);
                }
                upper.diagonal(RIDGE);
            }
            start = end;
        }

        for (j, scale) in scales.iter().enumerate() {
            if !scale.is_normal() || !(p.objective()[j] / scale).is_finite() {
                return None;
            }
        }

        for (&j, v) in upper.rows[n..].iter().zip(&mut upper.values[n..]) {
            if let Some(scale) = scales.get(j as usize) {
                *v /= scale;
            }
        }

        Some((
            Self {
                axes,
                zero_columns,
                blocks,
                scales,
                linear,
            },
            upper.finish(),
        ))
    }

    fn recover(&self, x: &[f64], y: &[f64], point: &mut Point) {
        for ((u, v), d) in point.x.iter_mut().zip(x).zip(&self.scales) {
            *u = v / d;
        }

        // Preserve the exact bound before checking the original cones.
        for &j in &self.zero_columns {
            point.x[j] = 0.;
        }

        point.y.fill(0.);

        for (a, v) in self.axes.iter().zip(y) {
            if let Some(price) = point.y.get_mut(a.source) {
                *price += a.weight * v;
            }
        }
    }
}

// Supernodes normally merge across structural zeros to amortize dense
// products. If a reduced system still exceeds the fill limit, allow only
// small merges with few zeros. Check the same limit before allocating.
fn compact_factor(
    matrix: &SparseColMat<u32, f64>,
    max_values: usize,
) -> Option<SymbolicCholesky<u32>> {
    use super::{CholeskySymbolicParams, Side, factorize_symbolic_cholesky};

    let mut params = CholeskySymbolicParams::default();
    params.supernodal_params.relax = Some(&[(4, 0.25), (16, 0.1)]);

    let symbolic = factorize_symbolic_cholesky(
        matrix.symbolic(),
        Side::Upper,
        SymmetricOrdering::Amd,
        params,
    )
    .ok()?;

    (symbolic.len_val() <= max_values).then_some(symbolic)
}

struct Newton {
    matrix: SparseColMat<u32, f64>,
    signs: Vec<i8>,
    factor: Factorization<u32>,
    pattern: Option<Pattern>,
    ridge: f64,
}

impl Newton {
    // [ -δI   Gᵀ     Eᵀ ] [dx]   [c - Gᵀs - Eᵀy]
    // [  G   W²+δI    0 ] [ds] = [z - Gx - h + W r]
    // [  E    0      δI ] [dy]   [-Ex - h]
    // W² = η²(2wwᵀ - diag(1,-I)). The same factors serve both steps.
    fn update(
        &mut self,
        model: &Model,
        w: &[f64],
        z: &[f64],
        y: &[f64],
        scratch: &mut [f64],
        charge: &mut impl FnMut() -> Option<()>,
    ) -> Option<()> {
        let n = model.scales.len();

        for block in &model.blocks {
            let eta2 = block.eta * block.eta;
            let first = block.cols.start;

            for j in block.cols.clone() {
                let end = self.matrix.col_range(n + j).end;
                let vals = &mut self.matrix.val_mut()[end - 1 - (j - first)..end];

                for (v, &wi) in vals.iter_mut().zip(&w[first..=j]) {
                    *v = 2. * eta2 * w[j] * wi;
                }
                vals[j - first] += if j == first { -eta2 } else { eta2 };
                vals[j - first] += self.ridge;
            }
        }

        for i in model.linear.clone() {
            if z[i] <= 0. || y[i] <= 0. {
                return None;
            }

            let diag = self.matrix.col_range(n + i).end - 1;
            self.matrix.val_mut()[diag] = z[i] / y[i] + self.ridge;
        }

        if self.matrix.val().iter().any(|v| !v.is_finite()) {
            return None;
        }

        while self.refactor(scratch).is_none() {
            if self.ridge >= 1e-6 {
                return None;
            }

            charge()?;

            let next = 10. * self.ridge;

            for (j, &sign) in self.signs.iter().enumerate() {
                let diag = self.matrix.col_range(j).end - 1;
                self.matrix.val_mut()[diag] += (next - self.ridge) * f64::from(sign);
            }
            self.ridge = next;
        }
        Some(())
    }

    fn refactor(&mut self, scratch: &mut [f64]) -> Option<()> {
        if let Some(plan) = &self.pattern {
            plan.factor_cones(&mut self.factor, &self.matrix, &self.signs, scratch)
        } else {
            self.factor.refactor(&self.matrix, Some(&self.signs)).ok()
        }
    }

    fn solve(
        &mut self,
        rhs: &mut [f64],
        tolerance: f64,
        charge: &mut impl FnMut() -> Option<()>,
    ) -> Option<()> {
        if tolerance > self.ridge && self.ridge == RIDGE {
            self.factor.solve_in_place(rhs);
            return rhs.iter().all(|v| v.is_finite()).then_some(());
        }

        let b = rhs.to_vec();
        self.factor.solve_in_place(rhs);

        let mut r = b.clone();
        let tolerance = 1e-10 * (1. + b.iter().map(|v| v.abs()).fold(0., f64::max));

        for _ in 0..2 {
            r.copy_from_slice(&b);

            for (j, &x) in rhs.iter().enumerate() {
                r[j] += self.ridge * f64::from(self.signs[j]) * x;

                for k in self.matrix.col_range(j) {
                    let i = self.matrix.row_idx()[k] as usize;
                    let a = self.matrix.val()[k];
                    r[i] -= x * a;

                    if i != j {
                        r[j] -= rhs[i] * a;
                    }
                }
            }

            if r.iter().all(|v| v.abs() <= tolerance) {
                break;
            }

            charge()?;

            self.factor.solve_in_place(&mut r);

            for (v, d) in rhs.iter_mut().zip(&r) {
                *v += d;
            }
        }

        rhs.iter().all(|v| v.is_finite()).then_some(())
    }
}

const CHECK_INTERVAL: usize = 4;
const FINISHING_ERROR: f64 = 1e-2;

#[derive(Default)]
struct ProjectionProgress {
    previous: Option<f64>,
    contracting: bool,
}

impl ProjectionProgress {
    // Compare full original-model checks at equal Newton intervals. Early
    // gap screens can trigger additional checks between these checkpoints.
    fn observe(&mut self, checkpoint: bool, feasibility: f64, error: f64) {
        if checkpoint {
            self.contracting = self
                .previous
                .replace(error)
                .is_some_and(|e| 2. * error <= e);
        }

        self.contracting &= feasibility < FINISHING_ERROR && error < FINISHING_ERROR.sqrt();
    }

    fn exhausted(
        &self,
        settings: &Settings,
        elapsed: std::time::Duration,
        used: u64,
        finishing: bool,
    ) -> bool {
        if !self.contracting || !finishing {
            return trial_exhausted(settings, elapsed, used, finishing || self.contracting);
        }

        // Halve the time reserve again while the full residual is falling.
        // Leave the iteration reserve and cancellation checks unchanged.
        used >= settings.iteration_limit / 2
            || settings.cancelled()
            || settings
                .time_limit
                .is_some_and(|limit| elapsed >= limit - limit / 8)
    }
}

fn solve(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
    partial: &mut Option<(Point, kkt::Kkt)>,
) -> Option<Point> {
    trial(p, settings, start, used, partial, false)
}

fn trial(
    p: &Problem,
    settings: &Settings,
    start: Instant,
    used: &mut u64,
    partial: &mut Option<(Point, kkt::Kkt)>,
    priceable_origin: bool,
) -> Option<Point> {
    let expired = |n, finishing| trial_exhausted(settings, start.elapsed(), n, finishing);

    if expired(*used, false) {
        return None;
    }

    // Prefer a scalar copy chain above the size limit. If this fails,
    // a bounded expansion of homogeneous definitions may still fit.
    let stop = || expired(*used, false);
    let oversized = p.num_vars().saturating_add(p.num_rows()) > MAX_SYSTEM;
    let mut reduction = if oversized && let Some(scalar) = Copies::reduce(p, stop) {
        Some(scalar)
    } else {
        Copies::condense(p, stop)
    };

    if expired(*used, false) {
        return None;
    }

    // Substitution can cancel every occurrence of a free column.
    // In that case the reduced model has no scaling for that variable.
    let reduced = reduction.as_ref().and_then(|(q, _)| Model::new(q));
    let (mut model, matrix) = if let Some(system) = reduced {
        system
    } else {
        reduction = None;

        if expired(*used, false) {
            return None;
        }

        Model::new(p)?
    };

    if expired(*used, false) {
        return None;
    }

    let q = reduction.as_ref().map_or(p, |(q, _)| q);
    let n = q.num_vars();
    let offset = q.offset();
    let cost: Vec<_> = q
        .objective()
        .iter()
        .zip(&model.scales)
        .map(|(c, d)| q.sense().sign() * c / d)
        .collect();

    // The Newton matrix now owns the scaled coefficients. Release
    // the reduced model before allocating the symbolic factor.
    let mut copies = reduction.map(|(_, copies)| copies);
    let m = model.axes.len();
    let linear = model.linear.clone();
    let cone_len = linear.end;
    let block_count = (model.blocks.len() + linear.len()) as f64;
    let symbolic = Factorization::symbolic(&matrix, MAX_REFINEMENT_VALUES, SymmetricOrdering::Amd)
        .ok()
        .or_else(|| {
            if copies.is_none() || expired(*used, false) {
                return None;
            }

            compact_factor(&matrix, MAX_REFINEMENT_VALUES)
        })?;

    // When projected setup has used half this trial's initial budget,
    // a known feasible origin can still be priced without the factor.
    if priceable_origin
        && copies.is_some()
        && settings
            .time_limit
            .is_some_and(|t| start.elapsed() >= t / 4)
    {
        return None;
    }

    let (factor, pattern) = Pattern::for_cones(symbolic, &matrix, MAX_REFINEMENT_VALUES, stop)?;

    let mut signs = vec![1; n + m];
    signs[..n].fill(-1);

    let mut newton = Newton {
        matrix,
        factor,
        pattern,
        signs,
        ridge: RIDGE,
    };

    let mut x = vec![0.; n];

    let mut y = vec![0.; m];

    let mut z = vec![0.; cone_len];

    for b in &model.blocks {
        z[b.cols.start] = 1.;
        y[b.cols.start] = 1.;
    }

    z[linear.clone()].fill(1.);
    y[linear.clone()].fill(1.);

    let mut residual = vec![0.; n + m];

    let mut step = vec![0.; n + m];

    let mut dz = vec![0.; cone_len];

    let mut ds = vec![0.; cone_len];

    let mut w = vec![0.; linear.start];

    let mut v = vec![0.; linear.start];

    let mut rhs = vec![0.; linear.start];
    let mut point = Point::zero(p);
    let mut products = kkt::Products::default();
    let mut finishing = false;
    let mut progress = ProjectionProgress::default();
    let projected = oversized && copies.is_some();

    // The projected factor already fits. Without a feasible origin to
    // price, give it the same time reserve as a finishing Newton trial.
    let extend = projected && !priceable_origin;

    for iteration in 0..64 {
        let stop = |n| progress.exhausted(settings, start.elapsed(), n, finishing || extend);
        let mut charge = || {
            if stop(*used) {
                return None;
            }

            *used += 1;
            settings.report(*used);
            Some(())
        };
        charge()?;

        for b in &mut model.blocks {
            b.scale(&z, &y, &mut w)?;
        }

        let gap: f64 = z.iter().zip(&y).map(|(a, b)| a * b).sum();

        if !gap.is_finite() || gap <= 0. {
            return None;
        }

        v.copy_from_slice(&y[..linear.start]);
        transform(&model.blocks, &w, &mut v, false);
        residual[..n].copy_from_slice(&cost);

        for (i, a) in model.axes.iter().enumerate() {
            let mut r = z.get(i).copied().unwrap_or(0.) - a.offset;

            for k in newton.matrix.col_range(n + i) {
                let j = newton.matrix.row_idx()[k] as usize;

                if j >= n {
                    break;
                }

                let value = newton.matrix.val()[k];
                residual[j] -= y[i] * value;
                r -= x[j] * value;
            }
            residual[n + i] = r;
        }

        newton.update(&model, &w, &z, &y, &mut step, &mut charge)?;

        let mut mu = 0.;

        for correct in [false, true] {
            if stop(0) {
                return None;
            }

            for (r, value) in rhs.iter_mut().zip(&v) {
                *r = -value;
            }
            if correct {
                for b in &model.blocks {
                    b.center(&v, &dz, &ds, mu, &mut rhs);
                }
            }
            transform(&model.blocks, &w, &mut rhs, false);
            step.copy_from_slice(&residual);

            for (a, r) in step[n..].iter_mut().zip(&rhs) {
                *a += r;
            }

            // For a nonnegative coordinate W² = z / y. The scaled
            // predictor products cancel in the corrector.
            for i in linear.clone() {
                step[n + i] -= z[i];

                if correct {
                    step[n + i] += (mu - dz[i] * ds[i]) / y[i];
                }
            }

            newton.solve(&mut step, settings.tolerance, &mut charge)?;
            ds.copy_from_slice(&step[n..n + cone_len]);

            for (i, d) in dz.iter_mut().enumerate() {
                *d = -residual[n + i];

                for k in newton.matrix.col_range(n + i) {
                    let j = newton.matrix.row_idx()[k] as usize;

                    if j >= n {
                        break;
                    }

                    *d += newton.matrix.val()[k] * step[j];
                }
            }

            let (mut ap, mut ad) = (1., 1.);

            for b in &model.blocks {
                ap = b.limit(&z, &dz, ap);
                ad = b.limit(&y, &ds, ad);
            }

            for i in linear.clone() {
                if -ap * dz[i] >= z[i] && dz[i] < 0. {
                    ap = ap.min(-z[i] / dz[i]);
                }
                if -ad * ds[i] >= y[i] && ds[i] < 0. {
                    ad = ad.min(-y[i] / ds[i]);
                }
            }

            if !correct {
                let affine: f64 = (0..cone_len)
                    .map(|i| (z[i] + ap * dz[i]) * (y[i] + ad * ds[i]))
                    .sum();
                mu = (affine / gap).clamp(0., 1.).powi(3) * gap / block_count;
                transform(&model.blocks, &w, &mut dz, true);
                transform(&model.blocks, &w, &mut ds, false);
            } else {
                for (x, d) in x.iter_mut().zip(&step) {
                    *x += 0.99 * ap * d;
                }

                for (z, d) in z.iter_mut().zip(&dz) {
                    *z += 0.99 * ap * d;
                }

                for (y, d) in y.iter_mut().zip(&step[n..]) {
                    *y += 0.99 * ad * d;
                }
            }
        }

        // Screen far-away iterates using complementarity. This only
        // controls the cost of checking, never acceptance or the tolerance.
        let checkpoint = iteration % CHECK_INTERVAL == CHECK_INTERVAL - 1;

        if !finishing && !checkpoint && !expired(*used, false) {
            let objective = x.iter().zip(&cost).map(|(v, c)| v * c).sum::<f64>();

            if gap > 1e-3 * (1. + objective.abs() + offset.abs()) {
                continue;
            }
        }

        if let Some(copies) = &mut copies {
            model.recover(&x, &y, &mut copies.point);
            copies.recover(p, &mut point);
        } else {
            model.recover(&x, &y, &mut point);
        }

        let check = kkt::evaluate(p, &point.x, &point.y, &mut products);
        let error = check.worst();

        if !error.is_finite() || settings.expired(start) {
            return None;
        }
        if error <= settings.tolerance {
            return Some(point);
        }
        finishing = error < FINISHING_ERROR;

        if projected {
            progress.observe(checkpoint, check.primal.max(check.dual), error);
        }

        if partial.as_ref().is_none_or(|(_, old)| error < old.worst()) {
            *partial = Some((point.clone(), check));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, SecondOrderCone};
    use std::time::Duration;

    #[test]
    fn origin_trial_preserves_the_direct_path_without_a_feasible_alternative() {
        let p = Problem::minimize(
            vec![1., 0., 0., 0., 0., 0.],
            Csr::from_triplets(
                7,
                6,
                (0..5)
                    .flat_map(|i| [(i, i, 1.), (i, i + 1, -1.)])
                    .chain([(6, 5, 1.)]),
            )
            .unwrap(),
            Bounds::new(
                vec![0., 0., 0., 0., 0., f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![0., 0., 0., 0., 0., f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::free(6),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(5, vec![1., 0.]).unwrap()])
        .unwrap();

        let settings = Settings {
            tolerance: 1e-8,
            time_limit: Some(Duration::from_secs(12)),
            ..Settings::default()
        };

        let start = Instant::now() - Duration::from_secs(4);
        let mut used = 0;
        assert!(trial(&p, &settings, start, &mut used, &mut None, true).is_none());
        assert_eq!(used, 0);

        let point = trial(&p, &settings, start, &mut used, &mut None, false).unwrap();
        let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
        assert!(check.worst() <= settings.tolerance);
        assert!((check.primal_objective + 1.).abs() < 1e-7);
        assert!(used > 0);
    }

    #[test]
    fn only_a_contracting_projection_can_use_more_of_the_time_reserve() {
        let control = crate::Control::new();
        let settings = Settings {
            iteration_limit: 64,
            time_limit: Some(Duration::from_millis(800)),
            control: Some(control.clone()),
            ..Settings::default()
        };

        let stopped = |p: &ProjectionProgress, ms, used, finishing| {
            p.exhausted(&settings, Duration::from_millis(ms), used, finishing)
        };

        let mut progress = ProjectionProgress::default();
        // A projected factor can use three quarters of the wall time
        // before any checkpoint. It gets no extra iterations.
        assert!(!stopped(&progress, 599, 18, true));
        assert!(stopped(&progress, 600, 18, true));
        assert!(stopped(&progress, 300, 32, true));

        progress.observe(true, 0.001, 0.25);
        progress.observe(false, 0.001, 0.09);
        assert!(stopped(&progress, 400, 18, false));
        progress.observe(true, 0.001, 0.06);
        assert!(!stopped(&progress, 400, 18, false));
        assert!(stopped(&progress, 600, 18, false));
        progress.observe(true, 0.001, 0.005);
        assert!(!stopped(&progress, 699, 18, true));
        assert!(stopped(&progress, 700, 18, true));
        assert!(stopped(&progress, 600, 32, true));

        progress.observe(true, 0.001, 0.0049);
        assert!(stopped(&progress, 600, 18, true));
        progress.observe(true, 0.001, 0.002);
        assert!(!stopped(&progress, 600, 18, true));
        control.cancel();
        assert!(stopped(&progress, 0, 0, true));
    }

    #[test]
    fn compact_factor_respects_the_budget_and_solves_the_original_matrix() {
        // Sparse columns adjoin a dense core. Merging them can require
        // padded zeros in the factor even though the input is unchanged.
        let n = 384;
        let mut upper = Upper::<u32>::new(n, n * n / 2);

        let mut rhs = vec![2.; n];

        for j in 0..n {
            for i in 0..j {
                if i < n / 2 && i + n / 2 != j && j != i + 1 {
                    continue;
                }

                let a = 1. / n as f64;
                upper.push(i, a);
                rhs[i] += a;
                rhs[j] += a;
            }

            upper.diagonal(2.);
        }

        let matrix = upper.finish();
        let limit = Factorization::analyze(&matrix, n * n).unwrap().values.len() - 1;
        let mut factor = Factorization::allocate(compact_factor(&matrix, limit).unwrap());
        assert!(compact_factor(&matrix, factor.values.len() - 1).is_none());
        factor.refactor(&matrix, None).unwrap();
        factor.solve_in_place(&mut rhs);

        assert!(rhs.iter().all(|v| (v - 1.).abs() < 1e-12));
    }

    #[test]
    fn fixed_column_and_ranged_row_recover_signed_prices() {
        // min t ± u, t + 2 >= ||(x, 3, 4, 0, 0)||, x = 0, 1 <= u <= 4.
        for sign in [1., -1.] {
            let mut low = vec![f64::NEG_INFINITY; 7];
            let mut high = vec![f64::INFINITY; 7];
            low[0] = 1.;
            high[0] = 4.;
            let p = Problem::minimize(
                vec![1., sign, 0.],
                Csr::from_triplets(7, 3, [(0, 1, 1.), (1, 0, 1.), (2, 2, 1.)]).unwrap(),
                Bounds::new(low, high).unwrap(),
                Bounds::new(
                    vec![f64::NEG_INFINITY, 0., 0.],
                    vec![f64::INFINITY, 10., 0.],
                )
                .unwrap(),
            )
            .unwrap()
            .with_cones(vec![
                SecondOrderCone::new(1, vec![2., 0., 3., 4., 0., 0.]).unwrap(),
            ])
            .unwrap();

            let settings = Settings {
                tolerance: 1e-9,
                ..Settings::default()
            };

            let mut used = 0;
            let point = solve(&p, &settings, Instant::now(), &mut used, &mut None).unwrap();
            assert!((point.x[0] - 3.).abs() < 1e-7);
            assert!((point.x[1] - if sign > 0. { 1. } else { 4. }).abs() < 1e-7);
            assert!((point.y[0] - sign).abs() < 1e-7);
            assert!((point.y[1] - 1.).abs() < 1e-7);
            assert!((point.y[3] + 0.6).abs() < 1e-5);
            assert!((point.y[4] + 0.8).abs() < 1e-5);
        }
    }

    #[test]
    fn zero_bound_removes_a_large_coefficient_from_cone_scaling() {
        let p = Problem::minimize(
            vec![1., 7., 0.],
            Csr::from_triplets(4, 3, [(0, 2, 1.), (1, 0, 1.), (2, 1, 1e60), (2, 2, 1.)]).unwrap(),
            Bounds::new(
                vec![3., f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![3., f64::INFINITY, f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, 0., f64::NEG_INFINITY],
                vec![f64::INFINITY, 0., f64::INFINITY],
            )
            .unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(1, vec![0., 0., 4.]).unwrap()])
        .unwrap();

        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };

        let mut used = 0;
        let point = solve(&p, &settings, Instant::now(), &mut used, &mut None).unwrap();
        assert_eq!(point.x[1], 0.);
        assert!((point.x[0] - 5.).abs() < 1e-7);
        assert!((point.x[2] - 3.).abs() < 1e-7);
        assert!((point.y[0] - 0.6).abs() < 1e-4);
        assert!((point.y[1] - 1.).abs() < 1e-7);
        assert!((point.y[3] + 0.8).abs() < 1e-4);
    }

    #[test]
    fn infeasible_trial_reserves_fallback_budget_and_obeys_deadline() {
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(3, 1, [(1, 0, 1.), (2, 0, 1.)]).unwrap(),
            Bounds::free(3),
            Bounds::at_least(vec![1.]).unwrap(),
        )
        .unwrap()
        .with_cones(vec![SecondOrderCone::new(0, vec![1., 0., 0.]).unwrap()])
        .unwrap();

        let mut settings = Settings {
            iteration_limit: 64,
            ..Settings::default()
        };

        let mut used = 0;
        let mut partial = None;
        assert!(solve(&p, &settings, Instant::now(), &mut used, &mut partial).is_none());
        assert!((1..=32).contains(&used));

        if let Some((_, check)) = partial {
            assert!(check.worst() > settings.tolerance);
        }

        settings.time_limit = Some(Duration::ZERO);
        used = 0;
        assert!(solve(&p, &settings, Instant::now(), &mut used, &mut None).is_none());
        assert_eq!(used, 0);
    }
}
