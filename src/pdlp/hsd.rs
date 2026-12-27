//! Homogeneous self-dual PDHG for linear programs.
//!
//! This follows H-PDLP (Lu and Tang, arXiv:2610.17695). The LP
//! `min cᵀx` subject to `ℓc ≤ Ax ≤ uc` and `ℓv ≤ x ≤ uv` is embedded with
//! two extra scalars in the self-dual system `z ∈ K`, `Qz ∈ K*`, where
//! `z = (τ, x, α, y)`, `K = K[ℓv, uv] × K[ℓc, uc]*` and the box cone
//! `K[ℓ, u]` is the closure of `{(τ, x) : τ > 0, ℓτ ≤ x ≤ uτ}`. A solution
//! with `τ > 0` scales to a primal-dual optimum. One with `τ = 0` and a
//! positive relaxed gap `κ` holds a Farkas ray or an improving recession
//! direction. PDHG on this system converges whatever the LP's outcome.
//!
//! A step costs one product with `A`, one with `Aᵀ` and two scalar root
//! finds. The dual step projects onto the dual box cone through the Moreau
//! identity, and the primal step is implicit in `τ`. Restarts, the primal
//! weight and the stopping tests follow the reference implementation at
//! <https://github.com/MIT-Lu-Lab/H-PDLP>. A reported certificate passes
//! [`Certificate::verify`] and an optimal point passes the residual checks
//! of the PDHG path.

#[cfg(not(target_family = "wasm"))]
use std::time::Instant;

#[cfg(target_family = "wasm")]
use web_time::Instant;

use super::certificate::{self, Certificate};
use super::kkt::{self, Kkt, Products};
use super::scaling::{self, Scaling};
use super::{Point, Residuals, STEP_SAFETY, Settings, Solution, Status, presolve};
use crate::problem::{Bounds, Problem};
use crate::sparse::Csr;

/// Fraction of `1/σ` used as the step `μ` of `τ`, as in the reference code.
const HOMOGENEOUS_STEP: f64 = 0.99;
/// Steps between restart and termination checks.
const CHECK_EVERY: u64 = 200;
/// Maximum pivots for the open-box feasibility search.
const OPEN_PHASE_PIVOTS: u64 = 32_768;
/// Relative tolerance and iteration cap of the scalar root finds.
const NEWTON_TOLERANCE: f64 = 1e-6;
const NEWTON_ITERATIONS: u32 = 100;
const SUFFICIENT_DECAY: f64 = 0.2;
const NECESSARY_DECAY: f64 = 0.5;
const ARTIFICIAL_RESTART: f64 = 0.36;
const PID_PROPORTIONAL: f64 = 0.97;
const PID_INTEGRAL: f64 = 0.05;
const PID_SMOOTHING: f64 = 0.3;
/// Suspend weight updates once this share of `τ + κ` is the gap `κ`.
const CERTIFICATE_GATE: f64 = 0.9;
/// Optimality is only tested while `κ` is below this share.
const OPTIMALITY_GATE: f64 = 0.5;
/// A candidate ray goes to the exact check when its relative residual,
/// measured as in the paper's eq. 67, is at most this. The paper accepts
/// at 1e-9 or 1e-10; here the f64 check in [`Certificate::verify`] decides.
const RAY_SCREEN: f64 = 1e-6;

/// A point of the embedding: `(τ, x)` in the primal box cone and `(α, y)` in
/// the dual cone of the row box cone.
#[derive(Debug, Clone, PartialEq)]
struct Homogeneous {
    tau: f64,
    x: Vec<f64>,
    alpha: f64,
    y: Vec<f64>,
}

impl Homogeneous {
    /// The paper's practical anchor `(1, 0, 1, 0)`.
    fn anchor(cols: usize, rows: usize) -> Self {
        Self {
            tau: 1.0,
            x: vec![0.0; cols],
            alpha: 1.0,
            y: vec![0.0; rows],
        }
    }

    fn scale(&mut self, factor: f64) {
        self.tau *= factor;
        self.alpha *= factor;
        self.x.iter_mut().for_each(|v| *v *= factor);
        self.y.iter_mut().for_each(|v| *v *= factor);
    }

    fn largest_block(&self) -> f64 {
        scaling::norm(&self.x)
            .max(scaling::norm(&self.y))
            .max(self.tau.abs())
            .max(self.alpha.abs())
    }
}

/// Primal step `η`, dual step `σ` and the step `μ` of `τ`. With
/// `ησ‖A‖² < 1` and `μσ < 1` the PDHG metric is positive definite.
#[derive(Debug, Clone, Copy)]
struct Steps {
    primal: f64,
    dual: f64,
    homogeneous: f64,
}

impl Steps {
    fn new(base: f64, weight: f64) -> Self {
        let dual = base * weight;

        Self {
            primal: base / weight,
            dual,
            homogeneous: HOMOGENEOUS_STEP * STEP_SAFETY / dual,
        }
    }
}

/// The last three roots of one scalar subproblem, oldest first.
#[derive(Debug, Clone, Copy)]
struct History([f64; 3]);

impl History {
    /// Continues a steady trend, else repeats the latest root.
    fn start(&self) -> f64 {
        let [oldest, previous, latest] = self.0;
        let (step, before) = (latest - previous, previous - oldest);
        let steady = step * before > 0.0
            && step.abs() <= 2.0 * before.abs()
            && before.abs() <= 2.0 * step.abs();

        if steady {
            (latest + step).max(0.0)
        } else {
            latest
        }
    }

    fn push(&mut self, root: f64) {
        self.0 = [self.0[1], self.0[2], root];
    }
}

/// Finds the root `s ≥ 0` of a nonincreasing piecewise affine `f`, or 0 if
/// `f(0) ≤ 0`. `evaluate(s)` returns `(f(s), −f'(s))`, and `−f' ≥ slope > 0`
/// everywhere. This is safeguarded Newton (Algorithm 1 of the paper, with
/// the reference code's bracket and stopping rule): the Newton point is
/// kept while it stays inside the bracket and at most halves the previous
/// move, and bisection is used otherwise. Returns the root and the number
/// of evaluations.
fn root(
    start: f64,
    slope: f64,
    reference: f64,
    mut evaluate: impl FnMut(f64) -> (f64, f64),
) -> (f64, u32) {
    let mut s = start.max(0.0);
    let (mut low, mut high, mut previous) = (0.0, f64::INFINITY, f64::INFINITY);

    for iteration in 0..NEWTON_ITERATIONS {
        let (value, derivative) = evaluate(s);

        if iteration == 0 {
            // The slope bound brackets the root on the side f points to.
            let bound = (s + value / slope).max(0.0);

            if value > 0.0 {
                high = bound;
            } else {
                low = bound;
            }
        }

        if value > 0.0 {
            low = s;
        } else {
            high = s;
        }

        let newton = (s + value / derivative).max(0.0);
        let next = if high.is_finite()
            && (!(low..=high).contains(&newton) || (newton - s).abs() > 0.5 * previous.abs())
        {
            previous = 0.5 * (high - low);
            low + previous
        } else {
            previous = newton - s;
            newton
        };

        let converged = (next - s).abs() <= NEWTON_TOLERANCE * next.abs() + 1e-14 * reference.abs();
        s = next;

        if converged || !s.is_finite() {
            return (s, iteration + 1);
        }
    }
    (s, NEWTON_ITERATIONS)
}

/// The finite part of the box `[ℓs, us]`, which is `[ℓ, u]` scaled by `s ≥ 0`.
fn scaled_box(lower: f64, upper: f64, s: f64) -> (f64, f64) {
    let lo = if lower.is_finite() {
        lower * s
    } else {
        f64::NEG_INFINITY
    };
    let hi = if upper.is_finite() {
        upper * s
    } else {
        f64::INFINITY
    };
    (lo, hi)
}

/// A coordinate with only zero or infinite bounds and no cost contributes
/// zero to both Newton sums. Preserve the order of the remaining terms
/// and use contiguous slices for denser systems.
fn scale_terms(
    lower: &[f64],
    upper: &[f64],
    limit: usize,
    priced: impl Fn(usize) -> bool,
) -> Option<Vec<usize>> {
    let nonzero = |v: f64| v != 0. && !v.is_infinite();
    let terms = (0..lower.len()).filter(|&j| nonzero(lower[j]) || nonzero(upper[j]) || priced(j));

    (terms.clone().count() <= limit).then(|| terms.collect())
}

/// The scale `s` of the Euclidean projection of `(t, v)` onto `K[ℓ, u]`,
/// which is `(s, clamp(v, ℓs, us))`, and the root find's evaluations. The
/// squared distance is 1-strongly convex in `s` with slope `1 + Σ b²` in
/// between kinks, where `b` is the bound a coordinate meets (eq. 37).
fn box_cone_scale(
    t: f64,
    v: &[f64],
    lower: &[f64],
    upper: &[f64],
    rows: Option<&[usize]>,
    start: f64,
) -> (f64, u32) {
    let rows = rows.filter(|_| start.is_finite() && v.iter().all(|v| v.is_finite()));

    root(start, 1.0, t, |s| {
        let (mut value, mut slope) = (t, 1.0);
        let mut add = |v: f64, lower: f64, upper: f64| {
            let (lo, hi) = scaled_box(lower, upper, s);
            let bound = if lower == upper || v > hi {
                upper
            } else if v < lo {
                lower
            } else {
                0.0
            };
            value += bound * v;
            slope += bound * bound;
        };

        if let Some(rows) = rows {
            for &i in rows {
                add(v[i], lower[i], upper[i]);
            }
        } else {
            for ((&v, &lower), &upper) in v.iter().zip(lower).zip(upper) {
                add(v, lower, upper);
            }
        }

        (value - s * slope, slope)
    })
}

/// The scaled LP that the embedding iterates on, in minimization form.
struct Embedding {
    a: Csr<f64>,
    at: Csr<f64>,
    cost: Vec<f64>,
    var_lower: Vec<f64>,
    var_upper: Vec<f64>,
    common_bounds: Option<(f64, f64)>,
    scale_columns: Option<Vec<usize>>,
    row_lower: Vec<f64>,
    row_upper: Vec<f64>,
    scale_rows: Option<Vec<usize>>,
}

impl Embedding {
    fn new(
        a: Csr<f64>,
        cost: Vec<f64>,
        vars: (Vec<f64>, Vec<f64>),
        rows: (Vec<f64>, Vec<f64>),
    ) -> Self {
        let uniform = |bounds: &[f64]| {
            let &first = bounds.first()?;

            bounds
                .iter()
                .all(|b| b.to_bits() == first.to_bits())
                .then_some(first)
        };
        let common_bounds = uniform(&vars.0).zip(uniform(&vars.1));

        // Row terms cost less than column terms, so gathering their
        // indices pays off only on sparser systems.
        let scale_columns = scale_terms(&vars.0, &vars.1, cost.len() / 2, |j| cost[j] != 0.);
        let scale_rows = scale_terms(&rows.0, &rows.1, rows.0.len() / 4, |_| false);

        Self {
            at: a.transpose(),
            a,
            cost,
            var_lower: vars.0,
            var_upper: vars.1,
            common_bounds,
            scale_columns,
            row_lower: rows.0,
            row_upper: rows.1,
            scale_rows,
        }
    }

    fn work(&self) -> Products {
        Products {
            activity: vec![0.0; self.a.nrows()],
            aty: vec![0.0; self.a.ncols()],
            ..Products::default()
        }
    }

    /// Solves the implicit primal step for `τ⁺ ≥ 0` given `x̃` and `τ̃`: the
    /// complementarity condition of eq. 42, where `x(τ) = clamp(x̃ − ηcτ, ℓτ, uτ)`.
    fn primal_scale(&self, xt: &[f64], steps: Steps, tau_tilde: f64, start: f64) -> (f64, u32) {
        let (eta, mu) = (steps.primal, steps.homogeneous);
        let columns = self.scale_columns.as_deref().filter(|_| {
            eta > 0. && eta.is_finite() && start.is_finite() && xt.iter().all(|v| v.is_finite())
        });

        root(start, 1.0 / mu, tau_tilde, |s| {
            let (mut value, mut slope) = ((tau_tilde - s) / mu, 1.0 / mu);

            let mut add = |xt: f64, c: f64, lower: f64, upper: f64| {
                let shifted = xt - eta * c * s;
                let (lo, hi) = scaled_box(lower, upper, s);

                if lower == upper || shifted > hi {
                    value += upper * (xt - hi) / eta;
                    slope += upper * upper / eta;
                } else if shifted < lo {
                    value += lower * (xt - lo) / eta;
                    slope += lower * lower / eta;
                } else {
                    value += c * shifted;
                    slope += c * c * eta;
                }
            };

            if let Some(columns) = columns {
                for &j in columns {
                    add(xt[j], self.cost[j], self.var_lower[j], self.var_upper[j]);
                }
            } else {
                for (((&xt, &c), &lower), &upper) in xt
                    .iter()
                    .zip(&self.cost)
                    .zip(&self.var_lower)
                    .zip(&self.var_upper)
                {
                    add(xt, c, lower, upper);
                }
            }

            (value, slope)
        })
    }

    /// Writes `T(z)` to `out`, the PDHG step on the embedding (eqs. 38-42).
    /// The dual block is explicit:
    /// `(α⁺, y⁺) = v + Π_K(−v)` with `v = (α − στ, y − σAx)`. The primal
    /// block solves `(τ⁺, x⁺) = Π_K^H(τ̃ + μcᵀx⁺, x̃ − ηcτ⁺)`, where
    /// `τ̃ = τ + μ(2α⁺ − α)` and `x̃ = x + ηAᵀ(2y⁺ − y)`, by a root find in `τ⁺`.
    /// Returns the Newton evaluations of both root finds.
    fn step(
        &self,
        z: &Homogeneous,
        steps: Steps,
        histories: &mut [History; 2],
        work: &mut Products,
        out: &mut Homogeneous,
    ) -> u32 {
        let Steps {
            primal: eta,
            dual: sigma,
            homogeneous: mu,
        } = steps;

        self.a.mul_vec(&z.x, &mut work.activity);

        // ỹ = y − σAx, written to out.y, and α̃ = α − στ.
        for ((out, y), ax) in out.y.iter_mut().zip(&z.y).zip(&work.activity) {
            *out = y - sigma * ax;
        }

        let alpha_tilde = z.alpha - sigma * z.tau;
        // (α⁺, y⁺) = (α̃, ỹ) + Π_K(−α̃, −ỹ), with v = −ỹ held in out.y meanwhile.
        out.y.iter_mut().for_each(|v| *v = -*v);
        let (s, dual_evaluations) = box_cone_scale(
            -alpha_tilde,
            &out.y,
            &self.row_lower,
            &self.row_upper,
            self.scale_rows.as_deref(),
            histories[0].start(),
        );
        histories[0].push(s);

        for ((v, &lower), &upper) in out.y.iter_mut().zip(&self.row_lower).zip(&self.row_upper) {
            let (lo, hi) = scaled_box(lower, upper, s);
            *v = v.clamp(lo, hi) - *v;
        }

        out.alpha = alpha_tilde + s;

        // x̃ = x + ηAᵀ(2y⁺ − y), written to out.x, and τ̃ = τ + μ(2α⁺ − α).
        for ((reflected, next), y) in work.activity.iter_mut().zip(&out.y).zip(&z.y) {
            *reflected = 2.0 * next - y;
        }
        self.at.mul_vec(&work.activity, &mut work.aty);

        for ((out, x), aty) in out.x.iter_mut().zip(&z.x).zip(&work.aty) {
            *out = x + eta * aty;
        }

        let tau_tilde = z.tau + mu * (2.0 * out.alpha - z.alpha);
        let (tau, primal_evaluations) =
            self.primal_scale(&out.x, steps, tau_tilde, histories[1].start());
        histories[1].push(tau);

        if let Some((lower, upper)) = self.common_bounds {
            let (lo, hi) = scaled_box(lower, upper, tau);

            for (x, &c) in out.x.iter_mut().zip(&self.cost) {
                *x = (*x - eta * c * tau).clamp(lo, hi);
            }
        } else {
            for (((x, &c), &lower), &upper) in out
                .x
                .iter_mut()
                .zip(&self.cost)
                .zip(&self.var_lower)
                .zip(&self.var_upper)
            {
                let (lo, hi) = scaled_box(lower, upper, tau);
                *x = (*x - eta * c * tau).clamp(lo, hi);
            }
        }

        out.tau = tau;

        dual_evaluations + primal_evaluations
    }

    /// `‖z − T(z)‖` in the PDHG metric `P` of eq. 28, given `T(z)`.
    fn fixed_point_error(
        &self,
        z: &Homogeneous,
        image: &Homogeneous,
        steps: Steps,
        work: &mut Products,
    ) -> f64 {
        let dx = &mut work.aty;
        let mut dx_squared = 0.0;

        for ((delta, a), b) in dx.iter_mut().zip(&image.x).zip(&z.x) {
            *delta = a - b;
            dx_squared += *delta * *delta;
        }

        self.a.mul_vec(dx, &mut work.activity);

        let (mut dy_squared, mut cross) = (0.0, 0.0);

        for ((a, b), ax) in image.y.iter().zip(&z.y).zip(&work.activity) {
            let dy = a - b;
            dy_squared += dy * dy;
            cross += dy * ax;
        }

        let (dtau, dalpha) = (image.tau - z.tau, image.alpha - z.alpha);
        let squared = dx_squared / steps.primal
            + (dy_squared + dalpha * dalpha) / steps.dual
            + dtau * dtau / steps.homogeneous
            - 2.0 * (dtau * dalpha + cross);

        if squared.is_finite() {
            squared.max(0.0).sqrt()
        } else {
            f64::INFINITY
        }
    }

    fn displacement(&self, image: &Homogeneous, anchor: &Homogeneous) -> (Vec<f64>, Vec<f64>) {
        let x = (0..image.x.len())
            .map(|j| {
                recession(
                    image.x[j] - anchor.x[j],
                    self.var_lower[j],
                    self.var_upper[j],
                )
            })
            .collect();

        let y = (0..image.y.len())
            .map(|i| {
                multiplier(
                    image.y[i] - anchor.y[i],
                    self.row_lower[i],
                    self.row_upper[i],
                )
            })
            .collect();
        (x, y)
    }

    /// The relaxed gap `κ = −cᵀx − p(−y) − p(−r)` with `r = Π_R(cτ − Aᵀy)`,
    /// given `Aᵀy`.
    fn relaxed_gap(&self, z: &Homogeneous, aty: &[f64]) -> f64 {
        let mut kappa = 0.0;

        for ((((&x, &c), &aty), &lower), &upper) in
            z.x.iter()
                .zip(&self.cost)
                .zip(aty)
                .zip(&self.var_lower)
                .zip(&self.var_upper)
        {
            let r = c * z.tau - aty;
            kappa += support(r, lower, upper) - c * x;
        }
        for ((&y, &lower), &upper) in z.y.iter().zip(&self.row_lower).zip(&self.row_upper) {
            kappa += support(y, lower, upper);
        }
        kappa
    }
}

/// `min { v w : ℓ ≤ w ≤ u }` over the finite part of the box; a sign that
/// meets an infinite endpoint contributes nothing, as in `Π_R`.
fn support(v: f64, lower: f64, upper: f64) -> f64 {
    if v > 0.0 && lower.is_finite() {
        v * lower
    } else if v < 0.0 && upper.is_finite() {
        v * upper
    } else {
        0.0
    }
}

/// The PID primal weight of the reference code, with certificate gating
/// (eq. 62) and its fallback to the most balanced weight seen.
#[derive(Debug, Clone, Copy)]
struct Weight {
    value: f64,
    integral: f64,
    best_kkt: f64,
    best_balance: f64,
    balanced: f64,
}

impl Weight {
    const INITIAL: Self = Self {
        value: 1.0,
        integral: 0.0,
        best_kkt: f64::INFINITY,
        best_balance: 0.0,
        balanced: 0.0,
    };

    /// `residuals` are the relative primal and dual residuals and the gap at
    /// the restart point, when `τ > 0`. `scale` is its `τ` and `ratio` its
    /// share `κ/(τ + κ)`.
    fn update(&mut self, distances: (f64, f64), residuals: Option<Kkt>, scale: f64, ratio: f64) {
        // Rounding can already separate the boxes before the homogeneous
        // gap dominates, even when the unrounded ray fails the screen.
        if ratio > CERTIFICATE_GATE {
            self.integral = 0.0;
            return;
        }

        let (primal, dual, gap) = residuals.map_or((f64::NAN, f64::NAN, f64::NAN), |k| {
            (k.primal, k.dual, k.gap)
        });
        let kkt = primal.max(dual).max(gap);

        if self.best_kkt < 1e-5 && self.balanced > 0.0 && kkt >= 100.0 * self.best_kkt {
            self.value = self.balanced;
            self.integral = 0.0;
            return;
        }
        if kkt < self.best_kkt {
            self.best_kkt = kkt;
        }
        if self.best_kkt < 1e-2 && primal > 0.0 && dual > 0.0 {
            let balance = primal.min(dual) / primal.max(dual);

            if balance > self.best_balance {
                self.best_balance = balance;
                self.balanced = self.value;
            }
        }

        let (primal_distance, dual_distance) = distances;
        let reference = scale.max(1e-300);
        let in_range = |d: f64| d > 1e-16 * reference && d < 1e16 * reference;
        let ratio = primal.max(gap) / dual.max(gap);
        let trusted =
            in_range(primal_distance) && in_range(dual_distance) && ratio > 1e-7 && ratio < 1e7;

        let error = dual_distance.ln() - primal_distance.ln() - self.value.ln();

        if !error.is_finite() {
            return;
        }
        self.integral = PID_SMOOTHING * self.integral + error;
        let mut step = PID_PROPORTIONAL * error + PID_INTEGRAL * self.integral;

        if !trusted && step * error > 0.0 {
            step = step.clamp(-core::f64::consts::LN_10, core::f64::consts::LN_10);
        }
        self.value *= step.exp();
    }
}

/// The factor that rescales a restart point (eqs. 55-56, in the form of the
/// reference code): keep `τ` near one, and every block within `[1e-12, 1e12]`.
fn gauge(point: &Homogeneous) -> f64 {
    let tau = point.tau;
    let largest = point.largest_block();

    if (0.1..=10.0).contains(&tau) && (1e-12..=1e12).contains(&largest) {
        1.0
    } else if tau > 1e-3 && largest <= 1e12 * tau {
        1.0 / tau
    } else {
        1.0 / largest.max(1e-300)
    }
}

/// Projects `v` onto the recession cone of a box: a coordinate may not move
/// toward a finite endpoint.
fn recession(v: f64, lower: f64, upper: f64) -> f64 {
    if (v < 0.0 && lower.is_finite()) || (v > 0.0 && upper.is_finite()) {
        0.0
    } else {
        v
    }
}

/// Projects `y` onto the multipliers a box admits: a sign that would price an
/// infinite endpoint is dropped.
fn multiplier(y: f64, lower: f64, upper: f64) -> f64 {
    if (y > 0.0 && lower.is_infinite()) || (y < 0.0 && upper.is_infinite()) {
        0.0
    } else {
        y
    }
}

/// The paper's relative residual of a Farkas ray in original units (eq. 67),
/// given `Aᵀy`, or infinity when the support margin is not positive.
fn farkas_residual(problem: &Problem, y: &[f64], aty: &[f64]) -> f64 {
    let (rows, vars) = (problem.row_bounds(), problem.var_bounds());
    let mut margin = 0.0;
    let mut residual = 0.0_f64;

    for (i, &y) in y.iter().enumerate() {
        margin += support(y, rows.lower()[i], rows.upper()[i]);
    }
    for (j, &aty) in aty.iter().enumerate() {
        let (lower, upper) = (vars.lower()[j], vars.upper()[j]);
        // r = Π_R(−Aᵀy): the reduced cost the variable box can absorb.
        let r = if (-aty > 0.0 && lower.is_finite()) || (-aty < 0.0 && upper.is_finite()) {
            -aty
        } else {
            0.0
        };
        margin += support(r, lower, upper);
        residual = residual.max((aty + r).abs());
    }

    if margin > 0.0 {
        residual / margin
    } else {
        f64::INFINITY
    }
}

/// The paper's relative residual of a recession direction in original
/// units (eq. 67), given `Ax`, or infinity when `cᵀx` does not improve.
fn recession_residual(problem: &Problem, x: &[f64], ax: &[f64]) -> f64 {
    let (rows, vars) = (problem.row_bounds(), problem.var_bounds());
    let slope: f64 = problem
        .objective()
        .iter()
        .zip(x)
        .map(|(c, x)| c * x)
        .sum::<f64>()
        * problem.sense().sign();

    let off = |v: f64, bounds: &Bounds, i: usize| {
        (v - recession(v, bounds.lower()[i], bounds.upper()[i])).abs()
    };

    let residual = x
        .iter()
        .enumerate()
        .map(|(j, &v)| off(v, vars, j))
        .chain(ax.iter().enumerate().map(|(i, &v)| off(v, rows, i)))
        .fold(0.0, f64::max);

    if slope < 0.0 {
        residual / -slope
    } else {
        f64::INFINITY
    }
}

/// A finite endpoint of the LP box becomes zero for directions. If all
/// terms in a row can only move toward its finite side, none can move.
/// Keep free columns intact so opposite directions can cancel exactly.
fn movable_columns(problem: &Problem) -> Vec<usize> {
    let vars = problem.var_bounds();
    let rows = problem.row_bounds();
    let mut movable: Vec<_> = (0..problem.num_vars())
        .map(|j| vars.lower()[j].is_infinite() || vars.upper()[j].is_infinite())
        .collect();

    for _ in 0..2 {
        for i in 0..problem.num_rows() {
            let (cols, values) = problem.constraints().row(i);
            let terms = || {
                cols.iter()
                    .zip(values)
                    .filter(|&(_, a)| *a != 0.0)
                    .map(|(&j, &a)| (j as usize, a))
            };

            let blocked = |sign: f64| {
                terms().all(|(j, a)| {
                    !movable[j]
                        || if sign * a > 0.0 {
                            vars.lower()[j].is_finite()
                        } else {
                            vars.upper()[j].is_finite()
                        }
                })
            };

            if (rows.upper()[i].is_finite() && blocked(1.0))
                || (rows.lower()[i].is_finite() && blocked(-1.0))
            {
                for (j, _) in terms() {
                    movable[j] = false;
                }
            }
        }
    }

    (0..problem.num_vars()).filter(|&j| movable[j]).collect()
}

fn cone_bounds(bounds: &Bounds, indices: &[usize]) -> Bounds {
    let endpoints = |values: &[f64]| {
        indices
            .iter()
            .map(|&i| {
                if values[i].is_finite() {
                    0.0
                } else {
                    values[i]
                }
            })
            .collect()
    };
    Bounds::new(endpoints(bounds.lower()), endpoints(bounds.upper()))
        .expect("zero belongs to the cone")
}

fn recession_proof(
    problem: &Problem,
    settings: &Settings,
    start: Instant,
    spent: &mut (u64, u32),
) -> Option<Certificate> {
    let vars = problem.var_bounds();
    let sign = problem.sense().sign();
    let costs = problem.objective();

    if settings.iteration_limit < 2 * CHECK_EVERY
        || settings.expired(start)
        || !(0..problem.num_vars())
            .any(|j| recession(-sign * costs[j], vars.lower()[j], vars.upper()[j]) != 0.0)
    {
        return None;
    }
    let feasible = origin(problem);

    let anchored = certificate::is_feasible(problem, &feasible);
    let active = movable_columns(problem);

    // A wide cone can have a small simplex basis. On a tall model
    // with mostly free variables, projection may recover the anchor.
    if active.is_empty()
        || (active.len() > problem.num_vars() / 2
            && (anchored
                || (problem.num_rows() > active.len() / 2
                    && (problem.num_rows() < 1024 || !mostly_free(problem)))))
        || !active
            .iter()
            .any(|&j| recession(-sign * costs[j], vars.lower()[j], vars.upper()[j]) != 0.)
        || settings.expired(start)
    {
        return None;
    }

    // An improving direction alone says nothing about feasibility.
    // Closed unit balances can contradict one another below an ulp.
    if !anchored
        && let Some(proof) = certificate::balance::conflict(problem, || settings.expired(start))
    {
        return Some(proof);
    }
    let mut index = vec![None; problem.num_vars()];

    for (k, &j) in active.iter().enumerate() {
        index[j] = Some(k);
    }

    let mut entries = Vec::new();
    let mut rows = Vec::new();

    for i in 0..problem.num_rows() {
        if i % 256 == 0 && settings.expired(start) {
            return None;
        }
        let (cols, values) = problem.constraints().row(i);
        let before = entries.len();

        for (&j, &v) in cols.iter().zip(values) {
            if let Some(k) = index[j as usize] {
                entries.push((rows.len(), k, v));
            }
        }
        if entries.len() > before {
            rows.push(i);
        }
    }

    let reduced = Problem::minimize(
        active.iter().map(|&j| sign * costs[j]).collect(),
        Csr::from_triplets(rows.len(), active.len(), entries).ok()?,
        cone_bounds(problem.row_bounds(), &rows),
        cone_bounds(vars, &active),
    )
    .ok()?;

    // Reserve at least half the iteration budget for the original LP.
    let mut budget = settings.clone();
    budget.iteration_limit = (budget.iteration_limit / 2).min(5 * CHECK_EVERY);
    let iterative = anchored && active.len() > 2;
    let mut result = if iterative {
        Session::new(&reduced).run(&reduced, &budget, start, (0, 0))
    } else {
        super::simplex::Simplex::new(&reduced)
            .ok()?
            .solve_after(&reduced, &budget, start, 0)
    };
    *spent = (result.iterations, result.restarts);

    // Dense iterates can miss exact cancellation in the reduced cone.
    // Give a basis search the same allowance before resuming the full LP.
    if iterative
        && result.status == Status::IterationLimit
        && spent.0 < settings.iteration_limit / 2
        && !budget.expired(start)
    {
        budget.iteration_limit = (settings.iteration_limit / 2).min(2 * budget.iteration_limit);
        result = super::simplex::Simplex::new(&reduced)
            .ok()?
            .solve_after(&reduced, &budget, start, spent.0);
        spent.0 = result.iterations;
    }

    if result.status == Status::NumericalError && !anchored {
        budget.iteration_limit = (settings.iteration_limit / 2).min(spent.0.saturating_add(32_768));
        budget.time_limit = settings.time_limit.map(|t| t / 2);
        return certificate::integer::recover(
            problem,
            reduced,
            &active,
            &budget,
            start,
            &mut spent.0,
        );
    }

    let Certificate::Unbounded { direction: ray, .. } = result.certificate? else {
        return None;
    };

    let mut direction = vec![0.0; problem.num_vars()];

    for (&j, value) in active.iter().zip(ray) {
        direction[j] = value;
    }
    if anchored {
        let proof = Certificate::Unbounded {
            feasible,
            direction,
        };
        return proof.verify(problem).then_some(proof);
    }

    if !certificate::improves(problem, &direction) {
        return None;
    }

    recover_anchor(problem, settings, start, spent, direction)
}

// In a forward flow balance, a column first appearing here can carry
// supply to a later equation without disturbing earlier ones. Prefer
// singletons. Spread transfers with large downstream coefficients over
// several rows in dyadic increments, carrying the rest on a short column.
fn forward_anchor(problem: &Problem, expired: impl Fn() -> bool) -> Option<Vec<f64>> {
    let rows = problem.row_bounds();
    let vars = problem.var_bounds();
    let a = problem.constraints();

    if problem.num_vars() < problem.num_rows()
        || !a.values().iter().any(|v| v.abs() > 1.)
        || expired()
    {
        return None;
    }
    let columns = a.transpose();
    let mut point = origin(problem);

    for i in 0..problem.num_rows() {
        if i % 256 == 0 && expired() {
            return None;
        }
        if rows.lower()[i] != rows.upper()[i] {
            continue;
        }
        let mut residual = certificate::row_residual(problem, rows, i, &point);

        if residual == 0. {
            continue;
        }

        let (js, values) = a.row(i);
        let mut choices = [None; 3];

        for (&j, &coef) in js.iter().zip(values) {
            let j = j as usize;
            let (idx, vals) = columns.row(j);

            if idx.first().copied() != Some(i as u32) || coef == 0. {
                continue;
            }
            let delta = -residual / coef;

            if (delta > 0. && point[j] >= vars.upper()[j])
                || (delta < 0. && point[j] <= vars.lower()[j])
            {
                continue;
            }

            let rank = if idx.len() == 1 {
                0
            } else if vals[1..].iter().any(|v| v.abs() > 1.) {
                1
            } else {
                2
            };

            let choice = &mut choices[rank];

            if choice.is_none_or(|(len, _, _)| idx.len() < len) {
                *choice = Some((idx.len(), j, coef));
            }
        }

        for (rank, choice) in choices.into_iter().enumerate() {
            let Some((_, j, coef)) = choice else {
                continue;
            };
            let mut delta = -residual / coef;

            if rank == 1 {
                delta = delta.clamp(-1. / 16., 1. / 16.);
            }
            point[j] = (point[j] + delta).clamp(vars.lower()[j], vars.upper()[j]);
            residual = certificate::row_residual(problem, rows, i, &point);

            if residual == 0. {
                break;
            }
        }
        if residual != 0. {
            return None;
        }
    }

    certificate::is_feasible(problem, &point).then_some(point)
}

// Some unit partitions describe arcs in several flow networks.
// Splitting a visit between two return trips keeps flow balanced and
// leaves slack for side constraints. Use only arcs touching one partition
// and prefer pairs with fewer additional equalities.
fn circulation_anchor(problem: &Problem, expired: impl Fn() -> bool) -> Option<Vec<f64>> {
    let a = problem.constraints();
    let rows = problem.row_bounds();
    let vars = problem.var_bounds();

    if expired()
        || a.ncols() > 131_072
        || a.ncols() < a.nrows()
        || !vars.lower().iter().any(|v| v.is_infinite())
    {
        return None;
    }

    let partition = |i: usize| {
        rows.lower()[i] == 1. && rows.upper()[i] == 1. && a.row(i).1.iter().all(|&v| v == 1.)
    };
    let parts: Vec<_> = (0..a.nrows()).map(partition).collect();

    if !parts.contains(&true) {
        return None;
    }

    let columns = a.transpose();
    let mut arcs = std::collections::BTreeMap::new();

    'column: for j in 0..a.ncols() {
        if j % 256 == 0 && expired() {
            return None;
        }
        if vars.lower()[j] != 0. || vars.upper()[j] < 0.5 {
            continue;
        }
        let (indices, values) = columns.row(j);
        let mut endpoints = [None; 3];
        let mut extra = 0;

        for (&i, &v) in indices.iter().zip(values) {
            let i = i as usize;

            if rows.lower()[i] != rows.upper()[i] {
                continue;
            }
            let slot = if parts[i] {
                2
            } else if rows.lower()[i] == 0. && v.abs() == 1. {
                usize::from(v > 0.)
            } else {
                extra += 1;
                continue;
            };

            if endpoints[slot].replace(i).is_some() {
                continue 'column;
            }
        }
        if let [Some(from), Some(to), Some(part)] = endpoints {
            arcs.entry((from, to)).or_insert((extra, j, part));
        }
    }

    let mut trips = Vec::new();

    for (&(from, to), &(cost, j, r)) in &arcs {
        if from < to
            && let Some(&(other, k, s)) = arcs.get(&(to, from))
            && r != s
        {
            trips.push((cost + other, j, k, r, s));
        }
    }
    if trips.is_empty() {
        return None;
    }
    trips.sort_unstable();

    let mut point = origin(problem);

    let mut used = vec![0; a.nrows()];

    for (_, j, k, r, s) in trips {
        if used[r] < 2 && used[s] < 2 {
            point[j] = 0.5;
            point[k] = 0.5;
            used[r] += 1;
            used[s] += 1;
        }
    }

    // Complete each remaining equality with a free variable. Reject
    // rounding errors and interference between rows in the full replay.
    for i in 0..a.nrows() {
        if i % 256 == 0 && expired() {
            return None;
        }
        if rows.lower()[i] != rows.upper()[i] {
            continue;
        }
        let residual = certificate::row_residual(problem, rows, i, &point);

        if residual == 0. {
            continue;
        }

        let (idx, vals) = a.row(i);
        let (&j, &v) = idx.iter().zip(vals).find(|&(&j, &v)| {
            v != 0.
                && vars.lower()[j as usize].is_infinite()
                && vars.upper()[j as usize].is_infinite()
        })?;
        point[j as usize] -= residual / v;
    }

    certificate::is_feasible(problem, &point).then_some(point)
}

// Unit intervals admit dyadic half assignments. On tall systems
// containing unit partitions, first try a more central vertex. A
// contradiction on this restricted box says nothing about the LP.
fn half_anchor(
    problem: &Problem,
    budget: &Settings,
    start: Instant,
    iterations: &mut u64,
) -> Option<Vec<f64>> {
    if problem.num_rows() / 4 < problem.num_vars() || budget.expired(start) {
        return None;
    }
    let vars = problem.var_bounds();
    let rows = problem.row_bounds();

    if !(0..problem.num_rows()).any(|i| {
        let (cols, a) = problem.constraints().row(i);
        rows.lower()[i] == 1.
            && rows.upper()[i] == 1.
            && cols.len() >= 2
            && a.iter().all(|&v| v == 1.)
            && cols
                .iter()
                .all(|&j| vars.lower()[j as usize] == 0. && vars.upper()[j as usize] == 1.)
    }) {
        return None;
    }

    let upper = vars
        .upper()
        .iter()
        .zip(vars.lower())
        .map(|(&u, &l)| if u == 1. && l == 0. { 0.5 } else { u })
        .collect();

    let mut phase = problem.clone();
    phase.set_objective(vec![0.; problem.num_vars()]).ok()?;
    phase
        .set_var_bounds(Bounds::new(vars.lower().to_vec(), upper).ok()?)
        .ok()?;

    let mut trial = budget.clone();
    trial.iteration_limit = trial.iteration_limit.min(iterations.saturating_add(4096));
    let result =
        super::simplex::Simplex::new(&phase)
            .ok()?
            .solve_after(&phase, &trial, start, *iterations);
    *iterations = result.iterations;

    if result.status != Status::Optimal || trial.expired(start) {
        return None;
    }

    if certificate::is_feasible(problem, &result.x) {
        return Some(result.x);
    }

    correct_anchor(problem, &mut phase, &result.x, &trial, start, iterations)
}

fn first_order_probe(
    phase: &Problem,
    budget: &Settings,
    start: Instant,
    spent: &mut (u64, u32),
) -> Option<Solution> {
    if spent.0 >= budget.iteration_limit || budget.expired(start) {
        return None;
    }

    let mut trial = budget.clone();
    trial.tolerance = 1e-8;
    // Keep restart epochs local to the new first-order solve.
    trial.iteration_limit = trial.iteration_limit.saturating_sub(spent.0).min(8192);
    trial.control = budget.control.as_ref().map(super::Control::nested);
    let mut solver = super::block_on(super::Pdhg::new(phase, &trial, vec![])).ok()?;
    let result = super::block_on(solver.solve(phase, &trial, &mut Point::zero(phase), start, 0));
    spent.0 += result.iterations;
    spent.1 = spent.1.saturating_add(result.restarts);
    budget.report(spent.0);

    Some(result)
}

// Phase I can spend its budget on the boundary of the box. Seek a
// first-order feasible point and a small joint correction instead.
fn interior_anchor(
    problem: &Problem,
    phase: &Problem,
    direction: &[f64],
    budget: &Settings,
    start: Instant,
    spent: &mut (u64, u32),
) -> Option<Certificate> {
    // Positive integer sums lie on every binary grid. Start near the
    // interior so rounding those sums can leave slack on other rows.
    let rows = problem.row_bounds();
    let mut sums = false;

    for i in 0..problem.num_rows() {
        if i % 256 == 0 && budget.expired(start) {
            return None;
        }
        let rhs = rows.lower()[i];

        if rhs == rows.upper()[i] {
            if rhs <= 0.
                || rhs.fract() != 0.
                || problem.constraints().row(i).1.iter().any(|&v| v != 1.)
            {
                return None;
            }

            sums = true;
        }
    }

    if !sums || spent.0 >= budget.iteration_limit || budget.expired(start) {
        return None;
    }
    let result = first_order_probe(phase, budget, start, spent)?;

    if result.status != Status::Optimal || budget.expired(start) {
        return None;
    }

    // About one hundred times the requested residual on a unit sum.
    // The correction LP permits one grid unit per coordinate.
    let grid = (1u64 << 20) as f64;
    let point = grid_point(
        problem,
        &mut phase.clone(),
        &result.x,
        grid,
        budget,
        start,
        &mut spent.0,
    )?;

    certificate::integer::on_grid(problem, &point, grid, direction, || budget.expired(start))
}

fn recover_anchor(
    problem: &Problem,
    settings: &Settings,
    start: Instant,
    spent: &mut (u64, u32),
    direction: Vec<f64>,
) -> Option<Certificate> {
    let mut budget = settings.clone();

    // A recession direction alone says nothing about feasibility. Solve
    // phase I without the improving cost, then replay both witnesses on
    // the original model. Limit this extra work to half the total budget.
    budget.iteration_limit = (settings.iteration_limit / 2).min(spent.0.saturating_add(32_768));
    budget.time_limit = settings.time_limit.map(|t| t / 2);

    if spent.0 >= budget.iteration_limit || budget.expired(start) {
        return None;
    }

    if problem.num_rows() >= 1024
        && mostly_free(problem)
        && let Some(proof) = certificate::integer::projected_anchor(
            problem,
            &direction,
            &budget,
            start,
            &mut spent.0,
        )
    {
        return Some(proof);
    }

    if spent.0 >= budget.iteration_limit || budget.expired(start) {
        return None;
    }

    if let Some(point) = unit_cover(problem, || budget.expired(start))
        .or_else(|| forward_anchor(problem, || budget.expired(start)))
        .or_else(|| circulation_anchor(problem, || budget.expired(start)))
        .or_else(|| half_anchor(problem, &budget, start, &mut spent.0))
    {
        return certificate::unbounded(problem, [point], direction, || budget.expired(start));
    }

    if spent.0 >= budget.iteration_limit || budget.expired(start) {
        return None;
    }

    let mut phase = problem.clone();
    phase.set_objective(vec![0.; problem.num_vars()]).ok()?;

    if problem.num_rows() >= 1024
        && let Some(proof) = interior_anchor(problem, &phase, &direction, &budget, start, spent)
    {
        return Some(proof);
    }
    if spent.0 >= budget.iteration_limit || budget.expired(start) {
        return None;
    }

    let mut simplex = super::simplex::Simplex::new(&phase).ok()?;

    // On wide equality systems, short columns can supply a feasible
    // anchor without a long sequence of activity pivots.
    #[cfg(feature = "direct")]
    if phase.num_vars() / 2 >= phase.num_rows()
        && phase.constraints().nnz() <= phase.num_vars().saturating_mul(3)
        && budget.iteration_limit - spent.0 >= phase.num_rows() as u64
        && !budget.expired(start)
    {
        spent.0 += simplex.start_triangular(&phase);
    }

    let result = simplex.solve_after(&phase, &budget, start, spent.0);
    spent.0 = result.iterations;

    if let Some(proof @ Certificate::Infeasible { .. }) = result.certificate
        && proof.verify(problem)
    {
        return Some(proof);
    }

    let mut x = result.x;

    if certificate::is_feasible(problem, &x) {
        return certificate::unbounded(problem, [x], direction, || budget.expired(start));
    }

    if result.status == Status::Optimal
        && let Some(proof) =
            certificate::integer::anchor(problem, &simplex, &direction, || budget.expired(start))
    {
        return Some(proof);
    }
    drop(simplex);

    let columns = problem.constraints().transpose();
    let recover = |x: &[f64]| snap_anchor(problem, &columns, x, || budget.expired(start));
    let mut anchor = recover(&x);
    let rows = problem.row_bounds();

    // Leave equalities and narrow intervals alone. An interior margin
    // on the other rows can absorb the final binary rounding. Failure
    // of this auxiliary problem says nothing about original feasibility.
    if anchor.is_none() && spent.0 < budget.iteration_limit && !budget.expired(start) {
        let mut lower = rows.lower().to_vec();
        let mut upper = rows.upper().to_vec();
        let mut changed = false;

        for (lo, hi) in lower.iter_mut().zip(&mut upper) {
            if *hi - *lo > 2e-6 {
                *lo += 1e-6;
                *hi -= 1e-6;
                changed = true;
            }
        }

        if changed {
            phase.set_row_bounds(Bounds::new(lower, upper).ok()?).ok()?;
            let trial = super::simplex::Simplex::new(&phase)
                .ok()?
                .solve_after(&phase, &budget, start, spent.0);
            spent.0 = trial.iterations;

            if trial.status == Status::Optimal {
                x = trial.x;
                anchor = recover(&x);
            }
        }
    }

    if anchor.is_none() {
        anchor = correct_anchor(problem, &mut phase, &x, &budget, start, &mut spent.0);
    }

    certificate::unbounded(problem, anchor.into_iter().chain([x]), direction, || {
        budget.expired(start)
    })
}

// A disjoint cover is already an exact feasible point for a unit
// partition. A greedy miss leaves phase I available.
fn unit_cover(problem: &Problem, expired: impl Fn() -> bool) -> Option<Vec<f64>> {
    let rows = problem.row_bounds();

    if !rows.lower().iter().chain(rows.upper()).all(|&b| b == 1.)
        || !problem.constraints().values().iter().all(|&a| a == 1.)
    {
        return None;
    }
    let columns = problem.constraints().transpose();

    let mut covered = vec![false; problem.num_rows()];

    let mut point = vec![0.; problem.num_vars()];

    for (j, v) in point.iter_mut().enumerate() {
        if j % 256 == 0 && expired() {
            return None;
        }
        let ids = columns.row(j).0;

        if !ids.is_empty()
            && problem.var_bounds().upper()[j] >= 1.
            && ids.iter().all(|&i| !covered[i as usize])
        {
            *v = 1.;

            for &i in ids {
                covered[i as usize] = true;
            }
        }
    }

    certificate::is_feasible(problem, &point).then_some(point)
}

const GRID: f64 = (1u64 << 32) as f64;

// Rounding one variable may break several equalities. Center the
// zero-cost LP at a rounded point p and solve for all corrections d
// together, in grid units. Each finite row side b becomes
// grid * (b - A p). Keep the low bits of this subtraction.
// Neither infeasibility nor optimality of the auxiliary LP is a proof.
fn grid_point(
    problem: &Problem,
    phase: &mut Problem,
    x: &[f64],
    grid: f64,
    budget: &Settings,
    start: Instant,
    iterations: &mut u64,
) -> Option<Vec<f64>> {
    if x.len() != problem.num_vars()
        || *iterations >= budget.iteration_limit
        || budget.expired(start)
    {
        return None;
    }
    let vars = problem.var_bounds();
    let mut point: Vec<_> = x
        .iter()
        .enumerate()
        .map(|(j, &v)| ((v * grid).round() / grid).clamp(vars.lower()[j], vars.upper()[j]))
        .collect();

    if point.iter().any(|v| !v.is_finite()) {
        return None;
    }

    let lower = point
        .iter()
        .zip(vars.lower())
        .map(|(&v, &b)| ((b - v) * grid).ceil().max(-1.))
        .collect();

    let upper = point
        .iter()
        .zip(vars.upper())
        .map(|(&v, &b)| ((b - v) * grid).floor().min(1.))
        .collect();
    phase.set_var_bounds(Bounds::new(lower, upper).ok()?).ok()?;

    let rows = problem.row_bounds();
    let mut lower = rows.lower().to_vec();
    let mut upper = rows.upper().to_vec();

    for (i, (lo, hi)) in lower.iter_mut().zip(&mut upper).enumerate() {
        if i % 256 == 0 && budget.expired(start) {
            return None;
        }

        for side in [&mut *lo, &mut *hi] {
            if side.is_finite() {
                *side = -grid * certificate::activity_minus(problem, i, &point, *side);

                if !side.is_finite() {
                    return None;
                }
            }
        }

        // A unit correction in each coordinate moves this row by
        // at most the sum of absolute coefficients.
        if *lo > 0. || *hi < 0. {
            let reach = problem
                .constraints()
                .row(i)
                .1
                .iter()
                .map(|a| a.abs())
                .sum::<f64>();

            if *lo > reach || *hi < -reach {
                return None;
            }
        }
    }
    phase.set_row_bounds(Bounds::new(lower, upper).ok()?).ok()?;

    let correction =
        super::simplex::Simplex::new(phase)
            .ok()?
            .solve_after(phase, budget, start, *iterations);
    *iterations = correction.iterations;

    if correction.status != Status::Optimal || budget.expired(start) {
        return None;
    }

    for (v, d) in point.iter_mut().zip(correction.x) {
        *v += d / grid;
    }

    Some(point)
}

fn correct_anchor(
    problem: &Problem,
    phase: &mut Problem,
    x: &[f64],
    budget: &Settings,
    start: Instant,
    iterations: &mut u64,
) -> Option<Vec<f64>> {
    let mut budget = budget.clone();
    budget.iteration_limit = budget.iteration_limit.min(iterations.saturating_add(8192));
    let mut point = grid_point(problem, phase, x, GRID, &budget, start, iterations)?;

    if certificate::is_feasible(problem, &point) {
        return Some(point);
    }

    if budget.expired(start) {
        return None;
    }

    // Rounding the joint correction can leave a final equality off by
    // one ulp. Accept the repair only against the original constraints.
    let cols = problem.constraints().transpose();
    repair_shared(problem, &cols, &mut point, || budget.expired(start));

    certificate::is_feasible(problem, &point).then_some(point)
}

fn snap_anchor(
    problem: &Problem,
    columns: &Csr<f64>,
    x: &[f64],
    expired: impl Fn() -> bool,
) -> Option<Vec<f64>> {
    let vars = problem.var_bounds();
    // A fine binary grid can preserve exact sums of unit coefficients
    // without exhausting the interior margin on neighboring rows.
    let mut point = Vec::with_capacity(x.len());

    for scale in [0., GRID, 1., 2., 4., 8., 16., 256., 65536., 1048576.] {
        if expired() {
            break;
        }

        point.clear();

        if scale == 0. {
            point.extend_from_slice(x);
        } else {
            point.extend(x.iter().enumerate().map(|(j, &v)| {
                ((v * scale).round() / scale).clamp(vars.lower()[j], vars.upper()[j])
            }));
        }

        // Snap the activity back using columns private to a violated
        // row. The independent replay rejects residual roundoff.
        for i in 0..problem.num_rows() {
            let b = problem.row_bounds();
            let activity = problem.constraints().row_dot(i, &point);
            let residual = activity.clamp(b.lower()[i], b.upper()[i]) - activity;

            if residual != 0. {
                let (js, vs) = problem.constraints().row(i);

                for (&j, &a) in js.iter().zip(vs) {
                    let j = j as usize;

                    if columns.row(j).0.len() == 1 && a != 0. {
                        let trial = point[j] + residual / a;

                        if trial >= vars.lower()[j] && trial <= vars.upper()[j] {
                            point[j] = trial;
                            break;
                        }
                    }
                }
            }
        }
        if scale == 0. {
            repair_shared(problem, columns, &mut point, &expired);
        }
        if certificate::is_feasible(problem, &point) {
            return Some(point);
        }
    }
    None
}

// A short column can serve as a slack even when it touches several
// rows. Accept a change only if every affected row is feasible.
fn repair_shared(
    problem: &Problem,
    columns: &Csr<f64>,
    point: &mut [f64],
    expired: impl Fn() -> bool,
) {
    let rows = problem.row_bounds();
    let vars = problem.var_bounds();
    let mut work = 32_768usize;

    for i in 0..problem.num_rows() {
        if i % 256 == 0 && expired() {
            return;
        }

        let residual = certificate::row_residual(problem, rows, i, point);

        if residual == 0. {
            continue;
        }

        let (js, vs) = problem.constraints().row(i);

        for (&j, &a) in js.iter().zip(vs) {
            let j = j as usize;
            let affected = columns.row(j).0;

            if a == 0. || affected.len() > 512 {
                continue;
            }

            if work == 0 || expired() {
                return;
            }
            work = work.saturating_sub(affected.len().div_ceil(16));
            let old = point[j];
            let delta = -residual / a;
            let trial = old + delta;
            // Round one representable value toward the interior.
            let trial = if rows.lower()[i] == rows.upper()[i] {
                trial
            } else if delta > 0. {
                trial.next_up().min(vars.upper()[j])
            } else {
                trial.next_down().max(vars.lower()[j])
            };

            if !trial.is_finite()
                || trial == old
                || trial < vars.lower()[j]
                || trial > vars.upper()[j]
            {
                continue;
            }
            point[j] = trial;

            if affected
                .iter()
                .all(|&k| certificate::row_violation(problem, rows, k as usize, point) == 0.)
            {
                break;
            }

            point[j] = old;
        }
    }
}

fn origin(problem: &Problem) -> Vec<f64> {
    let vars = problem.var_bounds();
    vars.lower()
        .iter()
        .zip(vars.upper())
        .map(|(&l, &u)| 0.0_f64.clamp(l, u))
        .collect()
}

fn open_box(problem: &Problem) -> bool {
    let vars = problem.var_bounds();
    vars.lower()
        .iter()
        .chain(vars.upper())
        .any(|v| !v.is_finite())
}

fn fixed_columns(problem: &Problem) -> usize {
    let vars = problem.var_bounds();
    vars.lower()
        .iter()
        .zip(vars.upper())
        .filter(|(l, u)| l == u)
        .count()
}

fn mostly_free(problem: &Problem) -> bool {
    let vars = problem.var_bounds();
    vars.lower()
        .iter()
        .zip(vars.upper())
        .filter(|(l, h)| l.is_infinite() && h.is_infinite())
        .count()
        > problem.num_vars() / 2
}

// On a heavily fixed box, propagation can make most rows redundant.
// Use ordinary sums to select rows for a cheaper search. Dropping even
// a necessary row is safe here because this LP only proposes multipliers
// and each proposal must separate the original model.
fn reduced_phase(
    problem: &Problem,
    prices: Option<&[f64]>,
    expired: impl Fn() -> bool,
) -> Option<(Problem, Vec<usize>)> {
    if problem.num_rows() < 1024 || expired() {
        return None;
    }

    // When most variables are free, the strongest dual prices can
    // localize a conflict even when no finite box can be propagated.
    // Keep at most an eighth of the rows for this auxiliary search.
    if let Some(y) = prices
        && mostly_free(problem)
    {
        let mut rows: Vec<_> = (0..y.len()).filter(|&i| y[i] != 0.).collect();
        let limit = problem.num_rows() / 8;

        if rows.len() > limit {
            rows.select_nth_unstable_by(limit, |&i, &j| y[j].abs().total_cmp(&y[i].abs()));
            rows.truncate(limit);
            rows.sort_unstable();
        }
        return selected_phase(problem, rows, problem.var_bounds().clone(), expired);
    }
    let paired = open_box(problem);
    let vars = if paired {
        let tightened = presolve::paired_box(problem, &expired)?;

        if tightened
            .lower()
            .iter()
            .chain(tightened.upper())
            .any(|v| !v.is_finite())
        {
            return None;
        }
        tightened
    } else if let presolve::Reduction::Tightened(vars) =
        presolve::propagate(problem, None, &expired)
    {
        vars
    } else {
        return None;
    };

    let b = problem.row_bounds();
    let mut rows = Vec::new();
    let matrix = problem.constraints();

    for i in 0..problem.num_rows() {
        if i % 256 == 0 && expired() {
            return None;
        }
        // The paired bounds come from homogeneous inequalities.
        // Look for a contradiction between those and the equalities.
        if paired && b.upper()[i] != 0. && b.lower()[i] != b.upper()[i] {
            continue;
        }
        let (cols, coeffs) = matrix.row(i);
        let mut min = 0.;
        let mut max = 0.;

        for (&j, &a) in cols.iter().zip(coeffs) {
            let j = j as usize;
            min += a * if a > 0. {
                vars.lower()[j]
            } else {
                vars.upper()[j]
            };

            max += a * if a < 0. {
                vars.lower()[j]
            } else {
                vars.upper()[j]
            };
        }
        if min + 1e-7 < b.lower()[i] || max - 1e-7 > b.upper()[i] {
            rows.push(i);

            if rows.len() > problem.num_rows() / 4 {
                return None;
            }
        }
    }
    selected_phase(problem, rows, vars, expired)
}

fn selected_phase(
    problem: &Problem,
    rows: Vec<usize>,
    vars: Bounds,
    expired: impl Fn() -> bool,
) -> Option<(Problem, Vec<usize>)> {
    if rows.is_empty() || expired() {
        return None;
    }

    let b = problem.row_bounds();
    let matrix = problem.constraints();
    let mut offsets = vec![0];
    let mut indices = Vec::new();
    let mut values = Vec::new();

    for (k, &i) in rows.iter().enumerate() {
        if k % 256 == 0 && expired() {
            return None;
        }

        let (cols, coeffs) = matrix.row(i);
        indices.extend_from_slice(cols);
        values.extend_from_slice(coeffs);
        offsets.push(indices.len().try_into().ok()?);
    }
    let reduced = Csr::from_raw_parts(rows.len(), matrix.ncols(), offsets, indices, values).ok()?;
    let select = |s: &[f64]| rows.iter().map(|&i| s[i]).collect();
    let bounds = Bounds::new(select(b.lower()), select(b.upper())).ok()?;
    let phase = Problem::minimize(vec![0.; problem.num_vars()], reduced, bounds, vars).ok()?;

    Some((phase, rows))
}

// Search with a zero objective for a separating multiplier. Reserve at least
// half the remaining iterations and one third of the remaining time
// for HSD. Never use a point or bound from the zero-cost objective.
fn phase_one_proof(
    problem: &Problem,
    prices: Option<&[f64]>,
    point: Option<&[f64]>,
    settings: &Settings,
    start: Instant,
    iterations: &mut u64,
) -> Option<Certificate> {
    let mut budget = settings.clone();
    // A wide, bounded LP can need several passes over the columns.
    // Scale this probe with size while preserving the half-budget cap.
    let open = open_box(problem);
    let pivots = if open {
        OPEN_PHASE_PIVOTS
    } else {
        (2 * (problem.num_rows() as u64 + problem.num_vars() as u64)).clamp(32_768, 65_536)
    };

    budget.iteration_limit =
        *iterations + ((settings.iteration_limit - *iterations) / 2).min(pivots);

    budget.time_limit = settings.time_limit.map(|t| {
        let elapsed = start.elapsed().min(t);
        let third = (t - elapsed) / 3;

        if prices.is_some() && open {
            elapsed + third
        } else {
            // Preserve the short probe on small budgets. With more
            // time, allow a third for large, slow factorizations.
            let cap = std::time::Duration::from_secs(2).max(third);
            elapsed + (third * 2).min(cap)
        }
    });

    let (phase, rows) =
        if let Some((phase, rows)) = reduced_phase(problem, prices, || budget.expired(start)) {
            (phase, Some(rows))
        } else {
            // Before the first HSD step, require a reduction to justify a probe.
            if (prices.is_none() && open) || budget.expired(start) {
                return None;
            }

            let mut phase = problem.clone();
            phase.set_objective(vec![0.; problem.num_vars()]).ok()?;
            (phase, None)
        };
    let mut simplex = super::simplex::Simplex::new(&phase).ok()?;

    // In a finite box each column can take its nearer endpoint at
    // zero cost. With more rows than columns this can repair several
    // rows per bound choice. Preserve the shorter open-box probe.
    if !open
        && phase.num_rows() > phase.num_vars()
        && let Some(x) = point
    {
        simplex.start_phase_one(&phase, x);
    }
    let result = simplex.solve_after(&phase, &budget, start, *iterations);
    *iterations = result.iterations;
    let Certificate::Infeasible { mut y } = result.certificate? else {
        return None;
    };

    if let Some(rows) = rows {
        let mut full = vec![0.; problem.num_rows()];

        for (i, v) in rows.into_iter().zip(y) {
            full[i] = v;
        }
        y = full;
    }

    let proof = Certificate::Infeasible { y };
    proof.verify(problem).then_some(proof)
}

// If propagation fixes much of an open box, minimize the largest row
// violation over that smaller box. The two sides of an equality get
// independent nonnegative prices. Only their signed difference on the
// original rows can certify infeasibility.
fn elastic_proof(
    problem: &Problem,
    settings: &Settings,
    start: Instant,
    spent: &mut (u64, u32),
) -> Option<Certificate> {
    let n = problem.num_vars();
    let vars = problem.var_bounds();

    if fixed_columns(problem) <= n / 8 || !open_box(problem) {
        return None;
    }

    let mut budget = settings.clone();
    budget.iteration_limit = (settings.iteration_limit / 2).min(4096);
    budget.time_limit = settings.time_limit.map(|t| t / 2);
    let expired = || budget.expired(start);
    let presolve::Reduction::Tightened(tight) = presolve::propagate(problem, None, expired) else {
        return None;
    };

    let newly_fixed = (0..n)
        .filter(|&j| {
            vars.upper()[j] - vars.lower()[j] > 1e-8 && tight.upper()[j] - tight.lower()[j] <= 1e-8
        })
        .count();

    if newly_fixed <= n / 8 || expired() {
        return None;
    }

    let rows = problem.row_bounds();
    let mut offsets = vec![0];
    let mut indices = Vec::new();
    let mut values = Vec::new();
    let mut rhs = Vec::new();
    let mut source = Vec::new();
    let slack = u32::try_from(n).ok()?;

    for i in 0..problem.num_rows() {
        if i % 256 == 0 && expired() {
            return None;
        }
        let (cols, coefficients) = problem.constraints().row(i);

        for (sign, side) in [(1., rows.lower()[i]), (-1., -rows.upper()[i])] {
            if side.is_finite() {
                indices.extend_from_slice(cols);
                indices.push(slack);
                values.extend(coefficients.iter().map(|&v| sign * v));
                values.push(1.);
                offsets.push(indices.len().try_into().ok()?);
                source.push((i, sign));
                rhs.push(side);
            }
        }
    }

    let mut costs = vec![0.; n];
    costs.push(1.);

    let mut lower = tight.lower().to_vec();
    let mut upper = tight.upper().to_vec();

    lower.push(0.);
    upper.push(f64::INFINITY);
    let phase = Problem::minimize(
        costs,
        Csr::from_raw_parts(rhs.len(), n.checked_add(1)?, offsets, indices, values).ok()?,
        Bounds::at_least(rhs).ok()?,
        Bounds::new(lower, upper).ok()?,
    )
    .ok()?;
    let result = first_order_probe(&phase, &budget, start, spent)?;

    if expired() {
        return None;
    }

    let mut y = vec![0.; problem.num_rows()];

    for ((i, sign), price) in source.into_iter().zip(result.y) {
        y[i] += sign * price.max(0.);
    }

    let proof = certificate::farkas(problem, &tight, y)?;
    (proof.verify(problem) && !expired()).then_some(proof)
}

/// Solves an LP with the homogeneous self-dual embedding, on one CPU thread
/// in `f64`. The settings' tolerance, limits and control apply as on the PDHG
/// path; the device, precision and thread count are ignored.
pub(super) fn solve(problem: &Problem, settings: &Settings, start: Instant) -> Solution {
    // Bound propagation proves some LPs infeasible before any step. The PDHG
    // path runs the same check, and the paper presolves with PSLP.
    let mut spent = (0, 0);

    let proof =
        presolve::inspect(problem, &mut Point::zero(problem), settings, start).or_else(|| {
            let large = problem.num_rows() >= 1024
                && settings.iteration_limit >= 2 * CHECK_EVERY
                && !settings.expired(start);
            let free = large && mostly_free(problem);

            // Paired rows can bound every free variable. Check this before
            // spending the auxiliary solve on an impossible improving ray.
            if free {
                let proof = phase_one_proof(problem, None, None, settings, start, &mut spent.0);

                if proof.is_some() || spent.0 != 0 {
                    return proof;
                }
            }

            recession_proof(problem, settings, start, &mut spent).or_else(|| {
                if large && !free && spent.0 == 0 && !settings.expired(start) {
                    elastic_proof(problem, settings, start, &mut spent)
                } else {
                    None
                }
            })
        });
    if let Some(proof) = proof {
        return finish(
            problem,
            start,
            proof.status(),
            Some(proof),
            None,
            spent.0,
            spent.1,
        );
    }

    Session::new(problem).run(problem, settings, start, spent)
}

fn finish(
    problem: &Problem,
    start: Instant,
    status: Status,
    certificate: Option<Certificate>,
    best: Option<(Vec<f64>, Vec<f64>, Kkt)>,
    iterations: u64,
    restarts: u32,
) -> Solution {
    let sign = problem.sense().sign();
    let (x, mut y, kkt) = match (status, best) {
        (Status::Infeasible | Status::Unbounded, _) | (_, None) => {
            let x = origin(problem);

            let y = vec![0.0; problem.num_rows()];
            let kkt = kkt::evaluate(problem, &x, &y, &mut Products::default());
            (x, y, kkt)
        }
        (_, Some(best)) => best,
    };

    for multiplier in &mut y {
        *multiplier *= sign;
    }

    Solution {
        status,
        certificate,
        x,
        y,
        objective: sign * kkt.primal_objective,
        dual_objective: sign * kkt.dual_objective,
        residuals: Residuals {
            primal: kkt.primal,
            dual: kkt.dual,
            gap: kkt.gap,
        },
        iterations,
        restarts,
        solve_time: start.elapsed(),
    }
}

/// Sum the magnitude of priced row violations before they cancel in the gap.
fn priced_row_error(rows: &Bounds, activity: &[f64], prices: &[f64]) -> f64 {
    activity
        .iter()
        .zip(prices)
        .enumerate()
        .map(|(i, (&a, &y))| {
            let feasible = a.clamp(rows.lower()[i], rows.upper()[i]);
            (y * (a - feasible)).abs()
        })
        .sum()
}

/// The state of one solve.
struct Session {
    scaling: Scaling,
    embedding: Embedding,
    /// The base step `λ = ν/‖A‖`.
    base: f64,
}

/// Outcome of one evaluation of a restart point.
struct Evaluation {
    /// The share `κ/(τ + κ)` of eq. 62.
    ratio: f64,
    kkt: Option<Kkt>,
    candidate: Option<(Vec<f64>, Vec<f64>)>,
    certificate: Option<Certificate>,
}

impl Session {
    fn new(problem: &Problem) -> Self {
        let sign = problem.sense().sign();
        let (rows, vars) = (problem.row_bounds(), problem.var_bounds());
        let (mut scaling, a) = Scaling::new(problem.constraints(), rows, problem.objective(), &[]);
        scaling.scale_lp_costs(problem.objective(), vars);

        let norm = scaling::scaled_norm(&a);
        let base = if norm > 0.0 { STEP_SAFETY / norm } else { 1.0 };
        let embedding = Embedding::new(
            a,
            scaling.objective(problem.objective().iter().map(|c| sign * c)),
            (
                scaling.vars(vars.lower().iter().copied()),
                scaling.vars(vars.upper().iter().copied()),
            ),
            (
                scaling.rows(rows.lower().iter().copied()),
                scaling.rows(rows.upper().iter().copied()),
            ),
        );

        Self {
            scaling,
            embedding,
            base,
        }
    }

    /// Maps `(x/τ, y/τ)` to original units, clamping `x` to its bounds.
    fn point(&self, problem: &Problem, z: &Homogeneous) -> (Vec<f64>, Vec<f64>) {
        let mut x: Vec<f64> = z.x.iter().map(|v| v / z.tau).collect();
        let mut y: Vec<f64> = z.y.iter().map(|v| v / z.tau).collect();
        self.scaling.to_original(&mut x, &mut y);

        let vars = problem.var_bounds();

        for ((x, &lower), &upper) in x.iter_mut().zip(vars.lower()).zip(vars.upper()) {
            *x = x.clamp(lower, upper);
        }

        (x, y)
    }

    fn run(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        start: Instant,
        mut spent: (u64, u32),
    ) -> Solution {
        let (rows, cols) = (problem.num_rows(), problem.num_vars());
        let embedding = &self.embedding;
        let mut work = embedding.work();
        let mut weight = Weight::INITIAL;
        let mut steps = Steps::new(self.base, weight.value);
        let mut histories = [History([1.0; 3]); 2];
        let mut anchor = Homogeneous::anchor(cols, rows);
        let mut z = anchor.clone();
        let mut image = anchor.clone();
        let (mut iterations, mut epoch, mut restarts) = (spent.0, 0_u64, spent.1);
        let (mut initial_error, mut last_error) = (f64::INFINITY, f64::INFINITY);
        let mut measure_initial = false;
        let mut tried_basis = false;
        let zero_cost = problem.objective().iter().all(|&c| c == 0.);
        let open = open_box(problem);
        let threshold = if open {
            settings.tolerance.max(0.1)
        } else {
            settings.tolerance
        };

        let pivots = 4 * (rows as u64 + cols as u64);
        let prefer_polish =
            open && pivots <= OPEN_PHASE_PIVOTS && fixed_columns(problem) <= cols / 2;

        let mut tried_phase = false;
        let mut best: Option<(Vec<f64>, Vec<f64>, Kkt)> = None;

        let (status, certificate) = loop {
            settings.report(iterations);

            if iterations >= settings.iteration_limit {
                break (Status::IterationLimit, None);
            }
            if settings.expired(start) {
                break (Status::TimeLimit, None);
            }

            let batch = CHECK_EVERY.min(settings.iteration_limit - iterations);
            let mut error = f64::INFINITY;

            for k in 0..batch {
                embedding.step(&z, steps, &mut histories, &mut work, &mut image);

                if measure_initial && k == 0 {
                    initial_error = embedding.fixed_point_error(&z, &image, steps, &mut work);
                    measure_initial = false;
                }
                if k + 1 == batch {
                    error = embedding.fixed_point_error(&z, &image, steps, &mut work);
                }

                // Reflected Halpern: z ← w(2T(z) − z) + (1 − w)z⁰.
                #[allow(clippy::cast_precision_loss)]
                let w = (epoch + 1) as f64 / (epoch + 2) as f64;
                let halpern = |z: &mut f64, t: f64, a: f64| *z = w * (2.0 * t - *z) + (1.0 - w) * a;
                halpern(&mut z.tau, image.tau, anchor.tau);
                halpern(&mut z.alpha, image.alpha, anchor.alpha);

                for ((z, &t), &a) in z.x.iter_mut().zip(&image.x).zip(&anchor.x) {
                    halpern(z, t, a);
                }

                for ((z, &t), &a) in z.y.iter_mut().zip(&image.y).zip(&anchor.y) {
                    halpern(z, t, a);
                }

                epoch += 1;
            }
            iterations += batch;

            if !error.is_finite() || !image.largest_block().is_finite() {
                break (Status::NumericalError, None);
            }

            let evaluation =
                self.evaluate(problem, settings, &image, &anchor, &mut work, &best, start);

            if let Some(proof) = evaluation.certificate {
                break (proof.status(), Some(proof));
            }

            let probe = match (&evaluation.kkt, &best) {
                (Some(kkt), Some((_, _, previous))) => {
                    // When polishing fits in the phase I budget, wait for two
                    // primal violations above 1 + ‖b‖. A tenfold drop in τ
                    // suggests a ray. With most columns fixed, phase I can
                    // also be much cheaper than its cap.
                    let wait = prefer_polish && image.tau >= 0.1 * anchor.tau;
                    let missed = |k: &Kkt| k.primal > threshold && (!wait || k.global_primal > 1.);

                    (open || iterations == 2 * CHECK_EVERY)
                        && missed(kkt)
                        && evaluation.ratio < 0.1
                        && missed(previous)
                }
                // A zero objective rules out improving directions. A ray
                // can prevent the first two checks or keep τ at zero across
                // a restart after an earlier finite candidate.
                (None, previous) if zero_cost => {
                    (previous.is_none() && iterations - spent.0 == 2 * CHECK_EVERY)
                        || (anchor.tau == 0.
                            && image.tau == 0.
                            && evaluation.ratio > CERTIFICATE_GATE)
                }
                _ => false,
            };

            if !tried_phase
                && probe
                && settings.iteration_limit - iterations >= 2 * CHECK_EVERY
                && !settings.expired(start)
            {
                let mut ray;
                let prices = if let Some((_, y)) = &evaluation.candidate {
                    y
                } else {
                    ray = image.y.clone();
                    self.scaling.to_original(&mut [], &mut ray);
                    &ray
                };

                let before = iterations;
                tried_phase = true;

                if let Some(proof) = phase_one_proof(
                    problem,
                    Some(prices),
                    evaluation.candidate.as_ref().map(|(x, _)| x.as_slice()),
                    settings,
                    start,
                    &mut iterations,
                ) {
                    break (Status::Infeasible, Some(proof));
                }
                spent.0 += iterations - before;
            }

            if let (Some((x, y)), Some(kkt)) = (evaluation.candidate, evaluation.kkt) {
                let converged = kkt.worst() <= settings.tolerance;
                // A well-resolved normwise dual with a material primal
                // residual can hide inconsistent rows. The local price
                // error still counts for convergence.
                let resolved = settings.tolerance * 0.01;
                let suspect = converged && kkt.primal > resolved && kkt.global_dual <= resolved;

                // A basis has one column per row. Before one step per
                // row, require proportionally larger priced violations.
                // Only a converged evaluation leaves Ax in original units.
                let active = iterations - spent.0;
                let reserve = settings.iteration_limit - iterations >= 2 * pivots;
                let early = reserve
                    && kkt.primal > resolved
                    && kkt.global_dual <= settings.tolerance
                    && (active >= rows as u64
                        || (converged
                            && priced_row_error(problem.row_bounds(), &work.activity, &y)
                                / kkt.primal_objective.abs().max(1.)
                                > settings.tolerance * (rows as f64 / active as f64)));

                let near = kkt.worst() > resolved
                    && ((active >= pivots && kkt.worst() <= 8. * settings.tolerance)
                        || ((early || active >= (4 * pivots).max(2 * CHECK_EVERY))
                            && kkt.worst() <= 0.01))
                    && (converged || reserve);

                if !tried_basis
                    && (suspect || near)
                    && iterations < settings.iteration_limit
                    && !settings.expired(start)
                    && let Ok(mut basis) = super::simplex::Simplex::automatic(
                        problem,
                        settings.iteration_limit - iterations,
                    )
                {
                    let mut budget = settings.clone();
                    tried_basis = true;
                    budget.iteration_limit = budget
                        .iteration_limit
                        .min(iterations.saturating_add(pivots));
                    let mut polished = basis.solve_after(problem, &budget, start, iterations);
                    iterations = polished.iterations;

                    let residuals = polished.residuals;
                    let improved = [residuals.primal, residuals.dual, residuals.gap]
                        .into_iter()
                        .all(|v| v <= settings.tolerance && v < kkt.worst());

                    if polished
                        .certificate
                        .as_ref()
                        .is_some_and(|c| c.verify(problem))
                        || (polished.status == Status::Optimal && improved)
                    {
                        polished.restarts = restarts;
                        polished.solve_time = start.elapsed();
                        return polished;
                    }
                }

                if converged {
                    best = Some((x, y, kkt));

                    if suspect && iterations >= settings.iteration_limit {
                        break (Status::IterationLimit, None);
                    }
                    if suspect && settings.expired(start) {
                        break (Status::TimeLimit, None);
                    }
                    break (Status::Optimal, None);
                }

                if best
                    .as_ref()
                    .is_none_or(|(_, _, b)| kkt.worst() < b.worst())
                {
                    best = Some((x, y, kkt));
                }
            }

            #[allow(clippy::cast_precision_loss)]
            let restart = iterations - spent.0 == CHECK_EVERY
                || error <= SUFFICIENT_DECAY * initial_error
                || (error <= NECESSARY_DECAY * initial_error && error > last_error)
                || epoch as f64 >= ARTIFICIAL_RESTART * (iterations - spent.0) as f64;

            last_error = error;

            if restart {
                let primal = image
                    .x
                    .iter()
                    .zip(&anchor.x)
                    .map(|(a, b)| (a - b).powi(2))
                    .sum::<f64>()
                    + self.base * self.base / STEP_SAFETY * (image.tau - anchor.tau).powi(2);

                let dual = image
                    .y
                    .iter()
                    .zip(&anchor.y)
                    .map(|(a, b)| (a - b).powi(2))
                    .sum::<f64>()
                    + (image.alpha - anchor.alpha).powi(2);
                weight.update(
                    (primal.sqrt(), dual.sqrt()),
                    evaluation.kkt,
                    image.tau,
                    evaluation.ratio,
                );

                let factor = gauge(&image);
                image.scale(factor);

                for history in &mut histories {
                    history.0.iter_mut().for_each(|s| *s *= factor);
                }

                // The next step overwrites the entire image.
                std::mem::swap(&mut anchor, &mut image);
                z.tau = anchor.tau;
                z.alpha = anchor.alpha;
                z.x.copy_from_slice(&anchor.x);
                z.y.copy_from_slice(&anchor.y);
                steps = Steps::new(self.base, weight.value);
                epoch = 0;
                restarts += 1;
                last_error = f64::INFINITY;
                measure_initial = true;
            }
        };

        finish(
            problem,
            start,
            status,
            certificate,
            best,
            iterations,
            restarts,
        )
    }

    /// Measures the restart point `T(z)`: optimality while `τ > 0`, and the
    /// direct and displacement rays of eq. 66 whenever the paper's tests
    /// suggest one. Rays are checked in original units by the same f64
    /// tests as [`Certificate::verify`].
    #[allow(clippy::too_many_arguments)]
    fn evaluate(
        &self,
        problem: &Problem,
        settings: &Settings,
        image: &Homogeneous,
        anchor: &Homogeneous,
        products: &mut Products,
        best: &Option<(Vec<f64>, Vec<f64>, Kkt)>,
        start: Instant,
    ) -> Evaluation {
        let embedding = &self.embedding;
        embedding.at.mul_vec(&image.y, &mut products.aty);
        let kappa = embedding.relaxed_gap(image, &products.aty).max(0.0);
        let ratio = if kappa + image.tau > 0.0 {
            kappa / (kappa + image.tau)
        } else {
            0.0
        };

        let (candidate, kkt) = if image.tau > 0.0 && ratio < OPTIMALITY_GATE {
            let (x, y) = self.point(problem, image);
            let kkt = kkt::evaluate(problem, &x, &y, products);
            (Some((x, y)), Some(kkt))
        } else {
            (None, None)
        };

        if kkt.is_some_and(|k| k.worst() <= settings.tolerance) {
            return Evaluation {
                ratio,
                kkt,
                candidate,
                certificate: None,
            };
        }

        // A candidate still needs the rounding trials even if the raw
        // prices fail the residual screen.
        let direct = candidate.is_some()
            || ratio > CERTIFICATE_GATE
            || image.tau / scaling::norm(&image.x).max(scaling::norm(&image.y)) < 1e-10;

        let mut certificate = None;
        let ax = &mut products.activity;
        let aty: &mut [f64] = if candidate.is_some() {
            &mut []
        } else {
            &mut products.aty
        };

        for base in [None, Some(anchor)] {
            let (mut x, mut y) = match base {
                None if direct => (image.x.clone(), image.y.clone()),
                None => continue,
                Some(base) => embedding.displacement(image, base),
            };

            // The gap already supplied the direct product. A KKT check
            // overwrites it only when the residual screen is bypassed.
            if base.is_some() && candidate.is_none() {
                embedding.at.mul_vec(&y, aty);
            }

            embedding.a.mul_vec(&x, ax);
            self.scaling.to_original(&mut x, &mut y);
            self.scaling.original_products(ax, aty);

            if candidate.is_some() || farkas_residual(problem, &y, aty) <= RAY_SCREEN {
                certificate = certificate::farkas(problem, problem.var_bounds(), y);
            }

            if certificate.is_none() && recession_residual(problem, &x, ax) <= RAY_SCREEN {
                let points = best
                    .iter()
                    .map(|(x, _, _)| x.clone())
                    .chain(candidate.iter().map(|(x, _)| x.clone()));

                let origin = origin(problem);

                let direction = certificate::checked_ray(x, |d| certificate::improves(problem, d));
                certificate = direction.and_then(|d| {
                    certificate::unbounded(
                        problem,
                        points.chain([origin]).collect::<Vec<_>>(),
                        d,
                        || settings.expired(start),
                    )
                });
            }

            if certificate.is_some() {
                break;
            }
        }

        Evaluation {
            ratio,
            kkt,
            candidate,
            certificate,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Precision, Solver};

    #[test]
    fn return_trips_close_balances_before_completing_free_slacks() {
        let mut p = Problem::minimize(
            vec![0.; 7],
            Csr::from_triplets(
                7,
                7,
                [
                    (0, 0, 1.),
                    (0, 2, 1.),
                    (1, 1, 1.),
                    (1, 3, 1.),
                    (2, 0, -1.),
                    (2, 1, 1.),
                    (2, 2, -1.),
                    (2, 3, 1.),
                    (3, 0, 1.),
                    (3, 1, -1.),
                    (4, 2, 1.),
                    (4, 3, -1.),
                    (5, 0, 2.5),
                    (5, 4, 1.),
                    (6, 1, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![1., 1., 0., 0., 0., 3., 0.],
                vec![1., 1., 0., 0., 0., 3., 0.5],
            )
            .unwrap(),
            Bounds::new(
                vec![0., 0., 0., 0., f64::NEG_INFINITY, 0., 0.],
                vec![1., 1., 1., 1., f64::INFINITY, 1., 1.],
            )
            .unwrap(),
        )
        .unwrap();
        assert!(circulation_anchor(&p, || true).is_none());
        let x = circulation_anchor(&p, || false).unwrap();
        assert_eq!(x, [0.5, 0.5, 0.5, 0.5, 1.75, 0., 0.]);
        p.set_row_bounds(
            Bounds::new(
                vec![1., 1., 0., 0., 0., 3., 0.],
                vec![1., 1., 0., 0., 0., 3., 0.25],
            )
            .unwrap(),
        )
        .unwrap();
        assert!(circulation_anchor(&p, || false).is_none());
    }

    #[test]
    fn forward_transfers_keep_earlier_balances_and_replay_side_constraints() {
        let mut p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(
                3,
                3,
                [(0, 0, 1.), (0, 1, 1.), (1, 0, 16.), (1, 2, 1.), (2, 1, 1.)],
            )
            .unwrap(),
            Bounds::new(vec![1., 1., 0.], vec![1.; 3]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        assert!(forward_anchor(&p, || true).is_none());
        let x = forward_anchor(&p, || false).unwrap();
        assert_eq!(x, [1. / 16., 15. / 16., 0.]);
        p.set_row_bounds(Bounds::new(vec![1., 1., 0.], vec![1., 1., 0.5]).unwrap())
            .unwrap();
        assert!(forward_anchor(&p, || false).is_none());
    }

    #[test]
    fn reduced_phase_lifts_only_a_separating_multiplier() {
        // Propagation fixes the dummy column. Each pair of the other
        // variables must sum to at least one, but the total is at most one.
        let mut entries: Vec<_> = (0..1024).map(|i| (i, 3, 1.)).collect();
        entries.extend([
            (1024, 0, 1.),
            (1024, 1, 1.),
            (1025, 1, 1.),
            (1025, 2, 1.),
            (1026, 2, 1.),
            (1026, 0, 1.),
            (1027, 0, -1.),
            (1027, 1, -1.),
            (1027, 2, -1.),
        ]);
        let mut lower = vec![1.; 1028];
        lower[1027] = -1.;
        let mut p = Problem::minimize(
            vec![0.; 4],
            Csr::from_triplets(1028, 4, entries).unwrap(),
            Bounds::at_least(lower.clone()).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();
        assert!(reduced_phase(&p, None, || true).is_none());
        let (_, rows) = reduced_phase(&p, None, || false).unwrap();
        assert_eq!(rows, [1024, 1025, 1026, 1027]);
        let settings = Settings::default();
        let mut it = 0;
        let proof = phase_one_proof(&p, None, None, &settings, Instant::now(), &mut it).unwrap();
        assert!(proof.verify(&p));
        lower[1027] = -2.;
        p.set_row_bounds(Bounds::at_least(lower).unwrap()).unwrap();
        assert!(!proof.verify(&p));
        assert!(phase_one_proof(&p, None, None, &settings, Instant::now(), &mut it).is_none());
    }

    #[test]
    fn paired_finite_bounds_take_priority_over_an_apparent_improving_ray() {
        // The first eight rows imply 3|x| + |y| <= t and
        // 3|z| + |w| <= t. With t <= 1, x + z cannot equal one.
        let mut entries = Vec::new();

        for i in 0..8 {
            let j = 2 * (i / 4);
            entries.extend([
                (i, j, if i % 4 < 2 { 3. } else { -3. }),
                (i, j + 1, if i % 2 == 0 { 1. } else { -1. }),
                (i, 4, -1.),
            ]);
        }

        entries.extend([(8, 0, 1.), (8, 2, 1.)]);
        entries.extend((9..1024).map(|i| (i, 4, 1.)));
        let mut lower = vec![f64::NEG_INFINITY; 1024];
        lower[8] = 1.;
        let mut upper = vec![1.; 1024];
        upper[..8].fill(0.);
        let mut lo = vec![f64::NEG_INFINITY; 5];
        lo[4] = 0.;
        let mut hi = vec![f64::INFINITY; 5];
        hi[4] = 1.;
        let p = Problem::minimize(
            vec![-1., 0., 0., 0., 0.],
            Csr::from_triplets(1024, 5, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap();

        let settings = Settings {
            iteration_limit: 2 * CHECK_EVERY,
            ..Settings::default()
        };
        let result = super::solve(&p, &settings, Instant::now());
        assert_eq!(result.status, Status::Infeasible);
        assert!(result.certificate.unwrap().verify(&p));
        assert!(result.iterations <= settings.iteration_limit);
    }

    #[test]
    fn elastic_prices_must_separate_the_original_rows() {
        // Each pair must cover one unit. The equality allows only one
        // in total. The last row fixes three other columns to zero.
        let entries =
            (0..3).flat_map(|i| [(i, i, 1.), (i, (i + 1) % 3, 1.), (3, i, 1.), (4, i + 3, 1.)]);

        let rows = |total| {
            Bounds::new(
                vec![1., 1., 1., total, f64::NEG_INFINITY],
                vec![f64::INFINITY, f64::INFINITY, f64::INFINITY, total, 0.],
            )
            .unwrap()
        };
        let mut p = Problem::minimize(
            vec![0.; 9],
            Csr::from_triplets(5, 9, entries).unwrap(),
            rows(1.),
            Bounds::new(
                vec![0.; 9],
                vec![1., 1., 1., 1., 1., 1., 0., 0., f64::INFINITY],
            )
            .unwrap(),
        )
        .unwrap();

        let settings = Settings {
            iteration_limit: 1024,
            ..Settings::default()
        };

        let mut spent = (0, 0);
        let proof = elastic_proof(&p, &settings, Instant::now(), &mut spent).unwrap();
        assert!(spent.0 > 0 && spent.0 <= settings.iteration_limit / 2);
        assert!(proof.verify(&p));
        p.set_row_bounds(rows(1.5)).unwrap();
        assert!(!proof.verify(&p));
        assert!(elastic_proof(&p, &settings, Instant::now(), &mut (0, 0)).is_none());
    }

    #[test]
    fn priced_rows_can_isolate_a_free_column_conflict() {
        let entries = (0..1024).flat_map(|i| [(i, 0, 1.), (i, 1, 1.)]);
        let mut rhs = vec![0.; 1024];
        rhs[1023] = 1.;
        let mut p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(1024, 2, entries).unwrap(),
            Bounds::equal_to(rhs).unwrap(),
            Bounds::free(2),
        )
        .unwrap();

        let trial = |prices: &[f64]| {
            phase_one_proof(
                &p,
                Some(prices),
                None,
                &Settings::default(),
                Instant::now(),
                &mut 400,
            )
        };

        let mut prices = vec![1.; 1024];
        prices[1023] = 0.;
        assert!(trial(&prices).is_none());
        prices[1023] = -2.;
        let proof = trial(&prices).unwrap();
        assert!(proof.verify(&p));
        p.set_row_bounds(Bounds::equal_to(vec![0.; 1024]).unwrap())
            .unwrap();
        assert!(!proof.verify(&p));
    }

    #[test]
    fn half_box_can_supply_a_point_but_cannot_rule_out_a_vertex() {
        let mut p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(8, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.)]).unwrap(),
            Bounds::new(vec![1., 0., 0., 0., 0., 0., 0., 0.], vec![1.; 8]).unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();

        let mut it = 0;
        let settings = Settings::default();
        assert_eq!(
            half_anchor(&p, &settings, Instant::now(), &mut it).unwrap(),
            [0.5, 0.5]
        );
        p.set_row_bounds(Bounds::new(vec![1., 1., 0., 0., 0., 0., 0., 0.], vec![1.; 8]).unwrap())
            .unwrap();
        assert!(half_anchor(&p, &settings, Instant::now(), &mut it).is_none());
        assert!(certificate::is_feasible(&p, &[1., 0.]));
    }

    #[test]
    fn interior_search_can_recover_thirds_and_respects_the_remaining_budget() {
        // A unit sum and two inequalities force x = 1/3 and y = 2/3.
        // The last coordinate is an independent improving direction.
        let mut p = Problem::minimize(
            vec![0., 0., -1.],
            Csr::from_triplets(3, 3, [(0, 0, 1.), (0, 1, 1.), (1, 0, 3.), (2, 0, 3.)]).unwrap(),
            Bounds::new(vec![1., 1., f64::NEG_INFINITY], vec![1., f64::INFINITY, 1.]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        let mut phase = p.clone();
        phase.set_objective(vec![0.; 3]).unwrap();
        let mut spent = (5, 0);
        let mut settings = Settings {
            iteration_limit: 6,
            ..Settings::default()
        };

        let direction = [0., 0., 1.];
        assert!(
            interior_anchor(
                &p,
                &phase,
                &direction,
                &settings,
                Instant::now(),
                &mut spent
            )
            .is_none()
        );
        assert_eq!(spent.0, 6);
        settings.iteration_limit = 1000;
        let proof = interior_anchor(
            &p,
            &phase,
            &direction,
            &settings,
            Instant::now(),
            &mut spent,
        )
        .unwrap();
        assert!(proof.verify(&p));
        assert!(spent.0 > 6 && spent.0 <= settings.iteration_limit);
        p.set_objective(vec![0.; 3]).unwrap();
        assert!(!proof.verify(&p));
    }

    #[test]
    fn grid_repair_moves_shared_columns_and_replays_original_rows() {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, 1.), (1, 1, 1.), (1, 2, 1.)]).unwrap(),
            Bounds::equal_to(vec![1.; 2]).unwrap(),
            Bounds::new(vec![0., 0., 0.], vec![0., 1., 0.]).unwrap(),
        )
        .unwrap();

        let mut iterations = 0;
        let mut repair = |v, settings: &Settings| {
            correct_anchor(
                &p,
                &mut p.clone(),
                &[0., v, 0.],
                settings,
                Instant::now(),
                &mut iterations,
            )
        };

        let settings = Settings::default();
        assert!(repair(1. - 4. / GRID, &settings).is_none());
        assert!(
            repair(
                1. - 1. / GRID,
                &Settings {
                    iteration_limit: 0,
                    ..Settings::default()
                }
            )
            .is_none()
        );
        assert_eq!(repair(1. - 1. / GRID, &settings).unwrap(), [0., 1., 0.]);
        assert!(iterations > 0);

        // The shifted LP can return a numerically optimal correction,
        // but no binary64 value satisfies 3x = 1 exactly.
        let third = Problem::minimize(
            vec![0.],
            Csr::from_triplets(1, 1, [(0, 0, 3.)]).unwrap(),
            Bounds::equal_to(vec![1.]).unwrap(),
            Bounds::new(vec![0.], vec![1.]).unwrap(),
        )
        .unwrap();
        assert!(
            correct_anchor(
                &third,
                &mut third.clone(),
                &[1. / 3.],
                &settings,
                Instant::now(),
                &mut 0
            )
            .is_none()
        );
    }

    #[test]
    fn unit_cover_rejects_missed_rows_and_respects_cancellation() {
        let mut p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 0, 1.), (1, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![1.; 2]).unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();
        assert_eq!(unit_cover(&p, || false).unwrap(), [1., 0.]);
        assert!(unit_cover(&p, || true).is_none());
        p.set_var_bounds(Bounds::new(vec![0.; 2], vec![0., 1.]).unwrap())
            .unwrap();
        assert!(unit_cover(&p, || false).is_none());
    }

    #[test]
    fn phase_one_uses_the_point_to_reach_a_conflict_with_few_pivots() {
        let n = 16;
        let entries = (0..n).map(|i| (i, i, 1.)).chain([(n, 0, -1.)]);

        let mut lower = vec![1.; n + 1];
        lower[0] = 0.75;
        lower[n] = -0.25;
        let mut problem = Problem::minimize(
            vec![-1.; n],
            Csr::from_triplets(n + 1, n, entries).unwrap(),
            Bounds::at_least(lower.clone()).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap();

        // Start near the common upper bounds. Only x0 conflicts.
        let settings = Settings {
            iteration_limit: 408,
            ..Settings::default()
        };

        let mut iterations = 400;
        let proof = phase_one_proof(
            &problem,
            Some(&vec![0.; n + 1]),
            Some(&vec![0.9; n]),
            &settings,
            Instant::now(),
            &mut iterations,
        )
        .unwrap();

        assert!(iterations <= 404);
        assert!(proof.verify(&problem));
        lower[n] = -1.;
        problem
            .set_row_bounds(Bounds::at_least(lower).unwrap())
            .unwrap();
        assert!(!proof.verify(&problem));
    }

    #[test]
    fn phase_one_returns_only_separating_original_multipliers() {
        let mut p = Problem::minimize(
            vec![-1.],
            Csr::from_triplets(2, 1, [(0, 0, 1.), (1, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![0., 1.]).unwrap(),
            Bounds::new(vec![0.], vec![2.]).unwrap(),
        )
        .unwrap();

        let settings = Settings::default();
        let mut iterations = 400;
        let proof =
            phase_one_proof(&p, None, None, &settings, Instant::now(), &mut iterations).unwrap();
        assert!(proof.verify(&p));
        p.set_row_bounds(Bounds::equal_to(vec![1., 1.]).unwrap())
            .unwrap();
        assert!(!proof.verify(&p));
        assert!(
            phase_one_proof(&p, None, None, &settings, Instant::now(), &mut iterations).is_none()
        );
    }

    #[test]
    fn a_scaled_equality_can_converge_within_the_open_box_budget() {
        let n = 256;
        let entries = (0..n).map(|i| (i, i, if i == 0 { 2048. } else { 1. }));
        let problem = Problem::minimize(
            vec![1.; n],
            Csr::from_triplets(n, n, entries).unwrap(),
            Bounds::equal_to(vec![1.; n]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap();

        let settings = Settings {
            tolerance: 1e-4,
            iteration_limit: 1200,
            ..Settings::default()
        };
        let result = Solver::new_hsd(&problem, settings).unwrap().solve();

        assert_eq!(result.status, Status::Optimal);
        assert!(result.iterations <= 1200);
        assert!((2048. * result.x[0] - 1.).abs() <= 1e-4);
        assert!(result.x[1..].iter().all(|v| (v - 1.).abs() <= 1e-4));
        assert!((result.objective - (255. + 1. / 2048.)).abs() <= 1e-4);
    }

    #[test]
    fn zero_cost_cycle_gets_a_proof_without_a_primal_candidate() {
        // Multipliers (1, 3, 3, 1) sum these rows to 0 >= 8.
        let entries = [
            (0, 0, 1.),
            (0, 1, -3.),
            (1, 1, 1.),
            (1, 2, -3.),
            (2, 2, 3.),
            (2, 3, -1.),
            (3, 3, 3.),
            (3, 0, -1.),
        ];
        let mut problem = Problem::minimize(
            vec![0.; 4],
            Csr::from_triplets(4, 4, entries).unwrap(),
            Bounds::at_least(vec![1.; 4]).unwrap(),
            Bounds::nonnegative(4),
        )
        .unwrap();

        let settings = Settings {
            tolerance: 1e-4,
            iteration_limit: 1000,
            ..Settings::default()
        };
        let result = Solver::new_hsd(&problem, settings.clone()).unwrap().solve();

        assert_eq!(result.status, Status::Infeasible);
        assert!(result.iterations <= settings.iteration_limit);
        let proof = result.certificate.unwrap();
        assert!(proof.verify(&problem));

        problem
            .set_row_bounds(Bounds::at_least(vec![0.; 4]).unwrap())
            .unwrap();
        assert!(!proof.verify(&problem));
        let result = Solver::new_hsd(&problem, settings).unwrap().solve();
        assert_eq!(result.status, Status::Optimal);
        assert!(result.certificate.is_none());
    }

    #[test]
    fn stalled_open_box_proves_the_odd_cycle_conflict_within_budget() {
        // Summing the pair inequalities gives 2 sum(x) >= 17.
        // The last row requires sum(x) <= 8.
        let entries = (0..17).flat_map(|i| [(i, i, 1.), (i, (i + 1) % 17, 1.), (17, i, -1.)]);
        let mut lower = vec![1.; 18];
        lower[17] = -8.;
        let mut cost = vec![1.; 17];
        cost[0] = 100_000.;
        let mut p = Problem::minimize(
            cost,
            Csr::from_triplets(18, 17, entries).unwrap(),
            Bounds::at_least(lower.clone()).unwrap(),
            Bounds::at_most(vec![2.; 17]).unwrap(),
        )
        .unwrap();

        let settings = Settings {
            tolerance: 1e-4,
            iteration_limit: 1000,
            ..Settings::default()
        };
        let result = Solver::new_hsd(&p, settings.clone()).unwrap().solve();
        assert_eq!(result.status, Status::Infeasible);
        assert!(result.iterations <= settings.iteration_limit);
        let proof = result.certificate.unwrap();
        assert!(proof.verify(&p));

        p.set_offset(1e9).unwrap();
        let shifted = Solver::new_hsd(&p, settings.clone()).unwrap().solve();
        assert_eq!(shifted.status, Status::Infeasible);
        assert!(shifted.certificate.unwrap().verify(&p));
        p.set_offset(0.).unwrap();

        // The half assignment is feasible after relaxing the last row.
        lower[17] = -8.5;
        p.set_row_bounds(Bounds::at_least(lower).unwrap()).unwrap();
        assert!(!proof.verify(&p));
        let result = Solver::new_hsd(&p, settings.clone()).unwrap().solve();
        assert!(result.iterations <= settings.iteration_limit);
        assert!(result.certificate.is_none());
    }

    #[test]
    fn shared_slack_repairs_must_preserve_neighboring_rows() {
        for lower in [0., 1.] {
            let a = Csr::from_triplets(2, 1, [(0, 0, 3.), (1, 0, 3.)]).unwrap();
            let columns = a.transpose();
            let p = Problem::minimize(
                vec![0.],
                a,
                Bounds::new(vec![f64::NEG_INFINITY, lower], vec![1., f64::INFINITY]).unwrap(),
                Bounds::new(vec![0.], vec![1.]).unwrap(),
            )
            .unwrap();

            let initial = (1_f64 / 3.).next_up();
            let mut point = [initial];
            assert!(!certificate::is_feasible(&p, &point));
            repair_shared(&p, &columns, &mut point, || false);

            if lower == 0. {
                assert!(certificate::is_feasible(&p, &point));
            } else {
                assert_eq!(point, [initial]);
            }
        }
    }

    #[cfg(feature = "direct")]
    #[test]
    fn short_columns_give_the_recession_ray_a_feasible_start() {
        let n = 8;
        let entries = (0..n).flat_map(|i| [(i, i, 1.), (i, (i + 1) % n, -1.), (i, i + n, 0.5)]);

        let mut upper = vec![f64::INFINITY; 2 * n + 1];
        upper[..n].fill(0.25);
        let mut cost = vec![0.; 2 * n + 1];
        cost[2 * n] = -1.;
        let problem = Problem::minimize(
            cost,
            Csr::from_triplets(n, 2 * n + 1, entries).unwrap(),
            Bounds::equal_to(vec![1.; n]).unwrap(),
            Bounds::new(vec![0.; 2 * n + 1], upper).unwrap(),
        )
        .unwrap();

        let mut spent = (0, 0);
        let proof =
            recession_proof(&problem, &Settings::default(), Instant::now(), &mut spent).unwrap();
        assert!(matches!(proof, Certificate::Unbounded { .. }));
        assert!(proof.verify(&problem));
        assert!(spent.0 <= 2 * n as u64);
    }

    #[test]
    fn recession_ray_needs_an_anchor_on_the_original_rows() {
        let a = Csr::from_triplets(2, 4, [(0, 0, 1.), (1, 1, 1.), (1, 2, 1.)]).unwrap();
        let p = Problem::minimize(
            vec![-1., 0., 0., 0.],
            a,
            Bounds::new(vec![0., 1.], vec![f64::INFINITY, 1.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![f64::INFINITY, 1., 1., 1.]).unwrap(),
        )
        .unwrap();
        assert!(!certificate::is_feasible(&p, &origin(&p)));
        let mut spent = (0, 0);
        let proof = recession_proof(&p, &Settings::default(), Instant::now(), &mut spent).unwrap();
        assert!(matches!(proof, Certificate::Unbounded { .. }) && proof.verify(&p));
        let mut impossible = p.clone();
        impossible
            .set_row_bounds(Bounds::at_least(vec![0., 3.]).unwrap())
            .unwrap();
        assert!(!proof.verify(&impossible));
        let trial = recession_proof(
            &impossible,
            &Settings::default(),
            Instant::now(),
            &mut (0, 0),
        );
        assert!(
            trial.is_none_or(
                |c| matches!(c, Certificate::Infeasible { .. }) && c.verify(&impossible)
            )
        );
    }

    /// SplitMix64, enough for reproducible random instances.
    struct Rng(u64);

    impl Rng {
        fn unit(&mut self) -> f64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            #[allow(clippy::cast_precision_loss)]
            let unit = ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64;
            unit
        }

        fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.unit()
        }

        fn vector(&mut self, len: usize, magnitude: f64) -> Vec<f64> {
            (0..len)
                .map(|_| self.range(-magnitude, magnitude))
                .collect()
        }

        /// Free, one-sided, boxed and fixed endpoints in equal measure.
        fn bounds(&mut self, len: usize) -> (Vec<f64>, Vec<f64>) {
            (0..len)
                .map(|_| {
                    let (a, b) = (self.range(-2.0, 1.0), self.range(0.0, 2.0));

                    match (self.unit() * 5.0) as u32 {
                        0 => (f64::NEG_INFINITY, f64::INFINITY),
                        1 => (a, f64::INFINITY),
                        2 => (f64::NEG_INFINITY, b),
                        3 => (a, a + b),
                        _ => (a, a),
                    }
                })
                .unzip()
        }

        fn embedding(&mut self, rows: usize, cols: usize) -> Embedding {
            let mut entries = Vec::new();

            for i in 0..rows {
                for j in 0..cols {
                    if self.unit() < 0.6 {
                        entries.push((i, j, self.range(-2.0, 2.0)));
                    }
                }
            }
            let a = Csr::from_triplets(rows, cols, entries).expect("valid triplets");
            let cost = self.vector(cols, 1.0);
            Embedding::new(a, cost, self.bounds(cols), self.bounds(rows))
        }

        fn point(&mut self, rows: usize, cols: usize) -> Homogeneous {
            Homogeneous {
                tau: self.range(-1.0, 2.0),
                x: self.vector(cols, 3.0),
                alpha: self.range(-1.0, 2.0),
                y: self.vector(rows, 3.0),
            }
        }
    }

    fn difference(u: &Homogeneous, v: &Homogeneous) -> Homogeneous {
        let minus = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a - b).collect();

        Homogeneous {
            tau: u.tau - v.tau,
            x: minus(&u.x, &v.x),
            alpha: u.alpha - v.alpha,
            y: minus(&u.y, &v.y),
        }
    }

    /// The inner product of the PDHG metric `P` (eq. 28).
    fn metric(e: &Embedding, steps: Steps, u: &Homogeneous, v: &Homogeneous) -> f64 {
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        let (mut au, mut av) = (vec![0.0; e.a.nrows()], vec![0.0; e.a.nrows()]);
        e.a.mul_vec(&u.x, &mut au);
        e.a.mul_vec(&v.x, &mut av);

        u.tau * v.tau / steps.homogeneous
            + dot(&u.x, &v.x) / steps.primal
            + (u.alpha * v.alpha + dot(&u.y, &v.y)) / steps.dual
            - (u.tau * v.alpha + u.alpha * v.tau)
            - (dot(&u.y, &av) + dot(&v.y, &au))
    }

    fn image(e: &Embedding, steps: Steps, z: &Homogeneous) -> Homogeneous {
        let mut out = z.clone();
        e.step(
            z,
            steps,
            &mut [History([1.0; 3]); 2],
            &mut e.work(),
            &mut out,
        );
        out
    }

    #[test]
    fn restart_error_matches_the_pdhg_metric() {
        let mut rng = Rng(31);

        for (rows, cols) in [(3, 7), (11, 4)] {
            let e = rng.embedding(rows, cols);
            let steps = Steps::new(STEP_SAFETY / scaling::spectral_bound(&e.a), 2.0);
            let mut work = e.work();

            for _ in 0..20 {
                let z = rng.point(rows, cols);
                let next = image(&e, steps, &z);
                let delta = difference(&next, &z);
                let expected = metric(&e, steps, &delta, &delta).sqrt();
                let error = e.fixed_point_error(&z, &next, steps, &mut work);
                assert!((error - expected).abs() <= 1e-12 * (1.0 + expected));
            }
        }
    }

    #[test]
    fn the_step_is_firmly_nonexpansive_in_the_pdhg_metric() {
        let mut rng = Rng(7);

        for _ in 0..300 {
            let (rows, cols) = (
                1 + (rng.unit() * 5.0) as usize,
                1 + (rng.unit() * 5.0) as usize,
            );
            let e = rng.embedding(rows, cols);
            let norm = scaling::spectral_bound(&e.a).max(1e-3);
            let steps = Steps::new(STEP_SAFETY / norm, rng.range(-2.0, 2.0).exp());
            let (z, w) = (rng.point(rows, cols), rng.point(rows, cols));
            let (tz, tw) = (image(&e, steps, &z), image(&e, steps, &w));

            let moved = difference(&z, &w);
            let images = difference(&tz, &tw);
            let residuals = difference(&moved, &images);
            let before = metric(&e, steps, &moved, &moved);
            let after =
                metric(&e, steps, &images, &images) + metric(&e, steps, &residuals, &residuals);

            assert!(before > 0.0, "the metric must be positive definite");
            assert!(after <= before * (1.0 + 1e-6) + 1e-9, "{after} > {before}");
        }
    }

    /// Ternary search on the convex squared distance to `K[ℓ, u]`.
    fn brute_force_scale(t: f64, v: &[f64], lower: &[f64], upper: &[f64]) -> f64 {
        let distance = |s: f64| {
            let tail: f64 = v
                .iter()
                .zip(lower.iter().zip(upper))
                .map(|(&v, (&l, &u))| {
                    let (lo, hi) = scaled_box(l, u, s);
                    (v.clamp(lo, hi) - v).powi(2)
                })
                .sum();
            (s - t).powi(2) + tail
        };

        let (mut low, mut high) = (0.0, t.hypot(scaling::norm(v)) + 1.0);

        for _ in 0..400 {
            let (a, b) = (low + (high - low) / 3.0, high - (high - low) / 3.0);

            if distance(a) <= distance(b) {
                high = b;
            } else {
                low = a;
            }
        }
        0.5 * (low + high)
    }

    #[test]
    fn rows_with_zero_bounds_still_project_each_multiplier() {
        let inf = f64::INFINITY;
        let embedding = Embedding::new(
            Csr::from_triplets(8, 1, []).unwrap(),
            vec![0.],
            (vec![0.], vec![inf]),
            (
                vec![-inf, 2., 0., -inf, 1., 0., 0., -inf],
                vec![inf, inf, inf, 0., 1., 0., inf, inf],
            ),
        );

        let steps = Steps {
            primal: 0.5,
            dual: 0.5,
            homogeneous: 0.5,
        };

        let mut z = Homogeneous {
            tau: 2.,
            x: vec![0.],
            alpha: 0.,
            y: vec![-3., -1., 1., -2., -3., -5., -4., 7.],
        };

        // The lower endpoint 2 and the fixed row 1 give s = (1 + 2 + 3) / (1 + 4 + 1).
        let next = image(&embedding, steps, &z);

        assert_eq!(next.alpha, 0.);
        assert_eq!(next.y, [0., 1., 1., -2., -2., -5., 0., 0.]);

        z.alpha = 8.;
        let next = image(&embedding, steps, &z);

        assert_eq!(next.alpha, 7.);
        assert_eq!(next.y, [0., 0., 1., -2., -3., -5., 0., 0.]);
    }

    #[test]
    fn the_box_cone_projection_matches_a_brute_force_minimizer() {
        let mut rng = Rng(11);

        for _ in 0..500 {
            let len = 1 + (rng.unit() * 8.0) as usize;
            let (lower, upper) = rng.bounds(len);
            let (t, v) = (rng.range(-3.0, 3.0), rng.vector(len, 4.0));
            let terms = scale_terms(&lower, &upper, len / 4, |_| false);
            let (s, _) =
                box_cone_scale(t, &v, &lower, &upper, terms.as_deref(), rng.range(0.0, 3.0));

            let expected = brute_force_scale(t, &v, &lower, &upper);

            assert!(
                (s - expected).abs() <= 1e-6 * (1.0 + expected),
                "{s} vs {expected}"
            );

            // Moreau: the residual (t, v) − Π(t, v) is orthogonal to the projection.
            let projected: Vec<f64> = v
                .iter()
                .zip(lower.iter().zip(&upper))
                .map(|(&v, (&l, &u))| {
                    let (lo, hi) = scaled_box(l, u, s);
                    v.clamp(lo, hi)
                })
                .collect();

            let orthogonal = s * (t - s)
                + projected
                    .iter()
                    .zip(&v)
                    .map(|(p, v)| p * (v - p))
                    .sum::<f64>();
            assert!(orthogonal.abs() <= 1e-6 * (1.0 + t.abs() + scaling::norm(&v)).powi(2));
        }
    }

    #[test]
    fn safeguarded_newton_matches_bisection() {
        let mut rng = Rng(13);

        for _ in 0..500 {
            // f(s) = t − s − Σ wₖ max(0, s − kₖ) decreases with slope at least 1.
            let t = rng.range(-2.0, 5.0);
            let kinks: Vec<(f64, f64)> = (0..6)
                .map(|_| (rng.range(0.0, 4.0), rng.range(0.0, 3.0)))
                .collect();

            let f = |s: f64| t - s - kinks.iter().map(|(k, w)| w * (s - k).max(0.0)).sum::<f64>();
            let slope = |s: f64| {
                1.0 + kinks
                    .iter()
                    .filter(|(k, _)| s > *k)
                    .map(|(_, w)| w)
                    .sum::<f64>()
            };

            let (s, evaluations) = root(rng.range(0.0, 6.0), 1.0, t, |s| (f(s), slope(s)));

            let (mut low, mut high) = (0.0, t.abs() + 1.0);

            for _ in 0..200 {
                let middle = 0.5 * (low + high);

                if f(middle) > 0.0 {
                    low = middle;
                } else {
                    high = middle;
                }
            }
            let expected = if f(0.0) <= 0.0 { 0.0 } else { low };

            assert!(evaluations <= NEWTON_ITERATIONS);
            assert!(
                (s - expected).abs() <= 1e-6 * (1.0 + expected),
                "{s} vs {expected}"
            );
        }
    }

    #[test]
    fn uniform_bounds_scale_with_the_implicit_primal_step() {
        let steps = Steps {
            primal: 0.5,
            dual: 0.5,
            homogeneous: 0.5,
        };

        let z = Homogeneous {
            tau: 0.5,
            x: vec![-1., 0.5, 1.5, 2.25],
            alpha: 0.,
            y: vec![0.],
        };

        // With upper bound 2 the last coordinate pushes τ from 0.5
        // to (0.5 + 2 × 2.25) / (1 + 4). An open box leaves τ alone.
        for (upper, tau, last) in [(2., 1., 2.), (f64::INFINITY, 0.5, 2.25)] {
            let embedding = Embedding::new(
                Csr::from_triplets(1, 4, []).unwrap(),
                vec![0.; 4],
                (vec![0.; 4], vec![upper; 4]),
                (vec![0.], vec![0.]),
            );
            let next = image(&embedding, steps, &z);

            assert_eq!(next.tau, tau);
            assert_eq!(next.x, [0., 0.5, 1.5, last]);
        }
    }

    #[test]
    fn unpriced_homogeneous_bounds_still_project_each_coordinate() {
        let inf = f64::INFINITY;
        let embedding = Embedding::new(
            Csr::from_triplets(1, 8, []).unwrap(),
            vec![0., 1., 0., 0., 0., 0., 0., 0.],
            (
                vec![-inf, -inf, 0., 2., -inf, 0., -inf, -inf],
                vec![inf, inf, inf, inf, 0., 0., -1., inf],
            ),
            (vec![0.], vec![0.]),
        );

        let steps = Steps {
            primal: 0.5,
            dual: 0.5,
            homogeneous: 0.5,
        };

        // Only columns 1, 3 and 6 enter the implicit scale equation
        // 2(τ̃ − τ) + 1.5 − 0.5τ − 4(1 + 2τ) − 2(1 + τ) = 0.
        for (start, tau) in [(8.5, 1.), (1., 0.)] {
            let z = Homogeneous {
                tau: start,
                x: vec![3., 1.5, -2., -1., 4., -4., 1., -5.],
                alpha: 0.,
                y: vec![0.],
            };
            let next = image(&embedding, steps, &z);

            assert_eq!(next.tau, tau);
            assert_eq!(
                next.x,
                [3., 1.5 - 0.5 * tau, 0., 2. * tau, 0., 0., -tau, -5.]
            );
        }
    }

    #[test]
    fn the_implicit_primal_step_satisfies_its_complementarity_condition() {
        let mut rng = Rng(17);

        for _ in 0..500 {
            let cols = 1 + (rng.unit() * 8.0) as usize;
            let e = rng.embedding(1, cols);
            let steps = Steps::new(rng.range(0.1, 1.0), rng.range(-1.0, 1.0).exp());
            let (eta, mu) = (steps.primal, steps.homogeneous);
            let xt = rng.vector(cols, 3.0);
            let tau_tilde = rng.range(-2.0, 3.0);
            let (tau, _) = e.primal_scale(&xt, steps, tau_tilde, rng.range(0.0, 3.0));

            // ψ(τ) from eq. 42 of the paper, written out independently.
            let mut psi = (tau - tau_tilde) / mu;

            for j in 0..cols {
                let (c, l, u) = (e.cost[j], e.var_lower[j], e.var_upper[j]);
                let shifted = xt[j] - eta * c * tau;
                let (lo, hi) = scaled_box(l, u, tau);
                let x = shifted.clamp(lo, hi);
                psi -= c * x;

                if shifted < lo || (l == u && shifted <= lo) {
                    psi += l * ((x - xt[j]) / eta + c * tau);
                } else if shifted > hi {
                    psi += u * ((x - xt[j]) / eta + c * tau);
                }
            }

            let scale = 1.0 + tau_tilde.abs() / mu + scaling::norm(&xt) / eta;
            assert!(tau >= 0.0);
            assert!(psi >= -1e-6 * scale, "ψ(τ) = {psi}");
            assert!(
                tau * psi <= 1e-6 * scale * (1.0 + tau),
                "τψ = {}",
                tau * psi
            );
        }
    }

    fn solve(problem: &Problem) -> Solution {
        Solver::new_hsd(problem, Settings::default())
            .expect("an LP on one CPU thread")
            .solve()
    }

    #[test]
    fn restart_prices_can_separate_by_displacement_or_rounding() {
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(2, 1, [(0, 0, 1.), (1, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![1., 0.]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();
        let session = Session::new(&p);
        let mut work = session.embedding.work();
        let mut evaluate = |tau, prices, previous| {
            let mut image = Homogeneous::anchor(1, 2);
            let mut anchor = image.clone();
            image.tau = tau;
            image.y = prices;
            anchor.y = previous;
            session
                .evaluate(
                    &p,
                    &Settings::default(),
                    &image,
                    &anchor,
                    &mut work,
                    &None,
                    Instant::now(),
                )
                .certificate
        };

        // The free column requires exact cancellation of the two prices.
        assert!(evaluate(0., vec![2., 0.], vec![0., 0.]).is_none());
        let delta = evaluate(0., vec![2., 0.], vec![1., 1.]).unwrap();
        assert!(delta.verify(&p));
        let rounded = evaluate(1., vec![1., -0.999], vec![1., -0.999]).unwrap();
        assert!(rounded.verify(&p));
    }

    #[test]
    fn zero_cost_ray_can_follow_a_finite_candidate() {
        // Multipliers 1 through 6 cancel the columns. The right-hand sides
        // come from alternating ±1, then the first is raised by one.
        let weights = [1., 2., 3., 4., 5., 6.];
        let n = weights.len();
        let columns = (0..n).flat_map(|i| {
            let j = (i + 1) % n;
            [(i, i, weights[j]), (j, i, -weights[i])]
        });

        let mut rhs = vec![9., -4., 6., -8., 10., -6.];
        let mut problem = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(n, n, columns).unwrap(),
            Bounds::at_least(rhs.clone()).unwrap(),
            Bounds::free(n),
        )
        .unwrap();

        let settings = Settings {
            tolerance: 1e-4,
            iteration_limit: 2_000,
            ..Settings::default()
        };
        let result = Solver::new_hsd(&problem, settings).unwrap().solve();
        assert_eq!(result.status, Status::Infeasible);
        let proof = result.certificate.unwrap();
        assert!(proof.verify(&problem));

        rhs[0] -= 1.;
        problem
            .set_row_bounds(Bounds::at_least(rhs).unwrap())
            .unwrap();
        assert!(certificate::is_feasible(
            &problem,
            &[1., -1., 1., -1., 1., -1.]
        ));
        assert!(!proof.verify(&problem));
    }

    #[test]
    fn weighted_cycle_needs_exactly_cancelling_row_prices() {
        let n = 10;
        let entries = (0..n).flat_map(|i| {
            let (a, b) = if i < n / 2 { (7., 9.) } else { (9., 7.) };
            [(i, i, a), (i, (i + 1) % n, -b)]
        });

        let mut problem = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(n, n, entries).unwrap(),
            Bounds::at_least(vec![1.; n]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap();

        let settings = Settings {
            tolerance: 1e-4,
            iteration_limit: 2_000,
            ..Settings::default()
        };
        let result = Solver::new_hsd(&problem, settings).unwrap().solve();
        assert_eq!(result.status, Status::Infeasible);
        let proof = result.certificate.unwrap();
        assert!(proof.verify(&problem));

        let rhs = (0..n).map(|i| if i < n / 2 { -2. } else { 2. }).collect();
        problem
            .set_row_bounds(Bounds::at_least(rhs).unwrap())
            .unwrap();
        assert!(certificate::is_feasible(&problem, &vec![1.; n]));
        assert!(!proof.verify(&problem));
    }

    #[test]
    fn infeasible_lps_end_with_a_verified_farkas_ray() {
        // x0 + x1 >= 3 with 0 <= x <= 1.
        let boxed = Problem::minimize(
            vec![1.0, 1.0],
            Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)]).unwrap(),
            Bounds::at_least(vec![3.0]).unwrap(),
            Bounds::new(vec![0.0; 2], vec![1.0; 2]).unwrap(),
        )
        .unwrap();

        // x0 + x1 = 1 and 2 x0 + 2 x1 = 3 with free variables: the ray
        // needs exact cancellation on both columns.
        let free = Problem::maximize(
            vec![1.0, -1.0],
            Csr::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, 1.0), (1, 0, 2.0), (1, 1, 2.0)]).unwrap(),
            Bounds::equal_to(vec![1.0, 3.0]).unwrap(),
            Bounds::free(2),
        )
        .unwrap();

        for problem in [boxed, free] {
            let solution = solve(&problem);
            assert_eq!(solution.status, Status::Infeasible);
            assert!(
                solution
                    .certificate
                    .is_some_and(|proof| proof.verify(&problem))
            );
        }
    }

    #[test]
    fn unbounded_lps_end_with_a_verified_direction() {
        // min −x0 − x1 subject to x0 − x1 <= 1, x >= 0.
        let minimize = Problem::minimize(
            vec![-1.0, -1.0],
            Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, -1.0)]).unwrap(),
            Bounds::at_most(vec![1.0]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();

        // max x0 subject to x0 − x1 = 0 with free variables.
        let maximize = Problem::maximize(
            vec![1.0, 0.0],
            Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, -1.0)]).unwrap(),
            Bounds::equal_to(vec![0.0]).unwrap(),
            Bounds::free(2),
        )
        .unwrap();

        for problem in [minimize, maximize] {
            let solution = solve(&problem);
            assert_eq!(solution.status, Status::Unbounded);
            assert!(
                solution
                    .certificate
                    .is_some_and(|proof| proof.verify(&problem))
            );
        }
    }

    #[test]
    fn inconsistent_equalities_inside_the_kkt_tolerance_are_separated() {
        let problem = Problem::minimize(
            vec![0.0; 2],
            Csr::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 1.0)]).unwrap(),
            Bounds::equal_to(vec![1.0, 1.00001]).unwrap(),
            Bounds::new(vec![0.0; 2], vec![1.0; 2]).unwrap(),
        )
        .unwrap();
        let solution = solve(&problem);
        assert_eq!(solution.status, Status::Infeasible);
        assert!(solution.certificate.unwrap().verify(&problem));
    }

    #[test]
    fn priced_even_cycle_converges_within_the_pivot_reserve() {
        // Summing the inequalities gives 2 sum(x) >= 64. Alternating
        // zeros and ones avoid the premium on x₀ and attain this bound.
        let mut cost = vec![1.; 64];
        cost[0] = 8192.;
        let entries = (0..64).flat_map(|i| [(i, i, 1.), (i, (i + 1) % 64, 1.)]);
        let problem = Problem::minimize(
            cost,
            Csr::from_triplets(64, 64, entries).unwrap(),
            Bounds::at_least(vec![1.; 64]).unwrap(),
            Bounds::nonnegative(64),
        )
        .unwrap();

        let settings = Settings {
            tolerance: 1e-4,
            iteration_limit: 1650,
            ..Settings::default()
        };
        let result = Solver::new_hsd(&problem, settings).unwrap().solve();

        assert_eq!(result.status, Status::Optimal);
        assert!(result.iterations <= 1650);
        assert!((result.objective - 32.).abs() <= 1e-4);

        for (i, &x) in result.x.iter().enumerate() {
            assert!((x - f64::from(i % 2 == 1)).abs() <= 1e-4);
        }
    }

    #[test]
    fn first_differences_recover_the_price_of_an_exactly_balanced_point() {
        check_balanced_differences(192, 4, [0.375, 0.125, 0.875, 0.625]);
    }

    #[test]
    fn priced_row_errors_can_accumulate_before_one_step_per_row() {
        check_balanced_differences(768, 3, [0.25, 0., 0.75, 0.5]);
    }

    fn check_balanced_differences(n: usize, stride: usize, values: [f64; 4]) {
        // Each group has a common value and two opposite prices.
        // The exact objective is zero.
        let point = |i: usize| values[i / (2 * stride) % 4];
        let upper = (0..n)
            .map(|i| if point(i) == 0. { 0. } else { f64::INFINITY })
            .collect();

        let rhs = (0..n)
            .map(|i| point(i) - if i == 0 { 0. } else { point(i - 1) })
            .collect();

        let mut cost = vec![0.; n];

        for (i, c) in cost.iter_mut().step_by(stride).enumerate() {
            *c = [-1., 1., 0.5, -0.5][i % 4];
        }

        let entries = (0..n)
            .map(|i| (i, i, 1.))
            .chain((1..n).map(|i| (i, i - 1, -1.)));

        let problem = Problem::minimize(
            cost,
            Csr::from_triplets(n, n, entries).unwrap(),
            Bounds::equal_to(rhs).unwrap(),
            Bounds::new(vec![0.; n], upper).unwrap(),
        )
        .unwrap();

        let settings = Settings {
            tolerance: 1e-4,
            ..Settings::default()
        };
        let result = Solver::new_hsd(&problem, settings).unwrap().solve();

        assert_eq!(result.status, Status::Optimal);
        assert!(result.objective.abs() <= 1e-4, "{}", result.objective);
    }

    #[test]
    fn convergence_on_the_last_step_does_not_require_optional_polishing() {
        let problem = Problem::minimize(
            vec![0.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![1.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();

        let settings = Settings {
            iteration_limit: 399,
            ..Settings::default()
        };
        let tolerance = settings.tolerance;
        let result = Solver::new_hsd(&problem, settings).unwrap().solve();

        assert_eq!(result.status, Status::Optimal);
        assert!(result.iterations <= 399);
        assert!(result.residuals.primal <= tolerance);
        assert!(result.residuals.dual <= tolerance);
        assert!(result.residuals.gap <= tolerance);
    }

    #[test]
    fn a_local_dual_residual_does_not_hide_inconsistent_equalities() {
        // The free variable dominates the local price error. The unrelated
        // costs make the normwise residual small at the first loose solution.
        for price in [10., 100.] {
            let mut cost = vec![price; 150];
            let mut lower = vec![0.; cost.len()];

            let mut upper = vec![2.; cost.len()];
            cost[1] = 1.;
            lower[1] = f64::NEG_INFINITY;
            upper[1] = f64::INFINITY;

            let matrix = Csr::from_triplets(
                2,
                cost.len(),
                [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 1.)],
            )
            .unwrap();

            let problem = Problem::minimize(
                cost,
                matrix,
                Bounds::equal_to(vec![1., 1.00001]).unwrap(),
                Bounds::new(lower, upper).unwrap(),
            )
            .unwrap();

            let settings = Settings {
                tolerance: 1e-4,
                iteration_limit: 3000,
                ..Settings::default()
            };

            for iteration_limit in [500, 600, 601, 602] {
                let limited = Settings {
                    iteration_limit,
                    ..settings.clone()
                };
                let partial = Solver::new_hsd(&problem, limited).unwrap().solve();
                assert_eq!(partial.status, Status::IterationLimit);
                assert!(partial.certificate.is_none());
            }

            let solution = Solver::new_hsd(&problem, settings).unwrap().solve();
            assert_eq!(solution.status, Status::Infeasible);
            assert!(solution.certificate.unwrap().verify(&problem));
        }
    }

    #[test]
    fn lifted_ray_keeps_fixed_columns_and_a_nonzero_feasible_start() {
        let problem = Problem::maximize(
            vec![0.0, 1.0, 0.0, 0.0],
            Csr::from_triplets(2, 4, [(0, 0, 1.0), (1, 1, 3.0), (1, 3, 7.0)]).unwrap(),
            Bounds::equal_to(vec![2.0, 0.0]).unwrap(),
            Bounds::new(
                vec![2.0, 0.0, 0.0, f64::NEG_INFINITY],
                vec![2.0, f64::INFINITY, 1.0, 0.0],
            )
            .unwrap(),
        )
        .unwrap();

        let settings = Settings {
            iteration_limit: 400,
            ..Settings::default()
        };
        let solution = Solver::new_hsd(&problem, settings).unwrap().solve();
        assert_eq!(solution.status, Status::Unbounded);
        assert!(solution.iterations <= 400);
        assert!(solution.certificate.unwrap().verify(&problem));
    }

    #[test]
    fn an_anchored_cone_can_recover_an_exact_integer_direction() {
        // The ray (3, 1, 3) cancels both rows. Normalizing the
        // first coordinate to one would require an exact third.
        let mut p = Problem::minimize(
            vec![-1., 0., 0., 0., 0., 0.],
            Csr::from_triplets(2, 6, [(0, 0, 1.), (0, 1, -3.), (1, 0, 1.), (1, 2, -1.)]).unwrap(),
            Bounds::equal_to(vec![0.; 2]).unwrap(),
            Bounds::new(
                vec![0.; 6],
                vec![f64::INFINITY, f64::INFINITY, f64::INFINITY, 1., 1., 1.],
            )
            .unwrap(),
        )
        .unwrap();

        let settings = Settings {
            iteration_limit: 3000,
            ..Settings::default()
        };
        let result = Solver::new_hsd(&p, settings).unwrap().solve();
        assert_eq!(result.status, Status::Unbounded);
        assert!(result.iterations <= 3000);
        let proof = result.certificate.unwrap();
        assert!(proof.verify(&p));
        p.set_objective(vec![0.; 6]).unwrap();
        assert!(!proof.verify(&p));
    }

    #[test]
    fn failed_recession_search_shares_the_iteration_budget() {
        // The cone forces x = y = z. Its objective is constant even though
        // increasing x alone would improve it.
        let problem = Problem::minimize(
            vec![-1.0, 0.0, 1.0, 0.0, 0.0, 0.0],
            Csr::from_triplets(2, 6, [(0, 0, 1.0), (0, 1, -1.0), (1, 1, 1.0), (1, 2, -1.0)])
                .unwrap(),
            Bounds::equal_to(vec![0.0; 2]).unwrap(),
            Bounds::new(
                vec![0.0; 6],
                vec![f64::INFINITY, f64::INFINITY, f64::INFINITY, 1.0, 1.0, 1.0],
            )
            .unwrap(),
        )
        .unwrap();

        let settings = Settings {
            iteration_limit: 401,
            ..Settings::default()
        };
        let solution = Solver::new_hsd(&problem, settings).unwrap().solve();
        assert!(matches!(
            solution.status,
            Status::Optimal | Status::IterationLimit
        ));
        assert!(solution.iterations <= 401);
        assert!(solution.certificate.is_none());
    }

    #[test]
    fn optimal_points_pass_the_residual_checks() {
        // minimize −x − 2y subject to x + y <= 4, x + 3y <= 6, x, y >= 0.
        let a =
            Csr::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 3.0)]).unwrap();

        let rows = Bounds::at_most(vec![4.0, 6.0]).unwrap();
        let minimize = Problem::minimize(
            vec![-1.0, -2.0],
            a.clone(),
            rows.clone(),
            Bounds::nonnegative(2),
        )
        .unwrap();

        // The second HSD check is just outside 1e-5. A basis trial
        // needs room in the shared budget and must pay for its pivots.
        for limit in [400, 440] {
            let settings = Settings {
                tolerance: 1e-5,
                iteration_limit: limit,
                ..Settings::default()
            };
            let result = Solver::new_hsd(&minimize, settings).unwrap().solve();

            assert!(result.iterations <= limit);

            if limit == 400 {
                assert_eq!(result.status, Status::IterationLimit);
            } else {
                assert_eq!(result.status, Status::Optimal);
                assert!((401..=416).contains(&result.iterations));
                assert!((result.objective + 5.).abs() <= 1e-12);
            }
        }

        let maximize = Problem::maximize(vec![1.0, 2.0], a, rows, Bounds::nonnegative(2)).unwrap();

        for (problem, objective) in [(minimize, -5.0), (maximize, 5.0)] {
            let settings = Settings {
                tolerance: 1e-8,
                ..Settings::default()
            };
            let solution = Solver::new_hsd(&problem, settings).unwrap().solve();
            let r = solution.residuals;

            assert_eq!(solution.status, Status::Optimal);
            assert!(r.primal.max(r.dual).max(r.gap) <= 1e-8);
            assert!((solution.objective - objective).abs() <= 1e-6);
            // The returned point is judged by the same evaluation as PDHG.
            let sign = problem.sense().sign();
            let y: Vec<f64> = solution.y.iter().map(|y| sign * y).collect();
            let measured = kkt::evaluate(&problem, &solution.x, &y, &mut Products::default());
            assert!(measured.worst() <= 1e-8);
        }
    }

    #[test]
    fn restart_points_are_rescaled_into_range() {
        let point = |tau: f64, x: f64| Homogeneous {
            tau,
            x: vec![x],
            alpha: 0.0,
            y: vec![0.0],
        };

        assert_eq!(gauge(&point(2.0, 5.0)), 1.0);
        assert_eq!(gauge(&point(50.0, 5.0)), 1.0 / 50.0);
        assert_eq!(gauge(&point(0.01, 5.0)), 1.0 / 0.01);
        // A vanishing τ with a large ray normalizes the largest block.
        assert_eq!(gauge(&point(0.0, 1e13)), 1e-13);
        assert_eq!(gauge(&point(1e-6, 4.0)), 0.25);
    }

    #[test]
    fn weight_updates_pause_while_a_certificate_dominates() {
        let mut weight = Weight::INITIAL;
        weight.integral = 3.0;
        weight.update((1.0, 10.0), None, 1.0, 0.95);
        assert_eq!(weight.value, 1.0);
        assert_eq!(weight.integral, 0.0);

        // Below the gate the weight moves toward the distance ratio. Without
        // residuals to compare, one update moves it at most a decade.
        weight.update((1.0, 10.0), None, 1.0, 0.1);
        assert!((weight.value - 10.0).abs() <= 1e-9);
    }

    #[test]
    fn rejects_models_and_settings_it_cannot_run() {
        let lp = Problem::minimize(
            vec![1.0],
            Csr::from_triplets(1, 1, [(0, 0, 1.0)]).unwrap(),
            Bounds::at_least(vec![1.0]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        let qp = lp
            .clone()
            .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 1.0)]).unwrap())
            .unwrap();

        let f32 = Settings {
            precision: Precision::F32,
            ..Settings::default()
        };

        assert!(matches!(
            Solver::new_hsd(&qp, Settings::default()),
            Err(crate::SettingsError::ProblemMismatch)
        ));
        assert!(matches!(
            Solver::new_hsd(&lp, f32),
            Err(crate::SettingsError::PrecisionUnsupported { .. })
        ));
    }
}
