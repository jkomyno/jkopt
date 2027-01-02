//! Bounded-variable primal and dual revised simplex.
//!
//! Write z = (x, Ax) and M = [-A I], so Mz = 0. Fixing the nonbasic
//! variables determines z_B = -B⁻¹ N z_N. Reduced costs are c - Mᵀ B⁻ᵀ c_B.
//! Their last m entries are row prices in minimization form. Internally
//! each coordinate is divided by its power-of-two scale.

mod crossover;
mod factor;
mod projection;

pub(super) use projection::{project_rows, repair_qp};

use super::{
    Certificate, Instant, Problem, Residuals, Settings, SettingsError, Solution, Status,
    certificate, kkt, presolve,
};
use crate::Csr;
use factor::Factor;
use std::sync::{Arc, Weak};

// Reserve five bits for amplification of small bound errors when a
// row coefficient is large enough for rounding to consume the tolerance.
pub(super) const SCALED_MARGIN: f64 = 32.;

const PIVOT_TOLERANCE: f64 = 1e-8;
// Last resort when the ordinary ratio test finds no way to repair a row.
const REPAIR_PIVOT: f64 = 1e-12;

/// Position of a variable or row activity in a simplex basis.
/// See [`Solver::basis`](super::Solver::basis) for an example.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BasisStatus {
    /// Its value is determined by the other columns and the row equations.
    Basic,
    /// At its finite lower bound.
    Lower,
    /// At its finite upper bound.
    Upper,
    /// An unrestricted nonbasic column held at zero.
    Free,
}

use BasisStatus::{Basic, Free, Lower, Upper};

#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
}

impl Interval {
    fn allows(self, side: BasisStatus, direction: f64) -> bool {
        self.lo != self.hi
            && match side {
                Basic => false,
                Free => true,
                Lower => direction > 0.0,
                Upper => direction < 0.0,
            }
    }

    fn endpoint(self, side: BasisStatus) -> f64 {
        match side {
            Lower => self.lo,
            Upper => self.hi,
            Free => 0.0,
            Basic => unreachable!("a basic value is determined by its equation"),
        }
    }

    fn priced(self, cost: f64) -> BasisStatus {
        if cost < 0.0 && self.hi.is_finite() {
            Upper
        } else if cost > 0.0 && self.lo.is_finite() {
            Lower
        } else {
            self.nearest(0.0)
        }
    }

    fn nearest(self, x: f64) -> BasisStatus {
        if self.lo.is_finite() && (!self.hi.is_finite() || x - self.lo <= self.hi - x) {
            Lower
        } else if self.hi.is_finite() {
            Upper
        } else {
            Free
        }
    }
}

fn intervals(problem: &Problem) -> impl Iterator<Item = Interval> {
    fn from_bounds(bounds: &crate::Bounds) -> impl Iterator<Item = Interval> {
        bounds
            .lower()
            .iter()
            .zip(bounds.upper())
            .map(|(&lo, &hi)| Interval { lo, hi })
    }

    from_bounds(problem.var_bounds()).chain(from_bounds(problem.row_bounds()))
}

// Unit equalities imply the upper bounds on free structural columns.
// Store row sides explicitly because cover rows may have no upper bound.
pub(super) struct PartitionBasis {
    basic: Vec<usize>,
    weights: Vec<f64>,
    sides: Vec<BasisStatus>,
}

/// Every column and row status at two bits each, without the factor order
/// or pricing weights. Parked search nodes keep their parent's basis this way.
#[derive(Clone)]
pub(super) struct PackedBasis(Box<[u64]>);

impl PackedBasis {
    const PER_WORD: usize = 32;

    fn pack(status: &[BasisStatus]) -> Self {
        let mut words = vec![0_u64; status.len().div_ceil(Self::PER_WORD)];

        for (k, side) in status.iter().enumerate() {
            let code = match side {
                Basic => 0,
                Lower => 1,
                Upper => 2,
                Free => 3,
            };
            words[k / Self::PER_WORD] |= code << (2 * (k % Self::PER_WORD));
        }

        Self(words.into_boxed_slice())
    }

    fn unpack(&self, status: &mut [BasisStatus], basic: &mut [usize]) -> bool {
        if self.0.len() != status.len().div_ceil(Self::PER_WORD) {
            return false;
        }

        // Each nonzero pair describes one nonbasic variable. Check the
        // entire set before changing either vector, ignoring unused pairs.
        let nonbasic: usize = self
            .0
            .iter()
            .zip(status.chunks(Self::PER_WORD))
            .map(|(&word, chunk)| {
                let used = u64::MAX >> (2 * (Self::PER_WORD - chunk.len()));
                ((word | (word >> 1)) & 0x5555_5555_5555_5555 & used).count_ones() as usize
            })
            .sum();

        if status.len() - nonbasic != basic.len() {
            return false;
        }

        let mut next = 0;

        for (i, (mut word, chunk)) in self
            .0
            .iter()
            .copied()
            .zip(status.chunks_mut(Self::PER_WORD))
            .enumerate()
        {
            for (j, side) in chunk.iter_mut().enumerate() {
                *side = match word & 3 {
                    0 => {
                        basic[next] = Self::PER_WORD * i + j;
                        next += 1;
                        Basic
                    }
                    1 => Lower,
                    2 => Upper,
                    _ => Free,
                };

                word >>= 2;
            }
        }
        true
    }

    /// Heap bytes held by the statuses.
    pub(super) fn bytes(&self) -> usize {
        size_of_val(&*self.0)
    }
}

#[derive(Clone, Copy, Default)]
pub(super) enum DualPricing {
    #[default]
    Exact,
    // Preserve steepest-edge weights through primal pivots and avoid
    // temporary costs when the basis will price many related nodes.
    Reoptimize,
    #[cfg(feature = "direct")]
    SparsePhaseOne,
    #[cfg(feature = "direct")]
    Max,
    #[cfg(feature = "direct")]
    Unit,
}

#[derive(Clone, Copy, Default)]
pub(super) enum Scaling {
    #[default]
    Automatic,
    Row,
    #[cfg(feature = "direct")]
    Groups,
    #[cfg(feature = "direct")]
    Energy,
}

// Short rows rarely recover the setup and slice checks in price().
const MIN_RUN: usize = 12;

enum PricingRows {
    Dense(Vec<f64>),
    Sparse(Vec<(usize, usize)>),
}

impl PricingRows {
    fn new(rows: &Csr<f64>) -> Self {
        // A short, nearly full pricing matrix can update an entire
        // slice per row. Limit the extra storage to 512 KiB.
        let (m, n) = (rows.nrows(), rows.ncols());
        let size = n.saturating_mul(m);

        if n >= MIN_RUN && size <= 65_536 && rows.nnz() > size / 2 {
            let mut dense = vec![0.; size];

            for (i, dst) in dense.chunks_exact_mut(n).enumerate() {
                let (indices, entries) = rows.row(i);

                for (&j, &v) in indices.iter().zip(entries) {
                    dst[j as usize] = v;
                }
            }

            return Self::Dense(dense);
        }

        Self::Sparse(pricing_runs(rows))
    }
}

// Row structure is fixed across all descendants. The longest span of
// adjacent columns can update one slice, in the same order as CSR.
fn pricing_runs(rows: &Csr<f64>) -> Vec<(usize, usize)> {
    let m = rows.nrows();

    if rows.nnz() >= m.saturating_mul(MIN_RUN) {
        (0..m)
            .map(|i| {
                let (ids, _) = rows.row(i);
                let mut start = 0;
                let mut longest = (0, 0);

                for (j, pair) in ids.windows(2).enumerate() {
                    if pair[1] != pair[0] + 1 {
                        start = j + 1;
                    } else if j + 2 - start > longest.1 {
                        longest = (start, j + 2 - start);
                    }
                }
                longest
            })
            .collect()
    } else {
        Vec::new()
    }
}

// Equilibration and pricing depend only on the fixed matrix. Sibling
// LPs share these arrays but always own their factors, basis and work.
struct Matrix {
    rows: Csr<f64>,
    columns: Csr<f64>,
    pricing_rows: PricingRows,
    scale: Vec<f64>,
}

pub(super) struct Simplex {
    matrix: Arc<Matrix>,
    // Set only for the default scaling used by branch probes.
    source: Weak<Csr<f64>>,
    factor: Factor,
    weights: Vec<f64>,
    basic: Vec<usize>,
    status: Vec<BasisStatus>,
    cold: bool,
    energy_scaled: bool,
    pricing: DualPricing,
    work: Workspace,
}

// Postsolve sensitivity of a basic column. The step sizes guide
// proposals, while the independent box minimum checks each one.
pub(super) struct PriceDirection<'a> {
    pub limits: [f64; 2],
    pub direction: &'a [f64],
    pub shifted: &'a mut [f64],
    pub work: certificate::BoxPrices<'a>,
}

// Reuse allocations between node LPs. Only the basis and pricing
// weights in Simplex carry mathematical state across solves.
#[derive(Default)]
struct Workspace {
    pivot: Option<Box<Pivot>>,
    products: kkt::Products,
    bounds: Vec<Interval>,
    reduced: Vec<f64>,
    edge: Vec<f64>,
    reference: Vec<bool>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Phase {
    DualFeasibility,
    Optimize,
}

struct State {
    phase: Phase,
    bounds: Vec<Interval>,
    z: Vec<f64>,
    reduced: Vec<f64>,
    shifts: Vec<f64>,
    edge: Vec<f64>,
    reference: Vec<bool>,
}

impl State {
    // Split a long run of tied dual breakpoints. Basic costs stay
    // unchanged, so shifting away from each nonbasic bound preserves
    // dual feasibility. Keep the costs fixed across flips and rebuilds.
    fn perturb(&mut self, status: &[BasisStatus], magnitude: f64) {
        let mut seed = 17_u64;

        for (j, &side) in status.iter().enumerate() {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let delta = magnitude * (1. + (seed >> 32) as f64 / 4294967296.);
            let shift = match side {
                Lower => delta,
                Upper => -delta,
                Basic | Free => 0.,
            };
            self.shifts.push(shift);
            self.reduced[j] += shift;
        }
    }

    fn violation(&self, j: usize) -> f64 {
        let v = self.z[j];
        v.clamp(self.bounds[j].lo, self.bounds[j].hi) - v
    }

    fn update_violation(&self, mask: &mut [ViolationBlock], row: usize, j: usize, eps: f64) {
        mask[row / ROW_BITS].update(row % ROW_BITS, self.violation(j).abs() > eps);
    }

    fn has_open_price(&self, eps: f64) -> bool {
        self.reduced
            .iter()
            .zip(&self.bounds)
            .any(|(&r, b)| (r < -eps && b.hi.is_infinite()) || (r > eps && b.lo.is_infinite()))
    }
}

// A sparse pivot leaves most blocks unchanged. Cache each block's
// best leaving row and invalidate on changes to values or weights.
// A zero score requests a fresh scan. A tie keeps the first row.
const ROW_BITS: usize = u64::BITS as usize;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct ViolationBlock {
    mask: u64,
    winner: usize,
    score: f64,
}

impl ViolationBlock {
    fn update(&mut self, i: usize, violated: bool) {
        let bit = 1 << i;

        // Even a row that stays violated can have a different score.
        if violated {
            self.mask |= bit;
            self.score = 0.;
        } else if self.mask & bit != 0 {
            self.mask ^= bit;
            self.score = 0.;
        }
    }
}

// Only the entering column and leaving row of B⁻¹ M are needed.
struct Pivot {
    checkpoint: Vec<BasisStatus>,
    direction: Vec<f64>,
    affected: Vec<usize>,
    prices: Vec<f64>,
    // Empty selects dense pricing. Otherwise sorted, unique, and includes every nonzero.
    support: Vec<usize>,
    // Scratch bits for indexed pricing. Clear all bits before returning.
    priced: Vec<u64>,
    moves: Moves,
    cross: Vec<f64>,
    cross_support: Vec<usize>,
    // Basic row positions outside their bounds, in original scan order.
    // Empty invalidates both the mask and the incremental finite checks.
    violations: Vec<ViolationBlock>,
    // A dual-feasible pivot preserves reduced-cost signs in exact arithmetic.
    dual_feasible: bool,
    primal: bool,
    flips: Vec<(usize, f64)>,
    remaining: u64,
}

// Forward solves return sorted unique positions, or an empty list for
// dense work. Both Harris passes and the Devex norm need the same order.
fn positions(n: usize, support: &[usize]) -> impl Iterator<Item = usize> + Clone + '_ {
    let count = if support.is_empty() { n } else { support.len() };
    (0..count).map(move |k| if support.is_empty() { k } else { support[k] })
}

// Each solve records a superset of its writes. Empty means that the
// previous solve was dense, including the first use of a workspace.
fn clear_work(values: &mut [f64], support: &mut Vec<usize>) {
    if support.is_empty() {
        values.fill(0.);
    } else {
        for i in support.drain(..) {
            values[i] = 0.;
        }
    }
}

enum Step {
    Optimal,
    Flip {
        column: usize,
        to: BasisStatus,
    },
    Pivot {
        row: usize,
        column: usize,
        to: BasisStatus,
    },
    Infeasible {
        row: usize,
        sign: f64,
    },
    Unbounded {
        column: usize,
        sign: f64,
    },
}

// Build the support in input order. Include NaNs and infinities so
// the incremental finite checks see every exceptional value.
fn nonzeros(values: &[f64], out: &mut Vec<usize>) {
    visit_dense(values, |v| v != 0., |j, _| out.push(j));
}

// Compare eight entries together, then visit only the selected lanes.
// Low bits first preserves the scalar scan order for tied pivot ratios.
fn visit_dense(values: &[f64], select: impl Fn(f64) -> bool, mut visit: impl FnMut(usize, f64)) {
    let (chunks, tail) = values.as_chunks::<8>();

    for (i, chunk) in chunks.iter().enumerate() {
        let mut bits = 0u8;

        for (k, &v) in chunk.iter().enumerate() {
            bits |= u8::from(select(v)) << k;
        }
        while bits != 0 {
            let k = bits.trailing_zeros() as usize;
            visit(8 * i + k, chunk[k]);

            bits &= bits - 1;
        }
    }
    for (k, &a) in tail.iter().enumerate() {
        if select(a) {
            visit(8 * chunks.len() + k, a);
        }
    }
}

// A dual ratio test can discard fixed and basic columns and all
// directions pointing out of the box before reading a reduced cost.
// Each block holds the columns which can increase and those which can
// decrease. The bounds stay fixed throughout a phase. Only an exchange
// or a bound flip changes these bits.
struct Moves(Vec<[u8; 2]>);

impl Moves {
    fn reset(&mut self, bounds: &[Interval], status: &[BasisStatus]) {
        self.0.clear();
        self.0.extend(
            bounds
                .chunks(8)
                .zip(status.chunks(8))
                .map(|(bounds, sides)| {
                    let mut up = 0;
                    let mut down = 0;

                    for (i, (&b, &side)) in bounds.iter().zip(sides).enumerate() {
                        up |= u8::from(b.allows(side, 1.)) << i;
                        down |= u8::from(b.allows(side, -1.)) << i;
                    }
                    [up, down]
                }),
        );
    }

    fn set(&mut self, j: usize, b: Interval, side: BasisStatus) {
        let mask = &mut self.0[j / 8];
        let bit = 1 << (j % 8);
        mask[0] = (mask[0] & !bit) | (u8::from(b.allows(side, 1.)) * bit);
        mask[1] = (mask[1] & !bit) | (u8::from(b.allows(side, -1.)) * bit);
    }

    fn visit(
        &self,
        prices: &[f64],
        support: &[usize],
        sign: f64,
        limit: f64,
        mut visit: impl FnMut(usize, f64),
    ) {
        // A price a moves the column along -sign * a.
        let pos = usize::from(sign > 0.);
        let neg = 1 - pos;
        let allows = |j: usize, a: f64| {
            let direction = if a > 0. { pos } else { neg };
            a.abs() > limit && self.0[j / 8][direction] & (1 << (j % 8)) != 0
        };

        if !support.is_empty() {
            for &j in support {
                if allows(j, prices[j]) {
                    visit(j, prices[j]);
                }
            }

            return;
        }

        let (chunks, tail) = prices.as_chunks::<8>();

        for (i, (chunk, mask)) in chunks.iter().zip(&self.0).enumerate() {
            let mut up = 0u8;
            let mut down = 0u8;

            for (k, &a) in chunk.iter().enumerate() {
                up |= u8::from(a > limit) << k;
                down |= u8::from(a < -limit) << k;
            }
            let mut bits = (up & mask[pos]) | (down & mask[neg]);

            while bits != 0 {
                let k = bits.trailing_zeros() as usize;
                visit(8 * i + k, chunk[k]);

                bits &= bits - 1;
            }
        }

        for (k, &a) in tail.iter().enumerate() {
            let j = 8 * chunks.len() + k;

            if allows(j, a) {
                visit(j, a);
            }
        }
    }
}

impl Simplex {
    pub(super) fn new(problem: &Problem) -> Result<Self, SettingsError> {
        let mut simplex = Self::equilibrate(problem, None, false)?;
        simplex.source = problem.constraint_identity();
        Ok(simplex)
    }

    pub(super) fn probe(&self, problem: &Problem) -> Result<Self, SettingsError> {
        // A custom scaling or a changed coefficient invalidates the
        // cache, even if the dimensions are still the same.
        if !std::ptr::eq(self.source.as_ptr(), problem.constraints()) {
            return Self::new(problem);
        }

        Ok(Self::with_matrix(
            problem,
            Arc::clone(&self.matrix),
            vec![1.; problem.num_rows()],
        ))
    }

    pub(super) fn automatic(problem: &Problem, iterations: u64) -> Result<Self, SettingsError> {
        let pricing = DualPricing::Exact;
        #[cfg(feature = "direct")]
        let pricing = {
            let (m, n) = (problem.num_rows(), problem.num_vars());
            let bounds = problem.var_bounds();

            // Large, wide bases with free columns can need a dual feasibility
            // phase. Reuse weights only on short auxiliary pivot rows.
            if m > 1024
                && n / 2 >= m
                && iterations / 8 >= m as u64
                && bounds
                    .lower()
                    .iter()
                    .zip(bounds.upper())
                    .any(|(l, u)| l.is_infinite() && u.is_infinite())
            {
                DualPricing::SparsePhaseOne
            } else {
                pricing
            }
        };
        Self::priced(problem, iterations, Scaling::Automatic, pricing)
    }

    pub(super) fn priced(
        problem: &Problem,
        iterations: u64,
        scaling: Scaling,
        pricing: DualPricing,
    ) -> Result<Self, SettingsError> {
        let (n, m) = (problem.num_vars(), problem.num_rows());
        let has_inequality = || {
            let b = problem.row_bounds();
            b.lower().iter().zip(b.upper()).any(|(l, u)| l != u)
        };
        let row_norm = m >= 256
            && n >= m
            && n.saturating_mul(4) < m.saturating_mul(7)
            && iterations / 4 >= m as u64
            && problem.constraints().nnz() / m >= 8
            && has_inequality();

        // On large bases and dense columns the change in pivot order
        // can outweigh the benefit of balancing column lengths.
        let wide = (128..=1024).contains(&m)
            && iterations / 4 >= m as u64
            && n.saturating_mul(4) >= m.saturating_mul(7)
            && problem.constraints().nnz() / m >= 6
            && problem.constraints().nnz() / n < 10;

        let mut simplex = match scaling {
            Scaling::Automatic => Self::equilibrate(problem, row_norm.then_some(1.), wide)?,
            Scaling::Row => Self::equilibrate(problem, Some(1.), false)?,
            // Weight equality violations twice as heavily after seeding unit sums.
            #[cfg(feature = "direct")]
            Scaling::Groups => Self::equilibrate(problem, Some(0.5), false)?,
            #[cfg(feature = "direct")]
            Scaling::Energy => Self::equilibrate(problem, None, true)?,
        };
        #[cfg(feature = "direct")]
        {
            simplex.energy_scaled = matches!(scaling, Scaling::Energy);
        }

        simplex.pricing = pricing;

        if m >= 256 && n > m && iterations / 4 >= m as u64 {
            simplex.prefer_dual_start(problem);
        }
        Ok(simplex)
    }

    // On a fresh activity basis, exchange zero-cost columns for fixed
    // activities. Each pivot row is absent from every earlier column,
    // so the selected submatrix is triangular with nonzero diagonal.
    // The basic costs remain zero, preserving dual feasibility.
    #[cfg(feature = "direct")]
    pub(super) fn start_triangular(&mut self, p: &Problem) -> u64 {
        let n = p.num_vars();

        // Keep the zero prices dual feasible. In particular no open
        // price may trigger the auxiliary box on this structural basis.
        if p.row_bounds().lower() != p.row_bounds().upper()
            || p.objective()
                .iter()
                .zip(p.var_bounds().lower())
                .any(|(&c, &l)| c < 0. || (c > 0. && !l.is_finite()))
        {
            return 0;
        }

        let mut order: Vec<_> = (0..n)
            .filter(|&j| p.objective()[j] == 0. && self.matrix.columns.row(j).0.len() <= 6)
            .collect();
        order.sort_by_key(|&j| self.matrix.columns.row(j).0.len());
        let mut covered = vec![false; p.num_rows()];
        let mut count = 0;

        for j in order {
            let (ix, vs) = self.matrix.columns.row(j);
            let mut best = None;
            let mut largest = 0_f64;
            let mut score = 0.;

            for (&i, &a) in ix.iter().zip(vs) {
                largest = largest.max(a.abs());
                let i = i as usize;

                if !covered[i] && a.abs() > score {
                    score = a.abs();
                    best = Some(i);
                }
            }
            if let Some(i) = best
                && score >= PIVOT_TOLERANCE.max(1e-4 * largest)
            {
                self.status[n + i] = Lower;
                self.status[j] = Basic;
                self.basic[i] = j;
                count += 1;

                for &r in ix {
                    covered[r as usize] = true;
                }
            }
        }
        if count > 0
            && !self
                .factor
                .rebuild(&self.matrix.columns, &mut self.basic, &mut self.weights)
        {
            self.reset(p);
        }

        count
    }

    // Called on a fresh activity basis. Each selected unit sum has
    // disjoint support, so earlier exchanges leave the next column intact.
    #[cfg(feature = "direct")]
    pub(super) fn start_unit_groups(
        &mut self,
        problem: &Problem,
        groups: &[(usize, usize)],
    ) -> u64 {
        let n = problem.num_vars();

        let mut direction = vec![0.; problem.num_rows()];
        let mut exchanges = 0;

        for &(i, j) in groups {
            direction.fill(0.);

            let (rows, values) = self.matrix.columns.row(j);

            for (&r, &v) in rows.iter().zip(values) {
                direction[r as usize] = v;
            }

            if direction[i].abs() < PIVOT_TOLERANCE {
                continue;
            }
            self.factor.update(i, &direction, &[]);

            for &k in problem.constraints().row(i).0 {
                self.status[k as usize] = Lower;
            }

            self.basic[i] = j;
            self.status[j] = Basic;
            self.status[n + i] = Lower;
            exchanges += 1;
        }
        exchanges
    }

    // The activity basis is already primal feasible on some boxed LPs.
    // Preserve that start. If both sides need repair, minimizing over
    // the box gives dual feasibility without a single basis exchange.
    fn prefer_dual_start(&mut self, problem: &Problem) {
        let n = problem.num_vars();
        let costs = problem
            .objective()
            .iter()
            .map(|&c| c * problem.sense().sign());

        let mut improves = false;

        for ((cost, b), &side) in costs.clone().zip(intervals(problem)).zip(&self.status) {
            if (cost < 0. && !b.hi.is_finite()) || (cost > 0. && !b.lo.is_finite()) {
                return;
            }
            improves |= b.allows(side, -cost);
        }
        if !improves {
            return;
        }

        let x: Vec<_> = intervals(problem)
            .zip(&self.status[..n])
            .map(|(b, &s)| b.endpoint(s))
            .collect();

        let violated = intervals(problem).skip(n).enumerate().any(|(i, b)| {
            let v = problem.constraints().row_dot(i, &x);
            v < b.lo || v > b.hi
        });

        if violated {
            for ((cost, b), side) in costs.zip(intervals(problem)).zip(&mut self.status) {
                *side = b.priced(cost);
            }
        }
    }

    fn equilibrate(
        problem: &Problem,
        equality_scale: Option<f64>,
        wide: bool,
    ) -> Result<Self, SettingsError> {
        let (n, m) = (problem.num_vars(), problem.num_rows());
        let width = n.checked_add(m).ok_or(SettingsError::SimplexTooLarge)?;
        // Equilibrate once using powers of two to keep endpoint changes exact.
        let mut scale = vec![0.0_f64; width];
        let unit = |v: f64| {
            if v == 0.0 {
                1.0
            } else {
                v.log2().round().clamp(-40.0, 40.0).exp2()
            }
        };

        // On wide rows, normalize the energy of each row, then that
        // of each scaled column. For a large coefficient spread avoid
        // squaring inputs and accumulate absolute column sums instead.
        if wide {
            let (small, large) = problem
                .constraints()
                .values()
                .iter()
                .map(|x| x.abs())
                .filter(|&x| x > 0.)
                .fold((f64::INFINITY, 0_f64), |(l, h), x| (l.min(x), h.max(x)));
            let energy = large * f64::EPSILON.sqrt() <= small;

            if small >= 2f64.powi(-40) && large <= 2f64.powi(40) {
                for i in 0..m {
                    let (indices, values) = problem.constraints().row(i);
                    let norm = if energy {
                        values.iter().map(|x| x * x).sum::<f64>().sqrt()
                    } else {
                        values.iter().map(|x| x.abs()).fold(0., f64::max)
                    };

                    let d = unit(norm);
                    scale[n + i] = d;

                    for (&j, &a) in indices.iter().zip(values) {
                        let v = a / d;
                        scale[j as usize] += if energy { v * v } else { v.abs() };
                    }
                }

                for v in &mut scale[..n] {
                    *v = 1. / unit(if energy { v.sqrt() } else { *v });
                }
                return Ok(Self::with_scale(problem, scale));
            }
        }

        // A maximum ignores degree on signed unit matrices. Normalize row
        // activities by their absolute sum while keeping variables in original
        // units. Avoid very small normalized entries and oversized norms.
        if let Some(equality_scale) = equality_scale {
            // For signed unit matrices with explicit boxes, use the
            // Euclidean norm on inequalities.
            let boxed_units = problem.var_bounds().upper().contains(&1.)
                && problem.constraints().values().iter().all(|v| v.abs() == 1.);

            let bounds = problem.row_bounds();
            let mut max_sum = 0.0_f64;
            let mut max_entry = 0.0_f64;
            let safe = scale[n..].iter_mut().enumerate().all(|(i, d)| {
                let (_, values) = problem.constraints().row(i);
                let sum = values.iter().map(|v| v.abs()).sum::<f64>();
                max_sum = max_sum.max(sum);
                max_entry = values.iter().fold(max_entry, |v, x| v.max(x.abs()));
                *d = unit(if bounds.lower()[i] == bounds.upper()[i] {
                    sum * equality_scale
                } else if boxed_units {
                    sum.sqrt()
                } else {
                    sum
                });

                sum <= 2f64.powi(40) && values.iter().all(|v| v.abs() >= *d * f64::EPSILON.sqrt())
            });

            // Require at least one binary order of magnitude between
            // the matrix infinity norm and the largest entry.
            if safe && max_sum >= 2. * max_entry {
                scale[..n].fill(1.);
                return Ok(Self::with_scale(problem, scale));
            }
        }

        for i in 0..m {
            let (indices, values) = problem.constraints().row(i);
            let largest = values.iter().map(|v| v.abs()).fold(0.0, f64::max);
            scale[n + i] = unit(largest);

            for (&j, &v) in indices.iter().zip(values) {
                let j = j as usize;
                scale[j] = scale[j].max(v.abs() / scale[n + i]);
            }
        }

        for d in &mut scale[..n] {
            *d = 1.0 / unit(*d);
        }

        Ok(Self::with_scale(problem, scale))
    }

    // Exchange activity columns for purchases on tight capacity rows.
    // Moving a row price up to the cheapest remaining cost per unit
    // leaves nonnegative reduced costs at the lower bounds. Skipping
    // rows containing earlier pivots keeps their prices fixed and
    // the structural submatrix triangular. The LP rechecks the basis.
    pub(super) fn start_capacity(&mut self, p: &Problem, limit: u64) -> u64 {
        let n = p.num_vars();

        if limit == 0
            || self.basic.iter().enumerate().any(|(i, &j)| j != n + i)
            || self.status[..n].iter().any(|&s| s != Lower)
            || p.var_bounds().lower().iter().any(|&x| x != 0.)
        {
            return 0;
        }

        let price = &mut self.work.reduced;
        price.clear();
        price.reserve(self.status.len());
        price.extend(p.objective().iter().map(|&v| p.sense().sign() * v));

        if price.iter().any(|&v| v < 0.) {
            return 0;
        }

        let b = p.row_bounds();
        let mut count = 0;

        'rows: for i in 0..p.num_rows() {
            if count >= limit {
                break;
            }

            let (l, h) = (b.lower()[i], b.upper()[i]);

            if l == h || (l != 0. && h != 0.) {
                continue;
            }

            let (js, vs) = p.constraints().row(i);
            let sign = if h == 0. { -1. } else { 1. };
            let mut theta = f64::INFINITY;
            let mut best = None;
            let mut size = 0.;
            let mut demand = false;

            for (&j, &a) in js.iter().zip(vs) {
                let j = j as usize;

                if self.status[j] == Basic {
                    continue 'rows;
                }
                if sign * a > 0. {
                    let ratio = price[j] / (sign * a);

                    if ratio < theta || (ratio == theta && a.abs() > size) {
                        best = Some(j);
                        theta = ratio;
                        size = a.abs();
                    }
                } else {
                    demand = true;
                }
            }
            let Some(j) = best else {
                continue;
            };

            if !demand || theta <= 1e-12 || !theta.is_finite() {
                continue;
            }

            self.basic[i] = j;
            self.status[j] = Basic;
            self.status[n + i] = if sign > 0. { Lower } else { Upper };
            count += 1;

            for (&j, &a) in js.iter().zip(vs) {
                let c = &mut price[j as usize];
                *c = (*c - sign * a * theta).max(0.);
            }
        }
        if count > 0
            && !self
                .factor
                .rebuild(&self.matrix.columns, &mut self.basic, &mut self.weights)
        {
            self.reset(p);
        }

        count
    }

    pub(super) fn unscaled(problem: &Problem) -> Result<Self, SettingsError> {
        let width = problem
            .num_vars()
            .checked_add(problem.num_rows())
            .ok_or(SettingsError::SimplexTooLarge)?;
        Ok(Self::with_scale(problem, vec![1.; width]))
    }

    fn with_scale(problem: &Problem, scale: Vec<f64>) -> Self {
        let n = problem.num_vars();
        let mut rows = problem.constraints().clone();
        let row_scale: Vec<_> = scale[n..].iter().map(|&d| -1.0 / d).collect();
        rows.scale(&row_scale, &scale[..n]);
        let matrix = Arc::new(Matrix {
            pricing_rows: PricingRows::new(&rows),
            columns: rows.transpose(),
            rows,
            scale,
        });
        // Reset overwrites each scale with its starting edge weight.
        Self::with_matrix(problem, matrix, row_scale)
    }

    fn with_matrix(problem: &Problem, matrix: Arc<Matrix>, weights: Vec<f64>) -> Self {
        let mut simplex = Self {
            status: vec![Basic; matrix.scale.len()],
            basic: vec![0; problem.num_rows()],
            matrix,
            source: Weak::new(),
            factor: Factor::default(),
            weights,
            cold: true,
            energy_scaled: false,
            pricing: DualPricing::Exact,
            work: Workspace::default(),
        };
        simplex.reset(problem);
        simplex
    }

    pub(super) fn retain_pricing(&mut self) {
        self.pricing = DualPricing::Reoptimize;
    }

    pub(super) fn retains_pricing(&self) -> bool {
        matches!(self.pricing, DualPricing::Reoptimize)
    }

    fn reset(&mut self, problem: &Problem) {
        let n = problem.num_vars();
        // If the objective has a finite minimizer on the box and
        // starting at zero would require more flips than there are
        // rows, start at that minimizer with dual-feasible prices.
        let costs = problem
            .objective()
            .iter()
            .map(|&v| v * problem.sense().sign());

        let dual = n > problem.num_rows()
            && problem.num_rows() > 0
            && costs
                .clone()
                .zip(intervals(problem))
                .all(|(c, b)| (c >= 0.0 || b.hi.is_finite()) && (c <= 0.0 || b.lo.is_finite()))
            && costs
                .clone()
                .zip(intervals(problem))
                .filter(|&(c, b)| b.allows(b.nearest(0.0), -c))
                .count()
                > problem.num_rows();

        for (j, (cost, b)) in costs.zip(intervals(problem)).enumerate() {
            self.status[j] = if dual { b.priced(cost) } else { b.nearest(0.0) };
        }
        self.status[n..].fill(Basic);

        for (i, j) in self.basic.iter_mut().enumerate() {
            *j = n + i;
        }

        self.factor = Factor::default();
        self.weights.fill(1.0);
    }

    // The next LP overwrites these arrays while initializing the
    // basis and computing KKT residuals. After solve, an independent
    // price check can reuse the storage without reading solver state.
    pub(super) fn price_work(&mut self) -> certificate::BoxPrices<'_> {
        let work = &mut self.work;
        certificate::BoxPrices([&mut work.reduced, &mut work.edge, &mut work.products.aty])
    }

    // B^-1 M gives the change in each reduced cost as we perturb
    // one basic cost. Only nonbasic columns in this row can limit
    // the step. Compute their original reduced costs on demand.
    pub(super) fn price_direction(
        &mut self,
        p: &Problem,
        y: &[f64],
        j: usize,
    ) -> Option<PriceDirection<'_>> {
        let n = p.num_vars();
        let m = p.num_rows();

        if y.len() != m
            || self.basic.len() != m
            || self.work.edge.len() != n + m
            || self.work.bounds.len() != n + m
            || self.work.products.activity.len() != m
        {
            return None;
        }

        let row = self.basic.iter().position(|&b| b == j)?;
        let mut pivot = self.work.pivot.take()?;
        pivot.prices = std::mem::take(&mut self.work.edge);
        pivot.support.clear();
        self.pivot_row(row, &mut pivot);
        let limits = self.price_steps(p, y, j, &pivot);
        let scale = &self.matrix.scale;

        // The last m entries price the activity columns in [-A I].
        // Restore the original row units. Mark the next pivot column
        // dense so that the entire borrowed buffer will be cleared.
        pivot.affected.clear();

        for (i, d) in pivot.direction.iter_mut().enumerate() {
            *d = -scale[j] * pivot.prices[n + i] / scale[n + i];
        }

        let work = &mut self.work;
        work.edge = std::mem::take(&mut pivot.prices);
        let pivot = work.pivot.insert(pivot);
        Some(PriceDirection {
            limits,
            direction: &pivot.direction,
            shifted: &mut work.products.activity,
            work: certificate::BoxPrices([
                &mut work.reduced,
                &mut work.edge,
                &mut work.products.aty,
            ]),
        })
    }

    fn price_steps(&self, p: &Problem, y: &[f64], j: usize, pivot: &Pivot) -> [f64; 2] {
        let n = p.num_vars();
        // Both the rate and its slope use the scaled column units.
        let mut limits = [f64::INFINITY; 2];
        let scale = &self.matrix.scale;

        for k in positions(self.status.len(), &pivot.support) {
            let slope = pivot.prices[k] * scale[j];

            if slope == 0. || !slope.is_finite() || self.work.bounds[k].lo == self.work.bounds[k].hi
            {
                continue;
            }

            let lower = match self.status[k] {
                Lower => true,
                Upper => false,
                Basic => continue,
                Free => return [0.; 2],
            };

            let price = if k < n {
                let (rows, values) = self.matrix.columns.row(k);
                let mut rate = p.sense().sign() * p.objective()[k] * scale[k];

                for (&i, &a) in rows.iter().zip(values) {
                    let i = i as usize;
                    rate += a * (y[i] * scale[n + i]);
                }
                rate
            } else {
                y[k - n] * scale[k]
            };

            let side = usize::from(lower != (slope > 0.));
            let distance = (if lower { price } else { -price }) / slope.abs();
            limits[side] = limits[side].min(distance.max(0.));
        }
        limits
    }

    // Scaling preserves the row indices. A primal heuristic can borrow
    // this adjacency without depending on the signs or scales in [-A I].
    pub(super) fn column_rows(&self, j: usize) -> &[u32] {
        self.matrix.columns.row(j).0
    }

    pub(super) fn partition_basis(&self) -> PartitionBasis {
        PartitionBasis {
            basic: self.basic.clone(),
            weights: self.weights.clone(),
            sides: self.basis().1.to_vec(),
        }
    }

    // Both children inherit dual feasibility from the parent. Appending
    // rows also preserves it when the new activities start basic at zero
    // price. Refactor once, falling back to the identity on failure.
    fn restore(
        &mut self,
        problem: &Problem,
        basic: &[usize],
        weights: &[f64],
        rows: &[BasisStatus],
        variables: Option<&[BasisStatus]>,
    ) {
        let n = problem.num_vars();
        let m = basic.len();
        self.basic[..m].copy_from_slice(basic);
        self.weights[..m].copy_from_slice(weights);

        for i in m..self.basic.len() {
            self.basic[i] = n + i;
            self.weights[i] = 1.;
        }
        self.status[n..n + m].copy_from_slice(rows);

        if let Some(sides) = variables {
            self.status[..n].copy_from_slice(sides);
            self.status[n + m..].fill(Basic);
        } else {
            self.status[..n].fill(Lower);

            for &j in &self.basic {
                self.status[j] = Basic;
            }
        }
        self.cold = !self
            .factor
            .rebuild(&self.matrix.columns, &mut self.basic, &mut self.weights);

        if self.cold {
            self.reset(problem);
        }
    }

    pub(super) fn restore_partition(&mut self, problem: &Problem, parent: &PartitionBasis) {
        self.restore(problem, &parent.basic, &parent.weights, &parent.sides, None);
    }

    pub(super) fn restore_branch(
        &mut self,
        problem: &Problem,
        basis: &PartitionBasis,
        sides: &[BasisStatus],
    ) {
        self.restore(
            problem,
            &basis.basic,
            &basis.weights,
            &basis.sides,
            Some(sides),
        );
    }

    // Private to a single batch of probes with the same parent.
    pub(super) fn start_probe(&mut self, problem: &Problem, parent: &Self) {
        debug_assert_eq!(self.status.len(), parent.status.len());
        if self.factor.rewind_probe(&mut self.basic, &mut self.weights) {
            self.status.copy_from_slice(&parent.status);
            self.cold = false;
        } else {
            self.extend_basis(problem, parent);

            if !self.cold {
                self.factor.save_probe(&self.basic, &self.weights);
            }
        }
    }

    pub(super) fn extend_basis(&mut self, problem: &Problem, parent: &Self) {
        let (variables, rows) = parent.basis();
        self.restore(
            problem,
            &parent.basic,
            &parent.weights,
            rows,
            Some(variables),
        );
    }

    /// Heap bytes of [`Self::pack_basis`] for this LP.
    pub(super) fn packed_bytes(&self) -> usize {
        self.status.len().div_ceil(PackedBasis::PER_WORD) * size_of::<u64>()
    }

    pub(super) fn pack_basis(&self) -> PackedBasis {
        PackedBasis::pack(&self.status)
    }

    // The statuses fix the basic set but not its order or edge weights.
    // Refactor from the set and restart the weights at one. A basis packed
    // for other dimensions leaves the current one in place.
    pub(super) fn restore_packed(&mut self, problem: &Problem, packed: &PackedBasis) {
        if !packed.unpack(&mut self.status, &mut self.basic) {
            return;
        }

        self.weights.fill(1.);
        self.cold = !self
            .factor
            .rebuild(&self.matrix.columns, &mut self.basic, &mut self.weights);

        if self.cold {
            self.reset(problem);
        }
    }

    /// Rebuild scaled rows after validation of the new LP. Only the
    /// basis, variable statuses and reusable factor buffers need to
    /// survive the transition. Release both old matrices before scaling.
    pub(super) fn revise_rows(mut self, problem: &Problem, keep: Option<&[bool]>) -> Self {
        let n = problem.num_vars();

        if let Some(keep) = keep {
            self.retain_rows(n, keep);
            self.factor = Factor::default();
        }

        // Consume the old basis. Only caller-owned branch snapshots
        // need copies of the weights, columns and activity statuses.
        let Self {
            basic,
            weights,
            status,
            factor,
            matrix,
            work,
            ..
        } = self;
        drop((matrix, work));

        let mut next = Self::new(problem).expect("validated LP dimensions");
        next.factor = factor;
        next.restore(problem, &basic, &weights, &status[n..], Some(&status[..n]));
        next
    }

    // Only rows with basic activities may leave. Compact the activity
    // statuses in row order and the pivots in basis order, which can differ.
    fn retain_rows(&mut self, n: usize, keep: &[bool]) {
        let mut index = Vec::with_capacity(keep.len());
        let mut next = n;

        for (i, &kept) in keep.iter().enumerate() {
            index.push(next);

            if kept {
                self.status[next] = self.status[n + i];
                next += 1;
            }
        }
        self.status.truncate(next);

        let mut out = 0;

        for i in 0..self.basic.len() {
            let j = self.basic[i];

            if j < n || keep[j - n] {
                self.basic[out] = if j < n { j } else { index[j - n] };
                self.weights[out] = self.weights[i];
                out += 1;
            }
        }
        debug_assert_eq!(out + n, next);
        self.basic.truncate(out);
        self.weights.truncate(out);
    }

    // Approximate multipliers only propose an aggregation. The separator
    // rounds them and recomputes the entire equation from the input.
    pub(super) fn tableau(&self, j: usize, prices: &mut Vec<f64>) -> Option<()> {
        let k = self.basic.iter().position(|&v| v == j)?;

        prices.clear();
        prices.resize(self.basic.len(), 0.);
        prices[k] = -self.matrix.scale[j];
        self.factor.solve_transpose(prices);

        for (v, d) in prices
            .iter_mut()
            .zip(&self.matrix.scale[self.matrix.columns.nrows()..])
        {
            *v /= d;
        }

        Some(())
    }

    pub(super) fn basis(&self) -> (&[BasisStatus], &[BasisStatus]) {
        self.status.split_at(self.status.len() - self.basic.len())
    }

    // For a fresh slack basis with a zero objective, either endpoint
    // keeps every reduced cost zero. Choose the smaller sum of squared
    // row violations in the coordinates used to price pivots.
    pub(super) fn start_phase_one(&mut self, problem: &Problem, x: &[f64]) {
        let n = problem.num_vars();
        let rows = problem.row_bounds();
        let error = |v: &[f64]| -> f64 {
            self.matrix.scale[n..]
                .iter()
                .enumerate()
                .map(|(i, scale)| {
                    let b = problem.constraints().row_dot(i, v);
                    let r = b - b.clamp(rows.lower()[i], rows.upper()[i]);
                    (r / scale).powi(2)
                })
                .sum()
        };

        let mut point: Vec<_> = intervals(problem)
            .zip(&self.status[..n])
            .map(|(b, &side)| b.endpoint(side))
            .collect();
        let cold = error(&point);

        for ((v, &value), b) in point.iter_mut().zip(x).zip(intervals(problem)) {
            *v = b.endpoint(b.nearest(value));
        }

        if error(&point) < cold {
            self.warm_start(problem, x);
        }
    }

    pub(super) fn warm_start(&mut self, problem: &Problem, x: &[f64]) {
        self.cold = false;

        for (j, (side, b)) in self.status.iter_mut().zip(intervals(problem)).enumerate() {
            if *side != Basic {
                let value = if j < x.len() {
                    x[j]
                } else {
                    problem.constraints().row_dot(j - x.len(), x)
                };
                *side = b.nearest(value);
            }
        }
    }

    // Scatter a sparse linear combination of rows of [-A I].
    fn price(&self, prices: &mut [f64]) {
        let (structural, activity) = prices.split_at_mut(self.matrix.rows.ncols());

        let runs = match &self.matrix.pricing_rows {
            PricingRows::Sparse(runs) => runs.as_slice(),
            PricingRows::Dense(entries) if activity.iter().all(|v| v.is_finite()) => {
                for (&value, row) in activity.iter().zip(entries.chunks_exact(structural.len())) {
                    if value != 0. {
                        for (dst, &a) in structural.iter_mut().zip(row) {
                            *dst += value * a;
                        }
                    }
                }

                return;
            }
            // An absent coefficient must never multiply an infinite price.
            PricingRows::Dense(_) => &[],
        };

        for (i, &value) in activity.iter().enumerate() {
            if value != 0.0 {
                let (indices, entries) = self.matrix.rows.row(i);

                let mut end = 0;

                if let Some(&(start, len)) = runs.get(i)
                    && len >= MIN_RUN
                {
                    end = start + len;
                    let first = indices[start] as usize;

                    for (&j, &a) in indices[..start].iter().zip(entries) {
                        structural[j as usize] += value * a;
                    }

                    for (dst, &a) in structural[first..first + len]
                        .iter_mut()
                        .zip(&entries[start..end])
                    {
                        *dst += value * a;
                    }
                }

                // Load four destinations together and preserve CSR order.
                // The slice includes the full row when there is no long run.
                let (columns, rest) = indices[end..].as_chunks::<4>();
                let (values, tail) = entries[end..].as_chunks::<4>();

                for (&[j0, j1, j2, j3], &[a0, a1, a2, a3]) in columns.iter().zip(values) {
                    structural[j0 as usize] += value * a0;
                    structural[j1 as usize] += value * a1;
                    structural[j2 as usize] += value * a2;
                    structural[j3 as usize] += value * a3;
                }
                for (&j, &a) in rest.iter().zip(tail) {
                    structural[j as usize] += value * a;
                }
            }
        }
    }

    fn pivot_row(&self, row: usize, pivot: &mut Pivot) {
        let n = self.matrix.rows.ncols();
        let prices = &mut pivot.prices;
        let support = &mut pivot.support;
        clear_work(prices, support);
        self.factor.unit_transpose(row, &mut prices[n..], support);

        let limit = if prices.len() < 2048 {
            prices.len() / 8
        } else {
            Factor::index_limit(prices.len())
        };

        // Rows often overlap. Mark columns once and visit set bits
        // in increasing order, avoiding a sort of repeated indices.
        if !pivot.priced.is_empty() {
            let words = &mut pivot.priced;

            // A sparse transpose solve already identified the active
            // rows in order. Reuse them directly.
            if support.is_empty() {
                nonzeros(&prices[n..], support);
            }
            let mut size = support.len();

            for &i in support.iter() {
                size += self.matrix.rows.row(i).0.len();

                if size > 2 * limit {
                    support.clear();

                    self.price(prices);
                    return;
                }
            }
            let count = support.len();

            for i in support.iter_mut() {
                let (indices, entries) = self.matrix.rows.row(*i);
                *i += n;
                let value = prices[*i];

                if value != 0. {
                    for (&j, &a) in indices.iter().zip(entries) {
                        let j = j as usize;
                        prices[j] += value * a;
                        words[j / 64] |= 1 << (j % 64);
                    }
                }
            }

            for (k, word) in words.iter_mut().enumerate() {
                while *word != 0 {
                    support.push(k * 64 + word.trailing_zeros() as usize);
                    *word &= *word - 1;
                }
            }

            support.rotate_left(count);

            return;
        }

        if support.is_empty() {
            self.price(prices);
            return;
        }
        let count = support.len();

        for k in 0..count {
            let i = support[k];
            support[k] = n + i;
            let value = prices[n + i];

            if value == 0. {
                continue;
            }

            let (indices, entries) = self.matrix.rows.row(i);

            if support.len() + indices.len() <= limit {
                support.extend(indices.iter().map(|&j| j as usize));
            } else {
                // Restart only the structural scatter with a dense scan.
                prices[..n].fill(0.);
                support.clear();

                self.price(prices);
                return;
            }

            for (&j, &a) in indices.iter().zip(entries) {
                prices[j as usize] += value * a;
            }
        }

        support.sort_unstable();
        support.dedup();
    }

    fn pivot_column(&self, column: usize, pivot: &mut Pivot) {
        let direction = &mut pivot.direction;
        let affected = &mut pivot.affected;
        clear_work(direction, affected);

        let limit = Factor::index_limit(direction.len());
        let n = self.matrix.rows.ncols();

        if column < n {
            let (indices, entries) = self.matrix.columns.row(column);

            if indices.len() <= limit {
                affected.extend(indices.iter().map(|&i| i as usize));
            }
            for (&i, &a) in indices.iter().zip(entries) {
                direction[i as usize] = a;
            }
        } else {
            direction[column - n] = 1.0;

            if limit > 0 {
                affected.push(column - n);
            }
        }

        self.factor.forward(direction, affected);

        // A primal step computes its direction before its prices.
        // On short systems also recover sparse positions for the
        // ratio test when indexed pricing is available.
        if limit == 0 && (!pivot.support.is_empty() || (pivot.primal && !pivot.priced.is_empty())) {
            nonzeros(direction, affected);
        }
    }

    // Recompute both sides from the retained basis after data edits.
    fn start(&mut self, problem: &Problem, phase: Phase) -> State {
        self.start_in(problem, phase, Vec::new())
    }

    fn start_in(&mut self, problem: &Problem, phase: Phase, mut z: Vec<f64>) -> State {
        let (m, n) = (problem.num_rows(), problem.num_vars());
        let balance = phase == Phase::DualFeasibility
            && m >= 512
            && (self.energy_scaled || n.saturating_mul(4) >= m.saturating_mul(7))
            && self.matrix.rows.nnz() / m >= 6;

        let mut bounds = std::mem::take(&mut self.work.bounds);
        bounds.clear();
        bounds.extend(intervals(problem).zip(&self.matrix.scale).enumerate().map(
            |(j, (b, &d))| {
                if phase == Phase::DualFeasibility {
                    // Any positive finite box intersects every recession
                    // ray near zero. On wide bases temper variable scaling
                    // and allow more activity in heavily scaled rows.
                    let radius = if !balance {
                        1.
                    } else if j < n {
                        1. / d.sqrt()
                    } else {
                        d.sqrt()
                    };
                    Interval {
                        lo: if b.lo.is_finite() { 0.0 } else { -radius },
                        hi: if b.hi.is_finite() { 0.0 } else { radius },
                    }
                } else {
                    Interval {
                        lo: b.lo / d,
                        hi: b.hi / d,
                    }
                }
            },
        ));
        let width = self.status.len();
        let mut edge = std::mem::take(&mut self.work.edge);
        edge.clear();
        edge.resize(width, 1.);

        // The previous primal vector has room for the row activities.
        // refresh_basis initializes every entry, including basic columns.
        if z.capacity() < width {
            z = vec![0.; width];
        } else {
            z.resize(width, 0.);
        }
        let mut state = State {
            phase,
            bounds,
            z,
            reduced: std::mem::take(&mut self.work.reduced),
            shifts: Vec::new(),
            edge,
            reference: std::mem::take(&mut self.work.reference),
        };
        self.refresh_basis(problem, &mut state);
        state
    }

    // Within a phase the scaled bounds and objective shifts survive
    // refactorization. Reuse the point, price and Devex buffers.
    fn refresh_basis(&mut self, problem: &Problem, state: &mut State) {
        let State {
            bounds,
            z,
            reduced,
            shifts,
            reference,
            ..
        } = state;
        reference.clear();
        reference.extend(self.status.iter().map(|&s| s != Basic));

        for (j, side) in self.status.iter_mut().enumerate() {
            if *side != Basic {
                let b = bounds[j];

                if !b.endpoint(*side).is_finite() || *side == Free {
                    *side = b.nearest(0.0);
                }
                z[j] = b.endpoint(*side);
            } else {
                z[j] = 0.;
            }
        }

        reduced.clear();
        reduced.extend(
            problem
                .objective()
                .iter()
                .zip(&self.matrix.scale)
                .map(|(&v, &d)| v * d * problem.sense().sign()),
        );

        for (r, &shift) in reduced.iter_mut().zip(shifts.iter()) {
            *r += shift;
        }

        // Activity prices are not needed until the forward solve is
        // complete. Store its right hand side in their final slots.
        let n = self.matrix.rows.ncols();
        reduced.extend((0..self.basic.len()).map(|i| -z[n + i] - self.matrix.rows.row_dot(i, z)));
        self.factor.solve(&mut reduced[n..]);

        for (i, &j) in self.basic.iter().enumerate() {
            z[j] = reduced[n + i];
            reduced[n + i] = if j < n {
                -reduced[j]
            } else {
                -shifts.get(j).copied().unwrap_or_default()
            };
        }
        self.factor.solve_transpose(&mut reduced[n..]);
        self.price(reduced);

        for (r, &shift) in reduced[n..].iter_mut().zip(shifts.iter().skip(n)) {
            *r += shift;
        }

        for &j in &self.basic {
            reduced[j] = 0.0;
        }
    }

    // Any sparse column exchange retains the mask. Flips update it separately.
    // The pivot row is in affected (nonzero diagonal), so this also checks
    // the new basic column. The leaving variable has a finite endpoint and
    // price. All other writes are covered by the two solve supports.
    fn check_state(&self, state: &State, pivot: &mut Pivot, eps: f64) -> bool {
        let mask = &mut pivot.violations;

        let finite = |xs: &[f64]| xs.iter().fold(true, |all, v| all & v.is_finite());

        // A wide pricing row need not force a full scan of the point.
        let full = mask.is_empty();

        if full {
            if !finite(&state.z) {
                return false;
            }
            if Factor::index_limit(self.basic.len()) > 0 || !pivot.priced.is_empty() {
                mask.resize(
                    self.basic.len().div_ceil(ROW_BITS),
                    ViolationBlock::default(),
                );

                for (i, &j) in self.basic.iter().enumerate() {
                    if state.violation(j).abs() > eps {
                        mask[i / ROW_BITS].update(i % ROW_BITS, true);
                    }
                }
            }
        } else {
            for &i in &pivot.affected {
                let j = self.basic[i];

                if !state.z[j].is_finite() {
                    return false;
                }
                state.update_violation(mask, i, j, eps);
            }
        }

        if full || pivot.support.is_empty() {
            finite(&state.reduced)
        } else {
            pivot.support.iter().all(|&j| state.reduced[j].is_finite())
        }
    }

    fn leaving(
        &self,
        state: &State,
        blocks: &mut [ViolationBlock],
        eps: f64,
        bland: bool,
    ) -> Option<(usize, f64)> {
        let mut leaving = None;
        let mut largest = 0.;
        let error = |i: usize| state.violation(self.basic[i]);
        let mut consider = |i: usize, score: f64| {
            if leaving.is_none_or(|k: usize| {
                if bland {
                    self.basic[i] < self.basic[k]
                } else {
                    score > largest
                }
            }) {
                leaving = Some(i);
                largest = score;
            }
        };

        if blocks.is_empty() {
            for (i, &weight) in self.weights.iter().enumerate() {
                let v = error(i);

                if v.abs() > eps {
                    consider(i, v.powi(2) / weight);
                }
            }
        } else {
            for (k, block) in blocks.iter_mut().enumerate() {
                let mut bits = block.mask;

                if bits == 0 {
                    continue;
                }

                // Bland compares the original column indices, so
                // inspect every violated row when it is active.
                if !bland && block.score > 0. {
                    consider(block.winner, block.score);
                    continue;
                }

                let mut best = 0.;
                let mut valid = true;

                while bits != 0 {
                    let i = k * ROW_BITS + bits.trailing_zeros() as usize;
                    let score = error(i).powi(2) / self.weights[i];
                    consider(i, score);
                    valid &= !score.is_nan();

                    if score > best {
                        best = score;
                        block.winner = i;
                    }

                    bits &= bits - 1;
                }
                // A NaN score cannot be compared out of scan order.
                block.score = if valid { best } else { 0. };
            }
        }

        leaving.map(|i| (i, error(i).signum()))
    }

    fn next(&self, state: &State, pivot: &mut Pivot, eps: f64, dual_eps: f64, bland: bool) -> Step {
        let State {
            bounds,
            reduced,
            edge,
            ..
        } = state;

        let leaving = self.leaving(state, &mut pivot.violations, eps, bland);

        // Skip repricing during a dual-feasible run. Check all reduced
        // costs again after each refactorization and before optimality.
        let mut entering = None;

        // Primal Devex needs the best admissible reduced cost.
        // Reuse the direction masks from the dual ratio test and
        // keep the original column order for ties.
        if leaving.is_none() && !bland {
            pivot.moves.visit(reduced, &[], 1., dual_eps, |j, r| {
                if entering
                    .is_none_or(|k: usize| r * r * edge[k] > reduced[k] * reduced[k] * edge[j])
                {
                    entering = Some(j);
                }
            });
        } else if leaving.is_none() || !pivot.dual_feasible {
            // Bland's rule and the dual feasibility check stop at
            // the first eligible column.
            entering = reduced
                .iter()
                .enumerate()
                .position(|(j, &r)| r.abs() > dual_eps && bounds[j].allows(self.status[j], -r));
        }
        pivot.primal = leaving.is_none();
        pivot.dual_feasible = leaving.is_some() && entering.is_none();

        if let Some((row, sign)) = leaving {
            // If both sides are infeasible, dual simplex with a temporary
            // zero objective finds a feasible point. Continue tracking the
            // real reduced costs for phase II.
            self.pivot_row(row, pivot);
            let step = self.dual_step(state, pivot, row, sign, bland, false);

            if let Step::Pivot { column, .. } = step {
                self.pivot_column(column, pivot);
            }
            step
        } else if let Some(column) = entering {
            self.pivot_column(column, pivot);
            let step = self.primal_step(
                state,
                &pivot.direction,
                &pivot.affected,
                column,
                -reduced[column].signum(),
                if bland { 0.0 } else { eps * 0.5 },
            );

            if let Step::Pivot { row, .. } = step {
                self.pivot_row(row, pivot);
            }
            step
        } else {
            // A free nonbasic variable at zero can lie inside an optimal
            // face. Move to an endpoint if one exists. A line has none.
            for (j, &side) in self.status.iter().enumerate() {
                if side == Free && reduced[j] == 0.0 {
                    self.pivot_column(j, pivot);

                    for sign in [1.0, -1.0] {
                        if let step @ Step::Pivot { row, .. } =
                            self.primal_step(state, &pivot.direction, &pivot.affected, j, sign, 0.0)
                        {
                            self.pivot_row(row, pivot);
                            return step;
                        }
                    }
                }
            }
            Step::Optimal
        }
    }

    fn dual_step(
        &self,
        state: &State,
        pivot: &mut Pivot,
        row: usize,
        sign: f64,
        bland: bool,
        relaxed: bool,
    ) -> Step {
        // Moving column j by d moves the violated basic variable by -T_ij d.
        // Limit the price change to keep all reduced costs dual feasible.
        let prices = &pivot.prices;
        let mut best = None;
        let mut ratio = f64::INFINITY;
        // Avoid magnifying errors from an ill-conditioned inverse row.
        // Independent lanes avoid a long serial reduction on wide LPs.
        let support = &pivot.support;
        let max = if support.is_empty() {
            let mut maxima = [1.0f64; 8];
            let (chunks, remainder) = prices.as_chunks::<8>();

            for part in chunks {
                for k in 0..8 {
                    maxima[k] = maxima[k].max(part[k].abs());
                }
            }

            maxima
                .iter()
                .chain(remainder)
                .map(|v| v.abs())
                .fold(1.0, f64::max)
        } else {
            support.iter().map(|&j| prices[j].abs()).fold(1., f64::max)
        };

        let to = if sign > 0.0 { Lower } else { Upper };
        let leaving = self.basic[row];
        let mut gap = (state.z[leaving] - state.bounds[leaving].endpoint(to)).abs();
        let capacity = |j: usize| prices[j].abs() * (state.bounds[j].hi - state.bounds[j].lo);
        // A relaxed retry follows a row that did not certify infeasibility.
        // Lower the relative threshold while preserving the absolute fallback.
        let limit = if relaxed {
            (REPAIR_PIVOT * max).min(PIVOT_TOLERANCE)
        } else {
            PIVOT_TOLERANCE * max
        };

        let price_step = |j: usize, a: f64| {
            if pivot.dual_feasible {
                (-sign * state.reduced[j] / a).max(0.0)
            } else {
                0.
            }
        };
        pivot.moves.visit(prices, support, sign, limit, |j, a| {
            let step = price_step(j, a);

            if step < ratio
                || (!bland
                    && step == ratio
                    && best.is_some_and(|k: usize| a.abs() > prices[k].abs()))
            {
                ratio = step;
                best = Some(j);
            }
        });

        // Columns that cannot absorb the violation together leave the row
        // blocked. Pivoting on their small entries would only amplify error.
        if relaxed {
            // The basic value can round across an endpoint even when
            // exhausting the entering column reaches it exactly.
            let mut available = 0.;
            pivot.moves.visit(prices, support, sign, limit, |j, _| {
                available += capacity(j);
            });
            let rounding = 8. * f64::EPSILON * state.z[leaving].abs();

            if gap - available > rounding {
                best = None;
            }
        }

        let Some(mut column) = best else {
            return Step::Infeasible { row, sign };
        };

        // A boxed nonbasic can cross its entire interval at a breakpoint
        // and still leave the basic variable infeasible. Its opposite end
        // is dual feasible beyond that price. Stop at the first breakpoint
        // that can absorb the remaining violation, reserving one pivot.
        if pivot.dual_feasible && !bland && pivot.remaining > 1 && capacity(column) < gap {
            pivot.moves.visit(prices, support, sign, limit, |j, a| {
                pivot.flips.push((j, price_step(j, a)));
            });
            let rank = |&(j, r): &(usize, f64), &(k, t): &(usize, f64)| {
                r.total_cmp(&t)
                    .then_with(|| prices[k].abs().total_cmp(&prices[j].abs()))
                    .then(j.cmp(&k))
            };

            // Many ratio tests consume only the first few breakpoints.
            // Partition off a prefix and expand geometrically as needed.
            // Column indices resolve all ties, preserving exact flip order.
            let mut count = 0;
            let mut block = 32;

            'blocks: loop {
                let tail = &mut pivot.flips[count..];
                let size = if tail.len() > 2 * block {
                    tail.select_nth_unstable_by(block, rank);
                    block
                } else {
                    tail.len()
                };
                tail[..size].sort_unstable_by(rank);
                let end = count + size;

                while count < end {
                    if count + 1 == pivot.flips.len() || count as u64 + 1 == pivot.remaining {
                        break 'blocks;
                    }
                    let width = capacity(pivot.flips[count].0);

                    if width >= gap {
                        break 'blocks;
                    }
                    gap -= width;
                    count += 1;
                }

                block *= 2;
            }
            column = pivot.flips[count].0;
            pivot.flips.truncate(count);
        }

        Step::Pivot { row, column, to }
    }

    // Form the combined change to the right hand side for all flips so
    // they cost a single forward solve, independent of the batch size.
    fn apply_flips(&mut self, state: &mut State, pivot: &mut Pivot, eps: f64) {
        let rhs = &mut pivot.cross;
        let n = self.matrix.rows.ncols();

        let touched = &mut pivot.cross_support;
        clear_work(rhs, touched);
        let limit = Factor::index_limit(rhs.len());
        let mut indexed = limit > 0;

        for (j, _) in pivot.flips.drain(..) {
            let to = if self.status[j] == Lower {
                Upper
            } else {
                Lower
            };

            let value = state.bounds[j].endpoint(to);
            let delta = value - state.z[j];

            if j < n {
                let (indices, values) = self.matrix.columns.row(j);
                indexed &= touched.len() + indices.len() <= limit;

                if indexed {
                    touched.extend(indices.iter().map(|&i| i as usize));
                }

                for (&i, &a) in indices.iter().zip(values) {
                    rhs[i as usize] -= delta * a;
                }
            } else {
                indexed &= touched.len() < limit;

                if indexed {
                    touched.push(j - n);
                }

                rhs[j - n] -= delta;
            }
            state.z[j] = value;
            self.status[j] = to;
            pivot.moves.set(j, state.bounds[j], to);
        }

        if !indexed {
            touched.clear();
        }
        self.factor.forward(rhs, touched);

        if touched.is_empty() {
            pivot.violations.clear();

            for (i, &j) in self.basic.iter().enumerate() {
                state.z[j] += rhs[i];
            }
        } else {
            // Forward solve sorts and deduplicates shared destinations.
            // Refresh these rows before reusing cross for edge weights.
            for &i in touched.iter() {
                let j = self.basic[i];
                state.z[j] += rhs[i];

                if !state.z[j].is_finite() {
                    pivot.violations.clear();
                }
                if !pivot.violations.is_empty() {
                    state.update_violation(&mut pivot.violations, i, j, eps);
                }
            }
        }
    }

    fn primal_step(
        &self,
        state: &State,
        direction: &[f64],
        affected: &[usize],
        column: usize,
        sign: f64,
        margin: f64,
    ) -> Step {
        let to = if sign > 0.0 { Upper } else { Lower };
        let distance = (state.bounds[column].endpoint(to) - state.z[column]).abs();
        // Harris ratio test. First bound the step with a little feasibility
        // slack, then pick the largest pivot among the close constraints.
        let candidates = positions(self.basic.len(), affected).filter_map(|i| {
            let rate = -direction[i] * sign;

            if rate.abs() < REPAIR_PIVOT || (distance.is_finite() && rate.abs() <= PIVOT_TOLERANCE)
            {
                return None;
            }

            let j = self.basic[i];
            let side = if rate > 0.0 { Upper } else { Lower };
            let limit = ((state.bounds[j].endpoint(side) - state.z[j]) / rate).max(0.0);
            limit.is_finite().then_some((i, j, side, limit, rate.abs()))
        });

        let max_step = candidates
            .clone()
            .fold(distance, |max, (_, j, side, limit, pivot)| {
                // Crossing a variable at zero can buy an apparent
                // objective improvement on a nearly parallel row.
                if j < self.matrix.columns.nrows()
                    && state.z[j] == 0.
                    && state.bounds[j].endpoint(side) == 0.
                {
                    return 0.;
                }

                max.min(limit + margin / pivot)
            });

        let mut best = if distance.is_finite() {
            Step::Flip { column, to }
        } else {
            Step::Unbounded { column, sign }
        };
        let mut first = if distance <= max_step {
            column
        } else {
            usize::MAX
        };

        let mut largest = 0.0;

        for (i, j, side, limit, pivot) in candidates {
            if limit <= max_step
                && if margin == 0.0 {
                    j < first
                } else {
                    pivot > largest
                }
            {
                first = j;
                largest = pivot;
                best = Step::Pivot {
                    row: i,
                    column,
                    to: side,
                };
            }
        }
        best
    }

    fn move_column(&self, state: &mut State, pivot: &Pivot, column: usize, delta: f64) {
        let direction = &pivot.direction;
        state.z[column] += delta;

        if !pivot.affected.is_empty() && delta.is_finite() {
            for &i in &pivot.affected {
                state.z[self.basic[i]] -= delta * direction[i];
            }

            return;
        }

        for (i, &j) in self.basic.iter().enumerate() {
            state.z[j] -= delta * direction[i];
        }
    }

    fn pivot(
        &mut self,
        state: &mut State,
        pivot: &mut Pivot,
        row: usize,
        column: usize,
        to: BasisStatus,
    ) -> bool {
        let leaving = self.basic[row];
        let bound = state.bounds[leaving].endpoint(to);
        let d = pivot.direction[row];

        // Tiny repairs must agree in both independently solved directions.
        if !d.is_finite()
            || d.abs() < REPAIR_PIVOT
            || (d.abs() < PIVOT_TOLERANCE && (d - pivot.prices[column]).abs() > 1e-6 * d.abs())
        {
            return false;
        }
        let delta = (state.z[leaving] - bound) / d;
        self.move_column(state, pivot, column, delta);
        state.z[leaving] = bound;
        let price = state.reduced[column] / d;
        let mut indexed = !pivot.support.is_empty() && price.is_finite();

        if pivot.affected.is_empty() || !delta.is_finite() || !price.is_finite() {
            pivot.violations.clear();
        }

        if pivot.dual_feasible && indexed {
            for &j in &pivot.support {
                if self.status[j] != Basic {
                    state.reduced[j] -= price * pivot.prices[j];
                }
            }
        } else if pivot.dual_feasible {
            for (v, &a) in state.reduced.iter_mut().zip(&pivot.prices) {
                *v -= price * a;
            }
        } else {
            // Primal Devex. Use the squared length projected onto the
            // columns that were nonbasic at the most recent pricing reset.
            // The leaving edge has this length divided by the squared pivot.
            let length = positions(self.basic.len(), &pivot.affected)
                .filter(|&i| state.reference[self.basic[i]])
                .map(|i| pivot.direction[i].powi(2))
                .sum::<f64>();

            let norm = (f64::from(state.reference[column]) + length) / (d * d);

            indexed &= norm.is_finite();

            if indexed {
                for &j in &pivot.support {
                    let a = pivot.prices[j];
                    state.edge[j] = state.edge[j].max(a * a * norm);

                    if self.status[j] != Basic {
                        state.reduced[j] -= price * a;
                    }
                }
            } else {
                for ((v, &a), w) in state
                    .reduced
                    .iter_mut()
                    .zip(&pivot.prices)
                    .zip(&mut state.edge)
                {
                    *w = w.max(a * a * norm);
                    *v -= price * a;
                }
            }

            state.edge[leaving] = norm.max(1.0);
        }

        if !indexed {
            for &j in &self.basic {
                state.reduced[j] = 0.0;
            }
        }
        state.reduced[leaving] = -price;
        state.reduced[column] = 0.0;

        // After forced substitutions, short tableau rows are frequent.
        // During the auxiliary solve keep the previous pricing estimates
        // on those exchanges and save a forward solve. An empty support
        // denotes dense storage and still needs the full update.
        #[cfg(feature = "direct")]
        let reuse = matches!(self.pricing, DualPricing::SparsePhaseOne)
            && state.phase == Phase::DualFeasibility
            && (1..=4).contains(&pivot.support.len());
        #[cfg(not(feature = "direct"))]
        let reuse = false;

        // A primal step has no infeasible row to price. Restart dual
        // weights at one in case a later edit or rounding error needs them.
        if pivot.primal && !self.retains_pricing() {
            self.weights.fill(1.);
        } else if !reuse {
            self.update_dual_weights(row, pivot);
        }

        self.factor.update(row, &pivot.direction, &pivot.affected);
        self.basic[row] = column;
        pivot.moves.set(leaving, state.bounds[leaving], to);
        pivot.moves.set(column, state.bounds[column], Basic);
        self.status[leaving] = to;
        self.status[column] = Basic;
        true
    }

    fn update_dual_weights(&mut self, row: usize, pivot: &mut Pivot) {
        let d = pivot.direction[row];

        // Approximate the updated inverse row length by the larger
        // of the old length and the contribution from the pivot row.
        // Using a unit reference limits propagation of overestimates.
        #[cfg(feature = "direct")]
        if let DualPricing::Max | DualPricing::Unit = self.pricing {
            let length = if matches!(self.pricing, DualPricing::Unit) {
                1.
            } else {
                self.weights[row]
            };

            let norm = length / (d * d);

            if pivot.affected.is_empty() {
                for (w, a) in self.weights.iter_mut().zip(&pivot.direction) {
                    *w = w.max(a * a * norm);
                }
            } else {
                for &i in &pivot.affected {
                    let a = pivot.direction[i];
                    self.weights[i] = self.weights[i].max(a * a * norm);
                }
            }

            self.weights[row] = norm.max(1.);
            return;
        }

        // Dual steepest edge. After the exchange, inverse row i becomes
        // r_i - (direction[i] / d) r_row. One forward solve supplies all
        // cross terms <r_i, r_row> for the squared norms.
        let n = self.matrix.rows.ncols();
        let inverse_row = &pivot.prices[n..];
        let touched = &mut pivot.cross_support;
        let norm = if pivot.support.is_empty() {
            touched.clear();
            pivot.cross.copy_from_slice(inverse_row);
            self.factor.solve(&mut pivot.cross);
            inverse_row.iter().map(|a| a * a).sum::<f64>()
        } else {
            clear_work(&mut pivot.cross, touched);
            let first = pivot.support.partition_point(|&j| j < n);
            let mut norm = 0.;

            for &j in &pivot.support[first..] {
                let v = pivot.prices[j];
                norm += v * v;
                pivot.cross[j - n] = v;
                touched.push(j - n);
            }
            self.factor.forward(&mut pivot.cross, touched);

            norm
        };

        let update = |w: &mut f64, a: f64, cross: f64| {
            let t = a / d;
            *w = (*w + t * (t * norm - 2.0 * cross)).max(1e-12);
        };

        if pivot.affected.is_empty() {
            for ((w, &a), &cross) in self
                .weights
                .iter_mut()
                .zip(&pivot.direction)
                .zip(&pivot.cross)
            {
                update(w, a, cross);
            }
        } else {
            for &i in &pivot.affected {
                update(&mut self.weights[i], pivot.direction[i], pivot.cross[i]);
            }
        }
        self.weights[row] = norm / (d * d);
    }

    fn large_rows(&self, tolerance: f64) -> bool {
        self.matrix.scale[self.matrix.columns.nrows()..]
            .iter()
            .any(|&d| d * (8. * f64::EPSILON) > tolerance)
    }

    fn basis_correction(&self, problem: &Problem, state: &State) -> (Vec<f64>, Vec<f64>) {
        let n = problem.num_vars();
        let x: Vec<_> = state.z[..n]
            .iter()
            .zip(&self.matrix.scale)
            .map(|(z, d)| z * d)
            .collect();

        let mut delta: Vec<_> = state.z[n..]
            .iter()
            .zip(&self.matrix.scale[n..])
            .enumerate()
            .map(|(i, (&z, &d))| certificate::activity_minus(problem, i, &x, z * d) / d)
            .collect();
        self.factor.solve(&mut delta);

        (x, delta)
    }

    fn correct_basis(&self, problem: &Problem, state: &mut State) {
        let (_, delta) = self.basis_correction(problem, state);

        for (&j, correction) in self.basic.iter().zip(delta) {
            state.z[j] += correction;
        }
    }

    // In a scaled basis, z_B may round to the endpoint even though the
    // true difference matters in original units. Solve B δ = -M z,
    // then compare (bound - z_B) - δ without rounding z_B + δ first.
    fn hidden_violation(
        &self,
        problem: &Problem,
        state: &mut State,
        tol: f64,
    ) -> Option<(usize, f64)> {
        let n = problem.num_vars();
        // Skip the extra solve when even eight ulps of activity are cheap.
        let threshold = tol / (8. * f64::EPSILON);

        if !state.z[n..]
            .iter()
            .zip(&self.matrix.scale[n..])
            .any(|(&z, &d)| z.abs().max(1.) * d > threshold)
        {
            return None;
        }

        let (x, delta) = self.basis_correction(problem, state);
        // Tighten only when a unit displacement can move the cost by
        // more than the scale of the current objective.
        let cost = certificate::linear_objective(problem, &x).abs().max(1.);
        let largest = problem.objective().iter().fold(cost, |m, c| m.max(c.abs()));
        let tol = tol * (cost / largest);

        for (i, &j) in self.basic.iter().enumerate() {
            let b = state.bounds[j];
            let lower = (b.lo - state.z[j]) - delta[i];
            let upper = (state.z[j] - b.hi) + delta[i];
            let miss = lower.max(upper);

            if miss.is_finite() && miss > 0. && self.amplified(j, miss, tol) {
                return Some((i, if lower > 0. { 1. } else { -1. }));
            }
        }

        // Keep the correction even if every corrected value is in bounds.
        // Otherwise a later retry can pivot on a stale activity, or a
        // rounded dot product can hide a large error in a basic variable.
        if self
            .basic
            .iter()
            .zip(&delta)
            .all(|(&j, d)| (state.z[j] + d).is_finite())
        {
            for (&j, correction) in self.basic.iter().zip(delta) {
                state.z[j] += correction;
            }
        }

        None
    }

    fn amplified(&self, j: usize, miss: f64, tolerance: f64) -> bool {
        let n = self.matrix.columns.nrows();
        miss * self.matrix.scale[j] > tolerance
            || (j < n && {
                let (indices, entries) = self.matrix.columns.row(j);
                indices
                    .iter()
                    .zip(entries)
                    .any(|(&i, a)| miss * a.abs() * self.matrix.scale[n + i as usize] > tolerance)
            })
    }

    // A fresh factor invalidates the incremental violation mask and
    // the dual-feasibility shortcut. Tiny pivots also need refinement
    // before the next ratio test can safely use the new activities.
    fn refactor(
        &mut self,
        problem: &Problem,
        state: &mut State,
        pivot: &mut Pivot,
        refine: bool,
    ) -> bool {
        if !self
            .factor
            .rebuild(&self.matrix.columns, &mut self.basic, &mut self.weights)
        {
            return false;
        }

        state.edge.fill(1.);
        self.refresh_basis(problem, state);

        if refine && state.phase == Phase::Optimize {
            self.correct_basis(problem, state);
        }

        pivot.violations.clear();
        pivot.dual_feasible = false;
        true
    }

    fn run(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        start: Instant,
        state: &mut State,
        iterations: &mut u64,
        eps: f64,
    ) -> (Status, Option<Certificate>) {
        let n = problem.num_vars();
        // Preserve the sign of an improving direction even when the
        // entire objective is smaller than the feasibility tolerance.
        let cost_scale = problem
            .objective()
            .iter()
            .map(|c| c.abs())
            .fold(0.0, f64::max)
            .min(1.0);

        // Price more tightly when scaled units can conceal a material
        // displacement in the original coordinates. On those rows check
        // prices near machine precision, allowing 64 epsilons for noise.
        let scaled = self.large_rows(settings.tolerance);
        let target = if scaled {
            (settings.tolerance / SCALED_MARGIN).min(64. * f64::EPSILON)
        } else {
            settings.tolerance
        };

        let dual_eps = eps * cost_scale;
        let strict_dual_eps = target * cost_scale;
        let mut pivot = self.work.pivot.take().unwrap_or_else(|| {
            Box::new(Pivot {
                checkpoint: Vec::new(),
                moves: Moves(Vec::new()),
                direction: vec![0.0; self.basic.len()],
                affected: Vec::new(),
                prices: Vec::new(),
                support: Vec::new(),
                // Recover sparse prices when the transpose solve returns a
                // dense vector. Keep its existing index list on tall systems.
                priced: if self.status.len() >= 128
                    && (Factor::index_limit(self.basic.len()) == 0 || n >= 8 * self.basic.len())
                {
                    vec![0; n.div_ceil(64)]
                } else {
                    Vec::new()
                },
                dual_feasible: false,
                primal: false,
                flips: Vec::new(),
                remaining: 0,
                cross: Vec::new(),
                cross_support: Vec::new(),
                violations: Vec::new(),
            })
        });

        // Pivot rows and cross products lend their storage to the KKT
        // check between solves. Empty supports require full initialization
        // on first use, including after an interrupted solve.
        pivot.prices = std::mem::take(&mut self.work.products.aty);
        pivot.cross = std::mem::take(&mut self.work.products.activity);
        pivot.prices.resize(self.status.len(), 0.);
        pivot.cross.resize(self.basic.len(), 0.);
        pivot.support.clear();
        pivot.cross_support.clear();

        // Rebuild feasibility and move masks even after an interrupted LP.
        debug_assert!(pivot.priced.iter().all(|&word| word == 0));
        pivot.moves.reset(&state.bounds, &self.status);
        pivot.checkpoint.clear();
        pivot.violations.clear();
        pivot.flips.clear();
        pivot.dual_feasible = false;

        // A zero dual step can still repair a basic violation. Keep
        // the original costs while the infeasible set is shrinking.
        let mut previous = None;
        let mut stalled = 0;
        let mut attempted = self.retains_pricing();

        // Check for a repeated basis at doubling intervals, independent
        // of how many bounds a single pivot crosses. Switch to least
        // index pivots only on repetition, keeping long runs productive.
        let mut refreshed = false;
        let mut bland = false;
        let mut interval = 1u64;
        let mut remaining = 0;

        let result = loop {
            if !self.check_state(state, &mut pivot, eps) {
                break (Status::NumericalError, None);
            }

            // Rechecking the same basis once after a rebuild does not
            // count as cycling. Keep the checkpoint across that check.
            if !std::mem::take(&mut refreshed) && self.status == pivot.checkpoint {
                if bland {
                    break (Status::NumericalError, None);
                }
                bland = true;
                remaining = 0;
            }
            if remaining == 0 {
                pivot.checkpoint.clone_from(&self.status);
                remaining = interval;
                interval = interval.saturating_mul(2);
            }
            remaining -= 1;
            pivot.remaining = settings.iteration_limit.saturating_sub(*iterations);
            let mut step = self.next(state, &mut pivot, eps, dual_eps, bland);

            // Only take dual pivots with the temporary objective. Reprice
            // the retained basis before primal cleanup or any proof.
            if !state.shifts.is_empty()
                && (!pivot.dual_feasible || !matches!(step, Step::Pivot { .. }))
            {
                state.shifts.clear();
                state.reduced.fill(0.);
                pivot.flips.clear();

                if !self.refactor(problem, state, &mut pivot, false) {
                    break (Status::NumericalError, None);
                }

                remaining = 0;
                refreshed = true;
                continue;
            }

            // Slack prices come directly from the objective. At zero the
            // activities are exact too, even for very small row sides.
            if matches!(step, Step::Optimal)
                && state.phase == Phase::Optimize
                && self.basic.iter().all(|&j| j >= n)
            {
                let primal_eps = if state.z[..n].iter().all(|&v| v == 0.) {
                    0.
                } else {
                    eps
                };
                pivot.violations.clear();
                step = self.next(state, &mut pivot, primal_eps, 0., bland);
            }

            // A large unrelated cost can hide an improving half-line in
            // the normalized dual residual. With large row scales even a
            // finite box can turn a tiny reduced cost into a material gap.
            if matches!(step, Step::Optimal)
                && dual_eps > strict_dual_eps
                && (scaled || state.has_open_price(strict_dual_eps))
            {
                step = self.next(state, &mut pivot, eps, strict_dual_eps, bland);
            }

            let repair = matches!(step, Step::Optimal);

            if repair {
                if state.phase != Phase::Optimize {
                    break (Status::Optimal, None);
                }
                let Some((row, sign)) = self.hidden_violation(problem, state, target) else {
                    break (Status::Optimal, None);
                };

                // Recheck on a fresh factor first. An update can lose the
                // sign of a tiny pivot or create a spurious basic miss.
                if self.factor.has_updates() {
                    if !self.refactor(problem, state, &mut pivot, false) {
                        break (Status::NumericalError, None);
                    }

                    refreshed = true;
                    continue;
                }

                // The rounded step length may be zero. Exchange the basis
                // without flips, then solve it afresh in original row order.
                pivot.dual_feasible = true;
                self.pivot_row(row, &mut pivot);
                step = self.dual_step(state, &mut pivot, row, sign, true, true);

                // A blocked row still needs the usual Farkas check below.
                if let Step::Pivot { column, .. } = step {
                    self.pivot_column(column, &mut pivot);
                }
            }

            settings.report(*iterations);

            if *iterations >= settings.iteration_limit {
                break (Status::IterationLimit, None);
            }

            if settings.expired(start) {
                break (Status::TimeLimit, None);
            }

            // The auxiliary box always contains zero and is bounded.
            // No terminal witness from it applies to the original LP.
            if state.phase == Phase::DualFeasibility
                && matches!(step, Step::Unbounded { .. } | Step::Infeasible { .. })
            {
                break (Status::NumericalError, None);
            }

            // One large entry can push every column that could repair the
            // row below the relative pivot tolerance. If the row does not
            // certify infeasibility, retry with the repair threshold.
            if let Step::Infeasible { row, sign } = step {
                if let Some(proof) =
                    self.separate(problem, settings, start, state, &mut pivot, (row, sign))
                {
                    break (proof.status(), Some(proof));
                }
                // A rounded update can block a row even though a fresh
                // factor exposes an admissible column or a feasible basis.
                if scaled && self.factor.has_updates() {
                    if !self.refactor(problem, state, &mut pivot, true) {
                        break (Status::NumericalError, None);
                    }

                    refreshed = true;
                    continue;
                }
                step = self.dual_step(state, &mut pivot, row, sign, bland, true);

                if let Step::Pivot { column, .. } = step {
                    self.pivot_column(column, &mut pivot);
                }
            }

            let proof = match step {
                Step::Optimal => unreachable!(),
                Step::Flip { column, to } => {
                    pivot.violations.clear();

                    let target = state.bounds[column].endpoint(to);
                    self.move_column(state, &pivot, column, target - state.z[column]);
                    state.z[column] = target;
                    self.status[column] = to;
                    pivot.moves.set(column, state.bounds[column], to);
                    *iterations += 1;

                    continue;
                }
                Step::Pivot { row, column, to } => {
                    if !pivot.flips.is_empty() {
                        *iterations += pivot.flips.len() as u64;
                        self.apply_flips(state, &mut pivot, eps);
                    }

                    if !attempted
                        && pivot.dual_feasible
                        && state.phase == Phase::Optimize
                        && state.reduced[column].abs() <= dual_eps
                    {
                        stalled += 1;
                    } else {
                        stalled = 0;
                        previous = None;
                    }
                    if !self.pivot(state, &mut pivot, row, column, to) {
                        // The forward and transpose solves can disagree on a
                        // near-zero pivot after updates. No basis exchange
                        // took place. Keep completed flips, rebuild once and
                        // choose the entering column again on fresh prices.
                        if self.factor.has_updates()
                            && self.refactor(problem, state, &mut pivot, true)
                        {
                            refreshed = true;
                            continue;
                        }

                        break (Status::NumericalError, None);
                    }

                    *iterations += 1;

                    if stalled == 64 {
                        let count = self
                            .basic
                            .iter()
                            .filter(|&&j| state.violation(j).abs() > eps)
                            .count();

                        if previous.is_some_and(|last| count >= last) {
                            attempted = true;
                            state.perturb(&self.status, 1e-5);
                        }
                        previous = Some(count);
                        stalled = 0;
                    }

                    let delicate = repair || pivot.direction[row].abs() < PIVOT_TOLERANCE;

                    if (delicate || self.factor.needs_rebuild(n))
                        && !self.refactor(problem, state, &mut pivot, delicate)
                    {
                        break (Status::NumericalError, None);
                    }

                    continue;
                }
                // A row with no usable column and no certificate can be
                // infeasible by less than the tolerance in original units.
                // Let the original-unit check in `solve` judge this basis.
                // It tightens eps if the basis fails.
                Step::Infeasible { .. } => break (Status::Optimal, None),
                Step::Unbounded { column, sign } => {
                    let mut direction = vec![0.0; self.status.len()];
                    direction[column] = sign;

                    for (i, &j) in self.basic.iter().enumerate() {
                        direction[j] = -sign * pivot.direction[i];
                    }
                    direction.truncate(n);

                    for (a, d) in direction.iter_mut().zip(&self.matrix.scale) {
                        *a *= d;
                    }

                    let vertex = state.z[..n]
                        .iter()
                        .zip(&self.matrix.scale)
                        .map(|(v, d)| v * d)
                        .collect();
                    let points = std::iter::once(vertex)
                        .chain(std::iter::once_with(|| self.interior(state)));

                    certificate::unbounded(problem, points, direction, || settings.expired(start))
                }
            };

            // Below the caller's tolerance, a stop without a certificate
            // means the tighter test stalled, not that the LP failed. Let
            // the original-unit check in `solve` judge this basis.
            if proof.is_none() && eps < settings.tolerance {
                break (Status::Optimal, None);
            }

            break (
                proof
                    .as_ref()
                    .map_or(Status::NumericalError, Certificate::status),
                proof,
            );
        };
        self.work.products.aty = std::mem::take(&mut pivot.prices);
        self.work.products.activity = std::mem::take(&mut pivot.cross);
        self.work.pivot = Some(pivot);

        result
    }

    // A blocked dual pivot supplies a combination of rows whose minimum
    // over the box is positive, contradicting Mz=0. Small roundoff on a
    // basic column can still select an infinite endpoint. Try an interior
    // price on one-sided basic columns before giving up on the witness.
    fn separate(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        start: Instant,
        state: &State,
        pivot: &mut Pivot,
        (row, sign): (usize, f64),
    ) -> Option<Certificate> {
        let n = problem.num_vars();
        let inverse = &pivot.prices[n..];
        let original = || {
            inverse
                .iter()
                .zip(&self.matrix.scale[n..])
                .map(|(a, d)| a * sign / d)
                .collect::<Vec<_>>()
        };

        let vars = problem.var_bounds();

        // Preserve the pivot row for a possible repair. No direction or
        // cross product survives the blocked step. Invalidate both sparse
        // supports before borrowing their buffers on a tall system.
        let errors = &mut self.work.products.qx;

        if pivot.direction.len() >= n && errors.capacity() >= n {
            errors.resize(n, 0.);
            pivot.affected.clear();
            pivot.cross_support.clear();
        }
        let mut prices = certificate::BoxPrices([errors, &mut pivot.direction, &mut pivot.cross]);

        if let Some(proof) = prices.farkas(problem, vars, original()) {
            return Some(proof);
        }
        let y = original();
        let expired = || settings.expired(start);

        if let Some(proof) = certificate::recover_ratio(problem, &y, expired) {
            return Some(proof);
        }
        let reduction = presolve::propagate(problem, None, expired);
        let bounds = match &reduction {
            presolve::Reduction::Conflict(ray) => {
                if let Some(proof) = prices.farkas(problem, vars, ray.clone()) {
                    return Some(proof);
                }
                vars
            }
            presolve::Reduction::Tightened(b) => b,
            presolve::Reduction::Unchanged => vars,
        };

        if let presolve::Reduction::Tightened(_) = reduction
            && let Some(proof) = prices.farkas(problem, bounds, y.clone())
        {
            return Some(proof);
        }
        // Since T_B is the identity, a signed sum of other tableau rows
        // prices each basic column independently. Verify the perturbed ray
        // on the unmodified model, including every nonbasic column.
        let mut shift = vec![0.0; y.len()];

        for (i, &j) in self.basic.iter().enumerate() {
            let b = state.bounds[j];

            if i == row || b.lo.is_finite() == b.hi.is_finite() {
                continue;
            }
            let side = if b.lo.is_finite() { 1.0 } else { -1.0 };
            shift[i] = side;
        }
        self.factor.solve_transpose(&mut shift);
        let shifted = y
            .iter()
            .zip(shift)
            .zip(&self.matrix.scale[n..])
            .map(|((&a, b), d)| a + 1e-9 * b / d)
            .collect();
        let proof = prices
            .farkas(problem, bounds, shifted)
            .or_else(|| self.project_ray(problem, bounds, y, expired));
        #[cfg(feature = "direct")]
        let proof = proof.or_else(|| super::phase1::recover(problem, settings, start));

        proof
    }

    // A vertex lies on its tight bounds, where roundoff or a rational
    // endpoint such as 9/5 can leave it just outside in exact arithmetic.
    // Move each nonbasic variable slightly inside its interval and solve
    // for the basic ones, which absorb the shift if strictly feasible.
    fn interior(&self, state: &State) -> Vec<f64> {
        let n = self.matrix.rows.ncols();
        let mut z = state.z.clone();

        for &j in &self.basic {
            z[j] = 0.0;
        }

        for (j, &side) in self.status.iter().enumerate() {
            let b = state.bounds[j];
            let step = (1e-9 * z[j].abs().max(1.0)).min((b.hi - b.lo) / 2.0);

            match side {
                Lower => z[j] += step,
                Upper => z[j] -= step,
                Basic | Free => {}
            }
        }

        let mut rhs: Vec<_> = (0..self.basic.len())
            .map(|i| -z[n + i] - self.matrix.rows.row_dot(i, &z))
            .collect();
        self.factor.solve(&mut rhs);

        for (i, &j) in self.basic.iter().enumerate() {
            z[j] = rhs[i];
        }
        z.truncate(n);

        for (v, d) in z.iter_mut().zip(&self.matrix.scale) {
            *v *= d;
        }

        z
    }

    // Refine against the original sparse matrix. Reuse the scaled row
    // activities for the primal residual and then the dual correction.
    // On return they hold the low bits of the corrected prices.
    fn correct(
        &self,
        problem: &Problem,
        activity: &mut [f64],
        products: &kkt::Products,
        x: &mut [f64],
        y: &mut [f64],
    ) {
        let n = x.len();
        let units = &self.matrix.scale[n..];

        for (i, ((&ax, &scale), value)) in products
            .activity
            .iter()
            .zip(units)
            .zip(activity.iter_mut())
            .enumerate()
        {
            // Subtract the active endpoint before rounding the dot product.
            // Near-parallel rows can amplify a lost low bit by millions.
            if self.status[n + i] != Basic {
                let diff = certificate::activity_minus(problem, i, x, *value * scale);

                if diff.is_finite() {
                    *value = diff / scale;
                    continue;
                }
            }

            *value = ax / scale - *value;
        }
        self.factor.solve(activity);

        for (&j, delta) in self.basic.iter().zip(activity.iter_mut()) {
            if j < n {
                x[j] += self.matrix.scale[j] * *delta;
                // B contains -A with power-of-two scaling. Subtract the
                // transpose product before rounding, as for the primal
                // residual above. One ulp here can move the dual bound.
                let cost = problem.sense().sign() * problem.objective()[j];
                let mut reduced = certificate::Dot::default();
                reduced.add(cost, self.matrix.scale[j]);
                let (indices, entries) = self.matrix.columns.row(j);

                for (&row, &a) in indices.iter().zip(entries) {
                    let r = row as usize;
                    reduced.add(a, y[r] * units[r]);
                }

                *delta = reduced.value();

                if !delta.is_finite() {
                    *delta = (cost - products.aty[j]) * self.matrix.scale[j];
                }
            } else {
                *delta = 0.;
            }
        }
        self.factor.solve_transpose(activity);

        for (i, ((v, a), &scale)) in y.iter_mut().zip(activity).zip(units).enumerate() {
            // A basic activity has zero price. Even a tiny wrong sign
            // can select an infinite endpoint in the box minimum.
            if self.status[n + i] == Basic {
                *v = 0.;
                *a = 0.;
            } else {
                // TwoSum preserves the part of the correction too small
                // to store in the exported price.
                let change = -*a / scale;
                let sum = *v + change;
                let rounded = sum - *v;
                *a = (*v - (sum - rounded)) + (change - rounded);
                *v = sum;
            }
        }
    }

    // When neither side is feasible and a cost points to infinity,
    // minimize the same objective on the recession cone intersected
    // with a bounded box. Zero is feasible. An optimum of zero supplies
    // dual-feasible prices for the original LP. Only the basis and
    // prices are carried over, even if the auxiliary optimum is negative.
    fn dual_phase_one(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        start: Instant,
        iterations: &mut u64,
        state: &State,
        eps: f64,
    ) {
        let n = problem.num_vars();

        for (side, &cost) in self.status[..n].iter_mut().zip(&state.reduced) {
            *side = if cost < 0.0 { Upper } else { Lower };
        }
        let mut aux = self.start(problem, Phase::DualFeasibility);
        let mut opts = settings.clone();
        // Bound the cost of finding a starting basis. Both phases share
        // the caller's iteration counter and absolute start time.
        opts.iteration_limit = opts
            .iteration_limit
            .min(iterations.saturating_add(10 * self.basic.len() as u64));
        let (status, _) = self.run(problem, &opts, start, &mut aux, iterations, eps);

        if status == Status::NumericalError {
            self.reset(problem);
            return;
        }
        for (j, b) in intervals(problem).enumerate() {
            if self.status[j] != Basic {
                self.status[j] = b.priced(aux.reduced[j]);
            }
        }
    }

    // Convert the scaled basis solution to original units before deciding
    // whether to accept it, refine it or resume pricing.
    fn candidate(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        start: Instant,
        mut state: State,
        status: Status,
        mut y: Vec<f64>,
    ) -> (Vec<f64>, Vec<f64>, kkt::Kkt) {
        self.work.bounds = state.bounds;
        self.work.reference = state.reference;
        let (x, activity) = state.z.split_at_mut(problem.num_vars());

        if y.len() == problem.num_rows() {
            y.copy_from_slice(&state.reduced[x.len()..]);
            state.reduced.truncate(x.len());
        } else {
            y = state.reduced.split_off(x.len());
        }

        for (v, d) in x.iter_mut().zip(&self.matrix.scale) {
            *v *= d;
        }

        for (v, d) in y.iter_mut().zip(&self.matrix.scale[problem.num_vars()..]) {
            *v /= d;
        }

        self.work.reduced = state.reduced;
        let mut products = std::mem::take(&mut self.work.products);
        let mut kkt = kkt::evaluate(problem, x, &y, &mut products);

        // A tiny relative residual can still mean a full ulp outside
        // a large active bound. Substitution can amplify such a miss
        // when an energy-scaled trial returns to original coordinates.
        if status == Status::Optimal
            && (kkt.worst() > 1e-13
                || (kkt.primal > 0. && (self.energy_scaled || self.large_rows(settings.tolerance))))
            && !settings.expired(start)
        {
            // Edge weights die at the last pivot and already span both vectors.
            let (trial_x, trial_y) = state.edge.split_at_mut(x.len());
            trial_x.copy_from_slice(x);
            trial_y.copy_from_slice(&y);
            self.correct(problem, activity, &products, trial_x, trial_y);
            let mut refined = kkt::evaluate(problem, trial_x, trial_y, &mut products);

            // Compare both points with compensated dual objectives before
            // deciding whether to discard a correction. Large opposing
            // prices can reverse the ordering of the two rounded gaps.
            if kkt.gap.max(refined.gap) > 1e-13 {
                // Both KKT checks have finished. The transpose buffers and
                // the leading reduced costs can price both points in place.
                products.qx.resize(x.len(), 0.);
                let mut prices = certificate::BoxPrices([
                    &mut self.work.reduced,
                    &mut products.aty,
                    &mut products.qx,
                ]);
                Self::reprice(&mut prices, problem, &y, &[], &mut kkt);
                Self::reprice(&mut prices, problem, trial_y, activity, &mut refined);
                products.qx.clear();
            }

            // Cancellation in the dual objective can make a slightly
            // infeasible point appear closer to that estimate. Prefer
            // exact feasibility if prices are no worse and all tests pass.
            if refined.worst() < kkt.worst()
                || (kkt.primal > 0.
                    && refined.primal == 0.
                    && refined.dual <= kkt.dual
                    && refined.worst() <= settings.tolerance)
            {
                x.copy_from_slice(trial_x);
                y.copy_from_slice(trial_y);
                kkt = refined;
            }
        }

        let balance = status == Status::Optimal
            && kkt.worst() <= settings.tolerance
            && kkt.global_primal > settings.tolerance / SCALED_MARGIN
            && !settings.expired(start)
            && projection::plain_residual(problem, x) > settings.tolerance;

        if status == Status::Optimal
            && (balance || kkt.primal > settings.tolerance)
            && kkt.dual <= settings.tolerance
            && !settings.expired(start)
        {
            let expired = || settings.expired(start);
            let trial = &mut state.edge[..x.len()];
            trial.copy_from_slice(x);
            self.project_basic(problem, trial, balance, |point| {
                let refined = kkt::evaluate(problem, point, &y, &mut products);

                let accept = if balance {
                    refined.worst() <= settings.tolerance
                        && projection::plain_residual(problem, point) <= settings.tolerance
                } else {
                    refined.worst() < kkt.worst()
                };

                if accept {
                    kkt = refined;
                    x.copy_from_slice(point);
                }
                (accept && kkt.worst() <= settings.tolerance) || expired()
            });
        }

        self.work.products = products;
        self.work.edge = state.edge;
        state.z.truncate(problem.num_vars());
        (state.z, y, kkt)
    }

    fn reprice(
        prices: &mut certificate::BoxPrices<'_>,
        problem: &Problem,
        y: &[f64],
        tail: &[f64],
        kkt: &mut kkt::Kkt,
    ) {
        if let Some(bound) = prices.refined_bound(problem, problem.var_bounds(), y, tail) {
            kkt.dual_objective = bound;
            kkt.gap = (kkt.primal_objective - bound).abs()
                / (1. + kkt.primal_objective.abs() + bound.abs());
        }
    }

    // A basic miss can be tiny relative to a large row, or get amplified
    // by a large coefficient when a variable is clamped. Look for these
    // in original units without repricing on scaled roundoff.
    fn refinement_tolerance(&self, state: &State, tolerance: f64) -> Option<f64> {
        self.basic
            .iter()
            .filter_map(|&j| {
                let v = state.z[j];
                let edge = v.clamp(state.bounds[j].lo, state.bounds[j].hi);
                let miss = (v - edge).abs();

                if miss <= 8. * f64::EPSILON * v.abs().max(edge.abs()) {
                    return None;
                }

                self.amplified(j, miss, tolerance).then_some(miss * 0.5)
            })
            .reduce(f64::min)
    }

    pub(super) fn solve(&mut self, problem: &Problem, settings: &Settings) -> Solution {
        self.solve_after(problem, settings, Instant::now(), 0)
    }

    pub(super) fn solve_after(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        start: Instant,
        iterations: u64,
    ) -> Solution {
        self.solve_reusing(problem, settings, start, iterations, Default::default())
    }

    pub(super) fn solve_reusing(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        start: Instant,
        mut iterations: u64,
        storage: (Vec<f64>, Vec<f64>),
    ) -> Solution {
        let (z, mut prices) = storage;
        // Avoid chasing tiny violations in scaled coordinates when the
        // current basis already passes all original-unit checks.
        let mut eps = settings.tolerance.clamp(1e-8, 1e-7);
        let mut state = self.start_in(problem, Phase::Optimize, z);

        // A retained basis can require the same correction as the last
        // tiny pivot, even when the model has not changed.
        if !self.cold && self.large_rows(settings.tolerance) && !settings.expired(start) {
            self.correct_basis(problem, &mut state);
        }

        if std::mem::take(&mut self.cold)
            && settings.iteration_limit > 0
            && !settings.expired(start)
            && self
                .basic
                .iter()
                .any(|&j| state.z[j] < state.bounds[j].lo || state.z[j] > state.bounds[j].hi)
            && state.has_open_price(0.0)
        {
            self.dual_phase_one(problem, settings, start, &mut iterations, &state, eps);
            state = self.start(problem, Phase::Optimize);
        }

        let (mut status, certificate, x, mut y, kkt) = loop {
            let (status, certificate) =
                self.run(problem, settings, start, &mut state, &mut iterations, eps);

            // A limit or numerical stop may interrupt a perturbed run.
            // Never export its temporary dual prices.
            if !state.shifts.is_empty() {
                if status == Status::NumericalError {
                    // A failed factorization cannot reprice the basis.
                    state.reduced.fill(0.);
                } else {
                    state = self.start(problem, Phase::Optimize);
                }
            }

            let retry = if status == Status::Optimal {
                self.refinement_tolerance(&state, settings.tolerance)
                    .filter(|&target| target <= eps * 0.5)
            } else {
                None
            };

            let (x, y, kkt) = self.candidate(problem, settings, start, state, status, prices);

            if status != Status::Optimal {
                break (status, certificate, x, y, kkt);
            }

            // The scaled basis can pass even when the original point needs
            // correction. If the deadline precluded refinement, retain the
            // basis for a later solve. Nonfinite results still fail below.
            if kkt.worst() > settings.tolerance && settings.expired(start) {
                break (Status::TimeLimit, None, x, y, kkt);
            }
            if let Some(target) = retry {
                eps = target.min(settings.tolerance);
            } else if kkt.worst() > settings.tolerance && eps > settings.tolerance / 1e3 {
                eps = settings.tolerance.min(eps / 10.);
            } else {
                break (status, certificate, x, y, kkt);
            }

            state = self.start_in(problem, Phase::Optimize, x);
            prices = y;
        };

        let sign = problem.sense().sign();

        if certificate.is_none()
            && (!kkt.worst().is_finite()
                || (status == Status::Optimal && kkt.worst() > settings.tolerance))
        {
            status = Status::NumericalError;
        }
        if status == Status::NumericalError {
            self.reset(problem);
            self.cold = true;
        }

        for v in &mut y {
            *v *= sign;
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
            restarts: 0,
            solve_time: start.elapsed(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Backend, Solver};
    use super::*;
    use crate::Bounds;

    #[test]
    fn reprice_a_rejected_pivot_on_the_retained_basis() {
        // The last row is 1.5 times the first plus twice the second
        // except for a 1e-10 correction on x. The nominal solution is
        // 10,000 for each variable. With the first two updates still in place the
        // forward and transpose solves disagree on the last pivot.
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(
                3,
                3,
                [
                    (0, 0, 3.),
                    (0, 1, 10.),
                    (0, 2, 23.),
                    (1, 0, 21.),
                    (1, 1, 1.),
                    (1, 2, 21.),
                    (2, 0, 46.500_000_000_1),
                    (2, 1, 17.),
                    (2, 2, 76.5),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![360_000., 430_000., 1_400_000.000_001]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1e8; 3]).unwrap(),
        )
        .unwrap();

        let settings = Settings {
            tolerance: 1e-8,
            iteration_limit: 3,
            ..Settings::default()
        };

        let mut simplex = Simplex::unscaled(&p).unwrap();
        let solution = simplex.solve(&p, &settings);
        assert_eq!(solution.status, Status::Optimal);
        assert_eq!(solution.iterations, 3);
        assert!(solution.residuals.primal <= settings.tolerance);
    }

    #[test]
    fn triangular_purchase_start_prices_shared_capacity_and_obeys_the_pivot_limit() {
        for sign in [1., -1.] {
            let make = if sign > 0. {
                Problem::minimize
            } else {
                Problem::maximize
            };

            // 3x <= 2u+v and x+3y <= 2v+2w. The first pivot
            // leaves v a reduced cost of 1/2 for the next row.
            // A third row using both pivots must remain basic.
            let p = make(
                vec![0., 0., 2. * sign, 1.5 * sign, 3. * sign],
                Csr::from_triplets(
                    4,
                    5,
                    [
                        (0, 0, 1.),
                        (0, 1, 1.),
                        (1, 0, 3.),
                        (1, 2, -2.),
                        (1, 3, -1.),
                        (2, 0, -1.),
                        (2, 1, -3.),
                        (2, 3, 2.),
                        (2, 4, 2.),
                        (3, 1, 1.),
                        (3, 2, -1.),
                        (3, 3, -1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![1., f64::NEG_INFINITY, 0., f64::NEG_INFINITY],
                    vec![1., 0., f64::INFINITY, 0.],
                )
                .unwrap(),
                Bounds::nonnegative(5),
            )
            .unwrap();

            for limit in 0..=3 {
                for build in [Simplex::new, Simplex::unscaled] {
                    let mut simplex = build(&p).unwrap();
                    assert_eq!(simplex.start_capacity(&p, limit), limit.min(2));

                    if limit > 0 {
                        assert_eq!(simplex.status[2], Basic);
                        assert_eq!(simplex.status[6], Upper);
                        assert_eq!(simplex.status[8], Basic);
                        assert_eq!(simplex.start_capacity(&p, limit), 0);
                    }

                    if limit > 1 {
                        assert_eq!(simplex.status[3], Basic);
                        assert_eq!(simplex.status[7], Lower);
                    }

                    let answer = simplex.solve(&p, &Settings::default());
                    assert_eq!(answer.status, Status::Optimal);
                    assert!((answer.objective - 1.6875 * sign).abs() < 1e-10);
                    assert!((answer.x[0] - 0.375).abs() < 1e-10);
                }
            }
        }
    }

    #[test]
    fn reclaimed_relaxation_storage_survives_a_conflict_and_reoptimization() {
        let n = 137;
        let mut p = Problem::minimize(
            vec![-1.; n],
            Csr::from_triplets(n, n, (0..n).map(|i| (i, i, 1.))).unwrap(),
            Bounds::at_most(vec![1.; n]).unwrap(),
            Bounds::new(vec![0.; n], vec![2.; n]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let mut storage = (vec![f64::NAN; 2 * n], vec![f64::NAN; n]);
        let addresses = (storage.0.as_ptr(), storage.1.as_ptr());

        for step in [0, 1, 2, 3, 4] {
            let mut lower = vec![0.; n];

            let mut upper = vec![2.; n];

            if step == 1 || step == 3 {
                lower[n - 1] = 2.;
            } else if step == 2 {
                upper[0] = 0.;
            }
            let bounds = Bounds::new(lower, upper).unwrap();
            p.set_var_bounds(bounds.clone()).unwrap();
            solver.set_var_bounds(bounds).unwrap();

            let mut lp = solver.solve_reusing(storage);
            assert_eq!((lp.x.as_ptr(), lp.y.as_ptr()), addresses);

            if step == 1 || step == 3 {
                assert_eq!(lp.status, Status::Infeasible);
                assert!(lp.certificate.as_ref().unwrap().verify(&p));
            } else {
                assert_eq!(lp.status, Status::Optimal);
                assert_eq!(lp.x[0], if step == 2 { 0. } else { 1. });
                assert!(lp.x[1..].iter().all(|&x| x == 1.));
                assert_eq!(lp.residuals.primal, 0.);
                assert_eq!(lp.residuals.dual, 0.);
                assert_eq!(lp.residuals.gap, 0.);
            }

            lp.x.fill(f64::NAN);
            lp.y.fill(f64::NAN);
            storage = (lp.x, lp.y);
        }
    }

    #[test]
    fn simplex_warm_starts_and_edits_need_no_dense_center() {
        let p = Problem::maximize(
            vec![1.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::at_most(vec![3.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();

        for build in [Solver::new_simplex, Solver::new_auto] {
            let settings = Settings {
                iteration_limit: 64,
                ..Settings::default()
            };
            let mut s = build(&p, settings).unwrap();
            assert!(s.basis().is_some());
            s.warm_start(&[1.], &[0.]).unwrap();
            assert_eq!(s.solve().x, [3.]);
            s.set_row_bounds(Bounds::at_most(vec![2.]).unwrap())
                .unwrap();
            assert_eq!(s.solve().x, [2.]);
            s.set_objective(vec![-1.]).unwrap();
            assert_eq!(s.solve().x, [0.]);
            assert_eq!((s.center.x.capacity(), s.center.y.capacity()), (0, 0));
        }
    }

    #[test]
    fn refinement_reuses_each_activity_after_its_primal_update() {
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(2, 1, [(0, 0, 3.), (1, 0, 1.)]).unwrap(),
            Bounds::at_least(vec![6., 0.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        let mut simplex = Simplex::unscaled(&p).unwrap();
        let optimum = simplex.solve(&p, &Settings::default());
        assert_eq!(optimum.status, Status::Optimal);
        assert_eq!(optimum.x, [2.]);

        // Row 0 prices the decision. Row 1 has a basic activity.
        // Its nonzero primal correction must not leak into either price.
        let mut x = [2.5];
        let mut y = [1. / 3., 0.];
        let mut activity = [6., 2.5];
        let mut products = kkt::Products::default();
        kkt::evaluate(&p, &x, &y, &mut products);
        simplex.correct(&p, &mut activity, &products, &mut x, &mut y);
        assert_eq!(x, [2.]);
        assert_eq!(y, [1. / 3., 0.]);
        assert_eq!(activity, [(-3.0_f64).mul_add(y[0], 1.) / 3., 0.]);
        assert_ne!(activity[0], 0.);
    }

    #[test]
    fn branch_probes_share_only_matching_default_coefficients() {
        let build = |a| {
            Problem::maximize(
                vec![1., 2.],
                Csr::from_triplets(1, 2, [(0, 0, a), (0, 1, 1.)]).unwrap(),
                Bounds::at_most(vec![3.]).unwrap(),
                Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
            )
            .unwrap()
        };
        let p = build(16.);
        let mut parent = Simplex::new(&p).unwrap();
        let settings = Settings::default();
        let lp = parent.solve(&p, &settings);
        assert_eq!(lp.status, Status::Optimal);
        let mut child = p.clone();
        child
            .set_var_bounds(Bounds::new(vec![0.; 2], vec![1., 0.]).unwrap())
            .unwrap();
        let mut probe = parent.probe(&child).unwrap();
        assert!(Arc::ptr_eq(&parent.matrix, &probe.matrix));
        probe.extend_basis(&child, &parent);
        assert_eq!(probe.solve(&child, &settings).objective, 3. / 16.);
        assert_eq!(parent.solve(&p, &settings).objective, lp.objective);
        let different = build(8.);
        let mut rebuilt = parent.probe(&different).unwrap();
        assert!(!Arc::ptr_eq(&parent.matrix, &rebuilt.matrix));
        assert_eq!(rebuilt.solve(&different, &settings).objective, 2.25);

        let plain = Simplex::unscaled(&p).unwrap();
        let standard = plain.probe(&p).unwrap();
        assert!(!Arc::ptr_eq(&plain.matrix, &standard.matrix));
        assert_eq!(parent.matrix.scale, standard.matrix.scale);
    }

    #[test]
    fn zero_cost_start_compares_violations_in_scaled_rows() {
        // With x=0 the scaled errors are (1, 1, 0). At x=1 they are
        // (0, 0, 1), even though the last row has the largest units.
        let mut p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(3, 1, [(0, 0, 1.), (1, 0, 1.), (2, 0, 1024.)]).unwrap(),
            Bounds::equal_to(vec![1., 1., 0.]).unwrap(),
            Bounds::new(vec![0.], vec![1.]).unwrap(),
        )
        .unwrap();

        let start = |p: &Problem| {
            let mut simplex = Simplex::new(p).unwrap();
            simplex.start_phase_one(p, &[0.9]);
            simplex.status[0]
        };
        assert_eq!(start(&p), Upper);
        p.set_row_bounds(Bounds::equal_to(vec![0., 0., 1024.]).unwrap())
            .unwrap();
        assert_eq!(start(&p), Lower);
        p.set_row_bounds(Bounds::free(3)).unwrap();
        assert_eq!(start(&p), Lower);
    }

    #[test]
    fn sparse_prices_keep_row_order_across_runs_and_partial_blocks() {
        let n = 96;

        for extra in 0..8 {
            let a = Csr::from_triplets(
                5,
                n,
                (0..5).flat_map(|i| {
                    (0..5)
                        .map(|k| k * 2)
                        .chain(16..16 + MIN_RUN)
                        .chain((0..extra).map(|k| 36 + 3 * k))
                        .map(move |j| (i, j, 1. + j as f64 / 8.))
                }),
            )
            .unwrap();

            let p = Problem::minimize(
                vec![1.; n],
                a,
                Bounds::at_least(vec![0.; 5]).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap();
            let solver = Simplex::unscaled(&p).unwrap();
            let prices = [1e16, 1., -1e16, 0., -0.5];

            let mut actual = vec![0.25; n];
            actual.extend(prices);
            let mut expected = actual.clone();

            for (i, v) in prices.into_iter().enumerate() {
                let (ids, coeff) = solver.matrix.rows.row(i);

                for (&j, &a) in ids.iter().zip(coeff) {
                    expected[j as usize] += v * a;
                }
            }
            solver.price(&mut actual);
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn padded_pricing_matches_sparse_rows_including_missing_terms() {
        let n = 29;
        let m = 7;
        let a = Csr::from_triplets(
            m,
            n,
            (0..m).flat_map(|i| {
                (0..n)
                    .filter(move |&j| (j + i) % 4 != 0)
                    .map(move |j| (i, j, (i + 2 * j + 1) as f64 / 7.))
            }),
        )
        .unwrap();

        let p = Problem::minimize(
            vec![1.; n],
            a,
            Bounds::at_least(vec![0.; m]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap();
        let dense = Simplex::new(&p).unwrap();
        let mut sparse = Simplex::new(&p).unwrap();
        Arc::get_mut(&mut sparse.matrix).unwrap().pricing_rows = PricingRows::Sparse(vec![]);
        assert!(matches!(dense.matrix.pricing_rows, PricingRows::Dense(_)));

        for first in [0., -1e-10, 3.25, f64::INFINITY] {
            let mut prices = vec![0.25; n];
            prices.extend([first, 0., -0.5, 1., 1e5, -0.1, 0.]);
            let mut expected = prices.clone();
            sparse.price(&mut expected);
            dense.price(&mut prices);
            assert_eq!(prices, expected);
        }
    }

    #[test]
    fn deleted_rows_keep_activity_and_pivot_orders_distinct() {
        let p = Problem::minimize(
            vec![1.; 4],
            Csr::from_triplets(6, 4, (0..6).map(|i| (i, i % 4, 1.))).unwrap(),
            Bounds::at_most(vec![1.; 6]).unwrap(),
            Bounds::nonnegative(4),
        )
        .unwrap();
        let mut simplex = Simplex::new(&p).unwrap();
        // Rows 1 and 3 have a basic structural variable. Remove
        // activities 0 and 4, which occupy positions 5 and 3.
        simplex.status.copy_from_slice(&[
            Lower, Basic, Lower, Basic, Basic, Upper, Basic, Lower, Basic, Basic,
        ]);
        simplex.basic.copy_from_slice(&[9, 1, 6, 8, 3, 4]);
        simplex.weights.copy_from_slice(&[1., 2., 3., 4., 5., 6.]);
        simplex.retain_rows(4, &[false, true, true, true, false, true]);
        assert_eq!(simplex.basic, [7, 1, 5, 3]);
        assert_eq!(simplex.weights, [1., 2., 3., 5.]);
        assert_eq!(simplex.basis().0, [Lower, Basic, Lower, Basic]);
        assert_eq!(simplex.basis().1, [Upper, Basic, Lower, Basic]);
    }

    #[test]
    fn expired_budget_stops_before_refining_a_retained_basis() {
        // 49 * (1 / 49) rounds just below 1. The basis is optimal at
        // ordinary tolerances, but a stricter check needs refinement.
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(1, 1, [(0, 0, 49.)]).unwrap(),
            Bounds::equal_to(vec![1.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        let mut simplex = Simplex::new(&p).unwrap();
        let ordinary = Settings::default();
        let first = simplex.solve(&p, &ordinary);
        assert_eq!(first.status, Status::Optimal);
        assert!(first.residuals.primal > 1e-20);

        let expired = Settings {
            tolerance: 1e-20,
            time_limit: Some(std::time::Duration::ZERO),
            ..Settings::default()
        };
        let stopped = simplex.solve(&p, &expired);
        assert_eq!(stopped.status, Status::TimeLimit);
        assert_eq!(stopped.iterations, 0);
        let resumed = simplex.solve(&p, &ordinary);
        assert_eq!(resumed.status, Status::Optimal);
        assert_eq!(resumed.iterations, 0);
    }

    #[test]
    fn box_minimum_repairs_prices_only_when_the_initial_rows_are_infeasible() {
        let lp = |rhs, upper| {
            Problem::minimize(
                vec![-1., 0.],
                Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
                Bounds::equal_to(vec![rhs]).unwrap(),
                Bounds::new(vec![0.; 2], vec![upper, 1.]).unwrap(),
            )
            .unwrap()
        };

        for (rhs, upper, side) in [(0., 1., Lower), (1., 1., Upper), (1., f64::INFINITY, Lower)] {
            let p = lp(rhs, upper);
            let mut simplex = Simplex::new(&p).unwrap();
            simplex.prefer_dual_start(&p);
            assert_eq!(simplex.status, [side, Lower, Basic]);
            let sol = simplex.solve(&p, &Settings::default());
            assert_eq!(sol.status, Status::Optimal);
            assert_eq!(sol.x, [rhs, 0.]);
        }
    }

    #[cfg(feature = "direct")]
    #[test]
    fn triangular_start_uses_fresh_rows_and_preserves_zero_prices() {
        let make = |cost| {
            Problem::minimize(
                vec![0., 0., 0., cost],
                Csr::from_triplets(
                    2,
                    4,
                    [
                        (0, 0, 1.),
                        (0, 1, 1.),
                        (1, 1, 1.),
                        (0, 2, 2.),
                        (1, 2, 2.),
                        (1, 3, 1.),
                    ],
                )
                .unwrap(),
                Bounds::equal_to(vec![3., 1.]).unwrap(),
                Bounds::nonnegative(4),
            )
            .unwrap()
        };
        let p = make(2.);
        let mut simplex = Simplex::new(&p).unwrap();
        assert_eq!(simplex.start_triangular(&p), 2);
        let sol = simplex.solve(&p, &Settings::default());
        assert_eq!(sol.status, Status::Optimal);
        assert_eq!(sol.x, [2., 1., 0., 0.]);
        assert_eq!(sol.y, [0., 0.]);
        let open = make(-1.);
        let mut simplex = Simplex::new(&open).unwrap();
        assert_eq!(simplex.start_triangular(&open), 0);
        assert_eq!(simplex.basic, [4, 5]);
    }

    #[cfg(feature = "direct")]
    #[test]
    fn short_phase_one_rows_retain_weights_and_recover_original_prices() {
        // Include the activity column in the support. Four entries keep
        // the initial estimate, five trigger the inverse row norm update.
        for (width, weight) in [(3, 1.), (4, 0.25)] {
            let n = 128;
            let p = Problem::minimize(
                (0..n).map(|j| if j == 0 { -1. } else { 1. }).collect(),
                Csr::from_triplets(1, n, (0..width).map(|j| (0, j, 2.))).unwrap(),
                Bounds::equal_to(vec![6.]).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap();
            let mut simplex = Simplex::unscaled(&p).unwrap();
            simplex.pricing = DualPricing::SparsePhaseOne;
            let sol = simplex.solve(&p, &Settings::default());
            assert_eq!(sol.status, Status::Optimal);
            assert_eq!(sol.x[0], 3.);
            assert_eq!(sol.y, [-0.5]);
            assert_eq!(simplex.weights, [weight]);
        }
    }

    #[test]
    fn primal_pricing_respects_edge_weights_across_mask_and_tail() {
        // Column 0 is fixed. The last full block ends on an upper
        // endpoint and the tail starts on a lower one. Equal scores
        // choose the first eligible column in the original order.
        let mut cost = vec![0.; 17];
        cost[0] = -100.;
        cost[1] = -1.;
        cost[15] = 4.;
        cost[16] = -4.;
        let mut hi = vec![1.; 17];
        hi[0] = 0.;
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(1, 17, [(0, 1, 1.), (0, 15, 1.), (0, 16, 1.)]).unwrap(),
            Bounds::at_most(vec![3.]).unwrap(),
            Bounds::new(vec![0.; 17], hi).unwrap(),
        )
        .unwrap();

        let settings = Settings {
            iteration_limit: 1,
            ..Settings::default()
        };

        for (weight, expected) in [(1., [0., 0.]), (2., [1., 1.])] {
            let mut simplex = Simplex::unscaled(&p).unwrap();
            simplex.status[..17].fill(Lower);
            simplex.status[15] = Upper;
            let mut state = simplex.start(&p, Phase::Optimize);
            state.edge[15] = weight;
            let mut iterations = 0;
            let (outcome, _) = simplex.run(
                &p,
                &settings,
                Instant::now(),
                &mut state,
                &mut iterations,
                1e-8,
            );
            assert_eq!(outcome, Status::IterationLimit);
            assert_eq!(iterations, 1);
            assert_eq!(&state.z[15..17], &expected);
        }
    }

    #[test]
    fn ratio_scan_matches_scalar_bound_and_threshold_checks_in_both_layouts() {
        let prices = [
            0.,
            1.,
            -2.,
            f64::NAN,
            -1.,
            3.,
            1.,
            -4.,
            -5.,
            0.,
            1.,
            2.,
            -3.,
            0.,
            0.,
            7.,
            8.,
            -9.,
            1.,
        ];
        let support: Vec<_> = (0..prices.len()).collect();

        let bounds: Vec<_> = (0..prices.len())
            .map(|j| Interval {
                lo: 0.,
                hi: f64::from(j % 5 != 0),
            })
            .collect();

        for n in 0..=prices.len() {
            let mut sides = vec![Free; n];
            let mut moves = Moves(Vec::new());
            moves.reset(&bounds[..n], &sides);

            for offset in 0..=4 {
                for sign in [-1., 1.] {
                    for indices in [&[][..], &support[..n]] {
                        let mut selected = Vec::new();
                        moves.visit(&prices[..n], indices, sign, 1., |j, a| {
                            selected.push((j, a))
                        });

                        let expected: Vec<_> = prices[..n]
                            .iter()
                            .copied()
                            .enumerate()
                            .filter(|&(j, a)| a.abs() > 1. && bounds[j].allows(sides[j], -sign * a))
                            .collect();
                        assert_eq!(selected, expected);
                    }
                }

                for (j, side) in sides.iter_mut().enumerate() {
                    *side = [Basic, Lower, Upper, Free][(j + offset) % 4];
                    moves.set(j, bounds[j], *side);
                }
            }
        }
    }

    #[test]
    fn sparse_leaving_prices_match_full_scans_after_weight_and_activity_changes() {
        let m = 2 * ROW_BITS + 3;
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(m, 1, (0..m).map(|i| (i, 0, 1.))).unwrap(),
            Bounds::equal_to(vec![0.; m]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        let mut simplex = Simplex::unscaled(&p).unwrap();
        let mut state = simplex.start(&p, Phase::Optimize);

        let mut blocks = vec![ViolationBlock::default(); m.div_ceil(ROW_BITS)];
        // Distinguish the first row in scan order from the smallest
        // basic column in Bland's rule. Include a tie across blocks.
        simplex.basic.reverse();

        for (i, z, w) in [
            (0, 3., 1.),
            (ROW_BITS, -3., 1.),
            (m - 1, 2., 1.),
            (0, 3., 4.),
            (ROW_BITS, -4., 16.),
            (m - 2, -2., 1.),
            (m - 2, 0., 1.),
            (m - 1, 0., 1.),
            (0, 0., 1.),
            (ROW_BITS, 1e-10, 1.),
        ] {
            let j = simplex.basic[i];
            state.z[j] = z;
            simplex.weights[i] = w;
            state.update_violation(&mut blocks, i, j, 1e-8);

            for bland in [false, false, true, false] {
                assert_eq!(
                    simplex.leaving(&state, &mut blocks, 1e-8, bland),
                    simplex.leaving(&state, &mut [], 1e-8, bland)
                );
            }
        }
        assert!(blocks.iter().all(|block| block.mask == 0));
    }

    #[test]
    fn sparse_primal_exchange_checks_its_column_even_with_dense_prices() {
        for (m, n) in [(150, 2), (2048, 2), (2048, 512)] {
            let mut cost = vec![0.; n];
            cost[0] = -1.;
            let p = Problem::minimize(
                cost,
                Csr::from_triplets(m, n, (0..n).map(|j| (0, j, 1.))).unwrap(),
                Bounds::at_most(vec![1.; m]).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap();

            let mut simplex = Simplex::unscaled(&p).unwrap();
            let mut state = simplex.start(&p, Phase::Optimize);
            let mut iterations = 0;
            let (outcome, _) = simplex.run(
                &p,
                &Settings::default(),
                Instant::now(),
                &mut state,
                &mut iterations,
                1e-8,
            );
            assert_eq!(outcome, Status::Optimal);
            assert_eq!(iterations, 1);
            assert_eq!(state.z[0], 1.);
            assert_eq!(simplex.basic[0], 0);
            let mut pivot = simplex.work.pivot.take().unwrap();
            assert_eq!(pivot.affected, [0]);
            assert_eq!(pivot.support.is_empty(), n == 512);
            assert_eq!(
                pivot.violations,
                vec![ViolationBlock::default(); m.div_ceil(ROW_BITS)]
            );

            // The new basic column and the leaving activity have separate
            // finite checks, even when all other row values stay put.
            state.z[0] = -1.;
            assert!(simplex.check_state(&state, &mut pivot, 1e-8));
            assert_eq!(pivot.violations[0].mask, 1);
            state.z[0] = f64::INFINITY;
            assert!(!simplex.check_state(&state, &mut pivot, 1e-8));
            state.z[0] = 1.;
            state.reduced[n] = f64::NAN;
            assert!(!simplex.check_state(&state, &mut pivot, 1e-8));
        }
    }

    #[test]
    fn support_keeps_nonfinite_values_and_row_order() {
        let values = [
            0.,
            -0.,
            f64::INFINITY,
            0.,
            0.,
            1.,
            0.,
            -2.,
            f64::NAN,
            0.,
            0.,
            3.,
            0.,
            0.,
            0.,
            0.,
            4.,
            0.,
        ];

        for n in 0..=values.len() {
            let mut rows = Vec::new();
            nonzeros(&values[..n], &mut rows);
            assert_eq!(
                rows,
                (0..n).filter(|&i| values[i] != 0.).collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn auxiliary_box_preserves_recession_signs_and_original_bounds() {
        let m = 512;
        let n = 2 * m;
        let entries = (0..m).flat_map(|i| (0..6).map(move |k| (i, (2 * i + k) % n, 1.)));
        let lp = Problem::minimize(
            vec![1.; n],
            Csr::from_triplets(m, n, entries).unwrap(),
            Bounds::at_most(vec![8.; m]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap();
        let mut simplex = Simplex::with_scale(&lp, vec![4.; n + m]);
        let aux = simplex.start(&lp, Phase::DualFeasibility);
        assert_eq!((aux.bounds[0].lo, aux.bounds[0].hi), (0., 0.5));
        assert_eq!((aux.bounds[n].lo, aux.bounds[n].hi), (-2., 0.));
        let original = simplex.start(&lp, Phase::Optimize);
        assert_eq!(original.bounds[0].hi, f64::INFINITY);
        assert_eq!(original.bounds[n].hi, 2.);
    }

    #[cfg(feature = "direct")]
    #[test]
    fn wide_free_columns_enable_sparse_auxiliary_pricing_with_budget() {
        let m = 1025;
        let n = 2 * m;
        let entries = (0..n).map(|j| (j % m, j, 1.));
        let lp = Problem::minimize(
            vec![1.; n],
            Csr::from_triplets(m, n, entries).unwrap(),
            Bounds::equal_to(vec![1.; m]).unwrap(),
            Bounds::free(n),
        )
        .unwrap();

        let budget = 8 * m as u64;
        assert!(matches!(
            Simplex::automatic(&lp, budget).unwrap().pricing,
            DualPricing::SparsePhaseOne
        ));
        assert!(matches!(
            Simplex::automatic(&lp, budget - 1).unwrap().pricing,
            DualPricing::Exact
        ));
    }

    #[test]
    fn wide_scaling_accounts_for_column_degree_and_budget() {
        let build = |m| {
            let entries = (0..m).flat_map(|i| {
                (0..8).map(move |k| (i, if k == 0 { 0 } else { 1 + (i + k) % (2 * m - 1) }, 1.))
            });

            Problem::minimize(
                vec![1.; 2 * m],
                Csr::from_triplets(m, 2 * m, entries).unwrap(),
                Bounds::at_most(vec![1.; m]).unwrap(),
                Bounds::nonnegative(2 * m),
            )
            .unwrap()
        };
        let lp = build(128);
        let m = lp.num_rows();
        let scale = &Simplex::automatic(&lp, 512).unwrap().matrix.scale;
        assert!(scale[0] < scale[30]);
        assert!(scale[2 * m] > 1.);
        assert_eq!(
            Simplex::automatic(&lp, 511).unwrap().matrix.scale,
            Simplex::new(&lp).unwrap().matrix.scale
        );
        let large = build(1025);
        assert_eq!(
            Simplex::automatic(&large, 10000).unwrap().matrix.scale,
            Simplex::new(&large).unwrap().matrix.scale
        );
    }

    #[test]
    fn automatic_row_scaling_respects_budget_and_small_coefficients() {
        let n = 256;
        let build = |a| {
            let entries = (0..n).flat_map(|i| {
                (0..8).map(move |d| (i, (i + d) % n, if i == 0 && d == 0 { a } else { 1. }))
            });
            Problem::minimize(
                vec![1.; n],
                Csr::from_triplets(n, n, entries).unwrap(),
                Bounds::at_most(vec![1.; n]).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap()
        };
        let p = build(1.);
        let scaled = Simplex::automatic(&p, 1024).unwrap();
        assert_eq!(&scaled.matrix.scale[..n], &[1.; 256]);
        assert_eq!(&scaled.matrix.scale[n..], &[8.; 256]);
        assert_eq!(
            Simplex::automatic(&p, 1023).unwrap().matrix.scale,
            Simplex::new(&p).unwrap().matrix.scale
        );
        let concentrated = build(100.);
        assert_eq!(
            Simplex::automatic(&concentrated, 1024)
                .unwrap()
                .matrix
                .scale,
            Simplex::new(&concentrated).unwrap().matrix.scale
        );
        let tiny = build(1e-12);
        assert_eq!(
            Simplex::automatic(&tiny, 1024).unwrap().matrix.scale,
            Simplex::new(&tiny).unwrap().matrix.scale
        );
    }

    #[test]
    fn retained_pricing_handles_a_long_zero_cost_stall() {
        // Each pivot moves a single violation to the next row. After
        // two batches of 64 pivots the violation count is unchanged.
        let n = 140;
        let entries = (0..n)
            .map(|j| (j, j, 1.))
            .chain((1..n).map(|j| (j, j - 1, -1.)));

        let mut lower = vec![0.; n];
        lower[0] = 1.;
        let p = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(n, n, entries).unwrap(),
            Bounds::at_least(lower).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap();
        let mut simplex = Simplex::unscaled(&p).unwrap();
        simplex.retain_pricing();
        let solution = simplex.solve(&p, &Settings::default());
        assert_eq!(solution.status, Status::Optimal);
        assert!(solution.iterations >= 128);
        assert!(solution.x[0] >= 1. && solution.x.windows(2).all(|pair| pair[0] <= pair[1]));
    }

    #[test]
    fn retained_pricing_tracks_inverse_row_length_after_primal_exchange() {
        let p = Problem::maximize(
            vec![1.],
            Csr::from_triplets(1, 1, [(0, 0, 2.)]).unwrap(),
            Bounds::at_most(vec![5.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        let mut simplex = Simplex::unscaled(&p).unwrap();
        simplex.retain_pricing();
        let solution = simplex.solve(&p, &Settings::default());
        assert_eq!(solution.status, Status::Optimal);
        assert_eq!(solution.x, [2.5]);
        assert_eq!(simplex.weights, [0.25]);
    }

    #[test]
    fn interrupted_reoptimization_matches_fresh_scratch_and_scalar_pricing() {
        // Gaps on either side of dense spans exercise all three parts of
        // a price update. Use enough columns to enable indexed pricing too.
        let n = 130;
        let matrix = Csr::from_triplets(
            4,
            n,
            (0..4).flat_map(|i| {
                (0..n)
                    .filter(move |&j| j != i + 1 && j != n - 2 - i)
                    .map(move |j| (i, j, 1. + ((j * 7 + i * 5) % 17) as f64))
            }),
        )
        .unwrap();

        let mut p = Problem::maximize(
            vec![1.; n],
            matrix,
            Bounds::at_most(vec![400.; 4]).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap();
        let mut reused = Simplex::unscaled(&p).unwrap();
        let mut fresh = Simplex::unscaled(&p).unwrap();
        Arc::get_mut(&mut fresh.matrix).unwrap().pricing_rows = PricingRows::Sparse(vec![]);

        for (k, limit) in [1, 0, 1000, 2, 1000].into_iter().enumerate() {
            p.set_objective((0..n).map(|j| 1. + ((j + 3 * k) % 19) as f64).collect())
                .unwrap();
            p.set_row_bounds(Bounds::at_most(vec![400. - 50. * k as f64; 4]).unwrap())
                .unwrap();
            let mut hi = vec![1.; n];
            hi[k..k + 9].fill(0.);
            p.set_var_bounds(Bounds::new(vec![0.; n], hi).unwrap())
                .unwrap();
            let settings = Settings {
                iteration_limit: limit,
                ..Settings::default()
            };

            fresh.work = Workspace::default();
            let a = reused.solve(&p, &settings);
            let b = fresh.solve(&p, &settings);
            assert_eq!(
                a.status,
                if limit == 1000 {
                    Status::Optimal
                } else {
                    Status::IterationLimit
                }
            );
            assert_eq!(
                (a.status, a.iterations, a.x, a.y),
                (b.status, b.iterations, b.x, b.y)
            );
            assert_eq!(reused.status, fresh.status);
            assert_eq!(reused.basic, fresh.basic);
        }
    }

    #[test]
    fn extending_a_live_basis_restores_upper_variables_and_appended_activities() {
        let p = Problem::maximize(
            vec![2., 1.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![1.5]).unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();

        let child = p
            .with_linear_rows(
                Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.)]).unwrap(),
                Bounds::at_most(vec![1.5, 0.25]).unwrap(),
            )
            .unwrap();

        let settings = Settings::default();
        let mut parent = Simplex::new(&p).unwrap();
        let mut probe = Simplex::new(&child).unwrap();
        assert_eq!(parent.solve(&p, &settings).x, [1., 0.5]);
        assert_eq!(probe.solve(&child, &settings).x, [0.25, 1.]);
        assert_eq!(probe.basis().1[1], Upper);
        probe.extend_basis(&child, &parent);
        assert_eq!(probe.basis().0, &[Upper, Basic]);
        assert_eq!(probe.basis().1, &[Upper, Basic]);
        assert_eq!(probe.solve(&child, &settings).x, [0.25, 1.]);
    }

    #[test]
    fn packed_bases_round_trip_across_word_boundaries() {
        for width in 0..=3 * PackedBasis::PER_WORD {
            let input: Vec<_> = (0..width)
                .map(|k| [Lower, Upper, Basic, Free][k % 4])
                .collect();

            let expected: Vec<_> = (2..width).step_by(4).collect();
            let mut packed = PackedBasis::pack(&input);
            // Bits outside the LP width must not affect the basic count.
            let used = width % PackedBasis::PER_WORD;

            if used != 0 {
                *packed.0.last_mut().unwrap() |= u64::MAX << (2 * used);
            }

            let mut status = vec![Free; width];

            let mut basic = vec![usize::MAX; expected.len()];
            assert!(packed.unpack(&mut status, &mut basic));
            assert_eq!(status, input);
            assert_eq!(basic, expected);
        }
    }

    #[test]
    fn mismatched_packed_bases_leave_both_arrays_untouched() {
        let mut status = [Basic, Lower, Free];
        let mut basic = [0];

        for packed in [
            PackedBasis::pack(&[]),
            PackedBasis::pack(&[Upper; 3]),
            PackedBasis::pack(&[Basic, Basic, Lower]),
            PackedBasis::pack(&[Basic; 33]),
        ] {
            assert!(!packed.unpack(&mut status, &mut basic));
            assert_eq!(status, [Basic, Lower, Free]);
            assert_eq!(basic, [0]);
        }
    }

    #[test]
    fn a_packed_parent_basis_reoptimizes_a_branch_in_fewer_iterations() {
        // A three-row knapsack relaxation over 20 columns in [0, 1].
        let n = 20;
        let costs = (0..n).map(|j| 10. + (7 * j % 13) as f64).collect();
        let weights: Vec<_> = (0..3 * n)
            .map(|k| {
                let (i, j) = (k / n, k % n);
                (i, j, 5. + ((3 * i + 11 * j) % 17) as f64)
            })
            .collect();

        let capacity = (0..3)
            .map(|i| {
                let total: f64 = weights.iter().filter(|w| w.0 == i).map(|w| w.2).sum();
                (total / 2.).floor()
            })
            .collect();

        let p = Problem::maximize(
            costs,
            Csr::from_triplets(3, n, weights).unwrap(),
            Bounds::at_most(capacity).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap();

        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert_eq!(root.status, Status::Optimal);
        let j = (0..n)
            .find(|&j| root.x[j].fract() != 0.)
            .expect("a fractional column");

        let Backend::Simplex(simplex) = &solver.backend else {
            unreachable!("constructed with simplex")
        };
        let parent = simplex.pack_basis();
        assert_eq!(parent.bytes(), simplex.packed_bytes());

        // The down branch on j, and a node that drops every item the root takes.
        let boxed = |fixed: &dyn Fn(usize) -> bool| {
            let hi = (0..n).map(|k| if fixed(k) { 0. } else { 1. }).collect();
            Bounds::new(vec![0.; n], hi).unwrap()
        };
        let child = boxed(&|k| k == j);
        let distant = boxed(&|k| k != j && root.x[k] > 0.5);

        let mut fresh = Solver::new_simplex(&p, Settings::default()).unwrap();
        fresh.set_var_bounds(child.clone()).unwrap();
        let cold = fresh.solve();

        solver.set_var_bounds(distant.clone()).unwrap();
        assert_eq!(solver.solve().status, Status::Optimal);
        solver.set_var_bounds(child.clone()).unwrap();
        let far = solver.solve();

        solver.set_var_bounds(distant).unwrap();
        assert_eq!(solver.solve().status, Status::Optimal);
        let Backend::Simplex(simplex) = &mut solver.backend else {
            unreachable!("constructed with simplex")
        };
        simplex.restore_packed(&solver.problem, &parent);
        solver.set_var_bounds(child).unwrap();
        let near = solver.solve();

        assert_eq!(near.status, Status::Optimal);

        for other in [&cold, &far] {
            assert_eq!(other.status, Status::Optimal);
            assert!((near.objective - other.objective).abs() <= 1e-9 * near.objective.abs());
        }
        assert!(
            near.iterations < cold.iterations.min(far.iterations),
            "restored {}, cold {}, distant {}",
            near.iterations,
            cold.iterations,
            far.iterations
        );
    }
}
