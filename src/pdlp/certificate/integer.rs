//! Fraction-free recovery for sparse LP bases. Simplex
//! proposes the active rows. Replay uses only the original model and
//! the three integers or integer vectors defining a feasible half-line.

mod projection;

pub(in crate::pdlp) use projection::projected_anchor;

use std::collections::BTreeMap;

use super::super::{Instant, simplex::Simplex};
use super::balance::Sum;
use super::{Bounds, Certificate, Problem};
use crate::scalar::products::product_sum_sign;
use crate::{BasisStatus, Settings, Status};

// Bound the quadratic pivot scans, fill and arithmetic separately.
// A 256 by 256 dense basis fits both coefficient budgets.
const MAX_ORDER: usize = 4096;
const MAX_TERMS: usize = 256 * 256;
const MAX_UPDATES: usize = MAX_TERMS * 256;

// Multiplying all entries by the same power of two preserves an equation
// or a ray. Use a separate scale per row to keep elimination in range.
fn scale(mut values: impl Iterator<Item = f64>) -> Option<i32> {
    values.try_fold(0, |shift, x| Some(shift.max(-Sum::from_float(x)?.exponent)))
}

fn integer(x: f64, scale: i32) -> Option<i128> {
    let term = Sum::from_float(x)?;
    let shift = term.exponent + scale;

    if !(0..127).contains(&shift) {
        return None;
    }
    term.value.checked_mul(1_i128 << shift)
}

// Split each integer into at most four exactly representable binary64
// terms. The product accumulator handles cancellation before comparing
// signs, even when individual products exceed the range of i128 or f64.
fn product(coefficient: f64, value: i128) -> impl Iterator<Item = [f64; 2]> + Clone {
    let mut magnitude = value.unsigned_abs();
    let mut scale = if value < 0 { -1. } else { 1. };

    core::iter::from_fn(move || {
        if magnitude == 0 {
            return None;
        }
        let digit = f64::from(magnitude as u32) * scale;
        magnitude >>= 32;
        scale *= f64::from(u32::MAX) + 1.;

        Some([coefficient, digit])
    })
}

fn within(
    bounds: &Bounds,
    i: usize,
    terms: impl Iterator<Item = [f64; 2]> + Clone,
    q: i128,
) -> bool {
    let (lo, hi) = (bounds.lower()[i], bounds.upper()[i]);
    let compare = |side: f64| product_sum_sign(terms.clone().chain(product(-side, q)));

    if lo == hi {
        return compare(lo).is_eq();
    }
    (lo.is_infinite() || !compare(lo).is_lt()) && (hi.is_infinite() || !compare(hi).is_gt())
}

// q = 0 replaces every finite endpoint with zero for recession.
fn contains(p: &Problem, x: &[i128], q: i128) -> bool {
    if x.len() != p.num_vars() {
        return false;
    }
    for (j, &v) in x.iter().enumerate() {
        if !within(p.var_bounds(), j, product(1., v), q) {
            return false;
        }
    }

    (0..p.num_rows()).all(|i| {
        let (cols, a) = p.constraints().row(i);
        let terms = cols
            .iter()
            .zip(a)
            .flat_map(|(&j, &v)| product(v, x[j as usize]));
        within(p.row_bounds(), i, terms, q)
    })
}

pub(super) fn verifies(p: &Problem, x: &[i128], q: i128, d: &[i128]) -> Option<()> {
    if q <= 0 || !contains(p, x, q) || !contains(p, d, 0) {
        return None;
    }

    let slope = product_sum_sign(
        p.objective()
            .iter()
            .zip(d)
            .flat_map(|(&c, &v)| product(c, v)),
    );
    (if p.sense().sign() > 0. {
        slope.is_lt()
    } else {
        slope.is_gt()
    })
    .then_some(())
}

fn gcd(a: i128, b: i128) -> i128 {
    let (mut x, mut y) = (a.unsigned_abs(), b.unsigned_abs());

    while y != 0 {
        (x, y) = (y, x % y);
    }
    // A factor of 2^127 can only occur at i128::MIN. Skipping
    // reduction there is safe, subsequent operations remain checked.
    i128::try_from(x).unwrap_or(1)
}

#[derive(Clone, Default)]
struct Equation {
    terms: BTreeMap<usize, i128>,
    rhs: i128,
}

impl Equation {
    // Replace self by a * self - b * pivot, then remove common factors.
    fn subtract(&mut self, pivot: &Self, a: i128, b: i128) -> Option<()> {
        self.rhs = self
            .rhs
            .checked_mul(a)?
            .checked_sub(pivot.rhs.checked_mul(b)?)?;

        for value in self.terms.values_mut() {
            *value = value.checked_mul(a)?;
        }

        for (&j, &u) in &pivot.terms {
            let value = self.terms.entry(j).or_default();
            *value = value.checked_sub(u.checked_mul(b)?)?;
        }

        self.terms.retain(|_, v| *v != 0);

        let g = self.terms.values().copied().fold(self.rhs, gcd);

        if g > 1 {
            self.rhs /= g;

            for v in self.terms.values_mut() {
                *v /= g;
            }
        }
        Some(())
    }
}

// Solve the augmented system with integer row operations. Grow the
// common denominator only when a pivot requires another factor.
fn eliminate(mut rows: Vec<Equation>, expired: impl Fn() -> bool) -> Option<(Vec<i128>, i128)> {
    let n = rows.len();
    let mut order = Vec::with_capacity(n);
    let mut space = MAX_TERMS.checked_sub(rows.iter().map(|row| row.terms.len()).sum())?;
    let mut work = MAX_UPDATES;

    for i in 0..n {
        if expired() {
            return None;
        }

        let pivot = (i..n).min_by_key(|&k| rows[k].terms.len())?;
        rows.swap(i, pivot);
        let (done, todo) = rows.split_at_mut(i + 1);
        let row = &done[i];
        let (&j, &p) = row.terms.iter().min_by_key(|(_, a)| a.unsigned_abs())?;
        order.push((j, p));

        for other in todo {
            let Some(&v) = other.terms.get(&j) else {
                continue;
            };
            let g = gcd(p, v);
            let before = other.terms.len();
            work = work.checked_sub(before + row.terms.len())?;
            other.subtract(row, p / g, v / g)?;
            space = (space + before).checked_sub(other.terms.len())?;
        }
    }

    let mut point = vec![0i128; n];
    let mut scale = 1i128;

    for (row, (j, pivot)) in rows.iter().zip(order).rev() {
        let mut rhs = row.rhs.checked_mul(scale)?;

        for (&k, &a) in &row.terms {
            rhs = rhs.checked_sub(a.checked_mul(point[k])?)?;
        }
        let g = gcd(rhs, pivot);
        let factor = (pivot / g).checked_abs()?;

        if factor > 1 {
            scale = scale.checked_mul(factor)?;

            for v in &mut point {
                *v = v.checked_mul(factor)?;
            }
        }

        point[j] = (rhs / g).checked_mul(pivot.signum())?;
    }

    Some((point, scale))
}

fn endpoint(b: &Bounds, i: usize, s: BasisStatus) -> Option<f64> {
    match s {
        BasisStatus::Lower => Some(b.lower()[i]),
        BasisStatus::Upper => Some(b.upper()[i]),
        BasisStatus::Free => Some(0.),
        BasisStatus::Basic => None,
    }
}

// Basic row activities need no equation. Only structural basic columns
// and the same number of nonbasic row activities enter the exact solve.
fn vertex(
    p: &Problem,
    budget: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<(Vec<i128>, i128)> {
    if *used >= budget.iteration_limit || budget.expired(start) {
        return None;
    }

    let mut simplex = Simplex::new(p).ok()?;
    let result = simplex.solve_after(p, budget, start, *used);
    *used = result.iterations;

    if result.status != Status::Optimal || budget.expired(start) {
        return None;
    }

    reconstruct(p, &simplex, || budget.expired(start))
}

fn reconstruct(
    p: &Problem,
    simplex: &Simplex,
    expired: impl Fn() -> bool,
) -> Option<(Vec<i128>, i128)> {
    let (cols, rows) = simplex.basis();
    let n = cols.iter().filter(|&&s| s == BasisStatus::Basic).count();

    if n > MAX_ORDER {
        return None;
    }

    let mut map = vec![None; cols.len()];

    let fixed = scale(
        cols.iter()
            .enumerate()
            .filter_map(|(j, &s)| endpoint(p.var_bounds(), j, s)),
    )?;
    let denominator = integer(1., fixed)?;

    let mut x = vec![0; cols.len()];
    let mut k = 0;

    for (j, &s) in cols.iter().enumerate() {
        if s == BasisStatus::Basic {
            map[j] = Some(k);
            k += 1;
        } else {
            x[j] = integer(endpoint(p.var_bounds(), j, s)?, fixed)?;
        }
    }

    let mut system = Vec::with_capacity(n);
    let mut space = MAX_TERMS;

    for (i, &s) in rows.iter().enumerate() {
        if i % 256 == 0 && expired() {
            return None;
        }

        if s == BasisStatus::Basic {
            continue;
        }

        let rhs = endpoint(p.row_bounds(), i, s)?;
        let (js, a) = p.constraints().row(i);
        let bits = scale(a.iter().copied().chain([rhs]))?;

        let mut row = Equation {
            terms: BTreeMap::new(),
            rhs: integer(rhs, bits)?.checked_mul(denominator)?,
        };

        for (&j, &v) in js.iter().zip(a) {
            let j = j as usize;
            let value = integer(v, bits)?;

            if let Some(t) = map[j] {
                if value != 0 {
                    space = space.checked_sub(1)?;
                    row.terms.insert(t, value);
                }
            } else {
                row.rhs = row.rhs.checked_sub(value.checked_mul(x[j])?)?;
            }
        }
        system.push(row);
    }

    if system.len() != n {
        return None;
    }
    let (z, q) = eliminate(system, expired)?;

    for (v, t) in x.iter_mut().zip(map) {
        *v = if let Some(t) = t {
            z[t]
        } else {
            v.checked_mul(q)?
        };
    }

    Some((x, q.checked_mul(denominator)?))
}

pub(in crate::pdlp) fn recover(
    p: &Problem,
    mut cone: Problem,
    active: &[usize],
    budget: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Certificate> {
    if budget.expired(start) {
        return None;
    }

    // Fix one rewarding coordinate to unit magnitude. Homogeneity
    // permits this normalization on any ray using that coordinate.
    let mut lo = cone.var_bounds().lower().to_vec();
    let mut hi = cone.var_bounds().upper().to_vec();
    let mut rewarding = cone
        .objective()
        .iter()
        .enumerate()
        .filter(|&(j, &v)| (v < 0. && hi[j] > 0.) || (v > 0. && lo[j] < 0.));
    let (j, &cost) = rewarding.next()?;

    // With only one rewarding variable, fixing it bounds the objective.
    // Keep the remaining costs to choose an improving completion. With
    // other improving variables this slice could still be unbounded.
    if rewarding.next().is_some() {
        cone.set_objective(vec![0.; active.len()]).ok()?;
    }

    lo[j] = -cost.signum();
    hi[j] = lo[j];
    cone.set_var_bounds(Bounds::new(lo, hi).ok()?).ok()?;
    let (ray, _) = vertex(&cone, budget, start, used)?;

    let mut direction = vec![0; p.num_vars()];

    for (&j, d) in active.iter().zip(ray) {
        direction[j] = d;
    }

    let mut phase = p.clone();
    phase.set_objective(vec![0.; p.num_vars()]).ok()?;
    let (numerators, denominator) = vertex(&phase, budget, start, used)?;
    let proof = Certificate::RationalUnbounded {
        numerators,
        denominator,
        direction,
    };
    (proof.verify(p) && !budget.expired(start)).then_some(proof)
}

pub(in crate::pdlp) fn anchor(
    p: &Problem,
    simplex: &Simplex,
    ray: &[f64],
    expired: impl Fn() -> bool,
) -> Option<Certificate> {
    if expired() {
        return None;
    }
    let (numerators, denominator) = reconstruct(p, simplex, &expired)?;
    with_direction(p, numerators, denominator, ray, expired)
}

// A correction in grid units may be fractional. Recover its small
// common denominator and let exact original-coordinate replay decide.
pub(in crate::pdlp) fn on_grid(
    p: &Problem,
    point: &[f64],
    grid: f64,
    ray: &[f64],
    expired: impl Fn() -> bool,
) -> Option<Certificate> {
    let mut q = grid;

    for (j, &v) in point.iter().enumerate() {
        if j % 256 == 0 && expired() {
            return None;
        }

        q *= super::denominator(v * q, 1e-8, (1u64 << 32) as f64 / q)?;
    }

    let numerators = point
        .iter()
        .map(|&v| integer((v * q).round(), 0))
        .collect::<Option<_>>()?;
    with_direction(p, numerators, integer(q, 0)?, ray, expired)
}

fn with_direction(
    p: &Problem,
    numerators: Vec<i128>,
    denominator: i128,
    ray: &[f64],
    expired: impl Fn() -> bool,
) -> Option<Certificate> {
    let bits = scale(ray.iter().copied())?;
    let direction = ray
        .iter()
        .map(|&d| integer(d, bits))
        .collect::<Option<_>>()?;

    let proof = Certificate::RationalUnbounded {
        numerators,
        denominator,
        direction,
    };
    (proof.verify(p) && !expired()).then_some(proof)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Csr, Solver};

    #[test]
    fn solve_and_replay_a_non_dyadic_start() {
        // 3x=1, y free, minimize -y.
        let p = Problem::minimize(
            vec![0., -1.],
            Csr::from_triplets(1, 2, [(0, 0, 3.)]).unwrap(),
            Bounds::equal_to(vec![1.]).unwrap(),
            Bounds::new(vec![0., 0.], vec![1., f64::INFINITY]).unwrap(),
        )
        .unwrap();
        let solution = Solver::new_hsd(&p, Settings::default()).unwrap().solve();
        let proof = solution.certificate.unwrap();
        assert!(proof.verify(&p));
        assert!(matches!(
            proof,
            Certificate::RationalUnbounded { denominator: 3, .. }
        ));

        let witness = |x, q, d| Certificate::RationalUnbounded {
            numerators: vec![x, 0],
            denominator: q,
            direction: vec![0, d],
        };
        assert!(witness(1, 3, 1).verify(&p));

        for altered in [
            witness(1, 0, 1),
            witness(2, 3, 1),
            witness(1, 3, -1),
            witness(1, 3, 0),
            witness(i128::MAX, i128::MAX, 1),
        ] {
            assert!(!altered.verify(&p));
        }
    }

    #[test]
    fn sparse_chain_recovers_an_exact_shared_third() {
        // The chain forces all 300 basic columns to 1/3.
        // The final independent coordinate can increase without bound.
        let mut cost = vec![0.; 301];
        cost[300] = -1.;
        let mut upper = vec![1.; 301];
        upper[300] = f64::INFINITY;
        let mut rhs = vec![0.; 300];
        rhs[0] = 1.;
        let entries = [(0, 0, 3.)]
            .into_iter()
            .chain((1..300).flat_map(|i| [(i, i, 1.), (i, i - 1, -1.)]));

        let mut p = Problem::minimize(
            cost,
            Csr::from_triplets(300, 301, entries).unwrap(),
            Bounds::equal_to(rhs.clone()).unwrap(),
            Bounds::new(vec![0.; 301], upper).unwrap(),
        )
        .unwrap();
        let solution = Solver::new_hsd(&p, Settings::default()).unwrap().solve();
        assert_eq!(solution.status, Status::Unbounded);
        let proof = solution.certificate.unwrap();
        assert!(proof.verify(&p));
        rhs[299] = f64::EPSILON;
        p.set_row_bounds(Bounds::equal_to(rhs).unwrap()).unwrap();
        assert!(!proof.verify(&p));
    }

    #[test]
    fn normalized_ray_accounts_for_the_cost_of_balancing_columns() {
        // Only z can improve the objective on its own. At z = -1,
        // x = 1/3 costs too much, while y = 1/3 gives a negative slope.
        let mut p = Problem::minimize(
            vec![9., 1., 1.],
            Csr::from_triplets(1, 3, [(0, 0, 3.), (0, 1, 3.), (0, 2, 1.)]).unwrap(),
            Bounds::equal_to(vec![1.]).unwrap(),
            Bounds::new(
                vec![0., 0., f64::NEG_INFINITY],
                vec![f64::INFINITY, f64::INFINITY, 0.],
            )
            .unwrap(),
        )
        .unwrap();
        let mut cone = p.clone();
        cone.set_row_bounds(Bounds::equal_to(vec![0.]).unwrap())
            .unwrap();
        let settings = Settings::default();
        let mut used = 0;
        let proof = recover(&p, cone, &[0, 1, 2], &settings, Instant::now(), &mut used).unwrap();
        assert!(proof.verify(&p));
        assert!(used > 0 && used <= settings.iteration_limit);
        p.set_objective(vec![9., 3., 1.]).unwrap();
        assert!(!proof.verify(&p));
    }

    #[test]
    fn fractional_equations_fixed_columns_and_rays_have_distinct_scales() {
        // 1.5x + 0.5y = 0.75 with y = 0.25 forces x = 5/12.
        let p = Problem::minimize(
            vec![0., 0., -0.5],
            Csr::from_triplets(1, 3, [(0, 0, 1.5), (0, 1, 0.5)]).unwrap(),
            Bounds::equal_to(vec![0.75]).unwrap(),
            Bounds::new(vec![0., 0.25, 0.], vec![1., 0.25, f64::INFINITY]).unwrap(),
        )
        .unwrap();
        let mut phase = p.clone();
        phase.set_objective(vec![0.; 3]).unwrap();
        let mut simplex = Simplex::new(&phase).unwrap();
        let result = simplex.solve_after(&phase, &Settings::default(), Instant::now(), 0);
        assert_eq!(result.status, Status::Optimal);

        let proof = anchor(&p, &simplex, &[0., 0., 0.125], || false).unwrap();
        assert!(proof.verify(&p));
        let Certificate::RationalUnbounded {
            numerators,
            denominator,
            direction,
        } = proof
        else {
            panic!("expected an exact half-line");
        };
        assert_eq!(12 * numerators[0], 5 * denominator);
        assert_eq!(4 * numerators[1], denominator);
        assert_eq!(direction, [0, 0, 1]);
        assert!(anchor(&p, &simplex, &[0., 0., 0.125], || true).is_none());
    }

    #[test]
    fn replay_uses_the_represented_coefficients_and_fractional_bounds() {
        let p = Problem::minimize(
            vec![0., -0.5],
            Csr::from_triplets(1, 2, [(0, 0, 0.1)]).unwrap(),
            Bounds::equal_to(vec![0.05]).unwrap(),
            Bounds::new(vec![0.5, 0.], vec![0.5, f64::INFINITY]).unwrap(),
        )
        .unwrap();

        let unit = 1_i128 << 110;
        assert!(verifies(&p, &[unit, 0], 2 * unit, &[0, 1]).is_some());
        assert!(verifies(&p, &[unit - 1, 0], 2 * unit, &[0, 1]).is_none());
        assert!(verifies(&p, &[unit, 0], 2 * unit, &[1, 1]).is_none());

        let rounded = Problem::minimize(
            vec![0., -1.],
            Csr::from_triplets(1, 2, [(0, 0, 0.1)]).unwrap(),
            Bounds::equal_to(vec![0.3]).unwrap(),
            Bounds::free(2),
        )
        .unwrap();
        assert!(verifies(&rounded, &[3, 0], 1, &[0, 1]).is_none());
    }

    #[test]
    fn rational_witnesses_use_the_full_signed_range() {
        let free = Problem::minimize(
            vec![1., 1.],
            Csr::from_triplets(0, 2, []).unwrap(),
            Bounds::free(0),
            Bounds::free(2),
        )
        .unwrap();
        assert!(verifies(&free, &[0, 0], 1, &[i128::MIN, 1]).is_some());
        assert!(verifies(&free, &[0, 0], 1, &[i128::MAX, i128::MIN]).is_some());
        assert!(verifies(&free, &[0, 0], 1, &[i128::MAX, 1]).is_none());

        let positive = Problem::minimize(
            vec![-1.],
            Csr::from_triplets(0, 1, []).unwrap(),
            Bounds::free(0),
            Bounds::at_least(vec![-1.]).unwrap(),
        )
        .unwrap();
        assert!(verifies(&positive, &[i128::MAX], 1, &[1]).is_some());
        assert!(verifies(&positive, &[i128::MIN], i128::MAX, &[1]).is_none());
    }

    #[test]
    fn rational_rows_detect_a_one_bit_change_across_widely_spaced_exponents() {
        let tiny = f64::from_bits(1);
        let p = Problem::minimize(
            vec![0., 0., -tiny],
            Csr::from_triplets(1, 3, [(0, 0, f64::MAX), (0, 1, -f64::MAX), (0, 2, tiny)]).unwrap(),
            Bounds::at_least(vec![tiny]).unwrap(),
            Bounds::free(3),
        )
        .unwrap();

        let q = i128::MAX;
        let x = [q, q, q];
        assert!(verifies(&p, &x, q, &[q, q, 1]).is_some());
        assert!(verifies(&p, &[q, q, q - 1], q, &[q, q, 1]).is_none());
        assert!(verifies(&p, &x, q, &[q - 1, q, 1]).is_none());
    }

    #[test]
    fn integer_replay_rejects_bad_rows_and_overflow() {
        let p = Problem::minimize(
            vec![-1., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, -1.)]).unwrap(),
            Bounds::equal_to(vec![0.]).unwrap(),
            Bounds::free(2),
        )
        .unwrap();
        assert!(verifies(&p, &[0, 0], 1, &[1, 2]).is_some());
        assert!(verifies(&p, &[0, 0], 1, &[1, 3]).is_none());
        assert!(verifies(&p, &[0], 1, &[1, 2]).is_none());
        assert!(verifies(&p, &[0, 0], 1, &[i128::MAX, 2]).is_none());
        assert!(integer(0.5, 0).is_none());
        assert_eq!(integer(0.5, 1), Some(1));
        assert!(integer(f64::INFINITY, 0).is_none());
        assert!(integer(1., 127).is_none());
        assert!(integer(3., 126).is_none());
    }

    #[test]
    fn elimination_preserves_divisors_and_rejects_unsafe_operations() {
        let row = |a, b, rhs| Equation {
            terms: BTreeMap::from([(0, a), (1, b)]),
            rhs,
        };

        let a = vec![row(3, 1, 1), row(1, -2, 0)];
        let (x, q) = eliminate(a.clone(), || false).unwrap();
        assert_eq!(3 * x[0] + x[1], q);
        assert_eq!(x[0], 2 * x[1]);
        assert!(eliminate(a, || true).is_none());
        assert!(eliminate(vec![Equation::default()], || false).is_none());
        assert!(eliminate(vec![row(2, i128::MAX, 1), row(3, 1, 2)], || false).is_none());
    }
}
