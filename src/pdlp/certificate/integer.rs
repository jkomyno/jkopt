//! Fraction-free recovery for small LP bases. Simplex
//! proposes the active rows. Replay uses only the original model and
//! the three integers or integer vectors defining a feasible half-line.

use super::super::{Instant, simplex::Simplex};
use super::balance::Sum;
use super::{Bounds, Certificate, Problem};
use crate::scalar::products::product_sum_sign;
use crate::{BasisStatus, Settings, Status};

const MAX_ORDER: usize = 256;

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

// Solve the augmented system with integer row operations. Grow the
// common denominator only when a pivot requires another factor.
fn eliminate(mut rows: Vec<Vec<i128>>, expired: impl Fn() -> bool) -> Option<(Vec<i128>, i128)> {
    let n = rows.len();
    let mut order = Vec::with_capacity(n);

    let mut used = vec![false; n];

    for i in 0..n {
        if expired() {
            return None;
        }

        let pivot = (i..n).min_by_key(|&k| rows[k][..n].iter().filter(|&&a| a != 0).count())?;
        rows.swap(i, pivot);
        let (done, todo) = rows.split_at_mut(i + 1);
        let row = &done[i];
        let j = (0..n)
            .filter(|&j| !used[j] && row[j] != 0)
            .min_by_key(|&j| row[j].unsigned_abs())?;
        used[j] = true;
        order.push(j);

        for other in todo {
            if other[j] == 0 {
                continue;
            }
            let g = gcd(row[j], other[j]);
            let (a, b) = (row[j] / g, other[j] / g);

            for (v, &u) in other.iter_mut().zip(row) {
                *v = v.checked_mul(a)?.checked_sub(u.checked_mul(b)?)?;
            }

            if let Some(g) = other.iter().copied().reduce(gcd)
                && g > 1
            {
                for v in other {
                    *v /= g;
                }
            }
        }
    }

    let mut point = vec![0i128; n];
    let mut scale = 1i128;

    for (row, j) in rows.iter().zip(order).rev() {
        let mut rhs = row[n].checked_mul(scale)?;

        for (&a, &v) in row.iter().zip(&point) {
            rhs = rhs.checked_sub(a.checked_mul(v)?)?;
        }
        let g = gcd(rhs, row[j]);
        let factor = (row[j] / g).checked_abs()?;

        if factor > 1 {
            scale = scale.checked_mul(factor)?;

            for v in &mut point {
                *v = v.checked_mul(factor)?;
            }
        }

        point[j] = (rhs / g).checked_mul(row[j].signum())?;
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
// and the same number of nonbasic row activities enter the dense solve.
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

    for (i, &s) in rows.iter().enumerate() {
        if s == BasisStatus::Basic {
            continue;
        }

        let rhs = endpoint(p.row_bounds(), i, s)?;
        let (js, a) = p.constraints().row(i);
        let bits = scale(a.iter().copied().chain([rhs]))?;

        let mut row = vec![0; n + 1];
        row[n] = integer(rhs, bits)?.checked_mul(denominator)?;

        for (&j, &v) in js.iter().zip(a) {
            let j = j as usize;
            let value = integer(v, bits)?;

            if let Some(t) = map[j] {
                row[t] = value;
            } else {
                row[n] = row[n].checked_sub(value.checked_mul(x[j])?)?;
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
        let a = vec![vec![3, 1, 1], vec![1, -2, 0]];
        let (x, q) = eliminate(a.clone(), || false).unwrap();
        assert_eq!(3 * x[0] + x[1], q);
        assert_eq!(x[0], 2 * x[1]);
        assert!(eliminate(a, || true).is_none());
        assert!(eliminate(vec![vec![0, 1]], || false).is_none());
        assert!(eliminate(vec![vec![2, i128::MAX, 1], vec![3, 1, 2]], || false).is_none());
    }
}
