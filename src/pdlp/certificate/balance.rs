//! Checked dyadic arithmetic for box rows, quadratic directions and
//! Farkas checks. A one-ulp imbalance can be smaller than the relative
//! margin used in floating-point separation.

use super::{Certificate, Problem};

/// value × 2^exponent. Exponents come from at most three binary64
/// factors, so only the signed significand needs checked arithmetic.
#[derive(Clone, Copy, Default)]
pub(super) struct Sum {
    pub(super) value: i128,
    pub(super) exponent: i32,
}

impl Sum {
    pub(super) fn from_float(x: f64) -> Option<Self> {
        if !x.is_finite() {
            return None;
        }
        let bits = x.to_bits();
        let exp = (bits >> 52) as i32 & 2047;
        let hidden = u64::from(exp != 0) << 52;
        let m = hidden | (bits & ((1 << 52) - 1));

        if m == 0 {
            return Some(Self::default());
        }
        let shift = m.trailing_zeros();
        let value = i128::from(m >> shift);
        Some(Self {
            value: if x < 0. { -value } else { value },
            exponent: exp.max(1) - 1075 + shift as i32,
        })
    }

    fn times(self, x: f64) -> Option<Self> {
        let factor = Self::from_float(x)?;
        Some(Self {
            value: self.value.checked_mul(factor.value)?,
            exponent: self.exponent + factor.exponent,
        })
    }

    pub(super) fn add(&mut self, term: Self) -> Option<()> {
        if term.value == 0 {
            return Some(());
        }

        if self.value == 0 {
            *self = term;
            return Some(());
        }
        let unit = self.exponent.min(term.exponent);
        let align = |v: Self| {
            let shift = v.exponent - unit;

            if shift >= 127 {
                return None;
            }
            v.value.checked_mul(1i128 << shift)
        };
        self.value = align(*self)?.checked_add(align(term)?)?;
        self.exponent = unit;
        Some(())
    }
}

fn exact_row(matrix: &crate::sparse::Csr<f64>, row: usize, x: &[f64]) -> Option<Sum> {
    let (cols, values) = matrix.row(row);
    let mut dot = Sum::default();

    for (&j, &a) in cols.iter().zip(values) {
        dot.add(Sum::from_float(a)?.times(x[j as usize])?)?;
    }

    Some(dot)
}

/// Checks a box row when interval arithmetic cannot establish feasibility.
/// A recession direction replaces each finite endpoint by zero.
pub(in crate::pdlp) fn row_inside(p: &Problem, row: usize, x: &[f64], homogeneous: bool) -> bool {
    if row >= p.num_rows() || x.len() != p.num_vars() {
        return false;
    }

    let Some(dot) = exact_row(p.constraints(), row, x) else {
        return false;
    };

    let residual = |endpoint: f64| {
        let mut difference = dot;

        if !homogeneous {
            difference.add(Sum::from_float(-endpoint)?)?;
        }

        Some(difference.value)
    };

    let bounds = p.row_bounds();
    let (lo, hi) = (bounds.lower()[row], bounds.upper()[row]);

    (lo.is_infinite() || residual(lo).is_some_and(|v| v >= 0))
        && (hi.is_infinite() || residual(hi).is_some_and(|v| v <= 0))
}

// A positive ray curvature, however small, eventually dominates any
// linear gain. Check Qd = 0 on the represented coefficients exactly.
pub(super) fn null_direction(q: &crate::sparse::Csr<f64>, d: &[f64]) -> bool {
    (0..q.nrows()).all(|i| exact_row(q, i, d).is_some_and(|sum| sum.value == 0))
}

pub(in crate::pdlp) fn verifies(p: &Problem, y: &[f64]) -> bool {
    y.len() == p.num_rows()
        && small_gap(p, y).unwrap_or_else(|| super::price::strict_separation(p, y))
}

// Most sums fit in a signed word. Only arithmetic overflow needs
// the wider accumulator. Open endpoints disqualify the ray directly.
fn small_gap(p: &Problem, y: &[f64]) -> Option<bool> {
    let b = p.row_bounds();
    let mut gap = Sum::default();

    let mut columns = vec![Sum::default(); p.num_vars()];

    for (i, &w) in y.iter().enumerate() {
        if w == 0. {
            continue;
        }
        let weight = Sum::from_float(w)?;
        let rhs = if w > 0. { b.lower()[i] } else { b.upper()[i] };

        if !rhs.is_finite() {
            return Some(false);
        }
        gap.add(weight.times(rhs)?)?;

        let (js, values) = p.constraints().row(i);

        for (&j, &a) in js.iter().zip(values) {
            columns[j as usize].add(weight.times(a)?)?;
        }
    }

    let vars = p.var_bounds();

    for (j, v) in columns.into_iter().enumerate() {
        if v.value != 0 {
            let end = if v.value > 0 {
                vars.upper()[j]
            } else {
                vars.lower()[j]
            };

            if !end.is_finite() {
                return Some(false);
            }
            gap.add(v.times(-end)?)?;
        }
    }
    Some(gap.value > 0)
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

pub(in crate::pdlp) fn conflict(p: &Problem, expired: impl Fn() -> bool) -> Option<Certificate> {
    let b = p.row_bounds();
    let a = p.constraints();
    let mut rows = Vec::new();

    for i in 0..p.num_rows() {
        if i.is_multiple_of(256) && expired() {
            return None;
        }

        if b.lower()[i] == b.upper()[i] && a.row(i).1.iter().all(|v| v.abs() == 1.) {
            rows.push(i);
        }
    }

    if rows.len() < 2 || rows.len() > i32::MAX as usize || rows.iter().all(|&i| b.lower()[i] == 0.)
    {
        return None;
    }

    let mut owner = vec![usize::MAX; p.num_vars()];

    let mut columns = vec![0i32; p.num_vars()];
    let mut parent: Vec<_> = (0..rows.len()).collect();

    for (k, &i) in rows.iter().enumerate() {
        if k.is_multiple_of(256) && expired() {
            return None;
        }

        let (js, values) = a.row(i);

        for (&j, &v) in js.iter().zip(values) {
            let j = j as usize;
            columns[j] += if v > 0. { 1 } else { -1 };

            if owner[j] == usize::MAX {
                owner[j] = k;
            } else {
                let r = root(&mut parent, owner[j]);
                parent[r] = k;
            }
        }
    }

    // Sum each connected set. A closed component requires a zero
    // total. If just one unit column remains, the total fixes its value.
    let mut totals = vec![Some(Sum::default()); rows.len()];

    let mut outlet = vec![None; rows.len()];

    for (j, &v) in columns.iter().enumerate() {
        if v != 0 {
            let r = root(&mut parent, owner[j]);

            if v != 1 || outlet[r].replace(j).is_some() {
                totals[r] = None;
            }
        }
    }
    for (k, &i) in rows.iter().enumerate() {
        let r = root(&mut parent, k);

        if let Some(sum) = &mut totals[r]
            && sum.add(Sum::from_float(b.lower()[i])?).is_none()
        {
            totals[r] = None;
        }
    }

    let mut fixed = vec![None; p.num_vars()];

    for (r, total) in totals.iter().enumerate() {
        let Some(sum) = total else { continue };

        if let Some(j) = outlet[r] {
            let mut residual = *sum;

            if residual.add(Sum::from_float(-1.)?).is_some() && residual.value == 0 {
                fixed[j] = Some(r);
            }
        } else if sum.value != 0 {
            if expired() {
                return None;
            }

            let mut y = vec![0.; p.num_rows()];

            for (k, &i) in rows.iter().enumerate() {
                if root(&mut parent, k) == r {
                    y[i] = if sum.value > 0 { 1. } else { -1. };
                }
            }
            return verifies(p, &y).then_some(Certificate::Infeasible { y });
        }
    }

    if fixed.iter().all(Option::is_none) || expired() {
        return None;
    }

    capacity_conflict(p, &rows, &mut parent, &fixed, expired)
}

// If a capacity row contains forced unit flows, compare their exact
// load with the capacity. A link z <= k*x can absorb a term -z when
// the same row charges at least k*x. Replay checks all other terms,
// signs, and original bounds independently of this search.
fn capacity_conflict(
    p: &Problem,
    rows: &[usize],
    parent: &mut [usize],
    fixed: &[Option<usize>],
    expired: impl Fn() -> bool,
) -> Option<Certificate> {
    let a = p.constraints();
    let b = p.row_bounds();

    let mut link = vec![None; p.num_vars()];

    for i in 0..p.num_rows() {
        if i.is_multiple_of(256) && expired() {
            return None;
        }
        let (js, v) = a.row(i);

        if b.upper()[i] == 0. && js.len() == 2 {
            for k in 0..2 {
                if v[k] == 1. && v[1 - k] < 0. {
                    link[js[k] as usize] = Some((i, js[1 - k], -v[1 - k]));
                }
            }
        }
    }

    'candidate: for i in 0..p.num_rows() {
        if i.is_multiple_of(256) && expired() {
            return None;
        }
        let limit = b.upper()[i];

        if !limit.is_finite() || limit <= 0. || limit == b.lower()[i] {
            continue;
        }
        let (js, v) = a.row(i);
        let mut excess = Sum::from_float(-limit)?;
        let mut offset = None;

        for (&j, &c) in js.iter().zip(v) {
            let j = j as usize;

            if fixed[j].is_some() {
                if excess.add(Sum::from_float(c)?).is_none() {
                    continue 'candidate;
                }
            } else if c < 0. {
                let Some((row, x, k)) = link[j] else {
                    continue 'candidate;
                };

                if c != -1.
                    || offset.is_some()
                    || !js.iter().zip(v).any(|(&t, &w)| t == x && w >= k)
                {
                    continue 'candidate;
                }
                offset = Some(row);
            } else if p.var_bounds().lower()[j] < 0. {
                continue 'candidate;
            }
        }

        if excess.value <= 0 {
            continue;
        }

        let mut weights = vec![0.; rows.len()];

        for (&j, &c) in js.iter().zip(v) {
            if let Some(r) = fixed[j as usize] {
                weights[r] = c;
            }
        }

        let mut y = vec![0.; p.num_rows()];

        for (k, &t) in rows.iter().enumerate() {
            y[t] = weights[root(parent, k)];
        }
        y[i] = -1.;

        if let Some(t) = offset {
            y[t] = -1.;
        }
        return verifies(p, &y).then_some(Certificate::Infeasible { y });
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn box_row([a, b]: [f64; 2], lo: f64, hi: f64) -> Problem {
        Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(1, 2, [(0, 0, a), (0, 1, b)]).unwrap(),
            Bounds::new(vec![lo], vec![hi]).unwrap(),
            Bounds::free(2),
        )
        .unwrap()
    }

    #[test]
    fn row_inside_distinguishes_cancellation_from_adjacent_points() {
        let p = box_row([0.1, -0.1], 0., 0.);

        for (v, homogeneous) in [(1.1_f64, false), (1., true)] {
            assert!(row_inside(&p, 0, &[v; 2], homogeneous));
            assert!(!row_inside(&p, 0, &[v.next_up(), v], homogeneous));
            assert!(!row_inside(&p, 0, &[v.next_down(), v], homogeneous));
        }

        let upper = box_row([1., f64::EPSILON / 4.], f64::NEG_INFINITY, 1.);
        assert!(row_inside(&upper, 0, &[1., -1.], false));
        assert!(!row_inside(&upper, 0, &[1., 1.], false));

        assert!(!row_inside(&p, 0, &[f64::NAN; 2], false));
        assert!(!row_inside(&p, 0, &[f64::INFINITY; 2], true));
        assert!(!row_inside(&p, 0, &[1.], false));
        assert!(!row_inside(&p, 1, &[1.; 2], false));
    }

    #[test]
    fn row_inside_zeroes_only_finite_sides_for_directions() {
        let lower = box_row([1., -1.], 2., f64::INFINITY);
        let upper = box_row([1., -1.], f64::NEG_INFINITY, -2.);
        assert!(row_inside(&lower, 0, &[3., 1.], false));
        assert!(row_inside(&upper, 0, &[1., 3.], false));

        for p in [&lower, &upper] {
            assert!(!row_inside(p, 0, &[1.; 2], false));
            assert!(row_inside(p, 0, &[1.; 2], true));
        }

        assert!(row_inside(&lower, 0, &[1., 0.], true));
        assert!(!row_inside(&upper, 0, &[1., 0.], true));
        assert!(!row_inside(&lower, 0, &[0., 1.], true));
        assert!(row_inside(&upper, 0, &[0., 1.], true));
    }

    #[test]
    fn row_inside_keeps_subnormal_products_and_rejects_dyadic_overflow() {
        let tiny = f64::from_bits(1);
        let equality = box_row([tiny, -tiny], 0., 0.);
        assert!(row_inside(&equality, 0, &[tiny; 2], false));
        assert!(!row_inside(&equality, 0, &[tiny, 0.], false));

        let wide = box_row([2.0_f64.powi(126), 1.], 0., f64::INFINITY);
        assert!(row_inside(&wide, 0, &[1.; 2], true));
        assert!(!row_inside(&wide, 0, &[2., 1.], true));
        assert!(!row_inside(&wide, 0, &[3., 1.], true));

        let bound = box_row([1., 0.], tiny, f64::INFINITY);
        assert!(!row_inside(&bound, 0, &[1., 0.], false));
        assert!(row_inside(&bound, 0, &[1., 0.], true));
    }

    fn cycle(rhs: Vec<f64>) -> Problem {
        Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(
                3,
                3,
                (0..3).flat_map(|i| [(i, i, 1.), (i, (i + 1) % 3, -1.)]),
            )
            .unwrap(),
            Bounds::equal_to(rhs).unwrap(),
            Bounds::free(3),
        )
        .unwrap()
    }

    #[test]
    fn forced_flow_replays_one_ulp_capacity_excess_only_with_a_valid_link() {
        // Summing each pair gives x1 = x3 = 1. The link z <= 2t
        // leaves 0.1 + 0.2 as the least possible capacity use.
        let model = |capacity, price: f64| {
            Problem::minimize(
                vec![0.; 6],
                Csr::from_triplets(
                    6,
                    6,
                    [
                        (0, 0, 1.),
                        (1, 0, -1.),
                        (1, 1, 1.),
                        (2, 2, 1.),
                        (3, 2, -1.),
                        (3, 3, 1.),
                        (4, 4, -price),
                        (4, 5, 1.),
                        (5, 1, 0.1),
                        (5, 3, 0.2),
                        (5, 4, 2.),
                        (5, 5, -1.),
                    ],
                )
                .unwrap(),
                Bounds::new(
                    vec![1., 0., 1., 0., f64::NEG_INFINITY, f64::NEG_INFINITY],
                    vec![1., 0., 1., 0., 0., capacity],
                )
                .unwrap(),
                Bounds::nonnegative(6),
            )
            .unwrap()
        };
        let p = model(0.3, 2.);
        let proof = conflict(&p, || false).unwrap();
        assert!(proof.verify(&p));

        for feasible in [model(0.3_f64.next_up(), 2.), model(0.3, 3.)] {
            assert!(!proof.verify(&feasible));
            assert!(conflict(&feasible, || false).is_none());
        }

        let Certificate::Infeasible { mut y } = proof else {
            panic!()
        };
        y[4] = 0.;
        assert!(!verifies(&p, &y));
        assert!(!verifies(&p, &y[..4]));
    }

    #[test]
    fn exact_replay_distinguishes_a_rounded_sum_from_a_closed_flow() {
        let p = cycle(vec![0.1, 0.2, -0.3]);
        assert!(conflict(&p, || true).is_none());
        let proof = conflict(&p, || false).unwrap();
        assert!(proof.verify(&p));
        let balanced = cycle(vec![0.125, 0.25, -0.375]);
        assert!(!proof.verify(&balanced));
        assert!(conflict(&balanced, || false).is_none());
        assert!(!verifies(&p, &[1., 1., 0.]));
        assert!(!verifies(&p, &[-1.; 3]));
        assert!(!verifies(&p, &[f64::NAN; 3]));
    }

    #[test]
    fn exact_fallback_checks_signs_across_the_binary64_exponent_range() {
        let tiny = f64::from_bits(1);
        let p = cycle(vec![f64::MIN_POSITIVE, tiny, -f64::MIN_POSITIVE]);
        assert!(verifies(&p, &[1.; 3]));
        let wide = cycle(vec![1., tiny, -1.]);
        assert!(verifies(&wide, &[1.; 3]));
        assert!(!verifies(&wide, &[-1.; 3]));
        assert!(!verifies(&cycle(vec![1., 0., -1.]), &[1.; 3]));

        let large = f64::MAX;
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(2, 1, [(0, 0, large), (1, 0, -large)]).unwrap(),
            Bounds::equal_to(vec![large, tiny]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();
        assert!(verifies(&p, &[large; 2]));
        assert!(!verifies(&p, &[large, large.next_down()]));
        assert!(!verifies(&p, &[-large; 2]));
        assert!(!verifies(&p, &[large, f64::INFINITY]));
    }
}
