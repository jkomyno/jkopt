//! A disjoint set of signed counts bounds even a model with mixed
//! rows. Dropping every other row leaves independent selections and
//! individual binary prices. If a cheapest combination extends to an
//! exact point of the full problem, it attains the relaxation bound.
//! Failure says nothing about feasibility or the optimum.

use super::{Incumbent, Problem, WIDTH, limits};
use crate::pdlp::milp::{assess_point, reduce};

const CAP: usize = reduce::COMPLETION_LIMIT;

fn small_mixed(p: &Problem, ids: &[usize]) -> bool {
    let v = p.var_bounds();
    (1..=WIDTH).contains(&ids.len())
        && ids.len() < p.num_vars()
        && p.num_vars() <= CAP
        && p.num_rows() <= 768
        && p.constraints().nnz() <= 32_768
        && ids
            .iter()
            .all(|&j| v.lower()[j] == 0. && v.upper()[j] == 1.)
}

struct Choice {
    price: f64,
    column: usize,
    negative: bool,
}

// Pick exactly k cheapest literals. A tie across the cut or a choice
// between several equally cheap counts can justify a second completion.
fn choose(order: &mut [Choice], low: usize, high: usize, alt: bool, x: &mut [f64]) -> bool {
    let cheap = order.iter().filter(|v| v.price < 0.).count();
    let zero = order.iter().filter(|v| v.price == 0.).count();
    let min = cheap.clamp(low, high);
    let max = (cheap + zero).clamp(low, high);
    let k = if alt { max } else { min };
    let mut retry = min != max;

    if k > 0 && k < order.len() {
        order.select_nth_unstable_by(k, |a, b| {
            a.price.partial_cmp(&b.price).unwrap().then_with(|| {
                if alt {
                    b.column.cmp(&a.column)
                } else {
                    a.column.cmp(&b.column)
                }
            })
        });
        retry |= order[..k].iter().any(|a| a.price == order[k].price);
    }

    for (rank, v) in order.iter().enumerate() {
        x[v.column] = f64::from((rank < k) ^ v.negative);
    }

    retry
}

// Store each signed count by its mask on the integer columns.
// Repeated lower and upper sides can use different orientations.
#[derive(Clone, Copy, Default)]
struct Group {
    mask: u64,
    negative: u64,
    low: usize,
    high: usize,
}

impl Group {
    fn read(p: &Problem, i: usize, index: &[u8]) -> Option<Self> {
        let (cols, a) = p.constraints().row(i);
        let b = p.row_bounds();
        let vars = p.var_bounds();
        let mut lower = b.lower()[i];
        let mut upper = b.upper()[i];
        let mut unit = 0.;
        let mut mask = 0u64;
        let mut negative = 0u64;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if v == 0. {
                continue;
            }
            if index[j] == u8::MAX {
                // Dropping a nonnegative contribution relaxes an upper
                // bound. Only retain a lower bound if the contribution
                // is nonpositive throughout the variable box.
                let (lo, hi) = (vars.lower()[j], vars.upper()[j]);

                if (v > 0. && hi > 0.) || (v < 0. && lo < 0.) {
                    lower = f64::NEG_INFINITY;
                }
                if (v > 0. && lo < 0.) || (v < 0. && hi > 0.) {
                    upper = f64::INFINITY;
                }
                if lower.is_infinite() && upper.is_infinite() {
                    return None;
                }

                continue;
            }

            if unit != 0. && unit != v.abs() {
                return None;
            }
            unit = v.abs();
            let bit = 1 << index[j];
            mask |= bit;

            if v < 0. {
                negative |= bit;
            }
        }

        let n = mask.count_ones() as usize;

        if n == 0 {
            return None;
        }
        let (low, high) = limits(unit, lower, upper, negative.count_ones(), n)?;
        (low != 0 || high != n).then_some(Self {
            mask,
            negative,
            low,
            high,
        })
    }
}

struct Counts {
    groups: [Group; WIDTH],
    used: u64,
    n: usize,
}

impl Counts {
    fn new(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Self> {
        let mut index = [u8::MAX; CAP];

        for (k, &j) in ids.iter().enumerate() {
            if std::mem::replace(&mut index[j], k as u8) != u8::MAX {
                return None;
            }
        }

        let mut counts = Self {
            groups: [Group::default(); WIDTH],
            used: 0,
            n: 0,
        };

        for i in 0..p.num_rows() {
            if i % 64 == 0 && stop() {
                return None;
            }
            let Some(row) = Group::read(p, i, &index) else {
                continue;
            };

            if row.mask & counts.used == 0 {
                counts.groups[counts.n] = row;
                counts.n += 1;
                counts.used |= row.mask;
                continue;
            }

            // Partial overlaps stay in the final feasibility check.
            // A complete sign reversal turns k into n - k.
            let Some(group) = counts.groups[..counts.n]
                .iter_mut()
                .find(|g| g.mask == row.mask)
            else {
                continue;
            };
            let (lo, hi) = if group.negative == row.negative {
                (row.low, row.high)
            } else if group.negative ^ row.negative == row.mask {
                let n = row.mask.count_ones() as usize;
                (n - row.high, n - row.low)
            } else {
                continue;
            };
            group.low = group.low.max(lo);
            group.high = group.high.min(hi);

            if group.low > group.high {
                return None;
            }
        }

        Some(counts)
    }

    fn cheapest(
        &self,
        p: &Problem,
        prices: &[f64],
        ids: &[usize],
        alt: bool,
        x: &mut [f64],
    ) -> bool {
        let vars = p.var_bounds();
        let sign = p.sense().sign();
        let mut retry = false;

        for (j, t) in x.iter_mut().enumerate() {
            *t = 0f64.clamp(vars.lower()[j], vars.upper()[j]);
        }
        for (k, &j) in ids.iter().enumerate() {
            if self.used & (1 << k) == 0 {
                let c = sign * prices[j];
                retry |= c == 0.;
                x[j] = f64::from(c < 0. || alt && c == 0.);
            }
        }

        let mut order = [const {
            Choice {
                price: 0.,
                column: 0,
                negative: false,
            }
        }; WIDTH];

        for g in &self.groups[..self.n] {
            let mut mask = g.mask;
            let mut n = 0;

            while mask != 0 {
                let k = mask.trailing_zeros() as usize;
                let j = ids[k];
                let negative = g.negative & (1 << k) != 0;
                let cost = sign * prices[j];
                order[n] = Choice {
                    price: if negative { -cost } else { cost },
                    column: j,
                    negative,
                };

                n += 1;
                mask &= mask - 1;
            }
            retry |= choose(&mut order[..n], g.low, g.high, alt, x);
        }
        retry
    }
}

// Eliminate prices carried by continuous leaves of equalities.
// Every accepted substitution is exact. The omitted constants
// affect neither the ranking nor the feasibility checks. We price
// the returned point with the original objective and offset.
fn ranking<'a>(p: &'a Problem, ids: &[usize], scratch: &'a mut [f64]) -> Option<&'a [f64]> {
    use crate::pdlp::milp::{
        reduce::exact,
        rounding::{product, quotient, sum},
    };
    let priced = |c: &[f64]| c.iter().filter(|&&v| v != 0.).count();
    let on_bits = |c: &[f64]| ids.iter().filter(|&&j| c[j] != 0.).count();
    let cost = p.objective();
    let total = priced(cost);

    if total == 0 {
        return None;
    }
    if total == on_bits(cost) {
        return Some(cost);
    }

    let mut degree = [0u16; CAP];

    for &j in ids {
        degree[j] = 2;
    }

    let b = p.row_bounds();
    let equations = (0..p.num_rows()).filter(|&i| b.lower()[i] == b.upper()[i]);

    for i in equations.clone() {
        for &j in p.constraints().row(i).0 {
            degree[j as usize] += 1;
        }
    }

    let prices = &mut scratch[..cost.len()];
    prices.copy_from_slice(cost);

    for i in equations {
        let (js, a) = p.constraints().row(i);
        let Some(k) = js
            .iter()
            .position(|&j| degree[j as usize] == 1 && prices[j as usize] != 0.)
        else {
            continue;
        };
        let q = exact(quotient(prices[js[k] as usize], a[k]))?;

        for (&j, &v) in js.iter().zip(a) {
            let c = &mut prices[j as usize];
            *c = exact(sum(*c, exact(product(-q, v))?))?;
        }
    }

    let left = priced(prices);
    (left > 0 && left == on_bits(prices)).then_some(prices)
}

// A rounded private coordinate may represent a nearby real solution.
// For each nonzero residual require an independent, continuous,
// unpriced half-line variable that can cover it exactly. Test its
// finite endpoint in the original row. Only the returned floats may
// need the caller's tolerance.
fn private_slacks(p: &Problem, ids: &[usize], x: &mut [f64]) -> bool {
    use crate::pdlp::milp::row_distance;
    let vars = p.var_bounds();
    let mut degree = [0u16; CAP];

    for &j in ids {
        degree[j] = 2;
    }
    for &j in p.constraints().col_idx() {
        degree[j as usize] += 1;
    }

    if x.iter()
        .enumerate()
        .any(|(j, &v)| v < vars.lower()[j] || v > vars.upper()[j])
    {
        return false;
    }

    let b = p.row_bounds();

    (0..p.num_rows()).all(|i| {
        let (lo, hi) = (b.lower()[i], b.upper()[i]);

        if row_distance(p, x, i, lo, hi) == 0. {
            return true;
        }
        let (cols, a) = p.constraints().row(i);
        cols.iter().zip(a).any(|(&j, &v)| {
            let j = j as usize;

            if degree[j] != 1
                || p.objective()[j] != 0.
                || v == 0.
                || !vars.lower()[j].is_finite()
                || !vars.upper()[j].is_infinite()
            {
                return false;
            }
            let prev = std::mem::replace(&mut x[j], vars.lower()[j]);
            let error = if v > 0. {
                row_distance(p, x, i, f64::NEG_INFINITY, hi)
            } else {
                row_distance(p, x, i, lo, f64::INFINITY)
            };

            x[j] = prev;

            error == 0.
        })
    })
}

pub(super) fn solve(
    p: &Problem,
    ids: &[usize],
    limit: u64,
    tolerance: f64,
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    if ids.len() as u64 > limit || !small_mixed(p, ids) || stop() {
        return None;
    }

    let mut scratch = [0.; CAP];
    let prices = ranking(p, ids, &mut scratch)?;
    let counts = Counts::new(p, ids, stop)?;

    let mut x = [0.; CAP];
    let x = &mut x[..p.num_vars()];

    for alt in [false, true] {
        let retry = counts.cheapest(p, prices, ids, alt, x);

        if stop() {
            return None;
        }

        let checked = assess_point(p, p.row_bounds(), x, ids, 0.).or_else(|| {
            if stop() || !reduce::complete(p, ids, prices, x) {
                return None;
            }
            let (cost, violation) = assess_point(p, p.row_bounds(), x, ids, tolerance)?;
            (violation == 0. || private_slacks(p, ids, x)).then_some((cost, violation))
        });

        if let Some((objective, violation)) = checked
            && !stop()
        {
            return Some(Incumbent {
                x: x.to_vec(),
                objective,
                violation,
            });
        }

        if !retry {
            break;
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    #[test]
    fn disjoint_signed_counts_and_uncovered_bits_match_enumeration() {
        let ids = [1, 3, 5, 0, 2, 4];

        for build in [Problem::minimize, Problem::maximize] {
            for mask in 0..64 {
                let negative = |j: usize| mask & (1 << j) != 0;
                let flip = |j: usize| if negative(j) { -1. } else { 1. };
                let a = (0..3).filter(|&j| negative(j)).count() as f64;
                let b = (3..5).filter(|&j| negative(j)).count() as f64;
                let p = build(
                    vec![1., -2., 3., 1., 0., 4. * flip(5), 0.],
                    Csr::from_triplets(
                        4,
                        7,
                        [
                            (0, 0, 2. * flip(0)),
                            (0, 1, 2. * flip(1)),
                            (0, 2, 2. * flip(2)),
                            (1, 3, 0.5 * flip(3)),
                            (1, 4, 0.5 * flip(4)),
                            (2, 1, -1.),
                            (2, 5, -2.),
                            (2, 6, 1.),
                            (3, 1, 4.),
                            (3, 5, 8.),
                            (3, 6, -4.),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(
                        vec![1.75 - 2. * a, -0.5 * b, 2., -8.],
                        vec![2.25 - 2. * a, 0.5 * (1. - b), 2., -8.],
                    )
                    .unwrap(),
                    Bounds::new(vec![0.; 7], vec![1., 1., 1., 1., 1., 1., 5.]).unwrap(),
                )
                .unwrap()
                .with_offset(-3.)
                .unwrap();
                let sign = p.sense().sign();
                let mut best = f64::INFINITY;

                for bits in 0..64 {
                    let mut x = [0.; 7];

                    for (j, v) in x[..6].iter_mut().enumerate() {
                        *v = f64::from(bits & (1 << j) != 0);
                    }
                    x[6] = 2. + x[1] + 2. * x[5];
                    let count = |j: usize| (x[j] == 1.) ^ negative(j);

                    if (0..3).filter(|&j| count(j)).count() == 1 && !(count(3) && count(4)) {
                        best = best.min(sign * p.objective_value(&x));
                    }
                }

                let point = solve(&p, &ids, 6, 0., &|| false).unwrap();
                assert_eq!(point.violation, 0.);
                assert_eq!(sign * point.objective, best);
                assert_eq!(point.x[6], 2. + point.x[1] + 2. * point.x[5]);
                assert!(solve(&p, &ids, 5, 0., &|| false).is_none());
                assert!(solve(&p, &ids, 6, 0., &|| true).is_none());
            }
        }
    }

    fn tied(price: f64, rhs: f64, charge: f64) -> Problem {
        Problem::minimize(
            vec![1., price, charge],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, 1.), (1, 1, 1.), (1, 2, -1.)]).unwrap(),
            Bounds::equal_to(vec![1., rhs]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1., 1., 1.]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn the_other_cheapest_literal_can_complete_a_tie() {
        let ids = [1, 0];
        let p = tied(1., 1., 0.);
        let point = solve(&p, &ids, 2, 0., &|| false).unwrap();
        assert_eq!(point.x, [0., 1., 0.]);

        // Changing the price by one ulp breaks the tie. A failed
        // cheapest completion must defer to the rest of the solver.
        let other = tied(1f64.next_up(), 1., 0.);
        assert!(solve(&other, &ids, 2, 0., &|| false).is_none());
        let answer = solve_milp(&other, &ids, Settings::default(), 64).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        assert_eq!(answer.incumbent.unwrap().x, [0., 1., 0.]);
        assert!(solve(&tied(1., 1f64.next_up(), 0.), &ids, 2, 0., &|| false).is_none());
        let shifted = solve(&tied(1., 1., -1.), &ids, 2, 0., &|| false).unwrap();
        assert_eq!(shifted.x, [0., 1., 0.]);
        assert_eq!(shifted.objective, 1.);
    }

    #[test]
    fn ranking_uses_only_exact_transfers_and_returns_the_original_price() {
        for build in [Problem::minimize, Problem::maximize] {
            for scale in [-0.5, 1., 4.] {
                let model = |charge| {
                    build(
                        vec![2., 10., charge],
                        Csr::from_triplets(
                            2,
                            3,
                            [
                                (0, 0, 1.),
                                (0, 1, 1.),
                                (1, 0, 2. * scale),
                                (1, 1, 7. * scale),
                                (1, 2, 5. * scale),
                            ],
                        )
                        .unwrap(),
                        Bounds::equal_to(vec![1., 17. * scale]).unwrap(),
                        Bounds::new(vec![0.; 3], vec![1., 1., f64::INFINITY]).unwrap(),
                    )
                    .unwrap()
                    .with_offset(-3.)
                    .unwrap()
                };

                // The two prices including the original offset are
                // 44 and 37. Ordering the bits alone reverses them.
                let p = model(15.);
                let ids = [1, 0];
                let answer = solve(&p, &ids, 2, 0., &|| false).unwrap();
                assert_eq!(answer.violation, 0.);
                assert_eq!(answer.objective, p.objective_value(&answer.x));

                if p.sense().sign() > 0. {
                    assert_eq!(answer.x, [0., 1., 2.]);
                    assert_eq!(answer.objective, 37.);
                } else {
                    assert_eq!(answer.x, [1., 0., 3.]);
                    assert_eq!(answer.objective, 44.);
                }

                assert!(solve(&model(1.), &ids, 2, 0., &|| false).is_none());
                assert!(solve(&model(15f64.next_up()), &ids, 2, 0., &|| false).is_none());
            }
        }
    }

    #[test]
    fn a_missed_count_cannot_hide_a_cheaper_assignment() {
        let p = Problem::minimize(
            vec![0., -2., 0.],
            Csr::from_triplets(
                2,
                3,
                [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 2.), (1, 2, 1.)],
            )
            .unwrap(),
            Bounds::new(vec![1., 0.], vec![1., 1.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();
        assert!(solve(&p, &[0, 1], 2, 0., &|| false).is_none());
        assert!(solve(&p, &[1, 1], 2, 0., &|| false).is_none());
        let best = solve_milp(&p, &[0, 1], Settings::default(), 64).unwrap();
        assert_eq!(best.status, MilpStatus::Optimal);
        assert_eq!(best.incumbent.unwrap().x, [1., 0., 0.]);
    }

    #[test]
    fn equalities_with_coarse_slacks_can_finish_directly() {
        let base = 2f64.powi(27);
        let p = Problem::minimize(
            vec![0., -1., 0., 0.],
            Csr::from_triplets(
                2,
                4,
                [
                    (0, 0, 1.),
                    (0, 1, -2.),
                    (0, 2, 3.),
                    (1, 0, 1.),
                    (1, 1, 3.),
                    (1, 3, 5.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![3. * base - 1., 5. * base + 4.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1., 1., f64::INFINITY, f64::INFINITY]).unwrap(),
        )
        .unwrap();
        let best = solve_milp(&p, &[1], Settings::default(), 1).unwrap();
        assert_eq!(best.status, MilpStatus::Optimal);
        assert_eq!(best.nodes, 0);
        let answer = best.incumbent.unwrap();
        assert_eq!(answer.objective, -1.);
        assert_eq!(answer.violation, 0.);
    }

    #[test]
    fn intersect_opposing_and_projected_sides_before_ranking() {
        // x0 - x1 <= 0, -x0 + x1 + s = 0, s >= 0.
        // Dropping s supplies the opposite side of the same count.
        for sign in [1., -1.] {
            for reverse in [false, true] {
                let mut row = [0, 1];

                if reverse {
                    row.reverse();
                }

                let mut lo = [f64::NEG_INFINITY, 0.];

                if reverse {
                    lo.reverse();
                }

                let p = Problem::minimize(
                    vec![3. * sign, -sign, 0.],
                    Csr::from_triplets(
                        2,
                        3,
                        [
                            (row[0], 0, 3.),
                            (row[0], 1, -3.),
                            (row[1], 0, -7.),
                            (row[1], 1, 7.),
                            (row[1], 2, 5.),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(lo.to_vec(), vec![0., 0.]).unwrap(),
                    Bounds::new(vec![0.; 3], vec![1., 1., f64::INFINITY]).unwrap(),
                )
                .unwrap();

                let ids = [1, 0];
                let counts = Counts::new(&p, &ids, &|| false).unwrap();
                assert_eq!(counts.n, 1);
                assert_eq!((counts.groups[0].low, counts.groups[0].high), (1, 1));
                let answer = solve(&p, &ids, 2, 0., &|| false).unwrap();
                assert_eq!(
                    answer.x,
                    if sign > 0. {
                        [0., 0., 0.]
                    } else {
                        [1., 1., 0.]
                    }
                );
            }
        }
    }

    #[test]
    fn a_free_coordinate_cannot_impose_a_selection_limit() {
        let mut p = tied(2., 1., 0.);
        p.set_var_bounds(
            Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY]).unwrap(),
        )
        .unwrap();
        let counts = Counts::new(&p, &[0, 1], &|| false).unwrap();
        assert_eq!(counts.n, 1);
        let point = solve(&p, &[0, 1], 2, 0., &|| false).unwrap();
        assert_eq!(point.x, [1., 0., -1.]);
    }

    #[test]
    fn all_sixty_four_bits_keep_their_signs_and_id_order() {
        let mut terms = Vec::new();

        for j in 0..64 {
            let sign = if j < 32 { 1. } else { -1. };
            terms.push((0, j, -sign));
            terms.push((1, j, sign));
        }

        let mut c = vec![-1.; 65];
        c[64] = 0.;
        let p = Problem::minimize(
            c,
            Csr::from_triplets(2, 65, terms).unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY; 2], vec![31., -31.]).unwrap(),
            Bounds::new(vec![0.; 65], vec![1.; 65]).unwrap(),
        )
        .unwrap();

        let ids = (0..64).rev().collect::<Vec<_>>();
        let point = solve(&p, &ids, 64, 0., &|| false).unwrap();
        assert_eq!(point.objective, -33.);
        assert_eq!(point.x[32..64], [1.; 32]);
    }

    #[test]
    fn rounded_points_require_a_same_cost_real_completion() {
        let model = |rhs: f64, price: f64, degree: usize| {
            Problem::minimize(
                vec![-1., price],
                Csr::from_triplets(
                    degree,
                    2,
                    (0..degree).flat_map(|i| [(i, 0, 1.), (i, 1, 3.)]),
                )
                .unwrap(),
                Bounds::equal_to(vec![rhs; degree]).unwrap(),
                Bounds::new(vec![0.; 2], vec![1., f64::INFINITY]).unwrap(),
            )
            .unwrap()
        };

        // z = 1, s = 1/3. Only the reported slack needs rounding.
        let p = model(2., 0., 1);
        let point = solve(&p, &[0], 1, 1e-14, &|| false).unwrap();
        assert_eq!(point.x, [1., 1. / 3.]);
        assert_eq!(point.objective, -1.);
        assert_eq!(point.violation, 2f64.powi(-54));
        assert!(solve(&p, &[0], 1, point.violation.next_down(), &|| false).is_none());
        let q = model(1f64.next_down(), 0., 1);
        assert!(!private_slacks(&q, &[0], &mut [1., 0.]));
        let feasible = solve(&q, &[0], 1, 1e-8, &|| false).unwrap();
        assert_eq!(feasible.x[0], 0.);

        for q in [model(2., 3., 1), model(2., 0., 2)] {
            assert!(solve(&q, &[0], 1, 1e-8, &|| false).is_none());
        }
    }

    #[test]
    fn opposing_rows_with_private_terms_restore_the_same_slack() {
        let base = 2f64.powi(27);
        let step = base.next_up() - base;

        for split in [true, false] {
            let mut rows = Vec::new();
            let mut lower = Vec::new();
            let mut upper = Vec::new();

            for (i, pivot) in [3., 5.].into_iter().enumerate() {
                for (j, a) in [7., -97.].into_iter().enumerate() {
                    let r = 2 * i + j;
                    let rhs = a * (pivot * base + 1.);
                    rows.extend([(r, 0, a), (r, 1, -a), (r, i + 2, a * pivot)]);
                    upper.push(rhs - a);

                    if split {
                        lower.push(f64::NEG_INFINITY);
                    } else {
                        rows.push((r, 4 + r, 1.));
                        lower.push(rhs - a);
                    }
                }
            }

            let p = Problem::minimize(
                vec![0., -1., 0., 0., 0., 0., 0., 0.],
                Csr::from_triplets(4, 8, rows).unwrap(),
                Bounds::new(lower, upper).unwrap(),
                Bounds::new(
                    vec![0.; 8],
                    vec![
                        1.,
                        1.,
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::INFINITY,
                    ],
                )
                .unwrap(),
            )
            .unwrap();

            let point = solve(&p, &[1], 1, 0., &|| false).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.x[0], 2. * step);
            assert_eq!(point.x[1], 1.);
            assert_eq!(point.x[4..], [0.; 4]);
        }
    }
}
