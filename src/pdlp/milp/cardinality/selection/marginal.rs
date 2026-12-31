//! A disjoint set of signed counts bounds even a model with mixed
//! rows. Dropping every other row leaves independent selections and
//! individual binary prices. If a cheapest combination extends to an
//! exact point of the full problem, it attains the relaxation bound.
//! Failure says nothing about feasibility or the optimum.

use super::{Incumbent, Problem, WIDTH, limits};
use crate::pdlp::milp::{assess_point, reduce};

const CAP: usize = reduce::COMPLETION_LIMIT;

pub(in crate::pdlp::milp) fn small_mixed(p: &Problem, ids: &[usize]) -> bool {
    let v = p.var_bounds();
    (1..=WIDTH).contains(&ids.len())
        && ids.len() < p.num_vars()
        && p.num_vars() <= CAP
        && p.num_rows() <= 512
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

fn cheapest(
    p: &Problem,
    prices: &[f64],
    ids: &[usize],
    alt: bool,
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    let vars = p.var_bounds();
    let sign = p.sense().sign();
    let mut unused = [false; CAP];

    for (j, t) in x.iter_mut().enumerate() {
        *t = 0f64.clamp(vars.lower()[j], vars.upper()[j]);
    }
    for &j in ids {
        if std::mem::replace(&mut unused[j], true) {
            return None;
        }
        let c = sign * prices[j];
        x[j] = f64::from(c < 0. || alt && c == 0.);
    }

    let mut retry = false;
    let mut order = [const {
        Choice {
            price: 0.,
            column: 0,
            negative: false,
        }
    }; WIDTH];

    for i in 0..p.num_rows() {
        if i % 64 == 0 && stop() {
            return None;
        }
        let (cols, a) = p.constraints().row(i);

        if cols.len() > ids.len() || !cols.iter().all(|&j| unused[j as usize]) {
            continue;
        }

        let Some((low, high)) = limits(p, i, a) else {
            continue;
        };

        if low == 0 && high == cols.len() {
            continue;
        }
        let order = &mut order[..cols.len()];

        for (dst, (&j, &v)) in order.iter_mut().zip(cols.iter().zip(a)) {
            let j = j as usize;
            unused[j] = false;
            *dst = Choice {
                price: sign * prices[j] * v.signum(),
                column: j,
                negative: v < 0.,
            };
        }
        retry |= choose(order, low, high, alt, x);
    }

    Some(retry || ids.iter().any(|&j| unused[j] && prices[j] == 0.))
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

pub(super) fn solve(
    p: &Problem,
    ids: &[usize],
    limit: u64,
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    if ids.len() as u64 > limit || !small_mixed(p, ids) || stop() {
        return None;
    }

    let mut scratch = [0.; CAP];
    let prices = ranking(p, ids, &mut scratch)?;

    let mut x = [0.; CAP];
    let x = &mut x[..p.num_vars()];

    for alt in [false, true] {
        let retry = cheapest(p, prices, ids, alt, x, stop)?;

        if stop() {
            return None;
        }

        let checked = assess_point(p, p.row_bounds(), x, ids, 0.).or_else(|| {
            if stop() || !reduce::complete(p, ids, prices, x) {
                return None;
            }
            assess_point(p, p.row_bounds(), x, ids, 0.)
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

                let point = solve(&p, &ids, 6, &|| false).unwrap();
                assert_eq!(point.violation, 0.);
                assert_eq!(sign * point.objective, best);
                assert_eq!(point.x[6], 2. + point.x[1] + 2. * point.x[5]);
                assert!(solve(&p, &ids, 5, &|| false).is_none());
                assert!(solve(&p, &ids, 6, &|| true).is_none());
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
        let point = solve(&p, &ids, 2, &|| false).unwrap();
        assert_eq!(point.x, [0., 1., 0.]);

        // Changing the price by one ulp breaks the tie. A failed
        // cheapest completion must defer to the rest of the solver.
        let other = tied(1f64.next_up(), 1., 0.);
        assert!(solve(&other, &ids, 2, &|| false).is_none());
        let answer = solve_milp(&other, &ids, Settings::default(), 64).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        assert_eq!(answer.incumbent.unwrap().x, [0., 1., 0.]);
        assert!(solve(&tied(1., 1f64.next_up(), 0.), &ids, 2, &|| false).is_none());
        let shifted = solve(&tied(1., 1., -1.), &ids, 2, &|| false).unwrap();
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
                let answer = solve(&p, &ids, 2, &|| false).unwrap();
                assert_eq!(answer.violation, 0.);
                assert_eq!(answer.objective, p.objective_value(&answer.x));

                if p.sense().sign() > 0. {
                    assert_eq!(answer.x, [0., 1., 2.]);
                    assert_eq!(answer.objective, 37.);
                } else {
                    assert_eq!(answer.x, [1., 0., 3.]);
                    assert_eq!(answer.objective, 44.);
                }

                assert!(solve(&model(1.), &ids, 2, &|| false).is_none());
                assert!(solve(&model(15f64.next_up()), &ids, 2, &|| false).is_none());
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
        assert!(solve(&p, &[0, 1], 2, &|| false).is_none());
        assert!(solve(&p, &[1, 1], 2, &|| false).is_none());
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
}
