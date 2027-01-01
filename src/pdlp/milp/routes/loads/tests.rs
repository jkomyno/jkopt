use super::MilpSolution;
use super::{Budget, Presolve, Problem, read};
use crate::{Bounds, Csr, MilpStatus};

fn solve(p: &Problem, ids: &[usize], tol: f64, stop: impl Fn() -> bool) -> Option<Presolve> {
    let mut result = MilpSolution::presolve(MilpStatus::Infeasible, std::time::Duration::ZERO);
    let answer = super::solve(p, ids, tol, (u64::MAX, u64::MAX), &mut result, stop);
    assert_eq!((result.nodes, result.iterations), (0, 0));
    answer
}

struct Row {
    terms: Vec<(usize, i32)>,
    rhs: i32,
    equality: bool,
}

#[derive(Default)]
struct Model {
    upper: Vec<f64>,
    price: Vec<f64>,
    bits: Vec<usize>,
    rows: Vec<Row>,
}

impl Model {
    fn var(&mut self, price: f64, hi: f64) -> usize {
        let j = self.price.len();
        self.upper.push(hi);
        self.price.push(price);
        j
    }

    fn bit(&mut self, price: f64) -> usize {
        let j = self.var(price, 1.);
        self.bits.push(j);
        j
    }

    fn eq(&mut self, terms: &[(usize, i32)], rhs: i32) {
        self.rows.push(Row {
            terms: terms.to_vec(),
            rhs,
            equality: true,
        });
    }

    fn le(&mut self, terms: &[(usize, i32)], rhs: i32) {
        self.rows.push(Row {
            terms: terms.to_vec(),
            rhs,
            equality: false,
        });
    }

    // Complement switches, permute columns, split equalities and
    // redistribute prices along rows. Always retain the original value.
    fn build(&self, seed: u64) -> (Problem, Vec<usize>) {
        let n = self.price.len();
        let mut draw = crate::pdlp::milp::random_index(seed);
        let mut perm = (0..n).collect::<Vec<_>>();

        let mut reverse = vec![false; n];

        if seed != 0 {
            for j in 0..n {
                perm.swap(j, draw(j + 1));
            }

            for &j in &self.bits {
                reverse[j] = draw(2) == 1;
            }
        }

        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut cost = self.price.clone();
        let mut offset = 0.;

        for r in &self.rows {
            if r.equality && seed != 0 {
                let change = draw(9) as f64 - 4.;

                for &(j, v) in &r.terms {
                    cost[j] += f64::from(v) * change;
                }

                offset -= f64::from(r.rhs) * change;
            }

            let mut side = |sign: f64| {
                let scale = sign * [1., -3., 0.125, 7.][draw(4)];
                let mut rhs = r.rhs;

                for &(j, a) in &r.terms {
                    let value = if reverse[j] {
                        rhs -= a;
                        -a
                    } else {
                        a
                    };
                    entries.push((lo.len(), perm[j], scale * f64::from(value)));
                }
                let value = scale * f64::from(rhs);
                lo.push(if scale * sign < 0. || r.equality && seed == 0 {
                    value
                } else {
                    f64::NEG_INFINITY
                });
                hi.push(if scale * sign > 0. || r.equality && seed == 0 {
                    value
                } else {
                    f64::INFINITY
                });
            };
            side(1.);

            if r.equality && seed != 0 {
                side(-1.);
            }
        }

        let sign = if seed.is_multiple_of(2) { 1. } else { -1. };
        let build = if sign > 0. {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let mut c = vec![0.; n];

        let mut upper = vec![0.; n];

        for (j, &v) in cost.iter().enumerate() {
            upper[perm[j]] = self.upper[j];

            if reverse[j] {
                offset += v;
            }
            c[perm[j]] = sign * if reverse[j] { -v } else { v };
        }

        let p = build(
            c,
            Csr::from_triplets(lo.len(), n, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; n], upper).unwrap(),
        )
        .unwrap()
        .with_offset(sign * offset)
        .unwrap();

        (p, self.bits.iter().map(|&j| perm[j]).collect())
    }
}

struct Example {
    model: Model,
    direct: usize,
    link: usize,
    paid: usize,
}

// There are three stops. The order for stop 1 needs 0 -> 1.
// The order for stop 2 can go directly or through stop 1. Two
// vehicles can each carry ten units on each activated leg.
fn example(first: i32, last: i32, fees: [i32; 2]) -> Example {
    let mut m = Model::default();
    let mut links = [[0; 3]; 2];
    let mut paid = 0;

    for (i, &fee) in fees.iter().enumerate() {
        paid = m.bit(f64::from(fee));
        let s: [_; 3] = std::array::from_fn(|_| m.bit(0.));
        let e: [_; 3] = std::array::from_fn(|_| m.bit(0.));
        let t: [_; 4] = std::array::from_fn(|_| m.var(0., 4.));
        let gate = std::array::from_fn(|_| m.bit(0.));
        links[i] = gate;
        m.eq(&[(s[0], 1), (s[1], 1), (s[2], 1)], 1);

        for j in 0..3 {
            m.le(&[(s[j], 4), (t[j], -1)], 3);
            m.le(&[(e[j], 4), (t[j], 1), (t[3], -1)], 3);
        }
        for (&g, (u, v)) in gate.iter().zip([(0, 1), (1, 2), (0, 2)]) {
            m.le(&[(g, 1), (paid, -1)], 0);
            m.le(&[(g, 4), (t[u], 1), (t[v], -1)], 3);
        }
        m.eq(&[(s[0], -1), (e[0], 1), (gate[0], 1), (gate[2], 1)], 0);
        m.eq(&[(s[1], -1), (e[1], 1), (gate[0], -1), (gate[1], 1)], 0);
        m.eq(&[(s[2], -1), (e[2], 1), (gate[1], -1), (gate[2], -1)], 0);
    }

    let totals: [_; 4] = std::array::from_fn(|_| m.var(6., 1.));
    let loads: [[_; 4]; 2] = std::array::from_fn(|_| std::array::from_fn(|_| m.var(0., 1.)));

    for (i, &q) in totals.iter().enumerate() {
        m.eq(&[(q, -1), (loads[0][i], 1), (loads[1][i], 1)], 0);
    }
    m.eq(&[(totals[0], 1)], 1);
    m.eq(&[(totals[1], 1), (totals[3], 1)], 1);
    m.eq(&[(totals[2], 1), (totals[3], 1)], 1);
    m.eq(&[(totals[1], 1), (totals[2], -1)], 0);

    for (y, x) in links.iter().zip(loads) {
        m.eq(&[(x[1], 1), (x[2], -1)], 0);
        m.le(&[(x[0], first), (x[1], last), (y[0], -10)], 0);
        m.le(&[(x[2], last), (y[1], -10)], 0);
        m.le(&[(x[3], last), (y[2], -10)], 0);
    }
    Example {
        model: m,
        direct: totals[3],
        link: links[1][2],
        paid,
    }
}

#[test]
fn compare_all_volumes_to_fractional_overflow_and_the_price_of_idling() {
    for first in 1..=10 {
        for last in 1..=20 {
            for fees in [[41, 31], [3, 4]] {
                let case = example(first, last, fees);
                let mut best = f64::from(fees[0] + fees[1] + 12)
                    + 6. * f64::from((last - 10).max(0)) / f64::from(last);

                if first + last <= 10 {
                    best = best.min(f64::from(fees[0].min(fees[1]) + 18));
                }

                for seed in [0, (first * 421 + last * 23) as u64] {
                    let (p, ids) = case.model.build(seed);
                    let result = solve(&p, &ids, 1e-8, || false)
                        .unwrap_or_else(|| panic!("{first} {last} {fees:?} {seed}"));

                    match result {
                        Presolve::Infeasible => assert!(first + last > 20),
                        Presolve::Optimal(point) => {
                            assert!(first + last <= 20);
                            assert!(
                                (p.sense().sign() * point.objective - best).abs() < 1e-8,
                                "{first} {last} {fees:?} {seed} {} {best}",
                                point.objective
                            );
                            assert!(point.violation <= 1e-8);
                            assert_eq!(point.objective, p.objective_value(&point.x));
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_missing_activation_or_an_inconsistent_price_prevents_a_proof() {
    let Example {
        mut model,
        direct,
        link,
        paid,
    } = example(4, 12, [41, 31]);
    let (p, ids) = model.build(0);
    assert!(matches!(
        solve(&p, &ids, 1e-8, || false),
        Some(Presolve::Optimal(_))
    ));
    assert!(solve(&p, &ids, 1e-8, || true).is_none());
    let mut budget = Budget {
        nodes: 1,
        pivots: 1,
        left: 1,
        stop: &|| false,
    };
    assert!(
        read::extract(&p, &ids)
            .unwrap()
            .prove(&mut budget)
            .is_none()
    );
    model.price[link] = 0.125;
    let (p, ids) = model.build(0);
    assert!(read::extract(&p, &ids).is_none());
    model.price[link] = 0.;
    let n = model.rows.len();
    model.rows.retain(|r| r.terms != [(link, 1), (paid, -1)]);
    assert_eq!(n, model.rows.len() + 1);
    let (p, ids) = model.build(0);
    assert!(read::extract(&p, &ids).is_none());

    // A real constraint that was absent from the relaxation still
    // has to hold on the exact lift.
    model.le(&[(link, 1), (paid, -1)], 0);
    model.le(&[(direct, 1)], 0);
    let (p, ids) = model.build(0);
    assert!(read::extract(&p, &ids).is_some());
    assert!(solve(&p, &ids, 1e-8, || false).is_none());
}

#[test]
fn public_solver_observes_caps_and_accepts_a_verified_hint() {
    use crate::{Settings, solve_milp, solve_milp_with_hint};
    use std::time::Duration;
    let settings = Settings {
        tolerance: 1e-8,
        ..Settings::default()
    };

    for (first, last, price) in [(4, 12, Some(85.)), (10, 11, None)] {
        let case = example(first, last, [41, 31]);

        for seed in [0, 17, 28] {
            let (problem, ids) = case.model.build(seed);
            let result = solve_milp(&problem, &ids, settings.clone(), 1).unwrap();
            assert_eq!((result.nodes, result.iterations), (0, 0));
            let expected = price.map(|v| v * problem.sense().sign());
            assert_eq!(result.best_bound, expected);
            assert_eq!(result.incumbent.as_ref().map(|p| p.objective), expected);

            if price.is_some() {
                assert_eq!(result.status, MilpStatus::Optimal);
                assert_eq!(result.gap, Some(0.));
            } else {
                assert_eq!(result.status, MilpStatus::Infeasible);
            }
        }

        let (p, ids) = case.model.build(0);

        for (limit, time, it, status) in [
            (0, None, 1, MilpStatus::NodeLimit),
            (1, None, 0, MilpStatus::IterationLimit),
            (1, Some(Duration::ZERO), 1, MilpStatus::TimeLimit),
        ] {
            let settings = Settings {
                iteration_limit: it,
                time_limit: time,
                ..settings.clone()
            };
            let r = solve_milp(&p, &ids, settings, limit).unwrap();
            assert_eq!(r.status, status);
            assert_eq!((r.nodes, r.iterations), (0, 0));
            assert!(r.incumbent.is_none());
        }
    }

    // One truck can carry both orders at a total cost of 31 + 18.
    // The integral path here also makes the hint exact in binary64.
    let (p, ids) = example(6, 4, [41, 31]).model.build(0);
    let warm = solve_milp(&p, &ids, settings.clone(), 1)
        .unwrap()
        .incumbent
        .unwrap();
    let r = solve_milp_with_hint(&p, &ids, settings, 1, Some(&warm.x)).unwrap();
    assert_eq!(r.status, MilpStatus::Optimal);
    assert_eq!(r.best_bound, Some(49.));
    assert_eq!((r.nodes, r.iterations), (0, 0));
}
