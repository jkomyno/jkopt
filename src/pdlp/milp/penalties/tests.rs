use super::*;
use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

const IDS: [usize; 5] = [3, 4, 5, 6, 7];

fn example(max: bool, flip: u32, refuse: bool) -> Problem {
    // Two scores and a common threshold. Keeping both positive
    // requirements forces all three opposite penalties.
    let mut cost = vec![0., 0., 0., 5., 4., 1., 2., 1.];
    let mut offset = 11.;
    let mut data = Vec::new();
    let mut rhs = Vec::new();

    for (i, row) in [
        [1., 0., -1.],
        [0., 1., -1.],
        [-1., 0., 1.],
        [0., -1., 1.],
        [-1., -1., 1.],
    ]
    .into_iter()
    .enumerate()
    {
        let scale = (i + 1) as f64;

        for (j, value) in row.into_iter().enumerate() {
            if value != 0. {
                data.push((i, j, scale * value));
            }
        }

        let j = IDS[i];
        let reverse = flip & (1 << i) != 0;

        if reverse {
            offset += cost[j];
            cost[j] = -cost[j];
        }
        data.push((i, j, if reverse { -32. * scale } else { 32. * scale }));
        rhs.push(if reverse { -31. * scale } else { scale });
    }
    if refuse {
        data.push((5, 0, -1.));
        rhs.push(0.);
    }
    let a = Csr::from_triplets(rhs.len(), 8, data).unwrap();
    let rows = Bounds::at_least(rhs).unwrap();
    let mut upper = vec![1.; 8];
    upper[..3].fill(10.);
    let vars = Bounds::new(vec![0.; 8], upper).unwrap();

    if max {
        cost.iter_mut().for_each(|c| *c = -*c);
        Problem::maximize(cost, a, rows, vars)
            .unwrap()
            .with_offset(-offset)
            .unwrap()
    } else {
        Problem::minimize(cost, a, rows, vars)
            .unwrap()
            .with_offset(offset)
            .unwrap()
    }
}

#[test]
fn signed_pair_test_agrees_with_scalar_addition() {
    fn direction(a: i32) -> Signed {
        Signed {
            positive: u64::from(a > 0),
            negative: u64::from(a < 0),
        }
    }

    for a in -1..=1 {
        for b in -1..=1 {
            let left = direction(a).pair(direction(b));

            for c in -1..=1 {
                for d in -1..=1 {
                    assert_eq!(
                        left.remaining(direction(c))
                            .is_some_and(|need| need.opposes(direction(d))),
                        a + b + c + d <= 0
                    );
                }
            }
        }
    }
}

#[test]
fn partial_prices_are_valid_in_both_senses_and_all_complements() {
    for max in [false, true] {
        for flip in 0..32 {
            let p = example(max, flip, false);
            let plan = split(&p, &[6, 5, 7, 3, 4], || false).unwrap();
            assert_eq!(plan.floor, 15.);
            assert_eq!(plan.outside, 17.);

            for (i, &j) in IDS.iter().enumerate() {
                let b = f64::from((flip & (1 << i) != 0) != (i >= 2));
                assert_eq!(plan.problem.var_bounds().lower()[j], b);
                assert_eq!(plan.problem.var_bounds().upper()[j], b);
            }

            let answer = solve_milp(&p, &IDS, Settings::default(), 100).unwrap();
            assert_eq!(answer.status, MilpStatus::Optimal);
            assert_eq!(answer.best_bound, Some(15. * p.sense().sign()));
            assert_eq!(answer.incumbent.unwrap().objective, 15. * p.sense().sign());
        }
    }
}

#[test]
fn infeasible_first_split_does_not_exclude_a_better_alternative() {
    let p = example(false, 5, true);
    assert!(split(&p, &IDS, || false).is_some());
    let answer = solve_milp(&p, &IDS, Settings::default(), 100).unwrap();
    assert_eq!(answer.status, MilpStatus::Optimal);
    assert_eq!(answer.incumbent.unwrap().objective, 19.);
}

#[test]
fn interrupted_and_nonstrict_requirements_do_not_fix_any_switch() {
    let mut p = example(false, 0, false);
    assert!(split(&p, &IDS, || true).is_none());
    let mut rhs = p.row_bounds().lower().to_vec();
    rhs[0] = 0.;
    p.set_row_bounds(Bounds::at_least(rhs).unwrap()).unwrap();
    assert!(split(&p, &IDS, || false).is_none());
}

#[test]
fn residual_masks_exclude_the_same_and_previous_switches_across_words() {
    let mut neg = [0; 64];
    neg[2] = 0b1111;
    neg[63] = 0b1101;
    let terms = Signed {
        positive: (1 << 63) | 4,
        negative: 0,
    };

    assert_eq!(terms.partners(&neg, !0, 0, 63), 0);
    assert_eq!(terms.partners(&neg, !0, 1, 63), 0b1101);
    assert_eq!(terms.partners(&neg, 0b0111, 1, 64), 0b0100);
    assert_eq!(terms.partners(&neg, !0, 1, 67), 0);
}

#[test]
fn prices_on_a_shared_balance_leave_both_penalty_bounds_unchanged() {
    for (price, separate) in [(-2., false), (2., false), (-2., true), (2., true)] {
        let p = example(false, 12, false);
        let mut terms = Vec::new();

        for i in 0..5 {
            let (cols, a) = p.constraints().row(i);
            terms.extend(cols.iter().zip(a).map(|(&j, &v)| (i, j as usize, v)));
        }

        terms.extend((0..3).map(|j| (5, j, 1.)));
        let mut lower = p.row_bounds().lower().to_vec();
        let mut upper = p.row_bounds().upper().to_vec();

        lower.push(10.);
        upper.push(if separate { f64::INFINITY } else { 10. });

        if separate {
            terms.extend((0..3).map(|j| (6, j, -4.)));
            lower.push(-40.);
            upper.push(f64::INFINITY);
        }

        let mut cost = p.objective().to_vec();
        cost[..3].fill(price);

        let mut ceilings = p.var_bounds().upper().to_vec();
        ceilings[..3].fill(f64::INFINITY);

        let q = Problem::minimize(
            cost,
            Csr::from_triplets(lower.len(), 8, terms).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(vec![0.; 8], ceilings).unwrap(),
        )
        .unwrap()
        .with_offset(p.offset() - 10. * price)
        .unwrap();
        let trial = split(&q, &IDS, || false).unwrap();

        assert_eq!((trial.floor, trial.outside), (15., 17.));
        assert_eq!(trial.problem.objective(), q.objective());
        let answer = solve_milp(&q, &IDS, Settings::default(), 100).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        assert_eq!(answer.incumbent.unwrap().objective, 15.);
    }
}
