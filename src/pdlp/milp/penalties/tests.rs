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
    assert_eq!(groups::solve(&p, &IDS, || false).unwrap().objective, 19.);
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

#[test]
fn box_vertices_recover_complements_and_signs_without_an_lp() {
    for max in [false, true] {
        for flip in 0..32 {
            let p = example(max, flip, false);
            let want = 15. * p.sense().sign();
            let point = vertices::solve(&p, &IDS, || false).unwrap();
            assert_eq!(point.objective, want);
            let answer = solve_milp(&p, &IDS, Settings::default(), 1).unwrap();
            assert_eq!(answer.status, MilpStatus::Optimal);
            assert_eq!((answer.nodes, answer.iterations), (0, 0));
            assert_eq!(answer.best_bound, Some(want));
        }
    }
}

// Unless a switch pays, x dominates every other coordinate and
// their sum is at least one. Minimize x through a separate hinge.
fn fractional(d: usize) -> Problem {
    let n = 2 * d + 1;
    let mut terms = Vec::new();

    let mut rhs = vec![0.; d + 1];

    let mut cost = vec![0.; n];

    let mut high = vec![2.; n];
    rhs[0] = 1.;

    for i in 0..d {
        terms.push((0, i, 1.));

        if i != 0 {
            terms.extend([(i, 0, 1.), (i, i, -1.)]);
        }
        terms.push((i, d + i, 4.));
        cost[d + i] = 5.;
        high[d + i] = 1.;
    }
    terms.extend([(d, 0, -1.), (d, n - 1, 1.)]);
    cost[n - 1] = 1.;

    Problem::minimize(
        cost,
        Csr::from_triplets(d + 1, n, terms).unwrap(),
        Bounds::at_least(rhs).unwrap(),
        Bounds::new(vec![0.; n], high).unwrap(),
    )
    .unwrap()
}

fn shifted_steps() -> Problem {
    let mut p = fractional(2);
    // Shift the two private steps by +3 and -2. Compensate for
    // both shifts in the requirements and in the constant price.
    p.set_var_bounds(Bounds::new(vec![0., 0., 3., -2., 0.], vec![2., 2., 4., -1., 2.]).unwrap())
        .unwrap();
    p.set_row_bounds(Bounds::at_least(vec![13., -8., 0.]).unwrap())
        .unwrap();
    p.set_offset(-5.).unwrap();
    p
}

#[test]
fn signed_steps_keep_original_coordinates_and_objective() {
    let p = shifted_steps();

    for ids in [&[2, 3][..], &[3, 2, 3]] {
        let answer = solve_milp(&p, ids, Settings::default(), 1).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        assert_eq!((answer.nodes, answer.iterations), (0, 0));
        assert_eq!(answer.best_bound, Some(0.5));
        assert_eq!(answer.gap, Some(0.));
        assert!(
            answer
                .first_incumbent_time
                .is_some_and(|t| t <= answer.solve_time)
        );
        let point = answer.incumbent.unwrap();
        assert_eq!(point.x, [0.5, 0.5, 3., -2., 0.5]);
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, 0.5);
    }
}

#[test]
fn shifted_steps_obey_validation_and_budgets_before_search() {
    use crate::MilpError;
    let p = shifted_steps();
    let ids = &[2, 3];
    assert!(vertices::solve(&p, &[2, 3, 5], || false).is_none());
    assert!(matches!(
        solve_milp(&p, &[2, 3, 5], Settings::default(), 1),
        Err(MilpError::InvalidColumn(5))
    ));
    assert!(matches!(
        solve_milp(
            &p,
            ids,
            Settings {
                tolerance: 1.,
                ..Settings::default()
            },
            1
        ),
        Err(MilpError::InvalidTolerance)
    ));
    assert!(matches!(
        solve_milp(
            &p,
            ids,
            Settings {
                check_every: 0,
                ..Settings::default()
            },
            1
        ),
        Err(MilpError::Relaxation(_))
    ));

    for (settings, limit, status) in [
        (Settings::default(), 0, MilpStatus::NodeLimit),
        (
            Settings {
                iteration_limit: 0,
                ..Settings::default()
            },
            1,
            MilpStatus::IterationLimit,
        ),
        (
            Settings {
                time_limit: Some(std::time::Duration::ZERO),
                ..Settings::default()
            },
            1,
            MilpStatus::TimeLimit,
        ),
    ] {
        let answer = solve_milp(&p, ids, settings, limit).unwrap();
        assert_eq!(answer.status, status);
        assert!(answer.incumbent.is_none());
    }
}

#[test]
fn fractions_on_box_intersections_are_never_rounded_into_a_proof() {
    let p = fractional(2);
    let point = vertices::solve(&p, &[2, 3], || false).unwrap();
    assert_eq!(point.objective, 0.5);
    assert_eq!(point.violation, 0.);
    assert!(vertices::solve(&fractional(3), &[3, 4, 5], || false).is_none());
}

#[test]
fn exact_signed_row_limits_move_the_minimizing_vertex() {
    let p = fractional(2);
    let restrict = |rhs| {
        let (a, b) = super::super::extend_upper(&p, 1, [([0], [-3.], rhs)].into_iter()).unwrap();
        p.with_linear_rows(a, b).unwrap()
    };
    let point = vertices::solve(&restrict(-3.), &[2, 3], || false).unwrap();
    assert_eq!(point.x[0], 1.);
    assert_eq!(point.objective, 1.);
    assert_eq!(point.violation, 0.);
    assert!(vertices::solve(&restrict(-2.), &[2, 3], || false).is_none());
    assert!(vertices::solve(&restrict(-9.), &[2, 3], || false).is_none());
}

#[test]
fn reject_unsupported_or_interrupted_vertex_searches() {
    let mut p = example(false, 5, false);
    assert!(vertices::solve(&p, &IDS, || true).is_none());
    let (a, b) = super::super::extend_upper(&p, 2, [([0, 1], [1., 1.], 0.)].into_iter()).unwrap();
    let coupled = p.with_linear_rows(a, b).unwrap();
    assert!(vertices::solve(&coupled, &IDS, || false).is_none());
    assert!(vertices::solve(&p, &[0, 4, 5, 6, 7], || false).is_none());
    let mut c = p.objective().to_vec();
    c[3] = 0.1;
    p.set_objective(c).unwrap();
    assert!(vertices::solve(&p, &IDS, || false).is_none());

    // Reusing a priced column in two rows leaves another unused.
    let mut p = fractional(2);
    let a = Csr::from_triplets(
        3,
        5,
        [
            (0, 0, 1.),
            (0, 1, 1.),
            (0, 2, 4.),
            (1, 0, 1.),
            (1, 1, -1.),
            (1, 2, 4.),
            (2, 0, -1.),
            (2, 4, 1.),
        ],
    )
    .unwrap();
    p = p.with_linear_rows(a, p.row_bounds().clone()).unwrap();
    assert!(vertices::solve(&p, &[2, 3], || false).is_none());
}

#[test]
fn matching_the_cover_requires_a_feasible_point_in_every_original_row() {
    for flip in 0..32 {
        let p = example(flip & 1 != 0, flip, false);
        let point = groups::solve(&p, &IDS, || false).unwrap();
        assert_eq!(point.objective, 15. * p.sense().sign());
        assert_eq!(point.violation, 0.);
        assert!(groups::solve(&p, &IDS, || true).is_none());
    }

    let mut p = example(false, 0, false);
    let mut cost = p.objective().to_vec();
    cost[0] = 1.;
    p.set_objective(cost).unwrap();
    assert!(groups::solve(&p, &IDS, || false).is_none());
}

#[test]
fn an_irreducible_four_row_conflict_requires_one_payment() {
    let ids = [5, 6, 7, 8];
    let mut entries = Vec::new();

    for (i, pair) in [[0, 1], [2, 3], [0, 2], [1, 3]].into_iter().enumerate() {
        let sign = if i < 2 { 1. } else { -1. };

        for j in pair {
            entries.push((i, j, sign));
        }
        entries.extend([(i, 4, -sign), (i, ids[i], 16.)]);
    }
    let matrix = Csr::from_triplets(4, 9, entries).unwrap();
    let rows = Bounds::at_least(vec![1.; 4]).unwrap();

    for cheap in 0..4 {
        let mut cost = vec![0.; 9];
        cost[5..].fill(3.5);
        cost[ids[cheap]] = 0.75;
        let mut hi = vec![1.; 9];
        hi[..5].fill(5.);
        let vars = Bounds::new(vec![0.; 9], hi).unwrap();
        let p = Problem::minimize(cost, matrix.clone(), rows.clone(), vars).unwrap();
        let point = groups::solve(&p, &ids, || false).unwrap();
        assert_eq!(point.objective, 0.75);
        assert_eq!(point.x[ids[cheap]], 1.);
        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.best_bound, Some(0.75));
        assert_eq!(result.nodes, 0);
    }

    // Both negative rows have capacity at most 1 - 2 * 0.25.
    // These two payments suffice with unit scores and threshold 1.
    let mut low = vec![0.; 9];
    low[..5].fill(0.25);
    let vars = Bounds::new(low, vec![1.; 9]).unwrap();
    let cost = vec![0., 0., 0., 0., 0., 1., 3., 5., 4.];
    let p = Problem::minimize(cost, matrix, rows, vars).unwrap();
    let point = groups::solve(&p, &ids, || false).unwrap();
    assert_eq!(point.objective, 9.);
    assert_eq!(&point.x[5..], &[0., 0., 1., 1.]);
}

#[test]
fn copies_and_extra_inequalities_are_checked_on_the_lifted_point() {
    let source = example(false, 13, false);
    let mut entries = Vec::new();
    let mut lo = Vec::new();
    let mut hi = Vec::new();

    for (k, i) in [2, 0, 2, 1, 1, 4, 0, 3].into_iter().enumerate() {
        let (cols, a) = source.constraints().row(i);
        let factor = if k % 2 == 0 { 3. } else { -2. };
        entries.extend(
            cols.iter()
                .zip(a)
                .map(|(&j, &v)| (k, j as usize, factor * v)),
        );
        let b = source.row_bounds().lower()[i] * factor;
        lo.push(if factor > 0. { b } else { f64::NEG_INFINITY });
        hi.push(if factor > 0. { f64::INFINITY } else { b });
    }

    entries.push((8, 0, 1.));
    lo.push(f64::NEG_INFINITY);
    hi.push(10.);
    let p = source
        .with_linear_rows(
            Csr::from_triplets(9, 8, entries).unwrap(),
            Bounds::new(lo.clone(), hi.clone()).unwrap(),
        )
        .unwrap();
    assert_eq!(groups::solve(&p, &IDS, || false).unwrap().objective, 15.);
    assert_eq!(vertices::solve(&p, &IDS, || false).unwrap().objective, 15.);
    let mut q = p;
    hi[8] = 0.;
    q.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
    assert_eq!(groups::solve(&q, &IDS, || false).unwrap().objective, 19.);
    assert_eq!(vertices::solve(&q, &IDS, || false).unwrap().objective, 19.);
    let result = solve_milp(&q, &IDS, Settings::default(), 100).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().objective, 19.);
}

#[test]
fn the_restricted_lp_gets_conditional_edges_in_the_original_coordinates() {
    // When the first two requirements hold, at least one of the
    // next two must pay. The last row is forced by the first alone.
    let ids = [5, 6, 7, 8, 9];

    for flip in 0..32 {
        let mut terms = Vec::new();
        let mut rhs = Vec::new();
        let mut c = vec![0., 0., 0., 0., 0., 20., 10., 1., 2., 3.];
        let mut offset = 0.;

        for (i, pair) in [[0, 1], [2, 3], [0, 2], [1, 3], [0, 1]]
            .into_iter()
            .enumerate()
        {
            let sign = if i < 2 { 1. } else { -1. };
            terms.extend(pair.map(|j| (i, j, sign)));
            terms.push((i, 4, -sign));
            let reverse = flip & (1 << i) != 0;

            if reverse {
                offset += c[ids[i]];
                c[ids[i]] *= -1.;
            }
            terms.push((i, ids[i], if reverse { -16. } else { 16. }));
            rhs.push(if reverse { -15. } else { 1. });
        }

        let mut hi = vec![1.; 10];
        hi[..5].fill(5.);
        let p = Problem::minimize(
            c,
            Csr::from_triplets(5, 10, terms).unwrap(),
            Bounds::at_least(rhs).unwrap(),
            Bounds::new(vec![0.; 10], hi).unwrap(),
        )
        .unwrap()
        .with_offset(offset)
        .unwrap();
        let split = split(&p, &ids, || false).unwrap();
        assert_eq!(split.floor, 4.);
        assert_eq!(split.outside, 13.);
        let q = &split.problem;
        assert_eq!(q.num_rows(), 6);
        assert_eq!(p.num_rows(), 5);
        let (cols, a) = q.constraints().row(5);
        assert_eq!(cols, [7, 8]);
        assert_eq!(q.row_bounds().lower()[5], f64::NEG_INFINITY);

        for pay in 0..4 {
            let raw = |i: usize| f64::from((pay & (1 << i) != 0) != (flip & (4 << i) != 0));
            let hit = a[0] * raw(0) + a[1] * raw(1) <= q.row_bounds().upper()[5];
            assert_eq!(hit, pay != 0);
        }

        let exact = solve_milp(q, &ids, Settings::default(), 100).unwrap();
        assert_eq!(exact.status, MilpStatus::Optimal);
        assert_eq!(exact.incumbent.unwrap().objective, 4.);
    }
}

#[test]
fn scattered_requirements_admit_zero_margins_and_independent_limits() {
    // x >= 1, y >= x, z >= y + 1 and t >= z + 1 are impossible
    // in the two-unit box. Releasing just y >= x restores feasibility.
    let ids = [5, 6, 7, 8];
    let mut entries = vec![(4, 4, 1.)];

    for i in 0..4 {
        entries.extend([(i, i, 1.), (i, 5 + i, 4.)]);

        if i != 0 {
            entries.push((i, i - 1, -1.));
        }
    }

    let mut hi = vec![1.; 9];
    hi[..5].fill(2.);
    let p = Problem::minimize(
        vec![0., 0., 0., 0., 0., 5., 1., 3., 4.],
        Csr::from_triplets(5, 9, entries).unwrap(),
        Bounds::at_least(vec![1., 0., 1., 1., 2.]).unwrap(),
        Bounds::new(vec![0.; 9], hi).unwrap(),
    )
    .unwrap();
    assert!(split(&p, &ids, || false).is_none());
    let point = groups::solve(&p, &ids, || false).unwrap();
    assert_eq!(point.objective, 1.);
    assert_eq!(point.x[4], 2.);
    assert_eq!(point.x[6], 1.);
    assert_eq!(point.violation, 0.);
}

#[test]
fn opposing_nonstrict_rows_need_no_payment_at_equality() {
    let mut p = example(false, 0, false);
    p.set_row_bounds(Bounds::at_least(vec![0.; 5]).unwrap())
        .unwrap();
    let point = groups::solve(&p, &IDS, || false).unwrap();
    assert_eq!(point.objective, 11.);
    assert_eq!(&point.x[3..], &[0.; 5]);
    assert!(split(&p, &IDS, || false).is_none());
}
