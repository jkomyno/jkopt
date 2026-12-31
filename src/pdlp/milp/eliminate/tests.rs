use super::*;
use crate::{Bounds, Csr};

fn example(seed: usize) -> Problem {
    let mut draw = super::super::random_index(seed as u64 + 30779);
    let mut signed = || [-4., -1., 2., 3., 5.][draw(5)];
    let prices: Vec<_> = (0..5).map(|_| signed()).collect();
    let mut rows = vec![];
    let mut lower = vec![];
    let mut upper = vec![];
    let maximize = seed.is_multiple_of(2);

    // Two triples share an edge. A real variable has two different
    // affine bounds on that edge. Every finite endpoint is integral.
    for (i, js) in [[0, 1, 2], [0, 2, 3], [0, 2, 4], [0, 2, 4]]
        .into_iter()
        .enumerate()
    {
        let scale = [0.25, -7., 1., -0.125][(seed + i) % 4];
        let mut v = [signed(), signed(), signed()];

        if i >= 2 {
            v[2] = if i == 2 { 1. } else { -1. };
        }
        for (j, a) in js.into_iter().zip(v) {
            rows.push((i, j, a * scale));
        }

        let rhs = signed() * scale;
        lower.push(if scale < 0. { rhs } else { f64::NEG_INFINITY });
        upper.push(if scale < 0. { f64::INFINITY } else { rhs });
    }

    if !seed.is_multiple_of(3) {
        let scale = if seed % 4 < 2 { -0.5 } else { 3. };
        let rhs = signed() * scale;
        rows.extend(prices.iter().enumerate().map(|(j, &p)| (4, j, p * scale)));
        let cap = (scale > 0.) != maximize;
        lower.push(if cap { f64::NEG_INFINITY } else { rhs });
        upper.push(if cap { rhs } else { f64::INFINITY });
    }

    let build = if maximize {
        Problem::maximize
    } else {
        Problem::minimize
    };

    build(
        prices,
        Csr::from_triplets(lower.len(), 5, rows).unwrap(),
        Bounds::new(lower, upper).unwrap(),
        Bounds::new(vec![-1., -1., -1., -1., -2.], vec![2.; 5]).unwrap(),
    )
    .unwrap()
    .with_offset(-3.)
    .unwrap()
}

fn enumerate(p: &Problem) -> Option<f64> {
    let mut best: Option<f64> = None;

    'assignment: for code in 0..1280 {
        let mut value = code;
        let mut x = [0.; 5];

        for v in &mut x[..4] {
            *v = f64::from(value % 4) - 1.;
            value /= 4;
        }
        x[4] = f64::from(value) - 2.;
        let vars = p.var_bounds();

        if x.iter()
            .enumerate()
            .any(|(j, &v)| v < vars.lower()[j] || v > vars.upper()[j])
        {
            continue;
        }

        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);
            let sum = cols
                .iter()
                .zip(a)
                .map(|(&j, &w)| w * x[j as usize])
                .sum::<f64>();

            if sum < p.row_bounds().lower()[i] || sum > p.row_bounds().upper()[i] {
                continue 'assignment;
            }
        }

        let cost = p.offset() + p.objective().iter().zip(x).map(|(w, v)| w * v).sum::<f64>();

        if best.is_none_or(|b| p.sense().sign() * (cost - b) < 0.) {
            best = Some(cost);
        }
    }

    best
}

#[test]
fn signed_overlapping_groups_match_exhaustive_search() {
    let mut counts = [0; 2];

    for seed in 0..384 {
        let p = example(seed);
        let got = match solve(&p, &[0, 1, 2, 3], || false).expect("within the work budget") {
            Proof::Optimal(point) => {
                assert_eq!(point.violation, 0.);
                Some(point.objective)
            }
            Proof::Empty => None,
        };
        assert_eq!(got, enumerate(&p), "case {seed}");
        counts[usize::from(got.is_some())] += 1;
    }
    assert!(counts.into_iter().all(|n| n > 50));
}

fn chain(n: usize, limit: f64) -> Problem {
    let rows = (0..n - 1).flat_map(|i| [(i, i, 1.), (i, i + 1, -1.)]);
    Problem::minimize(
        vec![-1.; n],
        Csr::from_triplets(n - 1, n, rows).unwrap(),
        Bounds::new(vec![f64::NEG_INFINITY; n - 1], vec![0.; n - 1]).unwrap(),
        Bounds::new(vec![0.; n], vec![limit; n]).unwrap(),
    )
    .unwrap()
}

#[test]
fn reconstructs_a_full_chain_and_honors_stops() {
    let p = chain(MAX, 3.);
    let ids: Vec<_> = (0..MAX).collect();
    let Some(Proof::Optimal(point)) = solve(&p, &ids, || false) else {
        panic!("expected a finite chain")
    };
    assert_eq!(point.x, vec![3.; MAX]);
    let calls = std::cell::Cell::new(0);
    assert!(
        solve(&p, &ids, || {
            calls.set(calls.get() + 1);
            calls.get() > 2
        })
        .is_none()
    );
    // The full table fits, but traversing all transitions exceeds
    // the local work limit. A partial solution proves nothing.
    assert!(solve(&chain(MAX, 127.), &ids, || false).is_none());
    assert!(solve(&chain(3, 128.), &[0, 1, 2], || false).is_none());
    assert!(solve(&chain(MAX + 1, 3.), &ids, || false).is_none());
}

#[test]
fn rejects_wide_or_unrelated_rows_and_nonintegral_continuous_endpoints() {
    let ids = &[0, 1, 2, 3];
    let row = |v: [f64; 4], rhs: f64| {
        Problem::minimize(
            vec![1.; 4],
            Csr::from_triplets(1, 4, v.into_iter().enumerate().map(|(j, w)| (0, j, w))).unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY], vec![rhs]).unwrap(),
            Bounds::new(vec![-1.; 4], vec![3.; 4]).unwrap(),
        )
        .unwrap()
    };
    assert!(solve(&row([1., 1., 1., 2.], 4.), ids, || false).is_none());
    // Division gives a rounded ten but the binary input 0.1 times ten
    // is not exactly one.
    assert!(solve(&row([1., 0., 0., 0.1], 1.), &ids[..3], || false).is_none());
    assert!(solve(&row([1., 0., 0., -2.], 1.), &ids[..3], || false).is_none());
    assert!(solve(&row([1., 0., 1., -1.], 0.), &ids[..2], || false).is_none());
    let edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    let rows = edges
        .into_iter()
        .enumerate()
        .flat_map(|(i, (j, k))| [(i, j, 1.), (i, k, -1.)]);

    let dense = Problem::minimize(
        vec![1.; 4],
        Csr::from_triplets(6, 4, rows).unwrap(),
        Bounds::new(vec![0.; 6], vec![2.; 6]).unwrap(),
        Bounds::new(vec![-1.; 4], vec![3.; 4]).unwrap(),
    )
    .unwrap();
    assert!(solve(&dense, ids, || false).is_none());
}

#[test]
fn rounding_a_signed_row_only_relaxes_it_and_the_witness_must_still_pass() {
    // At this precision, distinct faces can coincide in the compiled
    // row. Compare every interval to exact arithmetic in the input units.
    let mut draw = super::super::random_index(48152);
    let mut solved = 0;

    for seed in 0..512 {
        let mut weight = || {
            let base = (draw(4) as i64 + 1) << 40;
            let v = base + draw(1024) as i64;

            if draw(2) == 0 { v } else { -v }
        };
        let w = [weight(), weight(), weight()];
        let point = [draw(4) as i64 - 2, draw(4) as i64 - 2, draw(4) as i64 - 2];
        let dot = |[x, y, z]: [i64; 3]| w[0] * x + w[1] * y + w[2] * z;
        let rhs = dot(point) + i64::from(seed % 3) - 1;
        let scale = 2f64.powi((seed % 17 - 8) * 80);
        let p = Problem::minimize(
            vec![-2., 3., 1.],
            Csr::from_triplets(
                1,
                3,
                w.into_iter()
                    .enumerate()
                    .map(|(j, a)| (0, j, a as f64 * scale)),
            )
            .unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY], vec![rhs as f64 * scale]).unwrap(),
            Bounds::new(vec![-2.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2];
        let mut plan = Plan::new(&p);
        plan.prepare(&ids).unwrap();
        let pivot = plan.order[0];
        let mut best = None;
        let mut values = [0; MAX + 1];

        for code in 0..64 {
            let [x, y, z] = [code % 4 - 2, (code / 4) % 4 - 2, code / 16 - 2];

            if dot([x, y, z]) > rhs {
                continue;
            }
            values[..3].copy_from_slice(&[x, y, z]);
            let (lo, hi) = plan.range(pivot, &values);
            assert!((lo..=hi).contains(&values[pivot]));
            let cost = -2 * x + 3 * y + z;
            best = Some(best.map_or(cost, |v: i64| v.min(cost)));
        }

        match plan.solve(&ids, &|| false) {
            Some(Proof::Empty) => assert!(best.is_none()),
            Some(Proof::Optimal(pt)) => {
                let x = std::array::from_fn(|j| pt.x[j] as i64);
                assert!(dot(x) <= rhs);
                assert_eq!(Some(pt.objective as i64), best);
                solved += 1;
            }
            None => {}
        }
    }
    assert!(solved > 250 && solved < 512);
}

#[test]
fn shared_root_evaluates_each_leaf_without_storing_a_table() {
    let n = 24;
    let mut cost = vec![1.; n + 1];
    cost[n] = -2.;
    let rows = (0..n).flat_map(|i| [(i, i, 1.), (i, n, -1.)]);
    let p = Problem::minimize(
        cost,
        Csr::from_triplets(n, n + 1, rows).unwrap(),
        Bounds::new(vec![0.; n], vec![f64::INFINITY; n]).unwrap(),
        Bounds::new(vec![-5.; n + 1], vec![122.; n + 1]).unwrap(),
    )
    .unwrap();

    let ids = (0..=n).collect::<Vec<_>>();
    let mut plan = Plan::new(&p);
    plan.prepare(&ids).unwrap();
    assert_eq!(plan.size, 0);
    let Some(Proof::Optimal(point)) = plan.solve(&ids, &|| false) else {
        panic!("expected a finite star")
    };
    assert_eq!(point.x, vec![-5.; n + 1]);
    assert_eq!(point.objective, -110.);
}

#[test]
fn different_fixed_prices_in_cutoffs_match_full_enumeration() {
    // Drop no term from the input. Fix the first decision by its box
    // and transfer an unrelated half-unit of price to that coordinate.
    let mut counts = [0usize; 2];
    let ids = [0, 1, 2, 3];

    for seed in 0..192 {
        let mut p = example(seed);
        let mut upper = p.var_bounds().upper().to_vec();
        upper[0] = -1.;
        p.set_var_bounds(Bounds::new(p.var_bounds().lower().to_vec(), upper).unwrap())
            .unwrap();
        let mut c = p.objective().to_vec();

        for v in &mut c {
            *v /= 4.;
        }
        c[0] += 0.5;
        p.set_objective(c).unwrap();
        let p = p.with_offset(1.125).unwrap();
        let expected = enumerate(&p);
        let got = match solve(&p, &ids, || false).unwrap() {
            Proof::Optimal(point) => Some(point.objective),
            Proof::Empty => None,
        };
        assert_eq!(got, expected, "seed {seed}");
        counts[usize::from(got.is_some())] += 1;
    }
    assert!(counts.into_iter().all(|n| n > 20));
}

// Two balances meet at column 1. The last column is fixed and its
// budget coefficient differs from the direct objective coefficient.
fn balanced(maximize: bool, scale: f64, rhs: f64, first: f64) -> Problem {
    let mut entries = vec![(0, 0, 1.), (0, 1, 1.), (0, 4, -1.), (1, 1, 1.), (1, 2, 1.)];

    for (j, a) in [first, 2., 1., -2., 7.].into_iter().enumerate() {
        entries.push((2, j, a * scale));
    }

    let build = if maximize {
        Problem::maximize
    } else {
        Problem::minimize
    };
    let (lo, hi) = if maximize == (scale > 0.) {
        (rhs * scale, f64::INFINITY)
    } else {
        (f64::NEG_INFINITY, rhs * scale)
    };

    build(
        vec![3., 2., 1., -2., 4.],
        Csr::from_triplets(3, 5, entries).unwrap(),
        Bounds::new(vec![2., 1., lo], vec![2., 1., hi]).unwrap(),
        Bounds::new(vec![-1., -1., -1., -1., 1.], vec![2., 2., 2., 2., 1.]).unwrap(),
    )
    .unwrap()
    .with_offset(-1.125)
    .unwrap()
}

#[test]
fn transfer_cutoffs_through_equalities_in_both_senses() {
    let mut counts = [0; 2];

    for maximize in [false, true] {
        for scale in [-0.5, 2.] {
            for rhs in [4.5, 9., 11.25, 15., 21.] {
                let base = balanced(maximize, scale, rhs, 3.);
                let expected = enumerate(&base);

                for a in [-2.5, 0., 1.25] {
                    for b in [-3.25, 0., 2.] {
                        let p = units::reprice(&base, |i| [a, b][i]);
                        let result = solve(&p, &[0, 1, 2, 3], || false).unwrap();
                        let got = match result {
                            Proof::Empty => None,
                            Proof::Optimal(pt) => {
                                assert_eq!(pt.violation, 0.);
                                assert_eq!(pt.objective, base.objective_value(&pt.x));
                                Some(pt.objective)
                            }
                        };
                        assert_eq!(got, expected);
                        counts[usize::from(got.is_some())] += 1;
                    }
                }
            }
        }
    }
    assert!(counts.into_iter().all(|count| count > 20));
}

#[test]
fn reject_almost_proportional_cutoffs_after_transfers() {
    for v in [3.125, 3f64.next_up(), 3f64.next_down()] {
        let p = units::reprice(&balanced(false, 2., 10., v), |i| [-2.5, 0.25][i]);
        assert!(solve(&p, &[0, 1, 2, 3], || false).is_none());
    }
}
