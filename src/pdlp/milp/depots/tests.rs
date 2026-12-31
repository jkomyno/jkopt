use super::*;
use crate::{Bounds, Csr};

const N: usize = 15;
const IDS: [usize; N] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14];

fn instance(seed: usize, skip: usize, blocked: bool) -> Problem {
    let mut lower = Vec::new();
    let mut upper = Vec::new();
    let mut entries = Vec::new();
    let mut i = 0;
    let mut row = |lo: f64, hi: f64, base: usize, indices: &[usize], other: &[(usize, f64)]| {
        let number = i;
        i += 1;

        if number == skip {
            return;
        }
        let scale = [-4., 1., 0.25, -1.][(number + seed) % 4];

        for &j in indices {
            entries.push((lower.len(), base + j, scale));
        }
        for &(j, a) in other {
            entries.push((lower.len(), j, scale * a));
        }
        lower.push((scale * lo).min(scale * hi));
        upper.push((scale * lo).max(scale * hi));
    };

    let inf = f64::INFINITY;

    // Each vehicle has arcs 01, 10, 02, 20, 12 and 21. Site 2
    // charges separately for each customer and once for opening.
    row(1., 1., 0, &[0, 2, 6, 8], &[]);
    row(1., 1., 0, &[1, 4, 7, 10], &[]);
    row(1., inf, 0, &[1, 3, 7, 9], &[]);
    row(1., inf, 0, &[0, 5, 6, 11], &[]);
    row(1., inf, 0, &[3, 5, 9, 11], &[]);

    for j in [0, 6] {
        row(0., 0., j, &[0, 2], &[(j + 1, -1.), (j + 3, -1.)]);
        row(0., 0., j, &[1, 4], &[(j, -1.), (j + 5, -1.)]);
        row(0., 0., j, &[3, 5], &[(j + 2, -1.), (j + 4, -1.)]);
        row(-inf, 1., j, &[2, 4], &[]);
        row(-inf, 1. + (seed % 2) as f64, j, &[0, 1, 2, 4], &[]);
        row(-inf, 1., j, &[0, 2, 3, 5], &[(12, -1.)]);
        row(-inf, 1., j, &[1, 3, 4, 5], &[(13, -1.)]);
    }

    row(-inf, 0., 0, &[12, 13], &[(14, -2.)]);

    if blocked {
        row(-inf, 0., 0, &[14], &[]);
    }

    let mut state = seed as u64 + 1;
    let maximize = seed & 2 != 0;
    let costs = (0..N)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let price = ((state >> 32) % 97) as f64;

            if maximize { -price } else { price }
        })
        .collect();

    let build = if maximize {
        Problem::maximize
    } else {
        Problem::minimize
    };

    build(
        costs,
        Csr::from_triplets(lower.len(), N, entries).unwrap(),
        Bounds::new(lower, upper).unwrap(),
        Bounds::new(vec![0.; N], vec![1.; N]).unwrap(),
    )
    .unwrap()
    .with_offset(-3.25)
    .unwrap()
}

#[test]
fn shared_fees_match_every_binary_choice_in_both_senses() {
    for seed in 0..12 {
        let p = instance(seed, NONE, false);
        let sign = p.sense().sign();
        let mut best = f64::INFINITY;

        for mask in 0..1usize << N {
            let x: [f64; N] = std::array::from_fn(|j| ((mask >> j) & 1) as f64);

            if (0..p.num_rows()).all(|i| {
                let v = p.constraints().row_dot(i, &x);
                (p.row_bounds().lower()[i]..=p.row_bounds().upper()[i]).contains(&v)
            }) {
                best = best.min(sign * p.objective_value(&x));
            }
        }

        let point = solve(&p, &IDS, || false).unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, sign * best);

        for scale in [0.125, -0.5, 16.] {
            let q = crate::pdlp::milp::units::reprice(&p, |i| {
                scale * [147., -156., -183., 128.][i % 4]
            });
            let point = solve(&q, &IDS, || false).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, sign * best);
            assert_eq!(p.objective_value(&point.x), sign * best);
        }
    }
}

#[test]
fn a_negative_opening_charge_cannot_be_ignored() {
    let mut p = instance(0, NONE, false);
    let mut costs = p.objective().to_vec();
    costs[14] = -1.;
    p.set_objective(costs).unwrap();
    assert!(solve(&p, &IDS, || false).is_none());
}

#[test]
fn a_missing_cut_or_return_limit_abandons_the_proof() {
    for skip in [2, 3, 4, 5, 8, 15] {
        assert!(
            solve(&instance(1, skip, false), &IDS, || false).is_none(),
            "missing {skip}"
        );
    }

    assert!(solve(&instance(1, NONE, true), &IDS, || false).is_none());
    let p = instance(1, NONE, false);
    assert!(solve(&p, &IDS, || true).is_none());
    assert!(solve(&p, &IDS[1..], || false).is_none());
}

#[test]
fn rejecting_an_order_preserves_cost_for_every_outside_fee_set() {
    let p = instance(1, NONE, false);
    let g = Fleet::read(&p, &|| false).unwrap();
    let mut budget = Budget {
        remaining: 100_000,
        stop: &|| false,
    };

    let mut heads = vec![0; g.size];
    let mut trips = Trips {
        model: &g,
        p: &p,
        cost: &[],
        start: 0,
        heads: &mut heads,
        options: vec![Route::default()],
    };

    let cost = |r: &Route, paid: u64| {
        r.price
            + bits(r.flags & !paid)
                .map(|k| [2, 7, 17, 1, 29, 5][k])
                .sum::<u64>()
    };

    let mut best = [[INF; 64]; 4];

    for i in 1..=240 {
        let r = Route {
            clients: 1 + i % 3,
            flags: (i * 37 % 64) as u64,
            price: (i * 17 % 43) as u64,
            ..Route::default()
        };

        for (paid, old) in best[r.clients].iter_mut().enumerate() {
            *old = (*old).min(cost(&r, paid as u64));
        }
        trips.keep(r, &mut budget).unwrap();
    }
    assert!(trips.options.len() < 120);

    for (clients, row) in best.iter().enumerate().skip(1) {
        for (paid, &value) in row.iter().enumerate() {
            let found = trips
                .options
                .iter()
                .filter(|r| r.clients == clients)
                .map(|r| cost(r, paid as u64))
                .min();
            assert_eq!(found, Some(value));
        }
    }
}

#[test]
fn recover_split_and_nested_total_prices_before_the_first_lp() {
    use crate::{MilpStatus, Settings, solve_milp};

    let original = instance(1, NONE, false);
    let best = solve(&original, &IDS, || false).unwrap();
    let m = original.num_rows();
    let inf = f64::INFINITY;

    for (split, nested) in [(true, false), (false, true), (true, true)] {
        let n = N + 1 + usize::from(nested);
        let mut terms = Vec::new();
        let mut lower = original.row_bounds().lower().to_vec();
        let mut upper = original.row_bounds().upper().to_vec();

        for i in 0..m {
            let (cols, values) = original.constraints().row(i);
            terms.extend(cols.iter().zip(values).map(|(&j, &a)| (i, j as usize, a)));
        }

        let mut define = |scale: f64, hi: f64| {
            let r = lower.len();

            for (j, &c) in original.objective().iter().enumerate() {
                if c != 0. {
                    terms.push((r, j, -scale * c));
                }
            }
            terms.push((r, N, scale));
            lower.push(0.);
            upper.push(hi);
        };

        if split {
            define(7., inf);
            define(-3., inf);
        } else {
            define(1., 0.);
        }

        if nested {
            let r = lower.len();
            terms.extend([(r, N, 2.), (r, N + 1, 1.)]);
            lower.push(4.);
            upper.push(4.);
        }

        let mut price = vec![0.; n];
        price[n - 1] = if nested { -0.5 } else { 1. };

        let mut lo = vec![0.; n];

        let mut hi = vec![1.; n];
        lo[N..].fill(-inf);
        hi[N..].fill(inf);
        let p = Problem::minimize(
            price,
            Csr::from_triplets(lower.len(), n, terms).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap()
        .with_offset(original.offset() + if nested { 2. } else { 0. })
        .unwrap();
        let result = solve_milp(&p, &IDS, Settings::default(), 1).unwrap();
        assert_eq!(
            result.status,
            MilpStatus::Optimal,
            "split {split} nested {nested}"
        );
        assert_eq!((result.nodes, result.iterations), (0, 0));
        assert_eq!(result.best_bound, Some(best.objective));
        let point = result.incumbent.unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, best.objective);
        assert_eq!(point.x.len(), n);
    }
}
