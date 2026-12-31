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
