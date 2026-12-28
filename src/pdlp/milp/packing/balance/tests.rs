use super::*;
use crate::{Bounds, Csr, pdlp::milp::random_index};

fn sample(seed: u64, mirror: bool) -> (Problem, Vec<usize>, Option<f64>) {
    let mut draw = random_index(seed);
    let m = 1 + draw(4);
    let n = m + 3 + draw(6);
    let mut a = vec![vec![0_i32; n]; m];

    let mut rhs = vec![0; m];

    let mut prices = vec![0.; n];

    let mut upper = vec![1.; n];
    let planted = draw(1 << n);

    for (i, row) in a.iter_mut().enumerate() {
        row[i] = 1;

        for v in &mut row[m..] {
            *v = draw(13) as i32 - 5;
        }

        rhs[i] = row
            .iter()
            .enumerate()
            .filter(|(j, _)| planted >> j & 1 != 0)
            .map(|(_, &v)| v)
            .sum();
    }

    if !mirror {
        let min = draw(m);

        for i in 0..m {
            prices.push(if i == min { 1. } else { 1. + draw(4) as f64 });
            upper.push(f64::INFINITY);
        }

        if !seed.is_multiple_of(3) {
            rhs[min] += 1;
        }
    }

    let mut best = f64::INFINITY;

    'assignment: for mask in 0..1 << n {
        let mut cost = 0.;

        for (i, row) in a.iter().enumerate() {
            let used: i32 = row
                .iter()
                .enumerate()
                .filter(|(j, _)| mask >> j & 1 != 0)
                .map(|(_, &v)| v)
                .sum();

            let missing = rhs[i] - used;

            if missing < 0 || (mirror && missing != 0) {
                continue 'assignment;
            }
            if !mirror {
                cost += f64::from(missing) * prices[n + i];
            }
        }

        best = best.min(cost);
    }

    let mut entries = Vec::new();
    let mut lo = Vec::new();
    let mut hi = Vec::new();

    for (i, row) in a.iter().enumerate() {
        let sign = if draw(2) == 0 { -1. } else { 1. };
        let signs = if mirror {
            vec![-sign, sign]
        } else {
            vec![sign]
        };

        for s in signs {
            let k = lo.len();

            for (j, &v) in row.iter().enumerate() {
                if v != 0 {
                    entries.push((k, j, s * f64::from(v)));
                }
            }
            if !mirror {
                entries.push((k, n + i, s));
            }

            lo.push(s * f64::from(rhs[i]));
            hi.push(if mirror {
                f64::INFINITY
            } else {
                s * f64::from(rhs[i])
            });
        }
    }

    let mut ids: Vec<_> = (0..n).rev().collect();

    if mirror {
        // A priced indicator forced to zero by its own row.
        ids.push(n);
        prices.push(2.);
        upper.push(1.);
        entries.push((lo.len(), n, 1.));
        lo.push(f64::NEG_INFINITY);
        hi.push(0.);
    } else {
        // A zero-width continuous column with negative price.
        entries.push((0, prices.len(), 1.));
        upper.push(0.);
        prices.push(-1.);
    }
    let size = prices.len();
    let problem = Problem::minimize(
        prices,
        Csr::from_triplets(lo.len(), size, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; size], upper).unwrap(),
    )
    .unwrap();

    (problem, ids, best.is_finite().then_some(best))
}

#[test]
fn signed_balances_match_all_binary_assignments() {
    let mut positive = 0;

    for seed in 1..=384 {
        for mirror in [false, true] {
            let (p, ids, best) = sample(7919 * seed, mirror);
            let model = Allocation::read(&p, &ids).unwrap();
            let mask = balanced(&model, &p, &|| false).unwrap();
            let mut shortfall = 0.;

            for r in &model.rows {
                let delivered: i32 = r.a[..model.n]
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| mask >> j & 1 != 0)
                    .map(|(_, &v)| v)
                    .sum();

                if let Some(j) = r.slack {
                    assert!(r.rhs >= delivered);
                    shortfall += f64::from(r.rhs - delivered) * p.objective()[j];
                } else {
                    assert_eq!(r.rhs, delivered);
                }
            }
            assert_eq!(Some(shortfall), best);
            let answer = solve(&p, &ids, || false);
            assert_eq!(
                answer.as_ref().map(|r| r.objective),
                best,
                "seed {seed}, mirror {mirror}"
            );
            assert_eq!(answer.unwrap().violation, 0.);
            positive += usize::from(best == Some(1.));
        }
    }
    assert!(positive > 50, "{positive} positive optima");
}

#[test]
fn incomplete_search_never_justifies_a_positive_shortfall() {
    let (p, ids, _) = (1..=192)
        .map(|i| sample(i * 7919, false))
        .find(|x| x.2 == Some(1.))
        .unwrap();
    assert!(solve(&p, &ids, || true).is_none());
    let model = Allocation::read(&p, &ids).unwrap();
    let frame = frame::Frame::build(&model, &|| false).unwrap();
    let calls = std::cell::Cell::new(0);
    let cancel = || calls.replace(calls.get() + 1) > 0;
    assert!(search::attempt(&model, &frame, 0..model.rows.len(), &cancel).is_none());
    assert_eq!(calls.get(), 2);
}

#[test]
fn reject_unpaired_inequalities_and_fractional_loads() {
    let bounds = Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap();

    for (v, hi) in [(0.5, 1.), (1., f64::INFINITY)] {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(1, 3, [(0, 0, v), (0, 1, 1.), (0, 2, 2.)]).unwrap(),
            Bounds::new(vec![1.], vec![hi]).unwrap(),
            bounds.clone(),
        )
        .unwrap();
        assert!(Allocation::read(&p, &[0, 1, 2]).is_none());
    }
}

#[test]
fn no_certificate_for_a_singular_or_unrepresentable_frame() {
    let (p, ids, _) = sample(302, false);
    let mut m = Allocation::read(&p, &ids).unwrap();
    m.rows[0].a = [0; MAX];
    assert!(frame::Frame::build(&m, &|| false).is_none());
}
