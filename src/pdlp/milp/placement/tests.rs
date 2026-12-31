use super::*;
use crate::{Bounds, Csr};

#[test]
fn signed_rounding_prices_bound_every_subset_within_the_slack() {
    for s in 0..=9 {
        for d in s + 1..=16 {
            for a in 1..=20 {
                for b in 1..=20 {
                    let demand = charge(a, d, s) + charge(b, d, s);

                    for c in 1..=20 {
                        for e in 1..=20 {
                            if u32::from(a) + u32::from(b) <= u32::from(c) + u32::from(e) + s {
                                assert!(demand <= credit(c, d, s) + credit(e, d, s));
                            }
                        }
                    }
                }
            }
        }
    }
}

fn model(mut state: u32, shared: bool) -> (Problem, Vec<usize>) {
    let maximize = state & 1 == 0;
    let mut draw = |n: u32| {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        (state >> 8) % n
    };
    let m = 2 + 2 * usize::from(shared) + draw(5) as usize;
    let n = 4 + draw(6) as usize;

    let mut rhs = vec![0.; m];
    let mut entries = Vec::new();
    let mut costs = Vec::new();

    for j in 0..n {
        let i = draw(m as u32) as usize;
        let k = (i + 1 + draw(m as u32 - 1) as usize) % m;
        let a = f64::from(1 + draw(12));
        let b = f64::from(1 + draw(12));
        let chosen = draw(2) == 1;

        if chosen {
            rhs[i] -= a;
            rhs[k] += b;
        }

        costs.push(f64::from(draw(25)) - 12.);
        entries.extend([(i, j, -a), (k, j, b)]);

        if shared {
            for q in (0..m)
                .filter(|&r| r != i && r != k)
                .take(1 + draw(2) as usize)
            {
                let w = f64::from(1 + draw(14)) * if draw(2) == 0 { -1. } else { 1. };

                if chosen {
                    rhs[q] += w;
                }

                entries.push((q, j, w));
            }
        }
    }

    let mut lo = vec![f64::NEG_INFINITY; m];

    for (i, b) in rhs.iter_mut().enumerate() {
        *b += f64::from(draw(4));

        if draw(2) == 1 {
            lo[i] = -*b;
            *b = f64::INFINITY;

            for (r, _, a) in &mut entries {
                if *r == i {
                    *a = -*a;
                }
            }
        }
    }

    let build = if maximize {
        Problem::maximize
    } else {
        Problem::minimize
    };

    let p = build(
        costs,
        Csr::from_triplets(m, n, entries).unwrap(),
        Bounds::new(lo, rhs).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap();

    (p, (0..n).rev().collect())
}

#[test]
fn prices_never_prove_an_inferior_assignment() {
    let mut found = 0;
    let mut rejected = 0;
    let mut checked = 0;

    for seed in 0..384 {
        let (p, ids) = model(seed, seed >= 192);
        let sign = p.sense().sign();
        let mut feasible = Vec::new();
        let mut optimum = f64::INFINITY;

        for mask in 0..1 << ids.len() {
            let x = (0..ids.len())
                .map(|j| f64::from(mask >> j & 1))
                .collect::<Vec<_>>();

            let b = p.row_bounds();

            if (0..p.num_rows()).any(|i| {
                let v = p.constraints().row_dot(i, &x);
                v < b.lower()[i] || v > b.upper()[i]
            }) {
                continue;
            }

            let cost = sign
                * p.objective()
                    .iter()
                    .zip(&x)
                    .map(|(a, v)| a * v)
                    .sum::<f64>();
            optimum = optimum.min(cost);
            feasible.push((cost, mask));
        }
        assert!(optimum.is_finite());

        if let Some(point) = solve(&p, &ids, || false) {
            assert_eq!(point.violation, 0.);
            assert_eq!(sign * point.objective, optimum);
            found += 1;
        }
        let mut slack = vec![0; p.num_rows()];

        let mut jobs = vec![Change::default(); ids.len()];
        let extra = read(&p, &mut slack, &mut jobs).unwrap();

        // Use the entire price range, including prices that push
        // the search away from the least expensive assignment. Each
        // successful restricted solve must still be globally optimal.
        for price in [0, SCALE / 3, SCALE, LIMIT] {
            let prices: Vec<_> = (0..p.num_rows())
                .map(|i| if i % 3 == 0 { price / 2 } else { price })
                .collect();

            let mut rows = slack.clone();
            let mut trial = jobs.clone();

            for size in 0..=ids.len() {
                let proof =
                    choices::restricted(size, &mut trial, &mut rows, &extra, &prices, &|| false);

                if proof.is_some() {
                    let x = trial.iter().map(|j| f64::from(j.selected)).collect();
                    let point = candidate(&p, x, &ids, 0.).unwrap();
                    assert_eq!(sign * point.objective, optimum);
                } else {
                    assert!(size < ids.len());
                }
            }
        }

        if !extra.is_empty() {
            continue;
        }

        let mut proposal = jobs.clone();
        let mut room = slack.clone();

        if assign(&p, &mut proposal, &mut room, &|| false).is_some()
            && proves(&p, &proposal, &room, &|| false).is_some()
        {
            let value = p
                .objective()
                .iter()
                .zip(&proposal)
                .map(|(c, job)| if job.selected { *c } else { 0. })
                .sum::<f64>();
            assert_eq!(sign * value, optimum);
        }

        for (cost, mask) in feasible {
            let mut s = slack.clone();
            let mut changes = jobs.clone();

            for (j, mv) in changes.iter_mut().enumerate() {
                if mask >> j & 1 == 1 {
                    mv.flip(&mut s, &[]);
                }
            }
            assert!(s.iter().all(|&v| v >= 0));

            if proves(&p, &changes, &s, &|| false).is_some() {
                assert_eq!(cost, optimum);
                checked += 1;
            } else if cost > optimum {
                rejected += 1;
            }
        }
    }
    assert_eq!(found, 384);
    assert!(checked > 20 && rejected > 100);
}

#[test]
fn every_decision_needs_one_end_of_each_sign_and_exact_data() {
    let (p, ids) = model(9, false);
    assert!(solve(&p, &ids, || true).is_none());
    assert!(solve(&p, &ids[1..], || false).is_none());

    for (a, b) in [(1., 2.), (1., -0.5), (1., -256.), (-1., -1.)] {
        let p = Problem::minimize(
            vec![1., -1.],
            Csr::from_triplets(2, 2, [(0, 0, a), (1, 0, b), (0, 1, -1.), (1, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![0., 0.]).unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();
        assert!(solve(&p, &[0, 1], || false).is_none());
    }
}

#[test]
fn fractional_room_rounds_down_after_orienting_the_inequality() {
    for sign in [1., -1.] {
        let p = Problem::minimize(
            vec![-5., 6.],
            Csr::from_triplets(2, 2, [(0, 0, sign), (0, 1, -sign), (1, 0, -1.), (1, 1, 1.)])
                .unwrap(),
            if sign > 0. {
                Bounds::at_most(vec![-0.5, 1.5]).unwrap()
            } else {
                Bounds::new(vec![0.5, f64::NEG_INFINITY], vec![f64::INFINITY, 1.5]).unwrap()
            },
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap();
        let point = solve(&p, &[0, 1], || false).unwrap();
        assert_eq!(point.x, [0., 1.]);
        assert_eq!(point.objective, 6.);
    }
}

#[test]
fn first_excluded_loss_survives_multiple_batches_and_ties() {
    // All jobs start on the left. To fit, exactly one of them
    // must move to the right, with uniform weight on each side.
    for n in [64, 65, 123, 136, 531] {
        for size in [0, 1, 7, choices::SIZE, 32] {
            for tie in [false, true] {
                let mut jobs: Vec<_> = (0..n)
                    .map(|j| Change {
                        release: Load { row: 0, weight: 1 },
                        take: Load { row: 1, weight: 1 },
                        saving: if tie { -3 } else { j - n },
                        ..Default::default()
                    })
                    .collect();

                let mut room = [-1, 1];
                let proof =
                    choices::restricted(size, &mut jobs, &mut room, &[], &[0, 0], &|| false);
                assert_eq!(proof.is_some(), size > 0);

                if proof.is_some() {
                    let chosen: Vec<_> = jobs.iter().filter(|j| j.selected).collect();
                    assert_eq!(chosen.len(), 1);
                    assert_eq!(chosen[0].saving, if tie { 3 } else { 1 });
                    assert_eq!(room, [0, 0]);
                }
            }
        }
    }
}

#[test]
fn full_mask_cancels_without_certifying_an_unfinished_search() {
    // At least seventeen jobs must move but at most sixteen fit.
    let mut jobs = [Change {
        release: Load { row: 0, weight: 1 },
        take: Load { row: 1, weight: 1 },
        saving: -1,
        ..Default::default()
    }; 32];

    let mut room = [-17, 16];
    let stopped = std::cell::Cell::new(false);
    assert!(
        choices::restricted(32, &mut jobs, &mut room, &[], &[0, 0], &|| {
            stopped.set(true);
            true
        })
        .is_none()
    );
    assert!(stopped.get());
    assert!(!jobs.iter().any(|j| j.selected));
    assert_eq!(room, [-17, 16]);
}

#[test]
fn moves_cannot_spend_more_than_the_available_room() {
    // All individually cheap choices fit at the proposed prices.
    // The total unused room costs twenty units. Even a single switch
    // needs at least one unit of release that no other job offers.
    let mut jobs = [Change {
        release: Load { row: 0, weight: 1 },
        take: Load { row: 1, weight: 11 },
        saving: 1,
        ..Default::default()
    }; 2];

    let mut slack = [0, 10, 10];
    let prices = [0, SCALE, SCALE];
    assert!(choices::restricted(0, &mut jobs, &mut slack, &[], &prices, &|| false).is_some());
    jobs[0].take.weight = 10;
    assert!(choices::restricted(0, &mut jobs, &mut slack, &[], &prices, &|| false).is_none());
    assert!(choices::restricted(2, &mut jobs, &mut slack, &[], &prices, &|| false).is_some());
    assert_eq!(slack, [1, 0, 10]);
}
