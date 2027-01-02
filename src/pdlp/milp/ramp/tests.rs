use super::solve;
use crate::{Bounds, Csr, Problem};

struct Trial {
    p: Problem,
    ids: Vec<usize>,
    y: Vec<f64>,
    output: Vec<f64>,
}

// Two choices per period plus two zero-output alternatives.
// Conflicts may span periods, and a side may use the private alternative.
// The multipliers deliberately need not be dual optimal.
fn trial(seed: usize) -> Trial {
    build(seed, false)
}

fn build(seed: usize, local: bool) -> Trial {
    with_permits(seed, local, false)
}

fn with_permits(seed: usize, local: bool, permits: bool) -> Trial {
    let periods = if permits { 4 } else { 2 + seed % 3 };
    let n = 2 * periods + 2;
    let size = n + periods;
    let mut random = seed as u64;
    let mut draw = |m: u64| {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((random >> 32) % m) as f64
    };

    let mut entries = Vec::new();
    let mut lower = Vec::new();
    let mut upper = Vec::new();
    let mut y = Vec::new();
    let mut row = |v: &[(usize, f64)], lo: f64, hi: f64, price: f64| {
        let i = y.len();
        let k = if (seed + i).is_multiple_of(3) {
            -2.
        } else {
            1.
        };
        lower.push(if k > 0. { lo * k } else { hi * k });
        upper.push(if k > 0. { hi * k } else { lo * k });
        y.push(price / k);
        entries.extend(v.iter().map(|&(j, a)| (i, j, a * k)));
    };

    let neg = f64::NEG_INFINITY;
    let output: Vec<_> = (0..n - 2).map(|_| 1. + draw(10)).collect();

    for t in 0..periods {
        let j = 2 * t;
        row(
            &[(n + t, 1.), (j, -output[j]), (j + 1, -output[j + 1])],
            0.,
            0.,
            draw(5) - 2.,
        );

        if t != 0 {
            row(
                &[(n + t, 2.), (n + t - 1, -1. - draw(3))],
                neg,
                draw(12),
                -1. - draw(5),
            );
        }
    }
    for t in 0..periods {
        row(
            &[
                (2 * t, 1.),
                (
                    if local {
                        (2 * t + 3).min(n - 3)
                    } else {
                        (2 * t + 3) % (n - 2)
                    },
                    1.,
                ),
            ],
            neg,
            1.,
            -draw(5),
        );
    }

    row(&[(0, 1.), (1, 1.), (n - 2, 1.)], neg, 1., -draw(20));
    row(&[(n - 1, 1.), (n - 3, 1.)], neg, 1., -draw(20));

    if permits {
        // A row can return after a gap, be used in the middle or
        // overlap another row with a different end period.
        row(&[(0, 1.), (7, 1.)], neg, 1., -draw(4));
        row(&[(1, 1.), (2, 1.), (4, 1.)], neg, 1., -draw(4));
        row(&[(3, 1.), (5, 1.), (6, 1.)], neg, 1., -draw(4));
    }

    if !local {
        row(
            &[(n - 2, 3.), (n - 1, -1.), (n, 2.), (size - 1, -3.)],
            neg,
            draw(14),
            -draw(4),
        );
    }

    let build = if seed.is_multiple_of(2) {
        Problem::maximize
    } else {
        Problem::minimize
    };

    let mut objective = vec![0.; size];

    for c in &mut objective[..n] {
        *c = draw(55) - 12.;

        if !seed.is_multiple_of(2) {
            *c = -*c;
        }
    }

    let mut cap = vec![1.; size];
    cap[n..].fill(15.);
    let p = build(
        objective,
        Csr::from_triplets(y.len(), size, entries).unwrap(),
        Bounds::new(lower, upper).unwrap(),
        Bounds::new(vec![0.; size], cap).unwrap(),
    )
    .unwrap()
    .with_offset(seed as f64 * 2. - 500.)
    .unwrap();

    Trial {
        p,
        ids: (0..n).rev().collect(),
        y,
        output,
    }
}

fn exhaustive(t: &Trial) -> f64 {
    let p = &t.p;
    let n = t.ids.len();
    let mut best = f64::INFINITY;

    let mut x = vec![0.; p.num_vars()];

    for mask in 0..(1usize << n) {
        for (j, a) in x[..n].iter_mut().enumerate() {
            *a = ((mask >> j) & 1) as f64;
        }
        for (s, &[a, b]) in t.output.as_chunks::<2>().0.iter().enumerate() {
            x[n + s] = a * x[s * 2] + b * x[s * 2 + 1];
        }

        if x[n..].iter().any(|&v| v > 15.) {
            continue;
        }

        if (0..p.num_rows()).all(|i| {
            let (j, v) = p.constraints().row(i);
            let a: f64 = j.iter().zip(v).map(|(&j, a)| x[j as usize] * a).sum();
            (p.row_bounds().lower()[i]..=p.row_bounds().upper()[i]).contains(&a)
        }) {
            let val: f64 = p.objective().iter().zip(&x).map(|(c, a)| c * a).sum();
            best = best.min(p.sense().sign() * (p.offset() + val));
        }
    }

    p.sense().sign() * best
}

#[test]
fn signed_prices_and_cross_period_conflicts_match_enumeration() {
    for seed in 0..192 {
        let t = trial(seed);
        let point =
            solve(&t.p, &t.ids, &t.y, 1e-8, || false).unwrap_or_else(|| panic!("seed {seed}"));
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, exhaustive(&t), "seed {seed}");
    }
}

#[test]
fn never_claim_an_optimum_after_cancellation_or_with_an_unpriced_link() {
    let mut t = trial(7);
    let polls = std::cell::Cell::new(0);
    assert!(
        solve(&t.p, &t.ids, &t.y, 1e-8, || {
            polls.set(polls.get() + 1);
            polls.get() >= 3
        })
        .is_none()
    );
    assert_eq!(polls.get(), 3);
    t.y.fill(0.);
    assert!(solve(&t.p, &t.ids, &t.y, 1e-8, || false).is_none());
    t.y.fill(f64::NAN);
    assert!(solve(&t.p, &t.ids, &t.y, 1e-8, || false).is_none());
}

#[test]
fn rounded_output_does_not_hide_an_exact_excess() {
    let tiny = f64::EPSILON / 4.;

    for by_box in [false, true] {
        let cap = if by_box { 1. } else { 2. };
        let p = Problem::maximize(
            vec![20., 10., 1., 0., 0., 0.],
            Csr::from_triplets(
                5,
                6,
                [
                    (0, 0, 1.),
                    (0, 1, tiny),
                    (0, 4, -1.),
                    (1, 2, 1.),
                    (1, 3, 1.),
                    (1, 5, -1.),
                    (2, 4, -1.),
                    (2, 5, 1.),
                    (3, 0, 1.),
                    (3, 2, 1.),
                    (4, 4, 1.),
                    (4, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![
                    0.,
                    0.,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![0., 0., 2., 1., 3. - cap],
            )
            .unwrap(),
            Bounds::new(vec![0.; 6], vec![1., 1., 1., 1., cap, 2.]).unwrap(),
        )
        .unwrap();
        let point = solve(&p, &[0, 1, 2, 3], &[0., 0., -1., 0., 0.], 1e-8, || false).unwrap();
        assert_eq!(point.objective, 20.);
        assert_eq!(&point.x[..3], &[1., 0., 0.]);
    }
}

// Map each switch to one of two consecutive integers, sometimes in
// reverse order. Split output equations and repeat all the other rows in
// different units. Also keep a redundant zero-output option.
fn change(t: &Trial, seed: usize) -> (Problem, Vec<usize>, Vec<f64>) {
    let p = &t.p;
    let n = p.num_vars();
    let mut ids = t.ids.clone();
    ids.push(n);

    let mut lo = p.var_bounds().lower().to_vec();
    let mut hi = p.var_bounds().upper().to_vec();

    let mut delta = vec![0.; n];

    let mut direction = vec![1.; n];
    let mut objective = p.objective().to_vec();
    let mut offset = p.offset();

    for &j in &t.ids {
        let rev = (seed + j).is_multiple_of(3);
        lo[j] = ((seed + 7 * j) % 17) as f64 - 8.;
        hi[j] = lo[j] + 1.;
        direction[j] = if rev { -1. } else { 1. };
        objective[j] *= direction[j];
        delta[j] = if rev { hi[j] } else { lo[j] };
        offset -= objective[j] * delta[j];
    }
    for j in t.ids.len()..n {
        delta[j] = ((j * 3 + seed) % 13) as f64 - 6.;
        lo[j] += delta[j];
        hi[j] += delta[j];
        offset -= objective[j] * delta[j];
    }
    lo.push(4.);
    hi.push(5.);
    objective.push(0.);

    let mut entries = Vec::new();
    let mut lower = Vec::new();
    let mut upper = Vec::new();
    let mut y = Vec::new();

    assert_eq!(t.y.len(), p.num_rows());

    for (i, &dual) in t.y.iter().enumerate() {
        let (cols, a) = p.constraints().row(i);
        let shift: f64 = cols
            .iter()
            .zip(a)
            .map(|(&j, &v)| v * delta[j as usize] * direction[j as usize])
            .sum();

        let l = p.row_bounds().lower()[i] + shift;
        let u = p.row_bounds().upper()[i] + shift;

        for scale in [3., -5.] {
            let k = y.len();
            entries.extend(
                cols.iter()
                    .zip(a)
                    .map(|(&j, &v)| (k, j as usize, scale * v * direction[j as usize])),
            );
            let (left, right, price) = if l == u {
                if scale > 0. {
                    (l, f64::INFINITY, dual.max(0.))
                } else {
                    (f64::NEG_INFINITY, u, dual.min(0.))
                }
            } else {
                (l, u, dual * 0.5)
            };
            lower.push(scale * if scale > 0. { left } else { right });
            upper.push(scale * if scale > 0. { right } else { left });
            y.push(price / scale);
        }
    }

    let build = if p.sense().sign() > 0. {
        Problem::minimize
    } else {
        Problem::maximize
    };

    let p = build(
        objective,
        Csr::from_triplets(y.len(), n + 1, entries).unwrap(),
        Bounds::new(lower, upper).unwrap(),
        Bounds::new(lo, hi).unwrap(),
    )
    .unwrap()
    .with_offset(offset)
    .unwrap();
    (p, ids, y)
}

#[test]
fn scaled_split_rows_and_shifted_switches_and_outputs_preserve_optima() {
    for seed in 36..132 {
        let t = trial(seed);
        let (p, ids, y) = change(&t, seed);
        let point = solve(&p, &ids, &y, 1e-8, || false).unwrap_or_else(|| panic!("seed {seed}"));
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, exhaustive(&t), "seed {seed}");
    }
}

#[test]
fn profiles_keep_the_best_prefix_for_each_equipment_pattern() {
    for seed in 0..192 {
        let t = build(seed, true);
        let best = exhaustive(&t);
        let point =
            super::profiles(&t.p, &t.ids, || false).unwrap_or_else(|| panic!("seed {seed}"));
        assert_eq!(point.objective, best, "seed {seed}");
        assert_eq!(point.violation, 0.);
        let (p, ids, _) = change(&t, seed);
        let answer =
            super::profiles(&p, &ids, || false).unwrap_or_else(|| panic!("shifted seed {seed}"));
        assert_eq!(answer.objective, best, "shifted seed {seed}");
        assert_eq!(answer.violation, 0.);
    }
}

#[test]
fn profiles_finish_before_the_first_relaxation_and_honor_cancellation() {
    let t = build(12, true);
    assert!(super::profiles(&t.p, &t.ids, || true).is_none());
    let solution = crate::solve_milp(&t.p, &t.ids, crate::Settings::default(), 1).unwrap();
    assert_eq!(solution.status, crate::MilpStatus::Optimal);
    assert_eq!((solution.nodes, solution.iterations), (0, 0));
    assert_eq!(solution.incumbent.unwrap().objective, exhaustive(&t));
}

#[test]
fn profiles_price_shifted_output_in_both_senses() {
    for seed in 193..289 {
        let mut t = build(seed, true);
        let best = exhaustive(&t);
        t.p = super::units::reprice(&t.p, |i| ((i + seed) % 7) as f64 * 0.25 - 1.);
        let (p, ids, _) = change(&t, seed);
        let answer = super::profiles(&p, &ids, || false).unwrap_or_else(|| panic!("seed {seed}"));
        assert_eq!(answer.objective, best, "seed {seed}");
        assert_eq!(answer.violation, 0.);
    }
}

#[test]
fn balance_activities_only_for_linked_totals() {
    for seed in 289..337 {
        let t = build(seed, true);
        let (p, ids, _) = change(&t, seed);
        assert!(super::linked_totals(&p, &ids));
        assert!(!super::linked_totals(&p, &[]));
        let changed = super::units::reprice(&t.p, |_| 1.);
        assert!(super::linked_totals(&changed, &t.ids));
    }
}

#[test]
fn wider_passes_recover_filtered_choices_and_empty_fees() {
    for seed in 12..24 {
        let t = trial(seed);
        let (mut m, dual, mut domain) = super::Model::read(&t.p, &t.ids, Some(&t.y)).unwrap();
        let initial = domain.clone();
        let mut prices = super::Prices::new(&t.p, &mut m, dual).unwrap();

        for (j, cost) in prices.cost.iter_mut().enumerate() {
            *cost = 1. + ((j * 17 + seed) % 8) as f64;
        }

        for gap in [0., 1., 2., 4., 8.] {
            prices.restrict(&t.p, &mut m, &mut domain, gap);

            for s in &m.stages {
                for &j in &s.choices {
                    let allowed = prices.cost[j] <= gap;
                    assert_eq!(s.live().contains(&j), allowed);
                    assert_eq!(domain[j] == super::FREE, allowed);
                }
            }

            for g in &prices.groups {
                let row = &prices.indices[g.span.clone()];
                assert!(g.fee > 0. || row.len() >= 2);
                assert!(row.iter().all(|&j| domain[j as usize] == super::FREE));
            }

            if gap == 0. {
                assert!(prices.indices.is_empty());
                assert!(prices.groups.iter().any(|g| g.fee > 0.));
            }
        }
        assert_eq!(domain, initial);
    }
}

#[test]
fn profiles_compare_ramps_in_their_original_units() {
    // The second output can only match or fall below the first.
    // The high-output first action is worse on its own, yet it
    // unlocks the most valuable plan at an exact ramp boundary.
    for (a, b) in [
        (1., 1.),
        (3. / 16., 10000.),
        (6250., 512.),
        (512., 1. / 65536.),
    ] {
        let p = Problem::maximize(
            vec![15., 10., 2., 50., 0., 0.],
            Csr::from_triplets(
                5,
                6,
                [
                    (0, 0, a),
                    (0, 1, 2. * a),
                    (0, 4, -1.),
                    (1, 2, b),
                    (1, 3, 2. * b),
                    (1, 5, -1.),
                    (2, 4, -b),
                    (2, 5, a),
                    (3, 0, 1.),
                    (3, 1, 1.),
                    (4, 2, 1.),
                    (4, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![
                    0.,
                    0.,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ],
                vec![0., 0., 0., 1., 1.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 6], vec![1., 1., 1., 1., 2. * a, 2. * b]).unwrap(),
        )
        .unwrap();

        for model in [
            &p,
            &super::units::reprice(&p, |i| if i == 0 { -0.5 } else { 0.25 }),
        ] {
            let answer = super::profiles(model, &[0, 1, 2, 3], || false).unwrap();
            assert_eq!(answer.x, [0., 1., 0., 1., 2. * a, 2. * b]);
            assert_eq!(answer.objective, 60.);
            assert_eq!(answer.violation, 0.);
        }
    }
}

#[test]
fn profiles_preserve_used_equipment_through_gaps_and_overlaps() {
    for seed in 131..259 {
        let t = with_permits(seed, true, true);
        let best = exhaustive(&t);
        let point =
            super::profiles(&t.p, &t.ids, || false).unwrap_or_else(|| panic!("seed {seed}"));
        assert_eq!(point.objective, best, "seed {seed}");
        assert_eq!(point.violation, 0.);
        let (p, ids, _) = change(&t, seed);
        let point =
            super::profiles(&p, &ids, || false).unwrap_or_else(|| panic!("modified {seed}"));
        assert_eq!(point.objective, best, "modified {seed}");
        assert_eq!(point.violation, 0.);
    }
}

#[test]
fn priced_search_counts_the_transferred_output_cost() {
    for seed in 201..329 {
        let mut t = trial(seed);
        let best = exhaustive(&t);
        t.p = super::units::reprice(&t.p, |i| ((i + seed) % 7) as f64 * 0.5 - 1.5);
        let (p, ids, y) = change(&t, seed);
        let point = solve(&p, &ids, &y, 1e-8, || false).unwrap_or_else(|| panic!("seed {seed}"));
        assert_eq!(point.objective, best, "seed {seed}");
        assert_eq!(point.violation, 0.);
    }
}

#[test]
fn a_rounded_priced_output_cannot_tighten_the_cutoff() {
    for tiny in [0.25, 2f64.powi(-54)] {
        let p = Problem::maximize(
            vec![4., 3., 0., 0., 1., 0.],
            Csr::from_triplets(
                4,
                6,
                [
                    (0, 0, 1.),
                    (0, 1, tiny),
                    (0, 4, -1.),
                    (1, 2, 1.),
                    (1, 3, 1.),
                    (1, 5, -1.),
                    (2, 4, -1.),
                    (2, 5, 1.),
                    (3, 2, 1.),
                    (3, 3, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![0., 0., f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![0., 0., 2., 1.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 6], vec![1., 1., 1., 1., 2., 2.]).unwrap(),
        )
        .unwrap();

        let point = solve(&p, &[0, 1, 2, 3], &[0., 0., -1., 0.], 1e-8, || false);

        if tiny == 0.25 {
            assert_eq!(point.unwrap().objective, 8.25);
        } else {
            assert!(point.is_none());
        }
    }
}
