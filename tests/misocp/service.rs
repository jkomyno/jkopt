use super::{
    Bounds, Csr, MilpStatus, MisocpMethod, Problem, SecondOrderCone, Settings, check_optimum,
    column_layouts, settings, solve_misocp,
};

const LOADS: [f64; 5] = [0.4, 0.7, 0.6, 0.55, 0.32];
const COSTS: [[f64; 2]; 5] = [[1., 3.], [2., 4.], [4., 2.], [1., 2.], [1., 6.]];
const RATES: [f64; 2] = [2.5, 2.25];

fn service(strong: bool, scale: f64, rates: [f64; 2], fee: f64) -> Problem {
    tiered_service(
        strong,
        scale,
        &LOADS,
        [&[(rates[0], fee)], &[(rates[1], fee)]],
    )
}

fn tiered_service(strong: bool, scale: f64, loads: &[f64], tiers: [&[(f64, f64)]; 2]) -> Problem {
    let n = loads.len() * 2;
    let mut entries = Vec::new();
    let mut lo = Vec::new();
    let mut hi = Vec::new();
    let mut row = |l, h, v: Vec<(usize, f64)>| {
        let i = lo.len();
        lo.push(l);
        hi.push(h);
        entries.extend(v.into_iter().map(|(j, a)| (i, j, a)));

        i
    };

    let count = tiers[0].len() + tiers[1].len();
    let mut cost = vec![0.; n + 2 + 5 * count];

    for (i, c) in COSTS[..loads.len()].iter().enumerate() {
        cost[2 * i..2 * i + 2].copy_from_slice(c);
        row(1., 1., vec![(2 * i, 1.), (2 * i + 1, 1.)]);
    }

    let mut cones = vec![];

    for (s, choices) in tiers.into_iter().enumerate() {
        let t = n + count + s;
        cost[t] = 100.;
        let mut balance: Vec<_> = loads
            .iter()
            .enumerate()
            .map(|(i, &a)| (2 * i + s, a))
            .collect();

        let mut gates = vec![];

        for &(rate, fee) in choices {
            let g = n + cones.len();
            let u = g + count + 2;
            let h = u + count;
            let z = h + count;
            let w = z + count;
            cost[g] = fee;
            gates.push((g, 1.));
            balance.push((u, -rate));
            row(f64::NEG_INFINITY, 0., vec![(g, -1.), (u, 1.)]);
            row(0., 0., vec![(t, -1.), (u, 1.), (h, 2.)]);

            if strong {
                row(0., 0., vec![(g, -1.), (t, -1.), (z, 1.)]);
            } else {
                row(1., 1., vec![(t, -1.), (z, 1.)]);
            }

            row(0., 0., vec![(t, -1.), (w, 1.)]);
            let a = std::f64::consts::FRAC_1_SQRT_2;
            let first = row(f64::NEG_INFINITY, f64::INFINITY, vec![(z, a), (h, a)]);
            row(f64::NEG_INFINITY, f64::INFINITY, vec![(z, a), (h, -a)]);
            row(f64::NEG_INFINITY, f64::INFINITY, vec![(w, scale)]);
            cones.push(SecondOrderCone::new(first, vec![0.; 3]).unwrap());
        }

        row(0., 0., balance);

        if gates.len() > 1 {
            row(f64::NEG_INFINITY, 1., gates);
        }
    }

    let a = Csr::from_triplets(lo.len(), cost.len(), entries).unwrap();

    let mut bounds = vec![f64::INFINITY; cost.len()];
    bounds[..n + count].fill(1.);
    let vars = Bounds::new(vec![0.; cost.len()], bounds).unwrap();

    Problem::minimize(cost, a, Bounds::new(lo, hi).unwrap(), vars)
        .unwrap()
        .with_cones(cones)
        .unwrap()
        .with_offset(-3.)
        .unwrap()
}

fn optimum(rates: [f64; 2], fee: f64) -> f64 {
    enumerate(&LOADS, [&[(rates[0], fee)], &[(rates[1], fee)]])
}

fn enumerate(loads: &[f64], tiers: [&[(f64, f64)]; 2]) -> f64 {
    let mut best = f64::INFINITY;

    for mask in 0..1 << loads.len() {
        let mut total = -3.;
        let mut w = [0.; 2];

        for (i, load) in loads.iter().enumerate() {
            let s = (mask >> i) & 1;
            total += COSTS[i][s];
            w[s] += load;
        }

        for (choices, load) in tiers.into_iter().zip(w) {
            if load > 0. {
                total += choices
                    .iter()
                    .filter(|&&(rate, _)| rate > load)
                    .map(|&(rate, fee)| fee + 100. * load / (rate - load))
                    .fold(f64::INFINITY, f64::min);
            }
        }

        best = best.min(total);
    }

    best
}

#[test]
fn non_dominant_service_tiers_match_every_assignment_and_rate() {
    for fast_fee in [60., 100.] {
        let offers = [(0.8, 0.2), (1.6, fast_fee)];
        let tiers: [&[(f64, f64)]; 2] = [&offers, &[(1.2, 120.)]];

        for loads in [&[0.4][..], &[0.4, 0.32, 0.24, 0.21]] {
            let optimum = enumerate(loads, tiers);

            for strong in [false, true] {
                let p = tiered_service(strong, 1., loads, tiers);

                for (p, ids) in column_layouts(p, 0..2 * loads.len() + 3) {
                    let options = Settings {
                        iteration_limit: 64,
                        ..settings()
                    };
                    let s = solve_misocp(&p, &ids, options, 64, MisocpMethod::Auto).unwrap();
                    check_optimum(&p, &ids, &s, optimum);
                    assert_eq!(s.cuts, 0);
                }
            }
        }
    }
}

#[test]
fn tiered_service_matches_enumeration_with_outer_approximation() {
    for fast_fee in [60., 100.] {
        let offers = [(0.8, 0.2), (1.6, fast_fee)];
        let tiers: [&[(f64, f64)]; 2] = [&offers, &[(1.2, 120.)]];
        let optimum = enumerate(&[0.4], tiers);

        for strong in [false, true] {
            let p = tiered_service(strong, 1., &[0.4], tiers);

            for (p, ids) in column_layouts(p, 0..5) {
                for method in [MisocpMethod::Auto, MisocpMethod::OuterApproximation] {
                    let options = Settings {
                        tolerance: 1e-9,
                        iteration_limit: 10_000,
                        ..settings()
                    };
                    let r = solve_misocp(&p, &ids, options, 10_000, method).unwrap();
                    check_optimum(&p, &ids, &r, optimum);
                    assert_eq!(r.cuts > 0, method == MisocpMethod::OuterApproximation);
                    let pt = r.incumbent.unwrap();
                    assert!(pt.violation <= 1e-9);
                    assert!(
                        (pt.objective - r.best_bound.unwrap()).abs() <= 1e-9 * pt.objective.abs()
                    );
                }
            }
        }
    }
}

#[test]
fn scaled_service_tail_uses_outer_approximation_for_both_methods() {
    for (load, fee, scale) in [
        (0.15, 5., 0.9),
        (0.24, 10., 0.2),
        (0.4, 100., 0.5),
        (0.4, 60., 0.75),
        (0.44, 80., 0.625),
        (0.45, 50., 0.99),
        (0.6, 40., 0.875),
        (0.66, 65., 0.9375),
    ] {
        let offers = [(0.8, 0.2), (1.6, fee)];
        let tiers: [&[(f64, f64)]; 2] = [&offers, &[(1.2, 120.)]];
        // For each tier solve (1+t)(t-u) = (scale*t)² for t >= 0.
        let mut optimum = f64::INFINITY;

        for (site, choices) in tiers.into_iter().enumerate() {
            for &(rate, price) in choices {
                let u = load / rate;
                let root = ((1. - u).powi(2) + 4. * (1. - scale * scale) * u).sqrt();
                let delay = 2. * u / (1. - u + root);
                optimum = optimum.min(COSTS[0][site] - 3. + price + 100. * delay);
            }
        }

        for strong in [false, true] {
            let p = tiered_service(strong, scale, &[load], tiers);
            super::check_outer_approximation(p, 0..5, optimum);
        }
    }
}

#[test]
fn service_assignment_matches_every_partition() {
    for rates in [RATES, [3., 1.8], [5., 4.], [1.5, 6.]] {
        for fee in [0., 0.5, 60., 250.] {
            for strong in [false, true] {
                let p = service(strong, 1., rates, fee);
                let ids: Vec<_> = (0..12).rev().collect();
                let s = solve_misocp(&p, &ids, settings(), 256, MisocpMethod::Auto).unwrap();
                assert_eq!(s.status, MilpStatus::Optimal, "{s:?}");
                let opt = optimum(rates, fee);
                let point = s.incumbent.unwrap();
                assert!((point.objective - opt).abs() < 1e-8, "{opt} vs {point:?}");
                assert!(s.best_bound.unwrap() <= opt + 1e-10);
                assert!(point.violation < 1e-8);
                assert_eq!(s.cuts, 0);
            }
        }
    }
}

#[test]
fn service_assignment_is_independent_of_column_order() {
    let rates = [1.95, 2.85];
    let fee = 0.3;

    for strong in [false, true] {
        let p = service(strong, 1., rates, fee);

        for (p, ids) in column_layouts(p, 0..12) {
            let s = solve_misocp(
                &p,
                &ids,
                Settings {
                    iteration_limit: 16,
                    ..settings()
                },
                16,
                MisocpMethod::Auto,
            )
            .unwrap();
            check_optimum(&p, &ids, &s, optimum(rates, fee));
            assert_eq!(s.cuts, 0);
        }
    }
}

#[test]
fn service_formula_requires_the_original_tail() {
    let p = service(true, 0.5, RATES, 0.5);
    let s = solve_misocp(
        &p,
        &(0..12).collect::<Vec<_>>(),
        Settings {
            iteration_limit: 1,
            ..settings()
        },
        1,
        MisocpMethod::Auto,
    )
    .unwrap();
    assert_eq!(s.status, MilpStatus::IterationLimit, "{s:?}");
    assert!(s.best_bound.is_none(), "{s:?}");
}

#[test]
fn limited_service_search_bounds_every_assignment() {
    let ids: Vec<_> = (0..12).collect();
    let opt = optimum(RATES, 0.5);
    let p = service(false, 1., RATES, 0.5);

    for limit in 1..=4 {
        let s = solve_misocp(&p, &ids, settings(), limit, MisocpMethod::Auto).unwrap();
        assert!(s.nodes <= limit && s.iterations <= limit);
        assert!(
            s.best_bound.is_some_and(|b| b > 0. && b <= opt + 1e-10),
            "{s:?}"
        );
        let pt = s.incumbent.unwrap();
        assert!(pt.objective >= opt - 1e-9);

        if s.status == MilpStatus::Optimal {
            assert!((pt.objective - opt).abs() <= 1e-6 * opt);
        } else {
            assert_eq!(s.status, MilpStatus::NodeLimit);
        }
    }
}
