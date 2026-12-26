use super::{
    Bounds, Csr, MilpStatus, MisocpMethod, Problem, SecondOrderCone, Settings, check_optimum,
    check_outer_approximation, column_layouts, settings, solve_misocp,
};
use jkopt::Sense;

fn model(ret: &[f64], risk: &[f64], shared: &[f64], sense: Sense, mass: f64, fee: f64) -> Problem {
    let n = ret.len();
    let mut entries = Vec::new();
    let head = 2 * n;
    let dim = n + 1 + usize::from(!shared.is_empty());
    let first = n + 2 + dim;
    let mut lo = vec![f64::NEG_INFINITY; first + dim];
    let mut hi = vec![f64::INFINITY; lo.len()];

    let mut costs = vec![0.; head + dim];

    for i in 0..n {
        costs[i] = -sense.sign() * ret[i];
        costs[n + i] = fee;
        entries.extend([
            (i, i, 1.),
            (i, n + i, -1.),
            (n, i, 1.),
            (n + 1, n + i, 1.),
            (n + 2, i, ret[i]),
            (n + 3 + i, i, risk[i]),
        ]);
        hi[i] = 0.;
    }
    lo[n] = mass;
    hi[n] = mass;
    hi[n + 1] = 2.;

    for (i, &v) in shared.iter().enumerate() {
        entries.push((first - 1, i, v));
    }

    for i in 0..dim {
        entries.extend([(n + 2 + i, head + i, -1.), (first + i, head + i, 1.)]);
        lo[n + 2 + i] = if i == 0 { 0.8 } else { 0. };
        hi[n + 2 + i] = lo[n + 2 + i];
    }
    let a = Csr::from_triplets(lo.len(), costs.len(), entries).unwrap();
    let rows = Bounds::new(lo, hi).unwrap();
    let vars = Bounds::new(vec![0.; costs.len()], vec![1.; costs.len()]).unwrap();

    match sense {
        Sense::Minimize => Problem::minimize(costs, a, rows, vars),
        Sense::Maximize => Problem::maximize(costs, a, rows, vars),
    }
    .unwrap()
    .with_cones(vec![SecondOrderCone::new(first, vec![0.; dim]).unwrap()])
    .unwrap()
    .with_offset(0.35)
    .unwrap()
}

// Solve each two-asset risk inequality in the weight of the first asset.
fn enumerate(ret: &[f64], risk: &[f64], shared: &[f64]) -> f64 {
    let mut best = f64::NEG_INFINITY;

    for (i, &r) in ret.iter().enumerate() {
        for j in 0..i {
            let base = shared.get(j).copied().unwrap_or_default();
            let slope = shared.get(i).copied().unwrap_or_default() - base;
            let a = risk[i].powi(2) + risk[j].powi(2) + slope.powi(2) - (r - ret[j]).powi(2);
            let b = risk[j].powi(2) - slope * base + (r - ret[j]) * (ret[j] - 0.8);
            let c = risk[j].powi(2) + base.powi(2) - (ret[j] - 0.8).powi(2);
            let root = (b * b - a * c).sqrt();

            for w in [(b + root) / a, (b - root) / a, 0., 1.] {
                let value = w * r + (1. - w) * ret[j];

                if (0. ..=1.).contains(&w)
                    && (risk[i] * w)
                        .hypot(risk[j] * (1. - w))
                        .hypot(base + slope * w)
                        <= value - 0.8 + 1e-12
                {
                    best = best.max(value);
                }
            }
        }
    }
    best
}

#[test]
fn correlated_portfolios_match_every_pair_after_column_permutations() {
    let ret = [1.03, 1.16, 1.23, 1.12, 1.09];
    let risk = [0.12, 0.38, 0.46, 0.29, 0.31];

    for shared in [
        [0.08, 0.12, 0.21, 0.16, 0.19],
        [0.14, 0.2, 0.08, 0.03, 0.17],
    ] {
        for sense in [Sense::Minimize, Sense::Maximize] {
            let p = model(&ret, &risk, &shared, sense, 1., 0.);
            let optimum = p.offset() - sense.sign() * enumerate(&ret, &risk, &shared);

            for (p, ids) in column_layouts(p, 5..10) {
                let s = solve_misocp(&p, &ids, settings(), 50, MisocpMethod::Auto).unwrap();
                check_optimum(&p, &ids, &s, optimum);
                assert_eq!(s.cuts, 0);
            }
        }
    }
}

#[test]
fn collinear_risks_close_within_five_nodes_in_every_layout() {
    // All but two assets share the same risk axis. Pairs on that axis
    // have a singular Gram matrix.
    let ret = [1., 1.11, 1.16, 1.06, 1.03, 1.02, 1.03];
    let risk = [0.1, 0., 0., 0., 0.47, 0., 0.];
    let shared = [0.1, 0.4, 0.38, 0.42, 0.45, 0.56, 0.54];

    for sense in [Sense::Minimize, Sense::Maximize] {
        let p = model(&ret, &risk, &shared, sense, 1., 0.);
        let optimum = p.offset() - sense.sign() * enumerate(&ret, &risk, &shared);

        for (p, mut ids) in column_layouts(p, 7..14) {
            ids.sort_unstable();
            let s = solve_misocp(&p, &ids, settings(), 5, MisocpMethod::Auto).unwrap();
            check_optimum(&p, &ids, &s, optimum);
            assert_eq!(s.cuts, 0);
        }
    }
}

#[test]
fn mixed_risk_pairs_close_within_ten_nodes() {
    let ret = [1., 1.16, 1.15, 1.22, 1.24, 1.07, 1.18];
    let risk = [0.1, 0., 0.63, 0.6, 0.35, 0.56, 0.];
    let shared = [0.1, 0.24, 0.11, 0.18, 0.4, 0.25, 0.38];
    let p = model(&ret, &risk, &shared, Sense::Maximize, 1., 0.);
    let optimum = p.offset() + enumerate(&ret, &risk, &shared);
    let ids = [7, 8, 9, 10, 11, 12, 13];
    let s = solve_misocp(&p, &ids, settings(), 10, MisocpMethod::Auto).unwrap();
    check_optimum(&p, &ids, &s, optimum);
    assert_eq!(s.cuts, 0);
}

#[test]
fn priced_portfolio_switches_need_outer_approximation() {
    let ret = [1.03, 1.16, 1.23];
    let risk = [0.12, 0.38, 0.46];
    let shared = [0.08, 0.12, 0.21];
    let fee = 0.15;
    let p = model(&ret, &risk, &shared, Sense::Maximize, 1., fee);
    let optimum = p.offset() + 2. * fee + enumerate(&ret, &risk, &shared);

    check_outer_approximation(p, 3..6, optimum);
}

#[test]
fn cardinality_bound_matches_all_pairs_and_counts_cash() {
    let ret = [1.01, 1.14, 1.19, 1.07, 1.11];
    let gates = [8, 6, 9, 7, 5];

    for d in [[0.19, 0.42, 0.53, 0.33, 0.38], [0., 0.71, 0.53, 0.66, 0.52]] {
        for sense in [Sense::Minimize, Sense::Maximize] {
            let p = model(&ret, &d, &[], sense, 1., 0.);
            let sol = solve_misocp(&p, &gates, settings(), 50, MisocpMethod::Auto).unwrap();
            let optimum = 0.35 - sense.sign() * enumerate(&ret, &d, &[]);
            check_optimum(&p, &gates, &sol, optimum);
            assert_eq!(sol.cuts, 0);
        }
    }
}

#[test]
fn partial_portfolio_search_keeps_a_valid_bound() {
    let ret = [1.01, 1.14, 1.19, 1.07, 1.11];
    let d = [0.19, 0.42, 0.53, 0.33, 0.38];
    let p = model(&ret, &d, &[], Sense::Maximize, 1., 0.);

    for (limit, iterations, status) in [
        (1, 100, MilpStatus::NodeLimit),
        (100, 1, MilpStatus::IterationLimit),
    ] {
        let s = solve_misocp(
            &p,
            &[5, 6, 7, 8, 9],
            Settings {
                iteration_limit: iterations,
                ..settings()
            },
            limit,
            MisocpMethod::Auto,
        )
        .unwrap();
        assert_eq!(s.status, status, "{s:?}");
        assert_eq!((s.nodes, s.iterations), (1, 1));
        assert!(s.best_bound.unwrap() >= 0.35 + enumerate(&ret, &d, &[]));
        assert!(s.incumbent.is_some());
    }
}

#[test]
fn portfolio_bounds_enclose_enumerated_frontiers() {
    let mut random = 17_u64;
    let mut draw = || {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
        (random >> 32) as f64 / (u32::MAX as f64)
    };

    for trial in 0..48 {
        let n = 4 + trial % 6;
        let mut ret = vec![1.];

        let mut d = vec![if trial % 4 == 0 { 0. } else { 0.15 }];

        for _ in 1..n {
            ret.push(1. + 0.25 * draw());
            d.push(0.27 + 0.4 * draw());
        }
        let ids: Vec<_> = (n..2 * n).rev().collect();
        let p = model(&ret, &d, &[], Sense::Maximize, 1., 0.);
        let opt = 0.35 + enumerate(&ret, &d, &[]);
        let s = solve_misocp(&p, &ids, settings(), 80, MisocpMethod::Auto).unwrap();
        let pt = s.incumbent.as_ref().unwrap();
        assert!(pt.objective <= opt + 1e-8, "{trial}: {s:?} vs {opt}");
        assert!(
            s.best_bound.is_some_and(|b| b >= opt - 1e-10),
            "{trial}: {s:?} vs {opt}"
        );
        assert_eq!(s.status, MilpStatus::Optimal, "{trial}: {s:?}");
    }
}

#[test]
fn portfolio_requires_unit_mass_and_unpriced_switches() {
    let r = [1.01, 1.14, 1.19, 1.07, 1.11];
    let d = [0.19, 0.42, 0.53, 0.33, 0.38];

    for (mass, fee) in [(1.25, 0.), (1., 0.15)] {
        let p = model(&r, &d, &[], Sense::Maximize, mass, fee);
        let s = solve_misocp(
            &p,
            &[5, 6, 7, 8, 9],
            Settings {
                iteration_limit: 1,
                ..settings()
            },
            10,
            MisocpMethod::Auto,
        )
        .unwrap();
        assert_ne!(s.status, MilpStatus::Optimal, "{s:?}");
        // A legal mix of the first two assets beats the largest single
        // return in both variants. A generic master bound is still valid.
        let witness = 0.35 + 0.8 * r[0] + (mass - 0.8) * r[1] + 2. * fee;
        assert!(witness > 0.35 + r[2]);
        assert!(s.best_bound.is_none_or(|b| b >= witness), "{s:?}");
    }
}
