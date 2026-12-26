use super::{
    Bounds, Csr, MilpStatus, MisocpMethod, Problem, SecondOrderCone, Settings, check_optimum,
    column_layouts, settings, solve_misocp,
};

const LOADS: [f64; 5] = [0.4, 0.7, 0.6, 0.55, 0.32];
const COSTS: [[f64; 2]; 5] = [[1., 3.], [2., 4.], [4., 2.], [1., 2.], [1., 6.]];
const RATES: [f64; 2] = [2.5, 2.25];

// Columns for each server are the switch, delay, utilization, and three
// rotated-cone coordinates. The two forms differ on inactive servers.
fn service(strong: bool, scale: f64, rates: [f64; 2], fee: f64) -> Problem {
    let n = LOADS.len() * 2;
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

    let mut cost = vec![0.; n + 12];

    for (i, c) in COSTS.iter().enumerate() {
        cost[2 * i..2 * i + 2].copy_from_slice(c);
        row(1., 1., vec![(2 * i, 1.), (2 * i + 1, 1.)]);
    }

    let mut cones = vec![];

    for (s, &rate) in rates.iter().enumerate() {
        let g = n + s;
        let t = g + 2;
        let u = t + 2;
        let h = u + 2;
        let z = h + 2;
        let w = z + 2;
        cost[g] = fee;
        cost[t] = 100.;
        let mut balance: Vec<_> = LOADS
            .iter()
            .enumerate()
            .map(|(i, &a)| (2 * i + s, a))
            .collect();
        balance.push((u, -rate));
        row(0., 0., balance);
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

    let a = Csr::from_triplets(lo.len(), cost.len(), entries).unwrap();

    let mut bounds = vec![f64::INFINITY; cost.len()];
    bounds[..n + 2].fill(1.);
    let vars = Bounds::new(vec![0.; cost.len()], bounds).unwrap();

    Problem::minimize(cost, a, Bounds::new(lo, hi).unwrap(), vars)
        .unwrap()
        .with_cones(cones)
        .unwrap()
        .with_offset(-3.)
        .unwrap()
}

fn optimum(rates: [f64; 2], fee: f64) -> f64 {
    let mut best = f64::INFINITY;

    for mask in 0..1 << LOADS.len() {
        let mut total = -3.;
        let mut w = [0.; 2];

        for (i, load) in LOADS.iter().enumerate() {
            let s = (mask >> i) & 1;
            total += COSTS[i][s];
            w[s] += load;
        }
        for (&rate, load) in rates.iter().zip(w) {
            if load >= rate {
                total = f64::INFINITY;
            } else if load > 0. {
                total += fee + 100. * load / (rate - load);
            }
        }
        best = best.min(total);
    }
    best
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
