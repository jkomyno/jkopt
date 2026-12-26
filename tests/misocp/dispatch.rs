use super::{
    Bounds, Csr, MilpStatus, MisocpMethod, Problem, SecondOrderCone, Settings, check_optimum,
    column_layouts, settings, solve_misocp,
};

fn grid(first_load: f64, omit_transition: bool) -> Problem {
    with_ramps(first_load, omit_transition, [(4, 4); 2])
}

fn with_ramps(first_load: f64, omit_transition: bool, limits: [(i32, i32); 2]) -> Problem {
    generators(first_load, omit_transition, limits, [5., 8.])
}

fn generators(
    first_load: f64,
    omit_transition: bool,
    limits: [(i32, i32); 2],
    costs: [f64; 2],
) -> Problem {
    let mut lo = vec![];
    let mut hi = vec![];
    let mut entries = vec![];
    let mut row = |l, h, terms: Vec<(usize, f64)>| {
        let i = lo.len();
        lo.push(l);
        hi.push(h);
        entries.extend(terms.into_iter().map(|(j, a)| (i, j, a)));

        i
    };

    let mut c = vec![0.; 48];
    let mut cones = Vec::new();
    let inf = f64::INFINITY;

    for (t, load) in [first_load, 3., 7., 3.].into_iter().enumerate() {
        row(
            load,
            load,
            vec![(t, 1.), (4 + t, 1.), (16 + t, 4.), (20 + t, 4.)],
        );
    }

    for i in 0..8 {
        let (ramp_up, ramp_down) = limits[i / 4];
        let start = 8 + i;
        let flow = 16 + i;
        let cap = 24 + i;
        let fee = 32 + i;
        let square = 40 + i;
        c[i] = costs[i / 4];
        c[flow] = 4.;
        c[fee] = 1.;
        c[square] = 8.;
        row(-inf, 1., vec![(i, 1.)]);
        row(-inf, 0., vec![(flow, 1.), (cap, -1.)]);
        row(0., 0., vec![(i, -1.), (cap, 1.)]);
        let mut charge = vec![(i, -2.), (fee, 1.)];

        let mut transition = vec![(i, 1.), (start, -1.)];

        let mut up = vec![(i, -1.), (start, 1.)];

        let mut down = vec![(start, 1.)];

        let mut rise = vec![(i, 1.), (start, -1.), (flow, 4.)];

        let mut fall = vec![(i, -f64::from(ramp_down)), (start, -1.), (flow, -4.)];

        if i % 4 != 0 {
            charge.push((i - 1, 2.));
            transition.push((i - 1, -1.));
            up.push((start - 1, 1.));
            down.push((i - 1, 1.));
            rise.extend([(i - 1, -f64::from(1 + ramp_up)), (flow - 1, -4.)]);
            fall.push((flow - 1, 4.));
        }
        row(0., inf, charge);

        if !omit_transition || i != 2 {
            row(-inf, 0., transition);
        }

        row(-inf, 0., up);
        row(-inf, 1., down);
        row(-inf, 0., rise);
        row(-inf, 0., fall);

        let a = std::f64::consts::FRAC_1_SQRT_2;
        let first = row(-inf, inf, vec![(i, a), (square, a)]);
        row(-inf, inf, vec![(i, a), (square, -a)]);
        row(-inf, inf, vec![(flow, 1.)]);
        cones.push(SecondOrderCone::new(first, vec![0.; 3]).unwrap());
    }

    let a = Csr::from_triplets(lo.len(), 48, entries).unwrap();

    Problem::minimize(
        c,
        a,
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; 48], vec![inf; 48]).unwrap(),
    )
    .unwrap()
    .with_cones(cones)
    .unwrap()
    .with_offset(-3.)
    .unwrap()
}

// Demand 7 requires both units above minimum, hence on since period 1.
// The first two outputs are integral because a start supplies exactly 1.
// The last two changes exhaust both ramps, forcing integral outputs too.
fn enumerate(limits: [(i32, i32); 2]) -> f64 {
    let mut best = f64::INFINITY;

    'schedule: for mut code in 0..6_i32.pow(4) {
        let mut total = -3.;
        let mut previous = [0; 2];
        let mut started = [false; 2];

        for demand in [1, 3, 7, 3] {
            let first = code % 6;
            code /= 6;

            for (i, output) in [first, demand - first].into_iter().enumerate() {
                let prev = previous[i];
                let (up, down) = limits[i];
                let start = prev == 0 && output > 0;

                if !(0..=5).contains(&output)
                    || (start && output != 1)
                    || (output == 0 && (started[i] || prev > 1))
                    || (prev > 0 && output > 0 && !(-down..=up).contains(&(output - prev)))
                {
                    continue 'schedule;
                }
                if output > 0 {
                    let extra = f64::from(output - 1);
                    total += [5., 8.][i] + 2. * f64::from(start) + extra + extra * extra / 4.;
                }
                previous[i] = output;
                started[i] = start;
            }
        }
        best = best.min(total);
    }
    best
}

#[test]
fn equally_priced_generators_start_in_the_same_order_after_renumbering() {
    // Both units can supply the first load. With identical prices and
    // equal ramps, swapping them preserves the cost of the schedule.
    let p = generators(1., false, [(2, 2); 2], [5., 5.]);
    let mut previous = None;

    for (p, ids) in column_layouts(p, 0..8) {
        let options = Settings {
            iteration_limit: 80,
            ..settings()
        };
        let s = solve_misocp(&p, &ids, options, 80, MisocpMethod::Auto).unwrap();
        let point = s.incumbent.as_ref().unwrap();
        let gates: Vec<_> = ids.iter().map(|&j| point.x[j]).collect();

        assert!(point.violation < 1e-8);
        assert!((point.objective - 46.75).abs() < 1e-8);
        assert_eq!(gates[0] + gates[4], 1.);

        if let Some(first) = &previous {
            assert_eq!(first, &gates);
        }
        previous = Some(gates);
    }
}

#[test]
fn varying_ramps_match_enumeration_after_column_permutations() {
    for limits in [[(1, 1), (3, 3)], [(3, 3), (1, 1)], [(1, 2), (3, 2)]] {
        let optimum = enumerate(limits);
        let p = with_ramps(1., false, limits);

        for (p, ids) in column_layouts(p, 0..8) {
            let options = Settings {
                iteration_limit: 80,
                ..settings()
            };
            let s = solve_misocp(&p, &ids, options, 80, MisocpMethod::Auto).unwrap();
            assert!(
                matches!(s.status, MilpStatus::Optimal | MilpStatus::NodeLimit),
                "{limits:?} {s:?}"
            );
            let point = s.incumbent.as_ref().unwrap();
            assert!(point.violation < 1e-8, "{limits:?} {s:?}");
            assert!(
                (point.objective - optimum).abs() < 1e-8,
                "{limits:?} {s:?} vs {optimum}"
            );
            assert!((p.objective_value(&point.x) - optimum).abs() < 1e-8);
            let bound = s.best_bound.unwrap();
            assert!(
                bound <= optimum + 1e-10 && bound > 0.95 * optimum,
                "{limits:?} {s:?}"
            );

            if s.status == MilpStatus::Optimal {
                assert!((bound - optimum).abs() <= settings().tolerance * optimum);
            }

            assert_eq!(s.cuts, 0);

            let full = solve_misocp(&p, &ids, settings(), 400, MisocpMethod::Auto).unwrap();
            check_optimum(&p, &ids, &full, optimum);
            assert_eq!(full.cuts, 0);
        }
    }
}

#[test]
fn slow_shutdown_can_require_starting_the_expensive_unit_first() {
    let limits = [(2, 1), (2, 3)];
    let optimum = enumerate(limits);
    let p = with_ramps(1., false, limits);

    for (p, ids) in column_layouts(p, 0..8) {
        let short = solve_misocp(&p, &ids, settings(), 80, MisocpMethod::Auto).unwrap();
        let point = short.incumbent.as_ref().unwrap();
        assert_eq!((point.x[ids[0]], point.x[ids[4]]), (0., 1.));
        assert!(point.violation < 1e-8, "{short:?}");
        assert!((point.objective - optimum).abs() < 1e-8, "{short:?}");
        assert!(
            short
                .best_bound
                .is_some_and(|b| b > 50. && b <= optimum + 1e-10),
            "{short:?}"
        );
        assert!(short.nodes <= 80);

        let s = solve_misocp(&p, &ids, settings(), 400, MisocpMethod::Auto).unwrap();
        check_optimum(&p, &ids, &s, optimum);
    }
}

#[test]
fn commitment_respects_starts_shutdowns_and_balance() {
    // At t=0 only one unit can be on. At t=2 both have to produce above
    // minimum, so the second must start at t=1 and neither can shut down.
    // At t=1 the starting unit supplies only its minimum. At t=2 and
    // t=3 equal marginal costs split the remaining load evenly.
    let p = grid(1., false);
    let s = solve_misocp(
        &p,
        &[6, 1, 7, 4, 0, 2, 5, 3],
        settings(),
        80,
        MisocpMethod::Auto,
    )
    .unwrap();

    let runs = 4. * 5. + 3. * 8. + 2. * 2.;
    let excess = [0.25, 0.625, 0.625, 0.125, 0.125];
    let optimum = runs + excess.iter().map(|x| 4. * x * (1. + x)).sum::<f64>() - 3.;
    let pt = s
        .incumbent
        .as_ref()
        .unwrap_or_else(|| panic!("no dispatch in {s:?}"));
    assert!((pt.objective - optimum).abs() < 1e-8, "{s:?}");
    assert_eq!(pt.x[..8], [1., 1., 1., 1., 0., 1., 1., 1.]);
    assert!(pt.violation < 1e-8);
    assert!(
        s.best_bound
            .is_some_and(|b| b <= optimum + 1e-10 && b > 40.),
        "{s:?}"
    );

    if s.status == MilpStatus::Optimal {
        assert!((s.best_bound.unwrap() - optimum).abs() <= 1e-6 * optimum);
    }

    assert!(s.nodes <= 80);
}

#[test]
fn interrupted_commitment_keeps_the_price_bound_and_counts_work() {
    let p = grid(1., false);
    let ids: Vec<_> = (0..8).collect();

    for (limit, iterations, status) in [
        (1, 100, MilpStatus::NodeLimit),
        (100, 1, MilpStatus::IterationLimit),
    ] {
        let s = solve_misocp(
            &p,
            &ids,
            Settings {
                iteration_limit: iterations,
                ..settings()
            },
            limit,
            MisocpMethod::Auto,
        )
        .unwrap();
        assert_eq!(s.status, status);
        assert_eq!((s.nodes, s.iterations), (1, 1));
        assert!(
            s.best_bound.is_some_and(|b| b.is_finite() && b <= 55.5),
            "{s:?}"
        );
        assert!(s.incumbent.is_none());
    }
}

#[test]
fn incomplete_transition_rows_disable_commitment_pricing() {
    for (p, ids) in column_layouts(grid(2., true), 0..8) {
        let s = solve_misocp(
            &p,
            &ids,
            Settings {
                iteration_limit: 1,
                ..settings()
            },
            100,
            MisocpMethod::Auto,
        )
        .unwrap();
        assert_ne!(s.status, MilpStatus::Optimal, "{s:?}");
        assert!(s.best_bound.is_none(), "{s:?}");
    }
}

#[test]
fn two_nodes_cover_a_feasible_dispatch_and_a_price_pass() {
    let ids: Vec<_> = (0..8).collect();
    let s = solve_misocp(&grid(2., false), &ids, settings(), 2, MisocpMethod::Auto).unwrap();
    assert_eq!(s.status, MilpStatus::NodeLimit);
    assert_eq!((s.nodes, s.iterations), (2, 2));
    let pt = s.incumbent.unwrap();
    assert_eq!(pt.x[..8], [1.; 8]);
    assert!(pt.violation < 1e-8);
    assert!(
        s.best_bound
            .is_some_and(|b| b.is_finite() && b <= pt.objective)
    );
}

#[test]
fn two_forced_starts_preserve_the_optimum_and_offset_after_pricing() {
    // At t=0 both units start at minimum. Demand at t=2 exceeds the
    // maximum of one unit plus the minimum of the other, so neither
    // can shut down before t=3. Equal marginal costs split the load.
    let p = grid(2., false);
    let ids: Vec<_> = (0..8).collect();
    let optimum = 4. * (5. + 8.) + 2. * 2. + 4. * 0.5625 + 2. * 4.0625 - 3.;

    // Give the initial schedule and 74 price proposals the same
    // budget, then end just before and just after the capacity pass.
    // The last limit also exercises the extra commitment trials.
    for limit in [147, 148, 400] {
        let options = Settings {
            iteration_limit: limit,
            ..settings()
        };
        let s = solve_misocp(&p, &ids, options, limit, MisocpMethod::Auto).unwrap();
        let pt = s.incumbent.as_ref().unwrap();
        assert_eq!(pt.x[..8], [1.; 8]);
        assert!((pt.objective - optimum).abs() < 1e-8, "{s:?}");
        assert!(pt.violation < 1e-8);
        assert!(s.best_bound.is_some_and(|b| b <= optimum + 1e-10), "{s:?}");
        assert!(s.nodes <= limit && s.iterations <= limit);
    }
}
