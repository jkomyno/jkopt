use super::*;
use crate::{Csr, MilpStatus, Settings, solve_milp};

const IDS: &[usize] = &[6, 7, 8, 9, 10, 11];

fn target(p: &Problem) -> Target<'_> {
    Target {
        p,
        ids: IDS,
        tol: 1e-8,
    }
}

pub(super) fn instance(limit: f64, sign: f64, exclusive: bool) -> Problem {
    fixture(limit, sign, exclusive, false)
}

fn fixture(limit: f64, sign: f64, exclusive: bool, shared: bool) -> Problem {
    // Primary routes 0/1 carry six units. Two other units use routes
    // 2/3. The four flows share a tariff with a response to route 0.
    let inf = f64::INFINITY;
    let mut lo = vec![];
    let mut hi = vec![];
    let mut matrix = vec![];
    let mut row = |a: f64, b: f64, terms: &[(usize, f64)]| {
        let i = lo.len();
        lo.push(if sign > 0. { a } else { -b });
        hi.push(if sign > 0. { b } else { -a });

        for &(j, v) in terms {
            matrix.push((i, j, sign * v));
        }
    };

    for j in 0..6 {
        row(-inf, 0., &[(j, 1.), (j + 6, -10.)]);
    }

    row(6., 6., &[(0, 1.), (1, 1.)]);
    row(2., 2., &[(2, 1.), (3, 1.)]);
    row(0., 0., &[(0, -1.), (4, 1.), (5, 1.)]);
    row(1., if exclusive { 1. } else { 2. }, &[(10, 1.), (11, 1.)]);

    if shared {
        row(-inf, 2. * limit + 2., &[(0, 2.), (2, 1.)]);
    } else {
        row(-inf, 2. * limit, &[(0, 2.)]);
    }

    for (s, k) in [(0.125, 0.), (0.5, -1.), (1., -4.)] {
        row(k, inf, &[(0, -s), (2, -s), (4, -s), (12, 1.)]);
    }

    let mut lower = vec![0.; 13];
    lower[12] = -inf;

    let mut upper = vec![inf; 13];
    upper[6..12].fill(1.);

    Problem::minimize(
        vec![0., 4., 0., 2., 0., 3., 1., 2., 2., 16., 0., 0., 1.],
        Csr::from_triplets(lo.len(), 13, matrix).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(lower, upper).unwrap(),
    )
    .unwrap()
    .with_offset(-0.75)
    .unwrap()
}

// Moving a unit to the first primary saves four, with at most
// two units of incremental load. The other routes can save at
// most one per unit in tariffs but charge two or three per unit.
fn optimum(x: f64) -> f64 {
    let v = 2. * x + 2.;
    -0.75 + 5. + 4. * (6. - x) + (v / 8.).max(v / 2. - 1.).max(v - 4.)
}

#[test]
fn continuous_splits_close_under_arbitrary_prices_and_both_row_signs() {
    for s in [-1., 1.] {
        for k in 6..=21 {
            let x = k as f64 / 4.;
            let p = instance(x, s, true);

            for tilt in [-3., 0., 0.183, 0.75, 1., 2.] {
                let mut model = Model::read(&p, IDS).unwrap();
                let prices = model.prices(&p, Some(&[tilt])).unwrap();
                let (point, bound) = model
                    .search(target(&p), &prices, || false, || {}, PROJECTED_WORK)
                    .unwrap_or_else(|| panic!("sign={s} x={x} tilt={tilt}"));

                let target = optimum(x);
                assert_eq!(point.x[0], x);
                assert_eq!(point.objective, target);
                assert!(bound <= target && target - bound <= 1e-8 * target);
            }
        }
    }
}

#[test]
fn response_must_be_exclusive_and_work_must_finish() {
    assert!(Model::read(&instance(2.5, 1., false), IDS).is_none());
    let p = instance(2.5, -1., true);
    let mut model = Model::read(&p, IDS).unwrap();
    assert!(model.prices(&p, Some(&[f64::NAN])).is_none());
    assert!(model.prices(&p, Some(&[])).is_none());
    let prices = model.prices(&p, Some(&[0.1])).unwrap();
    assert!(
        model
            .search(target(&p), &prices, || true, || panic!(), PROJECTED_WORK)
            .is_none()
    );
    let settings = Settings {
        tolerance: 1e-8,
        ..Settings::default()
    };
    let result = solve_milp(&p, IDS, settings, 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().objective, optimum(2.5));
    assert!(result.best_bound.unwrap() <= optimum(2.5));
}

#[test]
fn compression_shares_the_projection_budget() {
    // The projected choice violates a fixed route in the original
    // model. Removing that route must not give us another root LP.
    let mut p = instance(2.5, 1., true);
    let mut lo = p.var_bounds().lower().to_vec();
    let mut hi = p.var_bounds().upper().to_vec();
    lo[0] = 1.5;
    hi[0] = 1.5;
    p.set_var_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
    let mut model = Model::read(&p, IDS).unwrap();
    model.split_tariffs(&p).unwrap();
    let projection = model.projection(&p).unwrap();
    let settings = Settings {
        tolerance: 1e-8,
        ..Settings::default()
    };
    let pricing = crate::Solver::new_simplex(&projection, settings.clone())
        .unwrap()
        .solve();
    assert!(super::super::reduce::compress(&p, IDS, || false).is_some());
    let limited = solve_milp(&p, IDS, settings.clone(), 1).unwrap();
    assert_eq!(limited.nodes, 1);
    assert_eq!(limited.iterations, pricing.iterations);
    assert_eq!(limited.status, MilpStatus::NodeLimit);
    let complete = solve_milp(&p, IDS, settings, 100).unwrap();
    assert_eq!(complete.status, MilpStatus::Optimal);
    assert!((complete.incumbent.unwrap().objective - optimum(1.5)).abs() < 1e-12);
}

#[test]
fn keep_a_checked_point_when_the_proof_is_interrupted() {
    let p = instance(2.5, 1., true);
    let mut model = Model::read(&p, IDS).unwrap();
    let prices = model.prices(&p, Some(&[0.])).unwrap();
    let stop = std::cell::Cell::new(false);
    let (point, bound) = model
        .search(
            target(&p),
            &prices,
            || stop.get(),
            || stop.set(true),
            PROJECTED_WORK,
        )
        .unwrap();
    assert_eq!(point.objective, optimum(2.5));
    assert_eq!(bound, (prices.lower as f64 / Q).next_down());
    assert!(bound < point.objective - 1.);
}

#[test]
fn shared_capacity_slack_can_disappear_when_a_later_demand_is_assigned() {
    use super::support::{Plan, Split};
    let p = fixture(2.5, 1., true, true);
    let model = Model::read(&p, IDS).unwrap();
    // Give the shared row a nonzero price. At x0=2.5 the unused
    // capacity of two units is entirely taken by the second demand.
    let mut dual = vec![0.; model.projection(&p).unwrap().num_vars()];
    let capacity = model.charges.len() + model.demands.len() + model.responses.len() - 1;
    dual[capacity] = 1.5;
    let prices = model.prices(&p, Some(&dual)).unwrap();
    assert!(prices.capacity[0].is_some());
    let mut plan = Plan::default();
    plan.anchor[0] = 0;
    plan.anchor[1] = 2;
    plan.shifts[0] = Split { group: 0, route: 1 };
    plan.len = 1;
    plan.excess = prices.excess[0] + prices.fee[1];
    let mut work = boxes::Workspace::default();

    for full in [false, true] {
        work.prepare(&model, &prices, &plan, full).unwrap();
        let lower = prices.lower + work.point(&prices.kinks, 7 * boxes::SCALE / 2, i64::MAX / 4);
        assert!(
            lower as f64 / Q <= optimum(2.5),
            "full={full}: {}",
            lower as f64 / Q
        );
    }
}

#[test]
fn route_tables_skip_interleaved_switches_and_charge_columns() {
    let source = instance(2.5, -1., true);
    let n = source.num_vars();

    for stride in [3, 7, 9, 12] {
        let map = |j| (stride * j + 5) % n;
        let reorder = |values: &[f64]| {
            let mut out = vec![0.; n];

            for (j, &v) in values.iter().enumerate() {
                out[map(j)] = v;
            }
            out
        };

        let mut matrix = Vec::new();

        for i in 0..source.num_rows() {
            for (j, x) in super::read::entries(&source, i) {
                matrix.push((i, map(j), x));
            }
        }
        let vars = source.var_bounds();
        let p = Problem::minimize(
            reorder(source.objective()),
            Csr::from_triplets(source.num_rows(), n, matrix).unwrap(),
            source.row_bounds().clone(),
            Bounds::new(reorder(vars.lower()), reorder(vars.upper())).unwrap(),
        )
        .unwrap()
        .with_offset(source.offset())
        .unwrap();

        let ids: Vec<_> = IDS.iter().rev().map(|&j| map(j)).collect();
        let model = Model::read(&p, &ids).unwrap();
        assert_eq!(model.routes.len(), ids.len());
        // The last row limits the two explicit weights of the three-face price.
        assert_eq!(model.projection(&p).unwrap().num_rows(), ids.len() + 1);

        for j in 0..6 {
            let slot = model.slot[map(j)];
            assert_eq!(model.slot[map(j + 6)], slot);
            let route = model.routes[usize::from(slot)];
            assert_eq!(route.flow(), map(j));
            assert_eq!(route.switch(), map(j + 6));
        }

        let settings = Settings {
            tolerance: 1e-8,
            ..Settings::default()
        };
        let result = solve_milp(&p, &ids, settings, 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        let x = result.incumbent.unwrap();
        assert_eq!(x.objective, optimum(2.5));
        assert_eq!(x.x[map(0)], 2.5);
    }
}

#[test]
fn separate_ordered_tariff_changes_for_independent_prices() {
    for sign in [1., -1.] {
        for amount in [1.5, 2.5, 4., 5.] {
            let p = instance(amount, sign, true);

            for weights in [[0., 0.], [1., 1.], [0., 1.], [0.25, 0.875]] {
                let mut model = Model::read(&p, IDS).unwrap();
                model.split_tariffs(&p).unwrap();
                assert_eq!(model.charges.len(), 2);
                assert!(!model.charges[0].increment);
                assert!(model.charges[1].increment);
                let prices = model.prices(&p, Some(&weights)).unwrap();
                let (point, bound) = model
                    .search(target(&p), &prices, || false, || {}, PROJECTED_WORK)
                    .unwrap();

                let exact = optimum(amount);
                assert_eq!(point.objective, exact);
                assert!(bound <= exact && exact - bound <= exact * 1e-8);
            }
        }
    }
}

#[test]
fn a_later_face_can_skip_an_intermediate_rate() {
    let mut p = instance(2.5, 1., true);
    let mut limits = p.row_bounds().lower().to_vec();
    *limits.last_mut().unwrap() = -1.5;
    p.set_row_bounds(Bounds::new(limits, p.row_bounds().upper().to_vec()).unwrap())
        .unwrap();
    // At total load 2 the third face beats both earlier ones,
    // even though the second has yet to reach the first.
    let mut model = Model::read(&p, IDS).unwrap();
    model.split_tariffs(&p).unwrap();
    assert_eq!(model.charges.len(), 1);
    assert_eq!(model.charges[0].faces.len(), 3);
    let prices = model.prices(&p, Some(&[0.75])).unwrap();
    let (point, bound) = model
        .search(target(&p), &prices, || false, || {}, PROJECTED_WORK)
        .unwrap();

    let expected = optimum(2.5) + 2.5;
    assert_eq!(point.objective, expected);
    assert!(bound <= expected);
}

#[test]
fn prove_a_fractional_split_without_projecting() {
    let p = instance(2.5, 1., true);
    let mut offers = 0;
    let (point, bound) = trial(
        &p,
        IDS,
        1e-8,
        || false,
        || offers += 1,
        |_| panic!("unnecessary projection"),
    )
    .unwrap();
    assert_eq!(offers, 1);
    assert_eq!(point.objective, optimum(2.5));
    assert!(bound <= point.objective && point.objective - bound <= 1e-8 * point.objective);
}

#[test]
fn interruption_after_the_first_offer_avoids_the_projection() {
    let p = instance(2.5, -1., true);
    let stop = std::cell::Cell::new(false);
    let (point, bound) = trial(
        &p,
        IDS,
        1e-8,
        || stop.get(),
        || stop.set(true),
        |_| panic!("stopped"),
    )
    .unwrap();
    assert!(stop.get());
    assert_eq!(point.objective, optimum(2.5));
    assert!(bound < point.objective - 1.);
}

#[test]
fn reserve_other_demands_and_round_the_capacity_outward() {
    use super::boxes::{SCALE, Workspace};
    use super::support::{Plan, Split, Supports};
    let p = fixture(2.5, 1., true, true);
    let mut model = Model::read(&p, IDS).unwrap();
    // Two units of the second demand each cost one. The first
    // route uses two units plus a response costing one or four.
    // Every feasible assignment therefore has x0 <= (7-2)/3.
    let mut limit = model.responses[0].limits.pop().unwrap();
    limit.offset = model.loads.len();
    model.loads.extend([2, 0, 1, 1, 4, 1, 0]);
    limit.capacity = 7;
    model.responses[1].limits.push(limit);
    let prices = model.prices(&p, None).unwrap();
    let ceil = (5 * SCALE + 2) / 3;
    assert_eq!(
        &prices.volume[..4],
        &[ceil, 6 * SCALE, 2 * SCALE, 2 * SCALE]
    );
    let mut plan = Plan::default();
    plan.shifts[0] = Split { group: 0, route: 1 };
    plan.len = 1;
    let domain = Workspace::default()
        .prepare(&model, &prices, &plan, false)
        .unwrap();
    assert_eq!(domain.lo[0], 6 * SCALE - ceil);
    let supports = Supports {
        model: &model,
        prices: &prices,
        end: 1,
        limit: i64::MAX / 4,
        truncate: None,
        min_fee: 0,
        stop: &|| false,
    };

    let mut seen = vec![];
    supports
        .visit(0, &mut |plan| {
            seen.push((plan.anchor(0), plan.len));
            Some(())
        })
        .unwrap();
    assert_eq!(seen, [(0, 1), (1, 0)]);
}

#[test]
fn three_caps_tight_only_at_the_upper_endpoints() {
    // Six units can use three cheap routes with capacity two apiece
    // or an expensive fourth route. The best low-dimensional offer
    // uses the expensive route. At the optimum all three cheap routes
    // are tight, even though no box endpoint violates a capacity.
    let inf = f64::INFINITY;
    let mut lo = vec![];
    let mut hi = vec![];
    let mut entries = vec![];
    let mut row = |l, h, terms: &[(usize, f64)]| {
        let i = lo.len();
        lo.push(l);
        hi.push(h);
        entries.extend(terms.iter().map(|&(j, a)| (i, j, a)));
    };

    for j in 0..6 {
        row(-inf, 0., &[(j, 1.), (j + 6, -10.)]);
    }

    row(6., 6., &[(0, 1.), (1, 1.), (2, 1.), (3, 1.)]);
    row(1., 1., &[(4, 1.)]);
    row(0., 0., &[(0, -1.), (5, 1.)]);
    row(1., 1., &[(11, 1.)]);

    for j in 0..3 {
        row(-inf, 2., &[(j, 1.)]);
    }

    row(0., inf, &[(4, -1.), (12, 1.)]);
    row(-1., inf, &[(4, -2.), (12, 1.)]);
    let mut low = vec![0.; 13];
    low[12] = -inf;

    let mut high = vec![inf; 13];
    high[6..12].fill(1.);
    let p = Problem::minimize(
        vec![0., 0., 0., 0., 0., 0., 1., 1., 1., 19., 1., 0., 1.],
        Csr::from_triplets(lo.len(), 13, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(low, high).unwrap(),
    )
    .unwrap();
    let (point, bound) = trial(&p, IDS, 1e-8, || false, || {}, |_| None).unwrap();
    assert_eq!(point.objective, 5.);
    assert_eq!(point.x[..4], [2., 2., 2., 0.]);
    assert!(bound <= 5. && 5. - bound <= 5e-8);
}

#[test]
fn projection_merges_faces_and_bounds_their_total_weight() {
    for sign in [1., -1.] {
        let p = instance(2.5, sign, true);
        let mut model = Model::read(&p, IDS).unwrap();
        let projection = model.projection(&p).unwrap();
        let expected = Csr::from_triplets(
            7,
            6,
            [
                (0, 0, -0.375),
                (0, 1, 1.),
                (0, 3, -1.),
                (0, 4, -2.),
                (1, 1, 1.),
                (2, 0, -0.375),
                (2, 2, 1.),
                (3, 2, 1.),
                (4, 0, -0.375),
                (4, 3, 1.),
                (5, 3, 1.),
                (0, 5, -0.875),
                (2, 5, -0.875),
                (4, 5, -0.875),
                (6, 0, 1.),
                (6, 5, 1.),
            ],
        )
        .unwrap();

        assert_eq!(projection.row_bounds().upper()[6], 1.);
        assert_eq!(projection.objective()[5], 4.);

        for j in 0..7 {
            assert_eq!(projection.constraints().row(j), expected.row(j));
        }

        let first = model.charges[0].faces[0];
        model.charges[0].faces[1] = first;
        let cancelled = model.projection(&p).unwrap();
        assert_eq!(cancelled.constraints().nnz(), expected.nnz() - 3);

        for j in 0..6 {
            assert!(!cancelled.constraints().row(j).0.contains(&0));
        }
    }
}

#[test]
fn recover_each_tariff_face_at_its_own_exact_scale() {
    for sign in [1., -1.] {
        let src = instance(2.5, sign, true);
        let mut lo = src.row_bounds().lower().to_vec();
        let mut hi = src.row_bounds().upper().to_vec();
        let mut triples = vec![];

        for i in 0..src.num_rows() {
            let scale = if i < 11 { 1. } else { [3., 16., 0.125][i - 11] };
            lo[i] *= scale;
            hi[i] *= scale;
            triples.extend(read::entries(&src, i).map(|(j, a)| (i, j, a * scale)));
        }
        let scaled = Problem::minimize(
            src.objective().to_vec(),
            Csr::from_triplets(src.num_rows(), src.num_vars(), triples).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            src.var_bounds().clone(),
        )
        .unwrap()
        .with_offset(src.offset())
        .unwrap();
        let mut model = Model::read(&scaled, IDS).unwrap();
        model.split_tariffs(&scaled).unwrap();
        assert_eq!(model.charges.len(), 2);
        let (point, bound) = trial(&scaled, IDS, 1e-8, || false, || {}, |_| None).unwrap();
        assert_eq!(point.objective, optimum(2.5));
        assert!(bound <= point.objective && point.objective - bound <= 1e-8 * point.objective);
    }
}

#[test]
fn moving_prices_across_balances_preserves_the_projection() {
    for sign in [1., -1.] {
        let mut p = instance(2.5, sign, true);
        let projection = Model::read(&p, IDS).unwrap().projection(&p).unwrap();
        let mut objective = p.objective().to_vec();
        let mut offset = p.offset();

        // Reprice two demands, the induced response and the
        // compulsory choice. Individual unit prices can be negative.
        for (i, w) in [(6, -7.), (7, 3.), (8, -6.), (9, -2.)] {
            offset -= w * p.row_bounds().lower()[i];

            for (j, a) in read::entries(&p, i) {
                objective[j] += w * a;
            }
        }
        p.set_objective(objective).unwrap();
        p.set_offset(offset).unwrap();
        let repriced = Model::read(&p, IDS).unwrap().projection(&p).unwrap();

        for (a, b) in projection
            .row_bounds()
            .upper()
            .iter()
            .zip(repriced.row_bounds().upper())
        {
            assert!((a - b).abs() < 1e-14);
        }

        let (point, bound) = trial(&p, IDS, 1e-8, || false, || {}, |_| None).unwrap();
        assert_eq!(point.objective, optimum(2.5));
        assert!(bound <= point.objective && point.objective - bound <= 1e-8 * point.objective);
    }
}

#[test]
fn include_the_selected_fee_only_for_a_compulsory_response() {
    let mut p = instance(2.5, 1., true);
    let mut cost = p.objective().to_vec();
    cost[10] = 4.;
    cost[11] = -5.;
    p.set_objective(cost).unwrap();
    let (point, bound) = trial(&p, IDS, 1e-8, || false, || {}, |_| None).unwrap();
    assert_eq!(point.objective, 22.);
    assert_eq!(point.x[5], 2.5);
    assert!(bound <= 22. && 22. - bound <= 22e-8);
    let mut lo = p.row_bounds().lower().to_vec();
    lo[9] = 0.;
    p.set_row_bounds(Bounds::new(lo, p.row_bounds().upper().to_vec()).unwrap())
        .unwrap();
    assert!(Model::read(&p, IDS).is_none());
}

#[test]
fn recover_every_choice_of_reversed_fee_and_response_switches() {
    for sign in [-1., 1.] {
        let p = instance(2.5, sign, true);

        for mask in 0..64 {
            let reversed = |j: usize| IDS.contains(&j) && mask & (1 << (j - 6)) != 0;
            let mut rows = vec![];
            let mut lo = p.row_bounds().lower().to_vec();
            let mut hi = p.row_bounds().upper().to_vec();

            for i in 0..p.num_rows() {
                for (j, a) in read::entries(&p, i) {
                    let v = if reversed(j) {
                        lo[i] -= a;
                        hi[i] -= a;
                        -a
                    } else {
                        a
                    };
                    rows.push((i, j, v));
                }
            }
            let mut c = p.objective().to_vec();
            let mut offset = p.offset();

            for &j in IDS {
                if reversed(j) {
                    offset += c[j];
                    c[j] = -c[j];
                }
            }
            let q = Problem::minimize(
                c,
                Csr::from_triplets(p.num_rows(), p.num_vars(), rows).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                p.var_bounds().clone(),
            )
            .unwrap()
            .with_offset(offset)
            .unwrap();
            let (point, bound) = trial(&q, IDS, 1e-8, || false, || {}, |_| None).unwrap();
            assert_eq!(point.objective, optimum(2.5));
            assert!(bound <= point.objective && point.objective - bound <= 1e-8 * point.objective);

            for &j in IDS {
                let open = point.x[j - 6] > 0.;
                assert_eq!(point.x[j] == 1., open != reversed(j));
            }
        }
    }
}

#[test]
fn primary_exclusions_use_route_slots_even_when_switch_ids_are_larger() {
    let source = instance(2.5, 1., true);
    assert!(Model::read(&source, IDS).unwrap().conflicts.is_empty());
    let m = source.num_rows();
    let mut a = Vec::new();

    for i in 0..m {
        a.extend(read::entries(&source, i).map(|(j, v)| (i, j, v)));
    }
    a.extend([(m, 6, 1.), (m, 7, 1.)]);

    let mut lo = source.row_bounds().lower().to_vec();
    let mut hi = source.row_bounds().upper().to_vec();

    lo.push(f64::NEG_INFINITY);
    hi.push(1.);
    let p = Problem::minimize(
        source.objective().to_vec(),
        Csr::from_triplets(m + 1, source.num_vars(), a).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        source.var_bounds().clone(),
    )
    .unwrap()
    .with_offset(source.offset())
    .unwrap();
    let model = Model::read(&p, IDS).unwrap();
    assert_eq!(model.conflicts.len(), IDS.len());
    assert_eq!(model.conflicts[0], [1]);
    assert_eq!(model.conflicts[1], [0]);
    assert!(model.conflicts[2..].iter().all(Vec::is_empty));

    // The cheaper route cannot serve all six units. Only its
    // alternative can open, saving the first route's fixed fee.
    let result = solve_milp(&p, IDS, Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().objective, optimum(0.) - 1.);
}

#[test]
fn unused_columns_cannot_hide_a_negative_cost_or_displace_a_tariff() {
    let source = instance(2.5, 1., true);
    let mut a = Vec::new();

    for i in 0..source.num_rows() {
        a.extend(read::entries(&source, i).map(|(j, v)| (i, if j == 12 { 13 } else { j }, v)));
    }
    let matrix = Csr::from_triplets(source.num_rows(), 14, a).unwrap();
    let mut upper = source.var_bounds().upper().to_vec();
    upper.insert(12, 8.);

    for (cost, lower, allowed) in [
        (2., 0., true),
        (0., -1., true),
        (2., -1., false),
        (-1., 0., false),
    ] {
        let mut c = source.objective().to_vec();
        let mut lo = source.var_bounds().lower().to_vec();

        c.insert(12, cost);
        lo.insert(12, lower);
        let p = Problem::minimize(
            c,
            matrix.clone(),
            source.row_bounds().clone(),
            Bounds::new(lo, upper.clone()).unwrap(),
        )
        .unwrap()
        .with_offset(source.offset())
        .unwrap();
        let model = Model::read(&p, IDS);
        assert_eq!(model.is_some(), allowed);

        if let Some(model) = model {
            assert_eq!(model.charges.len(), 1);
            assert_eq!(model.charges[0].col, 13);
            let result = solve_milp(&p, IDS, Settings::default(), 1).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(result.incumbent.unwrap().objective, optimum(2.5));
        }
    }
}

#[test]
fn enforce_capacity_when_the_last_demand_is_added() {
    use super::support::Plan;

    for sign in [-1., 1.] {
        let mut p = fixture(5.5, sign, true, true);
        let mut cost = p.objective().to_vec();
        cost[10] = 4.;
        cost[11] = -5.;
        p.set_objective(cost).unwrap();
        let model = Model::read(&p, IDS).unwrap();
        let prices = model.prices(&p, Some(&[0.])).unwrap();
        let mut work = boxes::Workspace::default();
        let mut plan = Plan::default();
        plan.anchor[0] = 0;
        plan.anchor[1] = 2;

        // The first demand consumes at most twelve of thirteen units.
        // Routing all of the second through route 2 then needs fourteen.
        assert!(!model.responses[0].limits[0].partial);
        assert!(work.prepare(&model, &prices, &plan, false).is_some());
        assert!(work.prepare(&model, &prices, &plan, true).is_none());
        plan.anchor[0] = 1;
        let region = work.prepare(&model, &prices, &plan, true).unwrap();

        // Even a zero-volume response must choose a switch.
        assert!(work.lower(&prices.kinks, &region, i64::MAX / 4) < i64::MAX / 4);
        assert_eq!(model.routes[work.selected[1]].switch(), 11);
    }
}

fn crossing_prices(sign: f64, discount: bool) -> Problem {
    // All three faces meet at x=2,y=1. In the second tariff the
    // price of x falls when the y-only face becomes active.
    let (planes, cx, cy) = if discount {
        ([(1., 2., 0.), (0., 5., -1.), (3., 1., -3.)], 1.25, 2.5)
    } else {
        ([(0., 0., 0.), (0., 3., -3.), (3., 0., -6.)], 1., 1.)
    };

    // Add (x0+x1)/8 to each face and subtract it from the offset.
    let p = instance(5., sign, true);
    let mut terms = Vec::new();
    let mut lo = p.row_bounds().lower().to_vec();
    let mut hi = p.row_bounds().upper().to_vec();

    for i in 0..11 {
        terms.extend(read::entries(&p, i).map(|(j, a)| (i, j, a)));
    }

    for (k, (x, y, b)) in planes.into_iter().enumerate() {
        let i = k + 11;
        terms.extend([
            (i, 0, -(x + 0.125) * sign),
            (i, 1, -0.125 * sign),
            (i, 12, sign),
        ]);

        if y != 0. {
            terms.push((i, 2, -y * sign));
        }

        if sign > 0. {
            lo[i] = b;
        } else {
            hi[i] = -b;
        }
    }

    Problem::minimize(
        vec![
            0., cx, 0., cy, 0., 3., 0.125, 0.125, 0.125, 0.125, 0., 0., 1.,
        ],
        Csr::from_triplets(14, 13, terms).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        p.var_bounds().clone(),
    )
    .unwrap()
    .with_offset(-0.75)
    .unwrap()
}

#[test]
fn prove_a_joint_split_at_crossing_prices() {
    for s in [-1., 1.] {
        for (discount, objective) in [(false, 5.5_f64), (true, 12.)] {
            let p = crossing_prices(s, discount);
            let mut model = Model::read(&p, IDS).unwrap();

            for tilt in [0., 0.25, 0.5, 1.] {
                let prices = model.prices(&p, Some(&[tilt])).unwrap();
                let (point, bound) = model
                    .search(target(&p), &prices, || false, || {}, PROJECTED_WORK)
                    .unwrap();
                assert_eq!(point.x[..4], [2., 4., 1., 1.]);
                assert_eq!(point.objective, objective);
                assert!(
                    bound <= objective && objective - bound <= objective * 1e-8,
                    "{s} {discount} {tilt} {bound}"
                );
            }
        }
    }
}

#[test]
fn pricing_the_second_and_third_faces_preserves_the_original_first() {
    for s in [-1., 1.] {
        let p = crossing_prices(s, true);
        let mut model = Model::read(&p, IDS).unwrap();
        model.split_tariffs(&p).unwrap();
        let original = model.charges[0].faces.clone();
        let projection = model.projection(&p).unwrap();
        assert_eq!(projection.num_rows(), 7);
        let mut weights = vec![0.; projection.num_vars()];
        assert!(model.choose_faces(&mut []).is_none());
        weights[0] = 0.25;
        *weights.last_mut().unwrap() = 0.75;
        model.choose_faces(&mut weights).unwrap();
        assert_eq!(weights[0], 0.75);
        assert_eq!(
            model.charges[0].faces,
            [original[1], original[2], original[0]]
        );
        let prices = model.prices(&p, Some(&weights)).unwrap();
        let (point, bound) = model
            .search(target(&p), &prices, || false, || {}, PROJECTED_WORK)
            .unwrap();
        assert_eq!(point.x[..4], [2., 4., 1., 1.]);
        assert_eq!(point.objective, 12.);
        assert!(bound <= 12. && 12. - bound <= 12e-8);
    }
}

#[test]
fn no_charge_on_some_switches_does_not_prevent_splits() {
    for s in [-1., 1.] {
        for mask in 1..15 {
            let mut p = instance(2.5, s, true);
            let mut cost = p.objective().to_vec();
            let mut expected = optimum(2.5);

            for (j, fee) in cost[6..10].iter_mut().enumerate() {
                if mask & (1 << j) != 0 {
                    if j != 3 {
                        expected -= *fee;
                    }

                    *fee = 0.;
                }
            }

            // The fourth route can itself become cheaper to open.
            // Every unit on it still pays more than it can save.
            p.set_objective(cost).unwrap();
            let (point, lower) = trial(&p, IDS, 1e-8, || false, || {}, |_| None).unwrap();
            assert_eq!(point.objective, expected, "mask={mask}");
            assert!(
                lower <= expected && expected - lower <= expected * 1e-8,
                "mask={mask}"
            );
        }
    }
}
