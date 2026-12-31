use super::*;
use crate::{Bounds, Csr};

fn instance(terminal: bool, mixed: bool) -> (Problem, Vec<usize>) {
    scaled(terminal, mixed, 1., 0.)
}

fn scaled(terminal: bool, mixed: bool, quantity: f64, extra: f64) -> (Problem, Vec<usize>) {
    // Each product has a gate and a balance in both periods. The final
    // period is one unit short of making all four units of product A
    // and one unit of product B with both setup times.
    let mut cost = vec![5., 4., 5., 4., 0., 0., 0., 0., 1., 5.];
    let mut upper = vec![1., 1., 1., 1., 10., 10., 10., 10., 3., 3.];
    let mut rows = vec![
        vec![(0, -4.), (4, 1.)],
        vec![(1, -1.), (5, 1.)],
        vec![(2, -4.), (6, 1.)],
        vec![(3, -1.), (7, 1.)],
        vec![(4, 1.), (8, -1.)],
        vec![(5, 1.), (9, -1.)],
        vec![(6, 1.), (8, 1.)],
        vec![(7, 1.), (9, 1.)],
        vec![(0, 1.), (1, 1.), (4, 1.), (5, 1.)],
        vec![(2, 1.), (3, 1.), (6, 1.), (7, 1.)],
    ];

    if terminal {
        for j in 0..2 {
            rows[6 + j].push((10 + j, -1.));
            upper.push(f64::INFINITY);
            cost.push(0.);
        }
    }

    let mut hi = vec![0., 0., 0., 0., 0., 1., 4., 1., 4., 6.];

    for fee in &mut cost[..4] {
        *fee *= quantity;
    }

    for cap in &mut upper[4..] {
        *cap *= quantity;
    }

    for side in &mut hi {
        *side *= quantity;
    }
    hi[8] += extra;
    let mut lo = hi.clone();
    let mut entries = Vec::new();

    for (i, row) in rows.iter().enumerate() {
        if !(4..8).contains(&i) {
            lo[i] = f64::NEG_INFINITY;
        }
        let k = if mixed && i % 3 != 0 { -3. } else { 1. };

        if k < 0. {
            std::mem::swap(&mut lo[i], &mut hi[i]);
        }
        lo[i] *= k;
        hi[i] *= k;

        for &(j, x) in row {
            let factor = if j < 4 { quantity } else { 1. };
            entries.push((i, j, x * k * factor));
        }
    }

    let n = cost.len();
    let p = Problem::minimize(
        cost,
        Csr::from_triplets(10, n, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; n], upper).unwrap(),
    )
    .unwrap();

    (p, vec![2, 1, 3, 0])
}

#[test]
fn shared_capacity_can_force_a_split_order() {
    for terminal in [false, true] {
        for mixed in [false, true] {
            let (p, ids) = instance(terminal, mixed);
            let mut work =
                MilpSolution::presolve(crate::MilpStatus::Infeasible, std::time::Duration::ZERO);
            let (lower, point) = solve(&p, &ids, &mut work, 100, || false).unwrap();
            assert_eq!(work.nodes, 0);
            let point = point.unwrap();
            assert_eq!(lower, 19.);
            assert_eq!(point.objective, 19.);
            assert_eq!(point.violation, 0.);
            assert_eq!(&point.x[4..10], &[1., 1., 3., 1., 1., 0.]);
            assert!(solve(&p, &ids, &mut work, 100, || true).is_none());
        }
    }
}

#[test]
fn shared_capacity_uses_reduced_limits_and_restores_original_costs() {
    for k in [12_001., 100_000., 1_000_000.] {
        for mixed in [false, true] {
            let (mut p, ids) = scaled(true, mixed, k, 0.);
            p.set_offset(-11.).unwrap();

            let mut work =
                MilpSolution::presolve(crate::MilpStatus::Infeasible, std::time::Duration::ZERO);
            let (lower, point) = solve(&p, &ids, &mut work, 100, || false).unwrap();
            let point = point.unwrap();
            assert_eq!(work.nodes, 0);
            assert_eq!(lower, 19. * k - 11.);
            assert_eq!(point.objective, lower);
            assert_eq!(point.violation, 0.);
            assert_eq!(&point.x[4..10], &[k, k, 3. * k, k, k, 0.]);
        }
    }
}

#[test]
fn excessive_quantities_need_exactly_compatible_units() {
    let k = 100_000_f64;

    for extra in [1., -1., (4. * k).next_down() - 4. * k] {
        let (p, ids) = scaled(true, false, k, extra);
        assert!(Model::read(&p, &ids, &|| false).is_none());
    }
    let (mut p, ids) = scaled(true, true, k, 0.);
    let mut cost = p.objective().to_vec();
    cost[0] += 1.;
    p.set_objective(cost).unwrap();
    assert!(Model::read(&p, &ids, &|| false).is_none());
}

#[test]
fn capacities_keep_their_price_when_each_product_uses_its_own_balances() {
    use crate::pdlp::milp::units::reprice;
    for terminal in [false, true] {
        for mixed in [false, true] {
            let (p, ids) = instance(terminal, mixed);

            for mut pattern in 0..81 {
                let shifted = reprice(&p, |_| {
                    let w = [-3.5, 0., 0.125][pattern % 3];
                    pattern /= 3;
                    w
                });

                let mut work = MilpSolution::presolve(
                    crate::MilpStatus::Infeasible,
                    std::time::Duration::ZERO,
                );
                let (lower, point) = solve(&shifted, &ids, &mut work, 100, || false).unwrap();
                let point = point.unwrap();
                assert_eq!(
                    (work.nodes, lower, point.objective, point.violation),
                    (0, 19., 19., 0.)
                );
                assert_eq!(p.objective_value(&point.x), 19.);
                assert_eq!(&point.x[4..10], &[1., 1., 3., 1., 1., 0.]);
            }
        }
    }
}

#[test]
fn repricing_keeps_large_one_time_fees() {
    for mixed in [true, false] {
        let (mut p, ids) = instance(true, mixed);
        // The second product must open on the first date. Moving
        // eighths of a tick changes the scale of its one-time fee.
        let mut cost = p.objective().to_vec();
        cost[1] = f64::from(1 << 20);
        p.set_objective(cost).unwrap();
        let q = crate::pdlp::milp::units::reprice(&p, |_| -0.125);
        let mut result =
            MilpSolution::presolve(crate::MilpStatus::Infeasible, std::time::Duration::ZERO);
        let (lower, plan) = solve(&q, &ids, &mut result, 100, || false).unwrap();
        let point = plan.unwrap();
        assert_eq!(lower, f64::from((1 << 20) + 15));
        assert_eq!(p.objective_value(&point.x), lower);
        assert_eq!(
            (result.nodes, point.objective, point.violation),
            (0, lower, 0.)
        );
        let finer = crate::pdlp::milp::units::reprice(&p, |_| 0.0625);
        assert!(Model::read(&finer, &ids, &|| false).is_none());
    }
}

#[test]
fn do_not_discard_profitable_surplus_on_one_product() {
    let (p, ids) = instance(true, true);
    let mut repriced = crate::pdlp::milp::units::reprice(&p, |i| (i as f64) * 0.25);
    let mut cost = repriced.objective().to_vec();
    cost[10] -= 1.;
    repriced.set_objective(cost).unwrap();
    assert!(Model::read(&repriced, &ids, &|| false).is_none());
}

#[test]
fn shuffling_gates_preserves_the_order_of_each_product() {
    let (p, ids) = instance(true, true);
    let mut draw = crate::pdlp::milp::random_index(848583);
    let mut order: Vec<_> = (0..p.num_rows()).collect();

    for _ in 0..96 {
        for i in 1..order.len() {
            order.swap(i, draw(i + 1));
        }

        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();

        for (i, &r) in order.iter().enumerate() {
            let (cols, a) = p.constraints().row(r);
            entries.extend(cols.iter().zip(a).map(|(&j, &v)| (i, j as usize, v)));
            lo.push(p.row_bounds().lower()[r]);
            hi.push(p.row_bounds().upper()[r]);
        }

        let q = p
            .with_linear_rows(
                Csr::from_triplets(p.num_rows(), p.num_vars(), entries).unwrap(),
                Bounds::new(lo, hi).unwrap(),
            )
            .unwrap();

        let model = Model::read(&q, &ids, &|| false).unwrap().0;
        let (paths, rest) = model.lots.as_chunks::<2>();
        assert!(rest.is_empty());
        assert_eq!(paths.len(), 2);

        for [first, second] in paths {
            let j = first.stage.switch;
            assert!(j < 2);
            assert_eq!(second.stage.switch, j + 2);
        }

        let mut x = vec![0.; p.num_vars()];
        assert_eq!(stock::solve(&model, &mut x, &|| false), Some(19));
        assert_eq!(candidate(&p, x, &ids, 0.).unwrap().objective, 19.);
    }

    assert!(Model::read(&p, &[0, 1, 1, 3], &|| false).is_none());
}

#[test]
fn a_setup_must_use_the_same_resource_as_its_production() {
    let (p, ids) = instance(false, false);
    let mut triples = Vec::new();

    for i in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(i);

        for (&j, &v) in cols.iter().zip(a) {
            let j = match (i, j) {
                (8, 0) => 2,
                (9, 2) => 0,
                _ => j,
            };
            triples.push((i, j as usize, v));
        }
    }
    let other = Problem::minimize(
        p.objective().to_vec(),
        Csr::from_triplets(p.num_rows(), p.num_vars(), triples).unwrap(),
        p.row_bounds().clone(),
        p.var_bounds().clone(),
    )
    .unwrap();
    assert!(Model::read(&other, &ids, &|| false).is_none());
}

#[test]
fn a_large_cartesian_product_exits_before_reserving_the_table() {
    let (p, ids) = instance(false, false);
    let mut model = Model::read(&p, &ids, &|| false).unwrap().0;

    for lot in &mut model.lots {
        lot.stage.data[5] = LIMIT;
    }
    assert!(stock::solve(&model, &mut [], &|| false).is_none());
}

#[test]
fn required_setups_bound_other_products_even_with_unlimited_storage() {
    let (p, ids) = instance(true, true);
    let mut model = Model::read(&p, &ids, &|| false).unwrap().0;

    for lot in &mut model.lots {
        lot.stage.data[5] = LIMIT;
    }
    model.tighten().unwrap();
    // B needs one unit and its own setup in both periods. Only
    // one unit of A can be carried into period two.
    assert_eq!(model.at(0, 0).stage.data[5], 1);
    assert_eq!(model.at(1, 0).stage.data[5], 0);
    assert_eq!(model.at(0, 1).stage.data[5], 0);
    assert_eq!(model.at(1, 1).stage.data[5], 0);
    let mut x = vec![0.; p.num_vars()];
    assert_eq!(stock::solve(&model, &mut x, &|| false), Some(19));
    model.capacity[0] = 1;
    assert!(model.tighten().is_none());
}

#[test]
fn scarce_dates_can_move_together_across_a_price_tie() {
    // The first date must serve both initial demands. The second
    // has room to order two additional units for the final date.
    // Product B then saves a six-unit setup for two units of holding.
    // A could save five for four. Splitting saves neither setup.
    for scale in [4096, 7001, 10_000] {
        for reverse in [false, true] {
            let products = [
                [[1, 3, 2, 0], [2, 2, 0, 2], [2, 5, 0, 0]],
                [[1, 1, 0, 0], [1, 3, 0, 1], [2, 6, 0, 2]],
            ];

            let mut model = line(vec![2 * scale, 5 * scale, 2 * scale], 2, |j, t| {
                let j = if reverse { 1 - j } else { j };
                let [d, fee, unit, hold] = products[j][t];
                let limit = if j == 0 { 5 * scale } else { 4 * scale };
                ([d * scale, limit, fee * scale, unit, hold, limit], 0)
            });
            model.tighten().unwrap();
            assert!(repair::clipped(&model));
            let mut plan = [0.; 18];
            let mut tolls = [0; 3];
            let result = price::lower(&model, &mut tolls, &mut plan, &|| false);
            assert_eq!(result, (18 * i64::from(scale), true));
            assert_eq!(value(&model, &plan), result.0);
            let interrupted = std::cell::Cell::new(false);
            let stopped =
                price::lower(&model, &mut tolls, &mut plan, &|| interrupted.replace(true));
            assert!(!stopped.1 && stopped.0 <= result.0);
        }
    }
}

#[test]
fn line_prices_never_exclude_split_supply_or_zero_demand() {
    // Vary demand, setup times, holding charges and production
    // prices on short products with a shared final bottleneck.
    let (p, ids) = instance(true, false);
    let mut model = Model::read(&p, &ids, &|| false).unwrap().0;
    let mut closed = 0;
    let mut open = 0;

    let mut x = vec![0.; p.num_vars()];

    for mask in 0..4096u32 {
        for (i, lot) in model.lots.iter_mut().enumerate() {
            let code = (mask >> (3 * i)) & 7;
            lot.stage.data = [
                code % 3,
                4,
                code * 2,
                7 - code,
                (code + 1) % 3,
                if i % 2 == 0 { 3 } else { 0 },
            ];

            lot.time = code >> 2;
        }

        let Some(cost) = stock::solve(&model, &mut x, &|| false) else {
            continue;
        };

        let mut tolls = [0; 2];

        let mut plan = vec![0.; x.len()];
        let (mut bound, found) = price::lower(&model, &mut tolls, &mut plan, &|| false);

        if found {
            assert_eq!(bound, cost as i64);
        }

        assert!(
            bound <= cost as i64,
            "mask {mask}, lower {bound}, optimum {cost}"
        );

        // Variable metric steps can generate arbitrary nonnegative
        // prices. Even interrupted attempts must keep valid bounds.
        let mut scaled = bound * price::SCALE;
        let stopped = std::cell::Cell::new(0);
        let budget = 1 + mask % 8;
        let accepted = price::columns::support(&model, &tolls, &mut scaled, &mut plan, &|| {
            let count = stopped.get();
            stopped.set(count + 1);
            count == budget
        });
        assert!(scaled <= cost as i64 * price::SCALE);

        if accepted {
            assert_eq!(price::rounded(scaled), cost as i64);
        }

        if bound == cost as i64 {
            closed += 1;
        } else {
            open += 1;
        }

        repair::schedule(&model, &mut tolls, &mut bound, None, &mut plan, &|| false);
        assert!(
            bound <= cost as i64,
            "mask {mask}, adjusted {bound}, optimum {cost}"
        );
    }
    assert!(closed > 100 && open > 100);
    assert_eq!(
        price::lower(
            &model,
            &mut [0; PERIODS][..model.capacity.len()],
            &mut [],
            &|| true
        ),
        (0, false)
    );
}

#[test]
fn long_paths_keep_charges_exact_at_the_supported_limits() {
    let (p, ids) = instance(false, false);
    let mut lot = Model::read(&p, &ids, &|| false).unwrap().0.lots[0];
    lot.stage.data = [0, LIMIT, 1 << 23, LIMIT, LIMIT, LIMIT];
    lot.time = LIMIT;
    let mut model = Model {
        lots: vec![lot; PRODUCTS * PERIODS],
        capacity: vec![LIMIT; PERIODS],
    };

    for path in model.lots.as_chunks_mut::<PERIODS>().0 {
        path[PERIODS - 1].stage.data[0] = LIMIT;
        path[0].time = 0;
    }

    let (lower, _) = price::lower(&model, &mut [0; PERIODS], &mut [0.; 10], &|| false);
    assert!(lower >= PRODUCTS as i64 * i64::from(LIMIT).pow(2));
}

#[test]
fn residual_line_plans_are_checked_against_the_split_order() {
    for terminal in [false, true] {
        let (p, ids) = instance(terminal, true);
        let model = Model::read(&p, &ids, &|| false).unwrap().0;

        let mut x = vec![0.; p.num_vars()];
        let mut tolls = [0; PERIODS];
        let (mut bound, _) = price::lower(&model, &mut tolls[..2], &mut x, &|| false);
        assert!(repair::schedule(
            &model,
            &mut tolls[..2],
            &mut bound,
            None,
            &mut x,
            &|| false
        ));
        let best = candidate(&p, x, &ids, 0.).unwrap();
        assert_eq!(best.objective, 19.);
        assert!(bound <= 19);
        assert!(!repair::schedule(
            &model,
            &mut tolls[..2],
            &mut bound,
            None,
            &mut [],
            &|| true
        ));
    }
}

pub(super) fn line(
    capacity: Vec<u32>,
    items: usize,
    mut data: impl FnMut(usize, usize) -> ([u32; 6], u32),
) -> Model {
    let n = capacity.len();
    let mut lots = Vec::new();

    for j in 0..items {
        for t in 0..n {
            let (data, time) = data(j, t);
            let col = u16::try_from(3 * lots.len()).unwrap();
            let stage = Stage {
                produce: col,
                switch: col + 1,
                stock: Some(col + 2),
                data,
            };
            lots.push(Lot { stage, time });
        }
    }
    Model { capacity, lots }
}

pub(super) fn value(model: &Model, x: &[f64]) -> i64 {
    let n = model.capacity.len();
    let mut load = [0; PERIODS];
    let mut value = 0;

    for (i, lot) in model.lots.iter().enumerate() {
        let t = i % n;
        let [d, limit, fee, unit, hold, max_stock] = lot.stage.data;
        let q = x[3 * i];
        let open = x[3 * i + 1];
        let stock = x[3 * i + 2];
        let prior = if t == 0 { 0. } else { x[3 * i - 1] };
        assert_eq!(open, f64::from(q > 0.));
        assert_eq!(q.fract(), 0.);
        assert!((0. ..=f64::from(limit)).contains(&q));
        assert_eq!(prior + q, f64::from(d) + stock);
        assert!((0. ..=f64::from(max_stock)).contains(&stock));
        load[t] += q as u32 + lot.time * (open as u32);
        value += i64::from(unit) * q as i64
            + i64::from(fee) * open as i64
            + i64::from(hold) * stock as i64;
    }

    for (used, allowed) in load.iter().zip(&model.capacity) {
        assert!(used <= allowed);
    }

    value
}

#[test]
fn a_clipped_repair_only_writes_a_strict_improvement() {
    let model = line(vec![5, 5], 2, |_, t| {
        ([2, 3, 1, 1, 1, if t == 0 { 4096 } else { 0 }], 0)
    });
    assert!(repair::clipped(&model));
    let mut bound = 9;
    let mut x = [-1.; 12];
    assert!(!repair::schedule(
        &model,
        &mut [0; 2],
        &mut bound,
        Some(12),
        &mut x,
        &|| false
    ));
    assert_eq!(x, [-1.; 12]);
    assert!(repair::schedule(
        &model,
        &mut [0; 2],
        &mut bound,
        Some(13),
        &mut x,
        &|| false
    ));
    assert_eq!(value(&model, &x), 12);
    assert_eq!(bound, 9);
}

#[test]
fn alternating_large_and_small_stock_rows_share_one_cost_buffer() {
    for n in [5, 6, PERIODS] {
        let mut capacity = vec![2; n];
        capacity[0] = 6;
        capacity[1] = 0;
        capacity[2] = 0;
        let model = line(capacity, 2, |j, t| {
            let stock = if t < 2 {
                4
            } else if t == n - 2 {
                10
            } else {
                0
            };
            ([1, 5, 0, 1, 1 + j as u32, stock], 0)
        });

        let mut x = vec![0.; n * 6];
        let expected = 2 * n as u64 + 9;
        assert_eq!(stock::solve(&model, &mut x, &|| false), Some(expected));
        assert_eq!(value(&model, &x), expected as i64);
    }
}

#[test]
fn an_interior_line_price_can_separate_two_demand_blocks() {
    let m = line(vec![5004, 5001], 2, |j, t| {
        let unit = if t == 0 { 0 } else { 4 + 8 * j as u32 };
        (
            [
                if t == 0 { 1 } else { 5000 },
                5001,
                1,
                unit,
                1,
                if t == 0 { 5000 } else { 0 },
            ],
            1,
        )
    });

    let mut x = [0.; 12];
    let mut tolls = [0; 2];
    let (lower, found) = price::lower(&m, &mut tolls, &mut x, &|| false);
    assert!(found);
    assert_eq!(lower, 25003);
    assert_eq!(value(&m, &x), lower);
    assert!(tolls[0] > 3 * price::SCALE && tolls[0] < 11 * price::SCALE);
}

#[test]
fn rounding_allows_an_alternative_path_when_a_line_is_already_full() {
    // At equal prices, taking the individually cheapest order for
    // both items overloads one date. One can switch for less than a
    // whole unit of priced cost.
    let m = line(vec![5004, 5001], 2, |_, t| {
        let unit = if t == 0 { 0 } else { 4 };
        (
            [
                if t == 0 { 1 } else { 5000 },
                5001,
                1,
                unit,
                1,
                if t == 0 { 5000 } else { 0 },
            ],
            1,
        )
    });

    let mut x = [0.; 12];
    let (lower, found) = price::lower(&m, &mut [0; 2], &mut x, &|| false);
    assert!(found);
    assert_eq!(lower, 25003);
    assert_eq!(value(&m, &x), lower);
    assert_eq!(x[2] + x[8], 5000.);
}
