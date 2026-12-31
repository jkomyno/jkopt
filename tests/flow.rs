//! Fixed-charge flow recognition, independent solutions and device agreement.

use jkopt::{Bounds, Csr, Device, MilpMethod, MilpStatus, Problem, Settings, solve_milp};

// Each path has two stages, in reverse row order and with switches first.
fn paths(count: usize, limit: f64, demand: f64) -> Problem {
    let mut a = Vec::new();

    for i in 0..count {
        for (r, j, v) in [
            (0, 1, -6.),
            (0, 4, 1.),
            (1, 2, 1.),
            (1, 4, 1.),
            (2, 0, -7.),
            (2, 3, 1.),
            (3, 3, 1.),
            (3, 2, -1.),
        ] {
            a.push((4 * i + r, 5 * i + j, v));
        }
    }

    Problem::minimize(
        [4., 7., 1., 2., 8.].repeat(count),
        Csr::from_triplets(count * 4, count * 5, a).unwrap(),
        Bounds::new(
            [f64::NEG_INFINITY, demand, f64::NEG_INFINITY, 1.].repeat(count),
            [0., demand, 0., 1.].repeat(count),
        )
        .unwrap(),
        Bounds::new(vec![0.; count * 5], [1., 1., limit, 7., 6.].repeat(count)).unwrap(),
    )
    .unwrap()
    .with_offset(-2.)
    .unwrap()
}

fn check(device: Device, count: usize, limit: u32, demand: u32) {
    let original = paths(count, limit.into(), demand.into());
    let mut repriced = original.clone();
    let mut prices = original.objective().to_vec();
    let mut base = original.offset();

    // Add signed multiples of production and delivery balances.
    // The switches keep their prices. Some paths now have a
    // negative production cost or a negative holding cost.
    let (stages, tail) = prices.as_chunks_mut::<5>();
    assert!(tail.is_empty());

    for (i, [_, _, stock, production, delivery]) in stages.iter_mut().enumerate() {
        let (first, last) = if i % 2 == 0 {
            (-3.5, 0.125)
        } else {
            (2., -10.25)
        };
        *stock += last - first;
        *production += first;
        *delivery += last;
        base -= first + last * f64::from(demand);
    }

    repriced.set_objective(prices).unwrap();
    repriced.set_offset(base).unwrap();

    for model in [&original, &repriced] {
        check_prices(device, model, &original, count, limit, demand);
    }
}

fn check_prices(
    device: Device,
    p: &Problem,
    original: &Problem,
    count: usize,
    limit: u32,
    demand: u32,
) {
    let cols = (0..count)
        .flat_map(|i| [i * 5, i * 5 + 1])
        .collect::<Vec<_>>();

    let result = solve_milp(
        p,
        &cols,
        Settings {
            device,
            ..Settings::default()
        },
        1,
    )
    .unwrap();

    let expected = (0..=6.min(limit).min(demand))
        .filter(|s| demand - s <= 6)
        .map(|s| 4 + 2 * (s + 1) + s + 8 * (demand - s) + 7 * u32::from(s < demand))
        .min();
    assert_eq!(result.method, MilpMethod::FixedChargeFlow(device));
    assert_eq!(result.nodes, 0);

    if let Some(value) = expected {
        assert_eq!(result.status, MilpStatus::Optimal);
        let point = result.incumbent.unwrap();
        assert_eq!(point.objective, value as f64 * count as f64 - 2.);
        assert_eq!(original.objective_value(&point.x), point.objective);
        assert_eq!(point.violation, 0.);
        assert_eq!(result.best_bound, Some(point.objective));
    } else {
        assert_eq!(result.status, MilpStatus::Infeasible);
    }
}

#[test]
fn path_cost_matches_all_two_stage_inventory_choices() {
    for stock in [0, 1, 2, 5, 17, 32, 127, 128, 65535] {
        for demand in 0..15 {
            check(Device::Cpu, 3, stock, demand);
        }
    }
}

#[test]
fn fractional_demands_preserve_continuous_quantities() {
    let p = paths(1, 2., 0.5);
    let r = solve_milp(&p, &[0, 1], Settings::default(), 100).unwrap();
    assert_eq!(r.status, MilpStatus::Optimal);
    assert!(r.nodes > 0);
    assert_eq!(r.incumbent.unwrap().x, [1., 0., 0.5, 1.5, 0.]);
}

#[cfg(all(feature = "wgpu", not(target_family = "wasm")))]
#[test]
fn independent_gpu_paths_handle_partial_lanes_and_infeasibility() {
    for (count, stock, demand) in [
        (1, 0, 1),
        (23, 6, 7),
        (33, 32, 6),
        (3, 127, 12),
        (2, 32, 14),
    ] {
        check(Device::Wgpu, count, stock, demand);
    }
}

#[test]
fn reversed_setup_rows_keep_both_sides_of_a_ranged_gate() {
    // Demand fixes production at two. Opening the lane leaves 3 - 2 = 1.
    for (upper, status) in [
        (f64::INFINITY, MilpStatus::Optimal),
        (0.5, MilpStatus::Infeasible),
    ] {
        let p = Problem::minimize(
            vec![5., 2.],
            Csr::from_triplets(2, 2, [(0, 0, 3.), (0, 1, -1.), (1, 1, 1.)]).unwrap(),
            Bounds::new(vec![0., 2.], vec![upper, 2.]).unwrap(),
            Bounds::new(vec![0., 0.], vec![1., 3.]).unwrap(),
        )
        .unwrap();
        let r = solve_milp(&p, &[0], Settings::default(), 100).unwrap();
        assert_eq!(r.status, status);

        if upper.is_infinite() {
            assert_eq!(r.method, MilpMethod::FixedChargeFlow(Device::Cpu));
            assert_eq!(r.nodes, 0);
            assert_eq!(r.incumbent.unwrap().objective, 9.);
        }
    }
}
