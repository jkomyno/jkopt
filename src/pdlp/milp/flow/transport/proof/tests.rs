use super::*;
use crate::pdlp::milp::random_index;
use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

const IDS: [usize; 6] = [11, 7, 9, 10, 8, 6];

// Two suppliers and three buyers. Alternate the signs of both
// margins and gates. Omit explicit flow bounds on half the lanes.
fn instance(amounts: [i32; 5], costs: [[i32; 2]; 6], cap: i32, side: f64) -> Problem {
    let mut lo = vec![f64::NEG_INFINITY; 12];
    let mut hi = vec![0.; 12];
    let mut limits = vec![1.; 12];
    let mut terms = Vec::new();
    let mut prices = vec![0.; 12];
    let sign = |i: usize| if i.is_multiple_of(2) { 1. } else { -1. };

    for (i, q) in amounts.into_iter().enumerate() {
        lo[i] = sign(i) * f64::from(q);
        hi[i] = lo[i];
    }
    for (k, [fixed, rate]) in costs.into_iter().enumerate() {
        let i = k / 3;
        let j = 2 + k % 3;
        let upper = if k == 0 {
            cap
        } else {
            amounts[i].min(amounts[j])
        };

        let gate = 5 + k;
        prices[k] = f64::from(rate);
        prices[k + 6] = f64::from(fixed);
        limits[k] = if k % 2 == 0 {
            f64::INFINITY
        } else {
            f64::from(upper)
        };

        if sign(k) < 0. {
            lo[gate] = 0.;
            hi[gate] = f64::INFINITY;
        }
        terms.extend([
            (i, k, sign(i)),
            (j, k, sign(j)),
            (gate, k, sign(k)),
            (gate, k + 6, -sign(k) * f64::from(upper)),
        ]);
    }
    terms.push((11, 0, 1.));
    hi[11] = side;

    Problem::minimize(
        prices,
        Csr::from_triplets(12, 12, terms).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; 12], limits).unwrap(),
    )
    .unwrap()
    .with_offset(0.625)
    .unwrap()
}

fn enumerate(amounts: [i32; 5], costs: [[i32; 2]; 6], cap: i32) -> Option<i32> {
    let [a, _, c, d, e] = amounts;
    let mut best = None;

    for x in 0..=cap.min(c) {
        for y in 0..=d {
            let z = a - x - y;

            if !(0..=e).contains(&z) {
                continue;
            }
            let shipments = [x, y, z, c - x, d - y, e - z];
            let bill = shipments
                .into_iter()
                .zip(costs)
                .filter(|(q, _)| *q > 0)
                .map(|(q, [fixed, rate])| fixed + rate * q)
                .sum::<i32>();
            best = Some(best.map_or(bill, |prior: i32| prior.min(bill)));
        }
    }

    best
}

#[test]
fn separate_margin_costs_agree_with_every_feasible_shipment() {
    let mut draw = random_index(712315);
    let mut feasible = 0;

    for _ in 0..1024 {
        let [c, d, e] = std::array::from_fn(|_| 1 + draw(5) as i32);
        let a = 1 + draw((c + d + e - 1) as usize) as i32;
        let amounts = [a, c + d + e - a, c, d, e];
        let costs = std::array::from_fn(|_| [draw(16) as i32, draw(12) as i32 - 4]);
        let cap = draw((c + 1) as usize) as i32;
        let expected = enumerate(amounts, costs, cap);
        let p = instance(amounts, costs, cap, 100.);
        let answer = solve(&p, &IDS, 0., || false);
        assert_eq!(
            answer.as_ref().map(|x| x.objective),
            expected.map(|v| f64::from(v) + 0.625),
            "{amounts:?} {cap} {costs:?} read {}",
            read(&p, &IDS).is_some()
        );

        if let Some(point) = answer {
            feasible += 1;
            assert_eq!(point.violation, 0.);
        }
    }
    assert!(feasible > 700);
}

#[test]
fn a_short_gate_and_an_independent_closure_both_limit_the_plan() {
    let amounts = [3, 3, 2, 2, 2];
    let costs = [[2, 0], [1, 1], [9, 9], [7, 8], [1, 1], [1, 0]];

    for (cap, side, effective) in [(2, 100., 2), (1, 100., 1), (2, 0., 0)] {
        let p = instance(amounts, costs, cap, side);
        let expected = f64::from(enumerate(amounts, costs, effective).unwrap()) + 0.625;
        let result = solve_milp(&p, &IDS, Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.nodes, 0);
        assert_eq!(result.best_bound, Some(expected));
        assert_eq!(result.incumbent.unwrap().objective, expected);
    }

    let p = instance(amounts, costs, 2, 0.5);
    assert!(solve(&p, &IDS, 1e-8, || false).is_none());
}

#[test]
fn stop_callbacks_and_small_residuals_are_respected() {
    let amounts = [3, 3, 2, 2, 2];
    let costs = [[2, 0], [1, 1], [9, 9], [7, 8], [1, 1], [1, 0]];
    let p = instance(amounts, costs, 2, 2. - 2e-9);
    assert!(solve(&p, &IDS, 1e-9, || false).is_none());
    assert!(solve(&p, &IDS, 1e-8, || false).is_some());
    let calls = std::cell::Cell::new(0);
    assert!(
        solve(&p, &IDS, 1e-8, || {
            calls.set(calls.get() + 1);
            calls.get() > 2
        })
        .is_none()
    );
}

#[test]
fn margins_must_form_a_bipartite_graph() {
    assert!(colors(&[6, 9, 9, 6]).is_some());
    assert!(colors(&[6, 5, 3, 0]).is_none());
    let mut wide = [0; N];
    wide[0] = 1 << 63;
    wide[63] = 1;
    assert!(colors(&wide).is_some());
}

#[test]
fn compact_forests_match_nonnegative_shipments_and_reject_saturated_costs() {
    fn forest_cost(p: &Problem) -> Option<f64> {
        let (lanes, margins) = read(p, &IDS)?;
        let amounts = margins.into_iter().map(|q| q as usize).collect::<Vec<_>>();
        let mut neighbors = vec![0; amounts.len()];
        let edges = connect(p, &IDS, lanes, &amounts, &mut neighbors)?;
        let (x, total) =
            forest::allocate(&edges, &amounts, colors(&neighbors)?, p.num_vars(), &|| {
                false
            })?;
        let point = candidate(p, x, &IDS, 0.)?;
        assert_eq!(point.objective, f64::from(total) + p.offset());

        Some(f64::from(total))
    }

    let mut draw = random_index(57131);

    for _ in 0..1024 {
        let [c, d, e] = std::array::from_fn(|_| 1 + draw(12) as i32);
        let a = 1 + draw((c + d + e - 1) as usize) as i32;
        let amounts = [a, c + d + e - a, c, d, e];
        let costs = std::array::from_fn(|_| [draw(23) as i32, draw(9) as i32]);
        let p = instance(amounts, costs, c, 100.);
        assert_eq!(forest_cost(&p), enumerate(amounts, costs, c).map(f64::from));
    }

    let margins = [3, 3, 2, 2, 2];
    let p = instance(margins, [[21845, 0]; 6], 2, 100.);
    assert_eq!(forest_cost(&p), None);
    assert_eq!(solve(&p, &IDS, 0., || false).unwrap().objective, 87380.625);
    assert_eq!(forest_cost(&instance(margins, [[1, 0]; 6], 1, 100.)), None);
    assert_eq!(
        forest_cost(&instance(margins, [[0, 32768]; 6], 2, 100.)),
        None
    );
}

#[test]
fn reversed_prefixes_give_the_exact_conditional_cost_at_each_end() {
    fn minimum(rows: &[&[i64]], total: usize) -> i64 {
        let Some((head, others)) = rows.split_first() else {
            return if total == 0 { 0 } else { INF };
        };
        head.iter()
            .take(total + 1)
            .enumerate()
            .filter_map(|(q, &cost)| {
                let tail = minimum(others, total - q);
                (tail != INF).then_some(cost + tail)
            })
            .min()
            .unwrap_or(INF)
    }

    let mut draw = random_index(521739);

    for _ in 0..128 {
        let costs = std::array::from_fn(|_| [draw(50) as i32, draw(16) as i32 - 8]);
        let p = instance([4, 6, 2, 5, 3], costs, 1, 100.);
        let (lanes, margins) = read(&p, &IDS).unwrap();
        let amounts = margins.into_iter().map(|q| q as usize).collect::<Vec<_>>();
        let mut neighbors = vec![0; amounts.len()];
        let mut edges = connect(&p, &IDS, lanes, &amounts, &mut neighbors).unwrap();
        let mut table = Tables::new(&mut edges, &amounts);
        let mut budget = Budget {
            remaining: 1_000_000,
            stop: &|| false,
        };
        let (bound, minimums) =
            prices::price(&mut edges, &amounts, &mut table, &mut budget).unwrap();
        assert_eq!(bound, minimums.iter().sum::<i64>());

        for edge in &edges {
            for q in 0..=edge.cap {
                assert_eq!(
                    table.prices[edge.prices(0)][q] + table.prices[edge.prices(1)][q],
                    edge.cost(q)
                );
            }

            for (s, i) in edge.ends.into_iter().enumerate() {
                let mut rest = edges
                    .iter()
                    .filter(|e| e.flow != edge.flow)
                    .filter_map(|e| {
                        e.ends
                            .iter()
                            .position(|&endpoint| endpoint == i)
                            .map(|side| &table.prices[e.prices(side)])
                    })
                    .collect::<Vec<_>>();

                for q in 0..=edge.cap {
                    let others = minimum(&rest, amounts[i] - q);
                    let expected = if others == INF {
                        INF
                    } else {
                        edge.cost(q) + others - minimums[i]
                    };
                    assert_eq!(table.tails[edge.tails[s] + q], expected);
                }
                rest.push(&table.prices[edge.prices(s)]);
                assert_eq!(minimum(&rest, amounts[i]), minimums[i]);
            }
        }
    }
}

#[test]
fn enlarged_margins_and_individual_gates_share_the_shipment_unit() {
    let mut draw = random_index(732117);

    for _ in 0..256 {
        let amounts = [4, 6, 2, 5, 3];
        let costs = std::array::from_fn(|_| [draw(24) as i32, draw(9) as i32 - 2]);
        let cap = 1 + draw(2) as i32;
        let expected = enumerate(amounts, costs, cap).unwrap();
        let scale = 17 + draw(128) as i32;
        let p = instance(
            amounts.map(|i| i * scale),
            costs.map(|[fee, rate]| [fee * scale, rate]),
            cap * scale,
            1e6,
        );
        let point = solve(&p, &IDS, 0., || false).unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, f64::from(expected * scale) + 0.625);
    }
}

#[test]
fn scaled_capacity_and_margin_rows_keep_exact_ratios() {
    let prices = [[2, 0], [1, 1], [9, 9], [7, 8], [1, 1], [1, 0]];
    let p = instance([3, 3, 2, 2, 2], prices, 2, 100.);
    let original = solve(&p, &IDS, 0., || false).unwrap();
    let mut entries = Vec::new();
    let mut lo = p.row_bounds().lower().to_vec();
    let mut hi = p.row_bounds().upper().to_vec();

    for i in 0..p.num_rows() {
        let scale = [0.25, 3., 8., 7.][i % 4];
        let (cols, vs) = p.constraints().row(i);

        for (&j, &a) in cols.iter().zip(vs) {
            entries.push((i, j as usize, scale * a));
        }

        lo[i] *= scale;
        hi[i] *= scale;
    }
    let rewritten = Problem::minimize(
        p.objective().to_vec(),
        Csr::from_triplets(p.num_rows(), p.num_vars(), entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        p.var_bounds().clone(),
    )
    .unwrap()
    .with_offset(p.offset())
    .unwrap();
    assert_eq!(
        solve(&rewritten, &IDS, 0., || false).unwrap().objective,
        original.objective
    );
}

#[test]
fn a_rounded_capacity_is_not_an_exact_gate() {
    use crate::pdlp::milp::flow::exact_ratio;
    assert_eq!(exact_ratio(3., 8.), Some(0.375));
    assert_eq!(exact_ratio(-15., -3.), Some(5.));
    assert_eq!(exact_ratio(1., 3.), None);
    assert_eq!(exact_ratio(2_f64.next_down(), 3.), None);
    assert_eq!(exact_ratio(1., 0.), None);
}

#[test]
fn an_incomplete_margin_list_never_reaches_matching() {
    // More than 16,384 ways to spread 20 units over seven lanes.
    let mut edges = (1..=7)
        .map(|i| Edge {
            ends: [0, i],
            flow: 0,
            switch: 1,
            cap: 20,
            fixed: 0,
            rate: 0,
            shares: 0,
            tails: [0; 2],
        })
        .collect::<Vec<_>>();

    let amounts = [20; 8];
    let mut table = Tables::new(&mut edges, &amounts);
    table.tails.fill(0);
    table.prices.fill(0);
    let mut budget = Budget {
        remaining: 1_000_000,
        stop: &|| false,
    };

    let mut out = Vec::new();
    assert!(matches!(
        profiles::build(
            &amounts,
            &edges,
            &[0; 8],
            &mut table,
            0,
            &mut out,
            &mut budget
        ),
        Err(profiles::Limit::Space)
    ));
    assert_eq!(out.len(), 16_384);
    budget.remaining = 1;
    assert!(matches!(
        profiles::build(
            &amounts,
            &edges,
            &[0; 8],
            &mut table,
            0,
            &mut out,
            &mut budget
        ),
        Err(profiles::Limit::Work)
    ));
    assert!(out.is_empty());
}

#[test]
fn matching_keeps_the_cheapest_consistent_choice_in_any_lane_order() {
    // Two sites at either end of a complete bipartite graph. Include
    // missing shipments, conflicting sites and ties across the cutoff.
    let mut draw = random_index(735619);
    let links = [12, 12, 3, 3];

    for run in 0..512 {
        let mut start = [0; N + 1];
        let mut patterns = Vec::new();

        for (i, &set) in links.iter().enumerate() {
            for _ in 0..4 {
                let mut quantity = [0; N];

                for j in members(set) {
                    quantity[j] = if draw(2) == 0 { 0 } else { 1 + draw(2) as u8 };
                }

                let used = members(set)
                    .filter(|&j| quantity[j] != 0)
                    .fold(0, |mask, j| mask | (1 << j));
                patterns.push(Pattern::new(draw(12) as i64, used, &quantity));
            }

            patterns[start[i]..].sort_unstable_by_key(|p| p.loss);
            start[i + 1] = patterns.len();
        }

        let slack = if run % 2 == 0 { 44 } else { draw(20) as i64 };
        let expected = (0..256)
            .filter_map(|index: usize| {
                let at = |i: usize| patterns[4 * i + ((index >> (2 * i)) & 3)];

                if (0..2).any(|i| (2..4).any(|j| at(i).quantity(j) != at(j).quantity(i))) {
                    return None;
                }

                let loss = (0..4).map(|i| at(i).loss).sum::<i64>();
                (loss <= slack).then_some(loss)
            })
            .min();

        let mut budget = Budget {
            remaining: 100_000,
            stop: &|| false,
        };
        let got = search::join(&patterns, &start[..=links.len()], slack, &mut budget).unwrap();
        assert_eq!(got.map(|(price, _)| price), expected);
    }
}

#[test]
fn cumulative_marks_recover_each_positive_shipment_up_to_the_last_bit() {
    let mut draw = random_index(85291);

    for seed in 0..1024 {
        let mut loads = [0; N];
        let mut used = 0u64;

        for k in 0..63 {
            let i = match seed {
                0 => 63,
                1 => k + 1,
                _ => draw(N),
            };
            loads[i] += 1;
            used |= 1 << i;
        }
        let pattern = Pattern::new(0, used, &loads);

        for (i, &q) in loads.iter().enumerate() {
            assert_eq!(pattern.quantity(i), q);
        }
    }
}

#[test]
fn matching_intersects_all_words_and_treats_zero_as_a_quantity() {
    // All but the final choice in the second group are incompatible.
    for count in [63, 64, 65, 127, 128, 129, 255, 256, 257] {
        for q in [0, 1, 7, 63] {
            let item = |j, amount, loss| {
                let mut row = [0; N];
                row[j] = amount;
                Pattern::new(loss, u64::from(amount != 0) << j, &row)
            };

            let mut profiles = vec![item(1, q, 3)];
            profiles.extend((1..count).map(|k| item(0, (q + 1) % 64, k)));
            profiles.push(item(0, q, count));

            let mut start = [0; N + 1];
            start[1] = 1;
            start[2] = profiles.len();
            let mut budget = Budget {
                remaining: 100_000,
                stop: &|| false,
            };
            let found = search::join(&profiles, &start[..=2], count + 3, &mut budget)
                .unwrap()
                .unwrap();
            assert_eq!(found.0, count + 3);
            assert_eq!(i64::from(found.1[1]), count);
            assert!(
                search::join(&profiles, &start[..=2], count + 2, &mut budget)
                    .unwrap()
                    .is_none()
            );
        }
    }
}

#[test]
fn cancellation_detects_an_uneven_batch_crossing_the_poll_boundary() {
    let calls = std::cell::Cell::new(0);
    let cancel = || {
        calls.set(calls.get() + 1);
        true
    };
    let mut budget = Budget {
        remaining: 8192 + 5,
        stop: &cancel,
    };
    assert!(budget.take(2).is_some());
    assert_eq!(calls.get(), 0);
    assert!(budget.take(4).is_none());
    assert_eq!(calls.get(), 1);
    assert!(budget.take(8192).is_none());
    assert_eq!(budget.remaining, 8191);
}

#[test]
fn inequalities_alone_do_not_define_shipment_margins() {
    let rows = Csr::from_triplets(12, 12, (0..12).map(|i| (i, i, 1.))).unwrap();
    let p = Problem::minimize(
        vec![1.; 12],
        rows,
        Bounds::new(vec![f64::NEG_INFINITY; 12], vec![1.; 12]).unwrap(),
        Bounds::new(vec![0.; 12], vec![1.; 12]).unwrap(),
    )
    .unwrap();
    assert!(read(&p, &IDS).is_none());
}
