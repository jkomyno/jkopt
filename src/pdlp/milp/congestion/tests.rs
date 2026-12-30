use super::*;
use crate::{Csr, MilpStatus, Settings, solve_milp};

/// Uniform traffic between every pair. A one-regular connected network
/// has to be a directed cycle, with exactly n(n-1)/2 units per arc.
fn network(n: usize, whole: usize, degree: usize, missing_gate: bool) -> (Problem, Vec<usize>) {
    let mut lo = vec![degree as f64; 2 * n];
    let mut hi = lo.clone();
    let mut terms = Vec::new();
    let mut upper = vec![f64::INFINITY];
    let mut integers = Vec::new();
    let mut balance = [[0; N]; N];

    for (s, rows) in balance.iter_mut().enumerate().take(n) {
        for (t, row) in rows.iter_mut().enumerate().take(n) {
            if s != t {
                *row = lo.len();
                lo.push(1.);
                hi.push(1.);
            }
        }
    }

    for u in 0..n {
        for v in 0..n {
            if u == v {
                continue;
            }

            let x = upper.len();
            let load = x + 1;

            if u < whole {
                integers.push(x);
            }

            upper.extend([1., f64::INFINITY]);
            terms.extend([(u, x, 1.), (n + v, x, 1.)]);

            let sum = lo.len();
            terms.extend([(sum, load, -1.), (sum + 1, 0, 1.), (sum + 1, load, -1.)]);
            lo.extend([0., 0.]);
            hi.extend([0., f64::INFINITY]);

            for (s, rows) in balance.iter().enumerate().take(n) {
                if s == v {
                    continue;
                }

                let flow = upper.len();
                upper.push(f64::INFINITY);
                terms.extend([(sum, flow, 1.), (rows[v], flow, 1.)]);

                if u != s {
                    terms.push((rows[u], flow, -1.));
                }
                if !(missing_gate && u == 0 && v == 1 && s == 0) {
                    terms.extend([(lo.len(), flow, 1.), (lo.len(), x, -(n as f64))]);
                    lo.push(f64::NEG_INFINITY);
                    hi.push(0.);
                }
            }
        }
    }

    let mut objective = vec![0.; upper.len()];
    objective[0] = 1.;
    let problem = Problem::minimize(
        objective,
        Csr::from_triplets(lo.len(), upper.len(), terms).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; upper.len()], upper).unwrap(),
    )
    .unwrap();

    (problem, integers)
}

#[test]
fn whole_cycles_close_without_a_continuous_routing_problem() {
    for n in 3..=6 {
        let (p, ids) = network(n, n, 1, false);
        let model = Model::read(&p, &ids).unwrap();
        let (_, designs) = model.designs(&|| false).unwrap();
        assert_eq!(designs.len(), (1..n).product::<usize>());

        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        let expected = (n * (n - 1) / 2) as f64;
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.nodes, 0);
        assert!((result.incumbent.unwrap().objective - expected).abs() < 1e-8);
        assert!((result.best_bound.unwrap() - expected).abs() < 1e-8);
    }
}

#[test]
fn fractional_link_rows_are_relaxed_only_where_capacity_remains() {
    let (p, ids) = network(5, 3, 2, false);
    let model = Model::read(&p, &ids).unwrap();
    assert_eq!(model.fixed, 3);
    assert_eq!(model.demand[1][3], 1);
    assert!(model.designs(&|| true).is_none());
    let (p, ids) = network(5, 3, 2, true);
    assert!(Model::read(&p, &ids).is_none());
}

#[test]
fn last_sender_cannot_supply_a_loop_or_two_parallel_links() {
    // Exactly one absent non-loop per row and per column. Even with
    // the final row continuous, the absent links form a derangement.
    for (n, count) in [(4, 9), (5, 44)] {
        let (p, ids) = network(n, n - 1, n - 2, false);
        let model = Model::read(&p, &ids).unwrap();
        let (_, designs) = model.designs(&|| false).unwrap();
        assert_eq!(designs.len(), count);
    }
}

#[test]
fn simultaneous_zero_cost_closure_matches_all_pairs_shortest_paths() {
    let mut state = 81_u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        state
    };

    for n in 3..=N {
        let model = Model {
            n,
            fixed: n,
            out: [1; N],
            incoming: [1; N],
            edge: [[0; N]; N],
            columns: cycle::Columns::default(),
            demand: std::array::from_fn(|s| {
                std::array::from_fn(|t| if s == t { 0 } else { (next() >> 61) as u32 })
            }),
        };
        let distances = Distances::new(&model);

        for _ in 0..128 {
            let mut cost = [[100; N]; N];
            let mut graph = DIAGONAL;
            let mut paid = 0u64;

            for (s, row) in cost.iter_mut().enumerate().take(n) {
                row[s] = 0;

                for (t, v) in row.iter_mut().enumerate().take(n) {
                    let pick = next() >> 61;

                    if s != t && pick <= 3 {
                        let bit = 1 << (8 * t + s);
                        graph |= bit;
                        *v = 0;

                        if pick != 0 && paid.count_ones() < LINKS {
                            paid |= bit;
                            *v = 1;
                        }
                    }
                }
            }
            for k in 0..n {
                for s in 0..n {
                    for t in 0..n {
                        cost[s][t] = cost[s][t].min(cost[s][k] + cost[k][t]);
                    }
                }
            }

            let mut volume = 0u64;

            for (s, row) in cost.iter().enumerate().take(n) {
                for (t, &v) in row.iter().enumerate().take(n) {
                    if v == 100 && model.demand[s][t] != 0 {
                        volume = u64::MAX;
                    }
                    volume = volume.saturating_add(v * u64::from(model.demand[s][t]));
                }
            }
            let expected = if volume == u64::MAX {
                volume
            } else {
                volume * SCALE / u64::from(paid.count_ones().max(1))
            };
            assert_eq!(distances.price(graph, paid, u64::MAX), expected);
            let cutoff = next() % (100 * SCALE);
            assert_eq!(
                distances.price(graph, paid, cutoff).min(cutoff),
                expected.min(cutoff)
            );
        }
    }
}

// Independently score every directed cycle by sending each
// commodity along its whole path, without prefix arguments.
fn best_round_trip(demand: &[[u32; N]; N], stops: &mut [usize], at: usize) -> u32 {
    if at < stops.len() {
        let mut best = u32::MAX;

        for i in at..stops.len() {
            stops.swap(i, at);
            best = best.min(best_round_trip(demand, stops, at + 1));
            stops.swap(i, at);
        }
        return best;
    }

    let mut load = [0u32; N];
    let n = stops.len();

    for (i, &s) in stops.iter().enumerate() {
        for j in i + 1..i + n {
            let q = demand[s][stops[j % n]];

            for k in i..j {
                load[k % n] += q;
            }
        }
    }
    *load.iter().max().unwrap()
}

#[test]
fn prefix_costs_agree_with_every_order_for_asymmetric_and_sparse_demand() {
    let mut draw = crate::pdlp::milp::random_index(487115);

    for n in 3..=N {
        let (p, ids) = network(n, n - 1, 1, false);
        let mut model = Model::read(&p, &ids).unwrap();

        for _ in 0..if n == N { 4 } else { 40 } {
            for (s, row) in model.demand[..n].iter_mut().enumerate() {
                for (t, value) in row[..n].iter_mut().enumerate() {
                    *value = if s == t {
                        0
                    } else if t == (s + 1) % n {
                        1 + draw(5) as u32
                    } else {
                        (draw(36) as u32).saturating_sub(20)
                    };
                }
            }
            let mut stops = (0..n).collect::<Vec<_>>();
            assert_eq!(
                model.cycles().unwrap().0,
                best_round_trip(&model.demand, &mut stops, 1)
            );
        }
    }
}

#[test]
fn disjoint_groups_and_idle_vertices_do_not_force_a_longer_cycle() {
    let (p, ids) = network(7, 7, 1, false);
    let mut model = Model::read(&p, &ids).unwrap();
    model.demand = [[0; N]; N];
    assert_eq!(model.cycles().unwrap().0, 0);

    for (s, t, d) in [(0, 1, 7), (1, 0, 9), (3, 4, 4), (4, 5, 4), (5, 3, 4)] {
        model.demand[s][t] = d;
    }
    let (price, next) = model.cycles().unwrap();
    assert_eq!(price, 9);

    for (i, &v) in next[..7].iter().enumerate() {
        assert_ne!(i, v);
        assert!(v < 7);
    }

    model.fixed = 5;
    assert!(model.cycles().is_none());
}
