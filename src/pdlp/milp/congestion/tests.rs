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
fn cycles_close_after_one_continuous_routing_problem() {
    for n in 3..=6 {
        let (p, ids) = network(n, n, 1, false);
        let model = Model::read(&p, &ids).unwrap();
        let (_, designs) = model.designs(&|| false).unwrap();
        assert_eq!(designs.len(), (1..n).product::<usize>());

        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        let expected = (n * (n - 1) / 2) as f64;
        assert_eq!(result.status, MilpStatus::Optimal);
        assert!(result.nodes <= 1);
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
