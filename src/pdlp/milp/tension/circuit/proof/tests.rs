use super::*;
use crate::pdlp::milp::random_index;

fn sample(seed: u64) -> Model {
    let mut draw = random_index(seed);
    let n = 3 + draw(3);
    let period = 2 + draw(6) as i32;
    let mut edges = Vec::new();
    let phase: Vec<_> = (0..n).map(|_| draw(period as usize) as i32).collect();

    for j in 0..n + draw(6) + 1 {
        let a = if j < n { j } else { draw(n) };
        let b = if j < n {
            (j + 1) % n
        } else {
            (a + 1 + draw(n - 1)) % n
        };

        let width = draw(period as usize) as i32;
        let origin = (phase[b] - phase[a] - draw(width as usize + 1) as i32).rem_euclid(period);
        edges.push(Edge {
            a,
            b,
            origin,
            width,
            price: draw(12) as i32,
            column: j,
        });
    }
    Model { n, period, edges }
}

fn enumerate(model: &Model, mut visit: impl FnMut(&Point, i64)) {
    let mut time = [0; LIMIT];
    let mut x = [0.; MAX];

    'next: for mut value in 0..model.period.pow((model.n - 1) as u32) {
        for t in &mut time[1..model.n] {
            *t = value % model.period;
            value /= model.period;
        }

        let mut cost = 0;

        for (i, e) in model.edges.iter().enumerate() {
            let d = (time[e.b] - time[e.a] - e.origin).rem_euclid(model.period);

            if d > e.width {
                continue 'next;
            }
            x[i] = f64::from(d);
            cost += i64::from(e.price * d);
        }
        visit(&x, cost);
    }
}

#[test]
fn all_walk_cuts_hold_on_each_feasible_phase_assignment() {
    let mut cuts = 0;

    for seed in 1..=192 {
        let model = sample(seed * 157);
        let mut budget = Budget {
            nodes: 100,
            steps: 10000,
            stop: &|| false,
        };

        let mut lower = 0;
        let (rows, _) = closure::generate(&model, &mut budget, &mut lower).unwrap();
        cuts += rows.len() - 2 * model.edges.len();
        let mut feasible = false;
        enumerate(&model, |x, cost| {
            feasible = true;

            for row in &rows {
                assert!(row.activity(x) >= f64::from(row.rhs));
            }

            assert!(lower <= cost);
        });
        assert!(feasible);
    }
    assert!(cuts > 300);
}

#[test]
fn price_long_walks_before_the_first_lp_and_keep_partial_bounds() {
    // Around the ring the four origins sum to eight. A period of
    // twelve forces four extra ticks. Only three fit on the cheapest
    // link, so every timetable costs at least 3 * 1 + 1 * 2.
    let model = Model {
        n: 4,
        period: 12,
        edges: (0..4)
            .map(|a| Edge {
                a,
                b: (a + 1) % 4,
                origin: 2,
                width: 3,
                price: a as i32 + 1,
                column: a,
            })
            .collect(),
    };

    let mut best = i64::MAX;
    enumerate(&model, |_, cost| best = best.min(cost));
    assert_eq!(best, 5);

    let mut lower = 0;
    let mut budget = Budget {
        nodes: 1,
        steps: 1,
        ..full()
    };
    assert!(closure::generate(&model, &mut budget, &mut lower).is_none());
    assert_eq!((budget.nodes, budget.steps), (0, 0));
    assert_eq!(lower, 4);

    let mut budget = Budget { nodes: 1, ..full() };
    let (rows, _) = closure::generate(&model, &mut budget, &mut lower).unwrap();
    assert_eq!(budget.nodes, 0);
    assert_eq!(lower, best);
    assert!(rows.len() > 2 * model.edges.len());
}

#[test]
fn many_circuits_keep_a_first_pivot_bound_above_eight_lps() {
    // Thirty-two copies of the four-link ring. Neither the parallel
    // pairs nor any three-link walk excludes zero. The first pivot
    // needs a complete ring even though we allow ten relaxations.
    let model = Model {
        n: 4,
        period: 12,
        edges: (0..128)
            .map(|column| {
                let a = column % 4;
                Edge {
                    a,
                    b: (a + 1) % 4,
                    origin: 2,
                    width: 3,
                    price: a as i32 + 1,
                    column,
                }
            })
            .collect(),
    };

    let mut budget = Budget {
        nodes: 10,
        steps: 1,
        ..full()
    };

    let mut lower = 0;
    assert!(closure::generate(&model, &mut budget, &mut lower).is_none());
    assert_eq!((budget.nodes, budget.steps), (9, 0));
    // Durations 3, 1, 0, 0 close every copy and cost five each.
    assert!((1..=32 * 5).contains(&lower));
}

#[test]
fn short_closures_and_interrupted_prices_respect_enumerated_schedules() {
    let mut priced = 0;

    for seed in 1..=144 {
        let mut model = free_chords(seed);

        if seed % 8 == 0 {
            for e in &mut model.edges {
                e.price = 0;
            }
        }

        let mut best = i64::MAX;
        enumerate(&model, |_, cost| best = best.min(cost));
        assert_ne!(best, i64::MAX);

        for steps in [0, 1, 3, 10000] {
            let mut budget = Budget {
                nodes: 1 + (seed % 8),
                steps,
                ..full()
            };

            let mut lower = 0;

            if let Some((rows, _)) = closure::generate(&model, &mut budget, &mut lower) {
                enumerate(&model, |x, _| {
                    for r in &rows {
                        assert!(r.activity(x) >= f64::from(r.rhs));
                    }
                });
            }
            assert!(
                lower <= best,
                "{seed} steps {steps} lower {lower} best {best}"
            );
            priced += usize::from(lower > 0 && steps <= 3);
            assert!(budget.nodes <= 1 + seed % 8 && budget.steps <= steps);
        }
    }
    assert!(priced > 0);
}

fn free_chords(seed: u64) -> Model {
    let mut model = sample(163 * seed);

    for e in &mut model.edges {
        if (e.column + seed as usize).is_multiple_of(3) || e.column > model.n {
            e.price = 0;
        }
    }
    model
}

fn full() -> Budget<'static> {
    Budget {
        nodes: 10000,
        steps: 100000,
        stop: &|| false,
    }
}

#[test]
fn eliminating_chords_preserves_residues_cost_slacks_and_all_schedules() {
    let mut removed = 0;
    let mut projected = 0;
    let mut nontrivial = 0;

    for seed in 1..=192 {
        let model = free_chords(seed);
        let mut budget = full();
        let mut lower = 0;
        let (rows, basis) = closure::generate(&model, &mut budget, &mut lower).unwrap();
        let projection = project::reduce(&model, (rows, basis), &budget).unwrap();
        let small = &projection.model;
        let splits = split::circuits(&model, &projection);
        removed += model.edges.len() - small.edges.len();
        projected += projection.rows.len() - 2 * small.edges.len();
        assert_eq!(splits.len(), model.edges.len() + 1 - model.n);

        for c in &splits {
            let mut r = c.row;
            assert_eq!(r.stride, r.stride(small));
            r.rhs += model.period - c.lag;
            assert_eq!(r.stride, r.stride(small));
        }

        enumerate(&model, |x, cost| {
            let mut y = [0.; MAX];

            for (i, &v) in projection.index.iter().enumerate() {
                if let Some(j) = v {
                    y[j] = x[i];
                }
            }

            let compressed: i64 = small
                .edges
                .iter()
                .enumerate()
                .map(|(i, e)| i64::from(e.price) * y[i] as i64)
                .sum();
            assert_eq!(cost, compressed);
            let phases = projection.phases(&model, &y).unwrap();

            for (i, e) in model.edges.iter().enumerate() {
                let d = (phases[e.b] - phases[e.a] - e.origin).rem_euclid(model.period);
                assert_eq!(f64::from(d), x[i]);
            }

            for row in &projection.rows {
                let slack = row.activity(&y) as i64 - i64::from(row.rhs);
                let stride = i64::from(row.stride(small));
                nontrivial += usize::from(stride > 1);
                assert!(slack >= 0);
                assert_eq!(slack % stride, 0);
            }

            for c in &splits {
                let gap = (c.row.rhs - c.row.activity(&y) as i32).rem_euclid(model.period);
                assert!(gap <= c.lag);
            }
            assert!(split::choose(&splits, model.period, &y).is_none());
        });
    }
    assert!(removed > 250 && projected > 100 && nontrivial > 100);
}

#[test]
fn projected_branching_proves_only_attainable_lower_bounds() {
    let mut proven = 0;
    let mut nodes = 0;

    // Leave out walk cuts here so even small cases need branching.
    for seed in 1..=384 {
        let model = free_chords(seed);

        let mut best = i64::MAX;
        enumerate(&model, |_, cost| best = best.min(cost));
        assert_ne!(best, i64::MAX);

        for target in [best, best + 1] {
            let mut budget = full();
            let mut lower = 0;
            let result = search::prove(
                &model,
                (model.bounds(0), Basis::new(&model)),
                target,
                &mut budget,
                &mut lower,
                |_| None,
            );
            nodes += full().nodes - budget.nodes;
            assert!(lower <= best, "seed {seed}, target {target}, lower {lower}");

            if result.is_some() {
                assert_eq!(lower, target);
                proven += 1;
            }
        }
    }
    assert!(proven > 200 && nodes > 1000, "{proven}, {nodes}");
}

#[test]
fn cheaper_leaves_supply_checked_witnesses_and_tighten_the_cutoff() {
    let mut proven = 0;
    let mut improved_twice = 0;

    for seed in 1..=384 {
        let model = free_chords(seed);
        let mut best = i64::MAX;
        enumerate(&model, |_, cost| best = best.min(cost));

        let mut upper = i64::MAX;
        let mut lower = 0;
        let mut improvements = 0;
        let result = search::prove(
            &model,
            (model.bounds(0), Basis::new(&model)),
            10000,
            &mut full(),
            &mut lower,
            |t| {
                let mut cost = 0;

                for e in &model.edges {
                    let d = (t[e.b] - t[e.a] - e.origin).rem_euclid(model.period);

                    if d > e.width {
                        return None;
                    }
                    cost += i64::from(e.price * d);
                }
                assert!(cost >= best);

                if cost < upper {
                    improvements += 1;
                    upper = cost;
                }

                Some(cost)
            },
        );
        assert!(lower <= best);

        if result.is_some() {
            assert_eq!((lower, upper), (best, best), "seed {seed}");
            proven += 1;
            improved_twice += usize::from(improvements > 1);
        }
    }
    assert!(
        proven > 300 && improved_twice > 0,
        "{proven}, {improved_twice}"
    );
}

#[test]
fn interrupted_bounds_account_for_every_pending_sibling() {
    let mut advances = 0;

    for seed in 1..=384 {
        let model = free_chords(seed);
        let mut optimum = i64::MAX;
        enumerate(&model, |_, cost| optimum = optimum.min(cost));

        for stop_at_node in [true, false] {
            let mut last = 0;

            for k in 1..=10 {
                let mut budget = full();

                if stop_at_node {
                    budget.nodes = k;
                } else {
                    budget.steps = k;
                }

                let mut lower = 0;
                // Withhold the witness to force an incomplete proof.
                // Even at the last pivot it cannot justify best+1.
                let result = search::prove(
                    &model,
                    (model.bounds(0), Basis::new(&model)),
                    optimum + 1,
                    &mut budget,
                    &mut lower,
                    |_| None,
                );
                assert!(result.is_none());
                assert!(
                    last <= lower && lower <= optimum,
                    "seed {seed}, limit {k}, {last} -> {lower}, optimum {optimum}"
                );
                advances += usize::from(lower > last);
                last = lower;
            }
        }
    }
    assert!(advances > 0, "all certified progress was lost at the limit");
}

fn three_links() -> Model {
    Model {
        n: 3,
        period: 10,
        edges: vec![
            Edge {
                a: 0,
                b: 1,
                origin: 0,
                width: 9,
                price: 2,
                column: 0,
            },
            Edge {
                a: 1,
                b: 2,
                origin: 0,
                width: 9,
                price: 3,
                column: 1,
            },
            Edge {
                a: 0,
                b: 2,
                origin: 4,
                width: 9,
                price: 1,
                column: 2,
            },
        ],
    }
}

#[test]
fn branch_prices_keep_the_unresolved_side_and_reject_bad_multipliers() {
    let model = three_links();
    let rows = model.bounds(0);
    let mut basis = Basis::new(&model);
    let mut row = Row::new(4);
    let mut other = Row::new(6);

    for (j, a) in [1, 1, -1].into_iter().enumerate() {
        row.push(j, a).unwrap();
        other.push(j, -a).unwrap();
    }
    let first = row.finish().unwrap();
    let second = other.finish().unwrap();
    let mut a = [0.; MAX];
    basis.direction(&first, &mut a);

    // One winding costs at least 8. The other costs at least 6.
    for (target, expected) in [(6, [true, true]), (7, [true, false]), (9, [false, false])] {
        assert_eq!(
            basis.screen(&model, &rows, &first, &second, target, &a),
            expected
        );
    }

    basis.price.fill(1e8);
    assert_eq!(
        basis.screen(&model, &rows, &first, &second, 9, &a),
        [false, false]
    );

    let mut budget = full();
    let mut lower = 0;
    search::prove(
        &model,
        (rows, Basis::new(&model)),
        6,
        &mut budget,
        &mut lower,
        |_| None,
    )
    .unwrap();
    assert_eq!(lower, 6);
    assert_eq!(budget.nodes, full().nodes - 1);
    assert_eq!(budget.steps, full().steps);
}

#[test]
fn the_unvisited_winding_participates_in_the_lower_bound() {
    let model = three_links();
    let mut optimum = i64::MAX;
    enumerate(&model, |_, cost| optimum = optimum.min(cost));
    // x0+x1-x2 = 4 mod 10. Paying for the shorter move costs
    // 8, the unvisited longer move costs 6.
    assert_eq!(optimum, 6);
    let mut lower = 0;
    let mut budget = Budget { nodes: 2, ..full() };
    let result = search::prove(
        &model,
        (model.bounds(0), Basis::new(&model)),
        9,
        &mut budget,
        &mut lower,
        |_| None,
    );
    assert!(result.is_none());
    assert_eq!(budget.nodes, 0);
    assert_eq!(full().steps - budget.steps, 1);
    assert_eq!(lower, 6);
}

#[test]
fn no_cutoff_on_incomplete_or_unverified_branches() {
    let model = (1..=384)
        .map(free_chords)
        .find(|m| {
            let mut best = i64::MAX;
            enumerate(m, |_, cost| best = best.min(cost));
            best > 1
        })
        .unwrap();
    let basis = Basis::new(&model);
    let rows = model.bounds(0);

    for mut budget in [
        Budget { nodes: 1, ..full() },
        Budget { steps: 0, ..full() },
        Budget {
            stop: &|| true,
            ..full()
        },
    ] {
        let mut lower = 0;
        assert!(
            search::prove(
                &model,
                (model.bounds(0), Basis::new(&model)),
                1,
                &mut budget,
                &mut lower,
                |_| None
            )
            .is_none()
        );
        assert_eq!(lower, 0);
    }

    // A bogus high floating-point price cannot justify a cutoff.
    let mut basis = basis;
    basis.price.fill(1e8);
    assert_eq!(basis.certify(&model, &rows), 0);
    let ray = [0.; MAX];
    assert!(!basis.contradicts(&model, &rows, &ray, &rows[0]));
}

#[test]
fn direct_box_scan_matches_the_first_most_violated_row() {
    for seed in 1..=192 {
        let model = sample(157 * seed);
        let rows = model.bounds(0);

        let mut basis = Basis::new(&model);

        for step in [-4., -1e-6, -0.5e-6, 0., 1., 4.] {
            let mut x = [0.; MAX];

            for (i, e) in model.edges.iter().enumerate() {
                x[i] = if (i + seed as usize).is_multiple_of(3) {
                    step
                } else {
                    f64::from(e.width) - step
                };
            }

            let mut worst = (1e-6, None);

            for (j, row) in rows.iter().enumerate() {
                let d = row.violation(&x);

                if d > worst.0 {
                    worst = (d, Some(j));
                }
            }

            basis.x = x;
            let bound = basis.violated_bound();
            assert_eq!((bound.distance, bound.row), worst);
        }
    }
}

#[test]
fn pricing_keeps_the_ordered_sum_for_every_row_length() {
    let mut draw = random_index(57701);
    let mut x = [0.; MAX];
    x[..6].copy_from_slice(&[1e18, 1., -1e18, -0., f64::from_bits(1), -f64::from_bits(1)]);

    for value in &mut x[6..] {
        *value = (draw(101) as f64 - 50.) / 9.;
    }

    for trial in 0..=128 {
        let mut row = Row::new(0);

        for i in 0..=TERMS {
            let expected: f64 = row
                .entries()
                .iter()
                .map(|t| x[t.col as usize] * f64::from(t.coeff))
                .sum();
            assert_eq!(row.activity(&x).to_bits(), expected.to_bits());

            if i < TERMS {
                let (j, c) = if trial == 0 {
                    (i, 1)
                } else {
                    (draw(MAX), draw(71) as i32 - 35)
                };
                row.push(j, if c == 0 { 1 } else { c }).unwrap();
            }
        }
    }
}
