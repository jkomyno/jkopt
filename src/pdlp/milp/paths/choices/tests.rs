use super::{Arc, Choices, Clause, Distances, Model, Optimizer, OptionArc, solve};
use crate::{Bounds, Csr, Problem, pdlp::milp::random_index};

const CLOCKS: usize = 4;
const REWARDS: usize = 5;
const GATES: usize = 10;
const FIRST: usize = CLOCKS + REWARDS;
const COLS: usize = FIRST + GATES;

// Independent oracle. For fixed coordinates all affordable switches
// may be on together. Enumerate each integral clock vector and every
// selection of rewards without using any paths or conflict bounds.
fn enumerate(
    arcs: &[(usize, usize, i32)],
    groups: &[(usize, usize)],
    cost: &[f64],
    preferred: usize,
) -> f64 {
    let mut best = f64::INFINITY;

    for code in 0..1usize << (2 * CLOCKS) {
        let t = |i: usize| ((code >> (2 * i)) & 3) as i32 - 1;

        if t(1) < t(0) {
            continue;
        }

        let mut on = 0;

        for (i, &(u, v, w)) in arcs.iter().enumerate() {
            if t(v) - t(u) >= w {
                on |= 1usize << i;
            }
        }

        for set in 0..1usize << REWARDS {
            if groups
                .iter()
                .any(|&(need, options)| need & set == need && options & on == 0)
            {
                continue;
            }

            let actual = (!(set ^ preferred)) & ((1 << REWARDS) - 1);
            let value = cost
                .iter()
                .enumerate()
                .filter(|&(j, _)| actual & (1 << j) != 0)
                .map(|(_, c)| *c)
                .sum::<f64>();
            best = best.min(value);
        }
    }

    best
}

#[test]
fn signed_weighted_switches_match_exhaustive_coordinates_and_subsets() {
    compare_switches(false);
    compare_switches(true);
}

fn compare_switches(reverse: bool) {
    let mut draw = random_index(135773);
    let mut interior = 0;

    for seed in 0..160 {
        let mut cost = vec![0.; COLS];
        let mut preferred = 0;

        for j in 0..REWARDS {
            let one = draw(2) == 0;
            preferred |= usize::from(one) << j;
            cost[CLOCKS + j] = (1 + draw(13)) as f64 * if one { -0.375 } else { 0.375 };
        }

        let mut arcs = Vec::new();
        let mut enabled = 0;
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut add = |terms: &[(usize, i32)], side: i32, scale: f64| {
            let i = lo.len();
            entries.extend(terms.iter().map(|&(j, c)| (i, j, scale * f64::from(c))));
            let rhs = scale * f64::from(side);
            lo.push(if scale > 0. { rhs } else { f64::NEG_INFINITY });
            hi.push(if scale < 0. { rhs } else { f64::INFINITY });
        };
        add(&[(0, -1), (1, 1)], 0, -0.5);

        for k in 0..GATES {
            let u = draw(CLOCKS);
            let v = (1 + u + draw(CLOCKS - 1)) % CLOCKS;
            let lag = draw(7) as i32 - 2;
            let one = draw(2) == 0;
            enabled |= usize::from(one) << k;
            arcs.push((u, v, lag));
            let gain = lag + 3;
            let terms = [(u, -1), (v, 1), (FIRST + k, if one { -gain } else { gain })];
            let side = if one { -3 } else { lag };
            add(&terms, side, [-5., 0.125, 7.][draw(3)]);

            if draw(4) == 0 {
                add(&terms, side, -2.);
            }
        }

        let mut groups = Vec::new();

        for _ in 0..14 {
            let need = 1 + draw((1 << REWARDS) - 1);
            let mut options = 0;

            for _ in 0..1 + draw(4) {
                options |= 1 << draw(GATES);
            }
            groups.push((need, options));

            let mut terms = Vec::new();

            for (shift, mut mask, positive) in
                [(CLOCKS, need, !preferred), (FIRST, options, enabled)]
            {
                while mask != 0 {
                    let bit = mask.isolate_lowest_one();
                    terms.push((
                        shift + bit.trailing_zeros() as usize,
                        if positive & bit != 0 { 1 } else { -1 },
                    ));
                    mask ^= bit;
                }
            }

            let side = 1 - terms.iter().filter(|&&(_, v)| v < 0).count() as i32;
            add(&terms, side, [0.25, -3., 2.][draw(3)]);
        }

        let expected = enumerate(&arcs, &groups, &cost[CLOCKS..FIRST], preferred);
        let mut lower = vec![0.; COLS];
        let mut upper = vec![1.; COLS];
        // Reversing any subset of the clock axes preserves the
        // exhaustive reference and can turn differences into sums.
        let flip = |j: usize| reverse && j < CLOCKS && (seed >> j) & 1 == 1;

        for j in 0..CLOCKS {
            (lower[j], upper[j]) = if flip(j) { (-2., 1.) } else { (-1., 2.) };
        }

        for (_, j, value) in &mut entries {
            if flip(*j) {
                *value = -*value;
            }
        }

        let sign = if seed % 2 == 0 { 1. } else { -1. };
        let build = if sign > 0. {
            Problem::minimize
        } else {
            Problem::maximize
        };

        for c in &mut cost {
            *c *= sign;
        }
        let p = build(
            cost,
            Csr::from_triplets(lo.len(), COLS, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(lower, upper).unwrap(),
        )
        .unwrap()
        .with_offset(4.25)
        .unwrap();

        let ids = (seed % (CLOCKS + 1)..COLS).rev().collect::<Vec<_>>();
        let answer = solve(&p, &ids, || false).unwrap_or_else(|| panic!("case {seed}"));
        assert_eq!(answer.violation, 0.);
        assert_eq!(answer.objective, 4.25 + sign * expected, "case {seed}");
        assert_eq!(answer.objective, p.objective_value(&answer.x));
        let count = (0..REWARDS)
            .filter(|&j| (answer.x[CLOCKS + j] == 1.) == (preferred & (1 << j) != 0))
            .count();
        interior += usize::from((1..REWARDS).contains(&count));
    }
    assert!(interior > 80);
}

// The 64th reward would require an impossible switch. The objective
// on the clock is constant precisely when both bounds fix the clock.
fn boundary(rewards: usize, mandatory: bool, top: f64, lag: f64) -> Problem {
    let gate = rewards + 1;
    let mut cost = vec![1.; gate + 1];
    cost[0] = 3.;
    cost[gate] = 0.;

    let mut entries = vec![(0, 0, 1.), (0, gate, -lag), (1, gate, 1.)];

    if !mandatory {
        entries.push((1, rewards, -1.));
    }

    let mut upper = vec![1.; gate + 1];
    upper[0] = top;

    Problem::maximize(
        cost,
        Csr::from_triplets(2, gate + 1, entries).unwrap(),
        Bounds::at_least(vec![0., f64::from(mandatory)]).unwrap(),
        Bounds::new(vec![0.; gate + 1], upper).unwrap(),
    )
    .unwrap()
}

#[test]
fn highest_bit_and_empty_optimum_use_the_original_coordinates() {
    for count in [1, 64] {
        let ids = (1..=count + 1).collect::<Vec<_>>();
        let p = boundary(count, false, 0., 1.);
        let out = solve(&p, &ids, || false).unwrap();
        assert_eq!(out.objective, (count - 1) as f64);
        assert_eq!(&out.x[count..], &[0., 0.]);
        let result = crate::solve_milp(&p, &ids, crate::Settings::default(), 1).unwrap();
        assert_eq!(result.status, crate::MilpStatus::Optimal);
        assert_eq!(result.best_bound, Some(out.objective));
        assert_eq!((result.nodes, result.iterations), (0, 0));
    }
}

#[test]
fn unsupported_costs_missing_choices_and_interruptions_fall_back() {
    let ids = (1..=65).collect::<Vec<_>>();
    let p = boundary(64, false, 0., 1.);
    assert!(solve(&p, &ids, || true).is_none());
    let mut model = Model::read(&p, &ids, &|| false).unwrap();
    let graph = model
        .distances
        .project(&mut model.choices, &|| false)
        .unwrap();
    let mut optimizer = Optimizer::new(&model.choices, graph, &|| true);
    assert!(optimizer.maximum().is_none());
    assert!(solve(&boundary(64, true, 0., 1.), &ids, || false).is_none());
    assert!(solve(&boundary(64, false, 1., 1.), &ids, || false).is_none());
    assert!(solve(&boundary(64, false, 0., 1f64.next_up()), &ids, || false).is_none());
    assert!(
        solve(
            &boundary(65, false, 0., 1.),
            &(1..=66).collect::<Vec<_>>(),
            || false
        )
        .is_none()
    );
}

#[test]
fn compressing_slack_preserves_every_switch_pattern() {
    let mut draw = random_index(72139);
    let mut compressed = 0;
    let mut blocked = 0;

    for _ in 0..96 {
        let mut graph = Distances::new(7);
        let mut options = Vec::new();

        for k in 1..=3 {
            let (h, t) = (k, k + 3);
            graph.insert(Arc {
                from: 0,
                to: h,
                lag: 0,
            });
            graph.insert(Arc {
                from: h,
                to: t,
                lag: 1,
            });
            graph.insert(Arc {
                from: t,
                to: 0,
                lag: -4,
            });

            let other = k % 3 + 1;

            for (from, to) in [(t, other), (other + 3, k)] {
                options.push(OptionArc {
                    edge: Arc {
                        from,
                        to,
                        lag: draw(7) as i32 - 4,
                    },
                    column: 0,
                });
            }

            if draw(2) == 0 {
                graph.insert(Arc {
                    from: other,
                    to: t,
                    lag: 2,
                });
            }
        }

        graph.close(&|| false).unwrap();
        let mut choices = Choices {
            clauses: Vec::<Clause>::new(),
            options: options.clone(),
            weights: [0; 64],
            all: 0,
        };

        let clone = |d: &Distances| Distances {
            n: d.n,
            d: d.d.clone(),
        };
        let mut original = clone(&graph);
        let reduced = original.project(&mut choices, &|| false).unwrap();

        for k in 1..=3 {
            let fixed = original.fixed(k, k + 3);
            compressed += usize::from(fixed);
            blocked += usize::from(!fixed);
        }

        for mask in 0..1 << options.len() {
            let feasible = |mut d: Distances, arms: &[OptionArc]| {
                for (j, a) in arms.iter().enumerate() {
                    if mask & (1 << j) != 0 {
                        d.insert(a.edge);
                    }
                }

                d.close(&|| false).is_some()
            };
            assert_eq!(
                feasible(clone(&graph), &options),
                feasible(clone(&reduced), &choices.options)
            );
        }
    }
    assert!(compressed > 0 && blocked > 0);
}

// Initially the latest schedule sets both clocks to two. The last
// two groups force both to one, invalidating the first group.
#[test]
fn the_latest_potential_is_rechecked_after_propagation() {
    let mut base = Distances::new(3);

    for j in [1, 2] {
        base.insert(Arc {
            from: 0,
            to: j,
            lag: 0,
        });
        base.insert(Arc {
            from: j,
            to: 0,
            lag: -2,
        });
    }

    base.close(&|| false).unwrap();

    let mut weights = [0; 64];
    weights[0] = 1;
    let mut choices = Choices {
        clauses: vec![
            Clause {
                block: 0,
                requires: 1,
                start: 0,
                len: 2,
            },
            Clause {
                block: 0,
                requires: 1,
                start: 2,
                len: 1,
            },
            Clause {
                block: 0,
                requires: 1,
                start: 3,
                len: 1,
            },
        ],
        options: [(0, 1, 2), (0, 2, 2), (1, 0, -1), (2, 0, -1)]
            .map(|(from, to, lag)| OptionArc {
                edge: Arc { from, to, lag },
                column: 0,
            })
            .into(),
        weights,
        all: 1,
    };

    let mut initial = Distances {
        n: base.n,
        d: base.d.clone(),
    };
    let graph = initial.project(&mut choices, &|| false).unwrap();
    let mut optimizer = Optimizer::new(&choices, graph, &|| false);
    assert_eq!(optimizer.maximum(), Some(0));
    choices.clauses.pop();
    let graph = base.project(&mut choices, &|| false).unwrap();
    let mut optimizer = Optimizer::new(&choices, graph, &|| false);
    assert_eq!(optimizer.maximum(), Some(1));
    assert!(!optimizer.supports(choices.options[0].edge));
    assert!(optimizer.supports(choices.options[1].edge));
}

// Both integer times have two possible values. Translating either
// origin makes them look like switches in the variable bounds.
#[test]
fn binary_time_windows_match_shifted_integer_clocks() {
    let ids = [0, 1, 2, 3, 4, 5];

    for start in [-9., 0., 4.] {
        for lag in [1., 2.] {
            let p = Problem::maximize(
                vec![0., 0., 5., 7., 0., 0.],
                Csr::from_triplets(
                    3,
                    6,
                    [
                        (0, 0, 1.),
                        (0, 1, -1.),
                        (0, 4, -lag - 1.),
                        (1, 0, -1.),
                        (1, 1, 1.),
                        (1, 5, -lag - 1.),
                        (2, 2, -1.),
                        (2, 3, -1.),
                        (2, 4, 1.),
                        (2, 5, 1.),
                    ],
                )
                .unwrap(),
                Bounds::at_least(vec![-1.; 3]).unwrap(),
                Bounds::new(
                    vec![start, start, 0., 0., 0., 0.],
                    vec![start + 1., start + 1., 1., 1., 1., 1.],
                )
                .unwrap(),
            )
            .unwrap();

            let expected = if lag == 1. { 12. } else { 7. };
            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(point.objective, expected);
            let result = crate::solve_milp(&p, &ids, crate::Settings::default(), 1).unwrap();
            assert_eq!(result.status, crate::MilpStatus::Optimal);
            assert_eq!(result.best_bound, Some(expected));
            assert_eq!((result.nodes, result.iterations), (0, 0));
            assert_eq!(result.incumbent.unwrap().violation, 0.);
        }
    }
}

#[test]
fn a_complemented_binary_clock_can_require_a_reversed_difference() {
    // At a = 1, x - (1 - y) must be at least one, forcing x = y = 1.
    // Negating the second clock restores an ordinary difference.
    let model = |coefficient| {
        Problem::maximize(
            vec![0., 0., 0., 1.],
            Csr::from_triplets(
                3,
                4,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, -2.),
                    (1, 0, 1.),
                    (1, 1, coefficient),
                    (2, 2, 1.),
                    (2, 3, -1.),
                ],
            )
            .unwrap(),
            Bounds::at_least(vec![0., -3., 0.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap()
    };

    let ids = [0, 1, 2, 3];
    let p = model(1.);
    let point = solve(&p, &ids, || false).unwrap();
    assert_eq!(point.x, [1.; 4]);
    assert_eq!(point.objective, 1.);
    let result = crate::solve_milp(&p, &ids, crate::Settings::default(), 1).unwrap();
    assert_eq!(result.status, crate::MilpStatus::Optimal);
    assert_eq!(result.best_bound, Some(1.));
    assert_eq!((result.nodes, result.iterations), (0, 0));

    // Contradictory directions or unequal slopes cannot be signed.
    assert!(solve(&model(-1.), &ids, || false).is_none());
    assert!(solve(&model(2.), &ids, || false).is_none());
}

#[test]
fn scaled_clocks_recover_exact_times_on_both_sides_of_a_window() {
    for tick in [2f64.powi(-300), 0.125, 1., 2f64.powi(40)] {
        for scale in [-3., 0.25, 7.] {
            for width in [2., 3.] {
                // Enabling the reward requires a start at or beyond
                // three ticks. A two-tick window rules it out.
                let side = if scale < 0. {
                    (f64::NEG_INFINITY, 0.)
                } else {
                    (0., f64::INFINITY)
                };

                let p = Problem::maximize(
                    vec![0., 0., 1.],
                    Csr::from_triplets(
                        2,
                        3,
                        [
                            (0, 0, scale),
                            (0, 1, -scale * 3. * tick),
                            (1, 1, 1.),
                            (1, 2, -1.),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(vec![side.0, 0.], vec![side.1, f64::INFINITY]).unwrap(),
                    Bounds::new(vec![0.; 3], vec![width * tick, 1., 1.]).unwrap(),
                )
                .unwrap();
                let point = solve(&p, &[1, 2], || false).unwrap();
                assert_eq!(point.violation, 0.);
                assert_eq!(point.objective, f64::from(width == 3.));

                if width == 3. {
                    assert_eq!(point.x[0], 3. * tick);
                }
            }
        }
    }
}

#[test]
fn blocks_share_rewards_but_only_coupled_clocks_share_a_search() {
    let mut full = Distances::new(5);

    for v in 1..=4 {
        full.insert(Arc {
            from: 0,
            to: v,
            lag: 0,
        });
        full.insert(Arc {
            from: v,
            to: 0,
            lag: -2,
        });
    }
    full.insert(Arc {
        from: 3,
        to: 4,
        lag: 0,
    });
    full.close(&|| false).unwrap();

    let mut choices = Choices {
        clauses: Vec::new(),
        options: Vec::new(),
        weights: [0; 64],
        all: 7,
    };
    choices.weights[..3].copy_from_slice(&[1, 2, 4]);
    let mut add = |requires, options: &[(u16, u16, i32)]| {
        choices.clauses.push(Clause {
            requires,
            start: choices.options.len() as u16,
            len: options.len() as u8,
            block: 0,
        });
        choices
            .options
            .extend(options.iter().map(|&(from, to, lag)| OptionArc {
                edge: Arc { from, to, lag },
                column: 0,
            }));
    };

    // The first two clocks are coupled by a disjunction, the last
    // two by a mandatory arc. All four have common activation bits.
    add(1, &[(1, 0, -1)]);
    add(2, &[(4, 0, -1)]);
    add(4, &[(2, 0, -1)]);
    add(1, &[(0, 3, 2)]);
    add(2, &[(0, 1, 2), (0, 2, 2)]);
    add(4, &[(3, 0, -2), (0, 4, 0)]);

    let graph = full.project(&mut choices, &|| false).unwrap();
    assert_eq!(graph.n, 5);
    let block = |i| choices.clauses.iter().find(|c| c.start == i).unwrap().block;
    assert_eq!(block(0), block(2));
    assert_eq!(block(0), block(4));
    assert_eq!(block(1), block(3));
    assert_ne!(block(0), block(1));

    let mut search = Optimizer::new(&choices, graph, &|| false);
    assert_eq!(search.maximum(), Some(6));

    for &clause in &choices.clauses {
        if clause.requires & 1 == 0 {
            assert!(
                choices
                    .arms(clause)
                    .iter()
                    .any(|arm| search.supports(arm.edge))
            );
        }
    }
}

#[test]
fn rescaled_duplicates_count_as_one_exclusion_in_a_tight_window() {
    // At most two of three unit jobs fit. A repeated disjunction
    // must not hide that overload, even above the distinct group cap.
    let mut lower = Vec::new();
    let mut upper = Vec::new();
    let mut entries = Vec::new();

    for (pair, (a, b)) in [(0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
        let start = 6 + 2 * pair;

        for (u, v, gate) in [(a, b, start), (b, a, start + 1)] {
            let i = lower.len();
            entries.extend([(i, v, 1.), (i, u, -1.), (i, gate, -2.)]);
            lower.push(-1.);
            upper.push(f64::INFINITY);
        }
        for j in 0..=super::GROUPS / 3 {
            let i = lower.len();
            let scale = [3., -0.5, 1., -7.][j % 4];
            entries.extend([
                (i, start, scale),
                (i, start + 1, scale),
                (i, 3 + a, -scale),
                (i, 3 + b, -scale),
            ]);
            lower.push(if scale > 0. {
                -scale
            } else {
                f64::NEG_INFINITY
            });
            upper.push(if scale < 0. { -scale } else { f64::INFINITY });
        }
    }

    let ids = (3..12).collect::<Vec<_>>();
    let make = |upper| {
        let mut cost = vec![0.; 12];
        cost[3..6].copy_from_slice(&[1., 2., 4.]);
        Problem::maximize(
            cost,
            Csr::from_triplets(lower.len(), 12, entries.iter().copied()).unwrap(),
            Bounds::new(lower.clone(), upper).unwrap(),
            Bounds::new(vec![0.; 12], vec![1.; 12]).unwrap(),
        )
        .unwrap()
    };

    let p = make(upper.clone());
    let mut model = Model::read(&p, &ids, &|| false).unwrap();
    let graph = model
        .distances
        .project(&mut model.choices, &|| false)
        .unwrap();
    assert_eq!(model.choices.clauses.len(), 3);
    assert_eq!(model.choices.options.len(), 6);
    assert_eq!(
        super::capacity::conflict(&model.choices, &graph, &[1, 2, 3], &[0, 1, 2]),
        Some(7)
    );
    assert_eq!(solve(&p, &ids, || false).unwrap().objective, 6.);

    // Check the threshold before ignoring a repeated support.
    upper[3] = 0.;
    assert!(Model::read(&make(upper), &ids, &|| false).is_none());
}

#[test]
fn overloads_survive_clock_shifts_and_independent_enumeration() {
    use super::capacity::conflict;

    let mut draw = random_index(572839);
    let mut excluded = 0;
    let mut partial = 0;

    for k in 0..128 {
        let n = 5;
        let mut graph = Distances::new(n + 1);
        let mut choices = Choices {
            clauses: Vec::new(),
            options: Vec::new(),
            weights: [1; 64],
            all: (1 << n) - 1,
        };

        let mut starts = [0; 6];
        let mut lengths = [0; 6];
        let clocks = [1, 2, 3, 4, 5];

        for &v in &clocks {
            let i = usize::from(v);
            starts[i] = draw(5) as i32;
            lengths[i] = 1 + draw(3) as i32;
            graph.insert(Arc {
                from: 0,
                to: v,
                lag: starts[i],
            });
            graph.insert(Arc {
                from: v,
                to: 0,
                lag: -starts[i] - 3,
            });
        }

        // Include asymmetric, sequence-dependent setup times. The
        // ordinary fixed-length case is only one part of this test.
        for &u in &clocks {
            for &v in &clocks[..usize::from(u - 1)] {
                choices.clauses.push(Clause {
                    requires: (1 << (u - 1)) | (1 << (v - 1)),
                    start: choices.options.len() as u16,
                    len: 2,
                    block: 0,
                });

                for (from, to) in [(u, v), (v, u)] {
                    let extra = if k % 3 == 0 { 0 } else { draw(3) as i32 - 1 };
                    let lag = lengths[usize::from(from)] + extra;
                    choices.options.push(OptionArc {
                        edge: Arc { from, to, lag },
                        column: 0,
                    });
                }
            }
        }
        let mut active: Vec<_> = (0..choices.clauses.len() as u16).collect();
        let found = conflict(&choices, &graph, &clocks, &active);

        if let Some(core) = found {
            excluded += 1;
            partial += usize::from(core != choices.all);

            // Difference constraints with integer bounds admit an
            // integer potential whenever they are feasible.
            for code in 0..4usize.pow(5) {
                let t = |v: u16| starts[usize::from(v)] + ((code >> (2 * (v - 1))) & 3) as i32;
                assert!(
                    choices
                        .clauses
                        .iter()
                        .any(|&c| c.requires & core == c.requires
                            && choices.arms(c).iter().all(|arm| {
                                let e = arm.edge;
                                t(e.to) - t(e.from) < e.lag
                            }))
                );
            }
        }

        let mut shifts = [0; 6];
        let mut shifted = Distances::new(n + 1);

        for &v in &clocks {
            let i = usize::from(v);
            shifts[i] = draw(500001) as i32 - 250000;
            shifted.insert(Arc {
                from: 0,
                to: v,
                lag: starts[i] + shifts[i],
            });
            shifted.insert(Arc {
                from: v,
                to: 0,
                lag: -starts[i] - shifts[i] - 3,
            });
        }
        for arm in &mut choices.options {
            let e = &mut arm.edge;
            e.lag += shifts[usize::from(e.to)] - shifts[usize::from(e.from)];
        }

        active.reverse();
        assert_eq!(found, conflict(&choices, &shifted, &clocks, &active));
        active[0] = active[1];
        assert_eq!(conflict(&choices, &shifted, &clocks, &active), None);
    }
    assert!(
        excluded >= 25 && partial >= 10,
        "{excluded} exclusions, {partial} smaller sets"
    );
}

#[test]
fn local_origins_preserve_subsets_and_respect_external_references() {
    // Hub 2 is free to translate in a large box. Every pair of
    // leaves inherits its tightest bounds through the hub.
    let mut draw = random_index(219013);

    for seed in 0..48 {
        let mut graph = Distances::new(6);
        let mut options = Vec::new();

        for v in 1..=5 {
            graph.insert(Arc {
                from: 0,
                to: v,
                lag: -100,
            });
            graph.insert(Arc {
                from: v,
                to: 0,
                lag: -100,
            });

            if v != 2 {
                graph.insert(Arc {
                    from: 2,
                    to: v,
                    lag: draw(6) as i32,
                });
                graph.insert(Arc {
                    from: v,
                    to: 2,
                    lag: -10,
                });
            }

            options.push(OptionArc {
                edge: Arc {
                    from: v,
                    to: v % 5 + 1,
                    lag: draw(16) as i32 - 8,
                },
                column: 0,
            });
        }

        if seed % 3 == 1 {
            options.push(OptionArc {
                edge: Arc {
                    from: 0,
                    to: 2,
                    lag: 50,
                },
                column: 0,
            });
        } else if seed % 3 == 2 {
            graph.insert(Arc {
                from: 1,
                to: 3,
                lag: 2,
            });
        }

        graph.close(&|| false).unwrap();
        let mut choices = Choices {
            clauses: Vec::new(),
            options: options.clone(),
            all: 0,
            weights: [0; 64],
        };
        let reduced = graph.project(&mut choices, &|| false).unwrap();
        assert_eq!(reduced.fixed(0, 2), seed % 3 == 0);

        for mask in 0..1 << options.len() {
            let feasible = |base: &Distances| {
                let mut d = Distances {
                    n: base.n,
                    d: base.d.clone(),
                };

                for (j, a) in options.iter().enumerate() {
                    if mask & (1 << j) != 0 {
                        d.insert(a.edge);
                    }
                }

                d.close(&|| false).is_some()
            };
            assert_eq!(feasible(&graph), feasible(&reduced));
        }
    }
}

#[test]
fn propagating_the_chosen_switches_matches_full_closure() {
    use super::Column;

    let mut draw = random_index(973221);
    let mut feasible = 0;

    for k in 0..180 {
        let n = 3 + draw(16);
        let mut base = Distances::new(n);
        let edge = |from: usize, to: usize, slack: i32| Arc {
            from: from as u16,
            to: to as u16,
            lag: to as i32 - from as i32 - slack,
        };

        for _ in 0..2 * n {
            base.insert(edge(draw(n), draw(n), draw(8) as i32));
        }

        base.close(&|| false).unwrap();
        let mut full = Distances {
            n,
            d: base.d.clone(),
        };

        let mut columns = Vec::new();

        for _ in 0..3 * n {
            let from = draw(n);
            let to = draw(n);
            let active = draw(4) != 0;
            let slack = if !active || k % 2 != 0 {
                draw(10) as i32 - 5
            } else {
                draw(6) as i32
            };

            let arc = edge(from, to, slack);
            columns.push(Column::Switch {
                arc,
                active,
                one: false,
            });

            if active {
                full.insert(arc);
            }
        }

        let expected = full.close(&|| false).map(|_| full.potentials());
        feasible += usize::from(expected.is_some());
        assert_eq!(base.lift(&columns, &|| false), expected);
        assert!(base.lift(&columns, &|| true).is_none());
    }
    assert!((90..180).contains(&feasible));
}
