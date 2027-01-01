use super::*;
use crate::{Bounds, Csr, pdlp::milp::random_index};

#[test]
fn priced_decisions_match_every_cardinality() {
    let mut draw = random_index(123456);

    for trial in 0..192 {
        let n = 2 + draw(10);
        let count = 2 + draw(15);
        let mut storage = Vec::new();

        for _ in 0..count {
            let forced = draw(n);
            let mut entries = Vec::new();

            for j in 0..n {
                if j == forced || draw(3) != 0 {
                    entries.push((j as u8, (1 + draw(10)) as u16));
                }
            }

            let sum = entries.iter().map(|&(_, w)| usize::from(w)).sum::<usize>();
            let d = 1 + draw(sum);
            storage.push((entries, d, 1. / (1. + (sum - d) as f64)));
        }

        let mut rows = storage
            .iter()
            .map(|(terms, d, w)| Row {
                terms,
                demand: *d as i64,
                weight: *w,
                ..Row::default()
            })
            .collect::<Vec<_>>();

        let feasible = |m: usize| {
            storage.iter().all(|(terms, d, _)| {
                terms
                    .iter()
                    .filter(|&&(j, _)| m & (1 << j) != 0)
                    .map(|&(_, w)| usize::from(w))
                    .sum::<usize>()
                    >= *d
            })
        };

        let expected = (0usize..1 << n)
            .filter(|&m| feasible(m))
            .map(usize::count_ones)
            .min()
            .unwrap() as usize;

        assert!(packing(&rows) <= expected, "{trial}");
        assert!(repeated_bound(&rows, n).bound <= expected, "{trial}");

        for k in 0..=n {
            let mut x = [false; WIDTH];
            let mut work = 1 << 24;
            let possible = improve(&mut rows, n, k, &mut x, &mut work, &|| false).unwrap();
            assert_eq!(possible, k >= expected, "{trial} {k}");

            if possible {
                let mask = (0..n).fold(0, |m, j| m | (usize::from(x[j]) << j));
                assert_eq!(mask.count_ones() as usize, k);
                assert!(feasible(mask));
            }
        }
    }
}

#[test]
fn arbitrary_cost_signs_row_units_and_rounding_preserve_optima() {
    let mut draw = random_index(730131);

    for trial in 0..128 {
        let n = 3 + draw(8);
        let m = 2 + draw(12);
        let sign = if trial % 2 == 0 { 1. } else { -1. };
        let cost = (0..n)
            .map(|_| if draw(2) == 0 { -1.25 } else { 1.25 })
            .collect::<Vec<_>>();

        let mut entries = Vec::new();

        let mut lo = vec![f64::NEG_INFINITY; m];

        let mut hi = vec![f64::INFINITY; m];

        for i in 0..m {
            let unit = [-3., 0.125, -0.0625, 5.][draw(4)];
            let mut total = 0;
            let mut offset = 0;
            let mandatory = draw(n);

            for (j, &c) in cost.iter().enumerate() {
                if j != mandatory && draw(3) == 0 {
                    continue;
                }
                let w = 1 + draw(11);
                total += w;
                let coefficient = if c * sign < 0. {
                    offset += w;
                    -unit
                } else {
                    unit
                };
                entries.push((i, j, coefficient * w as f64));
            }
            let side = unit * (draw(total) as f64 + 0.5 - offset as f64);

            if unit > 0. {
                lo[i] = side;
            } else {
                hi[i] = side;
            }
        }

        let make = if sign > 0. {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let mut p = make(
            cost,
            Csr::from_triplets(m, n, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap();
        p.set_offset(5.5).unwrap();

        let ids = (0..n).rev().collect::<Vec<_>>();
        let expected = (0..1 << n)
            .filter_map(|mask| {
                let x = (0..n)
                    .map(|j| f64::from(mask & (1 << j) != 0))
                    .collect::<Vec<_>>();
                (0..m)
                    .all(|i| {
                        let (cols, a) = p.constraints().row(i);
                        let value = cols
                            .iter()
                            .zip(a)
                            .map(|(&j, &v)| v * x[j as usize])
                            .sum::<f64>();
                        (p.row_bounds().lower()[i]..=p.row_bounds().upper()[i]).contains(&value)
                    })
                    .then(|| sign * p.objective_value(&x))
            })
            .reduce(f64::min)
            .unwrap();

        let answer = solve(&p, &ids, || false).unwrap();
        assert_eq!(answer.violation, 0.);
        assert_eq!(sign * answer.objective, expected);
    }
}

#[test]
fn checks_opposite_sides_and_abstains_on_incomplete_proofs() {
    // The unique single switch that covers both rows violates the
    // upper side. The two other switches give a feasible larger cover.
    let mut p = Problem::minimize(
        vec![1.; 3],
        Csr::from_triplets(2, 3, [(0, 0, 3.), (0, 1, 1.), (1, 0, 1.), (1, 2, 1.)]).unwrap(),
        Bounds::new(vec![1.; 2], vec![1., f64::INFINITY]).unwrap(),
        Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
    )
    .unwrap();

    let ids = [0, 1, 2];
    assert!(solve(&p, &ids, || false).is_none());
    assert!(candidate(&p, vec![0., 1., 1.], &ids, 0.).is_some());
    assert!(solve(&p, &ids, || true).is_none());
    assert!(solve(&p, &ids[..2], || false).is_none());
    p.set_objective(vec![1., 1., 1f64.next_up()]).unwrap();
    assert!(solve(&p, &ids, || false).is_none());
    let rows = [Row {
        terms: &[(0, 1)],
        demand: 1,
        ..Row::default()
    }];

    let mut x = [true; WIDTH];
    assert!(finish(&rows, &[0], 0, &mut x, &mut 0, &|| false).is_none());
    assert!(finish(&rows, &[0], 0, &mut x, &mut 16, &|| true).is_none());
}

#[test]
fn batched_loss_matches_separate_add_then_drop() {
    let mut draw = random_index(3564913);

    for _ in 0..96 {
        let n = 24;
        let mut x = [false; WIDTH];
        let mut offers = Vec::new();

        for (j, b) in x[..n].iter_mut().enumerate() {
            *b = draw(2) == 0;

            if !*b && offers.len() < 8 {
                offers.push(j);
            }
        }

        let mut storage = Vec::new();

        for _ in 0..19 {
            let terms = (0..n)
                .filter_map(|j| {
                    if draw(3) == 0 {
                        None
                    } else {
                        Some((j as u8, 1 + draw(5) as u16))
                    }
                })
                .collect::<Vec<_>>();
            storage.push((terms, 1 + draw(n * 2) as i64, 1 + draw(256) as u16));
        }

        let rows = storage
            .iter()
            .map(|(terms, demand, _)| Row {
                terms,
                demand: *demand,
                ..Row::default()
            })
            .collect::<Vec<_>>();

        let prices = storage
            .iter()
            .map(|&(_, _, price)| price)
            .collect::<Vec<_>>();

        let penalty = |bits: &Set| {
            rows.iter()
                .zip(&prices)
                .map(|(r, &p)| r.missing(bits).max(0) * i64::from(p))
                .sum::<i64>()
        };

        for add in [&offers[..], &[][..]] {
            let batch = propose::losses(&rows, &x, &prices, add);

            for i in 0..n {
                if !x[i] {
                    continue;
                }

                for (slot, &value) in batch[i][..add.len().max(1)].iter().enumerate() {
                    let mut trial = x;

                    if let Some(&j) = add.get(slot) {
                        trial[j] = true;
                    }
                    let before = penalty(&trial);
                    trial[i] = false;
                    assert_eq!(value, (penalty(&trial) - before) as f32);
                }
            }
        }
    }
}

#[test]
fn swaps_can_replace_two_essential_columns_and_stop_without_a_bound() {
    // Neither incumbent column can be removed alone.
    let rows = [
        Row {
            terms: &[(0, 1), (2, 1)],
            demand: 1,
            ..Row::default()
        },
        Row {
            terms: &[(1, 1), (2, 1)],
            demand: 1,
            ..Row::default()
        },
    ];

    let mut best = [false; WIDTH];
    best[..2].fill(true);
    let old = best;
    let mut work = 1000;
    assert_eq!(
        propose::exchange(&rows, 3, &mut best, &mut 0, &|| false),
        None
    );
    assert_eq!(
        propose::exchange(&rows, 3, &mut best, &mut work, &|| true),
        None
    );
    assert_eq!(best, old);
    assert_eq!(
        propose::exchange(&rows, 3, &mut best, &mut work, &|| false),
        Some(true)
    );
    assert_eq!(&best[..3], &[false, false, true]);
    let winner = best;
    assert_eq!(
        propose::exchange(&rows, 3, &mut best, &mut work, &|| false),
        Some(false)
    );
    assert_eq!(best, winner);
    assert!(propose::project(&rows, &mut [0.5; 3], 0, &|| true).is_none());
}

#[test]
fn disjoint_supports_certify_a_rounded_cover_without_pricing() {
    // The first requirement needs two columns even though its demand
    // is not a multiple of the common contribution. The middle row
    // overlaps it and cannot contribute another independent count.
    let tail: [Term; WIDTH - 3] = std::array::from_fn(|i| (i as u8 + 2, 1));
    let mut rows = [
        Row {
            terms: &[(0, 3), (1, 3)],
            demand: 5,
            ..Row::default()
        },
        Row {
            terms: &[(1, 1), (255, 1)],
            demand: 1,
            ..Row::default()
        },
        Row {
            terms: &[(255, u16::MAX)],
            demand: i64::from(u16::MAX),
            ..Row::default()
        },
        Row {
            terms: &tail,
            demand: tail.len() as i64,
            ..Row::default()
        },
    ];
    assert_eq!(packing(&rows), WIDTH);
    let mut weighted = rows;
    weighted[0].terms = &[(0, 2), (1, 3)];
    weighted[1].terms = &[(1, 1), (255, 2)];
    assert_eq!(packing(&weighted), WIDTH);

    for r in &mut rows {
        r.weight = 1.;
    }

    let point = minimum(&mut rows, WIDTH, &|| false).unwrap();
    assert_eq!(point, [true; WIDTH]);
    assert!(rows.iter().all(|row| row.price == 0));
    assert!(minimum(&mut rows, WIDTH, &|| true).is_none());
}

#[test]
fn overlapping_rows_charge_each_switch_only_up_to_its_degree() {
    // All three requirements need one switch. A packing sees only
    // one row, but each switch hits at most two of the three rows.
    let mut rows = [
        Row {
            terms: &[(0, 3), (1, 3)],
            demand: 2,
            ..Row::default()
        },
        Row {
            terms: &[(1, 7), (2, 7)],
            demand: 6,
            ..Row::default()
        },
        Row {
            terms: &[(0, 1), (2, 1)],
            demand: 1,
            ..Row::default()
        },
    ];
    assert_eq!(packing(&rows), 1);
    assert_eq!(repeated_bound(&rows, 3).bound, 2);
    rows.reverse();
    assert_eq!(repeated_bound(&rows, 3).bound, 2);

    // All rows now meet at column 0. Average incidence would give
    // an invalid bound. Unequal coefficients cannot count as a unit.
    rows[1].terms = &[(0, 7), (2, 7)];
    assert_eq!(repeated_bound(&rows, 3).bound, 1);
    rows[1].terms = &[(0, 1), (1, 7)];
    assert_eq!(repeated_bound(&rows, 3).bound, 1);
}

#[test]
fn repeated_counts_cover_the_full_row_and_column_limits() {
    let terms = std::array::from_fn::<_, WIDTH, _>(|j| (j as u8, u16::MAX));
    let row = Row {
        terms: &terms,
        demand: i64::from(u16::MAX) * WIDTH as i64 - 1,
        ..Row::default()
    };
    let all = repeated_bound(&[row; ROWS], WIDTH);
    assert_eq!(all.bound, WIDTH);
    assert!(all.tight().is_empty());
    assert_eq!(
        repeated_bound(&[row; MASK_BITS], WIDTH).tight().len(),
        MASK_BITS
    );
}

#[test]
fn least_frequent_columns_recover_mixed_widths() {
    // Groups of one, two and three switches. Every pair of groups
    // needs two switches. One more row only hits the last group.
    let mut rows = [
        Row {
            terms: &[(0, 3), (1, 3), (2, 3)],
            demand: 5,
            ..Row::default()
        },
        Row {
            terms: &[(1, 1), (2, 1), (3, 1), (4, 1), (5, 1)],
            demand: 2,
            ..Row::default()
        },
        Row {
            terms: &[(3, 1), (4, 1)],
            demand: 1,
            ..Row::default()
        },
        Row {
            terms: &[(0, 2), (3, 2), (4, 2), (5, 2)],
            demand: 4,
            ..Row::default()
        },
    ];

    for _ in 0..rows.len() {
        let best = repeated_bound(&rows, 6);
        assert_eq!(best.bound, 3);
        assert_eq!(best.tight().len(), 3);
        assert!(
            best.tight()
                .iter()
                .all(|&i| rows[usize::from(i)].terms.len() > 2)
        );
        rows.rotate_left(1);
    }
    rows[0].demand = 3;
    let weaker = repeated_bound(&rows, 6);
    assert_eq!(weaker.bound, 3);
    assert!(weaker.tight().is_empty());
}

#[test]
fn tight_classes_repair_rounding_without_rejecting_columns() {
    // All pairwise group sums are at least two. A cover with three
    // switches must therefore use one from each group. Start with
    // identical fractional values and require the second of each.
    let terms = [0, 1, 2].map(|group| {
        (0..18)
            .filter(|j| j / 6 != group)
            .map(|j| (j as u8, 1))
            .collect::<Vec<_>>()
    });

    let mut rows = terms
        .iter()
        .map(|t| Row {
            terms: t,
            demand: 2,
            ..Row::default()
        })
        .collect::<Vec<_>>();

    let forced = [[(1, 1)], [(7, 1)], [(13, 1)]];
    rows.extend(forced.iter().map(|t| Row {
        terms: t,
        demand: 1,
        ..Row::default()
    }));

    for _ in 0..rows.len() {
        let overlap = repeated_bound(&rows, 18);
        assert_eq!(overlap.bound, 3);
        assert_eq!(overlap.tight().len(), 3);
        let point =
            propose::grouped(&rows, &mut [0.5; 18], &overlap, &mut 65536, &|| false).unwrap();
        assert_eq!(point.iter().filter(|&&b| b).count(), 3);
        assert!(rows.iter().all(|r| r.missing(&point) <= 0));
        assert!(point[1] && point[7] && point[13]);
        rows.rotate_right(1);
    }
    let overlap = repeated_bound(&rows, 18);
    assert!(propose::grouped(&rows, &mut [0.5; 18], &overlap, &mut 0, &|| false).is_none());
    assert!(propose::grouped(&rows, &mut [0.5; 18], &overlap, &mut 65536, &|| true).is_none());

    // Two forced switches in one group make the three-switch target
    // impossible. The exchange may abstain but cannot prove rejection.
    rows.push(Row {
        terms: &[(0, 1)],
        demand: 1,
        ..Row::default()
    });
    assert!(propose::grouped(&rows, &mut [0.5; 18], &overlap, &mut 65536, &|| false).is_none());
}

#[test]
fn tight_rows_allow_free_class_counts_and_check_original_bounds() {
    // The four cycle sums do not determine the individual class
    // counts. A uniform projection chooses one in each class.
    let n = 20;
    let terms = (0..4)
        .map(|i| {
            (0..n)
                .filter(|&j| j / 5 == i || j / 5 == (i + 1) % 4)
                .map(|j| (j as u8, 2))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();

    let rows = terms
        .iter()
        .map(|t| Row {
            terms: t,
            demand: 3,
            ..Row::default()
        })
        .collect::<Vec<_>>();
    let overlap = repeated_bound(&rows, n);
    let point = propose::grouped(&rows, &mut [0.5; 20], &overlap, &mut 32768, &|| false).unwrap();
    assert_eq!(point.iter().filter(|&&b| b).count(), 4);
    assert!(rows.iter().all(|r| r.missing(&point) <= 0));

    let mut entries = Vec::new();
    let mut lo = Vec::new();

    for (i, t) in terms.iter().enumerate() {
        let mut bound = 3.;

        for &(j, _) in t {
            let sign = if j % 2 == 0 {
                1.
            } else {
                bound -= 2.;
                -1.
            };
            entries.push((i, usize::from(j), 2. * sign));
        }
        lo.push(bound);
    }

    let costs = (0..n)
        .map(|j| if j % 2 == 0 { 1. } else { -1. })
        .collect::<Vec<_>>();

    let a = Csr::from_triplets(4, n, entries).unwrap();
    let vars = Bounds::new(vec![0.; n], vec![1.; n]).unwrap();
    let ids = (0..n).rev().collect::<Vec<_>>();

    for upper in [f64::INFINITY, lo[0]] {
        let p = Problem::minimize(
            costs.clone(),
            a.clone(),
            Bounds::new(lo.clone(), vec![upper; 4]).unwrap(),
            vars.clone(),
        )
        .unwrap();
        let answer = solve(&p, &ids, || false);

        if upper.is_finite() {
            // Every even activity fails the odd equality.
            assert!(answer.is_none());
        } else {
            let answer = answer.unwrap();
            assert_eq!(answer.objective, -6.);
            assert_eq!(answer.violation, 0.);
        }
    }
}

#[test]
fn same_width_noise_does_not_hide_regular_overlap() {
    // All pairs across three groups of two. Another row of the same
    // width contains precisely the switches of higher degree.
    let supports = [[0, 1, 2, 3], [2, 3, 4, 5], [0, 2, 4, 5], [0, 1, 4, 5]];
    let terms = supports.map(|js| js.map(|j| (j, 1)));
    let mut rows = terms.each_ref().map(|t| Row {
        terms: t,
        demand: 2,
        ..Row::default()
    });

    // Each of the original three rows still touches a least frequent column.
    for _ in 0..rows.len() {
        let result = repeated_bound(&rows, 6);
        assert_eq!(result.bound, 3);
        assert_eq!(result.tight().len(), 3);
        assert!(
            result
                .tight()
                .iter()
                .all(|&i| rows[usize::from(i)].terms != terms[2])
        );
        rows.rotate_left(1);
    }
}

#[test]
fn disjoint_classes_can_guide_exchanges_at_degree_one() {
    let rows = [
        Row {
            terms: &[(0, 1), (1, 1)],
            demand: 1,
            ..Row::default()
        },
        Row {
            terms: &[(2, 3), (3, 3), (4, 3)],
            demand: 5,
            ..Row::default()
        },
        Row {
            terms: &[(1, 1), (3, 1)],
            demand: 1,
            ..Row::default()
        },
    ];
    let overlap = repeated_bound(&rows, 5);
    assert_eq!(overlap.bound, 3);
    assert_eq!(overlap.tight(), &[0, 1]);
    let x = propose::grouped(&rows, &mut [0.5; 5], &overlap, &mut 65536, &|| false).unwrap();
    assert_eq!(x[..5].iter().filter(|&&b| b).count(), 3);
    assert!(rows.iter().all(|r| r.missing(&x) <= 0));
}

#[test]
fn tight_weighted_rows_distinguish_equal_supports() {
    // All four columns have the same support. One selection of each
    // weight pattern pays both requirements exactly.
    let mut rows = [
        Row {
            terms: &[(0, 1), (1, 1), (2, 2), (3, 2)],
            demand: 3,
            ..Row::default()
        },
        Row {
            terms: &[(0, 2), (1, 2), (2, 1), (3, 1)],
            demand: 3,
            ..Row::default()
        },
        Row {
            terms: &[(1, 1)],
            demand: 1,
            ..Row::default()
        },
        Row {
            terms: &[(3, 1)],
            demand: 1,
            ..Row::default()
        },
    ];

    for _ in 0..rows.len() {
        let overlap = repeated_bound(&rows, 4);
        assert_eq!(overlap.bound, 2);
        assert_eq!(overlap.tight().len(), 2);
        let x = propose::grouped(&rows, &mut [0.5; 4], &overlap, &mut 65536, &|| false).unwrap();
        assert_eq!(&x[..4], &[false, true, false, true]);
        rows.rotate_right(1);
    }
}

#[test]
fn large_weight_patterns_keep_the_bound_when_the_label_overflows() {
    let high = u16::MAX;
    let a = [(0, 1), (1, high), (2, 1), (3, high)];
    let b = [(0, high), (1, 1), (2, high), (3, 1)];
    let rows = std::array::from_fn::<_, 6, _>(|i| Row {
        terms: if i % 2 == 0 { &a } else { &b },
        demand: 65536,
        ..Row::default()
    });
    let overlap = repeated_bound(&rows, 4);
    assert_eq!(overlap.bound, 2);
    assert_eq!(overlap.tight().len(), 6);
    assert!(propose::grouped(&rows, &mut [0.5; 4], &overlap, &mut 65536, &|| false).is_none());
    let overlap = repeated_bound(&rows[..4], 4);
    let point =
        propose::grouped(&rows[..4], &mut [0.5; 4], &overlap, &mut 65536, &|| false).unwrap();
    assert!(rows.iter().all(|row| row.missing(&point) <= 0));
}

#[test]
fn nested_widths_recover_unequal_groups_with_repeated_weights() {
    // Every column contributes two in one row and one in another.
    // The groups have sizes 2, 3 and 4. No single width covers them.
    let mut rows = [
        Row {
            terms: &[(0, 2), (1, 2), (2, 1), (3, 1), (4, 1)],
            demand: 3,
            ..Row::default()
        },
        Row {
            terms: &[(1, 1), (3, 1)],
            demand: 1,
            ..Row::default()
        },
        Row {
            terms: &[(2, 2), (3, 2), (4, 2), (5, 1), (6, 1), (7, 1), (8, 1)],
            demand: 3,
            ..Row::default()
        },
        Row {
            terms: &[(0, 1), (1, 1), (5, 2), (6, 2), (7, 2), (8, 2)],
            demand: 3,
            ..Row::default()
        },
    ];

    for _ in 0..rows.len() {
        let overlap = repeated_bound(&rows, 9);
        assert_eq!(overlap.bound, 3);
        assert_eq!(overlap.tight().len(), 3);
        let x = propose::grouped(&rows, &mut [0.5; 9], &overlap, &mut 65536, &|| false).unwrap();
        assert_eq!(x[..9].iter().filter(|&&b| b).count(), 3);
        assert!(rows.iter().all(|row| row.missing(&x) <= 0));
        rows.rotate_right(1);
    }
}

#[test]
fn total_capacity_comparison_handles_all_terms_on_one_column() {
    // Multiplying the largest column sum by n exceeds 32 bits.
    let mut terms = [(0, 1u16); 32];

    for (i, t) in terms.iter_mut().enumerate() {
        t.0 = i as u8;
    }
    terms[0].1 = u16::MAX;
    let rows = [Row {
        terms: &terms,
        demand: i64::from(u16::MAX),
        ..Row::default()
    }; ROWS];
    let best = repeated_bound(&rows, WIDTH);
    assert_eq!(best.bound, 1);
    assert!(best.tight().is_empty());
}

#[test]
fn dependent_cycle_counts_can_change_after_rounding() {
    // All four adjacent sums must equal two. Both (1,1,1,1) and
    // (2,0,2,0) work. Only the latter satisfies the singleton rows.
    let supports = [0, 1, 2, 3].map(|i| {
        (0..20)
            .filter(|&j| j / 5 == i || j / 5 == (i + 1) % 4)
            .map(|j| (j as u8, 1))
            .collect::<Vec<_>>()
    });

    let mut rows = supports
        .iter()
        .map(|t| Row {
            terms: t,
            demand: 2,
            ..Row::default()
        })
        .collect::<Vec<_>>();

    let forced = [[(0, 1)], [(1, 1)], [(10, 1)], [(11, 1)]];
    rows.extend(forced.iter().map(|t| Row {
        terms: t,
        demand: 1,
        ..Row::default()
    }));

    for _ in 0..rows.len() {
        let overlap = repeated_bound(&rows, 20);
        assert_eq!(overlap.bound, 4);
        assert_eq!(overlap.tight().len(), 4);
        let x = propose::grouped(&rows, &mut [0.5; 20], &overlap, &mut 65536, &|| false).unwrap();
        assert_eq!(x[..20].iter().filter(|&&b| b).count(), 4);
        assert!(rows.iter().all(|row| row.missing(&x) <= 0));
        rows.rotate_right(1);
    }
}
