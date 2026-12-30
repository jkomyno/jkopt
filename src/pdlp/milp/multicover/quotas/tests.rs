use super::*;
use crate::{Bounds, Csr};

fn instance(n: usize, rows: &[(u64, u32)], maximize: bool) -> Problem {
    let mut terms = Vec::new();
    let mut lo = Vec::new();
    let mut hi = Vec::new();

    for (i, &(mask, need)) in rows.iter().enumerate() {
        let a = [1., -7., 3., -0.25][i % 4];

        for b in bits(mask) {
            terms.push((i, b.trailing_zeros() as usize, a));
        }

        let target = (need as f64) * a / 2.;
        lo.push(if a > 0. { target } else { f64::NEG_INFINITY });
        hi.push(if a > 0. { f64::INFINITY } else { target });
    }

    let build = if maximize {
        Problem::maximize
    } else {
        Problem::minimize
    };

    build(
        vec![if maximize { -1. } else { 1. }; n],
        Csr::from_triplets(rows.len(), n, terms).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
    )
    .unwrap()
    .with_offset(-3.25)
    .unwrap()
}

// With three divisible variables a vertex has a 0/1 basis of
// determinant at most two. Half-integral sides only require quarters.
fn enumerate(rows: &[(u64, u32)]) -> u32 {
    let mut best = 40;

    for x in 0_u64..128 {
        for a in 0..=4 {
            for b in 0..=4 {
                for c in 0..=4 {
                    let price = 4 * x.count_ones() + a + b + c;

                    if price < best
                        && rows.iter().all(|&(mask, d)| {
                            let volume = |j: u32| u32::from(mask & (1_u64 << j) != 0u64);
                            4 * (x & mask).count_ones()
                                + a * volume(7)
                                + b * volume(8)
                                + c * volume(9)
                                >= 2 * d
                        })
                    {
                        best = price;
                    }
                }
            }
        }
    }

    best
}

#[test]
fn grouping_matches_quarter_grid_on_mixed_demands() {
    let mut seed = 884953_u64;
    let mut draw = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        seed >> 32
    };

    let ids = (0..7).collect::<Vec<_>>();
    let mut matched = 0;

    for i in 0..384 {
        let mut rows = vec![(0b1111, 2), (0b1110000, 2)];

        for _ in 0..14 {
            let mask = 1 + draw() % 1023;
            let need = 1 + draw() as u32 % mask.count_ones();
            let need = 2 * need - u32::from(i % 2 == 1 && draw() & 1 != 0);
            rows.push((mask, need));
        }
        let p = instance(10, &rows, i % 4 >= 2);
        let best = enumerate(&rows);
        let point = solve(&p, &ids, || false).unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(
            point.objective,
            -3.25 + p.sense().sign() * f64::from(best) / 4.
        );
        let grouped = Cover::new(&rows, 127, 2).unwrap();

        if let Some(plan) = grouped.search(&|| false) {
            matched += 1;
            assert_eq!(
                4 * plan.selected.count_ones() + 2 * plan.half.count_ones(),
                best
            );
            assert!(
                rows.iter()
                    .all(|&(mask, d)| 2 * (mask & plan.selected).count_ones()
                        + (mask & plan.half).count_ones()
                        >= d)
            );
        }
    }
    assert!(matched >= 256, "{matched}");
}

#[test]
fn fractional_cost_between_levels_requires_more_proof() {
    for d in [1, 2] {
        let rows = [(1, 2), (6, d), (10, d), (12, d)];
        let p = instance(4, &rows, false);
        // The triangle costs 3/4 or 3/2. A feasible point on the
        // next price level cannot be used to round the optimum up.
        let unit = if d == 1 { 2 } else { 1 };
        let scaled = rows.map(|(mask, b)| (mask, b * unit / 2));
        let grouped = Cover::new(&scaled, 1, unit).unwrap();
        assert!(grouped.search(&|| false).is_none());
        let point = solve(&p, &[0], || false).unwrap();
        assert_eq!(point.objective, -2.25 + 0.75 * f64::from(d));
        assert_eq!(point.violation, 0.);
    }
}

#[test]
fn disconnected_triangles_and_optional_switches() {
    let rows = [(1, 2), (6, 1), (10, 1), (12, 1), (48, 1), (80, 1), (96, 1)];
    let p = instance(7, &rows, false);
    let point = solve(&p, &[0], || false).unwrap();
    assert_eq!(point.objective, -0.75);
    assert_eq!(point.x[1..], [0.25; 6]);

    let p = instance(4, &[(3, 2), (5, 2), (9, 2)], false);
    let point = solve(&p, &[0], || false).unwrap();
    assert_eq!(point.objective, -2.25);
    assert_eq!(point.x, [1., 0., 0., 0.]);
}

#[test]
fn unequal_costs_and_interruption_leave_work_for_the_generic_search() {
    let mut p = instance(4, &[(3, 2), (5, 3), (10, 3)], false);
    assert_eq!(solve(&p, &[0, 1], || false).unwrap().objective, -0.25);
    assert!(solve(&p, &[0, 1], || true).is_none());
    p.set_objective(vec![1., 1., 1., 1.0_f64.next_up()])
        .unwrap();
    assert!(solve(&p, &[0, 1], || false).is_none());
}

#[test]
fn shared_switches_match_separate_quarter_grids() {
    let mut state = 601913u32;
    let mut draw = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        state >> 8
    };

    let ids = (0..6).collect::<Vec<_>>();

    for case in 0..96 {
        let mut rows = vec![(0b111111, 2)];

        for first in [6, 9, 12] {
            for _ in 0..8 {
                let mask = u64::from(draw() % 64) | (u64::from(1 + draw() % 7) << first);
                let demand = 1 + draw() % (mask.count_ones() * 2);
                rows.push((mask, demand));
            }
        }

        let mut best = 60;

        for switches in 1_u64..64 {
            let mut cost = 4 * switches.count_ones();

            for first in [6, 9, 12] {
                let mut price = 13;

                for x in 0..=4 {
                    for y in 0..=4 {
                        for z in 0..=4 {
                            let q = [0, x, y, x + y, z, x + z, y + z, x + y + z];

                            if x + y + z < price
                                && rows.iter().all(|&(mask, demand)| {
                                    let subset = ((mask >> first) & 7) as usize;
                                    subset == 0
                                        || q[subset] + 4 * (mask & switches).count_ones()
                                            >= 2 * demand
                                })
                            {
                                price = x + y + z;
                            }
                        }
                    }
                }

                if price > 12 {
                    cost = 60;
                    break;
                }
                cost += price;
            }

            best = best.min(cost);
        }

        let p = instance(15, &rows, case % 2 != 0);
        let point = solve(&p, &ids, || false).unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(
            point.objective,
            -3.25 + p.sense().sign() * f64::from(best) / 4.
        );
    }
}

#[test]
fn continuous_thirds_cannot_be_rounded_to_quarters() {
    // All four triples must cover one. Summing them gives a lower
    // bound of 4/3, attained by putting 1/3 on each resource.
    let rows = [(1, 2), (14, 2), (22, 2), (26, 2), (28, 2)];
    let p = instance(5, &rows, false);
    assert!(components::solve(&rows, 1, 5, &|| false).is_none());
    assert!(solve(&p, &[0], || false).is_none());
}

#[test]
fn overlapping_prices_match_four_resource_vertices() {
    // A four-by-four 0/1 basis has determinant at most three in
    // magnitude (Hadamard on its bordered sign matrix). For half-unit
    // demands a vertex lies on the quarter grid or the sixth grid.
    // Evaluate both in twelfths, independently of row pricing.
    let mut state = 48105u32;
    let mut draw = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        state >> 8
    };

    let mut proved = 0;

    for case in 0..192 {
        let mut rows = vec![(15, 2), (240, 2)];

        for _ in 0..10 {
            let mask = 1 + u64::from(draw() % 255);
            let need = 1 + draw() % (mask.count_ones() * 2);
            rows.push((mask, need));
        }
        let p = instance(8, &rows, case % 2 != 0);
        let Some(point) = solve(&p, &[0, 1, 2, 3], || false) else {
            continue;
        };
        assert_eq!(point.violation, 0.);
        let mut best = 96;

        for switches in 1_u64..16 {
            let cost = 12 * switches.count_ones();

            for step in [2_u32, 3] {
                let radix = 1 + 12 / step;

                for mut index in 0..radix.pow(4) {
                    let allocation: [u32; 4] = std::array::from_fn(|_| {
                        let q = index % radix;
                        index /= radix;
                        step * q
                    });

                    let price = cost + allocation.iter().sum::<u32>();

                    if price < best
                        && rows.iter().all(|&(mask, demand)| {
                            let supply = bits(mask >> 4)
                                .map(|b| allocation[b.trailing_zeros() as usize])
                                .sum::<u32>();
                            12 * (mask & switches).count_ones() + supply >= 6 * demand
                        })
                    {
                        best = price;
                    }
                }
            }
        }
        assert_eq!(
            point.objective,
            -3.25 + p.sense().sign() * f64::from(best) / 12.
        );
        proved += 1;
    }
    assert!(proved >= 128, "{proved}");
}

#[test]
fn cardinality_iterator_matches_all_sparse_submasks_in_order() {
    let columns = [0, 2, 11, 18, 24, 31, 37, 48, 63];

    for packed in 0..1 << columns.len() {
        let mask = bits(packed).fold(0u64, |m, b| m | (1 << columns[b.trailing_zeros() as usize]));

        let mut expected = vec![vec![]; columns.len() + 1];
        let mut subset = mask;

        loop {
            expected[subset.count_ones() as usize].push(subset);

            if subset == 0 {
                break;
            }
            subset = (subset - 1) & mask;
        }

        for count in 0..=mask.count_ones() {
            assert!(choices(mask, count).eq(expected[count as usize].iter().copied()));
        }
    }

    let mask = u64::MAX << (64 - GROUP_WIDTH);

    for count in [1, GROUP_WIDTH as u32 - 1] {
        assert_eq!(choices(mask, count).count(), GROUP_WIDTH);
    }
}
