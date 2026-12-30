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
