use super::*;
use crate::{Bounds, Csr};
use std::cell::Cell;

const IDS: [usize; 2] = [3, 4];

// Each arm requires a*x + b*y >= d. Include signed row scaling and
// complementary literals on translated integer intervals.
fn two(faces: [[f64; 3]; 2], cost: [f64; 3], shift: bool, big: f64) -> Problem {
    let (a, b, equality) = if shift { (-3., 5., -8.) } else { (0., 0., 1.) };
    let sign = if shift { -1. } else { 1. };
    let mut entries = vec![
        (0, 3, -3.),
        (0, 4, -3. * sign),
        (1, 0, -1.),
        (1, 2, 1.),
        (2, 1, 7.),
        (2, 2, -7.),
    ];

    let mut lower = vec![-3. * equality, 0., f64::NEG_INFINITY];

    let mut upper = vec![-3. * equality, f64::INFINITY, 0.];

    for (j, [u, v, d]) in faces.into_iter().enumerate() {
        let scale = if j == 0 { 5. } else { -2. };
        let on = if j == 0 {
            a + 1.
        } else if shift {
            b
        } else {
            1.
        };
        let gate = if j == 0 { -big } else { -sign * big };
        let r = 3 + j;
        entries.extend([
            (r, 0, u * scale),
            (r, 1, v * scale),
            (r, 3 + j, gate * scale),
        ]);
        let side = (d + gate * on) * scale;
        lower.push(if scale > 0. { side } else { f64::NEG_INFINITY });
        upper.push(if scale < 0. { side } else { f64::INFINITY });
    }

    Problem::minimize(
        vec![cost[0], cost[1], cost[2], 0., 0.],
        Csr::from_triplets(5, 5, entries).unwrap(),
        Bounds::new(lower, upper).unwrap(),
        Bounds::new(
            vec![0., 0., 0., a, b],
            vec![4., 5., f64::INFINITY, a + 1., b + 1.],
        )
        .unwrap(),
    )
    .unwrap()
}

#[test]
fn signed_shifts_and_reversed_arm_order_preserve_the_price() {
    for shift in [false, true] {
        let mut faces = [[1., 1., 2.], [1., 0., 4.]];

        for _ in 0..2 {
            let p = two(faces, [1., 1., 10.], shift, 32.);
            let mut found = 0;
            let (point, _) = solve(&p, &[4, 3], 1e-8, || false, || found += 1).unwrap();
            assert_eq!(found, 1);
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, 12.);
            assert_eq!(point.x[..3], [1., 1., 1.]);
            let reversed = Problem::maximize(
                p.objective().iter().map(|x| -x).collect(),
                p.constraints().clone(),
                p.row_bounds().clone(),
                p.var_bounds().clone(),
            )
            .unwrap()
            .with_offset(20.)
            .unwrap();
            assert_eq!(
                solve(&reversed, &IDS, 1e-8, || false, || {})
                    .unwrap()
                    .0
                    .objective,
                8.
            );
            faces.reverse();
        }
    }
}

#[test]
fn the_peak_is_identified_by_its_links_even_when_it_costs_less() {
    // x >= y + 2 or y >= x + 3. x costs more, so delay y unless
    // the peak becomes expensive enough to reverse the decision.
    for (weight, expected) in [(1., 6.), (4., 15.), (10., 28.)] {
        let p = two([[1., -1., 2.], [-1., 1., 3.]], [4., 1., weight], true, 32.);
        let p = Problem::minimize(
            p.objective().to_vec(),
            p.constraints().clone(),
            p.row_bounds().clone(),
            Bounds::new(
                p.var_bounds().lower().to_vec(),
                vec![f64::INFINITY, f64::INFINITY, f64::INFINITY, -2., 6.],
            )
            .unwrap(),
        )
        .unwrap();
        let m = Extent::read(&p, &IDS).unwrap();
        assert_eq!(m.peak.column, 2);
        let (point, lower) = solve(&p, &IDS, 1e-8, || false, || {}).unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, expected);
        assert_eq!(lower, expected);
    }
}

#[test]
fn a_cheaper_fractional_crease_prevents_an_integer_grid_certificate() {
    // At x=y=7/5 the true price is 16.8. The unit grid needs T >= 2.
    for offset in [0., 1e20, -1e20] {
        let p = two([[2., 3., 7.], [1., 0., 4.]], [1., 1., 10.], true, 32.)
            .with_offset(offset)
            .unwrap();
        let m = Extent::read(&p, &IDS).unwrap();
        let point = grid::find(&m, &p, &IDS, &|| false).unwrap();
        assert_eq!(point.x[2], 2.);
        assert!(!proof::prove(&m, &point, || false));
        let (best, lower) = solve(&p, &IDS, 1e-8, || false, || {}).unwrap();
        assert!(best.x[..3].iter().all(|v| (v - 1.4).abs() <= 1e-14));
        assert!(lower <= 16.8 + offset);
        assert_eq!(best.violation, 0.);
    }
}

#[test]
fn separate_axis_and_finish_origins_do_not_change_the_grid() {
    for slope in [1., 2.] {
        let base = two(
            [[1., -slope, 200.], [-slope, 1., 300.]],
            [2., 3., 5.],
            false,
            1024.,
        );

        for origin in [[0., 0., 0.], [-3., 9., 7.], [39., 7., -31.]] {
            let [x, y, t] = origin;
            let mut p = base.clone();
            let mut lo = p.row_bounds().lower().to_vec();
            let mut hi = p.row_bounds().upper().to_vec();

            for r in 0..p.num_rows() {
                let (cols, a) = p.constraints().row(r);

                for (&j, &v) in cols.iter().zip(a) {
                    if let Some(&delta) = origin.get(j as usize) {
                        lo[r] += v * delta;
                        hi[r] += v * delta;
                    }
                }
            }
            p.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
            p.set_var_bounds(
                Bounds::new(
                    vec![x, y, t, 0., 0.],
                    vec![x + 400., y + 500., f64::INFINITY, 1., 1.],
                )
                .unwrap(),
            )
            .unwrap();
            let m = Extent::read(&p, &IDS).unwrap();
            let point =
                grid::find(&m, &p, &IDS, &|| false).unwrap_or_else(|| panic!("{origin:?} {slope}"));
            assert_eq!(point.violation, 0.);
            assert_eq!(point.x[..3], [200. + x, y, 200. + t]);
            assert_eq!(point.objective, 1400. + 2. * x + 3. * y + 5. * t);
        }
    }
}

#[test]
fn a_grid_point_must_satisfy_even_the_inactive_inequalities() {
    // With M = 1 the inactive y >= 3 still enforces y >= 2.
    let p = two([[1., 0., 2.], [0., 1., 3.]], [1., 1., 10.], false, 1.);
    let m = Extent::read(&p, &IDS).unwrap();
    assert!(grid::find(&m, &p, &IDS, &|| false).is_none());
}

#[test]
fn column_storage_requires_as_many_equality_terms_as_switches() {
    let p = two([[1., 1., 2.], [0., 1., 3.]], [1., 1., 10.], false, 32.);
    assert!(Extent::columns(&p, &IDS).is_some());
    let rows = p.row_bounds();

    // Turn the second finish inequality into a second equation.
    // The first finish link is still available to identify the peak.
    let mut lo = rows.lower().to_vec();
    lo[2] = rows.upper()[2];
    let wrong = p
        .with_linear_rows(
            p.constraints().clone(),
            Bounds::new(lo, rows.upper().to_vec()).unwrap(),
        )
        .unwrap();
    assert!(Extent::columns(&wrong, &IDS).is_none());
}

#[test]
fn no_certificate_on_interruption_or_a_nonintegral_pick_total() {
    let p = two([[1., 1., 2.], [0., 1., 3.]], [1., 1., 10.], true, 32.);
    let seen = Cell::new(false);
    assert!(solve(&p, &IDS, 1e-8, || true, || panic!()).is_none());
    assert!(solve(&p, &IDS, 1e-8, || seen.get(), || seen.set(true)).is_none());
    assert!(seen.get());
    assert!(Extent::read(&p, &[3, 3]).is_none());

    let rows = p.row_bounds();
    let mut lo = rows.lower().to_vec();
    let mut hi = rows.upper().to_vec();
    lo[0] = lo[0].next_up();
    hi[0] = lo[0];
    let wrong = Problem::minimize(
        p.objective().to_vec(),
        p.constraints().clone(),
        Bounds::new(lo, hi).unwrap(),
        p.var_bounds().clone(),
    )
    .unwrap();
    assert!(Extent::read(&wrong, &IDS).is_none());
}

#[test]
fn a_tight_peak_covers_savings_only_up_to_its_own_price() {
    // Moving from (1,1) towards (0,2) saves three per unit of T.
    for w in [3_f64.next_down(), 3., 3_f64.next_up()] {
        let p = two([[1., 1., 2.], [1., 0., 4.]], [3., 0., w], false, 32.);
        let m = Extent::read(&p, &IDS).unwrap();
        let point = candidate(&p, vec![1., 1., 1., 1., 0.], &IDS, 0.).unwrap();
        assert_eq!(proof::prove(&m, &point, || false), w >= 3.);
    }
}

#[test]
fn every_returned_certificate_agrees_with_half_unit_enumeration() {
    // All nonzero two-row determinants have magnitude one or two.
    let faces = [
        [1., 1., 3.],
        [1., -1., 2.],
        [-1., 1., 1.],
        [0., 1., 3.],
        [1., 0., 2.],
        [-1., -1., -3.],
    ];

    let mut count = 0;

    for a in faces {
        for b in faces {
            for price in [[1., 4., 8.], [2., 1., 1.], [0., 0., 3.]] {
                let p = two([a, b], price, false, 32.);
                let Some((point, _)) = solve(&p, &IDS, 1e-8, || false, || {}) else {
                    continue;
                };

                count += 1;
                let mut cost = f64::INFINITY;

                for i in 0..=8 {
                    for j in 0..=10 {
                        let (x, y) = (f64::from(i) / 2., f64::from(j) / 2.);

                        if [a, b].iter().any(|[u, v, d]| u * x + v * y >= *d) {
                            cost = cost.min(price[0] * x + price[1] * y + price[2] * x.max(y));
                        }
                    }
                }
                assert_eq!(cost, point.objective, "{a:?} {b:?} {price:?}");
            }
        }
    }
    assert!(count >= 72, "{count} closed");
}

#[test]
fn jumps_follow_fractional_thresholds_and_skip_joint_repairs() {
    let p = two([[2., -3., 3.], [-1., 2., 5.]], [1., 1., 10.], true, 32.);
    let m = Extent::read(&p, &IDS).unwrap();
    let (x, lower) = raise::find(&m, &p, &IDS, || false).unwrap();
    assert_eq!(lower, m.upper(&x));
    assert_eq!(x.x[..3], [1.5, 0., 1.5]);
    assert!(proof::prove(&m, &x, || false));
    assert!(raise::find(&m, &p, &IDS, || true).is_none());
    let p = two([[2., 1., 3.], [-1., 2., 5.]], [1., 1., 10.], true, 32.);
    let m = Extent::read(&p, &IDS).unwrap();
    assert!(raise::find(&m, &p, &IDS, || false).is_none());
}

#[test]
fn a_rounded_lower_price_cannot_certify_the_more_expensive_choice() {
    // At T=1, delaying x costs one bit more than delaying y. Both
    // prices round down to 2. Try the expensive move first.
    let p = two(
        [[1., -1., 1.], [-1., 1., 1.]],
        [1_f64.next_up(), 1., 1.],
        false,
        32.,
    );
    let m = Extent::read(&p, &IDS).unwrap();
    let (point, lower) = raise::find(&m, &p, &IDS, || false).unwrap();
    assert_eq!(point.x[..3], [1., 0., 1.]);
    assert_eq!(lower, 2.);
    assert!(m.upper(&point) > lower);
    assert!(!proof::prove(&m, &point, || false));
}

#[test]
fn jumps_certify_each_least_point_against_direct_enumeration() {
    for d in 1..=4 {
        for e in 1..=5 {
            for w in [0., 1., 2., 11.] {
                let p = two(
                    [[1., -1., f64::from(d)], [-1., 1., f64::from(e)]],
                    [w, 3., 2.],
                    true,
                    32.,
                );
                let m = Extent::read(&p, &IDS).unwrap();
                let (point, lower) = raise::find(&m, &p, &IDS, || false).unwrap();
                let exact = (f64::from(d) * (w + 2.)).min(f64::from(e) * 5.);
                assert_eq!(point.violation, 0.);
                assert_eq!(point.objective, exact);
                assert_eq!(lower, exact);
                assert_eq!(m.upper(&point), lower);
            }
        }
    }
}

#[test]
fn propagate_past_a_cheap_cycle_to_the_least_feasible_order() {
    // x >= y+1 or y >= x+250, together with the reverse pair.
    // The cheap arms form a positive cycle. Raising one unit at a
    // time would run past the depth limit before trying the other arm.
    let mut rows = vec![(0, 0, -1.), (0, 2, 1.), (1, 1, -1.), (1, 2, 1.)];

    for j in 0..4 {
        let a = usize::from(j == 1 || j == 2);
        rows.extend([
            (2 + j / 2, 3 + j, 1.),
            (4 + j, a, 1.),
            (4 + j, 1 - a, -1.),
            (4 + j, 3 + j, -512.),
        ]);
    }

    let inf = f64::INFINITY;
    let p = Problem::minimize(
        vec![1., 2., 3., 0., 0., 0., 0.],
        Csr::from_triplets(8, 7, rows).unwrap(),
        Bounds::new(
            vec![0., 0., 1., 1., -511., -262., -511., -262.],
            vec![inf, inf, 1., 1., inf, inf, inf, inf],
        )
        .unwrap(),
        Bounds::new(vec![0.; 7], vec![inf, inf, inf, 1., 1., 1., 1.]).unwrap(),
    )
    .unwrap();

    let ids = [3, 4, 5, 6];
    let m = Extent::read(&p, &ids).unwrap();
    let (point, lower) = raise::find(&m, &p, &ids, || false).unwrap();
    assert_eq!(point.x[..3], [250., 0., 250.]);
    assert_eq!(point.violation, 0.);
    assert_eq!(point.objective, 1000.);
    assert_eq!(lower, 1000.);
    let mut visits = 0;
    let interrupted = raise::find(&m, &p, &ids, || {
        visits += 1;
        visits >= 2
    });
    assert!(interrupted.is_none());
    assert_eq!(visits, 2);
}

#[test]
fn an_alternative_can_require_several_inputs_at_once() {
    // x >= y + 2z + 1 or y >= 2x + z + 2. A separate pick forces z >= 1.
    let p = Problem::minimize(
        vec![1., 2., 3., 5., 0., 0., 0., 0.],
        Csr::from_triplets(
            9,
            8,
            [
                (0, 0, -1.),
                (0, 3, 1.),
                (1, 1, -1.),
                (1, 3, 1.),
                (2, 2, -1.),
                (2, 3, 1.),
                (3, 4, 1.),
                (3, 5, 1.),
                (4, 6, 1.),
                (4, 7, 1.),
                (5, 0, 1.),
                (5, 1, -1.),
                (5, 2, -2.),
                (5, 4, -32.),
                (6, 0, -2.),
                (6, 1, 1.),
                (6, 2, -1.),
                (6, 5, -32.),
                (7, 2, 1.),
                (7, 6, -32.),
                (8, 2, 1.),
                (8, 7, -32.),
            ],
        )
        .unwrap(),
        Bounds::new(
            vec![0., 0., 0., 1., 1., -31., -30., -31., -29.],
            vec![
                f64::INFINITY,
                f64::INFINITY,
                f64::INFINITY,
                1.,
                1.,
                f64::INFINITY,
                f64::INFINITY,
                f64::INFINITY,
                f64::INFINITY,
            ],
        )
        .unwrap(),
        Bounds::new(vec![0.; 8], vec![8., 8., 8., f64::INFINITY, 1., 1., 1., 1.]).unwrap(),
    )
    .unwrap();

    let ids = [4, 5, 6, 7];
    let m = Extent::read(&p, &ids).unwrap();
    assert!(grid::find(&m, &p, &ids, &|| false).is_none());
    let (point, _) = solve(&p, &ids, 1e-8, || false, || {}).unwrap();
    assert_eq!(point.x, [3., 0., 1., 3., 1., 0., 1., 0.]);
    assert_eq!(point.objective, 21.);
}
