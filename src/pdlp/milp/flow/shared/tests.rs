use super::*;
use crate::{Bounds, Csr};

fn instance(terminal: bool, mixed: bool) -> (Problem, Vec<usize>) {
    // Each product has a gate and a balance in both periods. The final
    // period is one unit short of making all four units of product A
    // and one unit of product B with both setup times.
    let mut cost = vec![5., 4., 5., 4., 0., 0., 0., 0., 1., 5.];
    let mut upper = vec![1., 1., 1., 1., 10., 10., 10., 10., 3., 3.];
    let mut rows = vec![
        vec![(0, -4.), (4, 1.)],
        vec![(1, -1.), (5, 1.)],
        vec![(2, -4.), (6, 1.)],
        vec![(3, -1.), (7, 1.)],
        vec![(4, 1.), (8, -1.)],
        vec![(5, 1.), (9, -1.)],
        vec![(6, 1.), (8, 1.)],
        vec![(7, 1.), (9, 1.)],
        vec![(0, 1.), (1, 1.), (4, 1.), (5, 1.)],
        vec![(2, 1.), (3, 1.), (6, 1.), (7, 1.)],
    ];
    if terminal {
        for j in 0..2 {
            rows[6 + j].push((10 + j, -1.));
            upper.push(f64::INFINITY);
            cost.push(0.);
        }
    }
    let mut hi = vec![0., 0., 0., 0., 0., 1., 4., 1., 4., 6.];
    let mut lo = hi.clone();
    let mut entries = Vec::new();
    for (i, row) in rows.iter().enumerate() {
        if !(4..8).contains(&i) {
            lo[i] = f64::NEG_INFINITY;
        }
        let k = if mixed && i % 3 != 0 { -3. } else { 1. };
        if k < 0. {
            std::mem::swap(&mut lo[i], &mut hi[i]);
        }
        lo[i] *= k;
        hi[i] *= k;
        for &(j, x) in row {
            entries.push((i, j, x * k));
        }
    }
    let n = cost.len();
    let p = Problem::minimize(
        cost,
        Csr::from_triplets(10, n, entries).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(vec![0.; n], upper).unwrap(),
    )
    .unwrap();
    (p, vec![2, 1, 3, 0])
}

#[test]
fn shared_capacity_can_force_a_split_order() {
    for terminal in [false, true] {
        for mixed in [false, true] {
            let (p, ids) = instance(terminal, mixed);
            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(point.objective, 19.);
            assert_eq!(point.violation, 0.);
            assert_eq!(&point.x[4..10], &[1., 1., 3., 1., 1., 0.]);
            assert!(solve(&p, &ids, || true).is_none());
        }
    }
}

#[test]
fn a_setup_must_use_the_same_resource_as_its_production() {
    let (p, ids) = instance(false, false);
    let mut triples = Vec::new();
    for i in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(i);
        for (&j, &v) in cols.iter().zip(a) {
            let j = match (i, j) {
                (8, 0) => 2,
                (9, 2) => 0,
                _ => j,
            };
            triples.push((i, j as usize, v));
        }
    }
    let other = Problem::minimize(
        p.objective().to_vec(),
        Csr::from_triplets(p.num_rows(), p.num_vars(), triples).unwrap(),
        p.row_bounds().clone(),
        p.var_bounds().clone(),
    )
    .unwrap();
    assert!(Model::read(&other, &ids, &|| false).is_none());
}

#[test]
fn a_large_cartesian_product_exits_before_reserving_the_table() {
    let (p, ids) = instance(false, false);
    let mut model = Model::read(&p, &ids, &|| false).unwrap();
    for lot in &mut model.lots {
        lot.stage.data[5] = LIMIT;
    }
    assert!(stock::solve(&model, &mut [], &|| false).is_none());
}

#[test]
fn required_setups_bound_other_products_even_with_unlimited_storage() {
    let (p, ids) = instance(true, true);
    let mut model = Model::read(&p, &ids, &|| false).unwrap();
    for lot in &mut model.lots {
        lot.stage.data[5] = LIMIT;
    }
    model.tighten().unwrap();
    // B needs one unit and its own setup in both periods. Only
    // one unit of A can be carried into period two.
    assert_eq!(model.at(0, 0).stage.data[5], 1);
    assert_eq!(model.at(1, 0).stage.data[5], 0);
    assert_eq!(model.at(0, 1).stage.data[5], 0);
    assert_eq!(model.at(1, 1).stage.data[5], 0);
    let mut x = vec![0.; p.num_vars()];
    assert_eq!(stock::solve(&model, &mut x, &|| false), Some(19));
    model.capacity[0] = 1;
    assert!(model.tighten().is_none());
}
