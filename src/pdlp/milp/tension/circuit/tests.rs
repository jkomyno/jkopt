use super::*;
use crate::{Bounds, Csr};

fn model(seed: usize, alter: i32) -> (Problem, f64) {
    let period = 3 + (seed % 5) as i32;
    let mut draw = crate::pdlp::milp::random_index(84829 + seed as u64);
    let mut chords = [(0, 2), (1, 3), (0, 3), (1, 2)];
    chords.rotate_left(seed % 4);
    let tree = [0, 1, 2].map(|i| if seed >> i & 1 == 0 { 1 } else { -1 });

    let mut hi = vec![f64::from(period - 1); 7];
    hi.extend(vec![4.; 4]);
    let mut lo = vec![0.; 7];
    lo.extend(vec![-4.; 4]);
    let mut prices = vec![0.; 11];

    for v in &mut prices[..3] {
        *v = 1. + draw(5) as f64;
    }

    let mut rhs = Vec::new();
    let mut entries = Vec::new();

    for (i, &(l, r)) in chords.iter().enumerate() {
        let sign = if draw(2) == 0 { 1. } else { -1. };

        for (j, &v) in tree.iter().enumerate().take(r).skip(l) {
            entries.push((i, j, sign * f64::from(v)));
        }

        let count = if i % 2 == 0 { period + alter } else { -period };
        entries.push((i, i + 3, sign));
        entries.push((i, i + 7, f64::from(count)));

        let b = draw(period as usize) as i32;
        rhs.push(sign * f64::from(b));
        hi[i + 3] = draw(period as usize) as f64;
    }

    let mut best = f64::INFINITY;

    for v in 0..period.pow(3) {
        let x = [v % period, (v / period) % period, v / period / period];

        if chords.iter().enumerate().all(|(i, &(l, r))| {
            let d = (l..r).map(|j| tree[j] * x[j]).sum::<i32>();
            let s = (rhs[i].abs() as i32 - d).rem_euclid(period);
            f64::from(s) <= hi[i + 3]
        }) {
            best = best.min((0..3).map(|j| prices[j] * f64::from(x[j])).sum());
        }
    }

    let p = Problem::minimize(
        prices,
        Csr::from_triplets(4, 11, entries).unwrap(),
        Bounds::equal_to(rhs).unwrap(),
        Bounds::new(lo, hi).unwrap(),
    )
    .unwrap();
    (p, best)
}

#[test]
fn free_links_remain_disjunctive_after_fixing_priced_tree_windings() {
    let ids = [7, 8, 9, 10];

    for seed in 0..128 {
        let (p, best) = model(seed, 0);
        let graph = Graph::read(&p, &ids, &|| false).unwrap();
        let solution = graph
            .polish(&[0; LIMIT], &|| false)
            .and_then(|x| graph.point(&p, &ids, &x, 0.));
        assert_eq!(
            solution.map(|q| q.objective).unwrap_or(f64::INFINITY),
            best,
            "seed {seed}"
        );
    }
}

#[test]
fn independent_event_groups_share_an_origin_and_ignore_unused_durations() {
    let mut checked = 0;

    for seed in 0..96 {
        let (p, cost) = model(seed, 0);

        if !cost.is_finite() {
            continue;
        }

        let mut entries = Vec::new();

        for i in 0..4 {
            let (cols, values) = p.constraints().row(i);

            for (&j, &v) in cols.iter().zip(values) {
                entries.push((i, j as usize, v));
                entries.push((i + 4, j as usize + 11, v));
            }
        }
        let mut prices = p.objective().repeat(2);
        let mut lo = p.var_bounds().lower().repeat(2);
        let mut hi = p.var_bounds().upper().repeat(2);

        prices.push(2.);
        lo.push(0.);
        hi.push(1.);
        let q = Problem::minimize(
            prices,
            Csr::from_triplets(8, 23, entries).unwrap(),
            Bounds::equal_to(p.row_bounds().lower().repeat(2)).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap();

        let ids = [7, 8, 9, 10, 18, 19, 20, 21];
        let graph = Graph::read(&q, &ids, &|| false).unwrap();
        let time = graph.polish(&[0; LIMIT], &|| false).unwrap();
        let point = graph.point(&q, &ids, &time, 0.).unwrap();
        assert_eq!(point.x[22], 0.);
        assert_eq!(point.objective, 2. * cost);
        checked += 1;
    }
    assert!(checked > 40);
}

#[test]
fn reject_inconsistent_periods_and_cancellation() {
    let (p, _) = model(2, 1);
    let ids = [7, 8, 9, 10];
    assert!(Graph::read(&p, &ids, &|| false).is_none());
    let (p, _) = model(3, 0);
    assert!(Graph::read(&p, &ids, &|| true).is_none());
}

#[test]
fn a_signed_grid_candidate_passes_the_original_equations() {
    let ids = [7, 8, 9, 10];
    let (p, best) = (0..128)
        .map(|i| model(i, 0))
        .find(|(_, b)| b.is_finite() && *b > 0.)
        .unwrap();
    let graph = Graph::read(&p, &ids, &|| false).unwrap();
    let point = trial(&graph, &p, &ids, 0., || false).unwrap();
    assert_eq!(point.violation, 0.);
    assert_eq!(point.objective, best);
}

#[test]
fn interleaved_inequalities_are_checked_on_the_lifted_point() {
    let ids = [7, 8, 9, 10];
    let (p, best) = (0..128)
        .map(|i| model(i, 0))
        .find(|(_, b)| b.is_finite() && *b > 0.)
        .unwrap();

    let mut entries = vec![(1, 0, 1.)];

    for i in 0..p.num_rows() {
        let (cols, values) = p.constraints().row(i);

        for (&j, &v) in cols.iter().zip(values) {
            entries.push((i + usize::from(i > 0), j as usize, v));
        }
    }

    for rhs in [p.var_bounds().upper()[0], -1.] {
        let mut lo = p.row_bounds().lower().to_vec();
        let mut hi = lo.clone();
        lo.insert(1, f64::NEG_INFINITY);
        hi.insert(1, rhs);
        let q = Problem::minimize(
            p.objective().to_vec(),
            Csr::from_triplets(5, 11, entries.clone()).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            p.var_bounds().clone(),
        )
        .unwrap();
        let graph = Graph::read(&q, &ids, &|| false).unwrap();
        let seed = graph.polish(&[0; LIMIT], &|| false).unwrap();
        let point = graph.point(&q, &ids, &seed, 0.);
        assert_eq!(point.map(|v| v.objective), (rhs >= 0.).then_some(best));
    }
}
