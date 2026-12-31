use super::*;
use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

fn fee(u: usize, v: usize, t: usize, seed: usize) -> i64 {
    ((u * 73 + v * 97 + (seed + v + 3) * (t + 1) * (u + 1)) % 53) as i64 - 28
}

// Enumerate sequences and waiting times without consulting the row model.
fn enumerate(n: usize, horizon: usize, seed: usize, u: usize, left: usize, time: usize) -> i64 {
    let sign = if seed % 2 == 1 { -1 } else { 1 };
    let mut best = i64::MAX;

    for t in time..horizon - left.count_ones() as usize {
        if left == 0 {
            let extra = if seed >= 2 { (2 * t + 3) as i64 } else { 0 };
            best = best.min(sign * (fee(u, 0, t, seed) + extra));
        } else {
            for v in 1..n {
                if left & (1 << v) != 0 {
                    let suffix = enumerate(n, horizon, seed, v, left ^ (1 << v), t + 1);
                    best = best.min(sign * fee(u, v, t, seed) + suffix);
                }
            }
        }
    }
    best
}

fn schedule(n: usize, horizon: usize, seed: usize) -> (Problem, Vec<usize>) {
    let mut cost = Vec::new();
    let mut triplets = Vec::new();

    let mut lo = vec![1.; 2 * n];
    let mut hi = lo.clone();
    let mut links = Vec::new();

    for u in 0..n {
        for v in 0..n {
            if u == v {
                continue;
            }
            for t in usize::from(u != 0)..horizon - usize::from(v != 0) {
                let j = cost.len();
                cost.push(fee(u, v, t, seed) as f64);
                triplets.extend([(u, j, 1.), (n + v, j, 1.)]);
                links.push((u, v, t));
            }
        }
    }
    for i in 1..n {
        for t in 0..horizon - 1 {
            let sign = if (i + t) % 2 == 1 { -1. } else { 1. };
            let row = lo.len();

            for (j, &(u, v, time)) in links.iter().enumerate() {
                if v == i && time == t {
                    triplets.push((row, j, sign));
                } else if u == i && time > t {
                    triplets.push((row, j, -sign));
                }
            }

            lo.push(if sign > 0. { f64::NEG_INFINITY } else { 0. });
            hi.push(if sign > 0. { 0. } else { f64::INFINITY });
        }
    }

    let ids = (0..cost.len()).collect();

    let mut upper = vec![1.; cost.len()];

    if seed >= 2 {
        let row = lo.len();

        for (j, &(_, v, t)) in links.iter().enumerate() {
            if v == 0 {
                triplets.push((row, j, (2 * t) as f64));
            }
        }
        triplets.push((row, cost.len(), -1.));
        cost.push(1.);
        upper.push(f64::INFINITY);
        lo.push(-3.);
        hi.push(-3.);
    }

    let a = Csr::from_triplets(lo.len(), cost.len(), triplets).unwrap();
    let rows = Bounds::new(lo, hi).unwrap();
    let vars = Bounds::new(vec![0.; cost.len()], upper).unwrap();
    let p = if seed % 2 == 1 {
        Problem::maximize(cost, a, rows, vars)
    } else {
        Problem::minimize(cost, a, rows, vars)
    };
    (p.unwrap().with_offset(-17.).unwrap(), ids)
}

#[test]
fn signed_link_prices_match_all_orders_and_waits() {
    for n in 4..=7 {
        for seed in 0..4 {
            let horizon = n + seed % 3;
            let (p, ids) = schedule(n, horizon, seed);
            let best = enumerate(n, horizon, seed, 0, (1 << n) - 2, 0);
            let price = p.offset() + p.sense().sign() * best as f64;
            let r = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
            assert_eq!(r.status, MilpStatus::Optimal, "size {n}, seed {seed}");
            assert_eq!(r.nodes, 0);
            assert_eq!(r.best_bound, Some(price));
            assert_eq!(r.incumbent.unwrap().objective, price);
        }
    }
}

#[test]
fn a_cycle_away_from_the_depot_or_an_invalid_lift_rejects_the_bound() {
    let (p, ids) = schedule(6, 8, 2);
    assert!(solve(&p, &ids, || false).is_some());
    assert!(solve(&p, &ids, || true).is_none());
    let mut bad = p.clone();
    let mut hi = p.var_bounds().upper().to_vec();
    hi[ids.len()] = 1.;
    bad.set_var_bounds(Bounds::new(vec![0.; p.num_vars()], hi).unwrap())
        .unwrap();
    assert!(solve(&bad, &ids, || false).is_none());

    let mut bad = p;
    let mut lo = bad.row_bounds().lower().to_vec();
    let mut hi = bad.row_bounds().upper().to_vec();
    let end = bad.num_rows() - 1;
    lo[12..end].fill(f64::NEG_INFINITY);
    hi[12..end].fill(f64::INFINITY);
    bad.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
    assert!(solve(&bad, &ids, || false).is_none());
}

#[test]
fn fractional_link_and_clock_costs_match_enumeration() {
    for n in 4..=6 {
        for seed in 0..4 {
            let horizon = n + seed % 3;
            let (mut p, ids) = schedule(n, horizon, seed);
            let best = enumerate(n, horizon, seed, 0, (1 << n) - 2, 0);
            let price = (p.offset() + p.sense().sign() * best as f64) / 8.;
            let mut c: Vec<_> = p.objective().iter().map(|&v| v / 8.).collect();
            let mut offset = p.offset() / 8.;

            for (i, q) in [(0, 0.5), (p.num_rows() - 1, -0.25)] {
                if p.row_bounds().lower()[i] != p.row_bounds().upper()[i] {
                    continue;
                }
                let (js, a) = p.constraints().row(i);

                for (&j, &v) in js.iter().zip(a) {
                    c[j as usize] += q * v;
                }

                offset -= q * p.row_bounds().lower()[i];
            }
            p.set_objective(c).unwrap();
            let p = p.with_offset(offset).unwrap();
            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, price);
        }
    }
}

#[test]
fn unsupported_price_grids_decline_without_rounding() {
    let (mut p, ids) = schedule(4, 5, 3);

    for v in [
        f64::from_bits(1),
        1_f64.next_up(),
        1. / (1 << 24) as f64,
        1e100,
    ] {
        let mut c = p.objective().to_vec();
        c[0] = v;
        p.set_objective(c).unwrap();
        assert!(solve(&p, &ids, || false).is_none());
    }
}
