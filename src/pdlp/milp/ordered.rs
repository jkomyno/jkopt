//! Small assignments with Miller–Tucker–Zemlin order constraints.
//! Unit rows give every job one predecessor and one successor. A strict
//! increase on each internal arc rules out every cycle except the one
//! through the dummy job. Thus every feasible selection visits all jobs
//! in a single sequence. Extra constraints are checked when lifting it.

mod transitions;

use super::{Incumbent, Problem, assignment::bits, candidate};

#[derive(Clone, Copy)]
struct Edge {
    cost: f64,
    column: usize,
}

// An upper row t[u] - t[v] + M x[k] <= b with M > b forces t[v] > t[u]
// when the switch is set. Read the coefficients in any column order.
fn increase(
    cols: &[u32],
    values: &[f64],
    rank: &[Option<usize>],
    b: f64,
) -> Option<(usize, [usize; 2])> {
    let mut from = None;
    let mut to = None;
    let mut switch = None;

    for (&j, &a) in cols.iter().zip(values) {
        let j = j as usize;

        match rank[j] {
            Some(u) if a == 1. => from = Some(u),
            Some(v) if a == -1. => to = Some(v),
            None if a > b => switch = Some(j),
            _ => return None,
        }
    }

    Some((switch?, [from?, to?]))
}

fn assignments(p: &Problem, ids: &[usize], jobs: &[usize]) -> Option<Vec<Vec<Edge>>> {
    let n = jobs.len();

    let mut rank = vec![None; p.num_vars()];

    for (i, &j) in jobs.iter().enumerate() {
        rank[j] = Some(i);
    }

    let rows = p.row_bounds();
    let mut units = Vec::new();

    let mut order = vec![None; p.num_vars()];

    for (i, &hi) in rows.upper().iter().enumerate() {
        let (cols, values) = p.constraints().row(i);

        if hi == 1.
            && rows.lower()[i] == 1.
            && values.iter().all(|&a| a == 1.)
            && cols.iter().all(|&j| rank[j as usize].is_none())
        {
            units.push(cols);
        } else if cols.len() == 3
            && let Some((j, pair)) = increase(cols, values, &rank, hi)
        {
            order[j] = Some(pair);
        }
    }

    let mut ends = vec![[n; 2]; p.num_vars()];

    let mut seen = vec![[false; 2]; n];
    let mut dummy = Vec::new();

    for row in units {
        let mut known = row.iter().filter_map(|&j| order[j as usize]);
        let Some(first) = known.next() else {
            dummy.push(row);
            continue;
        };

        // Label an equation by the endpoint its ordered arcs share.
        let side = (0..2).find(|&s| known.clone().all(|pair| pair[s] == first[s]))?;
        let i = first[side];

        if std::mem::replace(&mut seen[i][side], true) {
            return None;
        }

        for &j in row {
            if std::mem::replace(&mut ends[j as usize][side], i) != n {
                return None;
            }
        }
    }

    if seen.iter().any(|pair| *pair != [true; 2]) {
        return None;
    }

    // On each side the as yet unassigned switches must form exactly
    // one unit row, completing both partitions at the dummy job.
    for side in 0..2 {
        let count = ids.iter().filter(|&&j| ends[j][side] == n).count();

        if !dummy
            .iter()
            .any(|row| row.len() == count && row.iter().all(|&j| ends[j as usize][side] == n))
        {
            return None;
        }
    }

    let empty = Edge {
        cost: f64::INFINITY,
        column: 0,
    };

    let mut arcs = vec![vec![empty; n + 1]; n + 1];

    for &j in ids {
        let [u, v] = ends[j];

        if u != n && v != n && order[j] != Some([u, v]) {
            return None;
        }

        let cost = p.sense().sign() * p.objective()[j];

        if cost < arcs[u][v].cost {
            arcs[u][v] = Edge { cost, column: j };
        }
    }

    Some(arcs)
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars().checked_sub(ids.len())?;

    if n <= 1 {
        return transitions::solve(p, ids, stop);
    }

    // At most 16 * 2^16 entries (8 MiB).
    if !(3..=16).contains(&n)
        || ids.len() < n + 1
        || ids.len() > 1024
        || p.num_rows() > 4096
        || p.constraints().nnz() > 50_000
        || stop()
    {
        return None;
    }

    // A unit charge on an assignment equation can be fractional.
    // Each path adds at most 17 prices and the offset. Bounding them
    // in common binary ticks keeps every partial sum exact in f64.
    let limit = super::units::price_tick(p)? * (1_u64 << 48) as f64;

    if p.offset().abs() > limit || p.objective().iter().any(|c| c.abs() > limit) {
        return None;
    }

    let vars = p.var_bounds();

    let binary = super::binary_mask(vars, ids)?;

    let jobs: Vec<_> = (0..p.num_vars()).filter(|&j| !binary[j]).collect();

    if jobs.iter().any(|&j| p.objective()[j] != 0.) {
        return None;
    }

    let arcs = assignments(p, ids, &jobs)?;

    if stop() {
        return None;
    }

    // Cheapest prefix visiting exactly mask before v. Recompute the
    // minimizing predecessor on the way back to avoid a second table.
    let prefix = |dp: &[f64], mask: usize, v: usize| {
        if mask == 0 {
            return (arcs[n][v].cost, n);
        }

        let mut best = (f64::INFINITY, n);

        for u in bits(mask) {
            let cost = dp[mask * n + u] + arcs[u][v].cost;

            if cost < best.0 {
                best = (cost, u);
            }
        }
        best
    };

    let full = (1 << n) - 1;
    let mut dp = vec![f64::INFINITY; (full + 1) * n];

    for mask in 1..=full {
        if mask.is_multiple_of(256) && stop() {
            return None;
        }
        for v in bits(mask) {
            dp[mask * n + v] = prefix(&dp, mask ^ (1 << v), v).0;
        }
    }

    let (price, mut u) = prefix(&dp, full, n);

    if !price.is_finite() || stop() {
        return None;
    }

    let mut x = vec![0.; p.num_vars()];
    let (mut mask, mut v) = (full, n);

    loop {
        x[arcs[u][v].column] = 1.;

        if u == n {
            break;
        }
        x[jobs[u]] = f64::from(mask.count_ones());
        mask ^= 1 << u;
        v = u;
        u = prefix(&dp, mask, v).1;
    }

    let optimum = p.offset() + p.sense().sign() * price;

    candidate(p, x, ids, 0.).filter(|point| point.objective == optimum)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpMethod, MilpStatus, Settings, solve_milp};

    // A permutation of n jobs with a dummy start/end at n. The order
    // columns follow the switches, so they also test coefficient lookup.
    fn example(n: usize, seed: usize, maximize: bool) -> (Problem, Vec<usize>, f64) {
        let mut triplets = Vec::new();
        let mut costs = Vec::new();

        let mut prices = vec![vec![0.; n + 1]; n + 1];
        let mut rows = 2 * (n + 1);
        let switches = n * (n + 1);

        for (u, row) in prices.iter_mut().enumerate() {
            for (v, price) in row.iter_mut().enumerate() {
                if u == v {
                    continue;
                }

                let k = costs.len();
                *price = ((seed * (k + 3) + 37 * u * v + k * k) % 97) as f64 - 49.;
                costs.push(*price);
                triplets.extend([(u, k, 1.), (n + 1 + v, k, 1.)]);

                if u < n && v < n {
                    triplets.extend([
                        (rows, switches + u, 1.),
                        (rows, switches + v, -1.),
                        (rows, k, n as f64),
                    ]);
                    rows += 1;
                }
            }
        }

        let mut lo = vec![f64::NEG_INFINITY; rows];

        let mut hi = vec![(n - 1) as f64; rows];
        lo[..2 * (n + 1)].fill(1.);
        hi[..2 * (n + 1)].fill(1.);
        let mut upper = vec![1.; switches];
        upper.resize(switches + n, n as f64);
        costs.resize(switches + n, 0.);

        let make = if maximize {
            Problem::maximize
        } else {
            Problem::minimize
        };

        let p = make(
            costs,
            Csr::from_triplets(rows, switches + n, triplets).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; switches + n], upper).unwrap(),
        )
        .unwrap()
        .with_offset(-17.)
        .unwrap();

        // Enumerate all permutations independently of the subset recurrence.
        fn visit(c: &[Vec<f64>], rest: &mut [usize], prev: usize, sign: f64) -> f64 {
            if rest.is_empty() {
                return sign * c[prev][c.len() - 1];
            }

            let mut best = f64::INFINITY;

            for k in 0..rest.len() {
                rest.swap(0, k);
                let next = rest[0];
                best = best.min(sign * c[prev][next] + visit(c, &mut rest[1..], next, sign));
                rest.swap(0, k);
            }

            best
        }

        let sign = p.sense().sign();
        let best = visit(&prices, &mut (0..n).collect::<Vec<_>>(), n, sign);
        (p, (0..switches).rev().collect(), sign * best - 17.)
    }

    #[test]
    fn assignment_orders_match_every_permutation_with_signed_costs() {
        for n in 3..=7 {
            for seed in 1..=4 {
                let (p, ids, expected) = example(n, seed, seed % 2 == 0);
                let r = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
                assert_eq!(r.status, MilpStatus::Optimal, "size {n}, seed {seed}");
                assert_eq!(r.method, MilpMethod::Presolve);
                assert_eq!(r.nodes, 0);
                assert_eq!(r.best_bound, Some(expected));
                assert_eq!(r.incumbent.unwrap().objective, expected);
            }
        }
    }

    #[test]
    fn exact_prices_on_assignment_rows_preserve_every_tour() {
        for n in 3..=7 {
            for maximize in [false, true] {
                let (mut p, ids, expected) = example(n, n, maximize);
                let mut cost: Vec<_> = p.objective().iter().map(|&v| v / 4.).collect();
                let mut offset = p.offset() / 4.;

                for i in 0..2 * (n + 1) {
                    let charge = (i as f64 - n as f64) / 8.;

                    for &j in p.constraints().row(i).0 {
                        cost[j as usize] += charge;
                    }

                    offset -= charge;
                }
                p.set_objective(cost).unwrap();
                p.set_offset(offset).unwrap();
                let point = solve(&p, &ids, || false).unwrap();
                assert_eq!(point.objective, expected / 4.);
                assert_eq!(point.violation, 0.);
            }
        }
    }

    #[test]
    fn missing_order_or_degree_and_invalid_lifts_do_not_prove_a_cost() {
        let (p, ids, _) = example(5, 1, false);
        assert!(solve(&p, &ids, || false).is_some());
        assert!(solve(&p, &ids, || true).is_none());

        for i in [0, 5, 11, 12] {
            let mut bad = p.clone();
            let rows = p.row_bounds();
            let mut hi = rows.upper().to_vec();
            hi[i] += 1.;
            bad.set_row_bounds(Bounds::new(rows.lower().to_vec(), hi).unwrap())
                .unwrap();
            assert!(solve(&bad, &ids, || false).is_none());
        }

        let mut bad = p.clone();
        let mut hi = p.var_bounds().upper().to_vec();
        hi[ids.len()..].fill(1.);
        bad.set_var_bounds(Bounds::new(vec![0.; p.num_vars()], hi).unwrap())
            .unwrap();
        assert!(solve(&bad, &ids, || false).is_none());

        let mut cost = p.objective().to_vec();
        bad = p.clone();

        for change in [f64::from_bits(1), f64::EPSILON, (1_u64 << 48) as f64 + 1.] {
            cost[0] = change;
            bad.set_objective(cost.clone()).unwrap();
            assert!(solve(&bad, &ids, || false).is_none());
        }

        cost[0] = 0.;
        cost[ids.len()] = -1.;
        bad = p;
        bad.set_objective(cost).unwrap();
        assert!(solve(&bad, &ids, || false).is_none());
    }
}
