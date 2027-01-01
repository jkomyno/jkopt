//! Parallel vehicle routes with order variables.
//!
//! The loads module can certify small fleets before branching. The
//! more general incumbent search below ranks paths by how many stop
//! pairs they connect, then lets an LP assign loads. Its ranking and
//! path restrictions never contribute to the global bound.

pub(super) mod loads;

use super::{Bounds, Incumbent, Problem, candidate, reduce};

struct Route {
    arcs: Vec<usize>,
    pairs: u64,
}

struct Network {
    next: Vec<Vec<(usize, usize)>>,
    limits: Vec<(Vec<(usize, f64)>, f64)>,
}

impl Network {
    fn paths(&self, stops: &mut Vec<usize>, arcs: &mut Vec<usize>, out: &mut Vec<Route>) {
        let i = *stops.last().unwrap();

        for &(j, id) in &self.next[i] {
            if stops.contains(&j) {
                continue;
            }

            arcs.push(id);

            if j == self.next.len() {
                if self.limits.iter().all(|(terms, limit)| {
                    terms
                        .iter()
                        .filter(|(k, _)| arcs.contains(k))
                        .map(|(_, w)| w)
                        .sum::<f64>()
                        <= *limit
                }) {
                    let mut pairs = 0;

                    for (k, &a) in stops.iter().enumerate() {
                        for &b in &stops[k + 1..] {
                            pairs |= 1 << (8 * a + b);
                        }
                    }
                    out.push(Route {
                        arcs: arcs.clone(),
                        pairs,
                    });
                }
            } else {
                stops.push(j);
                self.paths(stops, arcs, out);
                stops.pop();
            }

            arcs.pop();
        }
    }
}

fn routes(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Vec<Vec<Route>>> {
    if !(16..=192).contains(&ids.len())
        || p.num_vars() > 4096
        || p.num_vars() < 2 * ids.len()
        || p.num_rows() > 8192
        || p.constraints().nnz() > 100_000
        || stop()
    {
        return None;
    }
    let binary = super::binary_mask(p.var_bounds(), ids)?;
    // A selected arc raises the order by at least one.
    let rows = p.row_bounds();

    // Without three distinct departure constraints this heuristic
    // cannot form a fleet. Check them before allocating per-arc
    // storage or collecting the positive terms of packing rows.
    let mut departures = (0..p.num_rows()).filter_map(|i| {
        if rows.upper()[i] != 1. || rows.lower()[i] != 1. {
            return None;
        }
        let (cols, v) = p.constraints().row(i);
        ((3..=6).contains(&cols.len())
            && cols.iter().all(|&j| binary[j as usize])
            && v.iter().all(|&a| a == 1.))
        .then_some(cols)
    });
    let starts = [departures.next()?, departures.next()?, departures.next()?];

    if departures.next().is_some() {
        return None;
    }

    let mut edges = vec![None; p.num_vars()];
    let mut limits = Vec::new();

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);
        let hi = rows.upper()[i];
        let lo = rows.lower()[i];

        let edge = match (cols, v) {
            ([j, k], [-1., m]) if *m == hi + 1. => Some((None, *j, *k)),
            ([i, j, k], [a, b, m]) if *m == hi + 1. && a.abs() == 1. && *a == -*b => {
                Some(if *a > 0. {
                    (Some(*i), *j, *k)
                } else {
                    (Some(*j), *i, *k)
                })
            }
            _ => None,
        };

        if let Some((from, to, k)) = edge
            && hi >= 2.
            && binary[k as usize]
            && !binary[to as usize]
        {
            edges[k as usize] = Some((from, to));
        }
        // Prefer routes that respect packing limits without overtime.
        let sign = if hi.is_finite() && hi > 0. {
            1.
        } else if lo.is_finite() && lo < 0. {
            -1.
        } else {
            continue;
        };

        let terms: Vec<_> = cols
            .iter()
            .zip(v)
            .filter_map(|(&k, &a)| {
                (binary[k as usize] && sign * a > 0.).then_some((k as usize, sign * a))
            })
            .collect();

        if terms.len() > 1 {
            limits.push((terms, if sign > 0. { hi } else { -lo }));
        }
    }

    let mut paths = Vec::with_capacity(starts.len());

    for group in starts {
        if stop() {
            return None;
        }

        let nodes: Vec<_> = group
            .iter()
            .map(|&j| edges[j as usize].map(|(_, to)| to))
            .collect::<Option<_>>()?;
        let n = nodes.len();
        let mut network = Network {
            next: vec![Vec::new(); n],
            limits: Vec::new(),
        };

        for &id in ids {
            if let Some((Some(from), to)) = edges[id]
                && let Some(i) = nodes.iter().position(|&k| k == from)
            {
                let j = nodes.iter().position(|&k| k == to).unwrap_or(n);

                if network.next[i].iter().any(|&(t, _)| t == j) {
                    return None;
                }
                network.next[i].push((j, id));
            }
        }

        for (terms, limit) in &limits {
            if terms
                .iter()
                .any(|&(k, _)| network.next.iter().flatten().any(|&(_, id)| id == k))
            {
                network.limits.push((terms.clone(), *limit));
            }
        }

        if network.limits.len() > 32 {
            return None;
        }

        let mut pool = Vec::new();

        for (i, &j) in group.iter().enumerate() {
            network.paths(&mut vec![i], &mut vec![j as usize], &mut pool);
        }

        let max = pool.iter().map(|r| r.arcs.len()).max()?;
        pool.retain(|r| r.arcs.len() == max);
        pool.truncate(128);
        paths.push(pool);
    }

    Some(paths)
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
    mut solve: impl FnMut(&Problem) -> Option<super::super::Solution>,
) -> Option<Incumbent> {
    let pools = routes(p, ids, &stop)?;
    let [a, b, c] = pools.as_slice() else {
        return None;
    };

    // Equivalent fleets can share the same ordered pools. Sample
    // triples without repeating a path or permuting the vehicles.
    let mut best = 0;
    let mut trials = Vec::new();

    for (i, x) in a.iter().enumerate() {
        if stop() {
            return None;
        }

        for (j, y) in b.iter().enumerate().skip(i + 1) {
            for z in c.iter().skip(j + 1) {
                let score = (x.pairs | y.pairs | z.pairs).count_ones();

                if score > best {
                    best = score;
                    trials.clear();
                }
                if score == best && trials.len() < 16 {
                    trials.push([x, y, z]);
                }
            }
        }
    }

    let mut lp = p.clone();

    for trial in trials {
        if stop() {
            break;
        }

        let mut lo = p.var_bounds().lower().to_vec();
        let mut hi = p.var_bounds().upper().to_vec();

        for &k in ids {
            let on = p.objective()[k] != 0. || trial.iter().any(|r| r.arcs.contains(&k));
            lo[k] = f64::from(on);
            hi[k] = lo[k];
        }

        lp.set_var_bounds(Bounds::new(lo, hi).ok()?).ok()?;
        let Some(small) = reduce::compress(&lp, ids, &stop) else {
            continue;
        };
        let solution = solve(&small.problem)?;

        if let Some(point) = candidate(p, small.expand(p, solution.x), ids, 1e-8) {
            return Some(point);
        }
    }
    None
}

// A separate proof independent of the path heuristic. With nonnegative
// costs and columns, exclude each relaxation allowing at most a single
// priced binary. An interrupted or unverifiable LP gives no bound.
pub(super) fn two_vehicles(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
    mut solve: impl FnMut(&Problem) -> Option<super::super::Solution>,
) -> Option<f64> {
    let sign = p.sense().sign();

    if p.offset() != 0.
        || p.objective().iter().any(|&v| sign * v < 0.)
        || p.var_bounds().lower().iter().any(|&x| x < 0.)
    {
        return None;
    }

    let switches: Vec<_> = ids
        .iter()
        .copied()
        .filter(|&j| p.objective()[j] != 0.)
        .collect();

    if !(2..=6).contains(&switches.len()) {
        return None;
    }
    for &open in &switches {
        if stop() {
            return None;
        }

        let mut lp = p.clone();
        let mut hi = p.var_bounds().upper().to_vec();

        for &j in &switches {
            if j != open {
                hi[j] = 0.;
            }
        }
        lp.set_var_bounds(Bounds::new(p.var_bounds().lower().to_vec(), hi).ok()?)
            .ok()?;

        if let super::presolve::Reduction::Tightened(vars) =
            super::presolve::propagate(&lp, None, &stop)
        {
            lp.set_var_bounds(vars).ok()?;
        }
        let small = reduce::compress(&lp, ids, &stop)?;
        let lp = &small.problem;
        let answer = solve(lp)?;
        let cert = answer.certificate?;

        if cert.status() != super::super::Status::Infeasible || !cert.verify(lp) {
            return None;
        }
    }

    let cheapest = switches
        .iter()
        .map(|&j| sign * p.objective()[j])
        .reduce(f64::min)?;

    let bound = 2. * cheapest;
    bound.is_finite().then_some(bound)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_a_full_fleet_of_departures_produces_pools() {
        let ids: Vec<_> = (18..36).collect();

        for groups in [2, 3, 4] {
            let mut rows = Vec::new();

            for i in 0..9 {
                let arc = 18 + i;
                rows.extend([
                    (i, i, -1.),
                    (i, arc, 4.),
                    (9 + i, i, 1.),
                    (9 + i, 9 + i, -1.),
                    (9 + i, arc + 9, 4.),
                ]);
            }

            for group in 0..groups {
                rows.extend((0..3).map(|k| (18 + group, 18 + 3 * (group % 3) + k, 1.)));
            }
            let mut lo = vec![f64::NEG_INFINITY; 18 + groups];

            let mut hi = vec![3.; 18 + groups];
            lo[18..].fill(1.);
            hi[18..].fill(1.);
            let mut upper = vec![3.; 36];
            upper[18..].fill(1.);
            let p = Problem::minimize(
                vec![0.; 36],
                crate::Csr::from_triplets(18 + groups, 36, rows).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; 36], upper).unwrap(),
            )
            .unwrap();

            let pools = routes(&p, &ids, &|| false);

            if groups == 3 {
                let pools = pools.unwrap();
                assert_eq!(pools.len(), 3);

                for (i, pool) in pools.iter().enumerate() {
                    assert_eq!(pool.len(), 3);

                    for (k, route) in pool.iter().enumerate() {
                        let start = 18 + i * 3 + k;
                        assert_eq!(route.arcs, [start, start + 9]);
                    }
                }
            } else {
                assert!(pools.is_none());
            }
        }
    }

    #[test]
    fn paths_exclude_cycles_and_over_budget_combinations() {
        let network = Network {
            next: vec![
                vec![(1, 1), (2, 2)],
                vec![(0, 3), (2, 4), (3, 5)],
                vec![(3, 6)],
            ],
            limits: vec![(vec![(1, 1.), (4, 1.)], 1.)],
        };

        let mut paths = Vec::new();
        network.paths(&mut vec![0], &mut vec![0], &mut paths);
        assert_eq!(paths.len(), 2);
        assert_eq!(paths[0].arcs, [0, 1, 5]);
        assert_eq!(paths[1].arcs, [0, 2, 6]);
        assert_eq!(paths[0].pairs | paths[1].pairs, 6);
    }
}
