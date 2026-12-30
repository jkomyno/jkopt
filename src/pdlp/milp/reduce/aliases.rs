//! Substitute equal and opposite columns before choosing a solver.
//! A zero right hand side and identical coefficient magnitudes make
//! the sign exact. Only free continuous coordinates may disappear.

use super::{Bounds, CopyColumn, Csr, Problem, Reduced, Sense, exact, sum};

#[derive(Clone, Copy)]
struct Link {
    source: u32,
    negative: bool,
    free: bool,
}

impl Link {
    fn apply(self, value: f64) -> f64 {
        if self.negative { -value } else { value }
    }
}

// Compress two links at a time. Every step composes signs, including
// the last step from a free copy into a bounded or integer coordinate.
fn root(links: &mut [Link], mut j: usize) -> (usize, bool) {
    let mut negative = false;
    while links[j].source as usize != j {
        let parent = links[links[j].source as usize];
        links[j].source = parent.source;
        links[j].negative ^= parent.negative;
        negative ^= links[j].negative;
        j = parent.source as usize;
    }
    (j, negative)
}

fn matrix(
    p: &Problem,
    links: &[Link],
    removed: usize,
    stop: &impl Fn() -> bool,
) -> Option<(Csr<f64>, Bounds)> {
    let a = p.constraints();
    let rows = p.row_bounds();
    let m = p.num_rows() - removed;
    let size = a.nnz() - 2 * removed;
    let mut ptr = Vec::with_capacity(m + 1);
    let mut columns = Vec::with_capacity(size);
    let mut values = Vec::with_capacity(size);
    let mut lower = Vec::with_capacity(m);
    let mut upper = Vec::with_capacity(m);
    let mut terms = Vec::new();
    ptr.push(0);

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, coeff) = a.row(i);
        terms.clear();

        for (&j, &value) in cols.iter().zip(coeff) {
            let t = links[j as usize];
            terms.push((t.source, t.apply(value)));
        }
        terms.sort_unstable_by_key(|t| t.0);
        let start = values.len();

        for group in terms.chunk_by(|a, b| a.0 == b.0) {
            let value = group[1..]
                .iter()
                .try_fold(group[0].1, |v, t| exact(sum(v, t.1)))?;
            if value != 0. {
                columns.push(group[0].0);
                values.push(value);
            }
        }

        // This drops definitions and redundant copies. A conflicting
        // cycle leaves a restriction on the representative.
        let (lo, hi) = (rows.lower()[i], rows.upper()[i]);
        if values.len() == start && lo <= 0. && hi >= 0. {
            continue;
        }
        ptr.push(values.len() as u32);
        lower.push(lo);
        upper.push(hi);
    }
    let a = Csr::from_raw_parts(lower.len(), links.len() - removed, ptr, columns, values).ok()?;
    Some((a, Bounds::new(lower, upper).ok()?))
}

pub(in crate::pdlp::milp) fn aliases(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Reduced> {
    let n = p.num_vars();
    let vars = p.var_bounds();
    let free = |j: usize| vars.lower()[j] == f64::NEG_INFINITY && vars.upper()[j] == f64::INFINITY;

    if ids.len() == n
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || !(0..n).any(free)
        || stop()
    {
        return None;
    }

    let rows = p.row_bounds();
    let mut links = Vec::new();
    let mut removed = 0;
    for i in 0..p.num_rows() {
        if i % 512 == 0 && stop() {
            return None;
        }
        if rows.lower()[i] != 0. || rows.upper()[i] != 0. {
            continue;
        }
        let (cols, coeff) = p.constraints().row(i);
        let [a, b] = *cols else {
            continue;
        };
        if coeff[0] == 0.
            || coeff[0].abs() != coeff[1].abs()
            || !(free(a as usize) || free(b as usize))
        {
            continue;
        }

        if links.is_empty() {
            links = (0..n)
                .map(|j| Link {
                    source: j as u32,
                    negative: false,
                    free: free(j),
                })
                .collect();
            for &j in ids {
                links.get_mut(j)?.free = false;
            }
        }

        let (mut u, na) = root(&mut links, a as usize);
        let (mut v, nb) = root(&mut links, b as usize);
        if u == v || (!links[u].free && !links[v].free) {
            continue;
        }
        if !links[v].free {
            std::mem::swap(&mut u, &mut v);
        }
        links[v].source = u as u32;
        links[v].negative = na ^ nb ^ (coeff[0] == coeff[1]);
        removed += 1;
    }

    if removed == 0 || stop() {
        return None;
    }
    let mut columns = Vec::with_capacity(n - removed);
    let mut copies = Vec::with_capacity(removed);
    for j in 0..n {
        let (source, negative) = root(&mut links, j);
        if source == j {
            columns.push(j);
        } else {
            copies.push(CopyColumn {
                column: j as u32,
                source: source as u32,
                negative,
            });
        }
    }

    for (i, &j) in columns.iter().enumerate() {
        links[j].source = i as u32;
    }
    for copy in &copies {
        let source = links[copy.source as usize].source;
        let t = &mut links[copy.column as usize];
        t.source = source;
        t.negative = copy.negative;
    }

    let mut cost = vec![0.; columns.len()];
    for (&v, t) in p.objective().iter().zip(&links) {
        if v != 0. {
            let target = &mut cost[t.source as usize];
            *target = exact(sum(*target, t.apply(v)))?;
        }
    }

    let (a, rows) = matrix(p, &links, removed, &stop)?;
    let pick = |v: &[f64]| columns.iter().map(|&j| v[j]).collect();
    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };
    let vars = Bounds::new(pick(vars.lower()), pick(vars.upper())).ok()?;
    let problem = build(cost, a, rows, vars)
        .ok()?
        .with_offset(p.offset())
        .ok()?;

    Some(Reduced {
        problem,
        integers: ids.iter().map(|&j| links[j].source as usize).collect(),
        columns,
        values: vec![0.; n],
        copies,
        singletons: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MilpError, MilpStatus, MilpWarmState, Settings, solve_milp, solve_milp_with_hint};

    fn chain() -> Problem {
        // At original index 4, t is an integer in [5, 6]. The
        // remaining coordinates are -t, t, -t, -t in that order.
        let a = Csr::from_triplets(
            5,
            5,
            [
                (0, 0, 0.5),
                (0, 1, 0.5),
                (1, 2, -3.),
                (1, 1, -3.),
                (2, 2, 7.),
                (2, 3, -7.),
                (3, 3, 1.),
                (3, 4, 1.),
                (4, 1, 1.),
                (4, 2, -2.),
                (4, 3, 1.),
                (4, 4, 1.),
            ],
        )
        .unwrap();
        let mut lo = vec![f64::NEG_INFINITY; 5];
        let mut hi = vec![f64::INFINITY; 5];
        lo[4] = 5.;
        hi[4] = 6.;
        Problem::maximize(
            vec![2., 3., 1., -4., 0.],
            a,
            Bounds::new(vec![0.; 5], vec![0., 0., 0., 0., 18.]).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap()
        .with_offset(0.125)
        .unwrap()
    }

    #[test]
    fn signs_compose_before_translating_the_last_integer() {
        let p = chain();
        let ids = [4, 4];
        let r = aliases(&p, &ids, || false).unwrap();
        assert_eq!(r.columns, [4]);
        assert_eq!(r.integers, [0, 0]);
        assert_eq!(r.problem.objective(), [4.]);
        assert_eq!(r.problem.num_rows(), 1);
        assert_eq!(r.problem.constraints().row(0).1, [3.]);
        assert_eq!(r.problem.row_bounds().upper(), [18.]);
        let x = [-5., 5., -5., -5., 5.];
        assert_eq!(r.expand(&p, vec![5.]), x);
        let solve =
            |limit| solve_milp_with_hint(&p, &ids, Settings::default(), limit, Some(&x)).unwrap();
        assert_eq!(solve(0).incumbent.unwrap().x, x);
        let result = solve(1);
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.best_bound, Some(24.125));
        assert_eq!(result.incumbent.unwrap().x, [-6., 6., -6., -6., 6.]);

        let mut state = MilpWarmState::new();
        for _ in 0..2 {
            let result = state.solve(&p, &ids, Settings::default(), 1).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(result.incumbent.unwrap().x, [-6., 6., -6., -6., 6.]);
        }
        assert_eq!(state.seed_objective(), Some(24.125));
    }

    #[test]
    fn anchors_and_conflicting_cycles_retain_their_constraints() {
        let mut p = chain();
        // Treat the free middle coordinate as an integer too.
        let r = aliases(&p, &[1, 4], || false).unwrap();
        assert_eq!(r.columns, [1, 4]);
        assert_eq!(r.integers, [0, 1]);
        assert_eq!(r.problem.num_rows(), 2);
        assert_eq!(r.expand(&p, vec![6., 6.]), [-6., 6., -6., -6., 6.]);
        p.set_var_bounds(Bounds::free(5)).unwrap();
        let r = aliases(&p, &[1], || false).unwrap();
        assert_eq!(r.columns, [1]);

        // x=z and x=-z together force x=0, violating x >= 1.
        let p = Problem::minimize(
            vec![1., 0.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, -1.), (1, 0, 1.), (1, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![0.; 2]).unwrap(),
            Bounds::new(vec![1., f64::NEG_INFINITY], vec![2., f64::INFINITY]).unwrap(),
        )
        .unwrap();
        let r = aliases(&p, &[0], || false).unwrap();
        assert_eq!(r.problem.num_rows(), 1);
        assert_eq!(r.problem.constraints().row(0).1, [2.]);
        assert_eq!(
            solve_milp(&p, &[0], Settings::default(), 5).unwrap().status,
            MilpStatus::Infeasible
        );
    }

    #[test]
    fn bad_ids_and_stop_requests_do_not_create_partial_maps() {
        let p = chain();
        assert!(aliases(&p, &[4], || true).is_none());
        assert_eq!(
            solve_milp(&p, &[5], Settings::default(), 1).unwrap_err(),
            MilpError::InvalidColumn(5)
        );
        let r = aliases(&p, &[4], || false).unwrap();
        assert_eq!(
            r.expand_error(MilpError::InvalidDomain(0)),
            MilpError::InvalidDomain(4)
        );
    }

    #[test]
    fn rounded_costs_rows_and_near_identities_are_skipped() {
        for (c, a, b) in [
            (0.2, 0.125, 1.),
            (0.125, 0.2, 1.),
            (0.125, 0.125, 1_f64.next_up()),
        ] {
            let p = Problem::minimize(
                vec![0.1, c],
                Csr::from_triplets(2, 2, [(0, 0, -1.), (0, 1, b), (1, 0, 0.1), (1, 1, a)]).unwrap(),
                Bounds::new(vec![0., 0.], vec![0., 4.]).unwrap(),
                Bounds::free(2),
            )
            .unwrap();
            assert!(aliases(&p, &[0], || false).is_none());
        }
    }
}
