//! Substitute equal and opposite columns before choosing a solver.
//! A zero right hand side and identical coefficient magnitudes make
//! the sign exact. Only free continuous coordinates may disappear.

use super::{Bounds, CopyColumn, Csr, Problem, Reduced, Sense, exact, sum};

mod anchors;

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

// An identity x = ±y is invariant under any common nonzero scale.
// Bounded and integer columns can be endpoints but never disappear.
fn identity(p: &Problem, i: usize) -> Option<(usize, usize, bool)> {
    let rows = p.row_bounds();

    if rows.lower()[i] != 0. || rows.upper()[i] != 0. {
        return None;
    }
    let (cols, coeff) = p.constraints().row(i);
    let [a, b] = *cols else { return None };
    (coeff[0] != 0. && coeff[0].abs() == coeff[1].abs()).then_some((
        a as usize,
        b as usize,
        coeff[0] == coeff[1],
    ))
}

// Return false when both components already have an anchor.
// The remaining equality stays in the reduced matrix.
fn join(links: &mut [Link], a: usize, b: usize, negative: bool) -> bool {
    let (mut u, na) = root(links, a);
    let (mut v, nb) = root(links, b);

    if u == v {
        return true;
    }
    if !links[u].free && !links[v].free {
        return false;
    }
    if !links[v].free {
        std::mem::swap(&mut u, &mut v);
    }
    links[v].source = u as u32;
    links[v].negative = na ^ nb ^ negative;
    true
}

fn matrix(
    p: &Problem,
    links: &[Link],
    removed: usize,
    work: &mut [f64],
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

    ptr.push(0);

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, coeff) = a.row(i);

        // Skip a defining equality before adding either index. This
        // keeps the original storage bound even for a trailing link.
        if let [j, k] = *cols {
            let a = links[j as usize];
            let b = links[k as usize];

            if a.source == b.source
                && a.apply(coeff[0]) == -b.apply(coeff[1])
                && rows.lower()[i] <= 0.
                && rows.upper()[i] >= 0.
            {
                continue;
            }
        }

        // Reuse the zeroed objective for one sparse row at a time.
        // Sort only indices. Taking the sum at its first occurrence
        // leaves zero for duplicates and for the next row.
        let start = values.len();

        for (&j, &value) in cols.iter().zip(coeff) {
            let t = links[j as usize];
            let slot = &mut work[t.source as usize];
            let v = t.apply(value);
            *slot = if *slot == 0. {
                v
            } else {
                exact(sum(*slot, v))?
            };
            columns.push(t.source);
        }

        columns[start..].sort_unstable();

        for k in start..columns.len() {
            let j = columns[k];
            let value = std::mem::take(&mut work[j as usize]);

            if value != 0. {
                columns[values.len()] = j;
                values.push(value);
            }
        }
        columns.truncate(values.len());

        // Keep conflicting cycles and impossible constant rows.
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

    let mut links = Vec::new();
    let mut ambiguous = false;

    for i in 0..p.num_rows() {
        if i % 512 == 0 && stop() {
            return None;
        }
        let Some((a, b, negative)) = identity(p, i) else {
            continue;
        };

        if !free(a) && !free(b) {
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

        if (links[a].free || links[b].free) && !join(&mut links, a, b, negative) {
            ambiguous = true;
        }
    }

    if ambiguous {
        anchors::resolve(p, ids, &mut links, &stop)?;
    }

    let removed = links
        .iter()
        .enumerate()
        .filter(|(j, t)| *j != t.source as usize)
        .count();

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
    let (a, rows) = matrix(p, &links, removed, &mut cost, &stop)?;

    for (&v, t) in p.objective().iter().zip(&links) {
        if v != 0. {
            let target = &mut cost[t.source as usize];
            *target = exact(sum(*target, t.apply(v)))?;
        }
    }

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
        values: Vec::new(),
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

    #[test]
    fn cancellation_in_one_row_never_erases_a_later_sum_or_the_objective() {
        // y = x and z = -x. The first row contains three contributions
        // to x, the second loses x, and the final link follows both.
        let p = Problem::minimize(
            vec![1., -3., 2., -4.],
            Csr::from_triplets(
                5,
                4,
                [
                    (0, 0, 2.),
                    (0, 1, 3.),
                    (0, 2, -2.),
                    (0, 3, 5.),
                    (1, 0, 7.),
                    (1, 1, 4.),
                    (1, 3, 7.),
                    (2, 0, 1.),
                    (2, 2, -1.),
                    (3, 2, -3.),
                    (3, 3, -2.),
                    (4, 0, -4.),
                    (4, 3, -4.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![0., 0., 0., -1., 0.], vec![8., 8., 0., 0., 0.]).unwrap(),
            Bounds::new(
                vec![0., 0., f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![1., 2., f64::INFINITY, f64::INFINITY],
            )
            .unwrap(),
        )
        .unwrap();
        let r = aliases(&p, &[0], || false).unwrap();
        let a = r.problem.constraints();
        assert_eq!(a.row_ptr(), [0, 2, 3, 4]);
        assert_eq!(a.col_idx(), [0, 1, 1, 0]);
        assert_eq!(a.values(), [-5., 3., 4., -1.]);
        assert_eq!(r.problem.objective(), [7., -3.]);
        assert_eq!(r.expand(&p, vec![1., 2.]), [1., 2., 1., -1.]);
    }

    #[test]
    fn ambiguous_joins_keep_separate_prices_and_respect_signs() {
        // Both x and y can represent z. Substituting x into the
        // third row would round the coefficient 0.1 + 0.2.
        for sign in [1., -1.] {
            for i in [0, 1] {
                let p = Problem::minimize(
                    vec![0., 0., sign],
                    Csr::from_triplets(
                        3,
                        3,
                        [
                            (i, 0, 1.),
                            (i, 2, -sign),
                            (1 - i, 1, -7.),
                            (1 - i, 2, 7. * sign),
                            (2, 0, 0.1),
                            (2, 2, 0.2 * sign),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(vec![0.; 3], vec![0., 0., 1.]).unwrap(),
                    Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY])
                        .unwrap(),
                )
                .unwrap();
                let r = aliases(&p, &[0, 1], || false).unwrap();
                assert_eq!(r.problem.constraints().row(1).1, [0.1, 0.2]);
                assert_eq!(r.problem.objective(), [0., 1.]);
                assert_eq!(r.expand(&p, vec![1., 1.]), [1., 1., sign]);
            }
        }
    }

    #[test]
    fn retain_an_integer_in_the_choice_and_price_when_ownership_is_ambiguous() {
        // A free column z can stand for either a discrete choice x or
        // a running total y. The row with y shares more terms with z.
        // Substituting x keeps the choice row entirely discrete.
        for sign in [1., -1.] {
            for x in 0..=1 {
                let y = 1 - x;

                for i in 0..=1 {
                    let p = Problem::minimize(
                        vec![0., 0., 0., 3. * sign],
                        Csr::from_triplets(
                            4,
                            4,
                            [
                                (i, x, -sign),
                                (i, 3, 1.),
                                (1 - i, y, 4.),
                                (1 - i, 3, -4. * sign),
                                (2, y, 1.),
                                (2, 2, -1.),
                                (3, 3, sign),
                                (3, 2, 1.),
                            ],
                        )
                        .unwrap(),
                        Bounds::new(vec![0., 0., -1., 1.], vec![0., 0., 1., 1.]).unwrap(),
                        Bounds::new(
                            vec![0., 0., 0., f64::NEG_INFINITY],
                            vec![1., 1., 1., f64::INFINITY],
                        )
                        .unwrap(),
                    )
                    .unwrap();
                    let r = aliases(&p, &[x, 2], || false).unwrap();
                    assert_eq!(r.integers, [x, 2]);
                    assert_eq!(r.problem.constraints().row(2).0, [x as u32, 2]);
                    assert_eq!(r.problem.objective()[x], 3.);
                    assert_eq!(r.problem.objective()[y], 0.);
                    assert_eq!(r.problem.num_rows(), 3);
                    assert_eq!(r.expand(&p, vec![1., 1., 0.]), [1., 1., 0., sign]);
                }
            }
        }
    }

    #[test]
    fn keep_distinct_sums_and_bounds_along_a_chain_of_equal_quantities() {
        // x = u = y = v = z = w. Both free variables u and v
        // could choose y independently. The same issue arises
        // when the copies hold limits instead of defining sums.
        for limits in [false, true] {
            for sign in [-1., 1.] {
                for [x, y, z, w] in [[0, 1, 2, 3], [3, 2, 1, 0], [1, 0, 3, 2]] {
                    let mut terms = vec![
                        (0, x, 1.),
                        (0, 12, -sign),
                        (1, y, 2.),
                        (1, 12, -2. * sign),
                        (2, y, -1.),
                        (2, 13, sign),
                        (3, z, 3.),
                        (3, 13, -3. * sign),
                        (4, z, 1.),
                        (4, w, -1.),
                    ];

                    let mut c = vec![0.; 14];

                    for (i, (k, a)) in [(x, 1.), (12, sign), (13, sign), (w, 1.)]
                        .into_iter()
                        .enumerate()
                    {
                        let (owner, slope) = if limits {
                            terms.push((9 + i, k, a));
                            ([x, y, z, w][i], 1.)
                        } else {
                            (k, a)
                        };
                        terms.extend([
                            (5 + i, owner, slope),
                            (5 + i, 4 + i, 1.),
                            (5 + i, 8 + i, -1.),
                        ]);
                        c[8 + i] = 1.;
                    }

                    let mut lo = vec![0.; 14];
                    let mut hi = vec![1.; 14];
                    lo[12..].fill(f64::NEG_INFINITY);
                    hi[12..].fill(f64::INFINITY);

                    let rows = if limits { 13 } else { 9 };
                    let mut lower = vec![0.; rows];

                    let mut upper = vec![0.; rows];
                    lower[9..].fill(f64::NEG_INFINITY);
                    upper[9..].fill(0.75);
                    let p = Problem::minimize(
                        c,
                        Csr::from_triplets(rows, 14, terms).unwrap(),
                        Bounds::new(lower, upper).unwrap(),
                        Bounds::new(lo, hi).unwrap(),
                    )
                    .unwrap();
                    let reduced = aliases(&p, &[], || false).unwrap();

                    for (i, j) in [x, y, z, w].into_iter().enumerate() {
                        let (cols, coef) = reduced.problem.constraints().row(3 + i);
                        assert_eq!(cols, [j as u32, 4 + i as u32, 8 + i as u32]);
                        assert_eq!(coef, [1., 1., -1.]);

                        if limits {
                            let (cols, coef) = reduced.problem.constraints().row(7 + i);
                            assert_eq!(cols, [j as u32]);
                            assert_eq!(coef, [1.]);
                        }
                    }

                    let mut point = vec![0.5; 12];
                    point[8..].fill(1.);
                    let full = reduced.expand(&p, point);
                    assert_eq!(&full[12..], &[0.5 * sign; 2]);
                }
            }
        }
    }

    #[test]
    fn ambiguous_gate_preserves_an_inequality_pair_and_a_balance_column() {
        // With zero demand, production and ending stock are equal.
        // Their free copy also appears in a gate. Keep both that
        // gate and the capacity inequality on production, leaving
        // stock in the two consecutive balances.
        for sign in [1., -1.] {
            for x in 0..=1 {
                let stock = 1 - x;

                for i in 0..=1 {
                    let p = Problem::minimize(
                        vec![0., 0., 1., 0., 0., 0.],
                        Csr::from_triplets(
                            5,
                            6,
                            [
                                (i, x, 1.),
                                (i, 5, -sign),
                                (1 - i, stock, -2.),
                                (1 - i, 5, 2. * sign),
                                (2, stock, 1.),
                                (2, 3, 1.),
                                (3, x, 1.),
                                (3, 3, 1.),
                                (3, 4, 1.),
                                (4, 5, sign),
                                (4, 2, -6.),
                            ],
                        )
                        .unwrap(),
                        Bounds::new(
                            vec![0., 0., 4., f64::NEG_INFINITY, f64::NEG_INFINITY],
                            vec![0., 0., 4., 7., 0.],
                        )
                        .unwrap(),
                        Bounds::new(
                            vec![0., 0., 0., 0., 0., f64::NEG_INFINITY],
                            vec![6., 6., 1., 4., 4., f64::INFINITY],
                        )
                        .unwrap(),
                    )
                    .unwrap();
                    let r = aliases(&p, &[2], || false).unwrap();
                    assert_eq!(r.problem.constraints().row(3).0, [x as u32, 2]);
                    assert_eq!(
                        r.expand(&p, vec![2., 2., 1., 2., 1.]),
                        [2., 2., 1., 2., 1., 2. * sign]
                    );
                }
            }
        }
    }

    #[test]
    fn leave_a_private_slack_attached_to_one_row() {
        for sign in [1., -1.] {
            for x in 0..=1 {
                let slack = 1 - x;

                for i in 0..=1 {
                    // A free copy of x participates in a balance and
                    // defines a nonnegative slack. Keep the two uses
                    // of x together so the slack can be projected.
                    let mut upper = vec![f64::INFINITY; 4];
                    upper[x] = 2.;
                    upper[2] = 1.;
                    let p = Problem::minimize(
                        vec![0., 0., 1., 0.],
                        Csr::from_triplets(
                            4,
                            4,
                            [
                                (i, x, 1.),
                                (i, 3, -sign),
                                (1 - i, slack, -3.),
                                (1 - i, 3, 3. * sign),
                                (2, x, 1.),
                                (3, 3, sign),
                                (3, 2, 1.),
                            ],
                        )
                        .unwrap(),
                        Bounds::new(vec![0., 0., 0., 1.], vec![0., 0., 1., 1.]).unwrap(),
                        Bounds::new(vec![0., 0., 0., f64::NEG_INFINITY], upper).unwrap(),
                    )
                    .unwrap();
                    let r = aliases(&p, &[2], || false).unwrap();
                    assert_eq!(r.problem.num_rows(), 3);
                    assert_eq!(r.problem.constraints().row(2).0, [x as u32, 2]);
                    assert_eq!(r.problem.constraints().row(2).1, [1., 1.]);
                    assert_eq!(r.expand(&p, vec![1., 1., 0.]), [1., 1., 0., sign]);
                }
            }
        }
    }

    #[test]
    fn pure_join_uses_the_most_connected_survivor_in_either_order() {
        for center in 0..3 {
            for reverse in [false, true] {
                let mut entries = vec![(3, center, 1.)];

                for j in 0..3 {
                    let i = if reverse { 2 - j } else { j };
                    entries.extend([(i, j, 1.), (i, 3, -1.)]);
                }

                let p = Problem::minimize(
                    vec![0.; 4],
                    Csr::from_triplets(4, 4, entries).unwrap(),
                    Bounds::new(vec![0.; 4], vec![0., 0., 0., 1.]).unwrap(),
                    Bounds::new(
                        vec![0., 0., 0., f64::NEG_INFINITY],
                        vec![1., 1., 1., f64::INFINITY],
                    )
                    .unwrap(),
                )
                .unwrap();
                let r = aliases(&p, &[0, 1, 2], || false).unwrap();
                assert_eq!(r.problem.num_rows(), 3);

                for i in 0..2 {
                    assert!(r.problem.constraints().row(i).0.contains(&(center as u32)));
                }
            }
        }
    }

    #[test]
    fn signed_chains_preserve_every_integer_slice() {
        use crate::pdlp::milp::candidate;
        // Two assignments meet at a free column, and a chain of
        // free columns connects the second and third assignments.
        let edges = [(0, 3), (1, 3), (1, 4), (4, 5), (5, 2)];
        let ids = [0, 1, 2];

        for mask in 0..64 {
            let sign = |i: usize| if mask & (1 << i) == 0 { 1. } else { -1. };
            let mut entries = Vec::new();

            for (i, &(j, k)) in edges.iter().enumerate() {
                let r = if mask < 32 { i } else { 4 - i };
                let a = [0.25, 1., 2., -3., -7.][i];
                entries.extend([(r, j, a), (r, k, -a * sign(i))]);
            }
            entries.extend([(5, 3, 1.), (5, 4, 2.), (5, 5, -1.), (5, 1, 3.)]);
            let p = Problem::minimize(
                vec![1., 2., 3., -1., -2., 1.],
                Csr::from_triplets(6, 6, entries).unwrap(),
                Bounds::new(vec![0., 0., 0., 0., 0., -3.], vec![0., 0., 0., 0., 0., 2.]).unwrap(),
                Bounds::new(
                    [[-1.; 3], [f64::NEG_INFINITY; 3]].concat(),
                    [[1.; 3], [f64::INFINITY; 3]].concat(),
                )
                .unwrap(),
            )
            .unwrap();
            let r = aliases(&p, &ids, || false).unwrap();
            assert_eq!(r.columns, ids);

            for code in 0..27 {
                let x = f64::from(code % 3 - 1);
                let y = f64::from(code / 3 % 3 - 1);
                let z = f64::from(code / 9 - 1);
                let original = vec![x, y, z, sign(0) * x, sign(2) * y, sign(4) * z];
                let prior = candidate(&p, original, &ids, 0.);
                let after = candidate(&r.problem, vec![x, y, z], &r.integers, 0.);
                assert_eq!(prior.map(|p| p.objective), after.map(|p| p.objective));
            }
        }
    }
}
