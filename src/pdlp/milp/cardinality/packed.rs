//! Small binary models with a signed cardinality interval on every row.
//! A partial assignment is two machine-independent 128-bit masks.

use super::{Problem, Rules};
use crate::Incumbent;

struct Row {
    columns: u128,
    negated: u128,
    min: u32,
    max: u32,
}

struct Search<'a> {
    rows: Vec<Row>,
    // Deviation from the cheapest corner has a nonnegative cost.
    cheapest: u128,
    costs: &'a [f64],
    solution: u128,
    best: u64,
    work: usize,
}

impl Search<'_> {
    // At most one level per binary variable. Exhaustion returns None
    // through every caller, so a partial search cannot claim a proof.
    fn visit(&mut self, mut fixed: u128, mut ones: u128, stop: &impl Fn() -> bool) -> Option<()> {
        let pivot = loop {
            self.work = self.work.checked_sub(self.rows.len())?;

            if stop() {
                return None;
            }

            let before = fixed;
            // Prefer bits seen with both signs in short unresolved rows.
            // Ranking has no bearing on which assignments can be pruned.
            let mut scores = [[0_u32; 2]; 128];
            let mut best = 0;
            let mut pivot = 0;

            for row in &self.rows {
                let count = ((ones ^ row.negated) & fixed & row.columns).count_ones();
                let free = row.columns & !fixed;
                let n = free.count_ones();

                if count > row.max || count + n < row.min {
                    return Some(());
                }
                if n == 0 || (count >= row.min && count + n <= row.max) {
                    continue;
                }

                if count == row.max || count + n == row.min {
                    fixed |= free;
                    ones |= if count == row.max {
                        free & row.negated
                    } else {
                        free & !row.negated
                    };
                } else if fixed == before {
                    let mut remaining = free;
                    let weight = 1 << 6_u32.saturating_sub(n);

                    while remaining != 0 {
                        let j = remaining.trailing_zeros() as usize;
                        let bit = 1_u128 << j;
                        remaining ^= bit;
                        let sides = &mut scores[j];
                        let side = usize::from(row.negated & bit != 0);
                        sides[side] += weight;
                        let score = u64::from(sides[0] + 1) * u64::from(sides[1] + 1);

                        if score > best {
                            best = score;
                            pivot = bit;
                        }
                    }
                }
            }
            if fixed == before {
                break pivot;
            }
        };

        let mut deviations = (ones ^ self.cheapest) & fixed;
        let mut cost = 0;

        while deviations != 0 {
            let j = deviations.trailing_zeros() as usize;
            cost += self.costs[j].abs() as u64;
            deviations &= deviations - 1;
        }
        if cost >= self.best {
            return Some(());
        }
        if pivot == 0 {
            // Every remaining assignment satisfies every row.
            self.best = cost;
            self.solution = ones | (self.cheapest & !fixed);
        } else {
            let first = ones | (pivot & self.cheapest);
            self.visit(fixed | pivot, first, stop)?;

            if cost < self.best {
                self.visit(fixed | pivot, first ^ pivot, stop)?;
            }
        }
        Some(())
    }
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();

    if !(16..=128).contains(&n)
        || p.num_rows() <= n
        || p.num_rows() > 4096
        || !super::super::binary(p, ids)
        || stop()
    {
        return None;
    }

    // Absolute costs sum to at most 2^47, including both signs.
    let mut cheapest = 0;

    for (j, &c) in p.objective().iter().enumerate() {
        if c.fract() != 0. || c.abs() > (1_u64 << 40) as f64 {
            return None;
        }
        if c * p.sense().sign() < 0. {
            cheapest |= 1_u128 << j;
        }
    }

    let vars = p.var_bounds();
    let rules = Rules::read(p, ids, vars.lower(), vars.upper());

    if rules.rows.len() != p.num_rows() {
        return None;
    }

    let mut rows = Vec::with_capacity(p.num_rows());

    for rule in rules.rows {
        let (js, a) = p.constraints().row(rule.index);
        let (mut columns, mut negated) = (0, 0);

        for (&j, &v) in js.iter().zip(a) {
            columns |= 1_u128 << j;

            if v < 0. {
                negated |= 1_u128 << j;
            }
        }
        rows.push(Row {
            columns,
            negated,
            min: rule.min as u32,
            max: rule.max as u32,
        });
    }

    let mut search = Search {
        rows,
        cheapest,
        costs: p.objective(),
        solution: 0,
        best: u64::MAX,
        work: 8 << 20,
    };
    search.visit(0, 0, &stop)?;

    if search.best == u64::MAX {
        return None;
    }

    let x = (0..n)
        .map(|j| f64::from(search.solution & (1_u128 << j) != 0))
        .collect();

    super::super::candidate(p, x, ids, 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn signed_ranges_and_costs_match_enumeration_in_both_senses() {
        let n = 16;
        let ids = (0..n).rev().collect::<Vec<_>>();
        let costs = (0..n)
            .map(|j| ((j * 17) % 13) as f64 - 4.)
            .collect::<Vec<_>>();

        let rows = Bounds::new(vec![-0.125; 2 * n], vec![0.375; 2 * n]).unwrap();
        let a = Csr::from_triplets(
            2 * n,
            n,
            (0..2 * n).flat_map(|i| {
                [
                    (i, i % n, 0.25),
                    (i, (i + 1) % n, -0.25),
                    (i, (i + 3 + i / n) % n, 0.25),
                ]
            }),
        )
        .unwrap();

        for build in [Problem::minimize, Problem::maximize] {
            let p = build(
                costs.clone(),
                a.clone(),
                rows.clone(),
                Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
            )
            .unwrap()
            .with_offset(11.25)
            .unwrap();

            let mut expected = f64::INFINITY;

            for mask in 0..(1 << n) {
                let x = std::array::from_fn::<_, 16, _>(|j| f64::from((mask >> j) & 1));

                if (0..2 * n).all(|i| (-0.125..=0.375).contains(&a.row_dot(i, &x))) {
                    expected = expected.min(p.sense().sign() * p.objective_value(&x));
                }
            }

            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(p.sense().sign() * point.objective, expected);
            assert_eq!(point.violation, 0.);

            let calls = std::cell::Cell::new(0);
            assert!(
                solve(&p, &ids, || {
                    calls.set(calls.get() + 1);
                    calls.get() > 2
                })
                .is_none()
            );
        }
    }

    #[test]
    fn propagation_includes_the_highest_bit() {
        let n = 128;
        let p = Problem::minimize(
            vec![-1.; n],
            Csr::from_triplets(
                n + 1,
                n,
                (0..=n).flat_map(|i| [(i, i % 127, 1.), (i, 127, -1.)]),
            )
            .unwrap(),
            Bounds::equal_to(vec![1.; n + 1]).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap();
        let solution = solve(&p, &(0..n).collect::<Vec<_>>(), || false).unwrap();
        assert_eq!(solution.objective, -127.);
        assert_eq!(solution.x[127], 0.);
    }
}
