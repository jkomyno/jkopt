//! Enumerate signed unit flows by following unmatched incidences.
//!
//! Each selected bit joins two rows with a sign at each end. In any
//! feasible selection, pair opposite signs within each row. This
//! leaves exactly one loose end in each of two rows, joined by a
//! trail of selected bits. All other pairs form removable circuits.
//! A trail returning to a row with the same required sign also has
//! a removable circuit. Returning with the opposite sign can be
//! essential. Removing any circuit can only decrease the loads.

use super::{N, OPTIONS, Rule, Search};

#[derive(Default, Copy, Clone, PartialEq, Eq)]
struct Step {
    row: usize,
    positive: bool,
}

impl Step {
    fn choices(self, rows: &[Rule]) -> u128 {
        let r = &rows[self.row];

        if self.positive {
            r.positive
        } else {
            r.negative
        }
    }

    fn reverse(self) -> Self {
        Self {
            row: self.row,
            positive: !self.positive,
        }
    }
}

pub(super) struct Trail<'a> {
    rows: &'a [Rule],
    first: usize,
    source: Step,
    goal: Step,
    // XOR of the two row indices at the ends of each bit.
    other: [u8; N],
}

impl<'a> Trail<'a> {
    pub(super) fn read(rows: &'a [Rule], first: usize, len: usize) -> Option<Self> {
        let mut endpoints = 0;
        let mut ends = [Step::default(); 2];
        let mut once = 0;
        let mut twice = 0;
        let mut other = [0u8; N];

        for (i, row) in rows.iter().enumerate() {
            if row.lower != row.upper || row.lower.abs() > 1 {
                return None;
            }

            if row.lower != 0 {
                *ends.get_mut(endpoints)? = Step {
                    row: i,
                    positive: row.lower > 0,
                };

                endpoints += 1;
            }

            let mut active = row.positive | row.negative;

            if twice & active != 0 {
                return None;
            }
            twice |= active & once;
            once |= active;

            while active != 0 {
                other[active.trailing_zeros() as usize] ^= i as u8;
                active &= active - 1;
            }
        }

        if endpoints != 2 || once != twice || twice.count_ones() as usize != len {
            return None;
        }

        // Start from the endpoint with fewer choices. Arriving at
        // the other end cancels the last required sign.
        if ends[1].choices(rows).count_ones() < ends[0].choices(rows).count_ones() {
            ends.swap(0, 1);
        }
        Some(Self {
            rows,
            first,
            source: ends[0],
            goal: ends[1].reverse(),
            other,
        })
    }

    pub(super) fn enumerate(&self, s: &mut Search<'_>) -> Option<()> {
        self.visit(s, self.source, [0; 2], 0, 0)
    }

    fn visit(
        &self,
        s: &mut Search<'_>,
        here: Step,
        mut seen: [u128; 2],
        x: u128,
        price: i64,
    ) -> Option<()> {
        s.spend()?;

        if here == self.goal {
            if s.options.len() >= OPTIONS {
                return None;
            }
            s.options.push((price, x));
            return Some(());
        }
        seen[here.positive as usize] |= 1u128 << here.row;
        let mut choices = here.choices(self.rows) & !x;

        while choices != 0 {
            let j = choices.trailing_zeros() as usize;
            choices &= choices - 1;
            let bit = 1u128 << j;
            let row = here.row ^ (self.other[j] as usize);
            let positive = self.rows[row].negative & bit != 0;

            if seen[positive as usize] >> row & 1 != 0 {
                continue;
            }

            let gain = s.pool.columns[s.members[self.first + j]].weight;
            self.visit(s, Step { row, positive }, seen, x | bit, price + gain)?;
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::{VISITS, solve};
    use crate::{Bounds, Csr, Problem};

    #[test]
    fn signed_trails_match_every_edge_subset() {
        for seed in 0..256 {
            let mut rows = [[0.; 6]; 4];
            // The first two edges form a feasible trail. Each of the
            // remaining incidences can independently have either sign.
            rows[0][0] = 1.;
            rows[1][0] = -1.;
            rows[1][1] = 1.;
            rows[3][1] = -1.;

            for (j, pair) in [[0, 2], [1, 2], [2, 1], [1, 3]].iter().enumerate() {
                for (k, &i) in pair.iter().enumerate() {
                    rows[i][j + 2] = if seed >> (j * 2 + k) & 1 == 0 {
                        1.
                    } else {
                        -1.
                    };
                }
            }

            let rhs = [1., 0., 0., -1.];
            let mut terms = Vec::new();

            for (i, row) in rows.iter().enumerate() {
                for (j, &v) in row.iter().enumerate() {
                    if v != 0. {
                        terms.push((i, j, v));
                    }
                }
            }

            let fees = [11., 7., 2., 1., 3., 1.];

            for (j, &fee) in fees.iter().enumerate() {
                terms.push((4, j, fee));
            }
            terms.push((4, 6, -1.));

            let mut lo = rhs.to_vec();
            let mut hi = lo.clone();
            lo.push(f64::NEG_INFINITY);
            hi.push(0.);
            let p = Problem::maximize(
                vec![0., 0., 0., 0., 0., 0., -0.125],
                Csr::from_triplets(5, 7, terms).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                Bounds::new(vec![0.; 7], vec![1., 1., 1., 1., 1., 1., 30.]).unwrap(),
            )
            .unwrap();

            let mut best = f64::INFINITY;

            for x in 0..64 {
                let sum = |row: &[f64; 6]| {
                    (0..6)
                        .filter(|j| x >> j & 1 != 0)
                        .map(|j| row[j])
                        .sum::<f64>()
                };

                if (0..4).all(|i| sum(&rows[i]) == rhs[i]) {
                    best = best.min(sum(&fees));
                }
            }

            let point = solve(&p, &[0, 1, 2, 3, 4, 5, 6], VISITS, &|| false).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, -best / 8., "signs {seed}");
        }
    }

    #[test]
    fn opposite_signs_can_require_revisiting_a_row() {
        // Start and end both consume one unit at row 1. Detouring
        // through row 2 is the only way to replace both units.
        let p = Problem::minimize(
            vec![0., 0., 0., 0., 1.],
            Csr::from_triplets(
                5,
                5,
                [
                    (0, 0, 1.),
                    (1, 0, -1.),
                    (1, 1, 1.),
                    (2, 1, -1.),
                    (2, 2, 1.),
                    (1, 2, 1.),
                    (1, 3, -1.),
                    (3, 3, -1.),
                    (4, 0, 1.),
                    (4, 1, 1.),
                    (4, 2, 1.),
                    (4, 3, 1.),
                    (4, 4, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![1., 0., 0., -1., f64::NEG_INFINITY],
                vec![1., 0., 0., -1., 0.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 5], vec![1., 1., 1., 1., 4.]).unwrap(),
        )
        .unwrap();
        let point = solve(&p, &[0, 1, 2, 3, 4], VISITS, &|| false).unwrap();
        assert_eq!(point.x, [1., 1., 1., 1., 4.]);
    }
}
