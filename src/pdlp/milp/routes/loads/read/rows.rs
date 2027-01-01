//! Exact normalization for the capacity and balance checks. A row and
//! its negation have the same key. Split sides, repeats and opposite
//! signs therefore lead to the same test for an equality.

use super::{Problem, units};

// The normalized term list is the largest temporary. Keep the
// column and signed coefficient together without alignment padding.
#[derive(Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
#[repr(C, packed(2))]
pub(super) struct Term(pub u16, pub i32);

const INF: i32 = 1 << 30;

#[derive(Clone, Copy)]
struct Line {
    start: u32,
    end: u32,
    lo: i32,
    hi: i32,
}

pub(super) struct Rows {
    terms: Vec<Term>,
    lines: Vec<Line>,
}

fn normalize(row: &mut [Term]) -> i32 {
    if row.first().is_some_and(|&Term(_, a)| a < 0) {
        for v in row {
            v.1 = -v.1;
        }
        -1
    } else {
        1
    }
}

impl Rows {
    pub(super) fn new(p: &Problem) -> Option<Self> {
        let mut terms = Vec::with_capacity(p.constraints().nnz());
        let mut lines = Vec::with_capacity(p.num_rows());

        for i in 0..p.num_rows() {
            let (cols, vals) = p.constraints().row(i);
            let lo = p.row_bounds().lower()[i];
            let hi = p.row_bounds().upper()[i];
            let scale = units::divisor(vals, lo, hi);
            let integer = |v: f64| {
                let a = units::quotient(v, scale)?;
                (a.fract() == 0. && a.abs() <= 1_048_576.).then_some(a as i32)
            };

            let start = terms.len();

            for (&j, &a) in cols.iter().zip(vals) {
                if a != 0. {
                    terms.push(Term(j as u16, integer(a)?));
                }
            }
            lines.push(Line {
                start: start as u32,
                end: terms.len() as u32,
                lo: if lo.is_finite() { integer(lo)? } else { -INF },
                hi: if hi.is_finite() { integer(hi)? } else { INF },
            });
        }

        Some(Self { terms, lines })
    }

    pub(super) fn orient(&mut self, flip: &[bool]) -> Option<()> {
        // CSR already orders the columns. At most K*(N*(N+1)+1)
        // switches can be complemented, so every shifted side still
        // fits below INF in magnitude.
        for r in &mut self.lines {
            let row = &mut self.terms[r.start as usize..r.end as usize];

            for t in &mut *row {
                let Term(j, a) = *t;

                if flip[usize::from(j)] {
                    if r.lo != -INF {
                        r.lo -= a;
                    }

                    if r.hi != INF {
                        r.hi -= a;
                    }

                    t.1 = -a;
                }
            }
            if normalize(row) < 0 {
                (r.lo, r.hi) = (-r.hi, -r.lo);
            }
        }

        let key = |r: &Line| &self.terms[r.start as usize..r.end as usize];
        self.lines.sort_unstable_by(|a, b| key(a).cmp(key(b)));
        self.lines.dedup_by(|a, b| {
            if key(a) != key(b) {
                return false;
            }
            b.lo = b.lo.max(a.lo);
            b.hi = b.hi.min(a.hi);
            true
        });

        self.lines.iter().all(|r| r.lo <= r.hi).then_some(())
    }

    pub(super) fn find(&self, wanted: &mut [Term]) -> Option<(i32, i32)> {
        wanted.sort_unstable();
        let sign = normalize(wanted);
        let i = self
            .lines
            .binary_search_by(|r| self.terms[r.start as usize..r.end as usize].cmp(wanted))
            .ok()?;

        let r = self.lines[i];
        Some(if sign > 0 {
            (r.lo, r.hi)
        } else {
            (-r.hi, -r.lo)
        })
    }

    pub(super) fn equals(&self, wanted: &mut [Term], rhs: i32) -> bool {
        self.find(wanted) == Some((rhs, rhs))
    }

    // A copy may have been attached to either end of a series
    // connection. An equality x = y permits replacing one term
    // in the expected balance. All other terms must still match.
    pub(super) fn balance(&self, wanted: &mut [Term], rhs: i32, joined: &[u64]) -> bool {
        if self.equals(wanted, rhs) {
            return true;
        }

        // Missing carrier balances are common at transfer points.
        // Skip the scan unless a substitution is possible.
        if rhs != 0
            || wanted
                .iter()
                .all(|&Term(j, _)| joined[usize::from(j) / 64] >> (j % 64) & 1 == 0)
        {
            return false;
        }

        let mut scratch = [Term(0, 0); 2 * super::N];
        let work = &mut scratch[..wanted.len()];

        for (row, b) in self.equalities() {
            let [Term(x, 1), Term(y, -1)] = *row else {
                continue;
            };

            if b != 0 {
                continue;
            }

            for (i, &Term(j, a)) in wanted.iter().enumerate() {
                let other = if j == x {
                    y
                } else if j == y {
                    x
                } else {
                    continue;
                };

                work.copy_from_slice(wanted);
                work[i] = Term(other, a);

                if self.equals(work, 0) {
                    return true;
                }
            }
        }
        false
    }

    pub(super) fn equalities(&self) -> impl Iterator<Item = (&[Term], i32)> {
        self.entries()
            .filter_map(|(row, lo, hi)| (lo == hi).then_some((row, lo)))
    }

    pub(super) fn entries(&self) -> impl Iterator<Item = (&[Term], i32, i32)> {
        self.lines
            .iter()
            .map(|r| (&self.terms[r.start as usize..r.end as usize], r.lo, r.hi))
    }

    pub(super) fn row(&self, i: usize) -> &[Term] {
        let r = self.lines[i];
        &self.terms[r.start as usize..r.end as usize]
    }

    pub(super) fn sides(&self) -> impl Iterator<Item = (&[Term], i32, i32)> {
        self.entries()
            .flat_map(|(row, lo, hi)| [(row, 1, hi), (row, -1, -lo)])
            .filter(|&(_, _, limit)| limit < INF)
    }

    pub(super) fn holds(&self, x: &[i64], den: i64) -> bool {
        self.lines.iter().all(|r| {
            let activity = self.terms[r.start as usize..r.end as usize]
                .iter()
                .map(|&Term(j, a)| i128::from(a) * i128::from(x[usize::from(j)]))
                .sum::<i128>();

            let den = i128::from(den);
            (r.lo == -INF || activity >= i128::from(r.lo) * den)
                && (r.hi == INF || activity <= i128::from(r.hi) * den)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn replace_a_balance_term_only_on_a_proved_identity() {
        for (sign, rhs, expected) in [(-1., 0., true), (1., 0., false), (-1., 2., false)] {
            let p = Problem::minimize(
                vec![0.; 4],
                Csr::from_triplets(
                    2,
                    4,
                    [
                        (0, 0, 2.),
                        (0, 1, 2. * sign),
                        (1, 1, -1.),
                        (1, 2, -1.),
                        (1, 3, 1.),
                    ],
                )
                .unwrap(),
                Bounds::equal_to(vec![rhs, 0.]).unwrap(),
                Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
            )
            .unwrap();
            let mut rows = Rows::new(&p).unwrap();
            rows.orient(&[false; 4]).unwrap();

            // The hint can only enable scanning. It proves nothing.
            let mut wanted = [Term(3, -1), Term(2, 1), Term(0, 1)];
            assert_eq!(rows.balance(&mut wanted, 0, &[u64::MAX]), expected);
            assert!(!rows.balance(&mut wanted, 1, &[u64::MAX]));
            let mut bad = [Term(3, 1), Term(2, 1), Term(0, 1)];
            assert!(!rows.balance(&mut bad, 0, &[u64::MAX]));
        }
    }
}
