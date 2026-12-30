//! Zero-half cuts for binary covers. Each tight inequality can cancel
//! the odd coefficients of another. Aim to cancel the most fractional
//! columns first, since rounding them toward a bound costs the most.
//! The masks only select original rows. Rebuild the inequality with
//! integers and round its right hand side down after division by two.

use super::{Cut, Solver};

const WORDS: usize = 8;
const SIZE: usize = 64 * WORDS;
// Bound both the extra basis rows and the work spent looking for
// them. Ordinary mixed integer rounding can continue as long as
// the root relaxation is improving.
const KEEP: usize = 12;
pub(in crate::pdlp::milp) const ROUNDS: u64 = 6;

type Bits = [u64; WORDS];

#[derive(Clone, Copy)]
struct Pattern {
    columns: Bits,
    rows: Bits,
    odd: bool,
    slack: f64,
}

fn first(bits: &Bits) -> Option<usize> {
    let i = bits.iter().position(|&w| w != 0)?;
    Some(i * 64 + bits[i].trailing_zeros() as usize)
}

fn members(bits: Bits) -> impl Iterator<Item = usize> {
    bits.into_iter().enumerate().flat_map(|(i, mut word)| {
        std::iter::from_fn(move || {
            if word == 0 {
                return None;
            }
            let j = word.trailing_zeros() as usize;
            word &= word - 1;
            Some(64 * i + j)
        })
    })
}

impl Pattern {
    fn combine(&mut self, other: &Self) {
        self.odd ^= other.odd;
        self.slack += other.slack;

        for i in 0..WORDS {
            self.columns[i] ^= other.columns[i];
            self.rows[i] ^= other.rows[i];
        }
    }
}

struct Row {
    index: usize,
    sign: i32,
    rhs: i32,
}

struct Pool<'a> {
    p: &'a crate::Problem,
    x: &'a [f64],
    loss: Vec<f64>,
    rows: Vec<Row>,
    dense: Vec<i32>,
    selected: Vec<(f64, Bits, usize)>,
}

impl Pool<'_> {
    // At most 512 rows, with terms and sides of magnitude <= 2^20,
    // plus one binary bound per column. All sums fit in i32.
    fn build(&mut self, set: Bits) -> i32 {
        let mut rhs = 0;

        self.dense.fill(0);

        for k in members(set) {
            let row = &self.rows[k];
            rhs += row.rhs;
            let (cols, a) = self.p.constraints().row(row.index);

            for (&j, &v) in cols.iter().zip(a) {
                self.dense[j as usize] += row.sign * v as i32;
            }
        }

        // Add x <= 1 or -x <= 0 to make each odd coefficient even.
        for (c, &v) in self.dense.iter_mut().zip(self.x) {
            if *c & 1 != 0 {
                let upper = i32::from(v > 0.5);
                *c += 2 * upper - 1;
                rhs += upper;
            }

            *c /= 2;
        }

        rhs.div_euclid(2)
    }

    fn consider(&mut self, pat: &Pattern) {
        if !pat.odd || pat.slack >= 1. - 1e-6 {
            return;
        }
        let mut loss = pat.slack;

        for i in members(pat.columns) {
            loss += self.loss[i];

            if loss >= 1. - 1e-6 {
                return;
            }
        }

        if self.selected.iter().any(|&(_, set, _)| set == pat.rows) {
            return;
        }

        let b = self.build(pat.rows);
        let mut excess = -f64::from(b);
        let mut norm = 0.;
        let mut length = 0;

        for (&c, &v) in self.dense.iter().zip(self.x) {
            if c != 0 {
                length += 1;
                let a = f64::from(c);
                excess += a * v;
                norm += a * a;
            }
        }
        if norm == 0. || excess < 1e-6 {
            return;
        }
        let score = excess / norm.sqrt();
        let k = self.selected.partition_point(|&(s, _, _)| s >= score);

        if k < KEEP {
            if self.selected.len() == KEEP {
                self.selected.pop();
            }
            self.selected.insert(k, (score, pat.rows, length));
        }
    }

    fn scan(
        &mut self,
        patterns: &[Pattern],
        basis: &mut Vec<Pattern>,
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        let mut pivot = [usize::MAX; SIZE];

        basis.clear();

        let mut count = 0usize;

        for &row in patterns {
            if stop() {
                return None;
            }

            let mut r = row;

            while let Some(j) = first(&r.columns) {
                if r.slack >= 1. {
                    break;
                }
                if pivot[j] == usize::MAX {
                    pivot[j] = basis.len();
                    basis.push(r);
                    break;
                }

                count += 1;

                if count.is_multiple_of(32) && stop() {
                    return None;
                }

                r.combine(&basis[pivot[j]]);
                self.consider(&r);
            }
        }
        Some(())
    }

    fn cuts(mut self) -> Vec<Cut> {
        let mut cuts = Vec::with_capacity(self.selected.len());

        for (_, set, length) in std::mem::take(&mut self.selected) {
            let rhs = self.build(set);
            let mut js = Vec::with_capacity(length);
            let mut vs = Vec::with_capacity(length);

            for (j, &v) in self.dense.iter().enumerate() {
                if v != 0 {
                    js.push(j as u32);
                    vs.push(f64::from(v));
                }
            }
            cuts.push(((js, vs), f64::from(rhs)));
        }
        cuts
    }
}

pub(in crate::pdlp::milp) fn separate(
    solver: &mut Solver,
    ids: &[usize],
    x: &[f64],
    rows: usize,
    stop: impl Fn() -> bool,
) -> Option<()> {
    let p = solver.problem();
    let n = p.num_vars();

    if n > 20000 || rows > 4096 || stop() {
        return None;
    }

    let vars = p.var_bounds();

    let mut at = vec![u16::MAX; n];
    let mut fraction = Vec::with_capacity(SIZE);

    for &j in ids {
        if vars.lower()[j] < 0. || vars.upper()[j] > 1. {
            return None;
        }
        at[j] = SIZE as u16;
        let distance = x[j].min(1. - x[j]);

        if distance > 1e-7 {
            if fraction.len() == SIZE {
                return None;
            }
            fraction.push((distance, j));
        }
    }

    fraction.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
    let mut loss = Vec::with_capacity(fraction.len());

    for (i, (v, j)) in fraction.into_iter().enumerate() {
        at[j] = i as u16;
        loss.push(v);
    }

    if loss.len() < 2 {
        return None;
    }

    let mut patterns = Vec::with_capacity(rows.min(SIZE));
    let mut source = Vec::with_capacity(rows.min(SIZE));
    let bounds = p.row_bounds();
    let matrix = p.constraints();

    for i in 0..rows {
        if i.is_multiple_of(64) && stop() {
            return None;
        }

        if source.len() == SIZE {
            break;
        }

        let (cols, vs) = matrix.row(i);

        if cols.iter().any(|&j| at[j as usize] == u16::MAX) || !vs.iter().copied().all(super::small)
        {
            continue;
        }

        let ax = matrix.row_dot(i, x);
        let (lo, hi) = (bounds.lower()[i], bounds.upper()[i]);
        let (slack, sign, b) = if hi - ax <= ax - lo {
            (hi - ax, 1, hi)
        } else {
            (ax - lo, -1, -lo)
        };

        if slack >= 1. || !super::small(b) {
            continue;
        }

        let mut columns = [0; WORDS];
        let mut odd = b as i32 & 1 != 0;

        for (&j, &v) in cols.iter().zip(vs) {
            if v as i32 & 1 == 0 {
                continue;
            }

            let j = j as usize;
            odd ^= x[j] > 0.5;
            let k = usize::from(at[j]);

            if k < SIZE {
                columns[k / 64] |= 1 << (k % 64);
            }
        }
        if first(&columns).is_none() {
            continue;
        }

        let k = source.len();
        source.push(Row {
            index: i,
            sign,
            rhs: b as i32,
        });

        let mut mask = [0; WORDS];
        mask[k / 64] = 1 << (k % 64);
        patterns.push(Pattern {
            rows: mask,
            columns,
            slack: slack.max(0.),
            odd,
        });
    }

    if patterns.len() < 2 {
        return None;
    }
    let mut basis = Vec::with_capacity(patterns.len().min(loss.len()));
    let mut pool = Pool {
        p,
        x,
        loss,
        rows: source,
        dense: vec![0; n],
        selected: Vec::with_capacity(KEEP),
    };

    let width = |r: &Pattern| r.columns.iter().map(|w| w.count_ones()).sum::<u32>();
    pool.scan(&patterns, &mut basis, &stop)?;
    patterns.sort_unstable_by(|a, b| {
        a.slack
            .total_cmp(&b.slack)
            .then_with(|| width(a).cmp(&width(b)))
    });
    pool.scan(&patterns, &mut basis, &stop)?;
    patterns.sort_unstable_by_key(|r| std::cmp::Reverse(width(r)));
    pool.scan(&patterns, &mut basis, &stop)?;

    if stop() {
        return None;
    }

    super::super::partition::append_many(solver, pool.cuts())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Problem, Settings};

    #[test]
    fn zero_half_cuts_preserve_all_literal_choices_and_negative_sides() {
        for n in [3, 5, 7] {
            let ids: Vec<_> = (0..n).collect();

            for mask in 0..1usize << n {
                let flip = |j: usize| (mask >> j) & 1 != 0;
                let mut triples = Vec::new();

                let mut low = vec![f64::NEG_INFINITY; n];

                let mut high = vec![f64::INFINITY; n];

                for i in 0..n {
                    let mut side = 1.;
                    let scale = if i % 2 == 0 { 1. } else { -1. };

                    for j in [i, (i + 1) % n] {
                        side -= f64::from(flip(j));
                        triples.push((i, j, if flip(j) { -scale } else { scale }));
                    }
                    if scale > 0. {
                        high[i] = side;
                    } else {
                        low[i] = -side;
                    }
                }

                let p = Problem::maximize(
                    (0..n).map(|j| if flip(j) { -1. } else { 1. }).collect(),
                    Csr::from_triplets(n, n, triples).unwrap(),
                    Bounds::new(low, high).unwrap(),
                    Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
                )
                .unwrap();
                let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
                let root = solver.solve();
                let shift = f64::from(mask.count_ones());
                assert_eq!(root.objective + shift, n as f64 / 2.);
                assert!(separate(&mut solver, &ids, &root.x, n, || true).is_none());
                separate(&mut solver, &ids, &root.x, n, || false).unwrap();
                let q = solver.problem();

                for m in 0..1usize << n {
                    let x: Vec<_> = (0..n).map(|j| ((m >> j) & 1) as f64).collect();
                    let valid = |p: &Problem| {
                        (0..p.num_rows()).all(|i| {
                            let v = p.constraints().row_dot(i, &x);
                            v <= p.row_bounds().upper()[i] && v >= p.row_bounds().lower()[i]
                        })
                    };
                    assert_eq!(valid(&p), valid(q));
                }
                assert_eq!(solver.solve().objective + shift, (n / 2) as f64);
            }
        }
    }

    #[test]
    fn continuous_columns_are_never_rounded() {
        let p = Problem::maximize(
            vec![1.; 3],
            Csr::from_triplets(
                3,
                3,
                (0..3).flat_map(|j| [(j, j, 1.), (j, (j + 1) % 3, 1.)]),
            )
            .unwrap(),
            Bounds::at_most(vec![1.; 3]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert!(separate(&mut solver, &[0, 2], &root.x, 3, || false).is_none());
    }
}
