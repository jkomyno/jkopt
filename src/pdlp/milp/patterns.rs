//! Replace interchangeable integer knapsacks by counts of maximal packings.
//! A partial list cannot certify a lower bound, so enumeration is all or nothing.

use super::{Bounds, Incumbent, Problem, candidate};
use crate::{Csr, Sense};

const TYPES: usize = 12;
const LIMIT: usize = 1 << 20;

type Pattern = [usize; TYPES];

struct Bin {
    switch: usize,
    columns: Pattern,
}

pub(super) struct Master {
    pub problem: Problem,
    bins: Vec<Bin>,
    demand: Vec<usize>,
    patterns: Vec<Pattern>,
}

fn positive(x: f64) -> Option<usize> {
    (x.fract() == 0. && (1. ..=LIMIT as f64).contains(&x)).then_some(x as usize)
}

impl Master {
    pub fn build(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let rows = p.row_bounds();
        let vars = p.var_bounds();

        if p.sense() != Sense::Minimize
            || ids.len() != n
            || !(4..=131072).contains(&n)
            || p.num_rows() > n
            || p.constraints().nnz() >= 2 * n
            || vars.lower().iter().any(|&x| x != 0.)
            || stop()
        {
            return None;
        }
        let mut seen = vec![false; n];

        for &j in ids {
            if std::mem::replace(&mut seen[j], true) {
                return None;
            }
        }

        let mut demand = Vec::new();

        let mut item = vec![None; n];
        let mut capacity_rows = Vec::new();

        for i in 0..p.num_rows() {
            if i % 256 == 0 && stop() {
                return None;
            }
            let (l, u) = (rows.lower()[i], rows.upper()[i]);

            if l == f64::NEG_INFINITY && u == 0. {
                capacity_rows.push(i);
                continue;
            }
            if demand.len() == TYPES || l != u {
                return None;
            }

            let (js, vs) = p.constraints().row(i);

            for (&j, &a) in js.iter().zip(vs) {
                if a != 1. || item[j as usize].replace(demand.len()).is_some() {
                    return None;
                }
            }
            demand.push(positive(l)?);
        }

        let types = demand.len();

        if types == 0 || capacity_rows.len() * (1 + types) != n {
            return None;
        }

        let mut bins = Vec::new();
        let mut shape = None;

        for i in capacity_rows {
            let (js, vs) = p.constraints().row(i);
            let mut bin = Bin {
                switch: n,
                columns: [n; TYPES],
            };

            let mut weights = [0; TYPES];
            let mut limits = [0; TYPES];
            let mut capacity = 0;

            if js.len() != types + 1 {
                return None;
            }
            for (&j, &a) in js.iter().zip(vs) {
                let j = j as usize;

                if !std::mem::take(&mut seen[j]) {
                    return None;
                }
                if let Some(k) = item[j] {
                    if p.objective()[j] != 0. || bin.columns[k] != n {
                        return None;
                    }
                    bin.columns[k] = j;
                    weights[k] = positive(a)?;
                    limits[k] = positive(vars.upper()[j])?;
                } else {
                    if p.objective()[j] != 1. || vars.upper()[j] != 1. || bin.switch != n {
                        return None;
                    }
                    bin.switch = j;
                    capacity = positive(-a)?;
                }
            }
            let signature = (capacity, weights, limits);

            if *shape.get_or_insert(signature) != signature {
                return None;
            }

            bins.push(bin);
        }

        let (capacity, weights, limits) = shape?;
        let patterns = enumerate(&weights[..types], &limits[..types], capacity, stop)?;
        let count = patterns.len();

        if count == 0 || count >= n {
            return None;
        }

        // Covering is sufficient. Remove surplus items after expanding
        // the packing, which can only decrease the capacity used.
        let entries = patterns.iter().enumerate().flat_map(|(j, pattern)| {
            (0..types)
                .filter(move |&i| pattern[i] > 0)
                .map(move |i| (i, j, pattern[i] as f64))
                .chain([(types, j, 1.)])
        });

        let mut lo = demand.iter().map(|&v| v as f64).collect::<Vec<_>>();
        lo.push(f64::NEG_INFINITY);
        let mut hi = vec![f64::INFINITY; types];
        hi.push(bins.len() as f64);
        let problem = Problem::minimize(
            vec![1.; count],
            Csr::from_triplets(types + 1, count, entries).ok()?,
            Bounds::new(lo, hi).ok()?,
            Bounds::new(vec![0.; count], vec![bins.len() as f64; count]).ok()?,
        )
        .ok()?
        .with_offset(p.offset())
        .ok()?;

        Some(Self {
            problem,
            bins,
            demand,
            patterns,
        })
    }

    pub fn expand(self, p: &Problem, ids: &[usize], counts: Incumbent) -> Option<Incumbent> {
        let mut x = vec![0.; p.num_vars()];
        let mut bins = self.bins.iter();
        let mut remaining = self.demand;

        for (pattern, count) in self.patterns.iter().zip(counts.x) {
            for _ in 0..count as usize {
                let bin = bins.next()?;
                x[bin.switch] = 1.;

                for (i, left) in remaining.iter_mut().enumerate() {
                    let used = pattern[i].min(*left);
                    *left -= used;
                    x[bin.columns[i]] = used as f64;
                }
            }
        }

        candidate(p, x, ids, 0.).filter(|pt| pt.objective == counts.objective)
    }
}

fn enumerate(
    weights: &[usize],
    limits: &[usize],
    capacity: usize,
    stop: impl Fn() -> bool,
) -> Option<Vec<Pattern>> {
    let mut out = Vec::new();
    let mut pattern = [0; TYPES];
    let mut left = capacity;

    // Advance the last type first, carrying only when another copy
    // would exceed the remaining space or the local upper bound.
    for step in 0..32768 {
        if step % 256 == 0 && stop() {
            return None;
        }

        let fits = |i: usize| weights[i] <= left && pattern[i] < limits[i];

        if !(0..weights.len()).any(fits) {
            if out.len() == 512 {
                return None;
            }
            out.push(pattern);
        }
        let mut i = weights.len();

        loop {
            i = i.checked_sub(1)?;

            if weights[i] <= left && pattern[i] < limits[i] {
                pattern[i] += 1;
                left -= weights[i];
                break;
            }
            left += weights[i] * pattern[i];
            pattern[i] = 0;

            if i == 0 {
                return Some(out);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MilpStatus, Settings, solve_milp};

    // Reverse the switches and interleave capacity and demand rows.
    fn instance(a: usize, b: usize, last: f64) -> Problem {
        let mut entries = vec![];

        for i in 0..3 {
            let row = [0, 2, 4][i];
            entries.extend([
                (row, 8 - i, if i == 2 { -last } else { -7. }),
                (row, 2 * i, 2.),
                (row, 2 * i + 1, 3.),
                (1, 2 * i, 1.),
                (3, 2 * i + 1, 1.),
            ]);
        }

        let inf = f64::NEG_INFINITY;
        Problem::minimize(
            vec![0., 0., 0., 0., 0., 0., 1., 1., 1.],
            Csr::from_triplets(5, 9, entries).unwrap(),
            Bounds::new(
                vec![inf, a as f64, inf, b as f64, inf],
                vec![0., a as f64, 0., b as f64, 0.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 9], vec![3., 2., 3., 2., 3., 2., 1., 1., 1.]).unwrap(),
        )
        .unwrap()
        .with_offset(0.25)
        .unwrap()
    }

    #[test]
    fn count_master_matches_every_small_demand_and_reconstructs_original_columns() {
        let ids = (0..9).rev().collect::<Vec<_>>();
        let mut best = [[usize::MAX; 7]; 10];
        let options: Vec<_> = (0..=3)
            .flat_map(|i| (0..=2).map(move |j| (i, j)))
            .filter(|&(i, j)| 2 * i + 3 * j <= 7)
            .collect();

        for &(i, j) in &options {
            for &(k, l) in &options {
                for &(m, n) in &options {
                    let cost = [i + j, k + l, m + n].iter().filter(|&&v| v > 0).count();
                    let slot = &mut best[i + k + m][j + l + n];
                    *slot = (*slot).min(cost);
                }
            }
        }

        for (a, row) in best.iter().enumerate().skip(1) {
            for (b, &optimum) in row.iter().enumerate().skip(1) {
                let p = instance(a, b, 7.);
                assert_eq!(Master::build(&p, &ids, || false).unwrap().patterns.len(), 3);
                let r = solve_milp(&p, &ids, Settings::default(), 100).unwrap();

                if optimum == usize::MAX {
                    assert_eq!(r.status, MilpStatus::Infeasible, "{a} {b} {r:?}");
                } else {
                    assert_eq!(r.status, MilpStatus::Optimal, "{a} {b} {r:?}");
                    let point = r.incumbent.unwrap();
                    assert_eq!(point.objective, optimum as f64 + 0.25);
                    assert_eq!(point.violation, 0.);
                    assert_eq!(point.x.len(), 9);
                }
            }
        }
    }

    #[test]
    fn differing_bins_and_incomplete_enumeration_do_not_supply_bounds() {
        let ids = (0..9).collect::<Vec<_>>();
        assert!(Master::build(&instance(2, 1, 6.), &ids, || false).is_none());
        assert!(Master::build(&instance(2, 1, 7.), &ids, || true).is_none());
        assert!(enumerate(&[1, 1], &[500, 500], 500, || false).is_none());
        let limited = solve_milp(&instance(2, 2, 7.), &ids, Settings::default(), 1).unwrap();
        assert!(limited.nodes <= 1 && limited.best_bound.is_none_or(|b| b <= 2.25));
    }
}
