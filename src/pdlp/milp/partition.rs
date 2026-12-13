//! Root pricing and exact cover for binary unit equalities.

mod separate;

pub(super) use separate::strengthen;

mod exchange;

pub(super) use exchange::improve;

mod queue;

pub(super) use queue::Queue;

mod reduce;

pub(super) use reduce::reduce;

use super::super::simplex::Simplex;
use super::{Incumbent, Problem, candidate};

// Keep costs exact, including fractional binary64 objectives. At most 1024
// columns occur in a cover. Reject inputs outside this fixed-point range.
const SCALE: f64 = (1_u128 << 64) as f64;

fn fixed(value: f64) -> Option<i128> {
    let scaled = value * SCALE;
    (value.abs() <= (1_u64 << 32) as f64 && scaled.fract() == 0.).then_some(scaled as i128)
}

#[derive(Clone, Copy)]
struct Column<const N: usize> {
    mask: [u128; N],
    price: i128,
    index: u32,
}

struct Search<const N: usize> {
    columns: Vec<Column<N>>,
    path: Vec<u32>,
    best: Vec<u32>,
    limit: i128,
    work: usize,
}

impl<const N: usize> Search<N> {
    fn pivot(columns: &[Column<N>], rows: [u128; N]) -> Option<(usize, u128)> {
        // In wide lists many affordable masks can concentrate on just
        // a few rows. Count incidences to branch on the scarcest row.
        if N == 1 && columns.len() > 32 {
            let mut counts = [0_u32; 128];

            for column in columns {
                let mut bits = column.mask[0];

                while bits != 0 {
                    counts[bits.trailing_zeros() as usize] += 1;
                    bits &= bits - 1;
                }
            }

            let mut bits = rows[0];
            let mut min = u32::MAX;
            let mut pivot = 0;

            while bits != 0 {
                let degree = counts[bits.trailing_zeros() as usize];

                if degree < min {
                    min = degree;
                    pivot = bits.isolate_lowest_one();
                }

                bits &= bits - 1;
            }
            return (min > 0).then_some((0, pivot));
        }

        let mut unseen = rows;
        let mut singles = rows;
        let mut last = (0, 0);

        for col in columns {
            for i in 0..N {
                singles[i] &= unseen[i] | !col.mask[i];
                let new = unseen[i] & col.mask[i];

                if new != 0 {
                    last = (i, new);
                    unseen[i] ^= new;
                }
            }
        }
        if unseen != [0; N] {
            return None;
        }

        // A singleton is forced. Otherwise branch on a row whose
        // cheapest possible completion is most expensive.
        let (word, pivot) = singles
            .into_iter()
            .enumerate()
            .find(|&(_, bits)| bits != 0)
            .unwrap_or(last);

        Some((word, pivot.isolate_lowest_one()))
    }

    // The slice from start to end contains all disjoint columns still
    // affordable, sorted by price. Reuse its tail as a stack of child lists.
    fn visit(
        &mut self,
        start: usize,
        rows: [u128; N],
        spent: i128,
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        if rows == [0; N] {
            self.limit = spent;
            self.best.clone_from(&self.path);
            return Some(());
        }

        let end = self.columns.len();
        self.work = self.work.checked_sub(end - start + 1)?;

        if stop() || self.path.len() == 128 {
            return None;
        }

        let Some((word, bit)) = Self::pivot(&self.columns[start..end], rows) else {
            return Some(());
        };

        for k in start..end {
            let col = self.columns[k];
            let cost = spent + col.price;

            if cost >= self.limit {
                break;
            }

            if col.mask[word] & bit == 0 {
                continue;
            }

            let left = core::array::from_fn(|i| rows[i] ^ col.mask[i]);

            if left != [0; N] {
                if stop() {
                    return None;
                }

                self.work = self.work.checked_sub(end - start)?;

                // Limit scratch storage even on deep, weakly coupled instances.
                if end + (end - start) > 16 * 1024 * 1024 / size_of::<Column<N>>() {
                    return None;
                }

                let mut available = [0; N];

                for j in start..end {
                    let other = self.columns[j];

                    if cost + other.price >= self.limit {
                        break;
                    }

                    if (0..N).all(|i| other.mask[i] & col.mask[i] == 0) {
                        for (bits, mask) in available.iter_mut().zip(other.mask) {
                            *bits |= mask;
                        }
                        self.columns.push(other);
                    }
                }

                if available != left {
                    self.columns.truncate(end);
                    continue;
                }
            }

            self.path.push(col.index);
            self.visit(end, left, cost, stop)?;
            self.path.pop();
            self.columns.truncate(end);
        }
        Some(())
    }
}

fn binary(p: &Problem, integers: &[usize]) -> bool {
    let m = p.num_rows();
    let n = p.num_vars();
    let vars = p.var_bounds();

    if !(1..=1024).contains(&m)
        || !(1..=131072).contains(&n)
        || integers.len() != n
        || vars.lower().iter().any(|&x| x != 0.)
        || vars.upper().iter().any(|&x| x != 1.)
    {
        return false;
    }

    let mut seen = vec![false; n];

    integers
        .iter()
        .all(|&j| !std::mem::replace(&mut seen[j], true))
}

pub(super) fn recognize(p: &Problem, integers: &[usize]) -> bool {
    let rows = p.row_bounds();
    rows.lower().iter().chain(rows.upper()).all(|&x| x == 1.)
        && p.constraints().values().iter().all(|&x| x == 1.)
        && binary(p, integers)
}

// Put unit equalities first so cuts and pair branches only use their
// incidences. The LP and its bound still include every side constraint.
pub(super) fn with_side_rows(p: &Problem, integers: &[usize]) -> Option<(Problem, usize)> {
    let n = p.num_vars();
    let m = p.num_rows();
    let rows = p.row_bounds();
    let a = p.constraints();

    // Nonbasic row activities are restored at their upper endpoint.
    // Allow equalities and upper inequalities, leaving ranges to simplex.
    if !binary(p, integers)
        || rows
            .lower()
            .iter()
            .zip(rows.upper())
            .any(|(&lo, &hi)| !hi.is_finite() || lo.is_finite() && lo != hi)
    {
        return None;
    }

    let mut covered = vec![false; n];
    let (mut order, side): (Vec<_>, Vec<_>) = (0..m).partition(|&i| {
        let (cols, vals) = a.row(i);

        if rows.lower()[i] != 1. || rows.upper()[i] != 1. || vals.iter().any(|&v| v != 1.) {
            return false;
        }

        for &j in cols {
            covered[j as usize] = true;
        }
        true
    });
    let units = order.len();

    if units <= 128 || side.is_empty() || covered.contains(&false) {
        return None;
    }
    order.extend(side);
    let mut ptr = vec![0];
    let mut cols = Vec::with_capacity(a.nnz());
    let mut values = Vec::with_capacity(a.nnz());

    for &i in &order {
        let (js, vs) = a.row(i);
        cols.extend_from_slice(js);
        values.extend_from_slice(vs);
        ptr.push(cols.len() as u32);
    }
    let matrix = crate::Csr::from_raw_parts(m, n, ptr, cols, values).ok()?;
    let reorder = |v: &[f64]| order.iter().map(|&i| v[i]).collect();
    let bounds = crate::Bounds::new(reorder(rows.lower()), reorder(rows.upper())).ok()?;
    let build = match p.sense() {
        crate::Sense::Minimize => Problem::minimize,
        crate::Sense::Maximize => Problem::maximize,
    };
    Some((
        build(
            p.objective().to_vec(),
            matrix,
            bounds,
            p.var_bounds().clone(),
        )
        .ok()?
        .with_offset(p.offset())
        .ok()?,
        units,
    ))
}

// Columns spanning consecutive rows are arcs between row boundaries.
// A shortest path tiles the rows. Other columns can improve on this
// restricted cover, so its cost can only supply a primal incumbent.
pub(super) fn intervals(p: &Problem, simplex: &Simplex) -> Option<Vec<f64>> {
    let m = p.num_rows();
    let mut cost = vec![f64::INFINITY; m + 1];

    let mut pred = vec![None; m + 1];
    cost[0] = 0.;

    for i in 0..m {
        if !cost[i].is_finite() {
            continue;
        }
        for &j in p.constraints().row(i).0 {
            let j = j as usize;
            let rows = simplex.column_rows(j);
            let end = i + rows.len();

            if rows[0] as usize != i || *rows.last()? as usize + 1 != end {
                continue;
            }
            let next = cost[i] + p.sense().sign() * p.objective()[j];

            if next < cost[end] {
                cost[end] = next;
                pred[end] = Some((i, j));
            }
        }
    }
    let mut end = m;

    let mut x = vec![0.; p.num_vars()];

    while end > 0 {
        let (i, j) = pred[end]?;
        x[j] = 1.;
        end = i;
    }
    Some(x)
}

pub(super) struct Trial {
    pub bound: f64,
    pub point: Option<Incumbent>,
}

pub(super) fn solve(
    p: &Problem,
    integers: &[usize],
    dual: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Trial> {
    let m = p.num_rows();

    if dual.len() != m || !recognize(p, integers) || stop() {
        return None;
    }

    if m <= 128 {
        price::<1>(p, integers, dual, stop)
    } else {
        price::<8>(p, integers, dual, stop)
    }
}

fn price<const N: usize>(
    p: &Problem,
    integers: &[usize],
    dual: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Trial> {
    let n = p.num_vars();
    let m = p.num_rows();
    let sign = p.sense().sign();
    let offset = fixed(sign * p.offset())?;

    let mut columns = vec![
        Column {
            mask: [0; N],
            price: 0,
            index: 0
        };
        n
    ];

    let mut magnitude = 0;

    for (j, col) in columns.iter_mut().enumerate() {
        col.index = j as u32;
        col.price = fixed(sign * p.objective()[j])?;
        magnitude = magnitude.max(col.price.abs());
    }

    let mut base = offset;

    for (i, &y) in dual.iter().enumerate() {
        // Prices need not be exact. Any finite row multipliers work.
        let price = fixed((y * SCALE).round() / SCALE)?;
        base += price;

        for &j in p.constraints().row(i).0 {
            let col = &mut columns[j as usize];
            col.mask[i / 128] |= 1 << (i % 128);
            col.price -= price;
        }
    }

    if columns.iter().any(|c| c.mask == [0; N]) {
        return None;
    }

    // At most one copy of a nonempty pattern can occur in a partition.
    if stop() {
        return None;
    }

    columns.sort_unstable_by_key(|c| (c.mask, c.price, c.index));
    columns.dedup_by_key(|c| c.mask);

    // An LP upper bound of one can leave a selected column with a
    // negative reduced cost. Lower one incident row price to repair it.
    let mut correction = vec![0_i128; m];

    for col in &columns {
        if col.price < 0 {
            let word = col.mask.iter().position(|&v| v != 0)?;
            let i = 128 * word + col.mask[word].trailing_zeros() as usize;
            correction[i] = correction[i].max(-col.price);
        }
    }

    base -= correction.iter().sum::<i128>();

    for col in &mut columns {
        for (i, mut bits) in col.mask.into_iter().enumerate() {
            while bits != 0 {
                col.price += correction[i * 128 + bits.trailing_zeros() as usize];
                bits &= bits - 1;
            }
        }
    }

    columns.sort_unstable_by_key(|c| (c.price, c.index));
    let mut search = Search {
        columns: Vec::new(),
        path: Vec::new(),
        best: Vec::new(),
        limit: 0,
        work: 100_000_000 / N,
    };

    // Below a strict radius every selected price must itself be smaller
    // than the radius. Only a completed pass can exclude an objective.
    let mut proved = 0;
    let mut radius = (magnitude.max((base - offset).abs()) / 256).max(1);
    let mut all = [0_u128; N];

    for i in 0..m {
        all[i / 128] |= 1 << (i % 128);
    }

    for _ in 0..8 {
        if stop() {
            break;
        }

        let end = columns.partition_point(|c| c.price < radius);
        search.columns.clear();
        search.columns.extend_from_slice(&columns[..end]);
        search.limit = radius;
        let complete = search.visit(0, all, 0, &stop).is_some();

        if complete {
            proved = search.limit;
        }
        if !complete || !search.best.is_empty() {
            break;
        }

        radius = radius.checked_mul(4)?;
    }

    let point = if search.best.is_empty() {
        None
    } else {
        let mut x = vec![0.; n];

        for j in search.best {
            x[j as usize] = 1.;
        }
        Some(candidate(p, x, integers, 0.)?)
    };

    let total = base + proved;
    let rounded = total as f64;
    let lower = if rounded as i128 > total {
        rounded.next_down()
    } else {
        rounded
    };
    Some(Trial {
        bound: lower / SCALE,
        point,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};
    use std::cell::Cell;

    fn model(m: usize, masks: &[u32], costs: Vec<f64>, maximize: bool) -> Problem {
        let n = costs.len();
        let entries = masks.iter().enumerate().flat_map(|(j, mask)| {
            (0..m)
                .filter(move |i| mask & (1 << (i % 3)) != 0)
                .map(move |i| (i, j, 1.))
        });

        let build = if maximize {
            Problem::maximize
        } else {
            Problem::minimize
        };
        build(
            costs,
            Csr::from_triplets(m, n, entries).unwrap(),
            Bounds::equal_to(vec![1.; m]).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap()
        .with_offset(0.25)
        .unwrap()
    }

    #[test]
    fn compare_with_subsets_under_arbitrary_prices_and_interruptions() {
        let mut seed = 427_u32;
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed >> 16
        };

        let integers = (0..9).collect::<Vec<_>>();

        for trial in 0..192 {
            let mut masks = vec![1, 2, 4];
            masks.extend((0..6).map(|_| 1 + next() % 7));
            let mut value = || (next() % 81) as f64 / 4. - 10.;
            let costs = (0..9).map(|_| value()).collect::<Vec<_>>();
            let dual = [value(), value(), value()];
            let p = model(3, &masks, costs, trial % 2 == 0);
            let sign = p.sense().sign();
            let mut optimum = f64::INFINITY;

            'subset: for subset in 0..512 {
                let mut used = 0;
                let mut cost = p.offset();

                for (j, &mask) in masks.iter().enumerate() {
                    if subset & (1 << j) != 0 {
                        if used & mask != 0 {
                            continue 'subset;
                        }
                        used |= mask;
                        cost += p.objective()[j];
                    }
                }
                if used == 7 {
                    optimum = optimum.min(sign * cost);
                }
            }

            let result = solve(&p, &integers, &dual, || false).unwrap();
            assert_eq!(result.bound, optimum, "trial {trial}");
            assert_eq!(sign * result.point.unwrap().objective, optimum);
            let calls = Cell::new(0);

            if let Some(partial) = solve(&p, &integers, &dual, || {
                calls.set(calls.get() + 1);
                calls.get() > trial % 27
            }) {
                assert!(partial.bound <= optimum);

                if let Some(point) = partial.point {
                    assert!(sign * point.objective >= optimum);
                }
            }
        }
    }

    #[test]
    fn a_wide_list_with_one_rare_row_needs_the_cheapest_complement() {
        // All nonempty subsets of the first six rows, then two ways to
        // cover the last row. One more column is necessary and sufficient.
        let patterns = (1_u128..64).chain([64, 65]);
        let mut search = Search {
            columns: patterns
                .enumerate()
                .map(|(j, mask)| Column {
                    mask: [mask],
                    price: 1,
                    index: j as u32,
                })
                .collect(),
            path: Vec::new(),
            best: Vec::new(),
            limit: 3,
            work: 10_000,
        };
        search.visit(0, [127], 0, &|| false).unwrap();
        assert_eq!(search.limit, 2);
        assert_eq!(search.best.len(), 2);
        search.best.clear();
        search.visit(0, [255], 0, &|| false).unwrap();
        assert!(search.best.is_empty());
    }

    #[test]
    fn repeated_rows_cross_word_boundaries_and_mixed_models_fall_back() {
        for m in [127, 128, 129, 1024] {
            let p = model(m, &[3, 5, 6, 1, 2, 4], vec![0., 0., 0., 2., 3., 1.], false);

            let y = vec![0.; m];
            let result = solve(&p, &[5, 4, 3, 2, 1, 0], &y, || false).unwrap();
            assert_eq!(result.bound, 1.25);
            assert_eq!(result.point.unwrap().objective, 1.25);
            assert!(solve(&p, &[1, 1, 2, 3, 4, 5], &y, || false).is_none());
        }

        for (mask, cost) in [(0, -1.), (1, 1e-30), (1, 1e20)] {
            let p = model(3, &[mask, 7], vec![cost, 1.], false);
            assert!(solve(&p, &[0, 1], &[0.; 3], || false).is_none());
        }
    }
}
