//! Order a binary cover with a spending limit by marginal price and
//! incidence. A cost may be direct or carried by a bounded total. Put
//! every bit at its cheaper endpoint first. This makes LP ties less
//! sensitive to arbitrary names, signed units and reversed decisions.

use super::super::rounding::product;
use super::{Bounds, Problem, reduce};
use crate::{Csr, Sense};

pub(in crate::pdlp::milp) struct Ordered {
    pub problem: Problem,
    pub ids: Vec<usize>,
    columns: Vec<usize>,
    reverse: Vec<bool>,
    projection: Option<(Problem, reduce::Reduced)>,
    repriced: bool,
}

struct Row {
    i: usize,
    // Side and multiplier for the upper inequality.
    sign: i32,
    rhs: i64,
    lower: Option<i64>,
    start: usize,
    end: usize,
}

impl Ordered {
    pub fn minimum(&self, stop: impl Fn() -> bool) -> Option<crate::Incumbent> {
        let x = super::frontier::minimize(&self.problem, self.ids.len(), &stop)?;
        crate::pdlp::milp::candidate(&self.problem, x, &self.ids, 0.)
    }

    pub fn expand(self, mut point: Vec<f64>, cost: &mut f64) -> Vec<f64> {
        // The last column equals an integer sum on every binary
        // assignment. The original prices can amplify a tiny error
        // in that sum. Postsolve checks the
        // original equation, objective and distance to the bound.
        if self.repriced {
            let j = self.ids.len();
            point[j] = point[j].round();
            *cost = super::super::point_objective(&self.problem, &point);
        }
        let mut x = vec![0.; point.len()];

        for (j, v) in self.columns.into_iter().zip(point) {
            x[j] = if self.reverse[j] { 1. - v } else { v };
        }
        if let Some((p, reduced)) = self.projection {
            reduced.expand_at(&p, x, Some(cost))
        } else {
            x
        }
    }

    pub fn build(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Self> {
        let n = ids.len();

        if !(8..=20000).contains(&n)
            || p.num_rows() > 4096
            || !(2 * n..=500_000).contains(&p.constraints().nnz())
            || p.quadratic().is_some()
            || !p.cones().is_empty()
            || (0..p.num_rows())
                // The price row and the quota must both span the
                // switches even before private columns are removed.
                .filter(|&i| {
                    let cols = p.constraints().row(i).0;
                    cols.len() == p.num_vars()
                        || cols.len() >= n
                            && ids.iter().all(|&j| cols.binary_search(&(j as u32)).is_ok())
                })
                .take(2)
                .count()
                < 2
            || !matches!(p.objective().iter().filter(|&&c| c != 0.).count(), k if k == 1 || k == n || k == n + 1 && k == p.num_vars())
            || ids
                .iter()
                .any(|&j| p.var_bounds().lower()[j] != 0. || p.var_bounds().upper()[j] != 1.)
            || stop()
        {
            return None;
        }
        // A cover can retain at most one continuous total. Every
        // other continuous column needs a private equality. Even
        // after joining split rows each equality consumes two
        // different finite sides of the input.
        let needed = p.num_vars().saturating_sub(n + 1);
        let rows = p.row_bounds();

        if needed > 0
            && rows
                .lower()
                .iter()
                .chain(rows.upper())
                .filter(|x| x.is_finite())
                .take(2 * needed)
                .count()
                < 2 * needed
        {
            return None;
        }

        let normal = super::restore(p, &stop);

        // Joining the two sides of an equation can reveal a private
        // total or other removable continuous columns.
        if let Some(source) = normal.as_ref()
            && source.num_vars() > n
            && let Some(reduced) = reduce::project(source, ids, &stop)
        {
            let mut answer = Self::read(&reduced.problem, &reduced.integers, &stop)?;
            answer.projection = Some((normal?, reduced));
            Some(answer)
        } else {
            Self::read(normal.as_ref().unwrap_or(p), ids, &stop)
        }
    }

    fn read(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Self> {
        let prices = Prices::read(p, ids, stop)?;
        let mut rows = prices.rows(p, ids.len(), stop)?;
        let columns = rows.order(p, ids, &prices);

        if stop() {
            return None;
        }

        let (matrix, sides) = rows.matrix(p, &columns, &prices)?;
        let reverse = prices.reverse;
        let c = p.objective();
        let (cost, offset) = if prices.weight != 0. {
            let rhs = p.row_bounds().lower()[prices.price_row];
            let offset = reduce::shifted(p.offset(), std::iter::once([-prices.weight, rhs]))?;

            let mut cost = vec![0.; columns.len()];
            cost[ids.len()] = p.sense().sign();
            (cost, offset)
        } else {
            let offset = reduce::shifted(
                p.offset(),
                ids.iter().filter(|&&j| reverse[j]).map(|&j| [1., -c[j]]),
            )?;

            let cost = columns
                .iter()
                .map(|&j| if reverse[j] { -c[j] } else { c[j] })
                .collect();
            (cost, offset)
        };

        let reorder = |v: &[f64]| columns.iter().map(|&j| v[j]).collect();
        let build = match p.sense() {
            Sense::Minimize => Problem::minimize,
            Sense::Maximize => Problem::maximize,
        };

        let problem = build(
            cost,
            matrix,
            sides,
            Bounds::new(
                reorder(p.var_bounds().lower()),
                reorder(p.var_bounds().upper()),
            )
            .ok()?,
        )
        .ok()?
        .with_offset(offset)
        .ok()?;
        Some(Self {
            problem,
            ids: (0..ids.len()).collect(),
            columns,
            reverse,
            projection: None,
            repriced: prices.weight != 0.,
        })
    }
}

struct Prices {
    account: Option<usize>,
    price_row: usize,
    weight: f64,
    costs: Vec<i32>,
    reverse: Vec<bool>,
}

impl Prices {
    fn read(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Self> {
        let n = ids.len();
        let size = p.num_vars();
        let a = p.constraints();
        let sides = p.row_bounds();
        let c = p.objective();
        let sign = p.sense().sign();

        if size > n + 1 || stop() {
            return None;
        }

        let mut prices = vec![0i32; size];
        let account = if size == n {
            None
        } else {
            // The account can itself have zero cost after a
            // transfer. Mark the switches in the price workspace.
            for &j in ids {
                prices[j] = 1;
            }

            let j = prices.iter().position(|&v| v == 0)?;

            if !p.var_bounds().upper()[j].is_finite() {
                return None;
            }
            Some(j)
        };

        // One dense price row and a cardinality requirement spanning
        // all choices. Other rows may contain implications or covers.
        let price_row = (0..p.num_rows()).find(|&i| {
            let (cols, vs) = a.row(i);
            cols.len() == size
                && if let Some(j) = account {
                    sides.lower()[i] == sides.upper()[i] && vs[j].abs() == 1.
                } else {
                    vs.iter()
                        .zip(c)
                        .all(|(&v, &price)| v == price || v == -price)
                }
        })?;

        let source = a.row(price_row).1;
        // The signed unit coefficient of the account determines
        // the only equality multiplier that can restore unit cost.
        let weight = match account {
            Some(k) => reduce::shift(c[k], sign)? * source[k],
            None => 0.,
        };

        for &j in ids {
            let price = if let Some(k) = account {
                if reduce::exact(product(weight, source[j]))? != c[j] {
                    return None;
                }
                -source[j] * source[k]
            } else {
                sign * c[j]
            };

            if price.fract() != 0. || !(1. ..=65535.).contains(&price.abs()) {
                return None;
            }
            prices[j] = price as i32;
        }

        let reverse: Vec<_> = prices.iter().map(|&v| v < 0).collect();

        Some(Self {
            account,
            price_row,
            weight,
            costs: prices,
            reverse,
        })
    }

    fn rows(&self, p: &Problem, n: usize, stop: &impl Fn() -> bool) -> Option<Rows> {
        let a = p.constraints();
        let sides = p.row_bounds();
        let price_row = self.price_row;
        let account = self.account;
        let reverse = &self.reverse;
        let prices = &self.costs;
        let mut rows = Vec::with_capacity(p.num_rows());
        let mut keys = Vec::with_capacity(a.nnz());
        let mut target = None;
        let mut quota = false;
        let mut mixed = false;

        for i in 0..p.num_rows() {
            if i.is_multiple_of(128) && stop() {
                return None;
            }
            let (cols, vs) = a.row(i);
            let mut shift = 0.;
            let mut min = 0.;
            let mut max = 0.;
            let mut unit = true;

            for (&j, &v) in cols.iter().zip(vs) {
                let j = j as usize;

                if v.fract() != 0. || v.abs() > 65535. || (Some(j) == account && i != price_row) {
                    return None;
                }
                if reverse[j] {
                    shift += v;
                }
                let w = if reverse[j] { -v } else { v };
                min += w.min(0.);
                max += w.max(0.);
                unit &= w == 1. || w == -1.;
            }
            let lo = reduce::shift(sides.lower()[i], shift)?;
            let hi = reduce::shift(sides.upper()[i], shift)?;

            if i == price_row
                && let Some(j) = account
            {
                let sense = -vs[j];

                if lo.fract() != 0. || lo.abs() > (1u64 << 50) as f64 {
                    return None;
                }
                target = Some(Row {
                    i,
                    sign: sense as i32,
                    rhs: (sense * lo) as i64,
                    lower: Some((sense * lo) as i64),
                    start: 0,
                    end: 0,
                });
                continue;
            }

            // Every term outside the account equation is integral on
            // binary assignments. A scaled row can still have fractional
            // endpoints even after the coefficients share a unit.
            let (lo, hi) = (lo.ceil(), hi.floor());

            if lo > hi {
                return None;
            }

            // Keep both nonredundant sides in a single row. When
            // both are active, prefer the side with smaller signed
            // right hand side and break ties with the box interval.
            let (orientation, rhs, lower) = match (lo > min, hi < max) {
                (true, false) => (-1, -lo, None),
                (false, true) => (1, hi, None),
                (false, false) => continue,
                (true, true) if -lo < hi || (-lo == hi && -min > max) => (-1, -lo, Some(-hi)),
                (true, true) => (1, hi, Some(lo)),
            };

            let invalid = |v: f64| v.fract() != 0. || v.abs() > (1u64 << 50) as f64;

            if invalid(rhs) || lower.is_some_and(invalid) {
                return None;
            }

            let mut row = Row {
                i,
                sign: orientation,
                rhs: rhs as i64,
                lower: lower.map(|v| v as i64),
                start: keys.len(),
                end: keys.len(),
            };

            if i == price_row {
                target = Some(row);
                continue;
            }

            quota |= unit && cols.len() == n && ((min == 0. && lo > 0.) || (max == 0. && hi < 0.));
            mixed |= min < 0. && max > 0.;
            keys.extend(
                cols.iter().zip(vs).map(|(&j, &v)| {
                    i64::from(prices[j as usize]) * v as i64 * i64::from(orientation)
                }),
            );
            row.end = keys.len();
            keys[row.start..].sort_unstable();
            rows.push(row);
        }

        if !quota || !mixed || stop() {
            return None;
        }

        Some(Rows {
            rows,
            target: target?,
            keys,
        })
    }
}

struct Rows {
    rows: Vec<Row>,
    target: Row,
    keys: Vec<i64>,
}

impl Row {
    fn key<'a>(&self, keys: &'a [i64]) -> (usize, i64, Option<i64>, &'a [i64]) {
        (
            self.end - self.start,
            self.rhs,
            self.lower,
            &keys[self.start..self.end],
        )
    }
}

impl Rows {
    fn order(&mut self, p: &Problem, ids: &[usize], prices: &Prices) -> Vec<usize> {
        let a = p.constraints();
        let size = p.num_vars();
        let keys = &self.keys;
        let rows = &mut self.rows;
        // Refine price ties by sorting the multisets of signed costs
        // in incident constraints. Equal signatures share a rank.
        let key = |r: &Row| r.key(keys);
        rows.sort_unstable_by(|a, b| key(a).cmp(&key(b)));
        let mut edges = Vec::with_capacity(keys.len());
        let mut rank = 0;

        for (k, r) in rows.iter().enumerate() {
            if k > 0 && key(r) != key(&rows[k - 1]) {
                rank += 1;
            }
            let (cols, vs) = a.row(r.i);
            edges.extend(cols.iter().zip(vs).map(|(&j, &v)| {
                let w = if prices.reverse[j as usize] { -v } else { v };
                (j, r.sign * w as i32, rank)
            }));
        }

        edges.sort_unstable();
        let mut offsets = vec![0usize; size + 1];

        for &(j, _, _) in &edges {
            offsets[j as usize + 1] += 1;
        }
        for j in 0..size {
            offsets[j + 1] += offsets[j];
        }
        let mut columns = Vec::with_capacity(size);
        columns.extend_from_slice(ids);
        let links = |j: usize| &edges[offsets[j]..offsets[j + 1]];
        columns.sort_unstable_by(|&j, &k| {
            prices.costs[j]
                .abs()
                .cmp(&prices.costs[k].abs())
                .then_with(|| {
                    links(j)
                        .iter()
                        .map(|&(_, v, r)| (v, r))
                        .cmp(links(k).iter().map(|&(_, v, r)| (v, r)))
                })
        });

        if let Some(j) = prices.account {
            columns.push(j);
        }
        columns
    }

    fn matrix(self, p: &Problem, columns: &[usize], prices: &Prices) -> Option<(Csr<f64>, Bounds)> {
        let Self {
            mut rows,
            mut target,
            keys,
        } = self;

        let a = p.constraints();
        let size = p.num_vars();
        let mut index = vec![0u32; size];

        for (i, &j) in columns.iter().enumerate() {
            index[j] = i as u32;
        }

        // Use the final column positions to break row ties and to
        // write the matrix directly without duplicate detection.
        target.start = keys.len();
        target.end = target.start + a.row(target.i).0.len();

        let mut entries = vec![(0u32, 0i32); target.end];

        for row in rows.iter().chain([&target]) {
            let (cols, vs) = a.row(row.i);
            let block = &mut entries[row.start..row.end];

            for (slot, (&j, &v)) in block.iter_mut().zip(cols.iter().zip(vs)) {
                let j = j as usize;
                let v = v as i32 * row.sign;
                *slot = (index[j], if prices.reverse[j] { -v } else { v });
            }

            block.sort_unstable_by_key(|&(j, _)| j);
        }

        let support = |r: &Row| &entries[r.start..r.end];

        for same in rows.chunk_by_mut(|a, b| a.key(&keys) == b.key(&keys)) {
            same.sort_unstable_by(|a, b| support(a).cmp(support(b)));
        }

        drop(keys);

        rows.push(target);
        let mut lower = Vec::with_capacity(rows.len());
        let mut upper = Vec::with_capacity(rows.len());
        let mut ptr = Vec::with_capacity(rows.len() + 1);
        let mut cols = Vec::with_capacity(entries.len());
        let mut values = Vec::with_capacity(entries.len());

        ptr.push(0);

        for r in &rows {
            let factor = if r.rhs < 0 && r.lower.is_none() {
                -1.
            } else {
                1.
            };

            let side = r.rhs as f64 * factor;

            if factor > 0. {
                lower.push(r.lower.map_or(f64::NEG_INFINITY, |v| v as f64));
                upper.push(side);
            } else {
                lower.push(side);
                upper.push(f64::INFINITY);
            }
            for &(j, v) in support(r) {
                cols.push(j);
                values.push(f64::from(v) * factor);
            }
            ptr.push(cols.len() as u32);
        }
        let matrix = Csr::from_raw_parts(rows.len(), size, ptr, cols, values).ok()?;
        Some((matrix, Bounds::new(lower, upper).ok()?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::candidate;

    const PRICE: [f64; 8] = [3., 5., 4., 11., 7., 5., 9., 10.];

    // Reverse selected bits, move the total, scale and permute rows.
    fn example(mask: usize, total: bool, maximize: bool) -> (Problem, Vec<usize>) {
        let size = 8 + usize::from(total);
        let sign = if maximize { -1. } else { 1. };
        let swap = |j: usize| mask & (1usize << j) != 0;
        let index = |j: usize| (j * 3 + mask) % size;
        // A cyclic shift works at both widths, including nine.
        let index = |j: usize| if total { (j + mask) % size } else { index(j) };

        let mut fees = vec![0.; size];
        let mut constant = 13.;

        let mut upper = vec![1.; size];

        if total {
            fees[index(8)] = sign;
            upper[index(8)] = 24.;
        } else {
            for (j, &fee) in PRICE.iter().enumerate() {
                fees[index(j)] = if swap(j) { -sign * fee } else { sign * fee };

                if swap(j) {
                    constant += sign * fee;
                }
            }
        }
        let rows = [
            ([1.; 8], 3., if mask & 1 == 0 { 8. } else { 5. }),
            ([1., -1., 1., 0., 0., 0., 0., 0.], -1., 1.),
            ([-2., 0., 0., 0., -1., 0., -1., 0.], -4., -1.),
            ([0., 0., 0., 1., 1., -1., 0., 0.], f64::NEG_INFINITY, 1.),
            (PRICE, 0., if total { 0. } else { 24. }),
        ];

        let mut lo = vec![0.; rows.len()];
        let mut hi = lo.clone();
        let mut entries = Vec::new();

        for (i, (a, low, high)) in rows.into_iter().enumerate() {
            let r = (i + mask) % rows.len();
            let scale = if (mask + i).is_multiple_of(2) {
                3.
            } else {
                -0.5
            };

            let mut shift = 0.;

            for (j, v) in a.into_iter().enumerate() {
                if swap(j) {
                    shift += v;
                }
                entries.push((r, index(j), scale * if swap(j) { -v } else { v }));
            }
            if total && i + 1 == rows.len() {
                entries.push((r, index(8), -scale));
            }

            lo[r] = scale * (low - shift);
            hi[r] = scale * (high - shift);

            if scale < 0. {
                std::mem::swap(&mut lo[r], &mut hi[r]);
            }
        }

        let build = if maximize {
            Problem::maximize
        } else {
            Problem::minimize
        };

        let p = build(
            fees,
            Csr::from_triplets(rows.len(), size, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; size], upper).unwrap(),
        )
        .unwrap()
        .with_offset(constant)
        .unwrap();

        (p, (0..8).map(index).collect())
    }

    fn check_views(p: &Problem, ids: &[usize], mask: usize, total: bool) {
        assert!(Ordered::build(p, ids, || true).is_none());
        let order = Ordered::build(p, ids, || false).unwrap();

        let sign = p.sense().sign();
        let mut best = f64::INFINITY;

        for choice in 0..256 {
            let mut x = vec![0.; p.num_vars()];
            let mut bill = 0.;

            for (j, &col) in ids.iter().enumerate() {
                let on = (choice >> j) & 1;
                bill += PRICE[j] * on as f64;
                x[col] = (on ^ ((mask >> j) & 1)) as f64;
            }

            if total {
                let z = (0..x.len()).find(|j| !ids.contains(j)).unwrap();
                x[z] = bill;
            }

            let view = order
                .columns
                .iter()
                .map(|&j| {
                    let col = order.projection.as_ref().map_or(j, |(_, r)| r.columns[j]);

                    if order.reverse[j] {
                        1. - x[col]
                    } else {
                        x[col]
                    }
                })
                .collect();

            let a = candidate(p, x, ids, 0.);
            if let Some(point) = &a {
                best = best.min(sign * point.objective);
            }

            let b = candidate(&order.problem, view, &order.ids, 0.);
            assert_eq!(a.map(|v| v.objective), b.map(|v| v.objective));
        }

        assert!(order.minimum(|| true).is_none());
        let point = order.minimum(|| false).unwrap();
        let mut cost = point.objective;
        let original = order.expand(point.x, &mut cost);
        let restored = candidate(p, original, ids, 0.).unwrap();
        assert_eq!(sign * restored.objective, best);
    }

    #[test]
    fn reordering_preserves_every_subset_under_signed_equations() {
        for total in [false, true] {
            for maximize in [false, true] {
                for mask in [0, 1, 7, 93, 169, 255] {
                    let (p, ids) = example(mask, total, maximize);
                    check_views(&p, &ids, mask, total);
                }
            }
        }
    }

    #[test]
    fn only_a_common_exact_charge_can_move_back_to_the_account() {
        for maximize in [false, true] {
            for mask in [0, 1, 7, 93, 169, 255] {
                let (p, ids) = example(mask, true, maximize);

                for weight in [-2., -0.5, 0.125, 1., 2.] {
                    let mut q = super::super::reprice(&p, |_| weight);
                    check_views(&q, &ids, mask, true);
                    let mut c = q.objective().to_vec();
                    c[ids[0]] = c[ids[0]].next_up();
                    q.set_objective(c).unwrap();
                    assert!(Ordered::build(&q, &ids, || false).is_none());
                }
            }
        }
    }

    #[test]
    fn an_approximate_account_is_integral_on_reconstruction() {
        let (p, ids) = example(93, true, false);
        let q = super::super::reprice(&p, |_| 2.);
        // Bypass the optional projection so this test always
        // exercises the retained account as well.
        let normal = super::super::restore(&q, || false).unwrap();
        let order = Ordered::read(&normal, &ids, &|| false).unwrap();
        assert!(order.repriced);
        let point = order.minimum(|| false).unwrap();
        let mut x = point.x;
        x[ids.len()] = x[ids.len()].next_down();
        let mut cost = order.problem.objective_value(&x);
        let x = order.expand(x, &mut cost);
        let lifted = candidate(&q, x, &ids, 0.).unwrap();
        assert_eq!(lifted.objective, point.objective);
        assert_eq!(cost, point.objective);
    }

    #[test]
    fn integer_activities_round_both_sides_inward() {
        for total in [false, true] {
            for mask in [0, 1, 7, 93, 169, 255] {
                let (mut p, ids) = example(mask, total, false);
                let mut lo = p.row_bounds().lower().to_vec();
                let mut hi = p.row_bounds().upper().to_vec();
                // The second row has coefficients of magnitude 3 or
                // 1/2. Keep the middle of its three integer levels.
                let i = (mask + 1) % p.num_rows();
                let mid = (lo[i] + hi[i]) * 0.5;
                let unit = (hi[i] - lo[i]) * 0.5;
                lo[i] = mid - 0.5 * unit;
                hi[i] = mid + 0.5 * unit;
                p.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
                check_views(&p, &ids, mask, total);
            }
        }
    }

    #[test]
    fn fractional_prices_or_unrecognized_count_rows_fall_back() {
        let (mut p, ids) = example(0, false, false);
        let (lo, mut hi) = (
            p.row_bounds().lower().to_vec(),
            p.row_bounds().upper().to_vec(),
        );
        hi[0] = 15.25;
        p.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
        assert!(Ordered::build(&p, &ids, || false).is_none());
        let (mut p, ids) = example(0, false, false);
        let mut prices = p.objective().to_vec();
        prices[0] += 0.5;
        p.set_objective(prices).unwrap();
        assert!(Ordered::build(&p, &ids, || false).is_none());
    }
}
