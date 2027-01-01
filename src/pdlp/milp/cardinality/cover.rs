//! Minimum cardinality binary covers. Complement the switches that
//! lower cost and cap each contribution at the amount required.
//! To beat a cover of size s, it suffices to test size s - 1. Adding
//! switches preserves every retained requirement, so even a smaller
//! solution could be padded to this size. Check the original rows on
//! the final point, including any upper limits omitted in this test.

use super::super::{Incumbent, Problem, binary, candidate, units};

mod propose;

#[cfg(test)]
mod tests;

const WIDTH: usize = 256;
const ROWS: usize = 1024;
const TERMS: usize = 32768;

type Set = [bool; WIDTH];
type Term = (u8, u16);

// There are at most 2^15 terms. Each weight is below 2^16 and a
// demand never exceeds the sum of its weights. Prices up to 2^25
// keep all exact sums below 2^56, including the cost of all columns.
const PRICE_LIMIT: i64 = 1 << 25;
const INITIAL: f64 = (1 << 20) as f64;

#[derive(Default, Clone, Copy)]
struct Row<'a> {
    terms: &'a [Term],
    demand: i64,
    weight: f64,
    price: i64,
    change: f64,
}

impl Row<'_> {
    fn missing(&self, bits: &Set) -> i64 {
        let mut need = self.demand;

        for &(j, w) in self.terms {
            if bits[j as usize] {
                need -= i64::from(w);
            }
        }
        need
    }
}

// Use the gain still available in each row. A unit matters more
// when there are few alternatives left to supply it.
fn greedy(rows: &[Row<'_>], n: usize, stop: &impl Fn() -> bool) -> Option<(Set, usize)> {
    let mut x = [false; WIDTH];
    let mut order = [0; WIDTH];

    for k in 0..=n {
        if stop() {
            return None;
        }

        let mut scores = [0f64; WIDTH];
        let mut done = true;

        for row in rows {
            let need = row.missing(&x);

            if need <= 0 {
                continue;
            }

            done = false;

            let mut room = -need;

            for &(j, w) in row.terms {
                if !x[j as usize] {
                    room += i64::from(w).min(need);
                }
            }
            let weight = 1. / (1. + room as f64);

            for &(j, w) in row.terms {
                if !x[j as usize] {
                    scores[j as usize] += weight * i64::from(w).min(need) as f64;
                }
            }
        }

        if done {
            let mut count = k;

            for &j in order[..k].iter().rev() {
                x[j] = false;

                if rows.iter().all(|r| r.missing(&x) <= 0) {
                    count -= 1;
                } else {
                    x[j] = true;
                }
            }

            return Some((x, count));
        }

        let j = (0..n).max_by(|&i, &j| scores[i].total_cmp(&scores[j]))?;

        if scores[j] == 0. {
            return None;
        }

        *order.get_mut(k)? = j;
        x[j] = true;
    }
    None
}

// Undecided columns start at one. If even this completion fails a
// row the entire subtree fails. No interrupted search proves a bound.
fn finish(
    rows: &[Row<'_>],
    free: &[usize],
    left: usize,
    x: &mut Set,
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    if stop() {
        return None;
    }

    for r in rows {
        *work = work.checked_sub(r.terms.len() + 1)?;

        if r.missing(x) > 0 {
            return Some(false);
        }
    }

    if left == free.len() {
        return Some(true);
    }
    let (&j, others) = free.split_first()?;

    if left > 0 && finish(rows, others, left - 1, x, work, stop)? {
        return Some(true);
    }
    x[j] = false;

    if finish(rows, others, left, x, work, stop)? {
        return Some(true);
    }
    x[j] = true;
    Some(false)
}

// The floating point steps only suggest nonnegative integer prices.
// Increase prices of missed rows and damp the previous step. The small
// extra term keeps prices moving when the aggregate is tight.
fn reprice(rows: &mut [Row<'_>], residual: &[i64], gap: i64, last: i64) {
    let mut norm = 0.;

    for (row, &v) in rows.iter().zip(residual) {
        if row.price > 0 || v > 0 {
            norm += row.weight * (v as f64).powi(2);
        }
    }
    let gain = 1.5 * (gap as f64 + 0.001 * last as f64) / norm;

    for (row, &v) in rows.iter_mut().zip(residual) {
        row.change *= 0.9;

        if row.price > 0 || v > 0 {
            row.change += gain * row.weight * v as f64;
        }
        row.change = row.change.round();
        row.price = (row.price as f64 + row.change).clamp(0., PRICE_LIMIT as f64) as i64;
    }
}

// Seek a cover using exactly remaining columns. Some(false) is a
// proof that no such cover exists. None leaves the decision open.
fn improve(
    rows: &mut [Row<'_>],
    n: usize,
    mut remaining: usize,
    best: &mut Set,
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    for row in rows.iter_mut() {
        row.price = (row.weight * INITIAL).round() as i64;
        row.change = 0.;
    }

    let width = n + rows.iter().map(|r| 1 + r.terms.len()).sum::<usize>();
    let goal = remaining;
    let mut tried = false;
    let mut fixed = [false; WIDTH];
    let mut ones = [false; WIDTH];

    for pass in 0..128 {
        *work = work.checked_sub(width)?;

        if stop() {
            return None;
        }

        let mut score = [0i64; WIDTH];
        let mut required = 0;

        for row in rows.iter() {
            required += row.price * row.demand;

            for &(j, w) in row.terms {
                score[j as usize] += row.price * i64::from(w);
            }
        }

        let mut free = [0usize; WIDTH];
        let mut len = 0;
        let mut maximum = 0;

        for j in 0..n {
            if ones[j] {
                maximum += score[j];
            } else if !fixed[j] {
                free[len] = j;
                len += 1;
            }
        }

        // Every completion needs weighted activity at least required.
        // Take the largest remaining contributions, ignoring all rows.
        let mut x = ones;
        let free = &mut free[..len];

        if remaining > len {
            return Some(false);
        }
        let used = remaining;

        if used < len && used > 0 {
            free.select_nth_unstable_by_key(used, |&j| (-score[j], j));
        }

        let mut last = i64::MAX;

        for &j in &free[..used] {
            x[j] = true;
            last = last.min(score[j]);
            maximum += score[j];
        }
        let gap = maximum - required;

        if gap < 0 {
            return Some(false);
        }

        let mut residual = [0i64; ROWS];
        let mut feasible = true;

        for (r, row) in rows.iter().enumerate() {
            let v = row.missing(&x);
            residual[r] = v;
            feasible &= v <= 0;
        }

        if feasible {
            *best = x;
            return Some(true);
        }

        if used == 0 || used == len {
            return Some(false);
        }

        if pass >= 8 && (len <= 8 || len <= 16 && (n <= 16 || pass >= 64)) {
            for &j in free.iter() {
                x[j] = true;
            }

            free.sort_unstable_by_key(|&j| (-score[j], j));

            if finish(rows, free, used, &mut x, work, stop)? {
                *best = x;
                return Some(true);
            }
            return Some(false);
        }

        // Allow pricing to settle before the more expensive exchanges.
        // Try them early if the surplus still pays for two marginal
        // switches. They start from the full cover, outside the fixes.
        if len > 16 && !tried && (maximum == 0 || pass == 127 || (pass >= 32 && gap > 2 * last)) {
            if propose::exchange(rows, n, best, work, stop)? {
                return (best[..n].iter().filter(|&&b| b).count() == goal).then_some(true);
            }

            tried = true;
        }

        // With no positive scores this step cannot move any prices.
        if maximum == 0 && len > 16 {
            return None;
        }

        // Removing a chosen column gains at most the best unchosen
        // score. Adding an unchosen column sacrifices at least the last
        // chosen score. A loss greater than the surplus is impossible.
        let next = score[free[used]];

        for &j in free.iter() {
            if score[j] > next + gap {
                if remaining == 0 {
                    return Some(false);
                }

                fixed[j] = true;
                ones[j] = true;
                remaining -= 1;
            } else if score[j] < last - gap {
                fixed[j] = true;
            }
        }

        reprice(rows, &residual, gap, last);
    }
    None
}

// A row needs at least ceil(demand / largest weight) distinct
// switches because CSR columns within a row are unique. Disjoint
// supports let us add these counts. Take uniform rows first since
// every column of such a row can supply its maximum contribution.
fn packing(rows: &[Row<'_>]) -> usize {
    let mut used = [false; WIDTH];
    let mut total = 0;

    for uniform in [true, false] {
        'row: for r in rows {
            let mut largest = r.terms[0].1;

            for &(j, w) in r.terms {
                if used[j as usize] || (uniform && w != largest) {
                    continue 'row;
                }
                largest = largest.max(w);
            }

            for &(j, _) in r.terms {
                used[j as usize] = true;
            }

            total += (r.demand as usize).div_ceil(usize::from(largest));
        }
    }
    total
}

// If a set of rows requires exactly k times the largest column
// contribution, every one of these rows must be tight in a k-cover.
// Keep up to 64 row indices for proposing exchanges by membership.
// Larger sets still supply the same lower bound.
const MASK_BITS: usize = u64::BITS as usize;

struct Overlap {
    bound: usize,
    indices: [u16; MASK_BITS],
    len: usize,
}

impl Overlap {
    fn tight(&self) -> &[u16] {
        &self.indices[..self.len]
    }

    fn consider<const WEIGHTED: bool>(
        &mut self,
        rows: &[Row<'_>],
        n: usize,
        need: &[u16],
        keep: impl Fn(&Row<'_>) -> bool,
    ) -> [u32; WIDTH] {
        let mut hits = [0u32; WIDTH];
        let mut indices = [0; MASK_BITS];
        let mut len = 0;
        let mut needed = 0;

        for (i, (r, &count)) in rows.iter().zip(need).enumerate() {
            if (!WEIGHTED && count == 0) || !keep(r) {
                continue;
            }

            needed += if count == 0 {
                r.demand as usize
            } else {
                usize::from(count)
            };

            if len < MASK_BITS {
                indices[len] = i as u16;
            }
            len += 1;

            for &(j, w) in r.terms {
                hits[usize::from(j)] += if count == 0 { u32::from(w) } else { 1 };
            }
        }

        let max = hits[..n].iter().copied().max().unwrap_or(0);

        if max == 0 {
            return hits;
        }
        let lower = needed.div_ceil(max as usize);

        if lower > self.bound {
            self.bound = lower;
            self.len = 0;
        }

        if lower == self.bound
            && self.len == 0
            && len <= MASK_BITS
            && needed == lower * max as usize
            && hits[..n].iter().all(|&d| d == max)
        {
            self.indices = indices;
            self.len = len;
        }

        hits
    }

    // Scan nested families from the longest rows down. The sum of
    // column contributions equals n times their maximum precisely
    // when all columns contribute equally. Revisit only that prefix.
    fn nested(&mut self, rows: &[Row<'_>], n: usize, need: &[u16]) {
        let mut start = [0u16; WIDTH + 1];
        let mut next = [0u16; ROWS];

        // The linked lists use one-based row numbers, with zero for empty.
        for (i, r) in rows.iter().enumerate() {
            let slot = &mut start[r.terms.len()];
            next[i] = *slot;
            *slot = (i + 1) as u16;
        }

        let mut hits = [0u32; WIDTH];
        let mut total = 0_u32;
        let mut top = 0;

        for width in (1..=n).rev() {
            let mut j = start[width];

            if j == 0 {
                continue;
            }

            while j != 0 {
                let i = usize::from(j - 1);
                let r = &rows[i];
                let unit = need[i];

                for &(col, w) in r.terms {
                    let amount = if unit == 0 { u32::from(w) } else { 1 };
                    let value = &mut hits[usize::from(col)];
                    *value += amount;
                    top = top.max(*value);
                    total += amount;
                }

                j = next[i];
            }

            if u64::from(total) == u64::from(top) * n as u64 {
                self.consider::<true>(rows, n, need, |r| r.terms.len() >= width);

                if self.len > 0 {
                    return;
                }
            }
        }
    }

    fn exposed<const WEIGHTED: bool>(
        &mut self,
        rows: &[Row<'_>],
        degree: &[u32],
        need: &[u16],
        width: Option<usize>,
    ) {
        let Some(&min) = degree.iter().min() else {
            return;
        };

        if min == 0 || width.is_some() && degree.iter().all(|&d| d == min) {
            return;
        }

        self.consider::<WEIGHTED>(rows, degree.len(), need, |r| {
            width.is_none_or(|w| r.terms.len() == w)
                && r.terms.iter().any(|t| degree[usize::from(t.0)] == min)
        });
    }
}

// A uniform row requires ceil(demand / weight) distinct switches.
// Count one hit per incidence in those rows. Keep original weights
// and demands elsewhere. A selected switch can pay at most the
// largest column sum, even for overlapping supports. With at most
// 2^15 terms of less than 2^16 each, all sums fit in 31 bits.
fn repeated_bound(rows: &[Row<'_>], n: usize) -> Overlap {
    let mut overall = [0u16; WIDTH + 1];
    let mut frequency = [0u16; WIDTH + 1];
    let mut degree = [0u32; WIDTH];
    let mut need = [0u16; ROWS];

    for (r, count) in rows.iter().zip(&mut need) {
        let unit = r.terms[0].1;
        overall[r.terms.len()] += 1;

        if r.terms.iter().any(|t| t.1 != unit) {
            continue;
        }

        *count = (r.demand as usize).div_ceil(usize::from(unit)) as u16;
        frequency[r.terms.len()] += 1;

        for &(j, _) in r.terms {
            degree[usize::from(j)] += 1;
        }
    }

    let mut best = Overlap {
        bound: 0,
        indices: [0; MASK_BITS],
        len: 0,
    };

    // Check whole width classes. A few unrelated rows can make the
    // maximum degree too large. Retry with only the rows incident to
    // a least frequent column, both within a width and across widths.
    for width in (1..=n).rev() {
        if width * usize::from(frequency[width]) < n {
            continue;
        }

        let hits = best.consider::<false>(rows, n, &need, |r| r.terms.len() == width);

        if best.len == 0 {
            best.exposed::<false>(rows, &hits[..n], &need, Some(width));
        }
    }
    best.exposed::<false>(rows, &degree[..n], &need, None);

    // A regular weighted family can also give tight equalities.
    // Avoid another scan if the unit counts already provide them.
    if best.len == 0 {
        for width in (1..=n).rev() {
            if overall[width] != frequency[width] && width * usize::from(overall[width]) >= n {
                let hits = best.consider::<true>(rows, n, &need, |r| r.terms.len() == width);

                if best.len == 0 {
                    best.exposed::<true>(rows, &hits[..n], &need, Some(width));
                }
            }
        }
    }

    if best.len == 0 {
        best.nested(rows, n, &need);
    }
    best
}

fn minimum(rows: &mut [Row<'_>], n: usize, stop: &impl Fn() -> bool) -> Option<Set> {
    // Bound all pricing, exchanges and enumeration across successive covers.
    let mut work = 1 << 22;
    let (mut best, mut size, bound) = if n > 16 {
        let overlap = repeated_bound(rows, n);
        let bound = packing(rows).max(overlap.bound);
        let mut y = [0.5; WIDTH];
        let (best, size) =
            propose::project(rows, &mut y[..n], bound, stop).or_else(|| greedy(rows, n, stop))?;

        if size > bound
            && bound == overlap.bound
            && !overlap.tight().is_empty()
            && let Some(x) = propose::grouped(rows, &mut y[..n], &overlap, &mut work, stop)
        {
            return Some(x);
        }

        (best, size, bound)
    } else {
        let (best, size) = greedy(rows, n, stop)?;
        (best, size, 0)
    };

    while size > bound && improve(rows, n, size - 1, &mut best, &mut work, stop)? {
        size -= 1;
    }
    Some(best)
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();
    let nnz = p.constraints().nnz();

    if !(1..=WIDTH).contains(&n) || ids.len() != n || p.num_rows() > ROWS || nnz > TERMS || stop() {
        return None;
    }
    let costs = p.objective();
    let unit = costs[0].abs();

    if unit == 0. || costs.iter().any(|c| c.abs() != unit) || !binary(p, ids) {
        return None;
    }

    let reversed = |j: usize| costs[j] * p.sense().sign() < 0.;
    let mut rows = [Row::default(); ROWS];
    let mut storage = [(0u8, 0u16); 2048];
    let mut buffer;
    let mut data = if nnz > storage.len() {
        buffer = vec![(0u8, 0u16); nnz];
        buffer.as_mut_slice()
    } else {
        &mut storage[..]
    };

    let mut count = 0;

    for i in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(i);
        let sign = a.first()?.signum() * if reversed(cols[0] as usize) { -1. } else { 1. };
        let lower = if sign > 0. {
            p.row_bounds().lower()[i]
        } else {
            -p.row_bounds().upper()[i]
        };

        if !lower.is_finite() {
            return None;
        }
        let scale = units::divisor(a, lower, f64::INFINITY);
        let bound = units::quotient(lower, scale)?;

        if bound.abs() > (1u64 << 40) as f64 {
            return None;
        }
        let mut d = bound.ceil() as i64;
        let (items, rest) = data.split_at_mut(cols.len());
        data = rest;

        for ((&j, &a), term) in cols.iter().zip(a).zip(items.iter_mut()) {
            let v = sign * units::quotient(a, scale)?;

            if v.fract() != 0.
                || v.abs() > f64::from(u16::MAX)
                || v == 0.
                || (v < 0.) != reversed(j as usize)
            {
                return None;
            }
            if v < 0. {
                d -= v as i64;
            }

            *term = (j as u8, v.abs() as u16);
        }

        if d <= 0 {
            continue;
        }
        let mut room = -d;

        for (_, w) in items.iter_mut() {
            *w = d.min(i64::from(*w)) as u16;
            room += i64::from(*w);
        }

        if room < 0 {
            return None;
        }
        let weight = 1. / (1. + room as f64);
        rows[count] = Row {
            terms: items,
            demand: d,
            weight,
            ..Row::default()
        };

        count += 1;
    }

    let bits = minimum(&mut rows[..count], n, &stop)?;
    let x = (0..n).map(|j| f64::from(bits[j] != reversed(j))).collect();

    candidate(p, x, ids, 0.)
}
