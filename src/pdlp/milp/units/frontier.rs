//! Optimize a sparse binary selection with an optional global count. At a cut
//! in the variable order, remember only bits used by unfinished rows,
//! together with the count so far. Cheaper prefixes with the same
//! information admit every continuation of their more expensive peers.

use crate::Problem;

const N: usize = 128;
const WIDTH: usize = 12;
const STATES: usize = 8192;

fn bits(mut mask: u128) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let j = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        Some(j)
    })
}

#[derive(Clone, Copy, Default)]
struct Step {
    column: u8,
    keep: u16,
    bit: u16,
}

// For each component start on the far side of a breadth first search.
// At each step prefer columns which immediately retire earlier ones.
// Distances help traverse a long component from one end to the other.
fn distances(adj: &[u128], mut left: u128, start: usize, d: &mut [u8]) -> usize {
    let mut fringe = 1u128 << start;
    let mut depth = 0;
    loop {
        left &= !fringe;
        let mut next = 0;
        for i in bits(fringe) {
            next |= adj[i];
            d[i] = depth;
        }
        next &= left;
        if next == 0 {
            return bits(fringe).min_by_key(|&j| adj[j].count_ones()).unwrap();
        }
        depth += 1;
        fringe = next;
    }
}

// When a cut separates several branches, finish small ones first.
// Only choices touching the prefix compete. As soon as they are all
// connected, the rest of that component cannot break the tie.
fn sizes(adj: &[u128], left: u128, mut fringe: u128) -> [u8; N] {
    let mut size = [0; N];
    let all = fringe;
    while fringe != 0 {
        let mut wave = fringe.isolate_lowest_one();
        let mut seen = wave;
        loop {
            if all & !seen == 0 {
                return size;
            }
            let mut next = 0;
            for j in bits(wave) {
                next |= adj[j];
            }
            wave = next & left & !seen;
            if wave == 0 {
                break;
            }
            seen |= wave;
        }
        for j in bits(fringe & seen) {
            size[j] = seen.count_ones() as u8;
        }
        fringe &= !seen;
    }
    size
}

fn sweep(adj: &[u128], steps: &mut [Step], reverse: bool) -> Option<(usize, usize)> {
    let mut cost = 0;
    let mut left = u128::MAX >> (N - adj.len());
    let mut active = 0;
    let mut fringe = 0;
    let mut slots = [0u16; N];
    let mut distance = [0u8; N];
    let mut width = 0;
    for step in steps {
        if fringe == 0 {
            let start = bits(left).min_by_key(|&j| adj[j].count_ones())?;
            let tip = distances(adj, left, start, &mut distance);
            let tip = if reverse {
                distances(adj, left, tip, &mut distance)
            } else {
                tip
            };
            distances(adj, left, tip, &mut distance);
            fringe = 1u128 << tip;
        }
        let mut retire = [0u8; N];
        for i in bits(active) {
            let next = adj[i] & left;
            if next.is_power_of_two() {
                retire[next.trailing_zeros() as usize] += 1;
            }
        }
        let size = sizes(adj, left, fringe);
        let j = bits(fringe).min_by_key(|&j| {
            let add = i32::from(adj[j] & left != 0);
            (
                add - i32::from(retire[j]),
                size[j],
                distance[j],
                (adj[j] & active).count_zeros(),
                (adj[j] & left).count_ones(),
            )
        })?;
        left &= !(1u128 << j);
        fringe = (fringe | adj[j]) & left;
        let mut keep = 0u16;
        for i in bits(active) {
            if adj[i] & left == 0 {
                active &= !(1u128 << i);
            } else {
                keep |= slots[i];
            }
        }

        let mut bit = 0;
        if adj[j] & left != 0 {
            let k = keep.trailing_ones() as usize;
            if k >= WIDTH {
                return None;
            }
            width = width.max(k + 1);
            bit = 1 << k;
            slots[j] = bit;
            active |= 1u128 << j;
        }
        cost += 1 << active.count_ones();
        *step = Step {
            column: j as u8,
            keep,
            bit,
        };
    }
    Some((cost, width))
}

// The two ends can have quite different numbers of unfinished
// columns. Estimate the number of row checks by summing the possible
// live masks at each cut. Only the better order runs the search.
fn plan(adj: &[u128], steps: &mut [Step]) -> Option<usize> {
    let first = sweep(adj, steps, false);
    let mut other = [Step::default(); N];
    let other = &mut other[..steps.len()];
    if let Some(second) = sweep(adj, other, true)
        && first.is_none_or(|score| second < score)
    {
        steps.copy_from_slice(other);
        return Some(second.1);
    }
    Some(first?.1)
}

#[derive(Clone, Copy, Default)]
struct Prefix {
    assignment: [u64; 2],
    cost: i32,
    active: u16,
    count: u8,
}

// Compute each closing position only once, before sorting the rows.
struct Closing {
    at: u8,
    id: u16,
}

// Every coefficient and activity here is a small integer. Evaluate each
// row once its last column enters the prefix. Codes 1 and 2 allow the
// last bit to be off and on, respectively.
fn choices(p: &Problem, rows: &[Closing], j: usize, x: [u64; 2]) -> u8 {
    let mut allow = 3;
    let bounds = p.row_bounds();
    for row in rows {
        let i = usize::from(row.id);
        let (cols, vs) = p.constraints().row(i);
        let mut sum = 0.;
        let mut last = 0.;
        for (&k, &v) in cols.iter().zip(vs) {
            if k as usize == j {
                last = v;
            } else if x[k as usize / 64] & (1u64 << (k % 64)) != 0 {
                sum += v;
            }
        }
        let allowed = bounds.lower()[i]..=bounds.upper()[i];
        allow &= u8::from(allowed.contains(&sum)) + 2 * u8::from(allowed.contains(&(sum + last)));
        if allow == 0 {
            break;
        }
    }
    allow
}

// Use disjoint row supports to bound the number of selected bits in
// each prefix and suffix. Once a suffix guarantees the required count
// and there is no ceiling, all such counts are interchangeable.
#[derive(Clone, Copy, Default)]
struct Counts {
    least: usize,
    most: usize,
    full: usize,
}

// A local row can require either selections or exclusions. Count
// each type separately in the coordinates of the global quota.
fn required(
    p: &Problem,
    local: &[Closing],
    order: &[usize],
    reversed: u128,
) -> Option<([u8; N + 1], [u8; N + 1])> {
    let n = order.len();
    let mut prefix = [0u8; N + 1];
    let mut suffix = prefix;
    let mut used = 0u128;
    let b = p.row_bounds();
    for row in local {
        let i = usize::from(row.id);
        let (cols, v) = p.constraints().row(i);
        // Translate endpoints only after rounding them inward.
        // Each activity and the complemented offset are integral.
        let mut offset = 0.;
        if reversed != 0 {
            for (&j, &a) in cols.iter().zip(v) {
                if reversed & (1u128 << j) != 0 {
                    offset += a;
                }
            }
        }
        let lo = b.lower()[i].ceil() - offset;
        let hi = b.upper()[i].floor() - offset;
        let limit = lo.max(-hi);
        if limit <= 0. {
            continue;
        }
        // Give already claimed columns their best possible
        // activity. Only the remaining gain has to come from
        // new columns, each paying at most its coefficient.
        let sign = if lo > 0. { 1. } else { -1. };
        let mut first = n;
        let mut last = 0;
        let mut max = 0;
        let mut support = 0u128;
        if limit > (N * 65535) as f64 {
            return None;
        }
        let mut need = limit as usize;
        for (&j, &w) in cols.iter().zip(v) {
            let weight = if reversed & (1u128 << j) != 0 { -w } else { w };
            let gain = (sign * weight).max(0.) as usize;
            if gain == 0 {
                continue;
            }
            if used & (1u128 << j) != 0 {
                need = need.saturating_sub(gain);
                continue;
            }
            let k = order[j as usize];
            first = first.min(k);
            last = last.max(k);
            max = max.max(gain);
            support |= 1u128 << j;
        }
        if need > 0 {
            if max == 0 {
                return None;
            }
            let take = need.div_ceil(max);
            if take > support.count_ones() as usize {
                return None;
            }
            // Charged supports are disjoint, so even the sum of all
            // demands fits in one byte for at most 128 decisions.
            let take = take as u8;
            used |= support;
            prefix[last + 1] += take;
            suffix[first] += take;
        }
    }
    for k in 0..n {
        prefix[k + 1] += prefix[k];
        suffix[n - 1 - k] += suffix[n - k];
    }
    // Moving the cut by one can discharge at most one unit of
    // demand. Carry this through both arrays. In particular, once
    // saturation is reachable it stays inside the table stride.
    for k in 0..n {
        suffix[k + 1] = suffix[k + 1].max(suffix[k].saturating_sub(1));
        prefix[n - 1 - k] = prefix[n - 1 - k].max(prefix[n - k].saturating_sub(1));
    }
    Some((prefix, suffix))
}

fn quotas(
    p: &Problem,
    local: &[Closing],
    order: &[usize],
    lower: usize,
    upper: usize,
    reversed: u128,
    counts: &mut [Counts],
) -> Option<usize> {
    let n = counts.len();
    let (prefix, suffix) = required(p, local, &order[..n], reversed)?;
    let (off, missing) = required(p, local, &order[..n], !reversed)?;
    let mut stride = 1;
    for k in 1..=n {
        let available = k.checked_sub(usize::from(off[k]))?;
        let future = (n - k).checked_sub(usize::from(missing[k]))?;
        let least = usize::from(prefix[k]).max(lower.saturating_sub(future));
        let (most, full) = if upper < n {
            (
                available.min(upper.checked_sub(usize::from(suffix[k]))?),
                n + 1,
            )
        } else {
            (n + 1, lower.saturating_sub(usize::from(suffix[k])))
        };
        counts[k - 1] = Counts { least, most, full };
        // A saturated count can survive a step that selects nothing.
        // Its key follows the saturation threshold, even if the new
        // exclusions tighten the number of actual selections.
        stride = stride.max(1 + most.min(full).min(k).saturating_sub(least));
    }
    Some(stride)
}

// The generic search needs no price row, prescribed grouping or
// sign convention. Keep tiny models with the existing solvers. A
// single full row can count literals in either polarity.
pub(in crate::pdlp::milp) fn binary_selection(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<crate::Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();
    let small = |v: &f64| v.fract() == 0. && v.abs() <= 65535.;
    // Search has already made the integer list unique and checked
    // each index. With n entries it covers every column.
    if !(WIDTH + 1..=N).contains(&n)
        || n != ids.len()
        || !(1..=2048).contains(&m)
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || stop()
        || !p.var_bounds().lower().iter().all(|&v| v == 0.)
        || !p.var_bounds().upper().iter().all(|&v| v == 1.)
        || !p.objective().iter().all(small)
        || (0..m).any(|i| {
            let (cols, vs) = p.constraints().row(i);
            cols.len() > WIDTH + 1 && (cols.len() != n || !vs.iter().all(|v| v.abs() == 1.))
        })
        || !p.constraints().values().iter().all(small)
    {
        return None;
    }
    let x = optimize(p, n, m, &stop)?;
    crate::pdlp::milp::candidate(p, x, ids, 0.)
}

// The caller has already oriented the binary columns by cost and
// placed the price equation or budget at the end. Dropping its limits
// is a relaxation. Only a minimum satisfying them can close the gap.
pub(super) fn minimize(p: &Problem, n: usize, stop: &dyn Fn() -> bool) -> Option<Vec<f64>> {
    if !(1..=N).contains(&n) || !(1..=2048).contains(&p.num_rows()) || stop() {
        return None;
    }
    optimize(p, n, p.num_rows() - 1, stop)
}

fn optimize(p: &Problem, n: usize, price_row: usize, stop: &dyn Fn() -> bool) -> Option<Vec<f64>> {
    let mut polarity = None;
    let a = p.constraints();
    let bounds = p.row_bounds();
    let mut lower = 0;
    let mut upper = n;
    let mut adj = [0u128; N];
    let mut local = Vec::with_capacity(price_row);
    for i in 0..price_row {
        let (cols, vs) = a.row(i);
        if cols.len() == n && vs.iter().all(|v| v.abs() == 1.) {
            // Orient on the first column. Opposite sides, including
            // split equalities, must describe the same literals.
            let (lo, hi) = (bounds.lower()[i], bounds.upper()[i]);
            let (lo, hi) = if vs[0] > 0. { (lo, hi) } else { (-hi, -lo) };
            let mask = vs
                .iter()
                .enumerate()
                .fold(0u128, |m, (j, v)| m | (u128::from(*v != vs[0]) << j));
            if *polarity.get_or_insert(mask) == mask {
                let shift = f64::from(mask.count_ones());
                let (lo, hi) = (lo.ceil() + shift, hi.floor() + shift);
                if hi < 0. || lo > n as f64 {
                    return None;
                }
                lower = lower.max(lo as usize);
                upper = upper.min(hi as usize);
                continue;
            }
        }
        if cols.is_empty() || cols.len() > WIDTH + 1 {
            return None;
        }
        let mask = cols.iter().fold(0u128, |m, &j| m | (1u128 << j));
        for &j in cols {
            adj[j as usize] |= mask ^ (1u128 << j);
        }
        local.push(Closing {
            at: 0,
            id: i as u16,
        });
    }
    if lower > upper {
        return None;
    }
    let mut stages = [Step::default(); N];
    let steps = &mut stages[..n];
    let width = plan(&adj[..n], steps)?;

    let mut order = [0; N];
    for (i, s) in steps.iter().enumerate() {
        order[s.column as usize] = i;
    }
    for row in &mut local {
        let (cols, _) = a.row(usize::from(row.id));
        row.at = cols.iter().map(|&j| order[j as usize]).max()? as u8;
    }
    local.sort_unstable_by_key(|row| row.at);
    let mut rows = local.as_slice();

    let mut counts = [Counts::default(); N];
    let mut reversed = polarity.unwrap_or(0);
    if lower == 0 && upper < n {
        // A pure ceiling becomes a floor on the opposite literals,
        // so all prefixes that guarantee it can share one state.
        lower = n - upper;
        upper = n;
        reversed = !reversed;
    }
    let stride = if lower == 0 && upper == n {
        counts[..n].fill(Counts {
            least: 0,
            most: n + 1,
            full: 0,
        });
        1
    } else {
        quotas(p, &local, &order, lower, upper, reversed, &mut counts[..n])?
    };
    let size = stride << width;
    if size > 1 << 17 {
        return None;
    }

    let mut prices = [0; N];
    let has_total = p.num_vars() > n;
    let mut fixed = 0.;
    if has_total {
        let (_, v) = a.row(price_row);
        fixed = bounds.lower()[price_row] * v[n];
        for (price, &w) in prices.iter_mut().zip(&v[..n]) {
            *price = (-w * v[n]) as i32;
        }
    } else {
        for (price, &v) in prices.iter_mut().zip(p.objective()) {
            *price = (p.sense().sign() * v) as i32;
        }
    }

    // A witness needs two words. The sum of 128 signed prices of
    // magnitude at most 65535 fits in an i32, including every prefix.
    let mut current = Vec::with_capacity(size.min(64));
    current.push(Prefix::default());
    let mut next = Vec::<Prefix>::with_capacity(size.min(64));
    let mut index = vec![u16::MAX; size];
    let mut memo = [0u8; 1 << WIDTH];
    let mut work = 1usize << 19;
    for (k, step) in steps.iter().enumerate() {
        if stop() {
            return None;
        }
        work = work.checked_sub(current.len())?;
        let j = step.column as usize;
        let flip = reversed & (1u128 << j) != 0;
        let (here, rest) = rows.split_at(rows.partition_point(|row| usize::from(row.at) == k));
        rows = rest;

        let Counts { least, most, full } = counts[k];
        next.clear();
        if !here.is_empty() {
            memo[..1 << width].fill(4);
        }
        for prefix in &current {
            let mut allow = 3;
            if !here.is_empty() {
                let entry = &mut memo[prefix.active as usize];
                if *entry == 4 {
                    work = work.checked_sub(here.len())?;
                    *entry = choices(p, here, j, prefix.assignment);
                }
                allow = *entry;
            }
            for take in [false, true] {
                if allow & (1 << usize::from(take)) == 0 {
                    continue;
                }
                let count = prefix.count as usize + usize::from(take ^ flip);
                if count < least || count > most {
                    continue;
                }
                let active = (prefix.active & step.keep) | if take { step.bit } else { 0 };
                // When there is no ceiling, n marks a guaranteed
                // quota. It stays saturated through later layers.
                let count = if count >= full { n } else { count };
                let cost = prefix.cost + if take { prices[j] } else { 0 };
                let which = count.min(full).saturating_sub(least);
                debug_assert!(which < stride);
                let slot = index.get_mut((active as usize) * stride + which)?;
                let mut assignment = prefix.assignment;
                assignment[j / 64] |= u64::from(take) << (j % 64);
                // Old slots can stay in the table across layers. Both
                // the index and its entire key must still match.
                if let Some(other) = next.get_mut(*slot as usize)
                    && other.active == active
                    && other.count == count as u8
                {
                    if cost < other.cost {
                        other.cost = cost;
                        other.assignment = assignment;
                    }
                } else {
                    if next.len() >= STATES {
                        return None;
                    }
                    *slot = next.len() as u16;
                    next.push(Prefix {
                        assignment,
                        cost,
                        active,
                        count: count as u8,
                    });
                }
            }
        }
        std::mem::swap(&mut current, &mut next);
    }

    let best = current.iter().min_by_key(|p| p.cost)?;
    let mut x = vec![0.; p.num_vars()];
    for (j, v) in x[..n].iter_mut().enumerate() {
        *v = ((best.assignment[j / 64] >> (j % 64)) & 1) as f64;
    }
    if has_total {
        x[n] = fixed + f64::from(best.cost);
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::candidate;
    use crate::{Bounds, Csr};

    // Include isolated choices, arbitrary signed supports, ranged
    // activities, both count directions and binding count ceilings.
    fn example(n: usize, seed: usize) -> Problem {
        let mut state = seed as u32 + 1;
        let mut draw = |limit: usize| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 8) as usize % limit
        };
        let fees: Vec<_> = (0..n).map(|_| (1 + draw(31)) as f64).collect();
        let witness: Vec<_> = (0..n)
            .map(|_| if seed == 0 { 1. } else { draw(2) as f64 })
            .collect();
        let selected: f64 = witness.iter().sum();
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();

        for i in 0..n {
            let mut value = 0.;
            for (j, &x) in witness.iter().enumerate() {
                if j != i && (seed == 0 || draw(5) > seed % 4) {
                    continue;
                }
                let w = (if draw(2) == 0 { -1. } else { 1. }) * (1 + draw(7)) as f64;
                entries.push((i, j, w));
                value += x * w;
            }
            lo.push(value - draw(7) as f64);
            hi.push(value + draw(7) as f64);
        }
        let sign = if seed.is_multiple_of(2) { 1. } else { -1. };
        let (low, high) = match seed % 3 {
            0 => (selected, n as f64),
            1 => (selected, selected),
            _ => ((selected - 2.).max(0.), (selected + 1.).min(n as f64)),
        };
        lo.push(if sign > 0. { low } else { -high });
        hi.push(if sign > 0. { high } else { -low });
        lo.push(f64::NEG_INFINITY);
        hi.push(fees.iter().sum());
        for (j, &fee) in fees.iter().enumerate() {
            entries.push((n, j, sign));
            entries.push((n + 1, j, fee));
        }
        Problem::minimize(
            fees,
            Csr::from_triplets(n + 2, n, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn branch_sizes_follow_unprocessed_paths_beyond_the_fringe() {
        let mut adj = [0u128; N];
        // Deleting 0 leaves a path, an isolated bit and a second
        // path with its interior outside the current fringe.
        for (i, j) in [
            (0, 1),
            (0, 3),
            (0, 4),
            (0, 5),
            (0, 127),
            (1, 2),
            (2, 3),
            (5, 6),
            (6, 7),
            (7, 127),
            (8, 9),
        ] {
            adj[i] |= 1 << j;
            adj[j] |= 1 << i;
        }
        let left = !1u128;
        let size = sizes(&adj, left, adj[0]);
        assert_eq!(
            [size[1], size[3], size[4], size[5], size[127]],
            [3, 3, 1, 4, 4]
        );
        // A connected fringe has no size preference. Unrelated
        // components and the removed vertex cannot affect the tie.
        let size = sizes(&adj, left, (1 << 1) | (1 << 3));
        assert_eq!(size[1], size[3]);
    }

    #[test]
    fn required_literals_bound_both_sides_of_each_cut() {
        // x0-x1 >= 1/4 and x2-x3 <= -1/2 force the first two
        // literals on and the last two off when x1, x3 are reversed.
        let p = Problem::minimize(
            vec![0.; 4],
            Csr::from_triplets(2, 4, [(0, 0, 1.), (0, 1, -1.), (1, 2, 1.), (1, 3, -1.)]).unwrap(),
            Bounds::new(vec![0.25, f64::NEG_INFINITY], vec![f64::INFINITY, -0.5]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap();
        let rows = [Closing { at: 1, id: 0 }, Closing { at: 3, id: 1 }];
        let (prefix, suffix) = required(&p, &rows, &[0, 1, 2, 3], 0b1010).unwrap();
        assert_eq!(&prefix[..=4], &[0, 1, 2, 2, 2]);
        assert_eq!(&suffix[..=4], &[2, 1, 0, 0, 0]);
        let (off, missing) = required(&p, &rows, &[0, 1, 2, 3], 0b0101).unwrap();
        assert_eq!(&off[..=4], &[0, 0, 0, 1, 2]);
        assert_eq!(&missing[..=4], &[2, 2, 2, 1, 0]);
    }

    #[test]
    fn signed_counts_and_mixed_prices_match_all_subsets() {
        let n = WIDTH + 2;
        let ids: Vec<_> = (0..n).rev().collect();
        for seed in 0..24 {
            // Change the meaning of selected independently of the
            // objective signs. Represent the count by opposite rows.
            let reverse = |j: usize| (j * 37 + seed * 19) % 11 < seed % 12;
            let negatives = (0..n).filter(|&j| reverse(j)).count() as f64;
            let mut rows = Vec::new();
            let mut hi = Vec::new();
            for j in 1..n {
                let i = hi.len();
                rows.push((i, j - 1, 2.));
                rows.push((i, j, -3.));
                hi.push(if j % 3 == 0 { 1.25 } else { 2. });
            }
            if seed % 4 != 0 {
                for sign in [1., -1.] {
                    let i = hi.len();
                    rows.extend((0..n).map(|j| (i, j, if reverse(j) { -sign } else { sign })));
                    let k = if sign > 0. && seed % 4 == 1 {
                        n as f64
                    } else if sign < 0. && seed % 4 == 2 {
                        0.
                    } else {
                        7.
                    };
                    hi.push(sign * (k - negatives) + 0.25);
                }
            }
            let fees = (0..n).map(|j| ((19 * j + seed) % 13) as f64 - 6.).collect();
            let p = Problem::maximize(
                fees,
                Csr::from_triplets(hi.len(), n, rows).unwrap(),
                Bounds::at_most(hi).unwrap(),
                Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
            )
            .unwrap();
            let best = (0usize..1 << n)
                .filter_map(|mask| {
                    let x = (0..n).map(|j| ((mask >> j) & 1) as f64).collect();
                    candidate(&p, x, &ids, 0.).map(|q| q.objective)
                })
                .max_by(f64::total_cmp)
                .unwrap();
            let point = binary_selection(&p, &ids, || false).unwrap();
            assert_eq!(point.objective, best, "seed {seed}");
            assert!(binary_selection(&p, &ids, || true).is_none());
        }
    }

    #[test]
    fn quota_saturation_matches_all_subsets() {
        for seed in 0..160 {
            let n = 5 + seed % 8;
            let ids: Vec<_> = (0..n).collect();
            let p = example(n, seed);
            let best = (0usize..1 << n)
                .filter_map(|mask| {
                    let x = (0..n).map(|j| ((mask >> j) & 1) as f64).collect();
                    candidate(&p, x, &ids, 0.).map(|q| q.objective)
                })
                .min_by(f64::total_cmp)
                .unwrap();
            let x = minimize(&p, n, &|| false).unwrap_or_else(|| panic!("seed {seed}"));
            let point = candidate(&p, x, &ids, 0.).unwrap();
            assert_eq!(point.objective, best, "seed {seed}");
        }
    }

    #[test]
    fn all_bits_interruption_and_frontier_limits() {
        let p = example(N, 0);
        assert_eq!(minimize(&p, N, &|| false).unwrap(), vec![1.; N]);
        let calls = std::cell::Cell::new(0);
        assert!(
            minimize(&p, N, &|| {
                calls.set(calls.get() + 1);
                calls.get() > 4
            })
            .is_none()
        );
        assert!(minimize(&example(N + 1, 0), N + 1, &|| false).is_none());
        let mut adj = [(1u128 << (WIDTH + 2)) - 1; WIDTH + 2];
        for (j, neighbors) in adj.iter_mut().enumerate() {
            *neighbors ^= 1u128 << j;
        }
        assert!(plan(&adj, &mut [Step::default(); WIDTH + 2]).is_none());
    }
}
