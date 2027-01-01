//! Candidate covers. The pricing and enumeration code establishes
//! the lower bound separately. Neither search can reject a column.

use super::{MASK_BITS, Overlap, ROWS, Row, Set, WIDTH};
use crate::pdlp::milp::random_index;

impl Row<'_> {
    fn projection_scale(&self) -> f64 {
        1. / self
            .terms
            .iter()
            .map(|&(_, w)| f64::from(w).powi(2))
            .sum::<f64>()
    }

    fn project(&self, y: &mut [f64], target: f64, scale: f64) -> f64 {
        let mut gap = target;

        for &(j, w) in self.terms {
            gap -= y[usize::from(j)] * f64::from(w);
        }
        let step = gap * scale;

        for &(j, w) in self.terms {
            y[usize::from(j)] += step * f64::from(w);
        }

        gap
    }
}

// For strongly coupled rows a common point close to all demand
// hyperplanes can round to a smaller cover than a greedy selection.
// Aim for equality even on rows with surplus, then verify every row.
pub(super) fn project(
    rows: &[Row<'_>],
    y: &mut [f64],
    bound: usize,
    stop: &impl Fn() -> bool,
) -> Option<(Set, usize)> {
    let n = y.len();
    let mut last = [0.; WIDTH];
    let mut steps = [0.; ROWS];

    for (r, step) in rows.iter().zip(&mut steps) {
        *step = r.projection_scale();
    }

    let mut best = [false; WIDTH];
    let mut size = n + 1;

    for sweep in 0..16 {
        if sweep >= 8 && size <= n {
            break;
        }

        if stop() {
            return None;
        }

        last[..n].copy_from_slice(y);

        for (r, &step) in rows.iter().zip(&steps) {
            r.project(y, r.demand as f64, step);
        }

        // Extrapolate the net movement of a whole sweep. Relaxing each
        // row separately can undo most of the progress on nearby rows.
        if sweep > 0 {
            for (v, &prior) in y.iter_mut().zip(&last) {
                *v += 0.75 * (*v - prior);
            }
        }

        let mut x = [false; WIDTH];
        let mut k = 0;

        for (b, v) in x.iter_mut().zip(y.iter_mut()) {
            *v = v.clamp(0., 1.);
            *b = *v >= 0.5;
            k += usize::from(*b);
        }

        if k < size && rows.iter().all(|r| r.missing(&x) <= 0) {
            best = x;
            size = k;

            if k == bound {
                break;
            }
        }
    }

    (size <= n).then_some((best, size))
}

const OFFERS: usize = 8;

// How many units would dropping each included switch lose after
// each proposed addition? For an addition with weight v in this row,
// the surplus is max(0, v - deficit). It absorbs that much of a drop.
// Scan the sparse row once per direction for the whole shortlist.
// The spare slot collects weights outside the shortlist.
pub(super) fn losses(
    rows: &[Row<'_>],
    x: &Set,
    prices: &[u16],
    offers: &[usize],
) -> [[f32; OFFERS]; WIDTH] {
    let mut slot = [OFFERS; WIDTH];

    for (i, &j) in offers.iter().enumerate() {
        slot[j] = i;
    }

    let mut cost = [[0.; OFFERS]; WIDTH];

    for (r, &price) in rows.iter().zip(prices) {
        let mut deficit = r.demand;
        let mut added = [0f32; OFFERS + 1];

        for &(j, w) in r.terms {
            let j = j as usize;

            if x[j] {
                deficit -= i64::from(w);
            } else {
                added[slot[j]] = f32::from(w);
            }
        }

        let slack: [f32; OFFERS] = std::array::from_fn(|t| (added[t] - deficit as f32).max(0.));

        for &(j, w) in r.terms {
            let j = j as usize;

            if x[j] {
                for (value, &surplus) in cost[j].iter_mut().zip(&slack) {
                    *value += f32::from(price) * (f32::from(w) - surplus).max(0.);
                }
            }
        }
    }

    cost
}

// Independent columns modulo two are independent over the reals.
// Thus the equalities uniquely determine the counts for these
// classes. Dependence here is only a reason to try other counts,
// never evidence against a point or a bound.
fn independent(mut column: u64, pivots: &mut [u64; MASK_BITS]) -> bool {
    while column != 0 {
        let at = &mut pivots[column.trailing_zeros() as usize];

        if *at == 0 {
            *at = column;
            return true;
        }
        column ^= *at;
    }
    false
}

// Pack the column restricted to tight rows into one word. Switches
// in the same class make identical contributions. Estimate the
// class counts by projecting the existing fractional point onto the
// required equalities. Rounding can fail even when a solution exists.
pub(super) fn grouped(
    rows: &[Row<'_>],
    y: &mut [f64],
    overlap: &Overlap,
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<Set> {
    let n = y.len();
    let mut masks = [0_u64; WIDTH];
    let mut width = n;
    let tight = overlap.tight();

    let mut parity = 0u64;
    let mut offset = 0;
    let mut projections = [(0., 0.); MASK_BITS];

    for (&i, params) in tight.iter().zip(&mut projections) {
        let r = &rows[usize::from(i)];
        width += 1 + r.terms.len();

        // One bit suffices for a uniform row. Otherwise reserve enough
        // bits for the full weight. Stop proposing if it does not fit.
        let unit = r.terms[0].1;
        let uniform = r.terms.iter().all(|t| t.1 == unit);
        let (bits, target) = if uniform {
            let w = usize::from(unit);
            (1, (r.demand as usize).div_ceil(w) * w)
        } else {
            let max = r.terms.iter().map(|t| t.1).max()?;
            (u16::BITS - max.leading_zeros(), r.demand as usize)
        };

        if offset + bits > u64::BITS {
            return None;
        }

        *params = (target as f64, r.projection_scale());

        for &(j, w) in r.terms {
            let value = if uniform { 1 } else { u64::from(w) };
            masks[usize::from(j)] |= value << offset;
        }

        parity |= 1 << offset;
        offset += bits;
    }

    for _ in 0..128 {
        *work = work.checked_sub(width)?;

        if stop() {
            return None;
        }

        let mut worst = 0_f64;

        for (&i, &(target, scale)) in tight.iter().zip(&projections) {
            let row = &rows[usize::from(i)];
            worst = worst.max(row.project(y, target, scale).abs());
        }
        if worst < 0.01 {
            break;
        }
    }

    let mut order = std::array::from_fn::<_, WIDTH, _>(|j| j);
    order[..n].sort_unstable_by(|&a, &b| {
        masks[a]
            .cmp(&masks[b])
            .then_with(|| y[b].total_cmp(&y[a]))
            .then(a.cmp(&b))
    });
    let mut x = [false; WIDTH];
    let mut count = 0;

    let mut pivots = [0u64; MASK_BITS];
    let mut unique = true;

    for class in order[..n].chunk_by(|&a, &b| masks[a] == masks[b]) {
        unique = unique && independent(masks[class[0]] & parity, &mut pivots);
        let quota = class.iter().map(|&j| y[j]).sum::<f64>().round() as usize;

        for &j in class.get(..quota)? {
            x[j] = true;
        }
        count += quota;
    }

    if count != overlap.bound || tight.iter().any(|&i| rows[usize::from(i)].missing(&x) > 0) {
        return None;
    }

    // At first, preserve the proposed counts. If uniqueness is
    // unclear, allow other swaps after one move per column.
    let preserve = if unique { usize::MAX } else { n };
    walk(rows, n, &mut x, Some((&masks, preserve)), work, stop)?.then_some(x)
}

// The unrestricted search starts by dropping a switch from the full cover.
pub(super) fn exchange(
    rows: &[Row<'_>],
    n: usize,
    best: &mut Set,
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    walk(rows, n, best, None, work, stop)
}

// Exchange one for one, charging more each time a row goes short.
// Break near ties reproducibly. Only exact deficits accept a point.
// A grouped start already has the desired size and never drops alone.
fn walk(
    rows: &[Row<'_>],
    n: usize,
    best: &mut Set,
    groups: Option<(&[u64; WIDTH], usize)>,
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    let mut x = *best;
    let mut free_at = [0; WIDTH];
    let mut prices = [1u16; ROWS];
    let mut draw = random_index(521675);
    let width = n + rows.iter().map(|r| 1 + r.terms.len()).sum::<usize>();
    let mut dropped = None;
    let mut protected = None;

    // Reserve scans for the remaining work. Both move limits keep
    // prices below u16::MAX even for a row that always goes short.
    let moves = if groups.is_some() {
        (*work / 2 / width).min(2048)
    } else {
        (*work / 4 / width).clamp(256, 1024)
    };

    for turn in 0..=moves {
        if stop() {
            return None;
        }

        *work = work.checked_sub(width)?;
        let mut gain = [0.; WIDTH];
        let mut offers = [0usize; WIDTH];
        let mut count = 0;
        let mut feasible = true;

        for (r, price) in rows.iter().zip(&mut prices) {
            let gap = r.missing(&x);

            if gap <= 0 {
                continue;
            }

            feasible = false;
            *price += 1;

            for &(j, w) in r.terms {
                let j = j as usize;

                if !x[j] && Some(j) != dropped && turn >= free_at[j] {
                    if gain[j] == 0. {
                        offers[count] = j;
                        count += 1;
                    }
                    gain[j] += f64::from(*price) * gap.min(i64::from(w)) as f64;
                }
            }
        }

        if feasible && (groups.is_some() || dropped.is_some()) {
            *best = x;
            return Some(true);
        }

        if count == 0 {
            if groups.is_some() {
                continue;
            }

            if let Some(j) = dropped {
                offers[0] = j;
                count = 1;
            }
        }

        if count > OFFERS {
            let mut rank = [0.; WIDTH];

            for &j in &offers[..count] {
                rank[j] = gain[j] * (1. + draw(65536) as f64 / 262144.);
            }

            offers[..count].select_nth_unstable_by(OFFERS, |&i, &j| rank[j].total_cmp(&rank[i]));
            count = OFFERS;
        }

        let offers = &offers[..count];
        let cost = losses(rows, &x, &prices, offers);
        let mut minimum = f64::INFINITY;
        let mut next = None;

        for i in 0..n {
            if !x[i] || Some(i) == protected || turn < free_at[i] {
                continue;
            }

            // The first pass has no addition and uses the unadjusted drop loss.
            for (t, &loss) in cost[i][..count.max(1)].iter().enumerate() {
                let add = offers.get(t).copied();

                if let Some((masks, preserve)) = groups
                    && turn < preserve
                    && !add.is_some_and(|j| masks[i] == masks[j])
                {
                    continue;
                }

                let delta = f64::from(loss) * (1. + draw(65536) as f64 / 524288.)
                    - add.map_or(0., |j| gain[j]);

                if delta < minimum {
                    minimum = delta;
                    next = Some((i, add));
                }
            }
        }

        let Some((i, add)) = next else {
            if groups.is_some() {
                continue;
            }
            return Some(false);
        };
        x[i] = false;

        if let Some(j) = add {
            x[j] = true;

            // In a small class, avoid undoing either of the last two swaps.
            if groups.is_some() {
                free_at[i] = turn + 3;
                free_at[j] = turn + 3;
            }
        }

        dropped = Some(i);
        protected = add;
    }
    Some(false)
}
