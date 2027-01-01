//! Candidate covers. The pricing and enumeration code establishes
//! the lower bound separately. Neither search can reject a column.

use super::{ROWS, Row, Set, WIDTH};
use crate::pdlp::milp::random_index;

// For strongly coupled rows a common point close to all demand
// hyperplanes can round to a smaller cover than a greedy selection.
// Aim for equality even on rows with surplus, then verify every row.
pub(super) fn project(
    rows: &[Row<'_>],
    n: usize,
    bound: usize,
    stop: &impl Fn() -> bool,
) -> Option<(Set, usize)> {
    let mut y = [0.5; WIDTH];
    let mut steps = [0.; ROWS];

    for (r, step) in rows.iter().zip(&mut steps) {
        *step = 1.
            / r.terms
                .iter()
                .map(|&(_, w)| f64::from(w).powi(2))
                .sum::<f64>();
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

        let last = y;

        for (r, &step) in rows.iter().zip(&steps) {
            let mut gap = r.demand as f64;

            for &(j, w) in r.terms {
                gap -= y[j as usize] * f64::from(w);
            }
            let delta = step * gap;

            for &(j, w) in r.terms {
                y[j as usize] += delta * f64::from(w);
            }
        }

        // Extrapolate the net movement of a whole sweep. Relaxing each
        // row separately can undo most of the progress on nearby rows.
        if sweep > 0 {
            for (v, &prior) in y[..n].iter_mut().zip(&last) {
                *v += 0.75 * (*v - prior);
            }
        }

        let mut x = [false; WIDTH];
        let mut k = 0;

        for (b, v) in x.iter_mut().zip(&mut y[..n]) {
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

// First drop one switch. Then exchange one for one, charging more
// for each time a row goes short. Break near ties reproducibly and
// avoid reversing the previous move if another repair is available.
// All f32 quantities are rankings. Only exact deficits accept a point.
pub(super) fn exchange(
    rows: &[Row<'_>],
    n: usize,
    best: &mut Set,
    work: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    let mut x = *best;
    let mut prices = [1u16; ROWS];
    let mut draw = random_index(521675);
    let width = n + rows.iter().map(|r| 1 + r.terms.len()).sum::<usize>();
    let mut dropped = None;
    let mut protected = None;

    // Spend up to a quarter of the remaining scans on extra moves
    // beyond the usual short search, under the same total work cap.
    let moves = (*work / 4 / width).clamp(256, 1024);

    for _ in 0..=moves {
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

                if !x[j] && Some(j) != dropped {
                    if gain[j] == 0. {
                        offers[count] = j;
                        count += 1;
                    }
                    gain[j] += f64::from(*price) * gap.min(i64::from(w)) as f64;
                }
            }
        }

        if let Some(j) = dropped {
            if feasible {
                *best = x;
                return Some(true);
            }

            if count == 0 {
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
            if !x[i] || Some(i) == protected {
                continue;
            }

            // The first pass has no addition and uses the unadjusted drop loss.
            for (t, &loss) in cost[i][..count.max(1)].iter().enumerate() {
                let add = offers.get(t).copied();
                let delta = f64::from(loss) * (1. + draw(65536) as f64 / 524288.)
                    - add.map_or(0., |j| gain[j]);

                if delta < minimum {
                    minimum = delta;
                    next = Some((i, add));
                }
            }
        }

        let Some((i, add)) = next else {
            return Some(false);
        };
        x[i] = false;

        if let Some(j) = add {
            x[j] = true;
        }

        dropped = Some(i);
        protected = add;
    }
    Some(false)
}
