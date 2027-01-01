//! Infer the origins of stock, purchase and resale columns
//! from their incidence in service and spending rows. These hints
//! select coordinates only. The reader still checks the entire model.

use super::super::reduce::{consecutive, movable, shifted};
use super::{LIFE, Problem, model::shape};

// The reader caps both dimensions at 2048 and service life at LIFE.
#[derive(Default)]
struct Item {
    period: Option<u16>,
    next: Option<u16>,
    credit: u16,
    ages: u8,
    reverse: bool,
}

pub(in crate::pdlp::milp) fn orientations(
    p: &Problem,
    ids: &[usize],
    stop: &dyn Fn() -> bool,
) -> Option<impl Iterator<Item = Option<bool>>> {
    if !shape(p, ids) || p.objective().iter().filter(|&&c| c != 0.).take(4).count() < 4 {
        return None;
    }
    // No directions can change if there are neither switches
    // nor movable counters. Avoid building a period table then.
    let vars = p.var_bounds();

    if !ids.iter().any(|&j| {
        let (l, h) = (vars.lower()[j], vars.upper()[j]);
        consecutive(l, h) || movable(l, h)
    }) {
        return None;
    }

    let rows = p.row_bounds();
    let a = p.constraints();
    let price = p.objective();
    let mut cols = price
        .iter()
        .map(|&c| Item {
            reverse: c < 0.,
            ..Item::default()
        })
        .collect::<Vec<_>>();

    let mut pairs = 0;

    for r in 0..p.num_rows() {
        if r % 256 == 0 && stop() {
            return None;
        }
        let (ix, v) = a.row(r);

        if ix.len() < 3 || rows.lower()[r] == rows.upper()[r] {
            continue;
        }

        let mut priced = ix.iter().filter(|&&j| price[j as usize] != 0.);

        match (priced.next(), priced.next()) {
            (Some(&j), None) if ix.len() <= LIFE + 1 => {
                // All ages contributing to one service share a shortage.
                for &k in ix {
                    if k != j {
                        cols[k as usize].ages = (ix.len() - 1) as u8;
                    }
                }
            }
            (Some(_), Some(_)) if priced.next().is_none() => pairs += 1,
            (None, None) => {
                // Assume a charge until we can identify resale credits.
                for (&j, &w) in ix.iter().zip(v) {
                    let unit = &mut cols[j as usize];

                    // A second currency unit may leave an equivalent
                    // budget with different decimal coefficients. Use
                    // the first incidence for the period label.
                    if unit.period.is_none() {
                        unit.period = Some(r as u16);
                        unit.reverse = (w < 0.) == rows.upper()[r].is_finite();
                    }
                }
            }
            _ => return None,
        }
    }

    if !(2..=32).contains(&pairs) {
        return None;
    }

    let mut previous = vec![false; p.num_rows()];

    for r in 0..p.num_rows() {
        let (ix, _) = a.row(r);

        if ix.len() != 3 || rows.lower()[r] != rows.upper()[r] {
            continue;
        }

        // The carried unit and the sale appear in the same budget.
        // Its predecessor is charged in the previous period.
        let mut items = ix.iter().map(|&j| j as usize);
        let sale = items.clone().find(|&j| cols[j].ages == 0)?;
        let t = cols[sale].period?;
        let old = items.clone().find(|&j| cols[j].period != Some(t))?;
        let kept = items.find(|&j| j != old && j != sale)?;
        previous[usize::from(t)] = true;
        cols[sale].reverse ^= true;
        cols[old].next = Some(kept as u16);
    }

    // Translate wider counters only by their lower endpoint. Only
    // switches have a second orientation. Use exactly the same map
    // in the opening balance and in the final column selection.
    let direction = move |j: usize, item: &Item| {
        let (l, h) = (vars.lower()[j], vars.upper()[j]);

        if consecutive(l, h) {
            Some(item.reverse)
        } else {
            movable(l, h).then_some(false)
        }
    };

    let mut opening = None;
    let mut credits = 0_u16;

    for r in 0..p.num_rows() {
        let (ix, v) = a.row(r);
        let &[x, y] = ix else { continue };

        if rows.lower()[r] != rows.upper()[r] {
            continue;
        }

        let (mut active, mut other) = (x as usize, y as usize);

        if cols[active].ages == 0 {
            std::mem::swap(&mut active, &mut other);
        }
        let Some(t) = cols[other].period else {
            // Terminal disposal copies the active stock.
            cols[other].reverse = cols[active].reverse != ((v[0] < 0.) == (v[1] < 0.));
            continue;
        };
        // At entry the only purchase is the one with a full useful
        // life ahead. All later same-period pairs are purchases.
        let sale = cols[active].period != Some(t)
            || (!previous[usize::from(t)]
                && (1..cols[active].ages)
                    .try_fold(active, |j, _| cols[j].next.map(usize::from))
                    .is_none());
        cols[other].reverse ^= sale;

        if sale
            && !previous[usize::from(t)]
            && cols[active].period == Some(t)
            && vars.lower()[other] > 0.
            && direction(other, &cols[other]) == Some(false)
        {
            // A mandatory sale of opening stock can keep its original
            // origin. In later periods the preceding stock is variable.
            if *opening.get_or_insert(t) != t || credits.count_ones() as usize >= 2 * (LIFE - 1) {
                return None;
            }
            cols[other].credit = credits.checked_add(1)?;
            credits |= cols[other].credit;
        }
    }

    // Removing compulsory sales can make the opening balance
    // unrepresentable. Try moving all endpoints, then leaving
    // opening sales in place. At most two classes of LIFE ages.
    let mut keep = 0;

    if let Some(t) = opening {
        let r = usize::from(t);
        let (ix, w) = a.row(r);
        let side = if rows.upper()[r].is_finite() {
            rows.upper()[r]
        } else {
            rows.lower()[r]
        };

        keep = std::iter::once(0)
            .chain((1..=credits).rev())
            .take_while(|_| !stop())
            .find(|&mask| {
                let terms = ix.iter().zip(w).filter_map(|(&j, &v)| {
                    let j = j as usize;
                    let origin = if direction(j, &cols[j])? {
                        vars.upper()[j]
                    } else {
                        vars.lower()[j]
                    };
                    (origin != 0. && cols[j].credit & mask == 0).then_some([origin, v])
                });
                shifted(side, terms).is_some()
            })?;
    }

    Some(
        cols.into_iter()
            .enumerate()
            .map(move |(j, c)| direction(j, &c).filter(|_| c.credit & keep == 0)),
    )
}
