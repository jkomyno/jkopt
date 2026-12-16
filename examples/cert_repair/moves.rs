//! Single-coordinate repair moves for an integer guess on exact face rows.
//!
//! The rows are `[A; I]`: the last `guess.len()` rows hold one term on their own
//! column and define the target box. Every bit `2 * j + 1` stands for raising
//! `x[j]` and `2 * j` for lowering it. Disjoint greedy packings of the rows the
//! guess fails give lower bounds on the coordinates any repair must change,
//! counted by column (unsigned) or by direction bit (signed).

use std::time::Instant;

use super::Row;

/// Inclusive integer bounds on one coordinate; `None` is infinite.
type Bounds = (Option<i128>, Option<i128>);

/// A failed row and the direction bits that help it within the target box.
type Incidence = (usize, Vec<usize>);

/// Builds a candidate from `guess` by clamping it into the target box and
/// then making up to four passes of exact single moves, and returns it with the
/// unsigned and signed packing bounds.
///
/// A move sets one coordinate so a violated row reaches its violated endpoint
/// exactly, and stays in the target box. Each violated row takes its largest
/// move by (priority bit, failed rows helped by the bit, coefficient magnitude,
/// column, new value); with `prioritize`, the bits of the signed packing rank
/// first, but every other move stays available. The candidate is not checked
/// against the rows: the caller must replay it exactly.
///
/// Returns `None` when a row has an out-of-range or repeated column or empty
/// bounds, the box rows are not one term on their own column, a failed row
/// has no helpful direction, an `i128` operation overflows, a packing fails
/// its independent validation, or `deadline` passes.
pub(super) fn repair(
    rows: &[Row],
    guess: &[i128],
    prioritize: bool,
    deadline: Instant,
) -> Option<(Vec<i128>, usize, usize)> {
    let n = guess.len();

    if rows.iter().any(|row| !well_formed(row, n)) {
        return None;
    }

    let boxes = boxes(rows, n)?;
    let failed = failed_rows(rows, guess, &boxes)?;

    if failed.iter().any(|(_, bits)| bits.is_empty()) {
        return None;
    }

    let unsigned = pack(&failed, n, false);
    let signed = pack(&failed, n, true);

    if !valid_packing(rows, guess, &boxes, &unsigned, false)
        || !valid_packing(rows, guess, &boxes, &signed, true)
    {
        return None;
    }

    let mut helps = vec![0_usize; 2 * n];

    let mut priority = vec![false; 2 * n];

    for &bit in failed.iter().flat_map(|(_, bits)| bits) {
        helps[bit] += 1;
    }

    if prioritize {
        for &bit in signed.iter().flat_map(|(_, bits)| bits) {
            priority[bit] = true;
        }
    }

    let mut x: Vec<i128> = guess
        .iter()
        .zip(&boxes)
        .map(|(&v, &(lo, hi))| {
            let v = lo.map_or(v, |l| v.max(l));
            hi.map_or(v, |h| v.min(h))
        })
        .collect();

    for _ in 0..4 {
        let mut clean = true;

        for row in rows {
            if Instant::now() >= deadline {
                return None;
            }

            let gap = gap(row, &x)?;

            if gap == 0 {
                continue;
            }

            clean = false;
            let mut best = None;

            for &(j, a) in &row.terms {
                if a == 0 || gap.checked_rem(a)? != 0 {
                    continue;
                }

                let v = x[j].checked_add(gap.checked_div(a)?)?;
                let (lo, hi) = boxes[j];

                if lo.is_some_and(|l| v < l) || hi.is_some_and(|h| v > h) {
                    continue;
                }

                let bit = 2 * j + usize::from(v > x[j]);
                best = best.max(Some((priority[bit], helps[bit], a.unsigned_abs(), j, v)));
            }

            if let Some((.., j, v)) = best {
                x[j] = v;
            }
        }

        if clean {
            break;
        }
    }

    Some((x, unsigned.len(), signed.len()))
}

/// Whether the row's columns are distinct and below `n` and its bounds meet.
fn well_formed(row: &Row, n: usize) -> bool {
    let mut columns: Vec<usize> = row.terms.iter().map(|&(j, _)| j).collect();
    columns.sort_unstable();

    columns.windows(2).all(|w| w[0] < w[1])
        && columns.last().is_none_or(|&j| j < n)
        && !matches!((row.lo, row.hi), (Some(lo), Some(hi)) if lo > hi)
}

/// Only unit identity rows define the box. Never round endpoints inward:
/// the packing bound must hold even for off-grid competitors.
fn boxes(rows: &[Row], n: usize) -> Option<Vec<Bounds>> {
    rows.get(rows.len().checked_sub(n)?..)?
        .iter()
        .enumerate()
        .map(|(j, row)| (row.terms == [(j, 1)]).then_some((row.lo, row.hi)))
        .collect()
}

/// Signed distance from the row activity at `x` to its violated endpoint, or
/// zero when the row holds.
fn gap(row: &Row, x: &[i128]) -> Option<i128> {
    let activity = row.terms.iter().try_fold(0_i128, |sum, &(j, a)| {
        sum.checked_add(a.checked_mul(*x.get(j)?)?)
    })?;

    match (row.lo, row.hi) {
        (Some(lo), _) if activity < lo => lo.checked_sub(activity),
        (_, Some(hi)) if activity > hi => hi.checked_sub(activity),
        _ => Some(0),
    }
}

/// Lists the rows `guess` violates, box rows included, with their helpful
/// direction bits, stably sorted by bit count.
fn failed_rows(rows: &[Row], guess: &[i128], boxes: &[Bounds]) -> Option<Vec<Incidence>> {
    let mut failed: Vec<Incidence> = Vec::new();

    for (r, row) in rows.iter().enumerate() {
        let gap = gap(row, guess)?;

        if gap == 0 {
            continue;
        }

        let bits = row
            .terms
            .iter()
            .filter(|&&(_, a)| a != 0)
            .filter_map(|&(j, a)| {
                let (lo, hi) = boxes[j];

                if (a > 0) == (gap > 0) {
                    hi.is_none_or(|h| guess[j] < h).then_some(2 * j + 1)
                } else {
                    lo.is_none_or(|l| guess[j] > l).then_some(2 * j)
                }
            })
            .collect();
        failed.push((r, bits));
    }

    failed.sort_by_key(|(_, bits)| bits.len());
    Some(failed)
}

/// Greedily keeps the failed rows whose bits, or columns when unsigned, are
/// disjoint from those of the rows kept before them.
fn pack(failed: &[Incidence], n: usize, signed: bool) -> Vec<Incidence> {
    let key = |bit: usize| if signed { bit } else { bit / 2 };

    let mut used = vec![false; 2 * n];
    let mut packed = Vec::new();

    for incidence in failed {
        if incidence.1.iter().all(|&bit| !used[key(bit)]) {
            for &bit in &incidence.1 {
                used[key(bit)] = true;
            }

            packed.push(incidence.clone());
        }
    }

    packed
}

/// Rederives each packed row's violation and helpful bits from the guess and
/// coefficient signs, and checks that every stored set is nonempty, complete
/// and disjoint from the others by bit (`signed`) or by column.
fn valid_packing(
    rows: &[Row],
    guess: &[i128],
    boxes: &[Bounds],
    packed: &[Incidence],
    signed: bool,
) -> bool {
    let mut used = vec![false; 2 * guess.len()];

    packed.iter().all(|(r, bits)| {
        let Some(row) = rows.get(*r) else {
            return false;
        };
        let activity = row.terms.iter().try_fold(0_i128, |sum, &(j, a)| {
            a.checked_mul(*guess.get(j)?)
                .and_then(|t| t.checked_add(sum))
        });
        let Some(activity) = activity else {
            return false;
        };

        let need: i128 = if row.lo.is_some_and(|lo| activity < lo) {
            1
        } else if row.hi.is_some_and(|hi| activity > hi) {
            -1
        } else {
            return false;
        };

        let mut expected: Vec<usize> = row
            .terms
            .iter()
            .filter_map(|&(j, a)| {
                let &(lo, hi) = boxes.get(j)?;

                match a.signum() * need {
                    1 if hi.is_none_or(|h| guess[j] < h) => Some(2 * j + 1),
                    -1 if lo.is_none_or(|l| guess[j] > l) => Some(2 * j),
                    _ => None,
                }
            })
            .collect();

        let mut stored = bits.clone();

        expected.sort_unstable();
        stored.sort_unstable();

        !stored.is_empty()
            && stored == expected
            && stored.iter().all(|&bit| {
                let key = if signed { bit } else { bit / 2 };
                !std::mem::replace(&mut used[key], true)
            })
    })
}

#[cfg(test)]
mod tests {
    use std::time::Duration;

    use super::*;

    fn row(terms: &[(usize, i128)], lo: Option<i128>, hi: Option<i128>) -> Row {
        Row {
            terms: terms.to_vec(),
            lo,
            hi,
        }
    }

    fn later() -> Instant {
        Instant::now() + Duration::from_secs(60)
    }

    /// `z1 + z2 >= 1` and `-z1 + z3 >= 1` over free `z`.
    fn opposite() -> Vec<Row> {
        vec![
            row(&[(0, 1), (1, 1)], Some(1), None),
            row(&[(0, -1), (2, 1)], Some(1), None),
            row(&[(0, 1)], None, None),
            row(&[(1, 1)], None, None),
            row(&[(2, 1)], None, None),
        ]
    }

    #[test]
    fn opposite_directions_on_one_column_attain_the_signed_bound() {
        let rows = opposite();
        let guess = [0; 3];

        for prioritize in [false, true] {
            let (x, unsigned, signed) = repair(&rows, &guess, prioritize, later()).unwrap();
            let changed = guess.iter().zip(&x).filter(|(g, v)| g != v).count();

            assert_eq!((unsigned, signed), (1, 2));
            assert!(rows.iter().all(|r| gap(r, &x) == Some(0)));
            assert_eq!(changed, signed);
        }
    }

    #[test]
    fn box_edits_are_counted_and_the_guess_is_kept() {
        // x0 + x1 <= 4 with x0 in [0, 3] and x1 in [1, 5].
        let rows = vec![
            row(&[(0, 1), (1, 1)], None, Some(4)),
            row(&[(0, 1)], Some(0), Some(3)),
            row(&[(1, 1)], Some(1), Some(5)),
        ];
        let guess = vec![7, 0];

        assert_eq!(
            repair(&rows, &guess, true, later()),
            Some((vec![3, 1], 2, 2))
        );
        assert_eq!(guess, [7, 0]);

        // At its upper bound x0 has no direction toward x0 >= 5.
        let rows = vec![
            row(&[(0, 1)], Some(5), None),
            row(&[(0, 1)], Some(0), Some(3)),
        ];

        assert_eq!(repair(&rows, &[3], true, later()), None);
    }

    #[test]
    fn validation_rejects_a_reversed_incidence_sign() {
        let rows = opposite();
        let guess = [0; 3];
        let boxes = boxes(&rows, 3).unwrap();
        let failed = failed_rows(&rows, &guess, &boxes).unwrap();

        for signed in [false, true] {
            let mut packed = pack(&failed, 3, signed);

            assert!(valid_packing(&rows, &guess, &boxes, &packed, signed));
            packed[0].1[0] ^= 1;
            assert!(!valid_packing(&rows, &guess, &boxes, &packed, signed));
        }

        let signed = pack(&failed, 3, true);

        assert!(!valid_packing(&rows, &guess, &boxes, &signed, false));
    }
}
