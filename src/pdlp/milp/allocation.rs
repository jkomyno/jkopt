//! Certify max-min allocations by counting items and matching value thresholds.
//! For any target, each recipient needs at least as many items as its
//! highest-valued prefix reaching that target. Ignore competition for this
//! bound, then require a disjoint allocation attaining it.

use super::{
    Incumbent, Problem, candidate,
    units::{parts, quotient},
};
use crate::Sense;

mod bundles;

#[derive(Clone, Copy)]
struct Choice {
    // At most 512 item rows and 65536 columns. Keep rewards up to
    // 10^9 compact here and widen before adding across items.
    item: u16,
    column: u16,
    value: u32,
}

impl Choice {
    fn item(self) -> usize {
        usize::from(self.item)
    }
    fn column(self) -> usize {
        usize::from(self.column)
    }
    fn value(self) -> u64 {
        u64::from(self.value)
    }
}

pub(super) fn solve(p: &Problem, ids: &[usize], expired: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();

    if ids.len() + 1 != n || n > 65_536 || p.num_rows() > 512 || expired() {
        return None;
    }

    let level = p.objective().iter().position(|&c| c != 0.)?;
    let c = p.objective()[level];

    if !matches!(
        (p.sense(), c),
        (Sense::Maximize, 1.) | (Sense::Minimize, -1.)
    ) || ids.iter().any(|&j| {
        j == level
            || p.objective()[j] != 0.
            || p.var_bounds().lower()[j] != 0.
            || p.var_bounds().upper()[j] != 1.
    }) {
        return None;
    }

    // Every binary belongs to exactly one item. A zero-value assignment
    // can appear in the item row alone.
    let bounds = p.row_bounds();
    let mut count = 0;
    for (&lo, &hi) in bounds.lower().iter().zip(bounds.upper()) {
        if lo == hi {
            count += 1;
        } else if !matches!((lo, hi), (0., f64::INFINITY) | (f64::NEG_INFINITY, 0.)) {
            return None;
        }
    }
    if count == 0 || count == p.num_rows() {
        return None;
    }
    let mut item = vec![None; n];
    let mut defaults = Vec::with_capacity(count);
    let mut copies = Vec::new();
    let mut recipients = Vec::with_capacity(p.num_rows() - count);
    let mut choice_count = 0;
    let mut exponent = 0;

    for i in 0..p.num_rows() {
        let (cols, values) = p.constraints().row(i);

        let lo = bounds.lower()[i];
        let hi = bounds.upper()[i];
        if lo == hi {
            // A reversed two-way choice can read x = y. This is
            // still an assignment if one bit has no utility anywhere.
            if lo == 0. {
                let &[a, b] = cols else {
                    return None;
                };
                if values[0] != -values[1] {
                    return None;
                }
                copies.push((a as usize, b as usize));
            } else if values.iter().any(|&a| a != lo) {
                return None;
            }
            for &j in cols {
                let j = j as usize;
                if j == level || item[j].replace(defaults.len() as u16).is_some() {
                    return None;
                }
            }
            defaults.push(*cols.first()? as usize);
        } else {
            // The common utility variable fixes both the orientation
            // and the unit of the entire recipient inequality.
            let k = cols.iter().position(|&j| j as usize == level)?;
            let scale = -values[k];
            if (scale > 0.) != (lo == 0.) {
                return None;
            }
            // Quotients must be exact. The powers of two in any
            // exact utility a/scale subtract, so one common unit
            // preserves comparisons across recipients.
            if !scale.is_normal() || !values.iter().all(|v| v.is_normal()) {
                return None;
            }
            let smallest = values.iter().map(|&a| parts(a).1).min()?;
            exponent = exponent.min(smallest - parts(scale).1);
            choice_count += cols.len() - 1;
            recipients.push((i, scale));
        }
    }

    if choice_count > ids.len() {
        return None;
    }

    let unit = 2_f64.powi(exponent);
    if !unit.is_normal() {
        return None;
    }
    // Every utility row has one level entry and one entry per
    // valued option. Store each sorted list in the same allocation.
    let mut choices = Vec::with_capacity(choice_count);
    for &(row, scale) in &recipients {
        let (cols, values) = p.constraints().row(row);
        let start = choices.len();

        for (&j, &a) in cols.iter().zip(values) {
            let column = j as usize;

            if column == level {
                continue;
            }
            // With at most 2^16 entries, all sums are exact in f64.
            let value = quotient(a, scale)? / unit;
            if !(1.0..=1e9).contains(&value) || value.fract() != 0. {
                return None;
            }
            choices.push(Choice {
                item: item[column].take()?,
                column: column as u16,
                value: value as u32,
            });
        }
        // An empty preference list imposes a zero ceiling on the
        // common utility. Allocation then uses the item defaults.
        choices[start..].sort_unstable_by_key(|x| (std::cmp::Reverse(x.value), x.item));
    }
    let mut tail = choices.as_slice();
    let mut preferences = Vec::with_capacity(recipients.len());
    for (row, _) in recipients {
        let (list, rest) = tail.split_at(p.constraints().row(row).0.len() - 1);
        preferences.push(list);
        tail = rest;
    }

    for (spare, active) in &mut copies {
        if item[*spare].is_none() {
            if item[*active].is_none() {
                return None;
            }
            std::mem::swap(spare, active);
        }
    }
    drop(item);
    let (value, columns) = allocate(&preferences, defaults, expired)?;
    drop(choices);

    let mut x = vec![0.; n];
    x[level] = value as f64 * unit;

    for j in columns {
        x[j] = 1.;
    }

    for (spare, active) in copies {
        x[spare] = x[active];
    }
    candidate(p, x, ids, 0.)
}

fn allocate(
    preferences: &[&[Choice]],
    mut columns: Vec<usize>,
    expired: impl Fn() -> bool,
) -> Option<(u64, Vec<usize>)> {
    let mut lower = 0;
    let mut slot_count = 0;
    let mut upper = preferences
        .iter()
        .map(|options| options.iter().map(|x| x.value()).sum::<u64>())
        .min()?
        + 1;

    while upper - lower > 1 {
        let target = lower + (upper - lower) / 2;
        let mut required = 0;

        for &options in preferences {
            let mut value = 0;

            for choice in options {
                value += choice.value();
                required += 1;

                if value >= target {
                    break;
                }
            }
        }
        if required > columns.len() {
            upper = target;
        } else {
            lower = target;
            slot_count = required;
        }
    }

    // Each slot accepts an item at least as valuable as its prefix
    // entry. Only the last slot needs the remaining value. A failed
    // matching says nothing about feasibility of other bundles.
    if lower == 0 {
        return Some((0, columns));
    }
    let mut slots = Vec::with_capacity(slot_count);

    for &options in preferences {
        let mut remaining = lower;

        for choice in options {
            if remaining == 0 {
                break;
            }
            let threshold = remaining.min(choice.value());
            let end = options.partition_point(|x| x.value() >= threshold);
            slots.push(&options[..end]);
            remaining -= threshold;
        }
    }

    let mut owners = vec![None; columns.len()];

    let mut seen = vec![false; columns.len()];

    for slot in 0..slots.len() {
        seen.fill(false);

        if expired() {
            return None;
        }

        if !augment(slot, &slots, &mut owners, &mut columns, &mut seen) {
            if let Some(value) = bundles::solve(preferences, &mut columns, lower, &expired) {
                return Some((value, columns));
            }
            return partition(preferences, columns, expired);
        }
    }
    Some((lower, columns))
}

// When preferences overlap, the best bundle may consist of several
// medium-value items. For small instances enumerate submasks of available
// items, with at most 16 * 3^10 transitions. Each prefix maximizes the
// minimum value over its recipients. Unused items keep a legal default.
fn partition(
    preferences: &[&[Choice]],
    mut columns: Vec<usize>,
    expired: impl Fn() -> bool,
) -> Option<(u64, Vec<usize>)> {
    if columns.len() > 10 || preferences.len() > 16 {
        return None;
    }
    let size = 1_usize << columns.len();
    let mut best = vec![u64::MAX; size];
    let mut history = Vec::new();

    for &options in preferences {
        if expired() {
            return None;
        }

        let mut values = vec![0; size];

        for choice in options {
            let item = 1 << choice.item;
            values[item] = choice.value().max(values[item]);
        }

        let mut next = vec![0; size];

        let mut chosen = vec![0; size];

        for mask in 1..size {
            let rest = mask & (mask - 1);
            values[mask] = values[rest] + values[mask ^ rest];
            let mut bundle = mask;

            while bundle != 0 {
                let score = values[bundle].min(best[mask ^ bundle]);

                if score > next[mask] {
                    next[mask] = score;
                    chosen[mask] = bundle;
                }
                bundle = (bundle - 1) & mask;
            }
        }
        history.push(chosen);
        best = next;
    }

    let mut mask = size - 1;

    for (&options, chosen) in preferences.iter().zip(history).rev() {
        let mut bundle = chosen[mask];
        mask ^= bundle;

        // Options are sorted by descending value, so the first column
        // for an item realizes its maximum contribution.
        for choice in options {
            let bit = 1 << choice.item;

            if bundle & bit != 0 {
                columns[choice.item()] = choice.column();
                bundle ^= bit;
            }
        }
    }
    Some((best[size - 1], columns))
}

fn augment(
    slot: usize,
    slots: &[&[Choice]],
    owners: &mut [Option<usize>],
    columns: &mut [usize],
    seen: &mut [bool],
) -> bool {
    for &choice in slots[slot] {
        let item = choice.item();
        if std::mem::replace(&mut seen[item], true) {
            continue;
        }

        if owners[item].is_none_or(|old| augment(old, slots, owners, columns, seen)) {
            owners[item] = Some(slot);
            columns[item] = choice.column();
            return true;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn model(values: [[f64; 4]; 2]) -> Problem {
        let mut entries = vec![(0, 0, -1.), (1, 0, -1.)];

        for (i, row) in values.iter().enumerate() {
            for (j, &value) in row.iter().enumerate() {
                let col = 1 + 4 * i + j;
                entries.extend([(i, col, value), (2 + j, col, 1.)]);
            }
        }

        let mut cost = vec![0.; 9];
        cost[0] = 1.;
        let mut upper = vec![1.; 9];
        upper[0] = 100.;

        Problem::maximize(
            cost,
            Csr::from_triplets(6, 9, entries).unwrap(),
            Bounds::new(
                vec![0., 0., 1., 1., 1., 1.],
                vec![f64::INFINITY, f64::INFINITY, 1., 1., 1., 1.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 9], upper).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn matching_certificates_agree_with_every_partition() {
        let ids = (1..9).collect::<Vec<_>>();

        for bits in 0..256 {
            let values = std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    if bits & (1 << (4 * i + j)) == 0 {
                        2.
                    } else {
                        5.
                    }
                })
            });
            let p = model(values);

            let point = solve(&p, &ids, || false).unwrap();

            let best = (0..16)
                .map(|mask| {
                    let mut totals = [0_f64; 2];

                    for (j, (&a, &b)) in values[0].iter().zip(&values[1]).enumerate() {
                        let i = (mask >> j) & 1;
                        totals[i] += [a, b][i];
                    }
                    totals[0].min(totals[1])
                })
                .fold(0., f64::max);
            assert_eq!(point.objective, best);
        }
    }

    #[test]
    fn each_item_and_utility_row_can_choose_its_sign_and_unit() {
        let ids = (1..9).collect::<Vec<_>>();
        let p = model([[9., 1., 1., 1.], [9., 1., 1., 1.]]);
        for mask in 0..64 {
            let mut rows = Vec::new();
            let mut lo = Vec::new();
            let mut hi = Vec::new();
            for i in 0..6 {
                let s = if mask & (1 << i) == 0 { 3. } else { -0.5 };
                let (index, values) = p.constraints().row(i);
                rows.extend(
                    index
                        .iter()
                        .zip(values)
                        .map(|(&j, &v)| (i, j as usize, s * v)),
                );
                let a = p.row_bounds().lower()[i] * s;
                let b = p.row_bounds().upper()[i] * s;
                lo.push(a.min(b));
                hi.push(a.max(b));
            }
            let q = Problem::maximize(
                p.objective().to_vec(),
                Csr::from_triplets(6, 9, rows).unwrap(),
                Bounds::new(lo, hi).unwrap(),
                p.var_bounds().clone(),
            )
            .unwrap();
            assert_eq!(solve(&q, &ids, || false).unwrap().objective, 3.);
        }
        let empty = model([[0.; 4], [1.; 4]]);
        assert_eq!(solve(&empty, &ids, || false).unwrap().objective, 0.);
    }

    #[test]
    fn all_recipients_use_a_common_exact_utility_unit() {
        let ids = (1..9).collect::<Vec<_>>();
        let p = model([[2., 1., 0.875, 0.25], [1.5, 0.75, 0.25, 1.25]]);
        let point = solve(&p, &ids, || false).unwrap();
        assert_eq!(point.objective, 2.);
        let perturbed = model([[2., 1., 0.875, 0.25_f64.next_up()], [1.5, 0.75, 0.25, 1.25]]);
        assert!(solve(&perturbed, &ids, || false).is_none());
    }

    #[test]
    fn unvalued_choices_can_be_written_as_a_copy_of_the_other_bit() {
        let ids = [1, 2, 3, 4];
        for (i, j) in [(1, 2), (2, 1)] {
            let build = |v| {
                Problem::maximize(
                    vec![1., 0., 0., 0., 0.],
                    Csr::from_triplets(
                        4,
                        5,
                        [
                            (0, 0, -1.),
                            (0, i, 5.),
                            (1, 0, -1.),
                            (1, j, v),
                            (1, 3, 4.),
                            (2, 1, 1.),
                            (2, 2, -1.),
                            (3, 3, 1.),
                            (3, 4, -1.),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(vec![0.; 4], vec![f64::INFINITY, f64::INFINITY, 0., 0.]).unwrap(),
                    Bounds::new(vec![0.; 5], vec![10., 1., 1., 1., 1.]).unwrap(),
                )
                .unwrap()
            };
            let p = build(0.);
            let point = solve(&p, &ids, || false).unwrap();
            assert_eq!(point.objective, 4.);
            // With two paid alternatives the same item could reward
            // both recipients. The counting bound would be invalid.
            assert!(solve(&build(5.), &ids, || false).is_none());
        }
    }

    #[test]
    fn suffix_bounds_and_reconstruction_match_exhaustive_owners() {
        for seed in 0_usize..96 {
            let people = 2 + seed % 5;
            let n = if people > 4 { 6 } else { 7 };
            let mut preferences = Vec::new();
            for r in 0..people {
                let mut options = Vec::new();
                for i in 0..n {
                    let value = ((i * 3 + r * 5 + seed * (i + 1) * (r + 2)) % 13) as u64;
                    if value != 0 {
                        options.push(Choice {
                            item: i as u16,
                            column: (r * n + i) as u16,
                            value: value as u32,
                        });
                    }
                }
                options.sort_unstable_by_key(|x| std::cmp::Reverse(x.value));
                preferences.push(options);
            }
            let preferences = preferences.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let mut columns = (0..n).collect::<Vec<_>>();
            let mut best = 0;
            for mut assignment in 0..people.pow(n as u32) {
                let mut scores = [0; 6];
                for i in 0..n {
                    let r = assignment % people;
                    assignment /= people;
                    scores[r] += ((i * 3 + r * 5 + seed * (i + 1) * (r + 2)) % 13) as u64;
                }
                best = best.max(*scores[..people].iter().min().unwrap());
            }
            let value = bundles::solve(&preferences, &mut columns, u64::MAX, &|| false).unwrap();
            let mut scores = [0; 6];
            for (i, &j) in columns.iter().enumerate() {
                assert_eq!(i, j % n);
                let r = j / n;
                scores[r] += ((i * 3 + r * 5 + seed * (i + 1) * (r + 2)) % 13) as u64;
            }
            assert_eq!(value, best, "seed {seed}");
            assert_eq!(value, *scores[..people].iter().min().unwrap());
            assert!(bundles::solve(&preferences, &mut columns, u64::MAX, &|| true).is_none());
        }
    }

    #[test]
    fn competing_for_the_same_item_does_not_prove_infeasibility() {
        let ids = (1..9).collect::<Vec<_>>();
        let p = model([[9., 1., 1., 1.]; 2]);
        assert!(solve(&p, &ids, || true).is_none());
        let answer = crate::solve_milp(&p, &ids, crate::Settings::default(), 1000).unwrap();
        assert_eq!(answer.status, crate::MilpStatus::Optimal);
        assert_eq!(answer.nodes, 0);
        assert_eq!(answer.incumbent.unwrap().objective, 3.);
    }
}
