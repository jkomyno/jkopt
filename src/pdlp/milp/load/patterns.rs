//! Necessary packing conditions for a single balanced load profile.

use super::{Job, slots};
use std::ops::Range;

// Keep each job set once even if it admits many distinct schedules.
// Incomplete enumeration cannot establish a lower bound.
struct Choices {
    load: usize,
    masks: Range<usize>,
    suffix: u64,
}

fn pack(jobs: &[Choices], masks: &[u128], set: u64, used: u128, work: &mut usize) -> Option<bool> {
    if set == 0 {
        return Some(true);
    }

    *work = work.checked_sub(1)?;
    let job = &jobs[set.trailing_zeros() as usize];

    for &mask in &masks[job.masks.clone()] {
        if mask & used == 0 && pack(jobs, masks, set & (set - 1), used | mask, work)? {
            return Some(true);
        }
    }
    Some(false)
}

fn subsets(
    jobs: &[Choices],
    masks: &[u128],
    start: usize,
    remaining: usize,
    set: u64,
    out: &mut Vec<u64>,
    work: &mut usize,
) -> Option<()> {
    *work = work.checked_sub(1)?;

    if remaining == 0 {
        if pack(jobs, masks, set, 0, work)? {
            if out.len() == 32_768 {
                return None;
            }
            out.push(set);
        }
        return Some(());
    }
    for i in start..jobs.len() {
        let job = &jobs[i];

        if !job.masks.is_empty()
            && job.load <= remaining
            && job.suffix & (1 << (remaining - job.load)) != 0
        {
            subsets(
                jobs,
                masks,
                i + 1,
                remaining - job.load,
                set | (1 << i),
                out,
                work,
            )?;
        }
    }
    Some(())
}

// Prefer high-price subsets, since their jobs were hard to cover.
// Disjoint subsets may still contend for slots across machines.
fn cover(
    patterns: &[u64],
    sets: &[(usize, Range<usize>)],
    remaining: u64,
    out: &mut [u64],
    work: &mut usize,
) -> bool {
    let Some(((machine, head), tail)) = sets.split_first() else {
        return remaining == 0;
    };

    if tail.is_empty() {
        out[*machine] = remaining;
        return patterns[head.clone()].binary_search(&remaining).is_ok();
    }

    for &mask in &patterns[head.clone()] {
        if *work == 0 {
            return false;
        }

        *work -= 1;

        if mask & remaining == mask && cover(patterns, tail, remaining ^ mask, out, work) {
            out[*machine] = mask;
            return true;
        }
    }
    false
}

// Replay the cover using one shared slot mask. Write the solution
// only while unwinding a complete placement.
fn schedule(
    jobs: &[&Job],
    sets: &[u64],
    remaining: u64,
    used: u128,
    mut x: Option<&mut [f64]>,
    work: &mut usize,
) -> bool {
    if remaining == 0 {
        return true;
    }

    let i = remaining.trailing_zeros() as usize;

    for opt in &jobs[i].options {
        if *work == 0 {
            return false;
        }

        *work -= 1;

        if sets[opt.machine] & (1 << i) != 0
            && opt.conflicts & used == 0
            && schedule(
                jobs,
                sets,
                remaining & (remaining - 1),
                used | opt.conflicts,
                x.as_deref_mut(),
                work,
            )
        {
            if let Some(x) = x {
                x[opt.column] = 1.;
            }
            return true;
        }
    }
    false
}

// Price the job equalities. For any signed prices, every feasible
// assignment earns exactly their sum. Each machine's maximum earnings
// on the relaxed subsets give an upper bound on what it can contribute.
// Return None on any inconclusive search. Only an exhaustive list can
// prove a profile impossible, and only a replayed cover can accept it.
pub(super) fn solve(
    jobs: &[&Job],
    loads: &[usize],
    x: &mut [f64],
    prices: &mut [i32; 64],
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    // Check cancellation between machines. Charge both the outer
    // subset tree and inner placement trees against the same visit cap.
    let mut work = 2_097_152;
    let mut patterns = Vec::new();
    let mut groups = Vec::with_capacity(loads.len());
    let mut choices = Vec::with_capacity(jobs.len());
    let mut masks = Vec::new();
    let mut slots_used = [0u128; 16];

    for (m, &load) in loads.iter().enumerate() {
        if stop() {
            return None;
        }

        choices.clear();
        masks.clear();

        for job in jobs {
            let start = masks.len();
            masks.extend(
                job.options
                    .iter()
                    .filter(|o| o.machine == m)
                    .map(|o| o.conflicts),
            );
            choices.push(Choices {
                load: job.load,
                masks: start..masks.len(),
                suffix: 0,
            });
        }

        slots_used[m] = masks.iter().fold(0, |a, b| a | b);

        // Bit k records whether the jobs strictly after this one can
        // supply k units on this machine, ignoring slot conflicts.
        let mut reachable = 1u64;

        for job in choices.iter_mut().rev() {
            job.suffix = reachable;

            if !job.masks.is_empty() {
                reachable |= reachable << job.load;
            }
        }

        let start = patterns.len();
        subsets(&choices, &masks, 0, load, 0, &mut patterns, &mut work)?;

        if start == patterns.len() {
            return Some(false);
        }

        groups.push((m, start..patterns.len()));
    }

    // A neighboring profile's prices are only a starting guess. Even
    // if its jobs changed, every inequality is recomputed below.
    // With at most 16 machines, |price| <= 512 + 160 * 15. Even summing
    // 160 rounds across all 64 jobs for ranking fits in i32.
    for p in &mut prices[..] {
        *p = (*p).clamp(-512, 512);
    }

    let mut total = [0i32; 64];

    for _ in 0..160 {
        if stop() {
            return None;
        }

        let mut missing = [1_i32; 64];
        let mut slack = prices[..jobs.len()].iter().sum::<i32>();

        for (_, group) in &groups {
            let mut best = (i32::MIN, 0);

            for &set in &patterns[group.clone()] {
                let mut score = 0;
                let mut bits = set;

                while bits != 0 {
                    score += prices[bits.trailing_zeros() as usize];
                    bits &= bits - 1;
                }

                best = best.max((score, set));
            }
            slack -= best.0;

            for i in slots(best.1.into()) {
                missing[i] -= 1;
            }
        }
        if slack > 0 {
            return Some(false);
        }

        for (t, p) in total.iter_mut().zip(prices.iter()) {
            *t += p;
        }

        for (price, change) in prices.iter_mut().zip(missing) {
            *price += change;
        }
    }

    // Try the largest lists first. On the final machine the remaining
    // jobs determine a unique set, so a binary search suffices.
    // When just two machines share slots, check their joint schedule
    // before committing the remaining jobs to the independent machines.
    let shared = |i: usize| {
        slots_used[..loads.len()]
            .iter()
            .enumerate()
            .any(|(j, mask)| i != j && slots_used[i] & mask != 0)
    };

    let pair = groups.iter().filter(|(i, _)| shared(*i)).count() == 2;
    groups.sort_by_key(|(i, r)| (pair && !shared(*i), std::cmp::Reverse(r.len())));
    let ((_, last), others) = groups.split_last()?;
    patterns[last.clone()].sort_unstable();

    for (_, group) in others {
        patterns[group.clone()]
            .sort_unstable_by_key(|&set| -slots(set.into()).map(|i| total[i]).sum::<i32>());
    }

    let mut solution = [0u64; 16];
    let mut fuel = 4_194_304;
    let all = u64::MAX.checked_shr((64 - jobs.len()) as u32).unwrap_or(0);

    if pair {
        let ((a, left), (b, right)) = (&groups[0], &groups[1]);
        let mut joint = [0; 16];

        for &u in &patterns[left.clone()] {
            joint[*a] = u;

            for &v in &patterns[right.clone()] {
                if fuel == 0 || (fuel & 1023 == 0 && stop()) {
                    return None;
                }
                fuel -= 1;

                if u & v != 0 {
                    continue;
                }

                joint[*b] = v;

                if schedule(jobs, &joint, u | v, 0, None, &mut fuel)
                    && cover(
                        &patterns,
                        &groups[2..],
                        all ^ (u | v),
                        &mut solution,
                        &mut fuel,
                    )
                {
                    solution[*a] = u;
                    solution[*b] = v;
                    return (!stop() && schedule(jobs, &solution, all, 0, Some(x), &mut fuel))
                        .then_some(true);
                }
            }
        }
        return None;
    }

    if stop() || !cover(&patterns, &groups, all, &mut solution, &mut fuel) || stop() {
        return None;
    }
    schedule(jobs, &solution, all, 0, Some(x), &mut fuel).then_some(true)
}

#[cfg(test)]
mod tests {
    use super::super::Placement;
    use super::*;

    fn incompatible(jobs: &[&Job], loads: &[usize], stop: &impl Fn() -> bool) -> bool {
        solve(jobs, loads, &mut [0.; 1], &mut [0; 64], stop) == Some(false)
    }

    #[test]
    fn changing_membership_does_not_invalidate_price_reuse() {
        let heavy = job(2, &[0, 1]);
        let light = job(1, &[0, 1]);
        let pinned = job(1, &[2]);
        let mut prices = [0; 64];
        let mut x = [0.; 1];
        assert_eq!(
            solve(
                &[&heavy, &heavy, &light, &pinned],
                &[3, 3, 0],
                &mut x,
                &mut prices,
                &|| false
            ),
            Some(false)
        );
        assert_eq!(
            solve(
                &[&pinned, &light, &heavy],
                &[2, 1, 1],
                &mut x,
                &mut prices,
                &|| false
            ),
            Some(true)
        );
    }

    #[test]
    fn disjoint_sets_still_need_global_slot_replay() {
        let mut a = job(1, &[0]);
        let mut b = job(1, &[1]);
        a.options[0].conflicts = 1;
        b.options[0].conflicts = 1;
        b.options[0].column = 1;
        let mut x = [0.; 2];
        assert_eq!(
            solve(&[&a, &b], &[1, 1], &mut x, &mut [0; 64], &|| false),
            None
        );
        assert_eq!(x, [0.; 2]);
        b.options[0].conflicts = 2;
        assert_eq!(
            solve(&[&a, &b], &[1, 1], &mut x, &mut [0; 64], &|| false),
            Some(true)
        );
        assert_eq!(x, [1.; 2]);
    }

    #[test]
    fn try_another_cover_when_the_first_pair_conflicts() {
        for first in 0..2 {
            let mut a = job(1, &[0, 1]);
            let mut b = job(1, &[0, 1]);
            let mut c = job(1, &[2]);
            c.options[0].column = 4;
            a.options[1].column = 1;
            b.options[0].column = 2;
            b.options[1].column = 3;
            a.options[first].conflicts = 1;
            b.options[1 - first].conflicts = 1;
            let mut x = [0.; 5];
            assert_eq!(
                solve(&[&a, &b, &c], &[1, 1, 1], &mut x, &mut [0; 64], &|| false),
                Some(true)
            );
            assert_eq!(x[first], 0.);
            assert_eq!(x[1 - first], 1.);
            assert_eq!(x[2 + first], 1.);
            assert_eq!(x[3 - first], 0.);
            assert_eq!(x[4], 1.);
        }
    }

    fn job(load: usize, machines: &[usize]) -> Job {
        Job {
            load,
            skip: None,
            options: machines
                .iter()
                .map(|&machine| Placement {
                    column: 0,
                    machine,
                    conflicts: 0,
                })
                .collect(),
        }
    }

    #[test]
    fn suffix_filter_preserves_the_largest_reachable_load() {
        let light = job(1, &[0]);
        let mut heavy = job(62, &[0]);
        heavy.options[0].column = 1;
        let mut x = [0.; 2];
        assert_eq!(
            solve(&[&light, &heavy], &[63], &mut x, &mut [0; 64], &|| false),
            Some(true)
        );
        assert_eq!(x, [1.; 2]);
        assert!(incompatible(&[&light, &heavy], &[61], &|| false));
    }

    #[test]
    fn individually_reachable_loads_can_require_the_same_job() {
        let heavy = job(2, &[0, 1]);
        let light = job(1, &[0, 1]);
        // Each machine can reach three, but both require the same
        // flexible unit job. The other unit job is pinned to machine 2.
        let pinned = job(1, &[2]);
        let jobs = [&heavy, &heavy, &light, &pinned];
        assert!(incompatible(&jobs, &[3, 3, 0], &|| false));
        assert!(!incompatible(&jobs, &[2, 3, 1], &|| false));
        assert!(!incompatible(&jobs, &[3, 3, 0], &|| true));
        assert!(!incompatible(&[&light; 32], &[16, 16], &|| false));
    }

    #[test]
    fn pairwise_compatibility_does_not_guarantee_a_schedule() {
        let mut a = job(1, &[0, 0]);
        a.options[0].conflicts = 1;
        a.options[1].conflicts = 2;
        assert!(!incompatible(&[&a; 2], &[2], &|| false));
        assert!(incompatible(&[&a; 3], &[3], &|| false));
    }

    #[test]
    fn any_compatible_pair_of_options_keeps_the_subset() {
        let mut a = job(1, &[0, 0]);
        let mut b = job(1, &[0]);
        a.options[0].conflicts = 1;
        a.options[1].conflicts = 2;
        b.options[0].conflicts = 3;
        assert!(incompatible(&[&a, &b], &[2], &|| false));
        b.options[0].conflicts = 1;
        assert!(!incompatible(&[&a, &b], &[2], &|| false));
    }
}
