//! Bound a shared peak by projecting one-of-many choices onto two loads.
//! Each job that cannot avoid both loads must contribute to at least one.
//! Charge the larger load of each placement, then minimize over placements.

mod interval;

use super::{Incumbent, Problem, candidate};

fn split(left: usize, right: usize, shared: &[usize]) -> usize {
    let total: usize = shared.iter().sum();
    let average = (left + right + total).div_ceil(2);
    let lower = average.max(left).max(right);

    if lower == left || lower == right || total > 4096 {
        return lower;
    }

    // Add each weight once, shifting high words first. One extra
    // word covers the spill when the highest sum is exactly 4096.
    let mut bits = [0u64; 66];
    bits[0] = 1;
    let mut end = 0;

    for &w in shared {
        let (words, shift) = (w / 64, w % 64);
        for i in (0..=end / 64).rev() {
            let v = bits[i];
            bits[i + words] |= v << shift;
            if shift != 0 {
                bits[i + words + 1] |= v >> (64 - shift);
            }
        }
        end += w;
    }

    // At the rounded average, either one or two consecutive sums
    // will fit. Each extra unit opens one more sum on either side.
    // Zero and the full sum are reachable, so both indices stay in range.
    let has = |k: usize| bits[k / 64] & (1 << (k % 64)) != 0;
    let mut value = lower;

    while !has(value - left) && !has(right + total - value) {
        value += 1;
    }
    value
}

fn pair(groups: &[Vec<usize>], a: &[u16], b: &[u16], mut left: usize, mut right: usize) -> usize {
    let mut shared = [0; 64];
    let mut used = 0;

    for group in groups {
        let mut weight = u16::MAX;
        let (mut l, mut r) = (u16::MAX, u16::MAX);

        for &j in group {
            l = l.min(a[j]);
            r = r.min(b[j]);
            weight = weight.min(a[j].max(b[j]));
            if weight == 0 {
                break;
            }
        }

        left += usize::from(l);
        right += usize::from(r);

        if l == 0 && r == 0 && weight > 0 {
            shared[used] = usize::from(weight);
            used += 1;
        }
    }

    split(left, right, &shared[..used])
}

#[derive(Clone)]
struct Job {
    weight: usize,
    choices: Vec<(usize, u64)>,
}

// This bounded search supplies a witness only. A failed or interrupted
// attempt leaves the independent pair bound available to the main tree.
fn place(
    mut jobs: Vec<Job>,
    mut room: Vec<usize>,
    x: &mut [f64],
    budget: &mut usize,
    stop: &impl Fn() -> bool,
) -> bool {
    if *budget == 0 || stop() {
        return false;
    }

    *budget -= 1;

    loop {
        let mut changed = false;

        for job in &mut jobs {
            let w = job.weight;
            let mut blocked = 0u64;

            for (i, &space) in room.iter().enumerate() {
                if space < w {
                    blocked |= 1 << i;
                }
            }

            job.choices.retain(|&(_, mask)| mask & blocked == 0);

            if job.choices.is_empty() {
                return false;
            }

            // Reserve every period still used by all remaining choices.
            let common = job.choices.iter().fold(u64::MAX, |m, &(_, v)| m & v);

            if common != 0 {
                changed = true;

                for (i, v) in room.iter_mut().enumerate() {
                    if common & (1 << i) != 0 {
                        *v -= w;
                    }
                }

                for (_, v) in &mut job.choices {
                    *v ^= common;
                }
            }
        }

        if !changed {
            break;
        }
    }

    let branch = jobs
        .iter()
        .enumerate()
        .filter(|(_, job)| job.choices.len() > 1)
        .min_by_key(|(_, job)| job.choices.len() * 65536 / job.weight);

    if let Some((i, _)) = branch {
        for &choice in &jobs[i].choices {
            let mut next = jobs.clone();
            next[i].choices = vec![choice];

            if place(next, room.clone(), x, budget, stop) {
                return true;
            }
            if *budget == 0 || stop() {
                break;
            }
        }
        return false;
    }

    for job in jobs {
        x[job.choices[0].0] = 1.;
    }
    true
}

fn witness(
    groups: &[Vec<usize>],
    loads: &[(Vec<u16>, usize)],
    peak: usize,
    x: &mut [f64],
    stop: impl Fn() -> bool,
) -> Option<()> {
    let room = loads
        .iter()
        .map(|(_, fixed)| peak.checked_sub(*fixed))
        .collect::<Option<_>>()?;

    let mut jobs = Vec::new();

    for group in groups {
        let mut weight = 0;
        let mut choices = Vec::new();

        for &j in group {
            let mut mask = 0;

            for (i, (load, _)) in loads.iter().enumerate() {
                if load[j] != 0 {
                    if weight != 0 && weight != load[j] {
                        return None;
                    }
                    weight = load[j];
                    mask |= 1 << i;
                }
            }
            choices.push((j, mask));
        }
        jobs.push(Job {
            weight: usize::from(weight.max(1)),
            choices,
        });
    }

    let mut budget = 256;
    place(jobs, room, x, &mut budget, &stop).then_some(())
}

const TRIES: usize = 16_384;

// Charge a job's unavoidable load to every plan up front. The
// remaining increments are nonnegative, so a partial peak that
// already reaches the incumbent rules out all of its completions.
struct Scan {
    extra: Vec<Vec<(usize, usize)>>,
    load: Vec<usize>,
    selected: Vec<usize>,
    plan: Vec<usize>,
    best: usize,
    left: usize,
}

impl Scan {
    fn visit(
        &mut self,
        groups: &[Vec<usize>],
        peak: usize,
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        let (choices, rest) = groups.split_last()?;

        for &j in choices {
            if stop() {
                return None;
            }

            self.selected[rest.len()] = j;
            let mut next = peak;

            for &(i, w) in &self.extra[j] {
                self.load[i] += w;
                next = next.max(self.load[i]);
            }
            if next < self.best && !rest.is_empty() {
                self.visit(rest, next, stop)?;
            } else {
                self.left = self.left.checked_sub(1)?;

                if next < self.best {
                    self.best = next;
                    self.plan.copy_from_slice(&self.selected);
                }
            }
            for &(i, w) in &self.extra[j] {
                self.load[i] -= w;
            }
        }
        Some(())
    }
}

fn enumerate(
    groups: &[Vec<usize>],
    loads: &[(Vec<u16>, usize)],
    stop: &impl Fn() -> bool,
) -> Option<(usize, Vec<usize>)> {
    // At most one extra choice group beyond the exhaustive budget.
    // Never report a partial enumeration as the relaxed optimum.
    let count = groups
        .iter()
        .try_fold(1_usize, |n, g| n.checked_mul(g.len()))?;

    if count > TRIES * groups.iter().map(Vec::len).max()? {
        return None;
    }

    let mut extra = vec![vec![]; loads.first()?.0.len()];
    let mut load = Vec::with_capacity(loads.len());

    for (i, (row, fixed)) in loads.iter().enumerate() {
        let mut base = *fixed;

        for g in groups {
            let least = g.iter().map(|&j| row[j]).min()?;
            base += usize::from(least);

            for &j in g {
                if row[j] > least {
                    extra[j].push((i, usize::from(row[j] - least)));
                }
            }
        }

        load.push(base);
    }

    let peak = *load.iter().max()?;
    let mut scan = Scan {
        extra,
        load,
        selected: vec![0; groups.len()],
        plan: vec![0; groups.len()],
        best: usize::MAX,
        left: TRIES,
    };
    scan.visit(groups, peak, stop)?;
    Some((scan.best, scan.plan))
}

pub(super) fn evaluate(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<(f64, Option<Incumbent>)> {
    let n = p.num_vars();
    let vars = p.var_bounds();

    if n > 4096
        || p.num_rows() > 320
        || p.offset() != 0.
        || p.sense() != crate::Sense::Minimize
        || stop()
    {
        return None;
    }

    let mut prices = (0..n)
        .filter(|&j| p.objective()[j] != 0. && (vars.lower()[j] != 0. || vars.upper()[j] != 0.));
    let h = prices.next()?;

    if prices.next().is_some() || p.objective()[h] != 1. || vars.lower().iter().any(|&v| v < 0.) {
        return None;
    }

    // A lower bound needs at least one choice. Reject an unrelated
    // maximum before allocating a dense row for each of its loads.
    let bounds = p.row_bounds();

    if !(0..p.num_rows()).any(|i| bounds.lower()[i] == 1. && bounds.upper()[i] == 1.) {
        return None;
    }

    let mut available = vec![false; n];

    for &j in ids {
        available[j] = j != h;
    }

    let mut groups = Vec::new();
    let mut loads = Vec::new();

    for i in 0..p.num_rows() {
        let (cols, vs) = p.constraints().row(i);

        if bounds.lower()[i] == 1.
            && bounds.upper()[i] == 1.
            && !cols.is_empty()
            && vs.iter().all(|&x| x == 1.)
            && cols.iter().all(|&j| available[j as usize])
        {
            let group: Vec<_> = cols.iter().map(|&j| j as usize).collect();

            for &j in &group {
                available[j] = false;
            }
            groups.push(group);
        } else if (-65535. ..=0.).contains(&bounds.upper()[i])
            && bounds.upper()[i].fract() == 0.
            && cols
                .iter()
                .zip(vs)
                .any(|(&j, &x)| j as usize == h && x == -1.)
        {
            let mut load = vec![0; n];

            for (&j, &x) in cols.iter().zip(vs) {
                if j as usize != h {
                    if !(0. ..=65535.).contains(&x) || x.fract() != 0. {
                        return None;
                    }
                    load[j as usize] = x as u16;
                }
            }
            // Presolve moves the contribution of fixed placements to the RHS.
            loads.push((load, (-bounds.upper()[i]) as usize));
        }
    }

    if groups.is_empty() || groups.len() > 64 || loads.is_empty() || loads.len() > 256 {
        return None;
    }

    if let Some((peak, plan)) = enumerate(&groups, &loads, &stop) {
        let mut x = vec![0.; n];

        for j in plan {
            x[j] = 1.;
        }
        x[h] = peak as f64;
        return Some((peak as f64, candidate(p, x, ids, 0.)));
    }
    if stop() {
        return None;
    }

    if loads.len() > 64 {
        return interval::trial(p, ids, h, &groups, &mut loads, stop);
    }

    let mut best = 0;

    for (i, a) in loads.iter().enumerate() {
        for b in &loads[..i] {
            if stop() {
                return None;
            }

            best = best.max(pair(&groups, &a.0, &b.0, a.1, b.1));
        }
    }
    if best == 0 {
        return None;
    }

    let mut x = vec![0.; n];
    x[h] = best as f64;
    let point = witness(&groups, &loads, best, &mut x, stop)
        .and_then(|()| candidate(p, x, ids, 0.))
        .filter(|v| v.violation == 0. && v.objective == best as f64);

    Some((best as f64, point))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_scans_price_fixed_and_varying_loads_and_discard_partial_bounds() {
        let groups = [vec![0, 1], vec![2, 3]];
        let rows = [(vec![2, 0, 0, 3], 1), (vec![0, 4, 5, 0], 0)];
        let calls = std::cell::Cell::new(0);
        let stopped = || {
            calls.set(calls.get() + 1);
            calls.get() == 3
        };
        assert_eq!(enumerate(&groups, &rows, &stopped), None);
        assert_eq!(enumerate(&groups, &rows, &|| false), Some((4, vec![1, 3])));

        let wide = vec![vec![0, 1]; 64];
        assert_eq!(enumerate(&wide, &rows, &|| false), None);
    }

    #[test]
    fn pruning_can_cover_more_plans_than_the_leaf_budget() {
        let groups: Vec<Vec<usize>> = (0..9).map(|i| (3 * i..3 * i + 3).collect()).collect();
        let loads = [([3, 1, 2].repeat(9), 4)];
        let best: Vec<_> = (0..9).map(|i| 3 * i + 1).collect();
        assert_eq!(enumerate(&groups, &loads, &|| false), Some((13, best)));

        // Until the last choice the partial peak stays zero. All
        // 19,683 leaves would be needed to certify the value one.
        let mut a = vec![0; 27];
        let mut b = a.clone();
        a[0] = 1;
        b[1] = 1;
        b[2] = 1;
        assert_eq!(enumerate(&groups, &[(a, 0), (b, 0)], &|| false), None);
    }

    #[test]
    fn pruned_peaks_match_small_dense_and_sparse_plans() {
        let groups: Vec<Vec<usize>> = (0..5).map(|i| (3 * i..3 * i + 3).collect()).collect();
        let mut draw = super::super::random_index(61878);

        for case in 0..96 {
            let loads: Vec<_> = (0..=case % 11)
                .map(|_| {
                    let row: Vec<_> = (0..15)
                        .map(|_| draw(32).saturating_sub(case % 32) as u16)
                        .collect();
                    (row, draw(12))
                })
                .collect();

            let peak = |plan: &[usize]| {
                loads
                    .iter()
                    .map(|(row, fixed)| {
                        *fixed + plan.iter().map(|&j| usize::from(row[j])).sum::<usize>()
                    })
                    .max()
                    .unwrap()
            };

            let best = (0..3_usize.pow(5))
                .map(|mut code| {
                    let plan: Vec<_> = groups
                        .iter()
                        .map(|g| {
                            let j = g[code % 3];
                            code /= 3;
                            j
                        })
                        .collect();
                    peak(&plan)
                })
                .min()
                .unwrap();

            let (value, plan) = enumerate(&groups, &loads, &|| false).unwrap();
            assert_eq!(value, best);
            assert_eq!(peak(&plan), best);
            assert!(plan.iter().zip(&groups).all(|(j, g)| g.contains(j)));
        }
    }

    #[test]
    fn split_assignments_and_signed_loads_recover_the_peak_without_an_lp() {
        use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};
        // Three jobs choose one of two periods. The peak relaxation can
        // attain 6.5, but an integral placement costs at least eight.
        let mut terms = vec![(6, 6, 5.), (7, 6, -7.)];

        for (i, w) in [4., 4., 5.].into_iter().enumerate() {
            for j in [2 * i, 2 * i + 1] {
                terms.push((2 * i, j, -3.));
                terms.push((2 * i + 1, j, 2.));
            }
            terms.push((6, 2 * i, -5. * w));
            terms.push((7, 2 * i + 1, 7. * w));
        }

        let mut lo = vec![f64::NEG_INFINITY; 8];
        lo[6] = 0.;
        let p = Problem::minimize(
            vec![0., 0., 0., 0., 0., 0., 1.],
            Csr::from_triplets(8, 7, terms).unwrap(),
            Bounds::new(lo, vec![-3., 2., -3., 2., -3., 2., f64::INFINITY, 0.]).unwrap(),
            Bounds::new(vec![0.; 7], vec![1., 1., 1., 1., 1., 1., f64::INFINITY]).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2, 3, 4, 5];
        assert!(evaluate(&p, &ids, || false).is_none());
        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!((result.nodes, result.iterations), (0, 0));
        assert_eq!(result.best_bound, Some(8.));
        let point = result.incumbent.unwrap();
        assert_eq!((point.objective, point.violation), (8., 0.));
    }

    #[test]
    fn packed_sums_cross_word_boundaries_without_reusing_a_weight() {
        let cases: &[&[usize]] = &[
            &[],
            &[1, 63, 64, 65, 127, 128, 255, 256],
            &[1, 4095],
            &[2048, 2048],
            &[1023, 1024, 1025, 1024],
            &[4096],
            &[63, 63, 64, 1, 1, 1, 65, 65, 4, 8],
        ];
        for &shared in cases {
            for left in [0, 1, 63, 64, 129, 4095, 65535] {
                for right in [0, 1, 64, 68, 99, 3136, 65535] {
                    let best = (0..1 << shared.len())
                        .map(|mask| {
                            let (mut a, mut b) = (left, right);
                            for (i, &w) in shared.iter().enumerate() {
                                if mask & (1 << i) == 0 { a += w } else { b += w }
                            }
                            a.max(b)
                        })
                        .min()
                        .unwrap();
                    assert_eq!(
                        split(left, right, shared),
                        best,
                        "{left} {right} {shared:?}"
                    );
                }
            }
        }
        // Past the packed range even the worst fit must remain
        // a lower bound. Keep the rounded mean.
        assert_eq!(split(0, 0, &[4097]), 2049);
    }

    #[test]
    fn large_weights_fit_individually_and_are_summed_after_widening() {
        let groups = [vec![0, 1], vec![2, 3], vec![4, 5]];
        let a = vec![u16::MAX, 0, u16::MAX, 0, u16::MAX, 0];
        let b = vec![0, u16::MAX, 0, u16::MAX, 0, u16::MAX];
        assert_eq!(pair(&groups, &a, &b, 0, 0), 98_303);
        let loads = [(a, 0), (b, 0)];
        let (peak, _) = enumerate(&groups, &loads, &|| false).unwrap();
        assert_eq!(peak, 131_070);
    }

    #[test]
    fn one_load_row_needs_no_pair_bound() {
        use crate::{Bounds, Csr};
        let p = Problem::minimize(
            vec![0., 0., 1.],
            Csr::from_triplets(
                2,
                3,
                [(0, 0, 1.), (0, 1, 1.), (1, 0, 4.), (1, 1, 2.), (1, 2, -1.)],
            )
            .unwrap(),
            Bounds::new(vec![1., f64::NEG_INFINITY], vec![1., -3.]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        let (bound, point) = evaluate(&p, &[0, 1], || false).unwrap();
        assert_eq!(bound, 5.);
        assert_eq!(point.unwrap().x, [0., 1., 5.]);
    }

    #[test]
    fn fixed_loads_and_integer_choices_are_both_required() {
        use crate::{Bounds, Csr};
        let p = Problem::minimize(
            vec![0., 0., 1.],
            Csr::from_triplets(
                3,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (1, 0, 4.),
                    (1, 2, -1.),
                    (2, 1, 4.),
                    (2, 2, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![1., f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![1., -2., -2.],
            )
            .unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        let (lower, point) = evaluate(&p, &[0, 1], || false).unwrap();
        assert_eq!(lower, 6.);
        assert_eq!(point.unwrap().objective, lower);
        assert!(evaluate(&p, &[], || false).is_none());
        assert!(evaluate(&p, &[0, 1], || true).is_none());
    }

    #[test]
    fn pair_bounds_respect_every_placement_including_joint_or_optional_loads() {
        let groups = vec![vec![0, 1], vec![2, 3], vec![4, 5]];

        for code in 0..4096 {
            let a: Vec<_> = (0..6)
                .map(|i| if code & (1 << i) != 0 { 3 + i / 2 } else { 0 })
                .collect();

            let b: Vec<_> = (0..6)
                .map(|i| if code & (64 << i) != 0 { 3 + i / 2 } else { 0 })
                .collect();

            let optimum = (0..8)
                .map(|mask| {
                    let mut x = 0;
                    let mut y = 0;

                    for i in 0..3 {
                        let j = 2 * i + ((mask >> i) & 1);
                        x += usize::from(a[j]);
                        y += usize::from(b[j]);
                    }
                    x.max(y)
                })
                .min()
                .unwrap();
            assert!(pair(&groups, &a, &b, 0, 0) <= optimum);
        }

        assert_eq!(split(0, 0, &[3, 3, 3]), 6);
    }
}
