//! Bound a shared peak by projecting one-of-many choices onto two loads.
//! Each job that cannot avoid both loads must contribute to at least one.
//! Charge the larger load of each placement, then minimize over placements.

mod interval;

use super::{Incumbent, Problem, candidate};

fn split(left: usize, right: usize, shared: &[usize]) -> usize {
    let total: usize = shared.iter().sum();
    let average = (left + right + total).div_ceil(2);
    let lower = average.max(left).max(right);

    if lower != average || total > 4096 {
        return lower;
    }

    // Subset sums for the left load. The complement goes to the right.
    let mut sums = vec![false; total + 1];
    sums[0] = true;
    let mut end = 0;

    for &w in shared {
        for j in (0..=end).rev() {
            sums[j + w] |= sums[j];
        }
        end += w;
    }

    sums.iter()
        .enumerate()
        .filter(|&(_, &ok)| ok)
        .map(|(i, _)| (left + i).max(right + total - i))
        .min()
        .unwrap()
}

fn pair(
    groups: &[Vec<usize>],
    a: &[usize],
    b: &[usize],
    mut left: usize,
    mut right: usize,
) -> usize {
    let mut shared = Vec::new();

    for group in groups {
        let mut weight = usize::MAX;
        let (mut mandatory_left, mut mandatory_right) = (true, true);

        for &j in group {
            mandatory_left &= a[j] != 0;
            mandatory_right &= b[j] != 0;
            weight = weight.min(a[j].max(b[j]));
        }

        if mandatory_left {
            left += group.iter().map(|&j| a[j]).min().unwrap();
        }

        if mandatory_right {
            right += group.iter().map(|&j| b[j]).min().unwrap();
        }

        if !mandatory_left && !mandatory_right && weight > 0 {
            shared.push(weight);
        }
    }

    split(left, right, &shared)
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
    loads: &[(Vec<usize>, usize)],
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
            weight: weight.max(1),
            choices,
        });
    }

    let mut budget = 256;
    place(jobs, room, x, &mut budget, &stop).then_some(())
}

const TRIES: usize = 16_384;

// If the interval search budget covers every placement, visit each one
// once. Extra restrictions can only raise this lower bound. Never
// report a partial enumeration as the relaxed optimum.
fn enumerate(
    groups: &[Vec<usize>],
    loads: &[(Vec<usize>, usize)],
    stop: &impl Fn() -> bool,
) -> Option<(usize, Vec<usize>)> {
    let count = groups
        .iter()
        .try_fold(1_usize, |n, g| n.checked_mul(g.len()))?;
    if count > TRIES {
        return None;
    }

    let mut best = usize::MAX;
    let mut selected = vec![0; groups.len()];
    let mut plan = vec![0; groups.len()];
    'plan: for mut code in 0..count {
        if stop() {
            return None;
        }
        for (j, g) in selected.iter_mut().zip(groups) {
            *j = g[code % g.len()];
            code /= g.len();
        }

        let mut peak = 0;
        for (row, fixed) in loads {
            peak = peak.max(fixed + selected.iter().map(|&j| row[j]).sum::<usize>());
            if peak >= best {
                continue 'plan;
            }
        }
        best = peak;
        plan.copy_from_slice(&selected);
    }

    Some((best, plan))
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

    let mut available = vec![false; n];

    for &j in ids {
        available[j] = j != h;
    }

    let mut groups = Vec::new();
    let mut loads = Vec::new();
    let bounds = p.row_bounds();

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
                    load[j as usize] = x as usize;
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
                        x += a[j];
                        y += b[j];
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
