//! Check that every original schedule projects onto the resource
//! calendar used in the completion search.

use super::{Event, Problem, Project};

pub(super) fn covered(
    p: &Problem,
    project: &Project,
    windows: &[u128],
    events: &[Option<Event>],
    requirements: &[Vec<(usize, usize)>],
    deadline: usize,
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let n = project.tasks.len();

    if !(1..=32).contains(&n) || deadline > 63 || project.capacity.len() > 16 {
        return None;
    }

    let mut index = vec![None; p.num_vars()];
    let mut missing = Vec::new();
    let mut work = 16_000_000usize;

    let mut needs = vec![Vec::new(); project.capacity.len()];
    let mut slots = Vec::new();
    let mut idle = Vec::new();
    let all = (1_u64 << deadline) - 1;

    for (i, t) in project.tasks.iter().enumerate() {
        index[t.column] = Some(i);
        missing.push(t.before);

        let last = 128 - windows[i].leading_zeros() as usize;

        if last == 0 || last - 1 + t.duration > deadline || t.modes.len() > 16 {
            return None;
        }

        // Each allowed selector assignment must contain a retained
        // mode. Removing extra selections only weakens its demand.
        for bits in 0usize..1 << t.selectors.len() {
            work = work.checked_sub(requirements[i].len())?;

            if requirements[i]
                .iter()
                .all(|&(mask, k)| ((mask & bits).count_ones() as usize) >= k)
                && !t.modes.iter().any(|m| m.bits & bits == m.bits)
            {
                return None;
            }
        }

        slots.push(idle.len());

        for m in &t.modes {
            for &(r, q) in &m.demand {
                needs[r].push((idle.len(), q));
            }
            idle.push(all << (last - 1 + t.duration));
        }
    }
    let mut remaining = vec![all; needs.len()];

    let mut support = vec![[0u64; 8]; idle.len()];

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, v) = p.constraints().row(i);
        let b = p.row_bounds().upper()[i];

        if cols.len() == 2 && v[0].abs() == 1. && v[0] == -v[1] {
            let k = usize::from(v[0] < 0.);

            if let (Some(a), Some(z)) = (index[cols[k] as usize], index[cols[1 - k] as usize])
                && b <= -(project.tasks[a].duration as f64)
            {
                missing[z] &= !(1 << a);
            }
        }

        if !(1. ..=7.).contains(&b)
            || cols.len() > 128
            || v.iter().any(|&a| a < 1.)
            || cols
                .iter()
                .any(|&j| p.var_bounds().lower()[j as usize] < 0.)
        {
            continue;
        }

        support.fill([0; 8]);

        for (&j, &a) in cols.iter().zip(v) {
            let Some(e) = events[j as usize] else {
                continue;
            };
            let t = &project.tasks[e.task];
            // A start outside the event invalidates every period the
            // task would occupy from that start.
            let outside = (windows[e.task] & !e.starts) as u64;
            let mut covered = all;

            for k in 0..t.duration {
                covered &= !(outside << k);
            }

            let mask = if let Some(s) = e.selector {
                let Some(k) = t.selectors.iter().position(|&x| x == s) else {
                    continue;
                };
                1 << k
            } else {
                0
            };

            work = work.checked_sub(t.modes.len() * 8)?;

            for (k, m) in t.modes.iter().enumerate() {
                if m.bits & mask == mask {
                    for mask in &mut support[slots[e.task] + k][1..=(a as usize).min(7)] {
                        *mask |= covered;
                    }
                }
            }
        }

        for (r, terms) in needs.iter().enumerate() {
            if b > project.capacity[r] as f64 || remaining[r] == 0 {
                continue;
            }
            // A row term is attributed to only one task. Each task
            // runs in just one mode, so a single term suffices for
            // each demand even when the modes share a switch.
            let mut hit = remaining[r];

            for &(j, q) in terms {
                hit &= idle[j] | *support[j].get(q)?;

                if hit == 0 {
                    break;
                }
            }
            remaining[r] &= !hit;
        }
    }

    (remaining.iter().all(|&x| x == 0) && missing.iter().all(|&x| x == 0)).then_some(())
}
