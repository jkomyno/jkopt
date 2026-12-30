//! Read changes in a cumulative resource directly. A choice adds
//! its load once and removes it once. These endpoints suffice even
//! when the job stays active for hundreds of slots.

use super::super::{Elimination, Problem, Row};
use super::{CAPACITY, Calendar, HORIZON, Job, N, WORK};

#[derive(Clone, Copy, Default)]
struct Choice {
    group: Option<u16>,
    time: i32,
    start: u16,
    end: u16,
    load: u16,
}

impl Choice {
    fn change(&mut self, t: u16, delta: f64) -> Option<()> {
        if self.load == 0 && (1. ..=CAPACITY as f64).contains(&delta) {
            self.start = t;
            self.load = delta as u16;
        } else if self.end == 0 && self.load != 0 && delta == -f64::from(self.load) {
            self.end = t;
        } else {
            return None;
        }
        Some(())
    }
}

pub(in super::super) struct Schedule {
    model: Calendar,
    columns: Vec<usize>,
    times: Vec<usize>,
    peak: bool,
}

// Only a single chain of balances and one start row per group may
// bypass general elimination. Disconnected components can use the
// smaller independent enumerations in the caller.
pub(in super::super) fn read(
    p: &Problem,
    groups: &[(usize, Vec<usize>)],
    map: &Elimination,
    stop: &impl Fn() -> bool,
) -> Option<Schedule> {
    let count = groups.len();
    let slots = map.rows.len().checked_sub(count)?;
    if !(2..=N).contains(&count)
        || !(2..=HORIZON + 1).contains(&slots)
        || map.rows.iter().filter(|row| row.price.is_some()).count() != count
        || groups
            .iter()
            .fold(1usize, |n, (_, g)| n.saturating_mul(g.len()))
            <= 16_384
    {
        return None;
    }

    let mut resources = map.rows.iter().filter(|row| row.price.is_none());
    let first = resources.next()?.variable as u32;
    let second = map.source(resources.next()?.variable)?;
    p.constraints().row(second).0.binary_search(&first).ok()?;

    let mut choices = vec![Choice::default(); p.num_vars()];
    for (k, (_, group)) in groups.iter().enumerate() {
        for &j in group {
            choices[j].group = Some(k as u16);
        }
    }

    let mut times = vec![usize::MAX; count];
    let mut charges = Vec::with_capacity(count);
    let mut previous = None;
    let mut capacity = None;
    let mut t = 0u16;
    for (r, row) in map.rows.iter().enumerate() {
        if r.is_multiple_of(32) && stop() {
            return None;
        }
        if p.objective()[row.variable] != 0. {
            return None;
        }
        let (cols, vs) = p.constraints().row(map.source(row.variable)?);
        let pivot = vs[cols.binary_search(&(row.variable as u32)).ok()?];
        // All coefficients are small integers, and the substitution
        // pass checked unit pivots. A missing time coefficient is zero.
        let terms = cols
            .iter()
            .zip(vs)
            .filter(|&(&j, _)| j as usize != row.variable)
            .map(|(&j, &a)| (j as usize, -a * pivot));
        if let Some((y, _)) = row.price {
            let mut owner = None;
            for (j, a) in terms {
                let k = choices[j].group? as usize;
                if owner.replace(k).is_some_and(|prior| prior != k) {
                    return None;
                }
                choices[j].time = a as i32;
            }
            let start = &mut times[owner?];
            if *start != usize::MAX {
                return None;
            }
            *start = r;
            charges.push(y);
            continue;
        }
        if !(1. ..=CAPACITY as f64).contains(&row.hi)
            || capacity
                .replace(row.hi as usize)
                .is_some_and(|c| c as f64 != row.hi)
        {
            return None;
        }
        // After removing the constant offset, each row must copy
        // the immediately preceding load and add only switch terms.
        let mut parent = None;
        for (j, a) in terms {
            if choices[j].group.is_some() {
                choices[j].change(t, a)?;
            } else if a != 1. || parent.replace(j).is_some() {
                return None;
            }
        }
        if parent != previous {
            return None;
        }
        previous = Some(row.variable);
        t += 1;
    }

    charges.sort_unstable();
    charges.dedup();
    let peak = charges.len() == 1;
    if !peak && charges.len() != count {
        return None;
    }

    let mut jobs = Vec::with_capacity(count);
    let mut columns = vec![usize::MAX; groups.iter().map(|(_, g)| g.len()).sum()];
    let mut offset = 0;
    for (group, (_, ids)) in groups.iter().enumerate() {
        let row = map.rows.get(times[group])?;
        let (_, price) = row.price?;
        let release = ids.iter().map(|&j| choices[j].start as usize).min()?;
        let latest = release + ids.len() - 1;
        let mut job = Job {
            group,
            offset,
            release,
            latest,
            ..Job::default()
        };
        for &j in ids {
            let c = choices[j];
            let start = c.start as usize;
            let end = if c.end == 0 { slots } else { c.end as usize };
            let due = start as i32 - c.time - price as i32;
            if c.load == 0
                || end > HORIZON
                || end <= start
                || start > latest
                || due.abs() > 65_536
                || columns[offset + start - release] != usize::MAX
            {
                return None;
            }
            let duration = end - start;
            let load = c.load as usize;
            if job.duration != 0 && (duration, load, due) != (job.duration, job.load, job.due) {
                return None;
            }
            job.duration = duration;
            job.load = load;
            job.due = due;
            columns[offset + start - release] = j;
        }
        jobs.push(job);
        offset += ids.len();
    }
    jobs.sort_unstable_by_key(|j| (j.release, j.latest, j.duration, j.load, j.due));
    let mut horizon = 0;
    for (i, j) in jobs.iter().enumerate() {
        if i != 0 && j.release >= horizon {
            return None;
        }
        horizon = horizon.max(j.latest + j.duration);
    }
    Some(Schedule {
        model: Calendar {
            jobs,
            capacity: capacity?,
            horizon,
        },
        columns,
        times,
        peak,
    })
}

impl Schedule {
    pub fn solve(&self, x: &mut [f64], rows: &[Row], stop: &impl Fn() -> bool) -> Option<f64> {
        let (starts, best) = if self.peak {
            self.model.minimum_peak(stop, WORK)?
        } else {
            self.model.minimum(stop)?
        };
        let mut loads = [0.; HORIZON + 1];
        for (job, start) in self.model.jobs.iter().zip(starts) {
            x[self.columns[job.offset + start - job.release]] = 1.;
            let row = &rows[self.times[job.group]];
            let (y, offset) = row.price?;
            // cost = max(0, start - due) in calendar coordinates.
            // Undo the local origin shift for the actual start variable.
            x[row.variable] = row.offset + start as f64 - f64::from(job.due) - offset;
            x[y] = x[y].max(f64::from(job.cost(start)));
            for v in &mut loads[start..start + job.duration] {
                *v += job.load as f64;
            }
        }
        for (row, load) in rows.iter().filter(|r| r.price.is_none()).zip(loads) {
            x[row.variable] = row.offset + load;
        }
        Some(f64::from(best))
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::small::solve;
    use super::*;
    use crate::{Bounds, Csr};

    // Six jobs, six possible starts, two units of capacity. Each run
    // lasts two slots. Reverse the balance equations, alternate their
    // signs, shift each start variable and change the load origin.
    fn example(peak: bool, fault: usize) -> Problem {
        let n = 55;
        let mut matrix = Vec::new();
        let mut lo = vec![0.; 26];
        let mut hi = lo.clone();
        let mut cost = vec![0.; n];
        let mut upper = vec![1.; n];
        let z = |t: usize| 36 + t;
        let sign = |t: usize| if t.is_multiple_of(2) { 1. } else { -1. };
        for t in 0..7 {
            let r = 6 - t;
            lo[r] = sign(t);
            hi[r] = lo[r];
            upper[z(t)] = t as f64 + 3.;
            matrix.push((r, z(t), sign(t)));
            if t != 0 {
                matrix.push((r, z(t - 1), -sign(t)));
            }
        }
        for g in 0..6 {
            let clock = 43 + g;
            let y = if peak { 49 } else { 49 + g };
            let row = 7 + 3 * g;
            let local = g as f64;
            upper[clock] = 32.;
            upper[y] = 32.;
            cost[y] = if peak { -1. } else { 1. };
            lo[row] = 1.;
            hi[row] = 1.;
            lo[row + 1] = 3.;
            hi[row + 1] = 3.;
            lo[row + 2] = -3. - local;
            hi[row + 2] = f64::INFINITY;
            matrix.push((row + 1, clock, 1.));
            matrix.push((row + 2, clock, -1.));
            matrix.push((row + 2, y, 1.));
            for t in 0..6 {
                let j = 6 * g + t;
                matrix.push((row, j, 1.));
                let at = t as f64 + local + if j == 5 && fault == 1 { 1. } else { 0. };
                if at != 0. {
                    matrix.push((row + 1, j, -at));
                }
                matrix.push((6 - t, j, -sign(t)));
                if t + 2 < 7 {
                    let end = if j == 0 && fault == 2 { 3 } else { t + 2 };
                    matrix.push((6 - end, j, sign(end)));
                }
                if t == 0 {
                    matrix.push((25, j, 1.));
                }
            }
        }
        // An omitted restriction may prevent attaining the relaxed cost.
        hi[25] = if fault == 3 { 0. } else { 2. };
        let build = if peak {
            Problem::maximize
        } else {
            Problem::minimize
        };
        build(
            cost,
            Csr::from_triplets(26, n, matrix).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; n], upper).unwrap(),
        )
        .unwrap()
        .with_offset(9.)
        .unwrap()
    }

    #[test]
    fn balance_endpoints_restore_loads_local_times_and_charges() {
        let ids = (0..36).collect::<Vec<_>>();
        let groups = (0..6)
            .map(|g| (1, (6 * g..6 * g + 6).collect()))
            .collect::<Vec<_>>();
        for peak in [false, true] {
            let p = example(peak, 0);
            let map = Elimination::new(&p, &ids, true, &|| false).unwrap();
            let schedule = read(&p, &groups, &map, &|| false).unwrap();
            assert!(
                schedule
                    .model
                    .jobs
                    .iter()
                    .all(|j| j.duration == 2 && j.due == 0)
            );
            let answer = solve(&p, &ids, || false).unwrap();
            assert_eq!(answer.violation, 0.);
            // In each two-slot block at most two jobs can begin.
            assert_eq!(answer.objective, if peak { 9. - 4. } else { 9. + 12. });
            assert_eq!(&answer.x[36..43], &[3., 4., 5., 6., 7., 8., 7.]);
        }
        for fault in [1, 2] {
            let p = example(false, fault);
            let map = Elimination::new(&p, &ids, true, &|| false).unwrap();
            assert!(read(&p, &groups, &map, &|| false).is_none());
        }
        assert!(solve(&example(false, 3), &ids, || false).is_none());
    }
}
