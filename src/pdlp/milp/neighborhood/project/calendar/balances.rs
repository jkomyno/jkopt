//! Read changes in a cumulative resource directly. A choice adds
//! its load once and removes it once. These endpoints suffice even
//! when the job stays active for hundreds of slots.

use super::super::{Elimination, Pricing, Problem, Row, small};
use super::bound::MAX_LOAD;
use super::{Calendar, HORIZON, Job, N};

#[derive(Clone, Copy, Default)]
struct Choice {
    group: Option<u16>,
    time: i32,
    start: u16,
    end: u16,
    load: u32,
}

impl Choice {
    fn change(&mut self, t: u16, delta: f64) -> Option<()> {
        if self.load == 0 && (1. ..=MAX_LOAD).contains(&delta) {
            self.start = t;
            self.load = delta as u32;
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
    times: [usize; N],
    loads: [u32; N],
    peak: bool,
}

// Only a single chain of balances and one start row per group may
// bypass general elimination. Every choice must describe one
// uninterrupted run with the same duration and height as its peers.
pub(in super::super) fn read(
    p: &Problem,
    groups: &[&[u32]],
    map: &Elimination,
    stop: &impl Fn() -> bool,
) -> Option<Schedule> {
    let count = groups.len();
    let slots = map.rows.len().checked_sub(count)?;

    if !(2..=N).contains(&count)
        || !(2..=HORIZON + 1).contains(&slots)
        || map.rows.iter().filter(|row| row.price.is_some()).count() != count
        || groups.iter().fold(1usize, |n, g| n.saturating_mul(g.len())) <= small::ENUMERATE
    {
        return None;
    }

    let mut resources = map.rows.iter().filter(|row| row.price.is_none());
    let first = resources.next()?.variable as u32;
    let second = map.source(resources.next()?.variable)?;
    p.constraints().row(second).0.binary_search(&first).ok()?;

    let mut choices = vec![Choice::default(); p.num_vars()];

    for (k, &group) in groups.iter().enumerate() {
        for &j in group {
            choices[j as usize].group = Some(k as u16);
        }
    }

    let mut times = [usize::MAX; N];
    let mut loads = [0; N];
    let mut charges = [0; N];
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

            let group = owner?;
            let start = &mut times[group];

            if *start != usize::MAX {
                return None;
            }

            *start = r;
            charges[group] = y;
            continue;
        }

        if !(1. ..=MAX_LOAD).contains(&row.hi)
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

    let peak = Pricing::shared(&mut charges[..count])?;
    let mut jobs = Vec::with_capacity(count);

    let mut columns = vec![usize::MAX; groups.iter().map(|g| g.len()).sum()];
    let mut offset = 0;

    for (group, &ids) in groups.iter().enumerate() {
        let row = map.rows.get(times[group])?;
        let (_, price) = row.price?;
        let release = ids
            .iter()
            .map(|&j| choices[j as usize].start as usize)
            .min()?;

        let latest = release + ids.len() - 1;
        let mut job = Job {
            group,
            offset,
            release,
            latest,
            ..Job::default()
        };

        for &j in ids {
            let j = j as usize;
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
        loads[group] = job.load as u32;
        jobs.push(job);
        offset += ids.len();
    }

    Some(Schedule {
        model: Calendar::from_jobs(jobs, capacity?)?,
        loads,
        columns,
        times,
        peak,
    })
}

impl Schedule {
    pub fn solve(&self, x: &mut [f64], rows: &[Row], stop: &impl Fn() -> bool) -> Option<f64> {
        let mut loads = [0.; HORIZON + 1];
        let mut best = 0;
        let mut rest = self.model.jobs.as_slice();
        let mut part = Calendar {
            capacity: self.model.capacity,
            jobs: Vec::new(),
            horizon: 0,
        };

        // Possible occupied slots form an interval for each job.
        // Cut the sorted list wherever the next job cannot overlap
        // any earlier job. Reuse a single buffer for separate parts.
        while let Some(first) = rest.first() {
            let mut end = first.latest + first.duration;
            let mut count = 1;

            while count < rest.len() && rest[count].release < end {
                end = end.max(rest[count].latest + rest[count].duration);
                count += 1;
            }
            let jobs = &rest[..count];
            rest = &rest[count..];
            let model = if count == self.model.jobs.len() {
                &self.model
            } else {
                part.jobs.clear();
                part.jobs.extend_from_slice(jobs);
                part.horizon = end;
                let mut offset = 0;

                for job in &mut part.jobs {
                    job.offset = offset;
                    offset += job.latest + 1 - job.release;
                }
                &part
            };

            let (starts, cost) = model.solve(self.peak, stop)?;
            best = if self.peak {
                best.max(cost)
            } else {
                best + cost
            };

            for (job, start) in jobs.iter().zip(starts) {
                x[self.columns[job.offset + start - job.release]] = 1.;
                let row = &rows[self.times[job.group]];
                let (y, offset) = row.price?;
                // cost = max(0, start - due) in calendar coordinates.
                // Undo the local origin shift for the actual start variable.
                x[row.variable] = row.offset + start as f64 - f64::from(job.due) - offset;
                x[y] = x[y].max(f64::from(job.cost(start)));

                for v in &mut loads[start..start + job.duration] {
                    *v += f64::from(self.loads[job.group]);
                }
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

    #[derive(PartialEq, Eq)]
    enum Layout {
        Connected,
        Separate,
        WrongTime,
        WrongEnd,
        ExtraLimit,
        Oversize,
        Batches,
        Wide(u32),
    }

    // Six jobs, six possible starts, two units of capacity. Each run
    // lasts two slots. Reverse the balance equations, alternate their
    // signs, shift each start variable and change the load origin.
    fn example(peak: bool, layout: Layout) -> Problem {
        let slots = if layout == Layout::Separate { 14 } else { 7 };
        let n = 48 + slots;
        let last = 18 + slots;
        let mut matrix = Vec::new();

        let mut lo = vec![0.; last + 1];
        let mut hi = lo.clone();

        let mut cost = vec![0.; n];

        let mut upper = vec![1.; n];
        let z = |t: usize| 36 + t;
        let sign = |t: usize| if t.is_multiple_of(2) { 1. } else { -1. };

        for t in 0..slots {
            let r = slots - 1 - t;
            lo[r] = sign(t);
            hi[r] = lo[r];
            let capacity = match layout {
                Layout::Batches => 2013.,
                Layout::Wide(capacity) => f64::from(capacity),
                _ => 2.,
            };
            upper[z(t)] = t as f64 + 1. + capacity;
            matrix.push((r, z(t), sign(t)));

            if t != 0 {
                matrix.push((r, z(t - 1), -sign(t)));
            }
        }
        for g in 0..6 {
            let clock = 36 + slots + g;
            let y = 42 + slots + if peak { 0 } else { g };
            let row = slots + 3 * g;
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
                let at = t as f64
                    + local
                    + if j == 5 && layout == Layout::WrongTime {
                        1.
                    } else {
                        0.
                    };

                if at != 0. {
                    matrix.push((row + 1, j, -at));
                }

                let start = t + if layout == Layout::Separate && g % 2 == 1 {
                    7
                } else {
                    0
                };

                let load = if let Layout::Wide(_) = layout {
                    if g % 2 == 0 { 86_458. } else { 44_614. }
                } else if layout == Layout::Batches {
                    995. + g as f64
                } else if layout == Layout::Oversize && g == 0 {
                    4.
                } else {
                    1.
                };
                matrix.push((slots - 1 - start, j, -sign(start) * load));

                if start + 2 < slots {
                    let end = if j == 0 && layout == Layout::WrongEnd {
                        3
                    } else {
                        start + 2
                    };
                    matrix.push((slots - 1 - end, j, sign(end) * load));
                }
                if t == 0 {
                    matrix.push((last, j, 1.));
                }
            }
        }
        // An omitted restriction may prevent attaining the relaxed cost.
        hi[last] = if layout == Layout::ExtraLimit { 0. } else { 6. };
        let build = if peak {
            Problem::maximize
        } else {
            Problem::minimize
        };

        build(
            cost,
            Csr::from_triplets(last + 1, n, matrix).unwrap(),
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
        let members = (0..36).collect::<Vec<u32>>();
        let groups = members
            .as_chunks::<6>()
            .0
            .iter()
            .map(|g| g.as_slice())
            .collect::<Vec<_>>();

        for peak in [false, true] {
            let p = example(peak, Layout::Connected);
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

        for fault in [Layout::WrongTime, Layout::WrongEnd] {
            let p = example(false, fault);
            let map = Elimination::new(&p, &ids, true, &|| false).unwrap();
            assert!(read(&p, &groups, &map, &|| false).is_none());
        }

        assert!(solve(&example(false, Layout::ExtraLimit), &ids, || false).is_none());
    }

    #[test]
    fn original_loads_survive_both_rescaling_and_the_origin_shift() {
        let ids = (0..36).collect::<Vec<_>>();

        for peak in [false, true] {
            let p = example(peak, Layout::Batches);
            let answer = solve(&p, &ids, || false).unwrap();
            assert_eq!(answer.violation, 0.);
            assert_eq!(answer.objective, if peak { 9. - 4. } else { 9. + 12. });
            let work = answer.x[36..43].iter().sum::<f64>() - 28.;
            assert_eq!(work, 2. * (995..=1000).sum::<i32>() as f64);
        }
    }

    #[test]
    fn large_native_loads_fit_the_same_calendar_as_small_batches() {
        let ids = (0..36).collect::<Vec<_>>();

        for peak in [false, true] {
            let p = example(peak, Layout::Wide(131_072));
            let answer = solve(&p, &ids, || false).unwrap();
            assert_eq!(answer.violation, 0.);
            // Each pair fills the entire capacity. No three jobs fit.
            assert_eq!(answer.objective, if peak { 9. - 4. } else { 9. + 12. });
            let work = answer.x[36..43].iter().sum::<f64>() - 28.;
            assert_eq!(work, 6. * 131_072.);
        }

        // A larger input range must not extend fixed-point pricing.
        let p = example(false, Layout::Wide(131_073));
        assert!(solve(&p, &ids, || false).is_none());
    }

    #[test]
    fn oversized_jobs_cannot_index_the_event_table() {
        let ids = (0..36).collect::<Vec<_>>();
        let p = example(false, Layout::Oversize);
        assert!(solve(&p, &ids, || false).is_none());
    }

    #[test]
    fn disjoint_windows_share_one_peak_but_have_separate_start_indices() {
        let ids = (0..36).collect::<Vec<_>>();

        for peak in [false, true] {
            let p = example(peak, Layout::Separate);
            let answer = solve(&p, &ids, || false).unwrap();
            assert_eq!(answer.violation, 0.);
            // Each batch of three has minimum delays 0, 0 and 2.
            assert_eq!(answer.objective, if peak { 9. - 2. } else { 9. + 4. });
        }
    }
}
