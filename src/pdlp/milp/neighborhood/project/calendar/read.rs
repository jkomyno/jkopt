use super::{CAPACITY, Calendar, Csr, HORIZON, Job, N, Pricing, Row};

// Interpret projected upper rows as unit time slots. Every choice
// contributes to exactly 'duration' different slots. Assign each used
// row a distinct period in the intersection of its jobs' intervals.
// Since there are precisely 'duration' periods in each such interval,
// this checks the full rectangular load, including the interior slots.
pub(super) fn calendar(
    part: &[usize],
    groups: &[(usize, Vec<usize>)],
    columns: &Csr<f64>,
    rows: &[Row],
    prices: &Pricing,
) -> Option<(Calendar, Vec<usize>)> {
    if prices.peak || !(2..=N).contains(&part.len()) {
        return None;
    }
    let mut jobs = Vec::with_capacity(part.len());
    let mut options = Vec::with_capacity(part.iter().map(|&k| groups[k].1.len()).sum());

    let mut windows = vec![(usize::MAX, 0usize); rows.len()];
    let mut capacity = None;
    let mut horizon = 0;

    for (group, &k) in part.iter().enumerate() {
        let start = prices.starts[k];
        let time = &rows[start];
        let due = time.offset - time.price?.1;

        if due.fract() != 0. || due.abs() > 65_536. {
            return None;
        }

        let offset = options.len();
        let size = groups[k].1.len();

        if size > HORIZON {
            return None;
        }

        let mut job = Job {
            release: HORIZON,
            group,
            due: due as i32,
            offset,
            ..Job::default()
        };

        let mut placements = [usize::MAX; HORIZON];

        for &j in &groups[k].1 {
            let (indices, values) = columns.row(j);
            let mut first = time.offset;
            let mut count = 0;

            for (&i, &v) in indices.iter().zip(values) {
                let i = i as usize;

                if i == start {
                    first += v;
                } else {
                    let cap = rows[i].hi;

                    if rows[i].price.is_some()
                        || !(1.0..=CAPACITY as f64).contains(&cap)
                        || !(1.0..=cap).contains(&v)
                        || cap.fract() != 0.
                        || v.fract() != 0.
                        || capacity
                            .replace(cap as usize)
                            .is_some_and(|c| c != cap as usize)
                        || (job.load != 0 && job.load != v as usize)
                    {
                        return None;
                    }
                    job.load = v as usize;
                    count += 1;
                }
            }

            if count == 0
                || (job.duration != 0 && job.duration != count)
                || first < 0.
                || first.fract() != 0.
                || first + count as f64 > HORIZON as f64
            {
                return None;
            }
            let t = first as usize;

            if placements[t] != usize::MAX || prices.cost[j] != f64::from(job.cost(t)) {
                return None;
            }
            placements[t] = j;
            job.duration = count;
            job.release = job.release.min(t);
            job.latest = job.latest.max(t);
            horizon = horizon.max(t + count);

            for &i in indices {
                let i = i as usize;

                if i != start {
                    windows[i].0 = windows[i].0.min(t + count);
                    windows[i].1 = windows[i].1.max(t);
                }
            }
        }

        if job.latest + 1 - job.release != size {
            return None;
        }
        options.extend_from_slice(&placements[job.release..=job.latest]);
        jobs.push(job);
    }

    windows.retain(|&(end, _)| end != usize::MAX);
    windows.sort_unstable();

    let mut slots = [false; HORIZON];

    for (end, begin) in windows {
        if begin >= end {
            return None;
        }

        *slots[begin..end].iter_mut().find(|occupied| !**occupied)? = true;
    }

    jobs.sort_unstable_by_key(|j| (j.release, j.latest, j.duration, j.load, j.due));

    Some((
        Calendar {
            jobs,
            capacity: capacity?,
            horizon,
        },
        options,
    ))
}
