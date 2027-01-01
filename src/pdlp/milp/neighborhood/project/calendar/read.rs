use super::super::small;
use super::{CAPACITY, Calendar, Csr, HORIZON, Job, N, Pricing, Row};

// Both the upper bound and the subtracted origin have magnitude
// at most 2^16. Even multiplying by CAPACITY + 1 fits in 32 bits.
pub(super) const MAX_LOAD: f64 = 2. * small::MAX;

impl Calendar {
    pub(super) fn from_jobs(mut jobs: Vec<Job>, capacity: usize) -> Option<Self> {
        if jobs.iter().any(|j| j.load == 0 || j.load > capacity) {
            return None;
        }

        let capacity = if capacity <= CAPACITY {
            capacity
        } else {
            // Look for a smaller capacity k with integer loads q such
            // that k*w <= capacity*q < (k+1)*w for every job of load w.
            // Sum either inequality over any nonempty active set. A
            // total q <= k fits in the original resource, and a total
            // q >= k+1 exceeds it. This also handles unequal batch sizes.
            let scaled = |k: usize, w: usize| (k * w).div_ceil(capacity);

            if let Some(k) = (1..=CAPACITY).find(|&k| {
                jobs.iter()
                    .all(|j| capacity * scaled(k, j.load) < (k + 1) * j.load)
            }) {
                for j in &mut jobs {
                    j.load = scaled(k, j.load);
                }

                k
            } else {
                capacity
            }
        };
        jobs.sort_unstable_by_key(|j| (j.release, j.latest, j.duration, j.load, j.due));
        let horizon = jobs.iter().map(|j| j.latest + j.duration).max()?;

        Some(Self {
            jobs,
            capacity,
            horizon,
        })
    }
}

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
    if !(2..=N).contains(&part.len()) {
        return None;
    }

    // A translated start variable gains an equation constant, but
    // the placement coefficients can still be absolute time slots.
    // When options encode local times instead, try including the
    // constant. Both readings must match all prices and rectangles.
    let read = |local| on_clock(part, groups, columns, rows, prices, local);
    read(false).or_else(|| {
        if part.iter().any(|&k| rows[prices.starts[k]].offset != 0.) {
            read(true)
        } else {
            None
        }
    })
}

fn on_clock(
    part: &[usize],
    groups: &[(usize, Vec<usize>)],
    columns: &Csr<f64>,
    rows: &[Row],
    prices: &Pricing,
    local: bool,
) -> Option<(Calendar, Vec<usize>)> {
    let mut jobs = Vec::with_capacity(part.len());
    let mut options = Vec::with_capacity(part.iter().map(|&k| groups[k].1.len()).sum());

    let mut windows = vec![(usize::MAX, 0usize); rows.len()];
    let mut capacity = None;

    for (group, &k) in part.iter().enumerate() {
        let start = prices.starts[k];
        let time = &rows[start];
        let origin = if local { time.offset } else { 0. };
        let due = origin - time.price?.1;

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
            let mut first = origin;
            let mut count = 0;

            for (&i, &v) in indices.iter().zip(values) {
                let i = i as usize;

                if i == start {
                    first += v;
                } else {
                    let cap = rows[i].hi;

                    if rows[i].price.is_some()
                        || !(1.0..=MAX_LOAD).contains(&cap)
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

    Some((Calendar::from_jobs(jobs, capacity?)?, options))
}
