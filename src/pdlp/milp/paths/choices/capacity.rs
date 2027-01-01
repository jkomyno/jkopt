//! A lower bound on the time consumed by a clique of pairwise
//! exclusions. The lags can depend on both endpoints. No clock
//! origin, order of input, or particular objective is required.

use super::{Choices, Distances, PORTS, UNREACHED};

#[derive(Clone, Copy, Default)]
struct Job {
    release: i64,
    due: i64,
    length: i64,
    bit: u64,
}

// For each due date, even a preemptive schedule needs enough time
// after every release to finish all the work in that window. In
// release order, the final busy period exposes a violated window.
// Its longest jobs give a short explanation without another search.
fn overloaded(jobs: &mut [Job]) -> Option<u64> {
    jobs.sort_unstable_by_key(|j| j.release);

    for k in 0..jobs.len() {
        let due = jobs[k].due;
        let mut start = i64::MIN;
        let mut end = i64::MIN;

        for job in jobs.iter().filter(|j| j.due <= due) {
            if job.release >= end {
                start = job.release;
                end = start;
            }
            end += job.length;
        }

        if end > due {
            jobs.sort_unstable_by_key(|j| std::cmp::Reverse(j.length));
            let mut selected = 0;
            let mut room = due - start;

            for job in jobs.iter().filter(|j| j.release >= start && j.due <= due) {
                room -= job.length;
                selected |= job.bit;

                if room < 0 {
                    return Some(selected);
                }
            }
        }
    }

    None
}

pub(super) fn conflict(
    choices: &Choices,
    graph: &Distances,
    clocks: &[u16],
    active: &[u16],
) -> Option<u64> {
    let n = clocks.len();

    if !(3..=64).contains(&n) || active.len() != n * (n - 1) / 2 {
        return None;
    }

    let mut id = [0usize; PORTS];

    for (i, &v) in clocks.iter().enumerate() {
        id[usize::from(v)] = i;
    }

    let mut covered = [0u64; 64];
    let mut shift = [0i64; 64];
    let m = n as i64;
    let scale = m * (m - 2);

    // Check exactly one disjunction for each pair. A change of
    // coordinates x[i] += t[i] changes w[i,j] by t[j] - t[i].
    // Subtracting the sum of w[i,j] + (m-1) w[j,i] from scale*x[i]
    // cancels every t[i] up to one common translation. This also
    // recovers the processing lengths when w[i,j] = p[i]+c[i]-c[j].
    for &index in active {
        let group = choices.clauses[usize::from(index)];
        let [a, b] = choices.arms(group) else {
            return None;
        };
        let (a, b) = (a.edge, b.edge);

        if a.from == 0 || a.to == 0 || a.from != b.to || a.to != b.from {
            return None;
        }
        let u = id[usize::from(a.from)];
        let v = id[usize::from(a.to)];

        if u == v || covered[u] >> v & 1 != 0 {
            return None;
        }
        covered[u] |= 1 << v;
        covered[v] |= 1 << u;
        shift[u] -= i64::from(a.lag) + (m - 1) * i64::from(b.lag);
        shift[v] -= i64::from(b.lag) + (m - 1) * i64::from(a.lag);
    }

    // In the shifted coordinates every chosen direction separates
    // its tail from its head by at least the tail's minimum outgoing
    // lag. Hence all the strictly positive intervals are disjoint.
    let mut length = [i64::MAX; 64];

    for &index in active {
        for arm in choices.arms(choices.clauses[usize::from(index)]) {
            let e = arm.edge;
            let u = id[usize::from(e.from)];
            let v = id[usize::from(e.to)];
            length[u] = length[u].min(i64::from(e.lag) * scale + shift[v] - shift[u]);
        }
    }

    let mut jobs = [Job::default(); 64];
    let mut count = 0;

    for (i, &v) in clocks.iter().enumerate() {
        let first = graph.get(0, v);
        let back = graph.get(v, 0);

        if length[i] > 0 && first != UNREACHED && back != UNREACHED {
            jobs[count] = Job {
                release: i64::from(first) * scale + shift[i],
                due: shift[i] - i64::from(back) * scale + length[i],
                length: length[i],
                bit: 1 << i,
            };

            count += 1;
        }
    }

    let selected = overloaded(&mut jobs[..count])?;
    let mut core = 0;

    // The chosen window and lengths stay valid if every separation
    // among the selected jobs is active. No other reward is needed.
    for &index in active {
        let group = choices.clauses[usize::from(index)];
        let e = choices.arms(group)[0].edge;

        if selected >> id[usize::from(e.from)] & 1 != 0
            && selected >> id[usize::from(e.to)] & 1 != 0
        {
            core |= group.requires;
        }
    }
    Some(core)
}
