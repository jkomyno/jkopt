//! Reconstruct a project schedule from precedence arcs and the first
//! time slice of resource rows. Only a check of the complete original
//! model can turn the proposed schedule into an incumbent.

mod load;
mod multi;

use super::{Incumbent, Indicator, Problem, complete, verify};

struct Task {
    column: usize,
    duration: usize,
    before: u64,
    selectors: Vec<usize>,
    modes: Vec<Mode>,
}

struct Mode {
    bits: usize,
    demand: Vec<(usize, usize)>,
}

type Schedule = Vec<(usize, usize)>;

struct Project {
    tasks: Vec<Task>,
    capacity: Vec<usize>,
    finish: usize,
    horizon: usize,
}

impl Project {
    fn read(p: &Problem, gates: &[Indicator], stop: &impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();

        let c = p.objective();
        let finish = c.iter().position(|&v| v != 0.)?;
        let horizon = p.var_bounds().upper()[finish];

        if c[finish] * p.sense().sign() != 1.
            || c[finish + 1..].iter().any(|&v| v != 0.)
            || !(1. ..=127.).contains(&horizon)
        {
            return None;
        }
        let rows = p.row_bounds();
        let vars = p.var_bounds();

        let mut durations = vec![0; n];

        let mut complement = vec![None; n];

        let mut joint = vec![None; n];
        let mut edges = Vec::new();
        let mut requirements = Vec::new();

        for i in 0..p.num_rows() {
            if i % 512 == 0 && stop() {
                return None;
            }
            let (cols, v) = p.constraints().row(i);
            let u = rows.upper()[i];

            if rows.lower()[i] == -1. && u == -1. && v == [-1., -1.] {
                complement[cols[0] as usize] = Some(cols[1] as usize);
                complement[cols[1] as usize] = Some(cols[0] as usize);
            }
            if rows.lower()[i].is_finite() {
                continue;
            }

            if cols.len() == 2
                && (-127. ..=-1.).contains(&u)
                && u.fract() == 0.
                && v[0].abs() == 1.
                && v[1] == -v[0]
            {
                let k = usize::from(v[0] < 0.);
                let j = cols[k] as usize;
                durations[j] = (-u) as usize;
                edges.push((j, cols[1 - k] as usize));
            }

            if cols.len() == 3
                && u == 1.
                && let Some(k) = v.iter().position(|&a| a == -1.)
                && v[(k + 1) % 3] == 1.
                && v[(k + 2) % 3] == 1.
            {
                joint[cols[k] as usize] =
                    Some([cols[(k + 1) % 3] as usize, cols[(k + 2) % 3] as usize]);
            }

            if (2..=8).contains(&cols.len()) && u < 0. && v.iter().all(|&a| a == -1.) {
                requirements.push((cols, (-u).ceil() as usize));
            }
        }

        let mut tasks = Vec::new();

        let mut index = vec![None; n];

        for (j, duration) in durations.into_iter().enumerate() {
            if duration == 0 {
                continue;
            }

            index[j] = Some(tasks.len());
            tasks.push(Task {
                column: j,
                duration,
                before: 0,
                selectors: Vec::new(),
                modes: Vec::new(),
            });
        }
        if !(2..=63).contains(&tasks.len()) {
            return None;
        }
        for (j, k) in edges {
            if k != finish {
                tasks[index[k]?].before |= 1 << index[j]?;
            }
        }

        // The complement of a switch that enforces start <= 0
        // when off represents activity in the first period.
        let mut active = vec![None; n];

        for g in gates {
            let (cols, v) = p.constraints().row(g.row);

            if !g.value
                && g.upper == 0.
                && v == [1.]
                && let Some(z) = complement[g.column]
            {
                active[z] = index[cols[0] as usize];
            }
        }

        let mut capacity = Vec::new();

        let mut load = vec![Vec::new(); tasks.len()];

        for i in 0..p.num_rows() {
            let (cols, v) = p.constraints().row(i);
            let u = rows.upper()[i];

            if !(4..=128).contains(&cols.len())
                || !(1. ..=8.).contains(&u)
                || v.iter().any(|&a| a < 1. || a > u || a.fract() != 0.)
            {
                continue;
            }

            let entries = cols
                .iter()
                .map(|&j| {
                    let j = j as usize;

                    if let Some(t) = active[j] {
                        return Some((t, None));
                    }
                    let [x, y] = joint[j]?;
                    active[x]
                        .map(|t| (t, Some(y)))
                        .or_else(|| active[y].map(|t| (t, Some(x))))
                })
                .collect::<Option<Vec<_>>>();
            let Some(entries) = entries else {
                continue;
            };

            if capacity.len() >= 32 {
                return None;
            }
            for ((t, selector), &w) in entries.into_iter().zip(v) {
                if let Some(s) = selector
                    && !tasks[t].selectors.contains(&s)
                {
                    tasks[t].selectors.push(s);
                }
                load[t].push((capacity.len(), selector, w as usize));
            }
            capacity.push(u as usize);
        }

        if capacity.is_empty() {
            return None;
        }

        for (task, entries) in tasks.iter_mut().zip(load) {
            let switches = &task.selectors;

            if switches.len() > 8 || entries.is_empty() || stop() {
                return None;
            }

            let mut choices = Vec::new();

            for &(cols, k) in &requirements {
                if let Some(mask) = cols.iter().try_fold(0usize, |m, &j| {
                    switches
                        .iter()
                        .position(|&s| s == j as usize)
                        .map(|i| m | (1 << i))
                }) {
                    choices.push((mask, k));
                }
            }

            for bits in 0usize..1 << switches.len() {
                if choices
                    .iter()
                    .any(|&(mask, k)| ((bits & mask).count_ones() as usize) < k)
                {
                    continue;
                }

                let on = |j| {
                    switches
                        .iter()
                        .position(|&s| s == j)
                        .is_some_and(|i| bits & (1 << i) != 0)
                };

                if switches.iter().any(|&j| {
                    f64::from(on(j)) < vars.lower()[j] || f64::from(on(j)) > vars.upper()[j]
                }) {
                    continue;
                }

                // A strict superset only adds resource demand.
                if task.modes.iter().any(|m| m.bits & bits == m.bits) {
                    continue;
                }

                let mut demand = vec![0; capacity.len()];

                for &(r, s, w) in &entries {
                    if s.is_none_or(on) {
                        demand[r] += w;
                    }
                }

                if demand.iter().zip(&capacity).all(|(d, c)| d <= c) {
                    task.modes.push(Mode {
                        bits,
                        demand: demand
                            .into_iter()
                            .enumerate()
                            .filter(|&(_, d)| d > 0)
                            .collect(),
                    });
                }
            }

            if task.modes.is_empty() {
                return None;
            }
        }

        Some(Self {
            tasks,
            capacity,
            finish,
            horizon: horizon as usize,
        })
    }

    // used[r][q] marks periods already consuming at least q units.
    // A job needing d units conflicts at level capacity - d + 1.
    fn build(
        &self,
        order: &[usize],
        preference: &[usize],
        limit: usize,
        schedule: &mut [(usize, usize)],
    ) -> Option<usize> {
        let mut used = [[0_u128; 9]; 32];
        let mut done = 0_u64;
        let mut makespan = 0;

        for _ in order {
            let &i = order
                .iter()
                .find(|&&j| done & (1 << j) == 0 && self.tasks[j].before & !done == 0)?;

            let task = &self.tasks[i];
            let mut ready = 0;
            let mut parents = task.before;

            while parents != 0 {
                let j = parents.trailing_zeros() as usize;
                ready = ready.max(schedule[j].0 + self.tasks[j].duration);
                parents &= parents - 1;
            }
            if ready + task.duration > limit {
                return None;
            }
            let mut start = limit + 1;
            let mut chosen = 0;
            let mask = (1_u128 << task.duration) - 1;

            for k in 0..task.modes.len() {
                let m = (preference[i] + k) % task.modes.len();
                let mut blocked = 0;

                for &(r, q) in &task.modes[m].demand {
                    blocked |= used[r][self.capacity[r] - q + 1];
                }

                let mut t = ready;

                while t + task.duration <= limit && t < start {
                    let conflict = (blocked >> t) & mask;

                    if conflict == 0 {
                        start = t;
                        chosen = m;
                        break;
                    }
                    t += 128 - conflict.leading_zeros() as usize;
                }
                if start == ready {
                    break;
                }
            }
            if start > limit {
                return None;
            }
            let span = mask << start;

            for &(r, q) in &task.modes[chosen].demand {
                for h in (q + 1..=self.capacity[r]).rev() {
                    used[r][h] |= used[r][h - q] & span;
                }

                for occupied in &mut used[r][1..=q] {
                    *occupied |= span;
                }
            }
            schedule[i] = (start, chosen);
            makespan = makespan.max(start + task.duration);
            done |= 1 << i;
        }

        Some(makespan)
    }
}

fn generator() -> impl FnMut(usize) -> usize {
    let mut state = 17_u64;
    move |n| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % n
    }
}

impl Project {
    // The longest remaining chain gives a latest start at the target
    // makespan. Summing lateness distinguishes orders with equal spans.
    fn earlier(&self, target: usize, stop: &impl Fn() -> bool) -> Option<(usize, Schedule)> {
        let n = self.tasks.len();
        let mut tail = self.tasks.iter().map(|t| t.duration).collect::<Vec<_>>();

        for _ in 0..n {
            let mut changed = false;

            for (i, task) in self.tasks.iter().enumerate() {
                let mut pred = task.before;

                while pred != 0 {
                    let j = pred.trailing_zeros() as usize;
                    pred &= pred - 1;
                    let length = self.tasks[j].duration + tail[i];

                    if length > target {
                        return None;
                    }

                    if tail[j] < length {
                        tail[j] = length;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }

        let mut random = generator();
        let mut order = (0..n).collect::<Vec<_>>();

        let mut preference = vec![0; n];

        let mut schedule = vec![(0, 0); n];
        let mut score = usize::MAX;
        const RESTART: usize = 10_000;
        for t in 0..10 * RESTART {
            if t % 32 == 0 && stop() {
                return None;
            }

            if t % RESTART == 0 {
                score = usize::MAX;

                for k in (1..n).rev() {
                    order.swap(k, random(k + 1));
                }

                for (v, task) in preference.iter_mut().zip(&self.tasks) {
                    *v = random(task.modes.len());
                }
            }

            let i = random(n);
            let j = random(n);
            let k = random(n);
            let old = preference[k];
            let worker = random(2) == 0;

            if worker {
                preference[k] = random(self.tasks[k].modes.len());
            } else {
                order.swap(i, j);
            }

            if let Some(span) = self.build(&order, &preference, self.horizon, &mut schedule) {
                if span <= target {
                    return Some((span, schedule));
                }

                let late = schedule
                    .iter()
                    .zip(&tail)
                    .map(|(&(s, _), &d)| (s + d).saturating_sub(target))
                    .sum::<usize>();

                let heat = 3. * (1. - 0.98 * (t % RESTART) as f64 / RESTART as f64);

                if late <= score
                    || (random(1_000_000) as f64)
                        < 1e6 * ((score as f64 - late as f64) / heat).exp()
                {
                    score = late;
                    continue;
                }
            }

            if worker {
                preference[k] = old;
            } else {
                order.swap(i, j);
            }
        }
        None
    }
}

pub(in crate::pdlp::milp) fn trial(
    p: &Problem,
    ids: &[usize],
    gates: &[Indicator],
    stop: impl Fn() -> bool,
    expired: impl Fn() -> bool,
    found: impl FnOnce(),
    solve: impl FnOnce(&Problem) -> Option<crate::Solution>,
) -> Option<(Incumbent, bool)> {
    if p.num_vars() > 100_000 || p.num_rows() > 100_000 || p.constraints().nnz() > 500_000 || stop()
    {
        return None;
    }

    let Some(project) = Project::read(p, gates, &stop) else {
        return multi::trial(p, ids, gates, &stop, &expired, found, solve);
    };
    let n = project.tasks.len();
    let mut random = generator();
    let mut order = (0..n).collect::<Vec<_>>();

    let mut preference = vec![0; n];

    let mut schedule = vec![(0, 0); n];
    let mut best = project.horizon + 1;
    let mut chosen = Vec::new();

    for t in 0..12000 {
        if t % 32 == 0 && stop() {
            break;
        }

        for k in (1..n).rev() {
            order.swap(k, random(k + 1));
        }

        for (v, task) in preference.iter_mut().zip(&project.tasks) {
            *v = random(task.modes.len());
        }
        if let Some(span) = project.build(&order, &preference, best - 1, &mut schedule) {
            chosen.clone_from(&schedule);
            best = span;
        }
    }

    if chosen.is_empty() {
        return None;
    }

    let check = |best: usize, chosen: Schedule| -> Option<(Incumbent, bool)> {
        let mut lo = p.var_bounds().lower().to_vec();
        let mut hi = p.var_bounds().upper().to_vec();
        let mut fix = |j, v| {
            lo[j] = v;
            hi[j] = v;
        };
        fix(project.finish, best as f64);

        for (task, (t, m)) in project.tasks.iter().zip(chosen) {
            fix(task.column, t as f64);

            for (i, &j) in task.selectors.iter().enumerate() {
                fix(j, f64::from(task.modes[m].bits & (1 << i) != 0));
            }
        }

        complete(p, gates, &mut lo, &mut hi, &stop)?;
        let point = verify(p, ids, gates, lo, 0.)?;
        let proven = best > 0
            && p.sense().sign() * point.objective == best as f64
            && load::excludes(
                p,
                ids,
                gates,
                &project,
                best - 1,
                load::Method::Total,
                &stop,
            ) == Some(true);
        Some((point, proven))
    };
    let first = check(best, chosen)?;

    found();

    let (point, proven) = if !first.1
        && best > 1
        && let Some((span, plan)) = project.earlier(best - 1, &stop)
        && let Some(improved) = check(span, plan)
        && p.sense().sign() * (improved.0.objective - first.0.objective) < 0.
    {
        best = span;
        improved
    } else {
        first
    };

    let exact = proven
        || (best > 0
            && p.sense().sign() * point.objective == best as f64
            && load::excludes(
                p,
                ids,
                gates,
                &project,
                best - 1,
                load::Method::Calendar,
                &expired,
            ) == Some(true));
    Some((point, exact))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn precedence_and_multi_unit_loads_share_the_calendar() {
        let mut project = Project {
            finish: 4,
            horizon: 10,
            capacity: vec![3],
            tasks: Vec::new(),
        };

        for (column, (duration, before, qty)) in [(4, 0, 2), (3, 0, 1), (2, 0, 2), (1, 4, 1)]
            .into_iter()
            .enumerate()
        {
            project.tasks.push(Task {
                column,
                duration,
                before,
                selectors: Vec::new(),
                modes: vec![Mode {
                    bits: 0,
                    demand: vec![(0, qty)],
                }],
            });
        }

        let mut out = [(0, 0); 4];
        let build = |cap, schedule: &mut [(usize, usize)]| {
            project.build(&[3, 0, 1, 2], &[0; 4], cap, schedule)
        };
        assert_eq!(build(7, &mut out), Some(7));
        assert_eq!(out, [(0, 0), (0, 0), (4, 0), (6, 0)]);
        assert_eq!(build(6, &mut out), None);
        assert!(project.earlier(7, &|| true).is_none());
        assert!(project.earlier(2, &|| false).is_none());
        let (span, plan) = project.earlier(6, &|| false).unwrap();
        assert_eq!(span, 6);
        assert_eq!(plan[2].0, 0);
        assert_eq!(plan[0].0, 2);
        assert!(plan[3].0 >= 2);
    }

    #[test]
    fn serial_starts_must_satisfy_the_original_deadline() {
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut gates = Vec::new();
        let mut ids = Vec::new();
        let inf = f64::INFINITY;

        for j in 0..4 {
            let z = 5 + 2 * j;
            let i = lo.len();
            entries.extend([
                (i, j, 1.),
                (i, 4, -1.),
                (i + 1, z, -1.),
                (i + 1, z + 1, -1.),
                (i + 2, j, 1.),
                (i + 3, j, 1.),
            ]);
            ids.extend([j, z, z + 1]);
            lo.extend([-inf, -1., -inf, -inf]);
            hi.extend([-1., -1., inf, inf]);
            gates.push(Indicator {
                row: i + 2,
                column: z + 1,
                value: false,
                lower: -inf,
                upper: 0.,
            });
            gates.push(Indicator {
                row: i + 3,
                column: z,
                value: false,
                lower: 1.,
                upper: inf,
            });
        }
        for j in 0..4 {
            entries.push((lo.len(), 5 + 2 * j, 1.));
        }
        lo.push(-inf);
        hi.push(1.);
        let mut costs = vec![0.; 13];
        costs[4] = 1.;
        let mut upper = vec![1.; 13];
        upper[..5].fill(4.);
        let mut p = Problem::minimize(
            costs,
            Csr::from_triplets(lo.len(), 13, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 13], upper.clone()).unwrap(),
        )
        .unwrap();
        let (point, _) = trial(&p, &ids, &gates, || false, || false, || {}, |_| None).unwrap();
        assert_eq!(point.objective, 4.);
        assert_eq!(point.violation, 0.);
        upper[4] = 3.;
        p.set_var_bounds(Bounds::new(vec![0.; 13], upper).unwrap())
            .unwrap();
        assert!(trial(&p, &ids, &gates, || false, || false, || {}, |_| None).is_none());
    }
}
