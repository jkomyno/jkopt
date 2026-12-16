//! Schedule projects with three execution modes per task. Resource
//! profiles are proposals only. Completion and the original rows
//! decide whether the resulting schedule is feasible.

mod certificate;
mod search;

use super::{Incumbent, Indicator, Problem, complete, verify};

#[derive(Clone, Copy)]
struct Profile {
    task: Option<usize>,
    values: [i32; 3],
}

struct Task {
    flags: [usize; 3],
    start: usize,
    before: u64,
    duration: [usize; 3],
}

#[derive(PartialEq)]
struct Limit {
    capacity: usize,
    load: Vec<[usize; 3]>,
}

struct Project {
    finish: usize,
    tasks: Vec<Task>,
    renewable: Vec<Limit>,
    budgets: Vec<Limit>,
}

type Profiles = Vec<Option<Profile>>;

fn profiles(
    p: &Problem,
    gates: &[Indicator],
    stop: &impl Fn() -> bool,
) -> Option<(Vec<Task>, Profiles)> {
    let n = p.num_vars();
    let mut switched = vec![false; n];

    for g in gates {
        switched[g.column] |= g.value;
    }

    let mut values = vec![None; n];
    let mut tasks = vec![];
    let rows = p.row_bounds();
    let mut equations = Vec::new();

    for i in 0..p.num_rows() {
        let b = rows.upper()[i];

        if b != rows.lower()[i] || b.abs() > 4096. || b.fract() != 0. {
            continue;
        }
        let (cols, v) = p.constraints().row(i);

        if cols.len() > 8 || v.iter().any(|a| a.abs() > 4096. || a.fract() != 0.) {
            continue;
        }

        if b == 1. && v == [1., 1., 1.] && cols.iter().all(|&j| switched[j as usize]) {
            if tasks.len() >= 63 {
                return None;
            }

            let mut flags = [0; 3];

            for (k, &j) in cols.iter().enumerate() {
                let j = j as usize;
                flags[k] = j;
                let mut weights = [0; 3];
                weights[k] = 1;
                values[j] = Some(Profile {
                    task: Some(tasks.len()),
                    values: weights,
                });
            }
            tasks.push(Task {
                flags,
                start: n,
                before: 0,
                duration: [0; 3],
            });
        } else {
            equations.push((cols, v, b as i32));
        }
    }

    if tasks.len() < 4 {
        return None;
    }

    // An equality with one unknown propagates all three values at once.
    // Stop at expressions involving choices from two different tasks.
    for _ in 0..10 {
        if stop() {
            return None;
        }

        let mut changed = false;

        'row: for &(cols, v, b) in &equations {
            let mut residual = Profile {
                task: None,
                values: [b; 3],
            };

            let mut missing = None;

            for (&j, &c) in cols.iter().zip(v) {
                let j = j as usize;

                if let Some(value) = values[j] {
                    if value.task.is_some()
                        && residual.task.is_some()
                        && value.task != residual.task
                    {
                        continue 'row;
                    }
                    residual.task = residual.task.or(value.task);

                    for (r, w) in residual.values.iter_mut().zip(value.values) {
                        *r -= c as i32 * w;
                    }
                } else if missing.is_none() && c.abs() == 1. {
                    missing = Some((j, c as i32));
                } else {
                    continue 'row;
                }
            }

            if let Some((j, sign)) = missing
                && residual.values.iter().all(|x| x.abs() <= 4096)
            {
                residual.values = residual.values.map(|x| x * sign);
                values[j] = Some(residual);
                changed = true;
            }
        }

        if !changed {
            break;
        }
    }

    Some((tasks, values))
}

// A product of two switches marks an operation running at another
// operation's start. The end comparison identifies the task even if
// all three modes consume the same amount of a resource.
fn active_load(
    p: &Problem,
    gates: &[Indicator],
    values: &[Option<Profile>],
) -> Vec<Option<Profile>> {
    let n = p.num_vars();
    let mut copy = vec![None; n];

    let mut joint = vec![None; n];

    let mut end = vec![None; n];

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);
        let b = p.row_bounds().upper()[i];

        if b == 1.
            && cols.len() == 3
            && let Some(k) = v.iter().position(|&a| a == -1.)
            && v[(k + 1) % 3] == 1.
            && v[(k + 2) % 3] == 1.
        {
            joint[cols[k] as usize] =
                Some([cols[(k + 1) % 3] as usize, cols[(k + 2) % 3] as usize]);
        }
        if b != 0. || p.row_bounds().lower()[i] != 0. {
            continue;
        }

        if cols.len() == 2 && v[0].abs() == 1. && v[1] == -v[0] {
            copy[cols[0] as usize] = Some(cols[1] as usize);
            copy[cols[1] as usize] = Some(cols[0] as usize);
        }

        if cols.len() == 4 {
            for (&j, &c) in cols.iter().zip(v) {
                if c == 1.
                    && let Some(Profile { task: Some(t), .. }) = values[j as usize]
                {
                    for (&x, &a) in cols.iter().zip(v) {
                        if a == -1. {
                            end[x as usize] = Some(t);
                        }
                    }
                }
            }
        }
    }

    let mut active = vec![None; n];

    for g in gates {
        let (cols, v) = p.constraints().row(g.row);

        if !g.value && g.upper == 0. && v == [1.] {
            active[g.column] = end[cols[0] as usize];
        }
    }

    let mut load = vec![None; n];

    for g in gates {
        let (cols, v) = p.constraints().row(g.row);

        if g.value
            && g.lower == 0.
            && g.upper == 0.
            && cols.len() == 2
            && v[0].abs() == 1.
            && v[1] == -v[0]
            && let Some([a, b]) = joint[g.column]
            && let Some(task) = active[a].or(active[b])
        {
            for k in 0..2 {
                if let Some(j) = copy[cols[k] as usize]
                    && let Some(value) = values[cols[1 - k] as usize]
                    && value.task.is_none_or(|t| t == task)
                {
                    load[j] = Some(Profile {
                        task: Some(task),
                        ..value
                    });
                }
            }
        }
    }

    load
}

impl Project {
    fn read(p: &Problem, gates: &[Indicator], stop: &impl Fn() -> bool) -> Option<Self> {
        let c = p.objective();
        let finish = c.iter().position(|&x| x != 0.)?;

        if c[finish] * p.sense().sign() != 1. || c[finish + 1..].iter().any(|&v| v != 0.) || stop()
        {
            return None;
        }
        let (mut tasks, values) = profiles(p, gates, stop)?;
        let load = active_load(p, gates, &values);
        let mut arcs = vec![];

        let mut index = vec![None; p.num_vars()];
        let mut budgets = Vec::new();
        let mut renewable = Vec::new();

        'rows: for i in 0..p.num_rows() {
            if i % 512 == 0 && stop() {
                return None;
            }
            let (cols, v) = p.constraints().row(i);
            let b = p.row_bounds().upper()[i];

            if b == 0.
                && p.row_bounds().lower()[i] < b
                && cols.len() == 3
                && v.iter().all(|c| c.abs() == 1.)
                && v.iter().filter(|&&c| c < 0.).count() == 1
            {
                let k = v.iter().position(|&a| a < 0.)?;

                for (j, h) in [((k + 1) % 3, (k + 2) % 3), ((k + 2) % 3, (k + 1) % 3)] {
                    if let Some(Profile {
                        task: Some(t),
                        values: d,
                    }) = values[cols[j] as usize]
                        && d.iter().all(|x| (1..=64).contains(x))
                    {
                        tasks[t].duration = d.map(|x| x as usize);
                        tasks[t].start = cols[h] as usize;
                        index[cols[h] as usize] = Some(t);
                        arcs.push((t, cols[k] as usize));
                    }
                }
            }

            if !(4..=tasks.len()).contains(&cols.len())
                || !(1. ..=4096.).contains(&b)
                || v.iter().any(|&c| c != 1.)
            {
                continue;
            }

            let mut limit = Limit {
                capacity: b as usize,
                load: vec![[0; 3]; tasks.len()],
            };

            let mut conditional = false;
            let mut seen = 0_u64;

            for &j in cols {
                let j = j as usize;
                conditional |= values[j].is_none();
                let Some(Profile {
                    task: Some(t),
                    values: w,
                }) = values[j].or(load[j])
                else {
                    continue 'rows;
                };

                if seen & (1 << t) != 0 || w.iter().any(|&a| a < 0 || a as usize > limit.capacity) {
                    continue 'rows;
                }
                seen |= 1 << t;
                limit.load[t] = w.map(|a| a as usize);
            }
            if conditional && cols.len() == tasks.len() {
                if !renewable.contains(&limit) {
                    renewable.push(limit);
                }
            } else if !conditional && !budgets.contains(&limit) {
                budgets.push(limit);
            }
            if renewable.len() > 2 || budgets.len() > 2 {
                return None;
            }
        }

        for (i, j) in arcs {
            if j != finish {
                tasks[index[j]?].before |= 1 << i;
            }
        }

        if tasks.iter().any(|t| t.start == p.num_vars()) || renewable.is_empty() {
            return None;
        }

        Some(Self {
            finish,
            tasks,
            renewable,
            budgets,
        })
    }

    fn schedule(
        &self,
        order: &[usize],
        modes: &[usize],
        end: &mut [usize],
    ) -> Option<(usize, usize)> {
        let mut used = [[0usize; 2]; 256];
        let mut total = [0usize; 2];
        let mut done = 0_u64;
        let mut span = 0;
        let a = self.renewable.first()?;
        let b = self.renewable.get(1).unwrap_or(a);

        for _ in order {
            let i = *order
                .iter()
                .find(|&&q| done & (1 << q) == 0 && self.tasks[q].before & !done == 0)?;

            let k = modes[i];
            let d = self.tasks[i].duration[k];
            let (x, y) = (a.load[i][k], b.load[i][k]);
            let mut mask = self.tasks[i].before;
            let mut start = 0;

            while mask != 0 {
                start = start.max(end[mask.trailing_zeros() as usize]);
                mask &= mask - 1;
            }

            loop {
                if start + d > used.len() {
                    return None;
                }

                let Some(h) = (start..start + d)
                    .rev()
                    .find(|&h| used[h][0] + x > a.capacity || used[h][1] + y > b.capacity)
                else {
                    break;
                };
                start = h + 1;
            }

            for u in &mut used[start..start + d] {
                u[0] += x;
                u[1] += y;
            }

            for (v, limit) in total.iter_mut().zip(&self.budgets) {
                *v += limit.load[i][k];
            }

            done |= 1 << i;
            end[i] = start + d;
            span = span.max(end[i]);
        }

        let excess = total
            .iter()
            .zip(&self.budgets)
            .map(|(&v, l)| v.saturating_sub(l.capacity))
            .sum();

        Some((span, excess))
    }

    fn search(&self, stop: &impl Fn() -> bool) -> Option<(usize, Vec<usize>, Vec<usize>)> {
        let n = self.tasks.len();
        let mut random = super::generator();
        let mut order = (0..n).collect::<Vec<_>>();

        let mut modes = vec![0; n];

        let mut end = vec![0; n];
        let mut best = usize::MAX;
        let mut plan = None;
        let mut score = f64::INFINITY;
        const RESTART: usize = 50_000;
        for t in 0..2 * RESTART {
            if t % 64 == 0 && stop() {
                break;
            }
            let phase = t % RESTART;

            if phase == 0 {
                score = f64::INFINITY;

                for i in (1..n).rev() {
                    order.swap(i, random(i + 1));
                }

                modes.fill(0);
            }

            let i = random(n);
            let j = random(n);
            let k = random(n);
            let old = modes[k];
            let change = random(2) == 0;

            if change {
                modes[k] = (old + 1 + random(2)) % 3;
            } else {
                order.swap(i, j);
            }
            if let Some((span, excess)) = self.schedule(&order, &modes, &mut end) {
                if excess == 0 && span < best {
                    best = span;
                    plan = Some((span, modes.clone(), end.clone()));
                }
                // Penalize budget overruns and use earlier completion times to break ties.
                let loss =
                    span as f64 + excess as f64 * 0.5 + end.iter().sum::<usize>() as f64 * 0.003;

                let temp = 0.5 * (1. - 0.98 * phase as f64 / RESTART as f64);

                if loss <= score || (random(1_000_000) as f64) < 1e6 * ((score - loss) / temp).exp()
                {
                    score = loss;
                    continue;
                }
            }

            if change {
                modes[k] = old;
            } else {
                order.swap(i, j);
            }
        }
        plan
    }
}

// A fixed value encoded as a weighted sum of binary choices often
// leaves several smaller coefficients unfixed after propagation.
// Pick the matching coefficient and let verification check the choice.
fn decode(p: &Problem, lo: &mut [f64], hi: &[f64]) {
    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);
        let b = p.row_bounds().upper()[i];

        if b != p.row_bounds().lower()[i] || !b.is_finite() || !(3..=32).contains(&cols.len()) {
            continue;
        }

        let residual = b - cols
            .iter()
            .zip(v)
            .map(|(&j, &a)| a * lo[j as usize])
            .sum::<f64>();

        if residual == 0. || v.iter().all(|&x| x == v[0]) {
            continue;
        }

        if let Some((&j, _)) = cols
            .iter()
            .zip(v)
            .find(|&(&j, &a)| a == residual && lo[j as usize] == 0. && hi[j as usize] == 1.)
        {
            lo[j as usize] = 1.;
        }
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    gates: &[Indicator],
    stop: &impl Fn() -> bool,
    expired: &impl Fn() -> bool,
    found: impl FnOnce(),
    solve: impl FnOnce(&Problem) -> Option<crate::Solution>,
) -> Option<(Incumbent, bool)> {
    let project = Project::read(p, gates, stop)?;
    let (span, modes, end) = project.search(stop)?;
    let mut lo = p.var_bounds().lower().to_vec();
    let mut hi = p.var_bounds().upper().to_vec();
    let mut fix = |j, v| {
        lo[j] = v;
        hi[j] = v;
    };
    fix(project.finish, span as f64);

    for (i, t) in project.tasks.iter().enumerate() {
        let m = modes[i];
        fix(t.start, (end[i] - t.duration[m]) as f64);

        for (k, &j) in t.flags.iter().enumerate() {
            fix(j, f64::from(k == m));
        }
    }

    complete(p, gates, &mut lo, &mut hi, stop)?;
    decode(p, &mut lo, &hi);
    let point = verify(p, ids, gates, lo, 0.)?;

    found();

    let proven = span > 0
        && point.objective * p.sense().sign() == span as f64
        && certificate::check(p, ids, gates, &project, expired).is_some()
        && search::excludes(&project, span - 1, expired, solve) == Some(true);
    Some((point, proven))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn changing_modes_trades_capacity_for_total_budget() {
        let mut project = Project {
            finish: 2,
            tasks: (0..2)
                .map(|start| Task {
                    start,
                    flags: [0; 3],
                    before: 0,
                    duration: [2, 3, 4],
                })
                .collect(),
            renewable: vec![Limit {
                capacity: 3,
                load: vec![[2, 1, 1]; 2],
            }],
            budgets: vec![Limit {
                capacity: 5,
                load: vec![[1, 4, 2]; 2],
            }],
        };

        let mut end = [0; 2];
        assert_eq!(project.schedule(&[0, 1], &[0, 0], &mut end), Some((4, 0)));
        assert_eq!(project.schedule(&[0, 1], &[1, 1], &mut end), Some((3, 3)));
        assert_eq!(project.schedule(&[0, 1], &[0, 1], &mut end), Some((3, 0)));
        assert_eq!(end, [2, 3]);
        assert!(project.search(&|| true).is_none());
        project.tasks[1].before = 1;
        assert_eq!(project.schedule(&[1, 0], &[0, 1], &mut end), Some((5, 0)));
        project.tasks[0].before = 2;
        assert!(project.schedule(&[1, 0], &[0, 1], &mut end).is_none());
    }

    #[test]
    fn recover_weighted_choices_left_ambiguous_by_interval_propagation() {
        let p = Problem::minimize(
            vec![0.; 4],
            Csr::from_triplets(
                2,
                4,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 0, 1.),
                    (1, 1, 2.),
                    (1, 2, 3.),
                    (1, 3, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![1., 0.], vec![1., 0.]).unwrap(),
            Bounds::new(vec![0., 0., 0., 3.], vec![1., 1., 1., 3.]).unwrap(),
        )
        .unwrap();
        let mut lo = p.var_bounds().lower().to_vec();
        let mut hi = p.var_bounds().upper().to_vec();
        complete(&p, &[], &mut lo, &mut hi, || false).unwrap();
        assert!(verify(&p, &[0, 1, 2], &[], lo.clone(), 0.).is_none());
        decode(&p, &mut lo, &hi);
        assert_eq!(lo, [0., 0., 1., 3.]);
        assert!(verify(&p, &[0, 1, 2], &[], lo, 0.).is_some());
    }
}
