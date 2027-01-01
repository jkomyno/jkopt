//! Recover the variables from incidence. A pair of jobs needs at least
//! one of six directed separations. Its two time arcs identify the jobs.
//! Intersect these job pairs to determine who owns each spatial column.
//! Connected components of spatial comparisons give the two axes.

use super::{
    Floor, Job, MAX_COLUMNS, N, Plan, Problem,
    geometry::{
        Literal, Separation, Spatial, agree, choice, comparison, difference, integer, select,
    },
};
use crate::Sense;
use std::cmp::Reverse;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Role {
    Unknown,
    Binary,
    Switch,
    Start(u8),
    Finish(u8),
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct Position {
    column: u16,
    reversed: bool,
    width: u8,
}

struct Work {
    start: usize,
    finish: usize,
    release: i32,
    span: i32,
    gap: Option<i32>,
    coordinates: [Option<Position>; 2],
}

pub(super) struct Model {
    pub(super) floor: Floor,
    pub(super) base: i64,
    jobs: Vec<Work>,
    edges: Vec<Option<Separation>>,
    choices: Vec<[Literal; 6]>,
}

impl Model {
    pub(super) fn parse(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();

        if !(30..=MAX_COLUMNS).contains(&n)
            || p.num_rows() > 8192
            || ids.len() < 18
            || p.sense() != Sense::Minimize
        {
            return None;
        }

        let count = p.objective().iter().filter(|&&w| w != 0.).count();
        let pairs = count * count.saturating_sub(1) / 2;

        if !(3..=N).contains(&count)
            || n != 4 * count + 6 * pairs
            || p.num_rows() < count + 7 * pairs
        {
            return None;
        }
        let b = p.var_bounds();

        let mut role = vec![Role::Unknown; n];

        for &j in ids {
            if b.lower()[j] == 0. && b.upper()[j] == 1. {
                role[j] = Role::Binary;
            }
        }

        // Every switch has one difference row and each job one
        // duration row. The remainder includes repeated choices.
        let mut choices = Vec::with_capacity(p.num_rows() - count - 6 * pairs);
        let mut jobs = Vec::with_capacity(count);
        let mut base = i64::from(integer(p.offset())?);

        for i in 0..p.num_rows() {
            let (cols, _) = p.constraints().row(i);

            match cols.len() {
                2 => {
                    let e = difference(p, i, None)?;
                    let (u, v) = e.endpoints();
                    let weight = integer(p.objective()[v])?;

                    if p.objective()[u] != 0.
                        || weight <= 0
                        || !matches!(role[u], Role::Unknown | Role::Binary)
                        || !matches!(role[v], Role::Unknown | Role::Binary)
                        || jobs.len() >= count
                    {
                        return None;
                    }
                    let low = integer(b.lower()[u])?;
                    base += i64::from(low + e.distance) * i64::from(weight);
                    role[u] = Role::Start(jobs.len() as u8);
                    role[v] = Role::Finish(jobs.len() as u8);
                    jobs.push(Work {
                        start: u,
                        finish: v,
                        release: low,
                        span: e.distance,
                        gap: None,
                        coordinates: [None; 2],
                    });
                }
                3 => {}
                6 => {
                    let group = choice::<6>(p, i)?;

                    for z in group {
                        let kind = &mut role[z.column()];

                        if !matches!(kind, Role::Binary | Role::Switch) {
                            return None;
                        }

                        *kind = Role::Switch;
                    }
                    choices.push(group);
                }
                _ => return None,
            }
        }

        if jobs.len() != count || role.iter().filter(|&&s| s == Role::Switch).count() != 6 * pairs {
            return None;
        }

        let mut edges = vec![None; n];

        for i in 0..p.num_rows() {
            let (cols, _) = p.constraints().row(i);

            if cols.len() == 3 {
                let mut selected = cols
                    .iter()
                    .map(|&j| j as usize)
                    .filter(|&j| role[j] == Role::Switch);
                let z = selected.next()?;

                if selected.next().is_some() || edges[z].is_some() {
                    return None;
                }
                edges[z] = Some(comparison(p, i, Some(z))?);
            }
        }

        let mut space = Spatial::new(n)?;
        let mut seen = [0u32; N];

        for group in &choices {
            let mut pair = None;
            let mut directions = 0u32;

            for &z in group {
                let e = z.edge(&edges)?;
                let (from, to) = e.endpoints();

                if let Role::Finish(i) = role[from] {
                    let Role::Start(j) = role[to] else {
                        return None;
                    };

                    if i == j || !e.is_difference() {
                        return None;
                    }
                    // Subtract each start's own lower bound. After this
                    // change the separation can depend only on the source.
                    let gap =
                        e.distance + jobs[usize::from(i)].release - jobs[usize::from(j)].release;
                    agree(&mut jobs[usize::from(i)].gap, gap)?;
                    agree(&mut pair, (1u32 << i) | (1 << j))?;
                    directions |= 1 << i;
                }
            }
            let pair = pair?;

            if directions != pair {
                return None;
            }
            let i = pair.trailing_zeros() as usize;
            seen[i] |= pair & !(1 << i);

            for &z in group {
                let e = z.edge(&edges)?;
                let (from, to) = e.endpoints();

                if !matches!(role[from], Role::Finish(_)) {
                    if ![from, to]
                        .iter()
                        .all(|&j| matches!(role[j], Role::Unknown | Role::Binary))
                    {
                        return None;
                    }

                    space.record(p, e, pair)?;
                }
            }
        }

        if seen.iter().map(|v| v.count_ones() as usize).sum::<usize>() != pairs {
            return None;
        }

        let mut size = space.assign(|i, k, j| {
            agree(
                &mut jobs[i].coordinates[k],
                Position {
                    column: j as u16,
                    reversed: space.reversed(j),
                    width: space.width(p, j)?,
                },
            )
        })?;

        // Check every spatial option against the inferred owners. Even
        // repeated groups and opposite signs must imply non-overlap.
        for e in edges.iter().flatten() {
            let (from, to) = e.endpoints();

            if matches!(role[from], Role::Finish(_)) {
                continue;
            }
            if space.owners(from) == space.owners(to) {
                return None;
            }
        }

        let mut total = [0u32; 2];

        for job in &jobs {
            for (k, v) in total.iter_mut().enumerate() {
                *v += u32::from(job.coordinates[k]?.width);
            }
        }
        if total[0] * u32::from(size[1]) < total[1] * u32::from(size[0]) {
            size.swap(0, 1);

            for job in &mut jobs {
                job.coordinates.swap(0, 1);
            }
        }

        let mut records = Vec::with_capacity(count);

        for job in jobs {
            let duration = u16::try_from(job.span + job.gap?).ok()?;

            if !(1..=2048).contains(&duration) {
                return None;
            }
            let item = Job {
                size: [job.coordinates[0]?.width, job.coordinates[1]?.width],
                duration,
                weight: p.objective()[job.finish] as i64,
            };
            records.push((item, job));
        }

        records.sort_unstable_by_key(|(j, _)| Reverse((j.area(), j.size, j.duration, j.weight)));
        let (items, jobs) = records.into_iter().unzip();
        let floor = Floor { size, jobs: items };
        Some(Self {
            floor,
            base,
            jobs,
            edges,
            choices,
        })
    }

    pub(super) fn expand(&self, p: &Problem, plan: &Plan, pos: [[u8; N]; 2]) -> Option<Vec<f64>> {
        let mut x = vec![0.; self.edges.len()];

        for (i, job) in self.jobs.iter().enumerate() {
            x[job.start] = f64::from(job.release) + f64::from(plan.starts[i]);
            x[job.finish] = x[job.start] + f64::from(job.span);

            for (k, axis) in pos.iter().enumerate() {
                let position = job.coordinates[k]?;
                let j = position.column as usize;
                let offset = f64::from(axis[i]);
                x[j] = if position.reversed {
                    p.var_bounds().upper()[j] - offset
                } else {
                    p.var_bounds().lower()[j] + offset
                };
            }
        }
        select(&mut x, &self.choices, &self.edges)?;
        Some(x)
    }
}
