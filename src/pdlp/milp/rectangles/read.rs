//! Recover the variables from incidence. A pair of jobs needs at least
//! one of six directed separations. Its two time arcs identify the jobs.
//! Intersect these job pairs to determine who owns each spatial column.
//! Connected components of spatial comparisons give the two axes.

use super::{Floor, Job, N, Plan, Problem};
use crate::Sense;
use std::cmp::Reverse;

#[derive(Clone, Copy)]
struct Separation {
    from: usize,
    to: usize,
    distance: i32,
}

struct Work {
    start: usize,
    finish: usize,
    span: i32,
    gap: Option<i32>,
    coordinates: [Option<usize>; 2],
}

pub(super) struct Model {
    pub(super) floor: Floor,
    pub(super) base: i64,
    jobs: Vec<Work>,
    origin: [i32; 2],
    release: i32,
    edges: Vec<Option<Separation>>,
    choices: Vec<[u32; 6]>,
}

fn integer(v: f64) -> Option<i32> {
    (v.fract() == 0. && v.abs() <= 1_000_000.).then_some(v as i32)
}

fn agree<T: Eq + Copy>(slot: &mut Option<T>, value: T) -> Option<()> {
    (*slot.get_or_insert(value) == value).then_some(())
}

// Normalize the side of a row that gives "to - from >= minimum".
// A third column, if present, must increase the minimum when set.
fn difference(p: &Problem, row: usize, switch: Option<usize>) -> Option<Separation> {
    let (cols, values) = p.constraints().row(row);
    let bounds = p.row_bounds();
    let (sign, rhs) = if bounds.lower()[row].is_finite() {
        (1., bounds.lower()[row])
    } else {
        (-1., -bounds.upper()[row])
    };
    let mut distance = integer(rhs)?;
    let (mut from, mut to) = (None, None);
    for (&j, &a) in cols.iter().zip(values) {
        let j = j as usize;
        let v = sign * a;
        if Some(j) == switch {
            if v >= 0. {
                return None;
            }
            distance -= integer(v)?;
        } else if v == 1. {
            to = Some(j);
        } else if v == -1. {
            from = Some(j);
        } else {
            return None;
        }
    }
    Some(Separation {
        from: from?,
        to: to?,
        distance,
    })
}

fn choice(p: &Problem, i: usize) -> Option<[u32; 6]> {
    let (cols, a) = p.constraints().row(i);
    let b = p.row_bounds();
    if (b.lower()[i] == 1. && a.iter().all(|&x| x == 1.))
        || (b.upper()[i] == -1. && a.iter().all(|&x| x == -1.))
    {
        cols.try_into().ok()
    } else {
        None
    }
}

struct Spatial {
    owners: Vec<u32>,
    components: Vec<usize>,
    widths: Vec<Option<u8>>,
}

impl Spatial {
    fn record(&mut self, e: Separation, pair: u32) -> Option<()> {
        let (i, j) = (e.from, e.to);
        self.owners[i] &= pair;
        self.owners[j] &= pair;
        let width = u8::try_from(e.distance).ok().filter(|&v| v > 0)?;
        agree(&mut self.widths[i], width)?;
        let (a, b) = (self.components[i], self.components[j]);
        if a != b {
            for c in &mut self.components {
                if *c == b {
                    *c = a;
                }
            }
        }
        Some(())
    }

    fn assign(&self, p: &Problem, jobs: &mut [Work]) -> Option<([u8; 2], [i32; 2])> {
        let mut axes = [None; 2];
        let mut sizes = [None; 2];
        let mut origin = [None; 2];
        let b = p.var_bounds();
        for (j, &owner) in self.owners.iter().enumerate() {
            if owner == u32::MAX {
                continue;
            }
            if !owner.is_power_of_two() {
                return None;
            }
            let job = &mut jobs[owner.trailing_zeros() as usize];
            let side = axes
                .iter()
                .position(|v| v.is_none_or(|x| x == self.components[j]))?;
            axes[side] = Some(self.components[j]);
            agree(&mut job.coordinates[side], j)?;
            let low = integer(b.lower()[j])?;
            let high = integer(b.upper()[j])?;
            agree(&mut origin[side], low)?;
            let width = i32::from(self.widths[j]?);
            agree(&mut sizes[side], u8::try_from(high - low + width).ok()?)?;
        }
        Some(([sizes[0]?, sizes[1]?], [origin[0]?, origin[1]?]))
    }
}

impl Model {
    pub(super) fn parse(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();
        if !(30..=4 * N + 3 * N * (N - 1)).contains(&n)
            || p.num_rows() > 8192
            || ids.len() < 18
            || p.sense() != Sense::Minimize
            || p.offset() != 0.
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
        let mut binary = vec![false; n];
        for &j in ids {
            binary[j] = b.lower()[j] == 0. && b.upper()[j] == 1.;
        }
        let mut choices = Vec::with_capacity(pairs);
        let mut switches = vec![false; n];
        let mut jobs = Vec::with_capacity(count);
        let mut finish = vec![None; n];
        let mut start = vec![None; n];
        let mut release = None;
        let mut base = 0;
        for i in 0..p.num_rows() {
            let (cols, _) = p.constraints().row(i);
            match cols.len() {
                2 => {
                    let e = difference(p, i, None)?;
                    let (u, v) = (e.from, e.to);
                    let weight = integer(p.objective()[v])?;
                    if p.objective()[u] != 0.
                        || weight <= 0
                        || e.distance < 0
                        || start[u].is_some()
                        || finish[v].is_some()
                        || jobs.len() >= count
                    {
                        return None;
                    }
                    let low = integer(b.lower()[u])?;
                    agree(&mut release, low)?;
                    base += i64::from(low + e.distance) * i64::from(weight);
                    start[u] = Some(jobs.len());
                    finish[v] = Some(jobs.len());
                    jobs.push(Work {
                        start: u,
                        finish: v,
                        span: e.distance,
                        gap: None,
                        coordinates: [None; 2],
                    });
                }
                3 => {}
                6 => {
                    let group = choice(p, i)?;
                    for z in group {
                        if !binary[z as usize] {
                            return None;
                        }
                        switches[z as usize] = true;
                    }
                    choices.push(group);
                }
                _ => return None,
            }
        }
        if jobs.len() != count || switches.iter().filter(|&&s| s).count() != 6 * pairs {
            return None;
        }
        let mut edges = vec![None; n];
        for i in 0..p.num_rows() {
            let (cols, _) = p.constraints().row(i);
            if cols.len() == 3 {
                let mut selected = cols.iter().map(|&j| j as usize).filter(|&j| switches[j]);
                let z = selected.next()?;
                if selected.next().is_some() || edges[z].is_some() {
                    return None;
                }
                edges[z] = Some(difference(p, i, Some(z))?);
            }
        }

        let mut space = Spatial {
            owners: vec![u32::MAX; n],
            components: (0..n).collect(),
            widths: vec![None; n],
        };
        let mut seen = [0u32; N];
        for group in &choices {
            let mut pair = None;
            let mut directions = 0u32;
            for &z in group {
                let e = edges[z as usize]?;
                if let Some(i) = finish[e.from] {
                    let j = start[e.to]?;
                    if i == j || e.distance < 0 {
                        return None;
                    }
                    agree(&mut jobs[i].gap, e.distance)?;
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
                let e = edges[z as usize]?;
                if finish[e.from].is_none() {
                    space.record(e, pair)?;
                }
            }
        }
        if seen.iter().map(|v| v.count_ones() as usize).sum::<usize>() != pairs {
            return None;
        }
        let (mut size, mut origin) = space.assign(p, &mut jobs)?;
        // Check every spatial option against the inferred owners. Even
        // repeated groups and opposite signs must imply non-overlap.
        for e in edges.iter().flatten() {
            if finish[e.from].is_some() {
                continue;
            }
            if space.owners[e.from] == space.owners[e.to] {
                return None;
            }
        }
        let mut total = [0u32; 2];
        for job in &jobs {
            for (k, v) in total.iter_mut().enumerate() {
                *v += u32::from(space.widths[job.coordinates[k]?]?);
            }
        }
        if total[0] * u32::from(size[1]) < total[1] * u32::from(size[0]) {
            size.swap(0, 1);
            origin.swap(0, 1);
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
                size: [
                    space.widths[job.coordinates[0]?]?,
                    space.widths[job.coordinates[1]?]?,
                ],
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
            origin,
            release: release?,
            edges,
            choices,
        })
    }

    pub(super) fn expand(&self, plan: &Plan, pos: [[u8; N]; 2]) -> Option<Vec<f64>> {
        let mut x = vec![0.; self.edges.len()];
        for (i, job) in self.jobs.iter().enumerate() {
            x[job.start] = f64::from(self.release) + f64::from(plan.starts[i]);
            x[job.finish] = x[job.start] + f64::from(job.span);
            for (k, axis) in pos.iter().enumerate() {
                x[job.coordinates[k]?] = f64::from(self.origin[k]) + f64::from(axis[i]);
            }
        }
        for group in &self.choices {
            let z = group.iter().map(|&j| j as usize).find(|&j| {
                self.edges[j].is_some_and(|e| x[e.to] - x[e.from] >= f64::from(e.distance))
            })?;
            x[z] = 1.;
        }
        Some(x)
    }
}
