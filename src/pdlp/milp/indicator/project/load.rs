//! Sum eligible capacity rows under a proposed deadline. Each term
//! is charged to at most one task. Minimize its task's total charge
//! over all remaining start times and staffing requirements.

mod calendar;
mod events;

use super::{Indicator, Problem, Project};

#[derive(Clone, Copy)]
struct Event {
    task: usize,
    starts: u128,
    selector: Option<usize>,
}

fn windows(
    p: &Problem,
    project: &Project,
    index: &[Option<usize>],
    deadline: usize,
) -> Option<Vec<u128>> {
    let mut hi = Vec::new();

    for task in &project.tasks {
        let j = task.column;

        if p.var_bounds().lower()[j] < 0. || p.var_bounds().upper()[j] > 127. {
            return None;
        }
        hi.push(p.var_bounds().upper()[j].floor() as usize);
    }

    let mut arcs = Vec::new();

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);
        let u = p.row_bounds().upper()[i];

        if cols.len() != 2
            || v[0].abs() != 1.
            || v[0] != -v[1]
            || !(-127. ..=-1.).contains(&u)
            || u.fract() != 0.
        {
            continue;
        }
        let k = usize::from(v[0] < 0.);
        let Some(a) = index[cols[k] as usize] else {
            continue;
        };

        let j = cols[1 - k] as usize;
        let d = (-u) as usize;

        if j == project.finish {
            hi[a] = hi[a].min(deadline.checked_sub(d)?);
        } else if let Some(b) = index[j] {
            arcs.push((a, b, d));
        }
    }
    for _ in 0..hi.len() {
        for &(a, b, d) in &arcs {
            hi[a] = hi[a].min(hi[b].checked_sub(d)?);
        }
    }

    Some(hi.into_iter().map(|end| u128::MAX >> (127 - end)).collect())
}

fn events(
    p: &Problem,
    gates: &[Indicator],
    index: &[Option<usize>],
    windows: &[u128],
    selectors: &[bool],
) -> Vec<Option<Event>> {
    let n = p.num_vars();
    let mut positive = vec![None; n];

    for (j, &t) in index.iter().enumerate() {
        if let Some(task) = t {
            positive[j] = Some((task, windows[task] & !1));
        }
    }

    let mut products = Vec::new();

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);
        let b = p.row_bounds().upper()[i];

        if cols.len() == 2 && b == p.row_bounds().lower()[i] && b.fract() == 0. && b.abs() <= 128. {
            for k in 0..2 {
                if let Some(task) = index[cols[k] as usize]
                    && v[k].abs() == 1.
                    && v[1 - k] == -1.
                {
                    // a * start - aux = b, so aux > 0 precisely
                    // where a * start > b.
                    let mut mask = 0;

                    for t in 0..128 {
                        if v[k] * t as f64 > b {
                            mask |= 1_u128 << t;
                        }
                    }
                    positive[cols[1 - k] as usize] = Some((task, mask & windows[task]));
                }
            }
        }

        if cols.len() == 3
            && b == 1.
            && let Some(k) = v.iter().position(|&x| x == -1.)
            && v[(k + 1) % 3] == 1.
            && v[(k + 2) % 3] == 1.
        {
            products.push((
                cols[k] as usize,
                cols[(k + 1) % 3] as usize,
                cols[(k + 2) % 3] as usize,
            ));
        }
    }

    let mut result = vec![None; n];

    // Each indicator switch is binary. When its zero state
    // requires a positive auxiliary to vanish, it must be one.
    for g in gates {
        let (cols, v) = p.constraints().row(g.row);

        if !g.value
            && g.upper == 0.
            && v == [1.]
            && let Some((task, starts)) = positive[cols[0] as usize]
        {
            result[g.column] = Some(Event {
                task,
                starts,
                selector: None,
            });
        }
    }
    // z >= x + y - 1 transfers the joint event, or the demand
    // of one staffing variable while the other term is active.
    for _ in 0..2 {
        for &(z, x, y) in &products {
            for (x, y) in [(x, y), (y, x)] {
                let Some(a) = result[x] else {
                    continue;
                };

                if let Some(b) = result[y]
                    && b.task == a.task
                    && b.selector.is_none()
                {
                    result[z] = Some(Event {
                        starts: a.starts & b.starts,
                        ..a
                    });
                } else if selectors[y] && a.selector.is_none() {
                    result[z] = Some(Event {
                        selector: Some(y),
                        ..a
                    });
                }
            }
        }
    }
    result
}

pub(super) enum Method {
    Total,
    Calendar,
}

pub(super) fn excludes(
    p: &Problem,
    ids: &[usize],
    gates: &[Indicator],
    project: &Project,
    deadline: usize,
    method: Method,
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    if deadline > 127 || p.offset() != 0. || stop() {
        return None;
    }
    let n = p.num_vars();
    let mut index = vec![None; n];

    let mut integer = vec![false; n];

    for &j in ids {
        integer[j] = true;
    }
    if !integer[project.finish] {
        return None;
    }

    let mut selectors = vec![false; n];

    for (i, task) in project.tasks.iter().enumerate() {
        if !integer[task.column] {
            return None;
        }
        index[task.column] = Some(i);

        for &s in &task.selectors {
            if !integer[s] || p.var_bounds().lower()[s] < 0. || p.var_bounds().upper()[s] > 1. {
                return None;
            }
            selectors[s] = true;
        }
    }
    let windows = windows(p, project, &index, deadline)?;
    let event = events(p, gates, &index, &windows, &selectors);

    let mut requirements = vec![Vec::new(); project.tasks.len()];
    let mut capacity = 0_i64;

    let mut load = vec![vec![[0_i64; 9]; 128]; project.tasks.len()];
    let mut work = 8_000_000usize;

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, v) = p.constraints().row(i);
        let u = p.row_bounds().upper()[i];

        if (2..=8).contains(&cols.len())
            && u < 0.
            && -u <= cols.len() as f64
            && v.iter().all(|&x| x == -1.)
            && cols.iter().all(|&j| selectors[j as usize])
        {
            for (t, task) in project.tasks.iter().enumerate() {
                if let Some(mask) = cols.iter().try_fold(0usize, |m, &j| {
                    task.selectors
                        .iter()
                        .position(|&s| s == j as usize)
                        .map(|k| m | (1 << k))
                }) {
                    requirements[t].push((mask, (-u).ceil() as usize));
                }
            }
        }

        if cols.len() < 4
            || !(1. ..=128.).contains(&u)
            || u.fract() != 0.
            || v.iter()
                .any(|&x| !(1. ..=128.).contains(&x) || x.fract() != 0.)
            || cols
                .iter()
                .any(|&j| p.var_bounds().lower()[j as usize] < 0.)
            || !cols
                .iter()
                .any(|&j| event[j as usize].is_some_and(|e| e.selector.is_some()))
        {
            continue;
        }

        let mut charged = false;

        for (&j, &c) in cols.iter().zip(v) {
            let Some(e) = event[j as usize] else {
                continue;
            };
            let slot = if let Some(s) = e.selector {
                let Some(k) = project.tasks[e.task].selectors.iter().position(|&j| s == j) else {
                    continue;
                };
                k + 1
            } else {
                0
            };

            let mut times = e.starts;
            work = work.checked_sub(times.count_ones() as usize)?;

            while times != 0 {
                let t = times.trailing_zeros() as usize;
                load[e.task][t][slot] += c as i64;
                times &= times - 1;
                charged = true;
            }
        }

        if charged {
            capacity += u as i64;
        }
    }

    let mut required = 0;

    for (i, &window) in windows.iter().enumerate() {
        let mut least = i64::MAX;
        let mut times = window;

        while times != 0 {
            let t = times.trailing_zeros() as usize;
            let costs = &load[i][t];
            let mut extra = 0;
            work = work.checked_sub(requirements[i].len())?;

            for &(mut mask, k) in &requirements[i] {
                let mut prices = [i64::MAX; 8];

                while mask != 0 {
                    let j = mask.trailing_zeros() as usize;
                    prices[j] = costs[j + 1];
                    mask &= mask - 1;
                }
                prices.sort_unstable();
                extra = extra.max(prices[..k].iter().sum::<i64>());
            }
            least = least.min(costs[0] + extra);
            times &= times - 1;
        }
        required += least;
    }
    if required > capacity {
        return Some(true);
    }

    if matches!(method, Method::Calendar) {
        calendar::covered(p, project, &windows, &event, &requirements, deadline, stop)?;
        return events::excludes(project, deadline, stop);
    }
    Some(false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn a_deadline_requires_enough_staff_for_every_possible_assignment() {
        // Four unit tasks. At time zero each consumes one of two workers.
        // The model has no corresponding capacity row for period one.
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut entries = Vec::new();
        let mut gates = Vec::new();
        let inf = f64::INFINITY;
        let mut add = |terms: Vec<(usize, f64)>, l: f64, h: f64| {
            let i = lo.len();
            entries.extend(terms.into_iter().map(|(j, c)| (i, j, c)));
            lo.push(l);
            hi.push(h);

            i
        };

        for i in 0..4 {
            let z = 7 * i;
            add(vec![(z, 1.), (28, -1.)], -inf, -1.);
            add(vec![(z, -1.), (z + 1, -1.)], -1., -1.);
            let row = add(vec![(z + 1, 1.)], -inf, inf);
            gates.push(Indicator {
                row,
                column: z + 2,
                value: false,
                lower: -inf,
                upper: 0.,
            });
            add(vec![(z + 3, -1.), (z + 4, -1.)], -inf, -1.);

            for s in 0..2 {
                add(
                    vec![(z + 2, 1.), (z + 3 + s, 1.), (z + 5 + s, -1.)],
                    -inf,
                    1.,
                );
            }
        }

        for s in 0..2 {
            add((0..4).map(|i| (7 * i + 5 + s, 1.)).collect(), -inf, 1.);
        }

        let mut cost = vec![0.; 29];
        cost[28] = 1.;
        let mut upper = vec![1.; 29];
        upper[28] = 2.;
        let mut p = Problem::minimize(
            cost,
            Csr::from_triplets(lo.len(), 29, entries).unwrap(),
            Bounds::new(lo.clone(), hi.clone()).unwrap(),
            Bounds::new(vec![0.; 29], upper).unwrap(),
        )
        .unwrap();

        let project = Project {
            horizon: 2,
            finish: 28,
            capacity: vec![1, 1],
            tasks: (0..4)
                .map(|i| super::super::Task {
                    column: 7 * i,
                    duration: 1,
                    before: 0,
                    selectors: vec![7 * i + 3, 7 * i + 4],
                    modes: (0..2)
                        .map(|s| super::super::Mode {
                            bits: 1 << s,
                            demand: vec![(s, 1)],
                        })
                        .collect(),
                })
                .collect(),
        };

        let ids = (0..29).collect::<Vec<_>>();
        let check = |p: &Problem, limit| {
            excludes(p, &ids, &gates, &project, limit, Method::Total, &|| false)
        };
        assert_eq!(check(&p, 1), Some(true));
        assert_eq!(check(&p, 2), Some(false));
        assert_eq!(
            excludes(&p, &ids[..28], &gates, &project, 1, Method::Total, &|| {
                false
            }),
            None
        );
        assert_eq!(
            excludes(&p, &ids, &gates[..2], &project, 1, Method::Total, &|| false),
            Some(false)
        );
        let calendar = |p: &Problem, g: &[Indicator], d| {
            excludes(p, &ids, g, &project, d, Method::Calendar, &|| false)
        };
        assert_eq!(calendar(&p, &gates, 2), None);
        assert_eq!(calendar(&p, &gates[..2], 1), None);
        hi.iter_mut().rev().take(2).for_each(|v| *v = 2.);
        p.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
        assert_eq!(check(&p, 1), Some(false));
        assert_eq!(calendar(&p, &gates, 1), None);
    }
}
