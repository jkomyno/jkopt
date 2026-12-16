//! At each task start, certify a capacity row for each resource.
//! Between consecutive starts loads can only decrease.

use super::{Indicator, Problem, Profile, Project, profiles};

#[derive(Clone, Copy, PartialEq)]
enum Test {
    Started(usize, usize),
    Unfinished(usize, usize),
}

type Charge = (usize, usize, [i32; 3]);

fn charges(
    p: &Problem,
    gates: &[Indicator],
    project: &Project,
    values: &[Option<Profile>],
) -> Vec<Option<Charge>> {
    let n = p.num_vars();
    let mut index = vec![None; n];

    for (i, t) in project.tasks.iter().enumerate() {
        index[t.start] = Some(i);
    }

    let mut copy = vec![None; n];

    let mut joint = vec![None; n];

    let mut tests = vec![None; n];

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);
        let b = p.row_bounds().upper()[i];

        if !(2..=4).contains(&cols.len()) || v.iter().any(|a| a.abs() != 1.) {
            continue;
        }

        if cols.len() == 3
            && b == 1.
            && v.iter().filter(|&&a| a < 0.).count() == 1
            && let Some(k) = v.iter().position(|&a| a < 0.)
        {
            joint[cols[k] as usize] =
                Some([cols[(k + 1) % 3] as usize, cols[(k + 2) % 3] as usize]);
        }
        if p.row_bounds().lower()[i] != b {
            continue;
        }
        if cols.len() == 2 && b == 0. && v[0] != v[1] {
            copy[cols[0] as usize] = Some(cols[1] as usize);
            copy[cols[1] as usize] = Some(cols[0] as usize);
        }

        let start = |sign| {
            cols.iter()
                .zip(v)
                .find_map(|(&j, &a)| if a == sign { index[j as usize] } else { None })
        };
        let (Some(x), Some(y)) = (start(1.), start(-1.)) else {
            continue;
        };

        let Some(aux) = cols
            .iter()
            .zip(v)
            .find_map(|(&j, &a)| (a < 0. && index[j as usize].is_none()).then_some(j as usize))
        else {
            continue;
        };

        // aux = start[x] - start[y] + 1, or
        // aux = start[x] + duration[x] - start[y].
        if cols.len() == 3 && b == -1. {
            tests[aux] = Some(Test::Started(x, y));
        }

        if cols.len() == 4
            && b == 0.
            && cols.iter().zip(v).any(|(&j, &a)| {
                a == 1.
                    && index[j as usize].is_none()
                    && values[j as usize].is_some_and(|f| {
                        f.task == Some(x) && f.values == project.tasks[x].duration.map(|d| d as i32)
                    })
            })
        {
            tests[aux] = Some(Test::Unfinished(y, x));
        }
    }

    let mut forced = vec![None; n];

    for g in gates {
        let (cols, v) = p.constraints().row(g.row);

        if !g.value && v == [1.] && g.upper == 0. {
            forced[g.column] = tests[cols[0] as usize];
        }
    }

    let mut result = vec![None; n];

    for g in gates {
        let (cols, v) = p.constraints().row(g.row);

        if !g.value
            || g.lower != 0.
            || g.upper != 0.
            || cols.len() != 2
            || v[0].abs() != 1.
            || v[0] != -v[1]
        {
            continue;
        }

        let Some([a, b]) = joint[g.column] else {
            continue;
        };

        for (u, w) in [(a, b), (b, a)] {
            if let Some(Test::Started(anchor, t)) = forced[u]
                && forced[w] == Some(Test::Unfinished(anchor, t))
            {
                for k in 0..2 {
                    if let Some(j) = copy[cols[k] as usize]
                        && let Some(f) = values[cols[1 - k] as usize]
                        && f.task.is_none_or(|x| x == t)
                    {
                        result[j] = Some((anchor, t, f.values));
                    }
                }
            }
        }
    }

    result
}

pub(super) fn check(
    p: &Problem,
    ids: &[usize],
    gates: &[Indicator],
    project: &Project,
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let n = project.tasks.len();

    if !(4..=32).contains(&n)
        || p.offset() != 0.
        || project.budgets.len() != 2
        || project.renewable.len() != 2
        || stop()
    {
        return None;
    }
    let mut integer = vec![false; p.num_vars()];

    for &j in ids {
        integer[j] = true;
    }
    if !integer[project.finish] {
        return None;
    }

    let (_, values) = profiles(p, gates, stop)?;

    let mut index = vec![None; p.num_vars()];
    let mut missing = Vec::new();

    for (i, t) in project.tasks.iter().enumerate() {
        if !integer[t.start]
            || p.var_bounds().lower()[t.start] < 0.
            || index[t.start].replace(i).is_some()
            || t.flags.iter().any(|&j| {
                !integer[j] || p.var_bounds().lower()[j] < 0. || p.var_bounds().upper()[j] > 1.
            })
        {
            return None;
        }

        missing.push(t.before);
    }
    let terms = charges(p, gates, project, &values);
    let all = (1u64 << n) - 1;
    let mut terminal = 0u64;
    let mut covered = [0u64; 2];
    let mut budgets = [false; 2];

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, v) = p.constraints().row(i);
        let b = p.row_bounds().upper()[i];

        if b == 0.
            && cols.len() == 3
            && let Some(k) = v.iter().position(|&c| c == -1.)
        {
            for (a, d) in [((k + 1) % 3, (k + 2) % 3), ((k + 2) % 3, (k + 1) % 3)] {
                if v[a] == 1.
                    && v[d] == 1.
                    && let Some(t) = index[cols[a] as usize]
                    && let Some(f) = values[cols[d] as usize]
                    && f.task == Some(t)
                    && f.values == project.tasks[t].duration.map(|x| x as i32)
                {
                    let j = cols[k] as usize;

                    if j == project.finish {
                        terminal |= 1 << t;
                    } else if let Some(z) = index[j] {
                        missing[z] &= !(1 << t);
                    }
                }
            }
        }

        if cols.len() <= n && b.is_finite() && v.iter().all(|&a| a == 1.) {
            'budget: for (r, limit) in project.budgets.iter().enumerate() {
                if budgets[r] || b.floor() > limit.capacity as f64 {
                    continue;
                }

                let mut demand = vec![[0; 3]; n];

                for &j in cols {
                    let Some(Profile {
                        task: Some(t),
                        values: w,
                    }) = values[j as usize]
                    else {
                        continue 'budget;
                    };

                    for (total, q) in demand[t].iter_mut().zip(w) {
                        *total += q;
                    }
                }

                budgets[r] = demand
                    .iter()
                    .zip(&limit.load)
                    .all(|(v, l)| *v == l.map(|x| x as i32));
            }
        }

        if !(n - 1..=n).contains(&cols.len()) || !b.is_finite() || v.iter().any(|&a| a != 1.) {
            continue;
        }

        'resource: for (r, limit) in project.renewable.iter().enumerate() {
            let mut seen = 0_u64;
            let mut anchor = None;

            for &j in cols {
                let j = j as usize;
                let (a, t, w) = if let Some(c) = terms[j] {
                    if p.var_bounds().lower()[j] < 0. {
                        continue 'resource;
                    }

                    c
                } else if let Some(Profile {
                    task: Some(t),
                    values: w,
                }) = values[j]
                {
                    (t, t, w)
                } else {
                    continue 'resource;
                };

                if anchor.replace(a).is_some_and(|old| old != a)
                    || seen & (1 << t) != 0
                    || w != limit.load[t].map(|x| x as i32)
                {
                    continue 'resource;
                }
                seen |= 1 << t;
            }

            if let Some(a) = anchor {
                let cap = limit.capacity as f64;

                if (seen == all && b <= cap)
                    || (seen == all ^ (1 << a)
                        && limit.load[a].iter().all(|&q| b <= cap - q as f64))
                {
                    covered[r] |= 1 << a;
                }
            }
        }
    }

    for _ in 0..n {
        for (i, t) in project.tasks.iter().enumerate() {
            if terminal & (1 << i) != 0 {
                terminal |= t.before;
            }
        }
    }

    (budgets == [true; 2]
        && terminal == all
        && covered == [all; 2]
        && missing.iter().all(|&x| x == 0))
    .then_some(())
}

#[cfg(test)]
mod tests {
    use super::super::Task;
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn charge_requires_both_start_and_finish_comparisons() {
        let project = Project {
            finish: 12,
            tasks: (0..2)
                .map(|start| Task {
                    start,
                    duration: [1, 2, 3],
                    before: 0,
                    flags: [0; 3],
                })
                .collect(),
            renewable: vec![],
            budgets: vec![],
        };

        let mut values = vec![None; 13];
        values[2] = Some(Profile {
            task: Some(1),
            values: [1, 2, 3],
        });
        values[9] = Some(Profile {
            task: None,
            values: [4; 3],
        });

        let inf = f64::INFINITY;
        let p = Problem::minimize(
            vec![0.; 13],
            Csr::from_triplets(
                7,
                13,
                [
                    (0, 0, 1.),
                    (0, 1, -1.),
                    (0, 3, -1.),
                    (1, 1, 1.),
                    (1, 2, 1.),
                    (1, 0, -1.),
                    (1, 4, -1.),
                    (2, 3, 1.),
                    (3, 4, 1.),
                    (4, 5, 1.),
                    (4, 6, 1.),
                    (4, 7, -1.),
                    (5, 8, 1.),
                    (5, 9, -1.),
                    (6, 8, 1.),
                    (6, 10, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![-1., 0., -inf, -inf, -inf, -inf, 0.],
                vec![-1., 0., inf, inf, 1., inf, 0.],
            )
            .unwrap(),
            Bounds::nonnegative(13),
        )
        .unwrap();

        let mut gates = [
            Indicator {
                row: 2,
                column: 5,
                value: false,
                lower: -inf,
                upper: 0.,
            },
            Indicator {
                row: 3,
                column: 6,
                value: false,
                lower: -inf,
                upper: 0.,
            },
            Indicator {
                row: 5,
                column: 7,
                value: true,
                lower: 0.,
                upper: 0.,
            },
        ];

        let read = |g: &[Indicator]| charges(&p, g, &project, &values)[10];
        assert_eq!(read(&gates), Some((0, 1, [4; 3])));
        assert_eq!(read(&gates[1..]), None);
        gates[1].upper = 1.;
        assert_eq!(read(&gates), None);
    }
}
