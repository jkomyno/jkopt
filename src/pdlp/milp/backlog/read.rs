//! Recover chains without using the order of the rows or columns.

use super::super::{integral::Signs, links::gated_columns};
use super::{LIMIT, Problem, Series, Stage};

pub(super) const NONE: usize = usize::MAX;

pub(super) fn small(x: f64) -> Option<i64> {
    (x.fract() == 0. && (0.0..=1_048_576.).contains(&x)).then_some(x as i64)
}

#[derive(Clone, Copy)]
pub(super) struct Link {
    pub(super) gate: usize,
    pub(super) mode: i32,
    // At most one distinct member of a nonzero choice may be on.
    pub(super) choice: u16,
    pub(super) member: u16,
}

fn triggers(p: &Problem, integer: &[bool], cost: &[f64], unit_rates: bool) -> Vec<Link> {
    let mut link = vec![
        Link {
            gate: NONE,
            mode: 0,
            choice: 0,
            member: 0
        };
        p.num_vars()
    ];

    let rows = p.row_bounds();

    // Two modes are incompatible if their binary columns sum to at
    // most one. A single such pair per column suffices for the bound.
    for i in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(i);

        if cols.len() < 2
            || !((a[0] > 0. && rows.upper()[i] == a[0]) || (a[0] < 0. && rows.lower()[i] == a[0]))
        {
            continue;
        }

        if !cols
            .iter()
            .zip(a)
            .all(|(&j, &v)| integer[j as usize] && v == a[0])
        {
            continue;
        }
        if unit_rates {
            for &j in cols {
                let l = &mut link[j as usize];
                l.choice = (i + 1) as u16;
                l.member = j as u16;
            }
        }

        let &[j, k] = cols else { continue };
        let (j, k) = (j as usize, k as usize);

        if link[j].mode == 0 && link[k].mode == 0 {
            link[j].mode = (i + 1) as i32;
            link[k].mode = -link[j].mode;
        }
    }

    for i in 0..p.num_rows() {
        let Some((z, flows)) = gated_columns(p, integer, i) else {
            continue;
        };

        for j in flows {
            if integer[j] {
                // A paid dispatch can imply a separate choice variable.
                if link[j].choice == 0 && link[z].choice != 0 {
                    link[j].choice = link[z].choice;
                    link[j].member = link[z].member;
                }

                continue;
            }
            if !unit_rates && cost[j] != 0. {
                continue;
            }
            if cost[z] != 0. {
                link[j].gate = z;
            }
            if link[z].mode != 0 {
                link[j].mode = link[z].mode;
            }
        }
    }
    link
}

// Each equality is b_t + sum(x_t) - b_{t-1} = demand_t.
// Only priced backlogs and gated deliveries enter these rows.
fn balance(p: &Problem, i: usize, link: &[Link], integer: &[bool]) -> Option<(usize, Stage)> {
    let rows = p.row_bounds();

    if rows.lower()[i] != rows.upper()[i] {
        return None;
    }
    let (cols, a) = p.constraints().row(i);
    let at = cols.iter().position(|&j| link[j as usize].gate != NONE)?;
    let sign = a[at];
    let mut end = None;
    let mut previous = None;

    for (&j, &value) in cols.iter().zip(a) {
        let j = j as usize;

        if value.abs() != 1. || integer[j] {
            return None;
        }
        if link[j].gate != NONE {
            if value != sign {
                return None;
            }
        } else if p.objective()[j] == 0. {
            return None;
        } else if value == sign {
            if end.replace(j).is_some() {
                return None;
            }
        } else if previous.replace(j).is_some() {
            return None;
        }
    }
    let end = end?;
    Some((
        end,
        Stage {
            demand: small(sign * rows.lower()[i])?,
            penalty: small(p.sense().sign() * p.objective()[end])?,
            previous,
            group: NONE,
            charged: false,
        },
    ))
}

// A finite chain must start with an equality containing a priced
// backlog and one or more deliveries, all on the same side.
// Rule out unrelated models before allocating column maps.
// The first balance in a path has no incoming stock.
pub(super) fn initial(p: &Problem, i: usize) -> Option<&[u32]> {
    let rows = p.row_bounds();

    if rows.lower()[i] != rows.upper()[i] {
        return None;
    }
    let (cols, a) = p.constraints().row(i);
    (cols.len() >= 2
        && a[0].abs() == 1.
        && a.iter().all(|&v| v == a[0])
        && small(a[0] * rows.lower()[i]).is_some())
    .then_some(cols)
}

fn starts(p: &Problem, unit_rates: bool) -> bool {
    (0..p.num_rows()).any(|i| {
        let Some(cols) = initial(p, i) else {
            return false;
        };
        let mut priced = cols
            .iter()
            .map(|&j| p.objective()[j as usize])
            .filter(|&v| v != 0.);

        priced.next().is_some_and(|v| small(v.abs()).is_some())
            && (unit_rates || priced.next().is_none())
    })
}

pub(super) struct Orders {
    pub(super) integer: Vec<bool>,
    pub(super) stages: Vec<Stage>,
    pub(super) position: Vec<usize>,
    pub(super) link: Vec<Link>,
    pub(super) last: Vec<bool>,
}

pub(super) fn orders(
    p: &Problem,
    ids: &[usize],
    unit_rates: bool,
    stop: &impl Fn() -> bool,
) -> Option<Orders> {
    let n = p.num_vars();
    let cost = p.objective();
    let sign = p.sense().sign();

    if ids.len() == n
        || ids.is_empty()
        || n > 8192
        || p.num_rows() > 8192
        || p.constraints().nnz() > 65536
        || !ids.iter().any(|&j| cost[j] != 0.)
        || (!unit_rates && !cost.contains(&0.))
        || !starts(p, unit_rates)
        || cost.iter().any(|&c| sign * c < 0.)
        || p.var_bounds().lower().iter().any(|&v| v < 0.)
        || stop()
    {
        return None;
    }

    let mut integer = vec![false; n];

    for &j in ids {
        integer[j] = true;
    }
    let link = triggers(p, &integer, cost, unit_rates);
    let mut stages = Vec::new();

    let mut position = vec![NONE; n];

    for i in 0..p.num_rows() {
        let Some((end, s)) = balance(p, i, &link, &integer) else {
            continue;
        };

        if position[end] != NONE {
            continue;
        }

        if stages.len() >= LIMIT {
            return None;
        }
        let k = stages.len();
        position[end] = k;
        stages.push(s);

        for &j in p.constraints().row(i).0 {
            let flow = j as usize;

            if link[flow].gate != NONE {
                if position[flow] != NONE {
                    return None;
                }
                position[flow] = k;
            }
        }
    }

    if stages.len() < 2 || stop() {
        return None;
    }
    let mut last = vec![true; stages.len()];

    for s in &mut stages {
        if let Some(j) = s.previous.as_mut() {
            *j = position[*j];

            if !std::mem::take(last.get_mut(*j)?) {
                return None;
            }
        }
    }

    Some(Orders {
        integer,
        stages,
        position,
        link,
        last,
    })
}

pub(super) fn series(p: &Problem, orders: Orders, stop: &impl Fn() -> bool) -> Option<Series> {
    let Orders {
        integer,
        mut stages,
        position,
        link,
        last,
    } = orders;

    let cost = p.objective();
    let sign = p.sense().sign();
    let mut routes = Vec::new();

    for (&Link { gate, mode, .. }, &k) in link.iter().zip(&position) {
        if gate != NONE && k != NONE {
            routes.push((gate, mode, k));
        }
    }

    // For each paid switch, merge all uses that could occur together.
    // Split only when every use selects one side of the same conflict.
    let mut shared = Signs::new(stages.len());

    routes.sort_unstable();

    for uses in routes.chunk_by(|a, b| a.0 == b.0) {
        let (_, mode, first) = uses[0];
        let split = mode != 0 && uses.iter().all(|u| u.1.abs() == mode.abs());

        for &(_, side, k) in &uses[1..] {
            let other = if !split || side == mode {
                first
            } else {
                uses.last()?.2
            };
            shared.join(k, other, false);
        }
    }

    let mut fees = vec![i64::MAX; stages.len()];
    let mut chains = Signs::new(stages.len());

    for (gate, _, k) in routes {
        let group = shared.root(k).0;
        stages[k].group = group;
        chains.join(k, group, false);
        fees[group] = fees[group].min(small(sign * cost[gate])?);
    }

    for (k, s) in stages.iter().enumerate() {
        if let Some(j) = s.previous {
            chains.join(k, j, false);
        }
    }

    let mut ends: Vec<_> = last
        .into_iter()
        .enumerate()
        .filter(|&(_, end)| end)
        .map(|(i, _)| (chains.root(i).0, i))
        .collect();

    if ends.is_empty() {
        return None;
    }
    ends.sort_unstable();
    let supply = super::pool::select(p, &position, &mut stages, &integer, stop)?;
    Some(Series {
        stages,
        ends,
        fees,
        supply,
    })
}
