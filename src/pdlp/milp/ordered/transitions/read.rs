use super::{Arc, Problem, Tour, degrees};

pub(super) struct Lift {
    scalar: Option<(usize, usize, f64)>,
}

impl Lift {
    pub(super) fn expand(&self, p: &Problem, x: &mut [f64]) -> f64 {
        let Some((j, i, sign)) = self.scalar else {
            return 0.;
        };
        let (cols, values) = p.constraints().row(i);
        let rhs = p.row_bounds().lower()[i];
        let sum: f64 = cols
            .iter()
            .zip(values)
            .map(|(&k, &v)| v * x[k as usize])
            .sum();
        x[j] = sign * (rhs - sum);
        sign * rhs * p.objective()[j]
    }
}

// Eliminate one optional price or completion time defined by a unit
// equality. At most 16 terms, each a product of two 23-bit integers.
fn prices(p: &Problem, binary: &[bool], arcs: &mut [Arc]) -> Option<Lift> {
    let small = |a: f64| a.fract() == 0. && a.abs() <= (1 << 23) as f64;
    let sign = p.sense().sign();
    if !small(p.offset()) {
        return None;
    }
    for (arc, &c) in arcs.iter_mut().zip(p.objective()) {
        if !small(c) {
            return None;
        }
        arc.cost = (sign * c) as i64;
    }

    let Some(j) = binary.iter().position(|&b| !b) else {
        return Some(Lift { scalar: None });
    };
    let b = p.row_bounds();
    for i in 0..p.num_rows() {
        if b.lower()[i] != b.upper()[i] || !small(b.lower()[i]) {
            continue;
        }
        let (cols, values) = p.constraints().row(i);
        let Ok(at) = cols.binary_search(&(j as u32)) else {
            continue;
        };
        let unit = values[at];
        if unit.abs() != 1. || !values.iter().copied().all(small) {
            continue;
        }
        let multiplier = (unit * p.objective()[j] * sign) as i64;
        for (&k, &v) in cols.iter().zip(values) {
            arcs[k as usize].cost -= multiplier * v as i64;
        }
        return Some(Lift {
            scalar: Some((j, i, unit)),
        });
    }
    None
}

// Extra assignment rows may select a subset of a vertex's options.
// The larger row is still a valid degree constraint. Ignore the smaller
// one until the final check against the unmodified model.
fn vertices(p: &Problem, binary: &[bool]) -> Option<Vec<[usize; 2]>> {
    let b = p.row_bounds();
    let a = p.constraints();
    let mut rows = Vec::new();
    for i in 0..p.num_rows() {
        if b.lower()[i] != 1. || b.upper()[i] != 1. {
            continue;
        }
        let (cols, values) = a.row(i);
        if cols.len() >= 2
            && values.iter().all(|&v| v == 1.)
            && cols.iter().all(|&j| binary[j as usize])
        {
            rows.push(i);
            if rows.len() > 64 {
                return None;
            }
        }
    }
    rows.sort_unstable_by_key(|&i| std::cmp::Reverse(a.row(i).0.len()));
    let mut maximal = Vec::new();
    for i in rows {
        if !maximal.iter().any(|&r| {
            let row = a.row(r).0;
            a.row(i).0.iter().all(|j| row.binary_search(j).is_ok())
        }) {
            maximal.push(i);
        }
    }
    if maximal.len() > 32 {
        return None;
    }
    degrees::pairs(p, &maximal)
}

pub(super) fn tour(
    p: &Problem,
    ids: &[usize],
    binary: &[bool],
    stop: &dyn Fn() -> bool,
) -> Option<(Tour, Lift)> {
    let pairs = vertices(p, binary)?;
    let a = p.constraints();
    let mut arcs = vec![Arc::default(); p.num_vars()];
    let lift = prices(p, binary, &mut arcs)?;
    let mut index = vec![0; p.num_vars()];
    for (v, &[out, into]) in pairs.iter().enumerate() {
        for (pos, &j) in a.row(out).0.iter().enumerate() {
            arcs[j as usize].from = v;
            index[j as usize] = pos;
        }
        for &j in a.row(into).0 {
            arcs[j as usize].to = v;
        }
    }
    // Every binary column must participate in both partitions.
    if ids.iter().any(|&j| arcs[j].from == arcs[j].to) {
        return None;
    }
    let outgoing = |v: usize| a.row(pairs[v][0]).0;
    let incoming = |v: usize| a.row(pairs[v][1]).0;
    let count: usize = ids.iter().map(|&j| outgoing(arcs[j].to).len()).sum();
    if count > 1_000_000 {
        return None;
    }
    let mut next = Vec::with_capacity(count);
    for &j in ids {
        arcs[j].begin = next.len();
        next.extend(outgoing(arcs[j].to).iter().map(|&k| k as u16));
        arcs[j].end = next.len();
    }

    // In a row sum(P) <= sum(M), selecting any j in P forces
    // a selection in M. If M lies within one adjacent degree row,
    // the predecessor or successor of j must be in M.
    let b = p.row_bounds();
    let mut stamp = vec![0; p.num_vars()];
    let mut work = 5_000_000usize;
    for i in 0..p.num_rows() {
        if i.is_multiple_of(128) && stop() {
            return None;
        }
        let sign = if b.upper()[i] == 0. {
            1.
        } else if b.lower()[i] == 0. {
            -1.
        } else {
            continue;
        };
        let (cols, values) = a.row(i);
        if !values.iter().all(|v| v.abs() == 1.) || cols.iter().any(|&j| !binary[j as usize]) {
            continue;
        }
        let mut starts = u32::MAX;
        let mut ends = u32::MAX;
        let terms = || {
            cols.iter()
                .zip(values)
                .map(|(&j, &v)| (j as usize, v * sign))
        };
        for (k, v) in terms() {
            if v < 0. {
                stamp[k] = i + 1;
                starts &= 1 << arcs[k].from;
                ends &= 1 << arcs[k].to;
            }
        }
        for (j, v) in terms() {
            if v <= 0. {
                continue;
            }
            let arc = arcs[j];
            if starts == 1 << arc.to {
                work = work.checked_sub(arc.end - arc.begin)?;
                for k in &mut next[arc.begin..arc.end] {
                    if *k != u16::MAX && stamp[*k as usize] != i + 1 {
                        *k = u16::MAX;
                    }
                }
            }
            if ends == 1 << arc.from {
                let prev = incoming(arc.from);
                work = work.checked_sub(prev.len())?;
                for &k in prev {
                    let k = k as usize;
                    if stamp[k] != i + 1 {
                        next[arcs[k].begin + index[j]] = u16::MAX;
                    }
                }
            }
        }
    }
    let mut end = 0;
    for &j in ids {
        let arc = &mut arcs[j];
        let begin = end;
        for pos in arc.begin..arc.end {
            if next[pos] != u16::MAX {
                next[end] = next[pos];
                end += 1;
            }
        }
        arc.begin = begin;
        arc.end = end;
    }
    next.truncate(end);
    Some((
        Tour {
            arcs,
            next,
            n: pairs.len(),
        },
        lift,
    ))
}
