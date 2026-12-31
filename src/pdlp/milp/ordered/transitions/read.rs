use super::super::super::units::price_tick;
use super::{Arc, Problem, Tour, degrees};

pub(super) struct Lift {
    pub(super) tick: f64,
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
// equality. Express objective coefficients in exact binary ticks.
// Each selected link contributes at most 2^46 + 2^23 ticks. With
// at most 16 links, the total including both constants fits in 51 bits.
fn prices(p: &Problem, binary: &[bool], arcs: &mut [Arc]) -> Option<Lift> {
    let small = |a: f64| a.fract() == 0. && a.abs() <= (1 << 23) as f64;
    let sign = p.sense().sign();

    let tick = price_tick(p)?;

    if !small(p.offset() / tick) {
        return None;
    }
    for (arc, &c) in arcs.iter_mut().zip(p.objective()) {
        let c = c / tick;

        if !small(c) {
            return None;
        }
        arc.cost = (sign * c) as i64;
    }

    let Some(j) = binary.iter().position(|&b| !b) else {
        return Some(Lift { scalar: None, tick });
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
        let multiplier = arcs[j].cost * unit as i64;

        for (&k, &v) in cols.iter().zip(values) {
            arcs[k as usize].cost -= multiplier * v as i64;
        }

        return Some(Lift {
            scalar: Some((j, i, unit)),
            tick,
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

    let mut words = 0;

    for &j in ids {
        arcs[j].begin = words;
        words += outgoing(arcs[j].to).len().div_ceil(64);
        arcs[j].end = words;
    }
    let mut blocked = vec![0u64; words];
    let mut exclude = |j: usize, k: usize| {
        let bit = index[k];
        blocked[arcs[j].begin + bit / 64] |= 1 << (bit % 64);
    };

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

            if starts == 1 << arc.to || starts == u32::MAX {
                let allowed = outgoing(arc.to);
                work = work.checked_sub(allowed.len())?;

                for &k in allowed {
                    if stamp[k as usize] != i + 1 {
                        exclude(j, k as usize);
                    }
                }
            }
            if ends == 1 << arc.from || ends == u32::MAX {
                let prev = incoming(arc.from);
                work = work.checked_sub(prev.len())?;

                for &k in prev {
                    let k = k as usize;

                    if stamp[k] != i + 1 {
                        exclude(k, j);
                    }
                }
            }
        }
    }

    // Intern the blocked sets before materializing successor lists.
    // Different arrival times or origins often allow identical transfers.
    let mut classes = std::collections::HashMap::with_capacity(ids.len());
    let mut size = 0;

    for &j in ids {
        let arc = &mut arcs[j];
        let mask = &blocked[arc.begin..arc.end];
        let group = classes.len();
        let key = (arc.to, mask);
        (arc.begin, arc.end, arc.group) = *classes.entry(key).or_insert_with(|| {
            let begin = size;
            let denied: usize = mask.iter().map(|w| w.count_ones() as usize).sum();
            size += outgoing(arc.to).len() - denied;
            (begin, size, group)
        });
    }

    let groups = classes.len();

    let mut next = vec![0; size];

    for ((to, mask), (mut pos, _, _)) in classes {
        for (i, &j) in outgoing(to).iter().enumerate() {
            if mask[i / 64] & (1 << (i % 64)) == 0 {
                next[pos] = j as u16;
                pos += 1;
            }
        }
    }
    Some((
        Tour {
            arcs,
            next,
            n: pairs.len(),
            groups,
        },
        lift,
    ))
}
