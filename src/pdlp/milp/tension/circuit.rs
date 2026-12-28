//! Fundamental cycle formulation of a periodic event graph. Tree
//! durations appear in several equations. A closing duration and an
//! integer period count complete each circuit. For event phases t,
//! duration e is (t[b] - t[a] - origin[e]) mod period.

mod phases;
mod proof;
mod tree;

use super::{Gate, Incumbent, Lift, Problem, candidate, minimize};
use crate::Sense;
use tree::Path;

const LIMIT: usize = 64;
const PEAK_PRICE: i32 = 6000;

type Phases = [i32; LIMIT];

fn bits(mut word: u64) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if word == 0 {
            return None;
        }
        let i = word.trailing_zeros() as usize;
        word &= word - 1;
        Some(i)
    })
}

#[derive(Clone)]
struct Edge {
    a: usize,
    b: usize,
    origin: i32,
    width: i32,
    price: i32,
    column: usize,
}

struct Chord {
    row: usize,
    lap: usize,
    coefficient: f64,
    correction: f64,
}

struct Graph {
    n: usize,
    period: i32,
    edges: Vec<Edge>,
    chords: Vec<Chord>,
}

impl Graph {
    fn read(p: &Problem, ids: &[usize], stop: &dyn Fn() -> bool) -> Option<Self> {
        let m = ids.len();
        let size = p.num_vars();

        if p.num_rows() < m
            || !(1..=512).contains(&m)
            || p.sense() != Sense::Minimize
            || !(2 * m + 1..2 * m + LIMIT).contains(&size)
            || p.constraints().nnz() > 12000
        {
            return None;
        }
        let rows = p.row_bounds();
        let vars = p.var_bounds();
        let cost = p.objective();
        // Extra inequalities may constrain the real schedule. Omit
        // them from the relaxation and require the lifted candidate
        // to satisfy every original row, including those omitted here.
        let equations: Vec<_> = (0..p.num_rows())
            .filter(|&i| rows.lower()[i] == rows.upper()[i])
            .collect();

        if equations.len() != m {
            return None;
        }

        let mut lap = vec![false; size];

        let mut used = vec![0usize; size];
        let mut period = 0;

        for &j in ids {
            if cost[j] != 0. {
                return None;
            }
            lap[j] = true;
        }
        for &i in &equations {
            let rhs = rows.lower()[i];

            if rhs.abs() > 1e6 || (rhs - rhs.round()).abs() > 1e-9 {
                return None;
            }

            let (cols, vs) = p.constraints().row(i);

            for (&j, &v) in cols.iter().zip(vs) {
                let j = j as usize;
                used[j] += 1;

                if lap[j] {
                    if used[j] != 1
                        || v.fract() != 0.
                        || !(2.0..=LIMIT as f64).contains(&v.abs())
                        || (period != 0 && period != v.abs() as i32)
                    {
                        return None;
                    }
                    period = v.abs() as i32;
                } else if v.abs() != 1. {
                    return None;
                }
            }
        }

        let peak = cost.iter().copied().fold(0., f64::max);

        if peak == 0. || ids.iter().any(|&j| used[j] != 1) {
            return None;
        }

        // Pick a private duration per row. If several qualify, preserve
        // narrow tree paths by using a wide interval for the chord.
        let mut selected = lap.clone();
        let mut private = Vec::with_capacity(m);
        let mut chords = Vec::with_capacity(m);

        for &i in &equations {
            let (cols, vs) = p.constraints().row(i);
            let (&j, &v) = cols.iter().zip(vs).find(|&(&j, _)| lap[j as usize])?;
            let (&k, &s) = cols
                .iter()
                .zip(vs)
                .filter(|&(&k, _)| !lap[k as usize] && used[k as usize] == 1)
                .max_by(|&(&a, _), &(&b, _)| {
                    vars.upper()[a as usize].total_cmp(&vars.upper()[b as usize])
                })?;

            let rhs = rows.lower()[i];
            selected[k as usize] = true;
            private.push((k as usize, s));
            chords.push(Chord {
                row: i,
                lap: j as usize,
                coefficient: v,
                correction: (rhs - rhs.round()) * s,
            });
        }

        let mut index = vec![usize::MAX; size];
        let mut tree = Vec::with_capacity(size - 2 * m);

        for j in 0..size {
            if !lap[j]
                && (vars.lower()[j] != 0.
                    || vars.upper()[j].fract() != 0.
                    || vars.upper()[j] >= period as f64
                    || cost[j] < 0.)
            {
                return None;
            }
            // A duration outside every circuit has a nonnegative
            // price and lower bound zero. Keep it at zero in the
            // relaxation and recheck all omitted inequalities later.
            if !selected[j] && used[j] != 0 {
                index[j] = tree.len();
                tree.push(j);
            }
        }
        // Number edges by their role in the equations, so permuting
        // rows or columns need not rearrange the proposed shifts.
        let mut signature = vec![(0_usize, 0_i32); tree.len()];

        for &i in &equations {
            let (cols, vs) = p.constraints().row(i);
            let rhs = rows.lower()[i].round() as i32;

            for (&j, &v) in cols.iter().zip(vs) {
                let j = j as usize;

                if !selected[j] {
                    let stamp = &mut signature[index[j]];
                    stamp.0 += cols.len();
                    stamp.1 += (v as i32 * rhs).rem_euclid(period);
                }
            }
        }

        let role = |j: usize| {
            (
                vars.upper()[j] as i32,
                std::cmp::Reverse(used[j]),
                signature[index[j]],
            )
        };
        tree.sort_unstable_by(|&a, &b| {
            role(a)
                .cmp(&role(b))
                .then_with(|| cost[b].total_cmp(&cost[a]))
        });

        for (i, &j) in tree.iter().enumerate() {
            index[j] = i;
        }

        let mut paths = Vec::with_capacity(m);

        for (&i, &(k, s)) in equations.iter().zip(&private) {
            let (cols, vs) = p.constraints().row(i);
            let mut path = Path::default();

            for (&j, &v) in cols.iter().zip(vs) {
                let j = j as usize;

                if j == k || lap[j] {
                    continue;
                }
                let bit = 1_u64 << index[j];
                path.edges |= bit;

                if v != s {
                    path.reversed |= bit;
                }
            }
            if path.edges == 0 {
                return None;
            }
            paths.push(path);
        }
        let graph = tree::recover(tree.len(), &paths, stop)?;
        let mut edges = Vec::with_capacity(size - m);
        let mut add = |(a, b), column: usize, origin| {
            let price = if cost[column] == 0. {
                0
            } else {
                (cost[column] / peak * f64::from(PEAK_PRICE))
                    .round()
                    .max(1.) as i32
            };
            edges.push(Edge {
                a,
                b,
                column,
                origin,
                width: vars.upper()[column] as i32,
                price,
            });
        };

        let n = tree.len() + 1;

        for (i, j) in tree.into_iter().enumerate() {
            add(graph.edge(i), j, 0);
        }

        for (i, (k, s)) in private.into_iter().enumerate() {
            add(
                graph.chord(paths[i])?,
                k,
                -(s * rows.lower()[chords[i].row]).round() as i32,
            );
        }

        Some(Self {
            n,
            period,
            edges,
            chords,
        })
    }

    fn point(
        &self,
        p: &Problem,
        ids: &[usize],
        time: &Phases,
        tolerance: f64,
    ) -> Option<Incumbent> {
        let mut x = vec![0.; p.num_vars()];

        for e in &self.edges {
            let value = (time[e.b] - time[e.a] - e.origin).rem_euclid(self.period);

            if value > e.width {
                return None;
            }
            x[e.column] = f64::from(value);
        }
        for (i, c) in self.chords.iter().enumerate() {
            let e = &self.edges[self.n - 1 + i];
            x[e.column] += c.correction;
            x[c.lap] = ((p.row_bounds().lower()[c.row] - p.constraints().row_dot(c.row, &x))
                / c.coefficient)
                .round();
        }
        candidate(p, x, ids, tolerance.min(1e-8))
    }

    // Fix only the winding of arcs that contribute to the objective.
    // Remaining arcs still have every legal offset available. Resolve
    // forbidden runs with the same dual network as the potential model.
    fn polish(&self, seed: &Phases, stop: &dyn Fn() -> bool) -> Option<Phases> {
        let mut lift = Lift {
            initial: [0; super::N],
            gradient: vec![0; self.n],
            offset: 0,
            intervals: Vec::with_capacity(self.edges.len()),
            gates: Vec::new(),
        };
        lift.initial[..self.n].copy_from_slice(&seed[..self.n]);

        for e in &self.edges {
            if e.price == 0 {
                let allowed = (e.origin..=e.origin + e.width)
                    .fold(0, |mask, r| mask | 1_u64 << r.rem_euclid(self.period));
                lift.gates.push(Gate {
                    a: e.a,
                    b: e.b,
                    allowed,
                    period: self.period,
                });
            } else {
                let d = seed[e.b] - seed[e.a];
                let lo = d - (d - e.origin).rem_euclid(self.period);

                if d > lo + e.width {
                    return None;
                }

                let w = i64::from(e.price);
                lift.gradient[e.a] -= w;
                lift.gradient[e.b] += w;
                lift.offset -= i64::from(lo) * w;
                lift.intervals.push((e.a, e.b, lo, lo + e.width));
            }
        }

        let (_, v) = minimize(&lift, stop)?;

        Some(std::array::from_fn(|i| v[i].rem_euclid(self.period)))
    }
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    settings: &crate::Settings,
    start: crate::pdlp::Instant,
    nodes: u64,
    result: &mut crate::pdlp::milp::MilpSolution,
) -> bool {
    let stop = || {
        settings.cancelled()
            || settings
                .time_limit
                .is_some_and(|t| start.elapsed() >= t / 5)
    };
    let Some(graph) = Graph::read(p, ids, &stop) else {
        return false;
    };
    let Some(point) = trial(&graph, p, ids, settings.tolerance, stop) else {
        return false;
    };
    result.set_incumbent(point, start);
    result.best_bound = Some(p.offset());
    proof::strengthen(&graph, p, ids, result, nodes, settings, start);
    true
}

fn trial(
    graph: &Graph,
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let seed = phases::search(graph, &stop)?;
    let mut best = graph.point(p, ids, &seed, tolerance);

    if !stop()
        && let Some(v) = graph.polish(&seed, &stop)
        && let Some(point) = graph.point(p, ids, &v, tolerance)
        && best.as_ref().is_none_or(|q| q.objective > point.objective)
    {
        best = Some(point);
    }
    best
}

#[cfg(test)]
mod tests;
