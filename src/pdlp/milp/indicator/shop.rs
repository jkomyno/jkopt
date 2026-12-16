//! Relax a flexible job shop to precedence chains and certified
//! pairwise machine conflicts. A schedule attaining the relaxation
//! bound must also pass the full indicator model.

use super::{Incumbent, Indicator, Problem, complete, verify};

#[derive(Clone, Copy)]
struct Mode {
    flag: usize,
    length: usize,
}

struct Operation {
    start: usize,
    duration: usize,
    release: usize,
    latest: usize,
    before: usize,
    modes: [Mode; 2],
}

#[derive(Clone, Copy)]
struct Test {
    row: Option<usize>,
    aux: usize,
}

impl Test {
    fn forced(self, p: &Problem, left: usize, right: usize, t: usize, d: usize) -> bool {
        let aux = self.aux;

        if (aux == left && t > 0) || (aux == right && t >= d) {
            return true;
        }

        let Some(i) = self.row else {
            return false;
        };
        let (cols, v) = p.constraints().row(i);
        let mut value = 0.;

        for (&j, &c) in cols.iter().zip(v) {
            let j = j as usize;

            if j == aux {
                continue;
            }
            if j == left {
                value += c * t as f64;
            } else if j == right {
                value += c * if c > 0. {
                    (t + 1).saturating_sub(d) as f64
                } else {
                    t as f64
                };
            } else {
                return false;
            }
        }
        value > p.row_bounds().upper()[i]
    }
}

struct Rules {
    // When the switch is zero the indicated auxiliary is nonpositive.
    // Its defining equality therefore bounds the remaining terms.
    tests: Vec<Option<Test>>,
    products: Vec<Option<[usize; 2]>>,
    implies: Vec<Vec<usize>>,
    excludes: Vec<Vec<usize>>,
    capacities: Vec<usize>,
    choices: Vec<[usize; 2]>,
    arcs: Vec<([usize; 2], usize)>,
}

impl Rules {
    fn read(p: &Problem, gates: &[Indicator], binary: &[bool]) -> Option<Self> {
        let n = p.num_vars();
        let mut rules = Self {
            tests: vec![None; n],
            products: vec![None; n],
            implies: vec![vec![]; n],
            excludes: vec![vec![]; n],
            capacities: vec![],
            choices: vec![],
            arcs: vec![],
        };

        let mut definitions = vec![None; n];

        for i in 0..p.num_rows() {
            let (cols, v) = p.constraints().row(i);
            let b = p.row_bounds().upper()[i];

            if !(2..=16).contains(&cols.len()) || v.iter().any(|a| a.abs() != 1.) {
                continue;
            }
            if b == p.row_bounds().lower()[i] && cols.len() <= 3 && b.abs() <= 4096. {
                for (&j, &a) in cols.iter().zip(v) {
                    if a == -1. {
                        definitions[j as usize] = Some(i);
                    }
                }
            }
            let x = cols[0] as usize;
            let y = cols[1] as usize;

            if b == 1.
                && v.iter().all(|&a| a == 1.)
                && cols
                    .iter()
                    .all(|&j| p.var_bounds().lower()[j as usize] >= 0.)
            {
                rules.capacities.push(i);

                if cols.len() == 2 {
                    rules.excludes[x].push(y);
                    rules.excludes[y].push(x);
                }
            }
            if b == -1.
                && p.row_bounds().lower()[i] != b
                && v == [-1., -1.]
                && binary[x]
                && binary[y]
            {
                rules.choices.push([x, y]);
            }
            if b == 0. && cols.len() == 2 && v[0] != v[1] {
                let k = usize::from(v[0] < 0.);
                rules.implies[cols[k] as usize].push(cols[1 - k] as usize);
            }

            if cols.len() == 3 && v.iter().filter(|&&a| a < 0.).count() == 1 {
                let k = v.iter().position(|&a| a < 0.)?;
                let inputs = [cols[(k + 1) % 3] as usize, cols[(k + 2) % 3] as usize];
                let out = cols[k] as usize;

                if b == 1. {
                    rules.products[out] = Some(inputs);
                }

                if b == 0. {
                    rules.arcs.push((inputs, out));
                }
            }
        }
        for g in gates {
            let (cols, v) = p.constraints().row(g.row);

            if !g.value && g.upper == 0. && v == [1.] && binary[g.column] {
                let aux = cols[0] as usize;
                rules.tests[g.column] = Some(Test {
                    aux,
                    row: definitions[aux],
                });
            }
        }
        Some(rules)
    }

    fn mode(&self, p: &Problem, flag: usize, duration: usize) -> Option<Mode> {
        let lo = p.var_bounds().lower()[duration];
        let hi = p.var_bounds().upper()[duration];

        if !(1. ..=1024.).contains(&lo) || hi > 1024. {
            return None;
        }

        // flag <= x and x + y <= 1 activate the zero branch of y.
        if self.implies[flag].len() > 256 {
            return None;
        }

        for &x in &self.implies[flag] {
            if self.excludes[x].len() > 256 {
                continue;
            }

            for &y in &self.excludes[x] {
                let Some(Test { row: Some(i), aux }) = self.tests[y] else {
                    continue;
                };
                let (cols, v) = p.constraints().row(i);

                if cols.len() != 2 || aux == duration {
                    continue;
                }

                let Some(k) = cols.iter().position(|&j| j as usize == duration) else {
                    continue;
                };

                let b = p.row_bounds().upper()[i];

                if (v[k] == 1. && b == lo) || (v[k] == -1. && -b == hi) {
                    return Some(Mode {
                        flag,
                        length: b.abs() as usize,
                    });
                }
            }
        }
        None
    }
}

struct Term {
    mode: usize,
    tests: Vec<Test>,
}

impl Rules {
    fn term(&self, flags: &[Option<usize>], j: usize) -> Option<Term> {
        if let Some(mode) = flags[j] {
            return Some(Term {
                mode,
                tests: vec![],
            });
        }
        let [x, y] = self.products[j]?;
        let (mode, z) = if let Some(mode) = flags[x] {
            (mode, y)
        } else {
            (flags[y]?, x)
        };
        let tests = if let Some(test) = self.tests[z] {
            vec![test]
        } else {
            let [a, b] = self.products[z]?;
            vec![self.tests[a]?, self.tests[b]?]
        };

        Some(Term { mode, tests })
    }

    fn conflicts(
        &self,
        p: &Problem,
        ops: &[Operation],
        stop: &impl Fn() -> bool,
    ) -> Option<Vec<usize>> {
        let mut flags = vec![None; p.num_vars()];

        for (k, m) in ops.iter().flat_map(|op| op.modes).enumerate() {
            flags[m.flag] = Some(k);
        }
        let n = 2 * ops.len();
        let mut covered = vec![vec![vec![false; 1025]; n]; n];
        let mut work = 0;

        for &r in &self.capacities {
            let terms = p
                .constraints()
                .row(r)
                .0
                .iter()
                .filter_map(|&j| self.term(&flags, j as usize))
                .collect::<Vec<_>>();

            for a in &terms {
                for b in &terms {
                    if a.mode / 2 == b.mode / 2 {
                        continue;
                    }
                    let left = &ops[a.mode / 2];
                    let right = &ops[b.mode / 2];
                    let d = right.modes[b.mode % 2].length;
                    let mask = &mut covered[a.mode][b.mode];
                    work += left.latest + 1;

                    if work > 10_000_000 || stop() {
                        return None;
                    }

                    // For a left start t, the right operation covers t
                    // exactly when its start lies in [t-d+1,t]. Both
                    // terms must be forced over that whole interval.
                    for (t, hit) in mask
                        .iter_mut()
                        .enumerate()
                        .take(left.latest + 1)
                        .skip(left.release)
                    {
                        if *hit {
                            continue;
                        }

                        *hit = a
                            .tests
                            .iter()
                            .chain(&b.tests)
                            .all(|&test| test.forced(p, left.start, right.start, t, d));
                    }
                }
            }
        }

        let full = |i: usize, j: usize| {
            let op = &ops[i / 2];
            let last = op
                .latest
                .min(ops[j / 2].latest + ops[j / 2].modes[j % 2].length - 1);
            (op.release..=last).all(|t| covered[i][j][t])
        };

        // An overlap must contain the later start, whichever job starts last.
        let mut result = vec![0; n];

        for i in 0..n {
            for j in 0..i {
                if full(i, j) && full(j, i) {
                    result[i] |= 1 << j;
                    result[j] |= 1 << i;
                }
            }
        }
        Some(result)
    }
}

impl Rules {
    fn operations(
        &self,
        p: &Problem,
        integral: &[bool],
        finish: usize,
        stop: &impl Fn() -> bool,
    ) -> Option<Vec<Operation>> {
        if !(2..=12).contains(&self.arcs.len()) || self.choices.len() > 128 {
            return None;
        }

        let mut ops: Vec<Operation> = vec![];
        let mut arcs = self.arcs.clone();

        while !arcs.is_empty() {
            let k = arcs
                .iter()
                .position(|&(_, to)| to == finish || ops.iter().any(|op| op.start == to))?;
            let ([x, y], to) = arcs.swap_remove(k);
            let mut found = None;

            for (start, duration) in [(x, y), (y, x)] {
                if !integral[start]
                    || p.var_bounds().lower()[start] < 0.
                    || p.var_bounds().upper()[start] > 1024.
                {
                    continue;
                }
                for &[a, b] in &self.choices {
                    if stop() {
                        return None;
                    }

                    if let Some(first) = self.mode(p, a, duration)
                        && let Some(second) = self.mode(p, b, duration)
                    {
                        found = Some(Operation {
                            start,
                            duration,
                            release: p.var_bounds().lower()[start] as usize,
                            latest: p.var_bounds().upper()[start] as usize,
                            before: 0,
                            modes: [first, second],
                        });
                        break;
                    }
                }
            }

            let index = ops.len();

            if to != finish {
                ops.iter_mut().find(|op| op.start == to)?.before |= 1 << index;
            }

            ops.push(found?);
        }

        Some(ops)
    }
}

struct Search<'a> {
    ops: &'a [Operation],
    conflicts: &'a [usize],
    end: [usize; 24],
    best: usize,
    plan: [usize; 24],
    nodes: usize,
}

impl Search<'_> {
    // Every feasible schedule admits an order by start time. Placing
    // each operation as early as its predecessors and earlier conflicts
    // allow in this order can only reduce its finish time.
    fn visit(&mut self, remaining: usize, span: usize, stop: &impl Fn() -> bool) -> Option<()> {
        self.nodes += 1;

        if self.nodes > 2_000_000 || self.nodes.is_multiple_of(256) && stop() {
            return None;
        }
        if remaining == 0 {
            self.best = span;
            self.plan = self.end;
            return Some(());
        }
        for (i, op) in self.ops.iter().enumerate() {
            if remaining & (1 << i) == 0 || op.before & remaining != 0 {
                continue;
            }

            let mut ready = op.release;
            let mut before = op.before;

            while before != 0 {
                let j = 2 * before.trailing_zeros() as usize;
                before &= before - 1;
                ready = ready.max(self.end[j]).max(self.end[j + 1]);
            }
            for (k, m) in op.modes.iter().enumerate() {
                let j = 2 * i + k;
                let mut start = ready;
                let mut mask = self.conflicts[j];

                while mask != 0 {
                    start = start.max(self.end[mask.trailing_zeros() as usize]);
                    mask &= mask - 1;
                }
                let end = start + m.length;

                if span >= self.best {
                    return Some(());
                }
                if end >= self.best || start > op.latest {
                    continue;
                }
                self.end[j] = end;
                self.visit(remaining ^ (1 << i), span.max(end), stop)?;
                self.end[j] = 0;
            }
        }
        Some(())
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    gates: &[Indicator],
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let c = p.objective();
    let finish = c.iter().position(|&v| v != 0.)?;

    if p.offset() != 0.
        || c[finish] * p.sense().sign() != 1.
        || c[finish + 1..].iter().any(|&v| v != 0.)
        || stop()
    {
        return None;
    }
    let mut lo = p.var_bounds().lower().to_vec();
    let mut hi = p.var_bounds().upper().to_vec();

    let mut integral = vec![false; p.num_vars()];
    let mut binary = integral.clone();

    for &j in ids {
        integral[j] = true;
        binary[j] = lo[j] >= 0. && hi[j] <= 1.;
    }
    let rules = Rules::read(p, gates, &binary)?;
    let ops = rules.operations(p, &integral, finish, stop)?;
    let conflicts = rules.conflicts(p, &ops, stop)?;
    let mut search = Search {
        ops: &ops,
        conflicts: &conflicts,
        end: [0; 24],
        best: usize::MAX,
        plan: [0; 24],
        nodes: 0,
    };
    search.visit((1 << ops.len()) - 1, 0, stop)?;
    let mut fix = |j, value| {
        lo[j] = value;
        hi[j] = value;
    };
    fix(finish, search.best as f64);

    for (i, op) in ops.iter().enumerate() {
        let k = (0..2).find(|&k| search.plan[2 * i + k] > 0)?;
        let m = op.modes[k];
        fix(op.start, (search.plan[2 * i + k] - m.length) as f64);
        fix(op.duration, m.length as f64);
        fix(m.flag, 1.);
        fix(op.modes[1 - k].flag, 0.);
    }

    complete(p, gates, &mut lo, &mut hi, stop)?;
    let point = verify(p, ids, gates, lo, 0.)?;
    (p.sense().sign() * point.objective == search.best as f64).then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn short_modes_must_conflict_at_every_possible_start() {
        let inf = f64::INFINITY;
        let mut entries = vec![];
        let mut lower = vec![];
        let mut upper = vec![];
        let mut gates = vec![];
        let mut lo = vec![0.; 27];
        let mut hi = vec![1.; 27];
        let mut cost = vec![0.; 27];
        hi[26] = 5.;
        cost[26] = 1.;
        let mut add = |terms: &[(usize, f64)], l, u| {
            let i = lower.len();
            entries.extend(terms.iter().map(|&(j, a)| (i, j, a)));
            lower.push(l);
            upper.push(u);

            i
        };

        for s in [0, 13] {
            let d = s + 1;
            lo[d] = 2.;
            hi[d] = 4.;
            add(&[(s, 1.), (d, 1.), (26, -1.)], -inf, 0.);
            add(&[(s + 2, -1.), (s + 6, -1.)], -inf, -1.);

            for (z, sign, rhs) in [(s + 2, 1., 2.), (s + 6, -1., -4.)] {
                add(&[(z, 1.), (z + 1, -1.)], -inf, 0.);
                add(&[(z + 1, 1.), (z + 2, 1.)], -inf, 1.);
                add(&[(d, sign), (z + 3, -1.)], rhs, rhs);
                hi[z + 3] = 2.;
                gates.push(Indicator {
                    row: add(&[(z + 3, 1.)], -inf, inf),
                    column: z + 2,
                    value: false,
                    lower: -inf,
                    upper: 0.,
                });
            }
            // The short mode occupies period one for either start 0 or 1.
            add(&[(s, -1.), (s + 10, -1.)], -2., -2.);
            hi[s + 10] = 2.;
            gates.push(Indicator {
                row: add(&[(s + 10, 1.)], -inf, inf),
                column: s + 11,
                value: false,
                lower: -inf,
                upper: 0.,
            });
            add(&[(s + 2, 1.), (s + 11, 1.), (s + 12, -1.)], -inf, 1.);
        }

        add(&[(12, 1.), (25, 1.)], -inf, 1.);

        let ids = (0..27).collect::<Vec<_>>();
        let mut p = Problem::minimize(
            cost,
            Csr::from_triplets(lower.len(), 27, entries).unwrap(),
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(lo.clone(), hi.clone()).unwrap(),
        )
        .unwrap();
        let solution = trial(&p, &ids, &gates, &|| false).unwrap();
        assert_eq!(solution.objective, 4.);
        assert_eq!(solution.violation, 0.);
        assert!(trial(&p, &ids[1..], &gates, &|| false).is_none());
        assert!(trial(&p, &ids, &gates, &|| true).is_none());
        // At start 2 the indicator no longer forces occupancy.
        hi[0] = 2.;
        p.set_var_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
        assert!(trial(&p, &ids, &gates, &|| false).is_none());
        gates[2].value = true;
        assert_eq!(trial(&p, &ids, &gates, &|| false).unwrap().objective, 2.);
    }
}
