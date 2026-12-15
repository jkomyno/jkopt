//! A one-hot successor can select a cell with the same label.
//! Try disjoint paths between fixed labels in row-major order.
//! Geometry only suggests a point. Every original row must accept it.

use super::{Incumbent, Indicator, Problem, verify};

struct Grid {
    neighbors: Vec<Vec<usize>>,
    used: Vec<bool>,
    next: Vec<usize>,
    budget: usize,
}

impl Grid {
    fn new(n: usize, width: usize) -> Self {
        let mut neighbors = vec![Vec::new(); n + 1];

        for (i, row) in neighbors.iter_mut().enumerate().skip(1) {
            for j in 1..=n {
                if i.abs_diff(j) == width
                    || (i.abs_diff(j) == 1 && (i - 1) / width == (j - 1) / width)
                {
                    row.push(j);
                }
            }
        }

        Self {
            neighbors,
            used: vec![false; n + 1],
            next: vec![0; n + 1],
            budget: 50_000,
        }
    }

    fn reachable_count(&self, a: usize, b: usize) -> Option<usize> {
        let mut queue = [0; 128];
        let mut seen = 1_u128 << a;
        queue[0] = a;
        let mut len = 1;
        let mut k = 0;

        while k < len {
            let i = queue[k];
            k += 1;

            if i == b {
                return Some(len);
            }
            for &j in &self.neighbors[i] {
                if (!self.used[j] || j == b) && seen & (1_u128 << j) == 0 {
                    seen |= 1_u128 << j;
                    queue[len] = j;
                    len += 1;
                }
            }
        }
        None
    }

    fn route(&mut self, pairs: &mut [(usize, usize)], stop: &impl Fn() -> bool) -> bool {
        if self.budget == 0 || stop() {
            return false;
        }
        self.budget -= 1;
        let mut choice = None;

        for (k, &(i, t)) in pairs.iter().enumerate() {
            if i == t {
                continue;
            }
            let Some(reached) = self.reachable_count(i, t) else {
                return false;
            };

            let degree = self.neighbors[i]
                .iter()
                .filter(|&&j| !self.used[j] || j == t)
                .count();

            let key = (degree, reached, i, t, k);

            if choice.is_none_or(|v| key < v) {
                choice = Some(key);
            }
        }

        let Some((_, _, i, t, k)) = choice else {
            return true;
        };

        for h in 0..self.neighbors[i].len() {
            let j = self.neighbors[i][h];

            if self.used[j] && j != t {
                continue;
            }
            self.next[i] = j;
            self.used[j] = true;
            pairs[k].0 = j;

            if self.route(pairs, stop) {
                return true;
            }
            self.used[j] = j == t;
            self.next[i] = 0;
            pairs[k].0 = i;
        }
        false
    }
}

fn root(parent: &mut [usize], mut j: usize) -> usize {
    while parent[j] != j {
        parent[j] = parent[parent[j]];
        j = parent[j];
    }
    j
}

pub(in crate::pdlp::milp) fn trial(
    p: &Problem,
    ids: &[usize],
    gates: &[Indicator],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if p.num_vars() > 100_000
        || p.num_rows() > 100_000
        || p.constraints().nnz() > 500_000
        || p.objective().iter().any(|&c| c != 0.)
        || stop()
    {
        return None;
    }

    // Keep every integer activity within exact binary64 range.
    if p.var_bounds()
        .lower()
        .iter()
        .chain(p.var_bounds().upper())
        .any(|v| v.abs() > 1e4 || v.fract() != 0.)
        || p.constraints()
            .values()
            .iter()
            .any(|v| v.abs() > 1e5 || v.fract() != 0.)
    {
        return None;
    }
    let n = p.num_vars();
    let rows = p.row_bounds();
    let mut parent: Vec<_> = (0..n).collect();

    let mut links = vec![None; n];

    let mut index = vec![0; n];
    let mut groups = Vec::new();

    for gate in gates {
        let (cols, v) = p.constraints().row(gate.row);

        if gate.value && gate.lower == 0. && gate.upper == 0. && cols.len() == 2 && v[0] == -v[1] {
            links[gate.column] = Some([cols[0] as usize, cols[1] as usize]);
        }
    }

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, v) = p.constraints().row(i);
        let b = rows.lower()[i];

        if b != rows.upper()[i] {
            continue;
        }

        if b == 0. && cols.len() == 2 && v[0] == -v[1] {
            let j = root(&mut parent, cols[0] as usize);
            let k = root(&mut parent, cols[1] as usize);
            parent[j.max(k)] = j.min(k);
        } else if (5..=128).contains(&cols.len()) {
            if b == 1.
                && v.iter().all(|&x| x == 1.)
                && cols.iter().all(|&j| links[j as usize].is_some())
            {
                groups.push(cols);
            } else if b == 0. && v.contains(&-1.) && v.contains(&((cols.len() - 1) as f64)) {
                for (&j, &x) in cols.iter().zip(v) {
                    if x > 0. && x.fract() == 0. {
                        index[j as usize] = x as usize;
                    }
                }
            }
        }
    }

    let size = groups.first()?.len() - 1;
    let width = size.isqrt();

    if width * width != size || groups.len() >= size || groups.len() < size / 2 {
        return None;
    }

    let mut fixed = vec![None; n];

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, v) = p.constraints().row(i);

        if cols.len() == 1 && rows.lower()[i] == rows.upper()[i] {
            fixed[root(&mut parent, cols[0] as usize)] = Some(rows.lower()[i] / v[0]);
        }
    }

    let mut cells: Vec<Option<usize>> = vec![None; size + 1];
    let mut sources = Vec::new();

    for &group in &groups {
        if group.len() != size + 1 {
            return None;
        }

        let first = links[group[0] as usize]?.map(|j| root(&mut parent, j));
        let source = first.into_iter().find(|&j| {
            group.iter().all(|&z| {
                links[z as usize]
                    .is_some_and(|pair| pair.iter().any(|&k| root(&mut parent, k) == j))
            })
        })?;
        sources.push(source);
    }

    for (&group, &source) in groups.iter().zip(&sources) {
        let mut seen = vec![false; size + 1];

        for &z in group {
            let k = index[z as usize];

            if std::mem::replace(seen.get_mut(k)?, true) {
                return None;
            }

            let [a, b] = links[z as usize]?.map(|j| root(&mut parent, j));
            let dest = if a == source { b } else { a };

            // Some groups use copies of fixed labels. Prefer a column
            // that also appears as the source of a successor choice.
            if let Some(old) = cells[k] {
                if old != dest && (fixed[old].is_none() || fixed[old] != fixed[dest]) {
                    return None;
                }
                if sources.contains(&old) {
                    continue;
                }
            }
            cells[k] = Some(dest);
        }
    }

    let mut grid = Grid::new(size, width);
    let mut pairs = Vec::new();

    for i in 1..=size {
        let cell = cells[i]?;

        if sources.contains(&cell) {
            continue;
        }
        let label = fixed[cell]?;
        let from = (1..=size)
            .find(|&j| cells[j].is_some_and(|x| sources.contains(&x) && fixed[x] == Some(label)))?;

        if grid.used[from] {
            return None;
        }
        grid.used[from] = true;
        grid.used[i] = true;
        pairs.push((from, i));
    }

    if !grid.route(&mut pairs, &stop) {
        return None;
    }

    let mut lo = p.var_bounds().lower().to_vec();
    let mut hi = p.var_bounds().upper().to_vec();

    for (group, source) in groups.iter().zip(sources) {
        let i = cells.iter().position(|&x| x == Some(source))?;

        for &j in *group {
            let j = j as usize;
            lo[j] = f64::from(index[j] == grid.next[i]);
            hi[j] = lo[j];
        }
    }

    complete(p, gates, &mut lo, &mut hi, stop)?;
    verify(p, ids, gates, lo, 0.)
}

// Try integer values even for auxiliary continuous columns. Rounding
// here affects only the proposed point, never a node's actual box.
fn complete(
    p: &Problem,
    gates: &[Indicator],
    lo: &mut [f64],
    hi: &mut [f64],
    stop: impl Fn() -> bool,
) -> Option<()> {
    let rows = p.row_bounds();

    for _ in 0..64 {
        let mut changed = false;
        let plain = (0..p.num_rows()).map(|i| (i, rows.lower()[i], rows.upper()[i], None));
        let conditional = gates.iter().map(|g| {
            (
                g.row,
                g.lower,
                g.upper,
                Some((g.column, f64::from(g.value))),
            )
        });

        for (i, l, u, gate) in plain.chain(conditional) {
            if i % 256 == 0 && stop() {
                return None;
            }
            let (cols, v) = p.constraints().row(i);

            for (sign, b) in [(1., u), (-1., -l)] {
                if !b.is_finite() {
                    continue;
                }
                let mut slack = b;

                for (&j, &a) in cols.iter().zip(v) {
                    let j = j as usize;
                    let c = sign * a;
                    slack -= c * if c > 0. { lo[j] } else { hi[j] };
                }
                if let Some((z, on)) = gate {
                    if lo[z] != hi[z] {
                        if slack < 0. {
                            lo[z] = 1. - on;
                            hi[z] = 1. - on;
                            changed = true;
                        }

                        continue;
                    }
                    if lo[z] != on {
                        continue;
                    }
                }

                if slack < 0. {
                    return None;
                }

                for (&j, &a) in cols.iter().zip(v) {
                    let j = j as usize;
                    let c = sign * a;
                    let width = (slack / c.abs()).floor();

                    if hi[j] - lo[j] > width {
                        if c > 0. {
                            hi[j] = lo[j] + width;
                        } else {
                            lo[j] = hi[j] - width;
                        }

                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }

    lo.iter().all(|v| v.is_finite()).then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp_with_indicators};

    #[test]
    fn paired_labels_route_on_a_square_and_obey_zero_switches() {
        // Four cells with labels 1,1,2,2. Each left cell chooses a
        // successor from a copy of the labels or the idle entry.
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut add = |terms: Vec<(usize, f64)>, l: f64, h: f64| {
            let i = lo.len();
            lo.push(l);
            hi.push(h);
            entries.extend(terms.into_iter().map(|(j, c)| (i, j, c)));

            i
        };

        for (j, v) in [0., 1., 1., 2., 2., 1., 2.].into_iter().enumerate() {
            add(vec![(j, 1.)], v, v);
        }

        let mut gates = Vec::new();

        for g in 0..2 {
            let z = 7 + 5 * g;
            add((z..z + 5).map(|j| (j, 1.)).collect(), 1., 1.);
            let mut weighted = vec![(17 + g, -1.)];

            for k in 0..5 {
                if k > 0 {
                    weighted.push((z + k, k as f64));
                }
                let target = if k == 1 + 2 * g { 5 + g } else { k };
                let row = add(
                    vec![(1 + 2 * g, 1.), (target, -1.)],
                    f64::NEG_INFINITY,
                    f64::INFINITY,
                );
                gates.push(Indicator {
                    row,
                    column: z + k,
                    value: true,
                    lower: 0.,
                    upper: 0.,
                });
            }

            add(weighted, 0., 0.);
        }

        let extra = add(vec![(17, 1.)], f64::NEG_INFINITY, f64::INFINITY);
        let mut upper = vec![1.; 19];
        upper[..7].fill(2.);
        upper[17..].fill(4.);
        let p = Problem::minimize(
            vec![0.; 19],
            Csr::from_triplets(lo.len(), 19, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 19], upper).unwrap(),
        )
        .unwrap()
        .with_offset(7.)
        .unwrap();

        let ids = (7..17).collect::<Vec<_>>();
        let answer = solve_milp_with_indicators(&p, &ids, &gates, Settings::default(), 1).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        assert_eq!(answer.best_bound, Some(7.));
        assert_eq!(answer.nodes, 0);
        assert_eq!(answer.incumbent.unwrap().x[17..], [2., 4.]);
        gates.push(Indicator {
            row: extra,
            column: 7,
            value: false,
            lower: 0.,
            upper: 0.,
        });
        assert!(trial(&p, &ids, &gates, || false).is_none());
    }

    #[test]
    fn crossing_paths_cannot_share_the_center() {
        let mut grid = Grid::new(9, 3);

        for i in [2, 4, 6, 8] {
            grid.used[i] = true;
        }
        assert!(!grid.route(&mut [(2, 8), (4, 6)], &|| false));
    }
}
