//! Recover a time series from balance equations and switched quadratic
//! costs. Only the rows verified here participate in the dispatch bound.

use super::super::{Problem, Sense, rotated, seed::equality};
use super::{Cell, Fleet, Unit};

// Pricing combines costs per unit, inverse quadratic curvature, power
// and squared slopes. Leave exponent headroom for those products.
fn supported(value: f64) -> bool {
    value == 0. || (1e-24..=1e24).contains(&value.abs())
}

struct Rows<'a> {
    p: &'a Problem,
    columns: Vec<Vec<usize>>,
}

impl Rows<'_> {
    fn coefficient(&self, row: usize, column: usize) -> Option<f64> {
        let (cols, a) = self.p.constraints().row(row);
        cols.binary_search(&(column as u32)).ok().map(|k| a[k])
    }

    fn has(&self, first: usize, terms: &[(usize, f64)], rhs: f64) -> bool {
        self.columns[first].iter().any(|&r| {
            let (cols, a) = self.p.constraints().row(r);
            self.p.row_bounds().upper()[r] == rhs
                && cols.len() == terms.len()
                && terms
                    .iter()
                    .all(|&(j, v)| cols.binary_search(&(j as u32)).is_ok_and(|k| a[k] == v))
        })
    }

    fn bounds(&self, j: usize) -> (f64, f64) {
        let mut lo = self.p.var_bounds().lower()[j];
        let mut hi = self.p.var_bounds().upper()[j];

        for &r in &self.columns[j] {
            if let ([_], [1.]) = self.p.constraints().row(r) {
                lo = lo.max(self.p.row_bounds().lower()[r]);
                hi = hi.min(self.p.row_bounds().upper()[r]);
            }
        }
        (lo, hi)
    }

    fn cell(&self, gate: usize, flow: usize, epi: usize, previous: Option<usize>) -> Option<Cell> {
        let p = self.p;
        let mut capacity = None;
        let mut start = None;
        let mut charge = None;

        for &r in &self.columns[gate] {
            let (cols, _) = p.constraints().row(r);
            let rhs = p.row_bounds().upper()[r];
            let lo = p.row_bounds().lower()[r];

            if !(2..=3).contains(&cols.len()) {
                continue;
            }

            let mut other = cols
                .iter()
                .map(|&j| j as usize)
                .filter(|&j| j != gate && Some(j) != previous);
            let Some(k) = other.next() else {
                continue;
            };

            if other.next().is_some() {
                continue;
            }

            match (
                cols.len(),
                self.coefficient(r, gate)?,
                self.coefficient(r, k)?,
            ) {
                (2, -1., 1.) if equality(p, r) == Some(0.) => {
                    if self.has(flow, &[(flow, 1.), (k, -1.)], 0.) {
                        capacity = Some(k);
                    }
                }
                (2, 1., -1.) if previous.is_none() && (rhs == 0. || rhs == 1.) => {
                    start = Some((k, rhs == 1.))
                }
                (3, 1., -1.)
                    if previous.and_then(|j| self.coefficient(r, j)) == Some(-1.) && rhs == 0. =>
                {
                    start = Some((k, false))
                }
                (2, v, 1.) if previous.is_none() && v < 0. && (lo == 0. || lo == v) => {
                    if charge.is_none() || lo == 0. {
                        charge = Some((k, -v, lo));
                    }
                }
                (3, v, 1.)
                    if v < 0.
                        && previous.and_then(|j| self.coefficient(r, j)) == Some(-v)
                        && lo == 0. =>
                {
                    charge = Some((k, -v, lo))
                }
                _ => {}
            }
        }

        let (start, initial) = start?;
        let (charge, fee, rhs) = charge?;

        if rhs != 0. && !initial {
            return None;
        }

        Some(Cell {
            gate,
            flow,
            epi,
            start,
            capacity: capacity?,
            charge,
            initial,
            fee,
        })
    }

    // Nonnegative starts obey sum(recent starts) <= on and
    // sum(recent starts) + on[t-down] <= 1. Together with the transition
    // lower bound these force exactly one start on a rising edge.
    fn runs(&self, cells: &[Cell], hold: usize) -> Option<(usize, usize)> {
        let last = cells.last()?;
        let initial = cells[0].initial;
        let h = cells.len();
        let mut up = None;
        let mut down = None;

        for &r in &self.columns[last.start] {
            let (cols, a) = self.p.constraints().row(r);
            let hi = self.p.row_bounds().upper()[r];

            if cols.len() >= 2 && cols.len() <= h + 1 {
                if hi == 0.
                    && cols.contains(&(last.gate as u32))
                    && cols
                        .iter()
                        .zip(a)
                        .all(|(&j, &v)| v == if j as usize == last.gate { -1. } else { 1. })
                {
                    up = Some(cols.len() - 1);
                }

                if hi == 1. && a.iter().all(|&x| x == 1.) {
                    down = Some(cols.len() - 1);
                }
            }
        }

        let (up, down) = (up?, down?);

        for (t, c) in cells.iter().enumerate() {
            if !initial || t >= hold {
                let mut terms = vec![(c.gate, -1.)];
                terms.extend(
                    cells[(t + 1).saturating_sub(up)..=t]
                        .iter()
                        .map(|k| (k.start, 1.)),
                );

                if !self.has(c.start, &terms, 0.) {
                    return None;
                }
            }

            if initial || t >= hold {
                let mut terms: Vec<_> = cells[(t + 1).saturating_sub(down)..=t]
                    .iter()
                    .map(|k| (k.start, 1.))
                    .collect();

                if t >= down {
                    terms.push((cells[t - down].gate, 1.));
                }
                if !self.has(c.start, &terms, f64::from(t >= down || !initial)) {
                    return None;
                }
            }
        }

        Some((up, down))
    }

    fn unit(&self, cells: Vec<Cell>, low: f64, range: f64) -> Option<Unit> {
        let p = self.p;
        let c = &cells[0];
        let initial = c.initial;
        let fixed = p.objective()[c.gate];
        let linear = p.objective()[c.flow];
        let square = p.objective()[c.epi];
        let fee = c.fee;
        let mut hold = 0;

        for (t, cell) in cells.iter().enumerate() {
            let (l, h) = self.bounds(cell.gate);

            if l < 0.
                || h > 1.
                || l > h
                || p.objective()[cell.gate] != fixed
                || p.objective()[cell.flow] != linear
                || p.objective()[cell.epi] != square
                || p.objective()[cell.charge] != 1.
                || cell.fee != fee
            {
                return None;
            }
            if t == hold && l == h && l == f64::from(initial) {
                hold += 1;
            }
        }
        let (up, down) = self.runs(&cells, hold)?;
        let second = &cells[1];
        let (mut rise, mut fall) = (None, None);

        for &r in &self.columns[second.flow] {
            let (cols, _) = p.constraints().row(r);

            if p.row_bounds().upper()[r] != 0. {
                continue;
            }

            if cols.len() == 5
                && let Some(v) = self.coefficient(r, c.gate)
            {
                rise = Some(-v);
            }
            if cols.len() == 4
                && let Some(v) = self.coefficient(r, second.gate)
            {
                fall = Some(-v);
            }
        }
        let (rise, fall) = (rise?, fall?);
        let mut from = None;
        let mut to = None;

        for &r in &self.columns[c.flow] {
            if p.constraints().row(r).0.len() == 3 && self.coefficient(r, c.start) == Some(-low) {
                let gate = self.coefficient(r, c.gate);
                let flow = self.coefficient(r, c.flow)?;

                if gate == Some(low) && flow == range {
                    to = Some(p.row_bounds().upper()[r]);
                }
                if gate == Some(-fall) && flow == -range {
                    from = Some(p.row_bounds().upper()[r]);
                }
            }
        }

        let (from, to) = (from?, to?);

        if (!initial && (from != 0. || to != 0.))
            || ![low, range, rise, fall, fee, from, to]
                .into_iter()
                .all(supported)
            || (initial && (from > 0. || to < low))
            || rise <= low
            || fall <= 0.
            || square <= 0.
        {
            return None;
        }
        for pair in cells.windows(2) {
            let (a, b) = (&pair[0], &pair[1]);

            if !self.has(
                b.flow,
                &[
                    (a.gate, -rise),
                    (b.gate, low),
                    (b.start, -low),
                    (a.flow, -range),
                    (b.flow, range),
                ],
                0.,
            ) || !self.has(
                b.flow,
                &[
                    (b.gate, -fall),
                    (b.start, -low),
                    (a.flow, range),
                    (b.flow, -range),
                ],
                0.,
            ) {
                return None;
            }
        }

        Some(Unit {
            cells,
            low,
            range,
            fixed,
            linear,
            square,
            fee,
            initial,
            hold,
            up,
            down,
            rise: rise - low,
            fall,
            from: -from,
            to: to - low,
        })
    }
}

pub(super) fn detect(p: &Problem, ints: &[usize]) -> Option<Fleet> {
    let n = ints.len();

    if p.sense() != Sense::Minimize
        || n != p.cones().len()
        || !(2..=16384).contains(&n)
        || p.num_vars() != 6 * n
        || p.objective().iter().any(|&v| v < 0. || !supported(v))
    {
        return None;
    }
    let mut gate = vec![false; p.num_vars()];

    for &j in ints {
        gate[j] = true;
    }

    let mut parts = vec![None; p.num_vars()];

    for c in p.cones() {
        let (mut j, mut k, t, a) = rotated(p, c)?;

        if !gate[j] {
            std::mem::swap(&mut j, &mut k);
        }
        if a != std::f64::consts::SQRT_2
            || !gate[j]
            || gate[k]
            || gate[t]
            || parts[j].replace((t, k)).is_some()
        {
            return None;
        }
    }

    let mut rows = Rows {
        p,
        columns: vec![vec![]; p.num_vars()],
    };

    let mut balances = Vec::new();

    let mut next = vec![None; p.num_vars()];
    let mut first = gate.clone();

    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);

        for &j in cols {
            rows.columns[j as usize].push(r);
        }

        if cols.len() >= 2 && a.iter().all(|&v| v > 0.) && equality(p, r).is_some() {
            balances.push(r);
        }

        // The transition gate[t] - gate[t-1] - start[t] <= 0 links
        // periods even when neither the rows nor the columns are ordered.
        if cols.len() == 3 && p.row_bounds().upper()[r] == 0. {
            let mut terms = std::array::from_fn::<_, 3, _>(|i| {
                let j = cols[i] as usize;
                (gate[j], a[i], j)
            });
            terms.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));

            if let [(false, -1., _), (true, -1., before), (true, 1., after)] = terms {
                if next[before].replace(after).is_some_and(|j| j != after) {
                    return None;
                }
                first[after] = false;
            }
        }
    }

    let h = balances.len();

    if !(2..=48).contains(&h) || !n.is_multiple_of(h) || n / h > 256 {
        return None;
    }

    let count = n / h;

    let mut balance = vec![None; p.num_vars()];

    for &r in &balances {
        let (cols, _) = p.constraints().row(r);
        let load = equality(p, r)?;

        if cols.len() != count * 2 || load <= 0. || !supported(load) {
            return None;
        }
        for &j in cols {
            let j = j as usize;

            if gate[j] && balance[j].replace(r).is_some() {
                return None;
            }
        }
    }

    let mut used = vec![false; p.num_vars()];
    let mut units = Vec::new();

    let mut timeline = vec![None; h];

    for (i, &root) in first.iter().enumerate() {
        if !root {
            continue;
        }

        let mut current = Some(i);
        let mut cells = Vec::new();
        let mut previous = None;
        let mut size = None;

        for period in &mut timeline {
            let j = current?;
            let r = balance[j]?;
            let (flow, epi) = parts[j]?;
            let level = (rows.coefficient(r, j)?, rows.coefficient(r, flow)?);

            if period.replace(r).is_some_and(|row| row != r) || size.is_some_and(|s| s != level) {
                return None;
            }
            size = Some(level);
            let cell = rows.cell(j, flow, epi, previous)?;

            for k in [j, flow, epi, cell.start, cell.charge, cell.capacity] {
                if std::mem::replace(&mut used[k], true)
                    || (k != j && p.var_bounds().lower()[k] < 0.)
                {
                    return None;
                }
            }
            cells.push(cell);
            previous = Some(j);
            current = next[j];
        }

        if current.is_some() {
            return None;
        }

        let (low, range) = size?;
        units.push(rows.unit(cells, low, range)?);
    }

    if units.len() != count {
        return None;
    }

    // Identify each generator by the rows of its first startup.
    // Renumbering variables then preserves the order of the
    // price sums, exchanges and repair sweeps.
    units.sort_unstable_by(|a, b| {
        rows.columns[a.cells[0].start].cmp(&rows.columns[b.cells[0].start])
    });

    let demand = timeline
        .into_iter()
        .map(|r| equality(p, r?))
        .collect::<Option<_>>()?;

    Some(Fleet { units, demand })
}
