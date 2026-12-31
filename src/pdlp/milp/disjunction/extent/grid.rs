//! Search a coarse set of coordinates for a feasible upper bound.
//! Infer blocks from the groups that use each coordinate. With at most
//! two blocks per group, a choice in one block filters the other by AND.

use super::{AXES, Axis, Extent, Group, Incumbent, Problem, WIDTH, candidate, units};

#[derive(Clone, Copy)]
struct Cell {
    position: [f64; 2],
    cost: f64,
}

struct Grid {
    blocks: usize,
    slot: [usize; AXES],
    start: [usize; AXES + 1],
    cells: Vec<Cell>,
    compatible: Vec<u128>,
}

fn step(m: &Extent) -> f64 {
    let mut values = Vec::with_capacity(m.axes.len() * 3);

    for v in &m.axes {
        values.extend([v.lo, v.hi, v.tail].into_iter().filter(|x| x.is_finite()));
    }

    // Ordinary difference rows can reveal fractional separations
    // even when all upper bounds and finish offsets are whole units.
    let before = values.len();

    for f in &m.faces {
        let mut terms = f.a.iter().copied().filter(|&v| v != 0.);

        if let Some(a) = terms.next()
            && terms.next() == Some(-a)
            && terms.next().is_none()
            && let Some(d) = units::quotient(f.rhs, a)
        {
            values.push(d);
        } else {
            values.truncate(before);
            break;
        }
    }

    units::divisor(&values, 0., 0.)
}

fn choice(m: &Extent, g: &Group, at: [f64; WIDTH]) -> Option<usize> {
    g.arms.clone().find(|&k| {
        m.faces[m.arms[k].faces.clone()]
            .iter()
            .all(|face| face.a.iter().zip(at).map(|(a, x)| a * x).sum::<f64>() >= face.rhs)
    })
}

impl Grid {
    fn new(m: &Extent) -> Self {
        let mut incident = [0_u128; AXES];

        for (t, g) in m.groups.iter().enumerate() {
            for &j in &g.axes[..g.support.count_ones() as usize] {
                incident[j] |= 1 << t;
            }
        }

        let mut slot = [usize::MAX; AXES];
        let mut blocks = 0;

        for i in 0..m.axes.len() {
            if slot[i] != usize::MAX {
                continue;
            }
            slot[i] = 2 * blocks;

            // Keep individual axes for line models. A second coordinate
            // with the same neighbors is often a different bounded axis.
            if let Some(j) = (i + 1..m.axes.len()).find(|&j| {
                slot[j] == usize::MAX
                    && incident[i] == incident[j]
                    && m.axes[i].hi.is_finite() != m.axes[j].hi.is_finite()
            }) {
                slot[j] = 2 * blocks + 1;
            }

            blocks += 1;
        }

        Self {
            blocks,
            slot,
            start: [0; AXES + 1],
            cells: Vec::new(),
            compatible: Vec::new(),
        }
    }

    fn fill(&mut self, m: &Extent, peak: f64, step: f64) -> Option<[u128; AXES]> {
        let mut possible = [0; AXES];

        self.cells.clear();
        let size = |v: Axis| {
            let span = v.hi.min(peak - v.tail) - v.lo;

            if span < 0. || span / step >= 128. {
                return None;
            }
            Some((span / step) as usize + 1)
        };

        for (block, mask) in possible.iter_mut().enumerate().take(self.blocks) {
            let mut vars = m
                .axes
                .iter()
                .enumerate()
                .filter(|(j, _)| self.slot[*j] / 2 == block);
            let (_, &first) = vars.next()?;
            let second = vars.next().map(|(_, &v)| v);
            let nx = size(first)?;
            let ny = if let Some(v) = second { size(v)? } else { 1 };

            if nx * ny > 128 {
                return None;
            }

            *mask = u128::MAX >> (128 - nx * ny);

            for i in 0..nx {
                let x = first.lo + step * i as f64;

                for k in 0..ny {
                    let y = second.map_or(0., |v| v.lo + step * k as f64);
                    let cost = x * first.cost + second.map_or(0., |v| y * v.cost);
                    self.cells.push(Cell {
                        position: [x, y],
                        cost,
                    });
                }
            }

            self.cells[self.start[block]..].sort_unstable_by(|a, b| a.cost.total_cmp(&b.cost));
            self.start[block + 1] = self.cells.len();
        }
        self.compatible.clear();
        self.compatible
            .resize(self.cells.len() * self.blocks, u128::MAX);

        Some(possible)
    }

    fn filter(
        &mut self,
        m: &Extent,
        g: &Group,
        possible: &mut [u128; AXES],
        work: &mut usize,
    ) -> Option<()> {
        let mut index = [0; WIDTH];
        let a = self.slot[g.axes[0]] / 2;
        let mut b = a;

        for (k, &j) in g.axes[..g.support.count_ones() as usize].iter().enumerate() {
            let at = self.slot[j];

            if at / 2 == a {
                index[k] = at % 2;
            } else {
                if b != a && b != at / 2 {
                    return None;
                }
                b = at / 2;
                index[k] = 2 + at % 2;
            }
        }

        let nx = self.start[a + 1] - self.start[a];
        let ny = self.start[b + 1] - self.start[b];
        *work = work.checked_sub(nx * if a == b { 1 } else { ny })?;

        for i in 0..nx {
            let u = self.start[a] + i;
            let [x, y] = self.cells[u].position;

            if a == b {
                if choice(m, g, index.map(|k| [x, y][k])).is_none() {
                    possible[a] &= !(1 << i);
                }

                continue;
            }

            for j in 0..ny {
                let v = self.start[b] + j;
                let [z, w] = self.cells[v].position;

                if choice(m, g, index.map(|k| [x, y, z, w][k])).is_none() {
                    self.compatible[u * self.blocks + b] &= !(1 << j);
                    self.compatible[v * self.blocks + a] &= !(1 << i);
                }
            }
        }
        Some(())
    }
}

struct Search<'a> {
    grid: &'a Grid,
    cost: f64,
    selected: [usize; AXES],
    best: [usize; AXES],
    remaining: usize,
}

impl Search<'_> {
    fn visit(&mut self, free: u32, allow: &[u128; AXES], cost: f64, stop: &impl Fn() -> bool) {
        if free == 0 {
            if cost < self.cost {
                self.cost = cost;
                self.best = self.selected;
            }

            return;
        }
        if self.remaining == 0 || stop() {
            self.remaining = 0;
            return;
        }
        self.remaining -= 1;
        let g = self.grid;
        let mut lower = cost;
        let mut first = 0;
        let mut size = u32::MAX;
        let mut todo = free;

        while todo != 0 {
            let k = todo.trailing_zeros() as usize;
            todo &= todo - 1;
            let options = allow[k];

            if options == 0 {
                return;
            }
            lower += g.cells[g.start[k] + options.trailing_zeros() as usize].cost;

            if options.count_ones() < size {
                size = options.count_ones();
                first = k;
            }
        }
        if lower >= self.cost {
            return;
        }

        let rest = free & !(1 << first);
        let mut choices = allow[first];

        while choices != 0 && self.remaining > 0 {
            let i = g.start[first] + choices.trailing_zeros() as usize;
            choices &= choices - 1;
            self.selected[first] = i;

            let mut next = *allow;
            let mut update = rest;

            while update != 0 {
                let j = update.trailing_zeros() as usize;
                update &= update - 1;
                next[j] &= g.compatible[i * g.blocks + j];
            }
            self.visit(rest, &next, cost + g.cells[i].cost, stop);
        }
    }

    fn point(&self, m: &Extent, p: &Problem, ids: &[usize]) -> Option<Incumbent> {
        if !self.cost.is_finite() {
            return None;
        }

        let mut x = p.var_bounds().lower().to_vec();
        let mut peak = m.peak.lo;

        for (j, v) in m.axes.iter().enumerate() {
            let at = self.grid.slot[j];
            x[v.column] = self.grid.cells[self.best[at / 2]].position[at % 2];
            peak = peak.max(x[v.column] + v.tail);
        }
        x[m.peak.column] = peak;

        for arm in &m.arms {
            x[arm.switch] = arm.off;
        }

        for g in &m.groups {
            let k = choice(m, g, g.axes.map(|j| x[m.axes[j].column]))?;
            let arm = &m.arms[k];
            x[arm.switch] = arm.on;
        }

        // Recompute the price and check even the inactive faces on
        // the input matrix. No approximate grid test is a certificate.
        candidate(p, x, ids, 0.)
    }
}

pub(super) fn find(
    m: &Extent,
    p: &Problem,
    ids: &[usize],
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let step = step(m);

    if !step.is_finite() || step <= 0. {
        return None;
    }

    let mut grid = Grid::new(m);
    let mut budget = 1 << 20;
    let mut remaining = 1 << 15;
    let start = m.axes.iter().fold(m.peak.lo, |x, v| x.max(v.lo + v.tail));
    let floor = m.axes.iter().map(|v| v.cost * v.lo).sum::<f64>();
    let mut best = f64::INFINITY;
    let mut point = None;

    for k in 0..64 {
        let peak = start + f64::from(k) * step;

        if peak * m.peak.cost + floor >= best || remaining == 0 || stop() {
            break;
        }
        let Some(mut possible) = grid.fill(m, peak, step) else {
            break;
        };

        for g in &m.groups {
            if stop() || grid.filter(m, g, &mut possible, &mut budget).is_none() {
                return point;
            }
        }
        let mut search = Search {
            grid: &grid,
            cost: f64::INFINITY,
            selected: [0; AXES],
            best: [0; AXES],
            remaining,
        };
        search.visit(u32::MAX >> (32 - grid.blocks), &possible, 0., stop);
        remaining = search.remaining;

        if let Some(next) = search.point(m, p, ids) {
            let cost = next.x[m.peak.column] * m.peak.cost + search.cost;

            if cost < best {
                best = cost;
                point = Some(next);
            }
        }
    }
    point
}
