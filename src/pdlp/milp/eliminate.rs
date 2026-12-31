//! Eliminate small groups of integer decisions with at most two
//! remaining neighbors. Continuous leaves with integral affine bounds
//! can be minimized at an endpoint before the integer search.

use super::{
    Incumbent, Problem, candidate,
    reduce::exact,
    rounding::{product, sum},
    units,
};

#[cfg(test)]
mod tests;

const MAX: usize = 128;
const ROWS: usize = 512;
// Every selected coordinate and price has magnitude at most 2^20.
// The subproblems grouped under a decision are disjoint, so even the
// sum over all 128 variables fits exactly in 47 magnitude bits.
const LIMIT: f64 = (1 << 20) as f64;
const INF: i64 = 1 << 60;
const CACHE: usize = 1024;
const WORK: usize = 1 << 20;
const CELLS: usize = 1 << 16;

type Point = [i64; MAX + 1];

fn members(mut set: u128) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if set == 0 {
            return None;
        }
        let j = set.trailing_zeros() as usize;
        set &= set - 1;
        Some(j)
    })
}

#[derive(Clone, Copy)]
struct Step {
    // Missing neighbors use a fixed zero coordinate at MAX.
    near: [u8; 2],
    // A table is optional. Its index contains only the two neighbors.
    begin: usize,
    // Earlier decisions whose conditional minima are needed here.
    inputs: u128,
    first: u16,
    effort: u16,
}

impl Step {
    const EMPTY: Self = Self {
        near: [MAX as u8; 2],
        begin: usize::MAX,
        inputs: 0,
        first: u16::MAX,
        effort: 1,
    };

    fn neighbors(&self) -> [usize; 2] {
        self.near.map(usize::from)
    }
}

struct Search<'a> {
    x: Point,
    memo: &'a mut [i64],
    left: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    fn charge(&mut self, cost: usize) -> Option<()> {
        let before = self.left;
        self.left = self.left.checked_sub(cost)?;
        (before / 4096 == self.left / 4096 || !(self.stop)()).then_some(())
    }
}

// A row after scheduling. The two coefficients refer to the same
// neighbors as the step. Missing terms have zero coefficient.
#[derive(Clone, Copy)]
struct Band {
    low: i32,
    high: i32,
    pivot: i32,
    weight: [i32; 2],
    next: u16,
}

impl Band {
    const EMPTY: Self = Self {
        low: 0,
        high: 0,
        pivot: 0,
        weight: [0; 2],
        next: 0,
    };
}

struct Plan<'a> {
    p: &'a Problem,
    cost: [i64; MAX],
    tick: f64,
    base: f64,
    lo: [f64; MAX + 1],
    hi: [f64; MAX + 1],
    width: [usize; MAX + 1],
    continuous: u128,
    band: [Band; ROWS],
    order: [usize; MAX],
    step: [Step; MAX],
    size: usize,
    ceiling: i64,
}

fn small(v: f64) -> bool {
    v.abs() <= LIMIT && v.fract() == 0.
}

impl<'a> Plan<'a> {
    // Keep the large arrays in their final location while preparing the
    // order. Returning a populated plan in an Option can copy it twice.
    fn new(p: &'a Problem) -> Self {
        Self {
            p,
            cost: [0; MAX],
            tick: 1.,
            base: 0.,
            lo: [0.; MAX + 1],
            hi: [0.; MAX + 1],
            width: [0; MAX + 1],
            continuous: 0,
            band: [Band::EMPTY; ROWS],
            order: [0; MAX],
            step: [Step::EMPTY; MAX],
            size: 0,
            ceiling: INF,
        }
    }

    fn prepare(&mut self, ids: &[usize]) -> Option<()> {
        let p = self.p;
        let n = p.num_vars();
        let all = u128::MAX >> (MAX - n);
        self.continuous = all;
        self.width[MAX] = 1;

        for &j in ids {
            self.continuous &= !(1 << j);
        }

        self.tick = units::price_tick(p)?;
        self.base = p.offset() / self.tick;

        if self.base.abs() > (1_u64 << 47) as f64 {
            return None;
        }

        for (price, &v) in self.cost.iter_mut().zip(p.objective()) {
            let v = v / self.tick;

            if !small(v) {
                return None;
            }

            *price = (p.sense().sign() * v) as i64;
        }
        let vars = p.var_bounds();
        self.lo[..n].copy_from_slice(vars.lower());
        self.hi[..n].copy_from_slice(vars.upper());

        // A fixed continuous column can participate in any balance.
        let bounds = p.row_bounds();

        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);

            if cols.len() == 1 {
                let j = cols[0] as usize;
                let (l, h) = (bounds.lower()[i], bounds.upper()[i]);
                let (l, h) = if a[0] > 0. { (l, h) } else { (-h, -l) };

                if let Some(v) = units::quotient(l, a[0].abs()) {
                    self.lo[j] = self.lo[j].max(v);
                }

                if let Some(v) = units::quotient(h, a[0].abs()) {
                    self.hi[j] = self.hi[j].min(v);
                }
            }
        }

        for j in 0..n {
            if self.lo[j] == self.hi[j] && small(self.lo[j]) {
                self.continuous &= !(1 << j);
            }

            if self.continuous & (1 << j) != 0 {
                if [self.lo[j], self.hi[j]]
                    .iter()
                    .any(|&v| v.is_finite() && !small(v))
                {
                    return None;
                }
            } else {
                self.lo[j] = self.lo[j].ceil();
                self.hi[j] = self.hi[j].floor();
                let width = self.hi[j] - self.lo[j];

                if !small(self.lo[j]) || !small(self.hi[j]) || !(0.0..=127.).contains(&width) {
                    return None;
                }
                self.width[j] = width as usize + 1;

                // Fixed charges can differ between a cutoff and the
                // objective. Keep only the variable part in the table.
                if width == 0. {
                    self.base += p.sense().sign() * self.cost[j] as f64 * self.lo[j];
                    self.cost[j] = 0;
                }
            }
        }

        // Each nonfixed continuous column must be alone among the real
        // variables on its rows. With integer neighbors, exact division
        // makes every finite endpoint integral. This is what permits
        // rounding the final interval even for a continuous pivot.
        let mut graph = [0u128; MAX];

        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);

            if cols.is_empty() {
                return None;
            }

            if cols.len() > 3 {
                let ceiling = self
                    .cap(i, cols, a)
                    .or_else(|| self.shifted_cap(i, cols, a))?;
                self.ceiling = self.ceiling.min(ceiling);
                continue;
            }

            let mask = cols.iter().fold(0u128, |m, &j| m | (1 << j));
            let free = mask & self.continuous;

            if free.count_ones() > 1 {
                return None;
            }

            for &j in cols {
                graph[j as usize] |= mask ^ (1 << j);
            }
        }

        self.schedule(graph, all)
    }

    // A row proportional to the objective supplies a global cutoff.
    // The opposite side still has to hold at the reconstructed point.
    fn cap(&self, i: usize, cols: &[u32], a: &[f64]) -> Option<i64> {
        let (&first, &v) = cols
            .iter()
            .zip(a)
            .find(|&(&j, _)| self.width[j as usize] != 1)?;
        let d = units::quotient(v, self.cost[first as usize] as f64)?;

        if d == 0. {
            return None;
        }

        let bounds = self.p.row_bounds();
        let mut u = if d > 0. {
            bounds.upper()[i]
        } else {
            -bounds.lower()[i]
        };

        let mut seen = 0;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if self.width[j] == 1 {
                if u.is_finite() {
                    let value = exact(product(v, self.lo[j]))?;
                    u = exact(sum(u, -d.signum() * value))?;
                }
            } else if self.cost[j] != 0 && units::quotient(v, d)? == self.cost[j] as f64 {
                seen += 1;
            } else {
                return None;
            }
        }

        if seen != self.cost.iter().filter(|&&c| c != 0).count() {
            return None;
        }

        if u.is_infinite() {
            return Some(INF);
        }

        Some(units::quotient(u, d.abs())?.floor() as i64)
    }

    // A dense budget may charge the same activity in different
    // coordinates. Prove a = d * cost + w * A on the unfixed
    // columns, using only small equality rows of A. A variable
    // outside all such rows determines d. A variable in just
    // one remaining row determines the next entry of w.
    fn shifted_cap(&self, i: usize, cols: &[u32], a: &[f64]) -> Option<i64> {
        let rows = self.p.row_bounds();
        let matrix = self.p.constraints();
        let mut degree = [0u16; MAX];
        let mut index = [0u16; MAX];

        for k in 0..self.p.num_rows() {
            if rows.lower()[k] != rows.upper()[k] {
                continue;
            }
            let col = matrix.row(k).0;

            if col.len() > 3 {
                continue;
            }
            for &j in col {
                let j = j as usize;
                degree[j] += 1;
                index[j] ^= k as u16;
            }
        }

        let (&first, &v) = cols.iter().zip(a).find(|&(&j, _)| {
            let j = j as usize;
            self.cost[j] != 0 && degree[j] == 0
        })?;
        let d = units::quotient(v, self.cost[first as usize] as f64)?;
        let mut rhs = if d > 0. {
            rows.upper()[i]
        } else {
            rows.lower()[i]
        };

        if !rhs.is_finite() || d == 0. {
            return None;
        }

        let mut leaves = 0u128;
        let mut diff = [0.; MAX];

        for (&j, &v) in cols.iter().zip(a) {
            diff[j as usize] = v;
        }

        let sub = |v, w, a| exact(sum(v, -exact(product(w, a))?));

        for (j, v) in diff.iter_mut().enumerate().take(self.p.num_vars()) {
            *v = sub(*v, d, self.cost[j] as f64)?;

            if self.width[j] != 1 {
                if degree[j] == 0 && *v != 0. {
                    return None;
                }
                if degree[j] == 1 {
                    leaves |= 1 << j;
                }
            }
        }

        // XORing the indices recovers the last remaining row
        // without allocating a column adjacency list.
        while leaves != 0 {
            let j = leaves.trailing_zeros() as usize;
            let k = index[j] as usize;
            let (col, coef) = matrix.row(k);
            let pivot = col.iter().position(|&id| id as usize == j)?;
            let w = units::quotient(diff[j], coef[pivot])?;
            rhs = sub(rhs, w, rows.lower()[k])?;

            for (&id, &v) in col.iter().zip(coef) {
                let id = id as usize;
                diff[id] = sub(diff[id], w, v)?;
                index[id] ^= k as u16;
                degree[id] -= 1;

                if degree[id] == 0 {
                    leaves &= !(1 << id);
                } else if degree[id] == 1 && self.width[id] != 1 {
                    leaves |= 1 << id;
                }
            }
        }

        for (j, &v) in diff.iter().enumerate().take(self.p.num_vars()) {
            if v != 0. {
                if self.width[j] != 1 {
                    return None;
                }
                rhs = sub(rhs, v, self.lo[j])?;
            }
        }
        Some(units::quotient(rhs, d)?.floor() as i64)
    }

    // Remove continuous leaves first. Removing a variable joins its
    // remaining neighbors because its minimum can couple both of them.
    fn schedule(&mut self, mut graph: [u128; MAX], mut alive: u128) -> Option<()> {
        let mut rank = [0; MAX];

        for t in 0..self.p.num_vars() {
            let leaves = alive & self.continuous;
            let left = if leaves != 0 { leaves } else { alive };
            let j = members(left).min_by_key(|&j| graph[j].count_ones())?;

            if graph[j].count_ones() > 2 {
                return None;
            }
            self.order[t] = j;
            rank[j] = t;
            alive ^= 1 << j;
            let step = &mut self.step[j];

            for (s, k) in members(graph[j]).enumerate() {
                step.near[s] = k as u8;

                graph[k] = (graph[k] | graph[j]) & alive & !(1 << k);
            }
        }

        // Send each minimum to its first remaining neighbor. At that
        // point any second neighbor still has a known value. A single
        // neighbor needs at most one vector, and even that can go
        // away if it is the root. Keep a two-dimensional table only
        // for a subtree that may be revisited as a different coordinate
        // varies. Compute the remaining entries on demand.
        for &j in &self.order[..self.p.num_vars()] {
            let s = self.step[j];
            let near = s.neighbors();
            let Some(k) = near
                .into_iter()
                .filter(|&k| k != MAX)
                .min_by_key(|&k| rank[k])
            else {
                continue;
            };
            self.step[k].inputs |= 1 << j;

            let parent = self.step[k].neighbors();

            if (near[1] == MAX && parent[0] != MAX) || (s.inputs != 0 && parent[1] != MAX) {
                self.step[j].begin = self.size;
                self.size += self.width[near[0]] * self.width[near[1]];

                if self.size > CELLS {
                    return None;
                }
            }
        }

        // Evaluate each row when eliminating its first variable.
        for i in 0..self.p.num_rows() {
            let cols = self.p.constraints().row(i).0;

            if cols.len() <= 3 {
                let j = *cols.iter().min_by_key(|&&k| rank[k as usize])? as usize;
                self.band[i] = self.compile(i, j)?;
                self.step[j].first = i as u16;
                self.step[j].effort += 1;
            }
        }
        Some(())
    }

    // Convert a row once. A continuous pivot must give exactly
    // integral endpoints for every integral neighbor assignment.
    // For integer rows, leave room for rounding errors on every term.
    fn compile(&self, i: usize, j: usize) -> Option<Band> {
        let (cols, a) = self.p.constraints().row(i);
        let b = self.p.row_bounds();
        let pivot = a[cols.iter().position(|&k| k as usize == j)?];
        let (mut l, mut h) = (b.lower()[i], b.upper()[i]);

        if pivot < 0. {
            (l, h) = (-h, -l);
        }

        let real = self.continuous & (1 << j) != 0;
        let unit = if real {
            pivot.abs()
        } else {
            let greatest = a
                .iter()
                .copied()
                .chain([l, h])
                .filter(|v| v.is_finite())
                .map(f64::abs)
                .fold(0., f64::max);
            // An exact power of two preserves dyadic coefficients.
            let exponent = (greatest.to_bits() >> 52).checked_sub(29)?;
            f64::from_bits(exponent << 52)
        };

        let rescale = |v: f64| {
            if v.is_infinite() {
                return Some(v);
            }
            let w = units::quotient(v, unit)?;
            (w.abs() <= (1 << 30) as f64 && (!real || w.fract() == 0.)).then_some(w)
        };
        l = rescale(l)?;
        h = rescale(h)?;
        let mut band = Band {
            next: self.step[j].first,
            ..Band::EMPTY
        };

        for (&k, &v) in cols.iter().zip(a) {
            let k = k as usize;
            let w = rescale(v * pivot.signum())?;
            let a = w.round();

            if k == j {
                band.pivot = a as i32;
            } else {
                let pos = self.step[j].neighbors().iter().position(|&t| t == k)?;
                band.weight[pos] = a as i32;
            }

            if a != w {
                // a - w is exact by Sterbenz (or subtraction from
                // zero). Enclose its contribution over the whole box.
                // This only relaxes the row. The original model still
                // has to accept the reconstructed optimum.
                let (x, y) = if a > w {
                    (self.lo[k], self.hi[k])
                } else {
                    (self.hi[k], self.lo[k])
                };

                if l.is_finite() {
                    l = sum(l, product(a - w, x).0).0;
                }

                if h.is_finite() {
                    h = sum(h, product(a - w, y).1).1;
                }
            }
        }

        if band.pivot <= 0 {
            return None;
        }

        // Finite sides stay strictly inside the two infinity sentinels.
        // Each of at most three coefficients moves by at most 1/2,
        // and each coordinate has magnitude at most 2^20.
        band.low = l.ceil() as i32;
        band.high = h.floor() as i32;
        Some(band)
    }

    // Each product fits in 51 bits. The divisor is positive, so
    // Euclidean division rounds toward negative infinity even for
    // negative numerators. Add pivot - 1 for the ceiling.
    fn range(&self, j: usize, x: &Point) -> (i64, i64) {
        let step = &self.step[j];
        let [a, b] = step.neighbors().map(|k| x[k]);
        let mut i = step.first as usize;
        let mut low = self.lo[j] as i64;
        let mut high = self.hi[j] as i64;

        while i < ROWS {
            let band = &self.band[i];
            let pivot = i64::from(band.pivot);
            let other = i64::from(band.weight[0]) * a + i64::from(band.weight[1]) * b;

            if band.low != i32::MIN {
                low = low.max((i64::from(band.low) - other + pivot - 1).div_euclid(pivot));
            }

            if band.high != i32::MAX {
                high = high.min((i64::from(band.high) - other).div_euclid(pivot));
            }
            if low > high {
                break;
            }

            i = band.next as usize;
        }
        (low, high)
    }

    fn cached(&self, j: usize, work: &mut Search<'_>) -> Option<i64> {
        let step = &self.step[j];

        if step.begin == usize::MAX {
            return Some(self.price(j, work)?.0);
        }

        let [a, b] = step.neighbors();
        let u = (work.x[a] - self.lo[a] as i64) as usize;
        let w = (work.x[b] - self.lo[b] as i64) as usize;
        let slot = step.begin + u + w * self.width[a];

        if work.memo[slot] == -INF {
            work.memo[slot] = self.price(j, work)?.0;
        }
        Some(work.memo[slot])
    }

    fn price(&self, j: usize, work: &mut Search<'_>) -> Option<(i64, i64)> {
        let step = self.step[j];
        work.charge(usize::from(step.effort))?;
        let (lo, hi) = self.range(j, &work.x);

        if lo > hi {
            return Some((INF, 0));
        }

        let price = self.cost[j];
        let prev = step.inputs;

        if prev == 0 {
            // All free continuous variables are eliminated first. Given
            // integral neighbors, their endpoints are integral too.
            let v = if price > 0 {
                lo
            } else if price < 0 {
                hi
            } else {
                0_i64.clamp(lo, hi)
            };

            if v.unsigned_abs() > LIMIT as u64 {
                return None;
            }
            return Some((price * v, v));
        }

        work.charge((hi - lo + 1) as usize * (prev.count_ones() as usize))?;

        let mut best = (INF, 0);

        'value: for v in lo..=hi {
            work.x[j] = v;
            let mut sum = v * price;

            for k in members(prev) {
                let cost = self.cached(k, work)?;

                if cost == INF {
                    continue 'value;
                }
                sum += cost;
            }
            if sum < best.0 {
                best = (sum, v);
            }
        }
        Some(best)
    }

    fn solve(&self, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Proof> {
        let mut total = 0;
        let mut local = [-INF; CACHE];
        let mut large;
        let table = if self.size <= CACHE {
            &mut local[..self.size]
        } else {
            large = vec![-INF; self.size];
            &mut large[..]
        };

        let order = &self.order[..self.p.num_vars()];
        let mut work = Search {
            x: [0; MAX + 1],
            memo: table,
            left: WORK,
            stop,
        };

        for &j in order {
            if self.step[j].neighbors()[0] != MAX {
                continue;
            }

            if stop() {
                return None;
            }

            let (cost, pick) = self.price(j, &mut work)?;

            if cost == INF {
                return Some(Proof::Empty);
            }

            work.x[j] = pick;
            total += cost;
        }
        if total > self.ceiling {
            return Some(Proof::Empty);
        }

        // A root has no remaining neighbors. Its choice is final.
        // Recompute one conditional minimum for each other variable
        // instead of storing a second table of choices.
        for &j in order.iter().rev() {
            if self.step[j].neighbors()[0] == MAX {
                continue;
            }
            let (value, pick) = self.price(j, &mut work)?;

            if value == INF {
                return None;
            }

            work.x[j] = pick;
        }

        let point = candidate(
            self.p,
            work.x[..order.len()].iter().map(|&v| v as f64).collect(),
            ids,
            0.,
        )?;

        let expected = (self.base + self.p.sense().sign() * total as f64) * self.tick;
        (point.objective == expected).then_some(Proof::Optimal(point))
    }
}

pub(super) enum Proof {
    Empty,
    Optimal(Incumbent),
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Proof> {
    let d = p.var_bounds();

    if p.num_vars() > MAX
        || p.num_rows() > ROWS
        || ids.is_empty()
        || !ids
            .iter()
            .any(|&j| (2.0..=127.).contains(&(d.upper()[j] - d.lower()[j])))
        || stop()
    {
        return None;
    }
    let mut plan = Plan::new(p);
    plan.prepare(ids)?;
    plan.solve(ids, &stop)
}
