//! Eliminate small groups of integer decisions with at most two
//! remaining neighbors. Continuous leaves with integral affine bounds
//! can be minimized at an endpoint before the integer search.

use super::{
    Incumbent, Problem, candidate,
    rounding::{product, quotient, sum},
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
    near: [usize; 2],
    // A table is optional. Its index contains only the two neighbors.
    begin: usize,
    // Earlier decisions whose conditional minima are needed here.
    inputs: u128,
    first: u16,
    effort: usize,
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

struct Plan<'a> {
    p: &'a Problem,
    cost: [i64; MAX],
    lo: [f64; MAX + 1],
    hi: [f64; MAX + 1],
    width: [usize; MAX + 1],
    continuous: u128,
    next: [u16; ROWS],
    order: [usize; MAX],
    step: [Step; MAX],
    size: usize,
    ceiling: i64,
}

fn small(v: f64) -> bool {
    v.abs() <= LIMIT && v.fract() == 0.
}

impl<'a> Plan<'a> {
    fn new(p: &'a Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();
        let all = u128::MAX >> (MAX - n);
        let mut plan = Self {
            p,
            cost: [0; MAX],
            lo: [0.; MAX + 1],
            hi: [0.; MAX + 1],
            width: [1; MAX + 1],
            continuous: all,
            next: [u16::MAX; ROWS],
            order: [0; MAX],
            step: [Step {
                near: [MAX; 2],
                begin: usize::MAX,
                inputs: 0,
                first: u16::MAX,
                effort: 1,
            }; MAX],
            size: 0,
            ceiling: INF,
        };

        for &j in ids {
            plan.continuous &= !(1 << j);
        }

        let sign = p.sense().sign();

        for (price, &v) in plan.cost.iter_mut().zip(p.objective()) {
            if !small(v) {
                return None;
            }

            *price = (sign * v) as i64;
        }
        let vars = p.var_bounds();
        plan.lo[..n].copy_from_slice(vars.lower());
        plan.hi[..n].copy_from_slice(vars.upper());

        // A fixed continuous column can participate in any balance.
        let bounds = p.row_bounds();

        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);

            if cols.len() == 1 {
                let j = cols[0] as usize;
                let (l, h) = (bounds.lower()[i], bounds.upper()[i]);
                let (l, h) = if a[0] > 0. { (l, h) } else { (-h, -l) };

                if let Some(v) = units::quotient(l, a[0].abs()) {
                    plan.lo[j] = plan.lo[j].max(v);
                }

                if let Some(v) = units::quotient(h, a[0].abs()) {
                    plan.hi[j] = plan.hi[j].min(v);
                }
            }
        }

        for j in 0..n {
            if plan.lo[j] == plan.hi[j] && small(plan.lo[j]) {
                plan.continuous &= !(1 << j);
            }

            if plan.continuous & (1 << j) != 0 {
                if [plan.lo[j], plan.hi[j]]
                    .iter()
                    .any(|&v| v.is_finite() && !small(v))
                {
                    return None;
                }
            } else {
                plan.lo[j] = plan.lo[j].ceil();
                plan.hi[j] = plan.hi[j].floor();
                let width = plan.hi[j] - plan.lo[j];

                if !small(plan.lo[j]) || !small(plan.hi[j]) || !(0.0..=127.).contains(&width) {
                    return None;
                }
                plan.width[j] = width as usize + 1;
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
                plan.ceiling = plan.ceiling.min(plan.cap(i, cols, a)?);
                continue;
            }

            let mask = cols.iter().fold(0u128, |m, &j| m | (1 << j));
            let free = mask & plan.continuous;

            if free != 0 {
                if !free.is_power_of_two() {
                    return None;
                }

                let pivot = a[cols.iter().position(|&j| j == free.trailing_zeros())?];

                for &v in a.iter().chain([&bounds.lower()[i], &bounds.upper()[i]]) {
                    if v.is_finite() && !small(units::quotient(v, pivot)?) {
                        return None;
                    }
                }
            }

            for &j in cols {
                graph[j as usize] |= mask ^ (1 << j);
            }
        }

        plan.schedule(graph, all)?;
        Some(plan)
    }

    // A row proportional to the objective supplies a global cutoff.
    // The opposite side still has to hold at the reconstructed point.
    fn cap(&self, i: usize, cols: &[u32], a: &[f64]) -> Option<i64> {
        if self.cost.iter().filter(|&&c| c != 0).count() != cols.len() {
            return None;
        }
        let d = units::quotient(a[0], self.cost[cols[0] as usize] as f64)?;

        if d == 0. {
            return None;
        }
        for (&j, &v) in cols.iter().zip(a) {
            if units::quotient(v, d)? != self.cost[j as usize] as f64 {
                return None;
            }
        }

        let bounds = self.p.row_bounds();
        let u = if d > 0. {
            bounds.upper()[i]
        } else {
            -bounds.lower()[i]
        };

        if u.is_infinite() {
            return Some(INF);
        }

        Some(units::quotient(u, d.abs())?.floor() as i64)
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
                step.near[s] = k;

                graph[k] = (graph[k] | graph[j]) & alive & !(1 << k);
            }
        }

        // Send each minimum to its first remaining neighbor. At that
        // point any second neighbor still has a known value. A single
        // neighbor costs one small vector. Keep a two-dimensional
        // table only for a subtree that may be revisited as a different
        // coordinate varies. Otherwise compute the entry on demand.
        for &j in &self.order[..self.p.num_vars()] {
            let s = self.step[j];
            let Some(k) = s
                .near
                .into_iter()
                .filter(|&k| k != MAX)
                .min_by_key(|&k| rank[k])
            else {
                continue;
            };
            self.step[k].inputs |= 1 << j;

            if s.near[1] == MAX || (s.inputs != 0 && self.step[k].near[1] != MAX) {
                self.step[j].begin = self.size;
                self.size += self.width[s.near[0]] * self.width[s.near[1]];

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
                self.next[i] = self.step[j].first;
                self.step[j].first = i as u16;
                self.step[j].effort += 1;
            }
        }
        Some(())
    }

    // Substituting at most two known coordinates leaves a single
    // interval. Enclose each subtraction and division outwards so the
    // rounded endpoints can only enlarge the feasible set.
    fn range(&self, j: usize, x: &Point) -> Option<(f64, f64)> {
        let mut i = self.step[j].first as usize;
        let mut low = self.lo[j];
        let mut high = self.hi[j];
        let bounds = self.p.row_bounds();

        while i < ROWS {
            let (cols, a) = self.p.constraints().row(i);
            let mut l = bounds.lower()[i];
            let mut h = bounds.upper()[i];
            let mut pivot = 0.;

            for (&k, &v) in cols.iter().zip(a) {
                if k as usize == j {
                    pivot = v;
                    continue;
                }
                let (u, w) = product(-v, x[k as usize] as f64);

                if !u.is_finite() || !w.is_finite() {
                    return None;
                }
                if l.is_finite() {
                    l = sum(l, u).0;
                }

                if h.is_finite() {
                    h = sum(h, w).1;
                }
            }
            if l.is_nan() || h.is_nan() || pivot == 0. {
                return None;
            }
            if pivot < 0. {
                (l, h, pivot) = (-h, -l, -pivot);
            }
            if l.is_finite() {
                let a = quotient(l, pivot).0;

                if !a.is_finite() {
                    return None;
                }
                low = low.max(a.ceil());
            }

            if h.is_finite() {
                let b = quotient(h, pivot).1;

                if !b.is_finite() {
                    return None;
                }
                high = high.min(b.floor());
            }
            if low > high {
                break;
            }

            i = self.next[i] as usize;
        }
        Some((low, high))
    }

    fn cached(&self, j: usize, work: &mut Search<'_>) -> Option<i64> {
        let step = &self.step[j];

        if step.begin == usize::MAX {
            return Some(self.price(j, work)?.0);
        }

        let [a, b] = step.near;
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
        work.charge(step.effort)?;
        let (lo, hi) = self.range(j, &work.x)?;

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
                0_f64.clamp(lo, hi)
            };

            if !small(v) {
                return None;
            }
            return Some((price * v as i64, v as i64));
        }

        work.charge((hi - lo + 1.) as usize * (prev.count_ones() as usize))?;

        let mut best = (INF, 0);

        'value: for v in lo as i64..=hi as i64 {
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
            if self.step[j].near[0] != MAX {
                continue;
            }

            if stop() {
                return None;
            }

            let (cost, _) = self.price(j, &mut work)?;

            if cost == INF {
                return Some(Proof::Empty);
            }
            total += cost;
        }
        if total > self.ceiling {
            return Some(Proof::Empty);
        }

        // Recompute one conditional minimum per variable. This avoids
        // allocating a second table of decisions for every combination.
        for &j in order.iter().rev() {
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

        let expected = self.p.offset() + self.p.sense().sign() * total as f64;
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
        || p.offset().abs() > (1_u64 << 47) as f64
        || p.offset().fract() != 0.
        || stop()
    {
        return None;
    }
    Plan::new(p, ids)?.solve(ids, &stop)
}
