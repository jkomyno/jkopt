//! Bound the return of a simplex mix using one of its risk constraints.
//! For any unit-ball direction y and lambda >= 0, the inequalities
//!
//! `V_j' y > r_j - b + lambda (r_j - target)`
//!
//! exclude every mix on those columns with return >= target. Multiplying
//! by the weights and summing would give y' Vx > r'x - b >= ||Vx||.
//! The search only uses the other risk constraints to check proposals.

use super::{MAX_SUPPORT, Mix, Risk, improve};

struct Market<'a> {
    ret: &'a [f64],
    floor: f64,
    scale: Vec<f64>,
    gram: Vec<f64>,
}

impl Market<'_> {
    fn row(&self, j: usize) -> &[f64] {
        let n = self.ret.len();
        &self.gram[j * n..(j + 1) * n]
    }

    fn interval(
        &self,
        ids: &[usize],
        target: f64,
        price: &[f64],
        norm2: f64,
        mass: f64,
    ) -> Option<Interval> {
        // At most 511 terms in a Gram entry and 256 * 128 updates to a
        // price. Bound absolute dot errors by the total coefficient motion.
        let error = 1e-10 * mass.max(1.);
        let norm = (norm2 + error * mass.max(1.)).sqrt().next_up();

        if !norm.is_normal() {
            return None;
        }
        let mut interval = Interval {
            lo: 0.,
            hi: f64::INFINITY,
            error,
            norm,
        };
        ids.iter()
            .zip(price)
            .all(|(&j, &p)| interval.include(self, j, target, p))
            .then_some(interval)
    }

    fn price(&self, j: usize, ids: &[usize], x: &[f64]) -> f64 {
        let row = self.row(j);
        ids.iter().zip(x).map(|(&k, a)| row[k] * a).sum()
    }

    // Coordinate descent on the squared norm minus twice the required
    // prices. The largest free coefficient chooses the next branch.
    fn relax(&self, ids: &[usize], target: f64, state: &mut Prices, sweeps: usize) -> bool {
        let mut price = vec![0.; self.ret.len()];
        let mut motion = 0.;
        let mut minimum = 0_f64;

        for &j in ids {
            let x = state.x[j];

            if self.scale[j] == 0. {
                if self.ret[j] >= target {
                    return false;
                }
                minimum = minimum.max((self.ret[j] - self.floor) / (target - self.ret[j]));
            }
            if x != 0. {
                motion += x.abs();
                add(&mut price, self.row(j), x);
            }
        }
        state.lambda = state.lambda.max(minimum);
        let mut values = Vec::with_capacity(ids.len());

        for sweep in 0..sweeps {
            for &j in ids {
                if self.scale[j] == 0. {
                    continue;
                }
                let desired = self.ret[j] - self.floor + state.lambda * (self.ret[j] - target);
                let step = (desired / self.scale[j] - price[j]).max(-state.x[j]);

                if step != 0. {
                    state.x[j] += step;
                    motion += step.abs();
                    add(&mut price, self.row(j), step);
                }
            }

            values.clear();

            let (mut norm2, mut slope, mut curvature) = (0., 0., 0.);

            for &j in ids {
                values.push(price[j]);

                if state.x[j] > 0. {
                    let v = (self.ret[j] - target) / self.scale[j];
                    slope += state.x[j] * v;
                    curvature += v * v;
                    norm2 += state.x[j] * price[j];
                }
            }
            if self.interval(ids, target, &values, norm2, motion).is_some() {
                return true;
            }
            if curvature == 0. || (sweeps <= 12 && sweep >= 4 && norm2 > 1.003) {
                break;
            }
            state.lambda = (state.lambda - 0.65 * slope / curvature).max(minimum);
        }
        false
    }
}

// A direction made from unit columns W_j = V_j / ||V_j|| can admit
// several multipliers. Each asset, including cash, narrows this interval.
#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
    error: f64,
    norm: f64,
}

impl Interval {
    fn include(&mut self, m: &Market<'_>, j: usize, target: f64, p: f64) -> bool {
        let r = m.ret[j];
        let dot = (((p - self.error).next_down() / self.norm).next_down() * m.scale[j]).next_down();
        let slack = ((dot + m.floor).next_down() - r).next_down();
        let delta = (r - target).next_up();

        if !slack.is_finite() || !delta.is_finite() {
            return false;
        }
        if delta < 0. {
            self.lo = self.lo.max((slack / delta).next_up());
        } else if delta == 0. {
            if slack <= 0. {
                return false;
            }
        } else {
            self.hi = self.hi.min((slack / delta).next_down());
        }
        self.lo < self.hi
    }
}

fn add(values: &mut [f64], row: &[f64], step: f64) {
    for (v, a) in values.iter_mut().zip(row) {
        *v += a * step;
    }
}

#[derive(Clone)]
struct Prices {
    x: Vec<f64>,
    lambda: f64,
}

// With one slot left, a Cholesky factor of the shared prefix gives a
// separate direction for each possible final column in quadratic time.
// A singular pivot or an inconclusive direction leaves the choice open.
#[derive(Default)]
struct Prefix {
    l: [[f64; MAX_SUPPORT]; MAX_SUPPORT],
    u: [f64; MAX_SUPPORT],
    v: [f64; MAX_SUPPORT],
}

impl Prefix {
    fn append(&mut self, m: &Market<'_>, ids: &[usize], target: f64) -> bool {
        let i = ids.len() - 1;
        let j = ids[i];
        let mut d = 1.;
        let mut u = (m.ret[j] - m.floor) / m.scale[j];
        let mut v = (m.ret[j] - target) / m.scale[j];

        for (k, &column) in ids[..i].iter().enumerate() {
            let mut a = m.row(j)[column];

            for t in 0..k {
                a -= self.l[i][t] * self.l[k][t];
            }
            a /= self.l[k][k];
            self.l[i][k] = a;
            d -= a * a;
            u -= a * self.u[k];
            v -= a * self.v[k];
        }
        if d <= 1e-12 || !u.is_finite() || !v.is_finite() {
            return false;
        }
        self.l[i][i] = d.sqrt();
        self.u[i] = u / self.l[i][i];
        self.v[i] = v / self.l[i][i];
        true
    }

    fn screen(
        &self,
        m: &Market<'_>,
        ids: &[usize],
        target: f64,
    ) -> Option<(Interval, [f64; MAX_SUPPORT])> {
        let n = ids.len();
        // Minimize ||L^-1 (u + lambda v)||^2 over lambda >= 0.
        let dot = self.u[..n]
            .iter()
            .zip(&self.v)
            .map(|(a, b)| a * b)
            .sum::<f64>();

        let squared = self.v[..n].iter().map(|b| b * b).sum::<f64>();
        let lambda = (-dot / squared).max(0.);
        let mut x = [0.; MAX_SUPPORT];

        for i in (0..n).rev() {
            let mut value = self.u[i] + lambda * self.v[i];

            for (j, &a) in x.iter().enumerate().take(n).skip(i + 1) {
                value -= self.l[j][i] * a;
            }
            x[i] = value / self.l[i][i];
        }

        let mut q = [0.; MAX_SUPPORT];
        let mut norm = 0.;

        for (i, &j) in ids.iter().enumerate() {
            q[i] = m.price(j, ids, &x);
            norm += x[i] * q[i];
        }

        let mass = x[..n].iter().map(|v| v.abs()).sum();
        let interval = m.interval(ids, target, &q, norm, mass)?;
        Some((interval, x))
    }
}

struct Tree<'a> {
    market: Market<'a>,
    risks: &'a [Risk],
    best: &'a mut Mix,
    margin: f64,
    nodes: u64,
    budget: u64,
    stop: &'a dyn Fn() -> bool,
}

impl Tree<'_> {
    fn target(&self) -> f64 {
        self.best.value + self.margin
    }

    fn last_slot(&mut self, ids: &[usize], fixed: usize, state: &mut Prices) -> bool {
        let cap = fixed + 1;
        let mut basis = Prefix::default();
        let target = self.target();
        let valid = (1..=fixed).all(|n| basis.append(&self.market, &ids[..n], target));

        // One direction for the fixed assets may also separate many choices
        // for the last slot. Each gets its own copy of the multiplier interval.
        let screen = if valid && fixed != 0 {
            basis.screen(&self.market, &ids[..fixed], target)
        } else {
            None
        };

        let mut last = [0; MAX_SUPPORT];
        let last = &mut last[..cap];
        last[..fixed].copy_from_slice(&ids[..fixed]);
        let mut priced = false;

        for &j in &ids[fixed..] {
            if let Some((mut interval, ref x)) = screen
                && interval.include(
                    &self.market,
                    j,
                    target,
                    self.market.price(j, &ids[..fixed], x),
                )
            {
                continue;
            }
            last[fixed] = j;

            if valid
                && basis.append(&self.market, last, target)
                && basis.screen(&self.market, last, target).is_some()
            {
                continue;
            }

            // Only a surviving candidate needs the full relaxation. Its
            // prices also warm-start the remaining candidates.
            if !priced && self.market.relax(ids, target, state, 12) {
                return true;
            }
            priced = true;

            if !self.visit(last, cap, cap, &mut state.clone()) {
                return false;
            }
        }
        true
    }

    // Recurse on inclusion only. Exclusions shorten the active slice,
    // keeping the stack depth bounded by the support limit.
    fn visit(&mut self, ids: &mut [usize], fixed: usize, cap: usize, state: &mut Prices) -> bool {
        let mut end = ids.len();

        loop {
            if self.nodes >= self.budget || (self.stop)() {
                return false;
            }
            self.nodes += 1;
            let active = &mut ids[..end];

            if end <= cap {
                improve(self.best, active, self.risks, self.market.ret);
                return self.market.relax(active, self.target(), state, 128);
            }

            if fixed + 1 == cap {
                return self.last_slot(active, fixed, state);
            }
            if self.market.relax(active, self.target(), state, 12) {
                return true;
            }
            let mut k = fixed;

            for i in fixed + 1..end {
                if state.x[active[i]] > state.x[active[k]] {
                    k = i;
                }
            }
            active.swap(k, fixed);

            if !self.visit(active, fixed + 1, cap, &mut state.clone()) {
                return false;
            }

            end -= 1;
            active.swap(fixed, end);
            state.x[active[end]] = 0.;
        }
    }
}

pub(super) fn bound(
    risks: &[Risk],
    ret: &[f64],
    best: &mut Mix,
    cap: usize,
    margin: f64,
    budget: u64,
    stop: impl Fn() -> bool,
) -> (f64, u64) {
    let n = ret.len();
    let excess = |q: &Risk| q.exposure(n, &best.ids, &best.weights);
    let mut risk = &risks[0];

    for other in &risks[1..] {
        if excess(other) > excess(risk) {
            risk = other;
        }
    }

    let scale: Vec<_> = (0..n).map(|i| risk.gram[i * n + i].sqrt()).collect();
    let mut gram = risk.gram.clone();

    for (row, &d) in gram.chunks_exact_mut(n).zip(&scale) {
        for (a, &s) in row.iter_mut().zip(&scale) {
            if *a != 0. {
                *a = (*a / d) / s;
            }
        }
    }
    let mut tree = Tree {
        market: Market {
            ret,
            floor: risk.floor,
            scale,
            gram,
        },
        risks,
        best,
        margin,
        nodes: 0,
        budget,
        stop: &stop,
    };

    let mut state = Prices {
        x: vec![0.; n],
        lambda: 1.,
    };

    let mut ids: Vec<_> = (0..n).collect();
    let upper = if tree.visit(&mut ids, 0, cap, &mut state) {
        tree.target()
    } else {
        ret.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    };
    (upper, tree.nodes)
}
