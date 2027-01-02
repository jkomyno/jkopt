//! A lower bound plus the minimum loss for a forced choice or unused
//! packing. Only this calculation uses the root LP multipliers.

use super::{
    Model, Problem, Work,
    model::Link,
    rounding::{product, quotient, sum},
};

#[derive(Default, Clone, Copy, Debug)]
pub(super) struct Range {
    pub lo: f64,
    pub hi: f64,
}

impl Range {
    pub fn add(self, r: Self) -> Self {
        Self {
            lo: sum(self.lo, r.lo).0,
            hi: sum(self.hi, r.hi).1,
        }
    }

    pub fn inside<I: Iterator<Item = [f64; 2]>>(
        self,
        lo: f64,
        hi: f64,
        terms: impl Fn() -> I,
    ) -> bool {
        use crate::scalar::products::product_sum_sign;
        if self.hi < lo || self.lo > hi {
            return false;
        }
        (self.lo >= lo || !product_sum_sign(terms().chain([[-lo, 1.]])).is_lt())
            && (self.hi <= hi || !product_sum_sign(terms().chain([[-hi, 1.]])).is_gt())
    }

    pub fn plus(self, v: f64) -> Self {
        Self {
            lo: sum(self.lo, v).0,
            hi: sum(self.hi, v).1,
        }
    }
}

pub(super) const FREE: u8 = 2;

pub(super) struct Group {
    pub span: std::ops::Range<usize>,
    pub fee: f64,
    pub residual: Option<usize>,
}

pub(super) struct Prices {
    pub lower: f64,
    pub base: f64,
    pub cost: Vec<f64>,
    fees: Vec<f64>,
    pub groups: Vec<Group>,
    pub indices: Vec<u16>,
    pub deferred: Vec<f64>,
    pub states: Vec<u8>,
}

// For a negative reduced cost, the box bound assumes the entire
// column is chosen. Move that credit to the packing rows it uses.
// This is just a proposal. Recompute the dual bound after the move.
fn spread(p: &Problem, m: &Model, prices: &mut [f64], cost: &mut [f64]) {
    for (i, &y) in prices.iter().enumerate() {
        if y == 0. {
            continue;
        }

        let (cols, vs) = p.constraints().row(i);

        for (&j, &a) in cols.iter().zip(vs) {
            cost[j as usize] -= y * a;
        }
    }

    let mut share = vec![0_u16; p.num_vars()];

    for group in &m.packs {
        if group.residual.is_some() {
            for &j in p.constraints().row(group.row).0 {
                share[j as usize] += 1;
            }
        }
    }
    for group in &m.packs {
        if group.residual.is_none() {
            continue;
        }

        let mut most = 0_f64;

        for &j in p.constraints().row(group.row).0 {
            let j = j as usize;

            if cost[j] * m.sign[j] < 0. {
                most = most.max(cost[j].abs() / f64::from(share[j]));
            }
        }
        prices[group.row] -= most / group.scale;
    }
}

impl Prices {
    pub fn new(p: &Problem, m: &mut Model, mut raw: Vec<f64>) -> Option<Self> {
        let sign = p.sense().sign();
        let rows = p.row_bounds();
        let mut lower = sign * p.offset();
        let mut cost: Vec<_> = p.objective().iter().map(|&v| v * sign).collect();
        spread(p, m, &mut raw, &mut cost);

        // In the coordinates x = origin + sign*z, all variables z
        // are nonnegative. Round each reduced cost down and minimize
        // it over the finite implied box. Keep the original rows for
        // checking each plan.
        for (j, (r, &v)) in cost.iter_mut().zip(p.objective()).enumerate() {
            *r = sign * v * m.slope(j);

            if m.origin[j] != 0. {
                lower = sum(lower, product(sign * v, m.origin[j]).0).0;
            }
        }

        let base = lower;

        for (i, &y) in raw.iter().enumerate() {
            if y == 0. {
                continue;
            }
            if !y.is_finite() || y.abs() > super::LIMIT {
                return None;
            }
            let mut b = if y > 0. {
                rows.lower()[i]
            } else {
                rows.upper()[i]
            };

            if !b.is_finite() {
                return None;
            }

            let (cols, vs) = p.constraints().row(i);

            for (&j, &a) in cols.iter().zip(vs) {
                let j = j as usize;

                if m.origin[j] != 0. {
                    let (lo, hi) = product(-a, m.origin[j]);
                    b = if y > 0. { sum(b, lo).0 } else { sum(b, hi).1 };
                }
                cost[j] = sum(cost[j], product(-y, a * m.slope(j)).0).0;
            }
            lower = sum(lower, product(y, b).0).0;
        }

        let mut fees = Vec::with_capacity(m.packs.len());

        for g in &m.packs {
            let fee = product(-raw[g.row], g.scale).0;

            if !fee.is_finite() {
                return None;
            }
            fees.push(fee.max(0.));
        }

        for (j, &v) in cost.iter().enumerate() {
            if !v.is_finite() {
                return None;
            }
            let x = if v < 0. { m.upper[j] } else { m.lower(p, j) };

            if x != 0. {
                lower = sum(lower, product(v, x).0).0;
            }
        }

        // A later choice may fill several packings. Split its loss
        // among them once, rounding down to keep the sum admissible.
        let deferred = cost
            .iter()
            .zip(&m.degree)
            .map(|(&c, &d)| {
                if d == 0 || c <= 0. {
                    0.
                } else if d == 1 {
                    c
                } else {
                    quotient(c, f64::from(d)).0.max(0.)
                }
            })
            .collect();

        lower.is_finite().then(|| Self {
            lower,
            base,
            cost,
            fees,
            groups: Vec::with_capacity(m.packs.len()),
            indices: std::mem::take(&mut m.degree),
            deferred,
            states: vec![FREE; p.num_vars()],
        })
    }

    // All descendants have a gap no larger than the root gap. Reuse
    // the degree buffer to list just the choices affordable in this
    // pass. An empty row with a fee must still be paid.
    pub fn restrict(&mut self, p: &Problem, m: &mut Model, domain: &mut [u8], gap: f64) {
        // The root gap only widens between passes. Keep affordable
        // choices together and revive later ones when they fit.
        for stage in &mut m.stages {
            for i in stage.active..stage.choices.len() {
                let j = stage.choices[i];

                if self.cost[j] > gap {
                    domain[j] = 0;
                } else {
                    domain[j] = FREE;
                    stage.choices.swap(i, stage.active);
                    stage.active += 1;
                }
            }
        }

        self.groups.clear();
        self.indices.clear();

        for (g, &fee) in m.packs.iter().zip(&self.fees) {
            let start = self.indices.len();

            for &j in p.constraints().row(g.row).0 {
                let j = j as usize;

                if domain[j] != 0 {
                    self.indices.push(j as u16);
                }
            }

            let span = start..self.indices.len();

            if span.len() < 2 && fee == 0. {
                self.indices.truncate(start);
            } else {
                self.groups.push(Group {
                    span,
                    fee,
                    residual: g.residual,
                });
            }
        }
    }

    // A row whose price exceeds the available gap must be filled.
    // Close its last alternative and exclude every conflicting one.
    pub fn filter(
        &mut self,
        m: &Model,
        domain: &[u8],
        step: usize,
        budget: f64,
        work: &mut Work<'_>,
    ) -> Option<Option<f64>> {
        let state = &mut self.states;
        work.spend(domain.len())?;
        state.copy_from_slice(domain);

        // Earlier stages never share a choice with the remaining
        // stages. Only the latter can still move away from an endpoint.
        for s in &m.stages[step..] {
            for &j in s.live() {
                let c = self.cost[j];

                if c > budget {
                    state[j] = 0;
                } else if -c > budget {
                    state[j] = 1;
                }
            }
        }

        let mut left = budget;

        loop {
            let mut changed = false;

            for g in &self.groups {
                // Charge the supports actually scanned. Extra copies
                // of a row and unrelated sides do not take part here.
                let row = &self.indices[g.span.clone()];
                work.spend(row.len() + 1)?;

                let mut last = 0;
                let mut free = 0;
                let mut filled = false;

                for &j in row {
                    match state[j as usize] {
                        1 if filled => return Some(None),
                        1 => filled = true,
                        FREE => {
                            free += 1;
                            last = j as usize;
                        }
                        _ => {}
                    }
                }

                if filled && free > 0 {
                    work.spend(row.len())?;
                    changed = true;

                    for &j in row {
                        let r = &mut state[j as usize];

                        if *r == FREE {
                            *r = 0;
                            let cost = self.cost[j as usize];

                            if cost < 0. {
                                left = sum(left, cost).1;

                                if left < 0. {
                                    return Some(None);
                                }
                            }
                        }
                    }
                } else if !filled && g.fee > left {
                    if free == 0 {
                        return Some(None);
                    }
                    if free == 1 {
                        changed = true;
                        state[last] = 1;
                        let cost = self.cost[last];

                        if cost > 0. {
                            left = sum(left, -cost).1;

                            if left < 0. {
                                return Some(None);
                            }
                        }
                    }
                }
            }

            if !changed {
                break;
            }
        }

        Some(Some(left))
    }
}

pub(super) struct Window {
    pub min: f64,
    pub max: f64,
    pub goal: f64,
    pub rate: f64,
    pub left: f64,
}

impl Window {
    pub fn new(s: usize, p: &Problem, m: &Model, prior: Range, left: f64) -> Option<Self> {
        let stage = &m.stages[s];
        let mut res = Self {
            min: m.lower(p, stage.total),
            max: m.upper[stage.total],
            goal: 0.,
            rate: 0.,
            left,
        };

        if let Some(q) = stage.limit {
            // The product must fit under the ramp. Each unit left
            // unused spends at least rate, so it also has a minimum.
            let low = sum(q.rhs, product(-q.before, prior.lo).0).0;
            let high = sum(q.rhs, product(-q.before, prior.hi).1).1;
            let floor = sum(low, -quotient(left, q.price).1).0;
            res.max = res.max.min(quotient(high, q.now).1);
            res.min = res.min.max(quotient(floor, q.now).0);
            res.goal = quotient(low, q.now).0;
            res.rate = product(q.price, q.now).0.max(0.);

            if !res.goal.is_finite() || !res.rate.is_finite() {
                return None;
            }
        }
        Some(res)
    }
}

impl Link {
    pub fn charge(&self, from: Range, to: Range) -> f64 {
        let top = sum(self.rhs, product(-self.before, from.lo).0).0;
        let slack = sum(top, product(-self.now, to.hi).0).0;
        product(self.price, slack.max(0.)).0
    }
}
