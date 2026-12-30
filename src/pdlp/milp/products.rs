//! Bound binary products that share one or two continuous factors.
//! Write u = d + v. For each binary assignment an affine minorant
//! on a rectangle in (d,v) takes its minimum at a corner.

use super::{Incumbent, Problem, candidate};
use crate::pdlp::rounding::rounded_pairs;

mod counts;
mod model;
mod patterns;
mod prices;
mod regions;
#[cfg(test)]
mod tests;
mod vertices;

// Also bounds the size of the fixed pricing buffers and fits in a u128 mask.
const MAX_SWITCHES: usize = 96;

struct Model {
    shared: [Option<usize>; 2],
    cap: [f64; 2],
    switches: Vec<Switch>,
    losses: Vec<Loss>,
    threshold: usize,
    budget: Budget,
}

struct Budget {
    columns: Vec<[f64; 2]>,
    upper: [f64; 2],
}

struct Switch {
    bit: usize,
    product: [Option<usize>; 2],
    losses: std::ops::Range<usize>,
}

#[derive(Default)]
struct Loss {
    slack: u16,
    switch: u8,
    offset: f64,
    jump: f64,
    shared: [f64; 2],
    active: [f64; 2],
}

impl Loss {
    // These approximate scores choose rows and split points only.
    fn line(&self, on: bool, d: f64) -> (f64, f64) {
        let v = usize::from(d < 0.);
        let slope = self.shared[v] + if on { self.active[v] } else { 0. };
        let constant = self.offset + if on { self.jump } else { 0. };
        (
            constant + slope * d.abs(),
            if v == 0 { slope } else { -slope },
        )
    }

    fn value(&self, on: bool, [u, v]: [f64; 2]) -> f64 {
        let [a, b] = if on { self.active } else { [0.; 2] };
        rounded_pairs(
            [
                [self.offset, 1.],
                [if on { self.jump } else { 0. }, 1.],
                [self.shared[0], u],
                [self.shared[1], v],
                [a, u],
                [b, v],
            ]
            .into_iter(),
        )
    }

    fn lower(&self, on: bool, d: f64, v: f64) -> f64 {
        let [a, b] = if on { self.active } else { [0.; 2] };
        rounded_pairs(
            [
                [self.offset, 1.],
                [if on { self.jump } else { 0. }, 1.],
                [self.shared[0], d],
                [self.shared[0], v],
                [self.shared[1], v],
                [a, d],
                [a, v],
                [b, v],
            ]
            .into_iter(),
        )
        .next_down()
    }
}

fn linear(costs: &[f64], cols: [Option<usize>; 2], d: f64, v: f64, offset: f64) -> f64 {
    let [a, b] = cols.map(|j| j.map_or(0., |j| costs[j]));
    rounded_pairs([[offset, 1.], [a, d], [a, v], [b, v]].into_iter()).next_down()
}

#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
    bound: f64,
}

impl Model {
    fn losses(&self, s: &Switch) -> &[Loss] {
        &self.losses[s.losses.clone()]
    }

    // The sum of the k largest positive losses changes slope when
    // the kth loss crosses the next one, or crosses zero. Try this
    // intersection for the current assignment before bisecting.
    fn split(&self, p: &Problem, interval: Interval, best: Option<&Incumbent>) -> f64 {
        let mid = interval.lo.midpoint(interval.hi);

        if interval.lo < 0. && interval.hi > 0. {
            return 0.;
        }

        let Some(pt) = best else {
            return mid;
        };

        let mut lines = Vec::with_capacity(self.losses.len());

        for s in &self.switches {
            let on = pt.x[s.bit] == 1.;

            for loss in self.losses(s) {
                lines.push(loss.line(on, mid));
            }
        }

        lines.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
        let k = p.objective()[self.threshold] as usize;
        let count = k.min(lines.iter().take_while(|(v, _)| *v > 0.).count());

        if count == 0 {
            return mid;
        }
        let (a, b) = lines[count - 1];
        let (c, e) = lines
            .get(count)
            .copied()
            .filter(|x| x.0 > 0.)
            .unwrap_or_default();

        let d = mid + (c - a) / (b - e);

        if (d - mid).abs() <= 0.45 * (interval.hi - interval.lo) {
            d
        } else {
            mid
        }
    }

    // At most floor(c_t) rows can spend one unit each of the threshold
    // cost. Each slack belongs to one row and costs at least one.
    // The chosen row for each switch may depend on its binary value.
    fn support(
        &self,
        p: &Problem,
        d: f64,
        incumbent: Option<&Incumbent>,
    ) -> [[Option<&Loss>; 2]; MAX_SWITCHES] {
        let mut order = [(0., 0, [None; 2]); MAX_SWITCHES];
        let order = &mut order[..self.switches.len()];
        let mut support = [[None; 2]; MAX_SWITCHES];

        for (i, s) in self.switches.iter().enumerate() {
            let mut rows = [None; 2];
            let mut values = [0.; 2];

            for loss in self.losses(s) {
                for j in 0..2 {
                    let v = loss.line(j == 1, d).0;

                    if v > values[j] {
                        rows[j] = Some(loss);
                        values[j] = v;
                    }
                }
            }

            let rank = incumbent.map_or(values[0].min(values[1]), |pt| {
                values[usize::from(pt.x[s.bit] == 1.)]
            });
            order[i] = (rank, i, rows);
        }

        order.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));

        for &(_, i, rows) in order.iter().take(p.objective()[self.threshold] as usize) {
            support[i] = rows;
        }
        support
    }

    fn point(&self, p: &Problem, ids: &[usize], mask: u128, x: [f64; 2]) -> Option<Incumbent> {
        let mut z = vec![0.; p.num_vars()];
        let mut residuals = Vec::with_capacity(self.losses.len());

        for (j, v) in self.shared.iter().zip(x) {
            if let Some(j) = j {
                z[*j] = v;
            }
        }
        for (i, s) in self.switches.iter().enumerate() {
            let on = mask & (1u128 << i) != 0;

            if on {
                z[s.bit] = 1.;

                for (j, v) in s.product.iter().zip(x) {
                    if let Some(j) = j {
                        z[*j] = v;
                    }
                }
            }
            for loss in self.losses(s) {
                residuals.push((loss.value(on, x).next_up().max(0.), loss.slack as usize));
            }
        }

        residuals.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
        let t = residuals
            .get(p.objective()[self.threshold] as usize)
            .map_or(0., |r| r.0);
        z[self.threshold] = t;

        for (r, j) in residuals {
            if r > t {
                z[j] = (r - t).next_up();
            }
        }
        candidate(p, z, ids, 0.)
    }

    fn bound(
        &self,
        p: &Problem,
        ids: &[usize],
        interval: Interval,
        stop: &impl Fn() -> bool,
        best: &mut Option<Incumbent>,
        found: &mut impl FnMut(),
    ) -> Option<Interval> {
        let costs = p.objective();
        let support = self.support(p, interval.lo.midpoint(interval.hi), best.as_ref());
        let mut terms = [[0.; 2]; MAX_SWITCHES];
        let terms = &mut terms[..self.switches.len()];
        let bottom = (-interval.hi).max(0.);
        let top = self.cap[1].min((self.cap[0] - interval.lo).next_up());
        let mut lower = f64::INFINITY;

        for d in [interval.lo, interval.hi] {
            for v in [bottom, top] {
                for ((s, rows), term) in self.switches.iter().zip(&support).zip(terms.iter_mut()) {
                    let on = linear(costs, s.product, d, v, costs[s.bit]);
                    *term = [
                        rows[0].map_or(0., |r| r.lower(false, d, v)),
                        (on + rows[1].map_or(0., |r| r.lower(true, d, v))).next_down(),
                    ];
                }
                let base = linear(costs, self.shared, d, v, p.offset());
                let (extra, mask) = self.budget.minimize(terms, stop)?;
                lower = lower.min((base + extra).next_down());

                if let Some(mask) = mask
                    && best
                        .as_ref()
                        .is_none_or(|old| (base + extra).next_down() < old.objective)
                {
                    let v = v.clamp(
                        (-d).max(0.),
                        self.cap[1].min(self.cap[0] - d).max((-d).max(0.)),
                    );
                    let u = (d + v).clamp(0., self.cap[0]);

                    if let Some(pt) = self.point(p, ids, mask, [u, v])
                        && best.as_ref().is_none_or(|old| pt.objective < old.objective)
                    {
                        if best.is_none() {
                            found();
                        }

                        *best = Some(pt);
                    }
                }

                if bottom == top {
                    break;
                }
            }
        }

        Some(Interval {
            bound: lower.max(interval.bound),
            ..interval
        })
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: impl Fn() -> bool,
    mut found: impl FnMut(),
) -> Option<(Incumbent, Option<f64>)> {
    if stop() {
        return None;
    }

    let model = model::read(p, ids, &stop)?;
    let mut best = None;
    let mut first = Interval {
        lo: -model.cap[1],
        hi: model.cap[0],
        bound: f64::NEG_INFINITY,
    };

    let n = model.losses.len();
    let result = if ids.len() <= 8 && n <= 12 {
        vertices::trial(&model, p, ids, &stop, &mut found)
    } else if n <= 128
        && let Some(mut counts) = counts::Counts::read(&model.budget)
    {
        regions::trial(&model, p, ids, |c| counts.minimize(c), &stop, &mut found)
    } else if n <= 64
        && let Some(patterns) = patterns::Patterns::read(&model.budget)
    {
        regions::trial(&model, p, ids, |c| patterns.minimize(c), &stop, &mut found)
    } else {
        None
    };

    if let Some((point, bound)) = result {
        if stop()
            || bound
                .is_some_and(|b| point.objective - b <= tolerance * point.objective.abs().max(1.))
        {
            return Some((point, bound));
        }
        first.bound = bound.unwrap_or(f64::NEG_INFINITY);
        best = Some(point);
    }

    let mut pending = vec![
        model
            .bound(p, ids, first, &stop, &mut best, &mut found)
            .unwrap_or(first),
    ];

    let splits = if ids.len() <= 12 { 4 } else { 64 };

    for _ in 0..splits {
        let (i, &interval) = pending
            .iter()
            .enumerate()
            .min_by(|a, b| a.1.bound.total_cmp(&b.1.bound))?;
        let mid = model.split(p, interval, best.as_ref());

        if stop()
            || mid <= interval.lo
            || mid >= interval.hi
            || best.as_ref().is_some_and(|x| {
                x.objective - interval.bound <= tolerance * x.objective.abs().max(1.)
            })
        {
            break;
        }
        let Some(left) = model.bound(
            p,
            ids,
            Interval {
                hi: mid,
                ..interval
            },
            &stop,
            &mut best,
            &mut found,
        ) else {
            break;
        };
        let Some(right) = model.bound(
            p,
            ids,
            Interval {
                lo: mid,
                ..interval
            },
            &stop,
            &mut best,
            &mut found,
        ) else {
            break;
        };

        pending[i] = left;
        pending.push(right);
    }

    let lower = pending
        .iter()
        .map(|t| t.bound)
        .fold(f64::INFINITY, f64::min);

    Some((best?, lower.is_finite().then_some(lower)))
}
