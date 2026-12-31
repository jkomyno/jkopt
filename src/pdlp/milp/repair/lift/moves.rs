//! Bounded integer moves around a projected point. One step on each
//! coordinate is a multiple of the local floating-point spacing.

use super::super::super::{
    point_objective,
    propagator::{Domain, Propagator},
    random_index,
};
use super::{Goal, Incumbent, Lift, Problem, activity_minus, spacing, take_candidate};
use crate::{Bounds, Csr};

impl Lift<'_> {
    // Measure displacements in whole spacings. A private variable
    // needs its own integer only if one step can skip the tolerance
    // interval. Otherwise its range is enough to bound its contribution.
    fn moves(&self, x: &[f64], step: &[f64], radius: f64, price: f64) -> Option<Problem> {
        let vars = self.p.var_bounds();
        let rows = self.p.row_bounds();
        let mut lower = Vec::with_capacity(self.shared.len());
        let mut upper = Vec::with_capacity(self.shared.len());
        let mut bounds = |j: usize, unit: f64, size: f64| {
            lower.push(((vars.lower()[j] - x[j]) / unit).ceil().max(-size));
            upper.push(((vars.upper()[j] - x[j]) / unit).floor().min(size));
        };

        for (&j, &unit) in self.shared.iter().zip(step) {
            bounds(j, unit, (radius / unit).floor());
        }

        let mut n = self.shared.len();
        let mut low = Vec::new();
        let mut high = Vec::new();
        let mut ptr = vec![0];
        let mut index = Vec::new();
        let mut terms = Vec::new();

        // Restrict changes to priced coordinates. Only equality with
        // the recomputed original price can commit a proposed point.
        let margin = self.tol.min(spacing(price) * 0.25);
        let unit = if margin > 0. { margin } else { self.tol };

        for (k, &j) in self.shared.iter().enumerate() {
            if self.p.objective()[j] != 0. {
                index.push(k as u32);
                terms.push(self.p.objective()[j] * step[k] / unit);
            }
        }
        if !terms.is_empty() {
            low.push(-margin / unit);
            high.push(margin / unit);
            ptr.push(terms.len() as u32);
        }

        for i in 0..self.p.num_rows() {
            let (cols, values) = self.p.constraints().row(i);
            let mut spread = 0.;

            for (&j, &a) in cols.iter().zip(values) {
                if self.slot[j as usize] < step.len() {
                    spread += a.abs() * radius;
                }
            }
            if spread == 0. {
                continue;
            }

            // Leave headroom on active sides, including tight
            // inequalities converted to equalities with zero slack.
            let mut tol = self.tolerance(i);

            if !self.free_slack(i, x) {
                tol = match self.goal {
                    Goal::Interior => 0.75 * tol,
                    Goal::Full => tol,
                    Goal::Polish => self.margin(i, tol),
                };
            }

            if tol <= 0. || !spread.is_finite() {
                return None;
            }
            let mut lo = if rows.lower()[i].is_finite() {
                -activity_minus(self.p, i, x, rows.lower()[i]) - tol
            } else {
                f64::NEG_INFINITY
            };

            let mut hi = if rows.upper()[i].is_finite() {
                -activity_minus(self.p, i, x, rows.upper()[i]) + tol
            } else {
                f64::INFINITY
            };

            if lo <= -spread && hi >= spread {
                continue;
            }

            let mut coarse = None;

            if let Some((j, a)) = self.pivot[i] {
                let unit = spacing(x[j]);

                if a.abs() * unit <= 2. * tol {
                    let l = (vars.lower()[j] - x[j]) * a;
                    let h = (vars.upper()[j] - x[j]) * a;
                    lo -= l.max(h);
                    hi -= l.min(h);

                    if lo <= -spread && hi >= spread {
                        continue;
                    }
                } else {
                    if n >= 256 {
                        return None;
                    }

                    let size = ((spread + lo.abs() + hi.abs()) / (a.abs() * unit)).ceil() + 1.;
                    bounds(j, unit, size.min(1_048_576.));
                    coarse = Some(a * unit / tol);
                }
            }

            if low.len() >= 512 || terms.len() + cols.len() > 4096 {
                return None;
            }
            for (&j, &a) in cols.iter().zip(values) {
                let k = self.slot[j as usize];

                if k < step.len() && a != 0. {
                    index.push(k as u32);
                    terms.push(a * step[k] / tol);
                }
            }
            if let Some(a) = coarse {
                index.push(n as u32);
                terms.push(a);
                n += 1;
            }

            low.push(lo / tol);
            high.push(hi / tol);
            ptr.push(index.len() as u32);
        }

        if low.is_empty() || terms.iter().any(|a| !a.is_finite() || a.abs() > 1e100) {
            return None;
        }

        Problem::minimize(
            vec![0.; n],
            Csr::from_raw_parts(low.len(), n, ptr, index, terms).ok()?,
            Bounds::new(low, high).ok()?,
            Bounds::new(lower, upper).ok()?,
        )
        .ok()
    }
}

fn middle(v: Domain) -> f64 {
    v.lo.midpoint(v.hi).trunc()
}

// Score a move by all the midpoint violations it can help. Once
// rows are in tolerance units, a small miss in a nearly fixed row
// can be more restrictive than a large miss with ample movement.
fn dive(
    s: &mut Propagator<'_>,
    narrow: bool,
    score: &mut [f64],
    rng: &mut impl FnMut(usize) -> usize,
    stop: &impl Fn() -> bool,
) -> bool {
    if s.depth >= 128 || s.budget == 0 || stop() || !s.propagate(&|| false) {
        return false;
    }

    score.fill(0.);

    let mut best = 0.;
    let mut chosen = None;

    for i in 0..s.p.num_rows() {
        let (cols, values) = s.p.constraints().row(i);
        let b = s.p.row_bounds();
        let value = cols
            .iter()
            .zip(values)
            .map(|(&j, a)| middle(s.vars[j as usize]) * a)
            .sum::<f64>();

        let need = value.clamp(b.lower()[i], b.upper()[i]) - value;

        if need.abs() <= 1e-10 {
            continue;
        }
        let room = if need > 0. {
            s.rows[i].max - value
        } else {
            value - s.rows[i].min
        };

        if room <= 0. {
            return false;
        }

        let pressure = if narrow {
            1. / (1. + room).sqrt()
        } else {
            need.abs() / room
        };

        for (&j, &a) in cols.iter().zip(values) {
            let j = j as usize;
            let v = s.vars[j];
            let end = if need * a > 0. { v.hi } else { v.lo };

            if end != middle(v) {
                score[j] += pressure * (1. + rng(17) as f64 / 80.);

                if score[j] > best {
                    best = score[j];
                    chosen = Some(j);
                }
            }
        }
    }

    let Some(j) = chosen else {
        return true;
    };

    let mark = s.trail.len();
    let v = s.vars[j];
    let width = v.hi - v.lo;
    let mid = (v.lo + width * (0.375 + rng(17) as f64 / 64.)).floor();
    let mut halves = [Domain { hi: mid, ..v }, Domain { lo: mid + 1., ..v }];

    if (v.lo.abs() > v.hi.abs()) ^ (rng(4) == 0) {
        halves.reverse();
    }
    for branch in halves {
        s.depth += 1;
        s.set(j, branch, true);

        if dive(s, narrow, score, rng, stop) {
            return true;
        }
        s.depth -= 1;
        s.undo(mark);

        if s.budget == 0 {
            break;
        }
    }
    false
}

pub(super) fn probe(
    lift: &Lift<'_>,
    mut x: Vec<f64>,
    ids: &[usize],
    price: f64,
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    if stop() {
        return None;
    }
    if lift.switches.contains(&true) {
        lift.exchange(&mut x, stop);
    }

    let p = lift.p;
    let tol = lift.tol;

    if stop() {
        return None;
    }

    let polish = lift.goal == Goal::Polish;

    if (!polish || lift.has_margin(&x))
        && let Some(point) = take_candidate(p, p.row_bounds(), &mut x, ids, tol)
    {
        return (point.objective == price).then_some(point);
    }

    if lift.shared.is_empty() || x.iter().any(|v| !v.is_finite()) {
        return None;
    }

    let largest = lift.shared.iter().map(|&j| x[j].abs()).fold(1., f64::max);
    let scale = spacing(largest);

    if !scale.is_finite() || scale / 32. > tol {
        return None;
    }

    let mut step = [0.; 64];

    for (unit, &j) in step.iter_mut().zip(&lift.shared) {
        *unit = spacing(x[j]).max(scale / 32.);
    }
    let step = &step[..lift.shared.len()];
    let model = lift.moves(&x, step, tol.min(scale * 32768.), price)?;
    let cols = model.constraints().transpose();
    let ints = &[true; 256][..model.num_vars()];
    let order: Vec<_> = (0..model.num_rows() as u32).collect();
    let b = model.var_bounds();
    const WORK: usize = 240_000;

    let mut state = Propagator::new(&model, &cols, ints, b.lower(), b.upper(), &order, 2 * WORK);
    let mut score = [0.; 256];
    let mut trial = Vec::new();
    let mut first = true;

    // Give narrow rows fewer, deeper searches. If they fail, retry
    // over the full range by fraction of available movement needed.
    // Reuse the matrix, column index, trail and work vectors.
    let widths = &[64., 256., 1024., 4096., 16384., 32768.];

    for (narrow, radii, budget) in [(true, &widths[2..5], 2 * WORK), (false, &widths[..], WORK)] {
        if polish && !narrow {
            break;
        }

        let mut rng = random_index(73);

        for &width in radii {
            for _ in 0..6 {
                if stop() {
                    return None;
                }

                if !first {
                    state.restart(b.lower(), b.upper(), &order, budget);
                }
                first = false;

                for (j, &unit) in step.iter().enumerate() {
                    let size = (width * scale / unit).floor();
                    let v = state.vars[j];
                    state.set(
                        j,
                        Domain {
                            lo: v.lo.max(-size),
                            hi: v.hi.min(size),
                        },
                        false,
                    );
                }
                if !dive(
                    &mut state,
                    narrow,
                    &mut score[..model.num_vars()],
                    &mut rng,
                    stop,
                ) {
                    continue;
                }

                trial.clone_from(&x);

                for (k, &j) in lift.shared.iter().enumerate() {
                    trial[j] += step[k] * middle(state.vars[k]);
                }
                for i in 0..p.num_rows() {
                    lift.set_slack(i, &mut trial);
                }

                if !stop()
                    && trial.iter().all(|v| v.is_finite())
                    && point_objective(p, &trial) == price
                    && (!polish || lift.has_margin(&trial))
                    && let Some(point) = take_candidate(p, p.row_bounds(), &mut trial, ids, tol)
                {
                    return Some(point);
                }
            }

            if width * scale >= tol {
                break;
            }
        }
    }
    None
}
