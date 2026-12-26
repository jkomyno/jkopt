//! Unit commitment on a common time grid. Price each period, then repair
//! the discrete schedule and balance the output with the original ramps.
//! Other switched cone models still use the projection heuristic.

mod model;
mod prices;
mod schedule;

use super::{Problem, Search};

struct Cell {
    gate: usize,
    flow: usize,
    epi: usize,
    start: usize,
    charge: usize,
    capacity: usize,
    fee: f64,
    initial: bool,
}

struct Unit {
    cells: Vec<Cell>,
    low: f64,
    range: f64,
    fixed: f64,
    linear: f64,
    square: f64,
    fee: f64,
    initial: bool,
    hold: usize,
    up: usize,
    down: usize,
    rise: f64,
    fall: f64,
    from: f64,
    to: f64,
}

struct Fleet {
    units: Vec<Unit>,
    demand: Vec<f64>,
}

struct Pricing {
    center: Vec<f64>,
    step: f64,
    lower: f64,
    masks: Vec<u64>,
    choices: Vec<Vec<u64>>,
}

struct Work<'a> {
    limit: u64,
    nodes: u64,
    stop: &'a dyn Fn() -> bool,
}

impl Work<'_> {
    fn take(&mut self) -> bool {
        if self.nodes >= self.limit || (self.stop)() {
            return false;
        }
        self.nodes += 1;
        true
    }
}

impl Unit {
    fn supply_slope(&self) -> f64 {
        self.range * self.range / self.square
    }

    // A fresh start and the last period before shutdown both have zero
    // output above minimum. The initial on interval can start above it.
    fn minimum(&self, t: usize) -> f64 {
        (self.from - ((t + 1) as f64 * self.fall).next_up())
            .next_down()
            .max(0.)
    }

    fn forward(&self, start: usize, t: usize, initial: bool) -> f64 {
        let delta = ((t - start) as f64 * self.rise.next_up()).next_up();

        if initial {
            (self.to.next_up() + delta).next_up()
        } else {
            delta
        }
    }

    // Dynamic programming on intervals [start,end). An interval reaching
    // the horizon can finish its minimum on time beyond the last period.
    fn plan(&self, mut cost: impl FnMut(usize, usize, bool) -> f64) -> (f64, u64) {
        self.intervals(|i, j, initial, _| cost(i, j, initial), |_, _, _| {})
    }

    // A unit already on at the horizon must first be shut down
    // for the minimum number of periods before another startup.
    fn earliest_start(&self) -> usize {
        if self.initial {
            self.hold + self.down
        } else {
            self.hold
        }
    }

    // Visit later starts first, so that each legal continuation is
    // already priced. An initial run can end immediately only if the
    // unit was at minimum before the horizon.
    fn runs(&self) -> impl Iterator<Item = (usize, std::ops::RangeInclusive<usize>, bool)> {
        let h = self.cells.len();
        let starts = (self.earliest_start()..h)
            .rev()
            .map(move |start| (start, (start + self.up).min(h)..=h, false));

        let end = self.hold.max(usize::from(self.from > 0.));

        starts.chain(self.initial.then_some((0, end..=h, true)))
    }

    // Also report the cheapest continuation of each possible initial on
    // interval. End zero means the first period is offline. The cutoff
    // is only a hint for choosing trial prices, never a proof of cost.
    fn intervals(
        &self,
        mut cost: impl FnMut(usize, usize, bool, f64) -> f64,
        mut first: impl FnMut(usize, f64, u64),
    ) -> (f64, u64) {
        let h = self.cells.len();
        let mut suffix = vec![(0_f64, 0_u64); h + 1];

        for (i, ends, initial) in self.runs() {
            suffix[i] = if initial {
                (f64::INFINITY, 0)
            } else {
                suffix[i + 1]
            };

            for end in ends {
                let (tail, mask) = suffix[h.min(end + self.down)];
                let v = (cost(i, end, initial, suffix[i].0 - tail) + tail).next_down();
                let mask = mask | ((1 << end) - (1 << i));

                if i == 0 {
                    first(end, v, mask);
                }

                if v < suffix[i].0 {
                    suffix[i] = (v, mask);
                }
            }
        }
        if self.initial {
            return suffix[0];
        }
        let (value, mask) = suffix[self.hold.max(1)];
        first(0, value, mask);

        suffix[self.hold]
    }

    fn envelope(&self, mask: u64) -> Vec<f64> {
        let h = self.cells.len();
        let mut cap = vec![0.; h];

        for t in 0..h {
            if mask & (1 << t) != 0 {
                let hi = if t == 0 {
                    if self.initial { self.to } else { 0. }
                } else if mask & (1 << (t - 1)) != 0 {
                    cap[t - 1] + self.rise
                } else {
                    0.
                };
                cap[t] = hi.min(self.range);
            }
        }
        for t in (0..h - 1).rev() {
            if mask & (1 << (t + 1)) == 0 {
                cap[t] = 0.;
            } else {
                cap[t] = cap[t].min(cap[t + 1] + self.fall);
            }
        }
        cap
    }
}

pub(super) fn commitment(
    p: &Problem,
    ints: &[usize],
    tol: f64,
    budget: u64,
    stop: impl Fn() -> bool,
) -> Option<Search> {
    let fleet = model::detect(p, ints)?;
    let mut work = Work {
        limit: budget,
        nodes: 0,
        stop: &stop,
    };
    let (mut point, bound) = fleet.search(p, ints, tol, &mut work);

    if point.is_none() && work.take() {
        point = solve(p, ints, &stop);
    }
    Some(Search {
        point,
        bound,
        nodes: work.nodes,
    })
}

pub(super) fn solve(p: &Problem, ints: &[usize], stop: impl Fn() -> bool) -> Option<Vec<f64>> {
    if ints.len() != p.cones().len() || ints.is_empty() {
        return None;
    }
    let mut fixed = vec![false; p.num_vars()];
    let mut flow = fixed.clone();

    for &j in ints {
        fixed[j] = true;
    }

    let mut costs = Vec::new();

    for c in p.cones() {
        let (mut j, mut k, t, a) = super::rotated(p, c)?;

        if !fixed[j] {
            std::mem::swap(&mut j, &mut k);
        }
        if !fixed[j] || fixed[k] || fixed[t] {
            return None;
        }
        flow[t] = true;
        costs.push((j, k, t, a));
    }

    let mut x: Vec<_> = p
        .var_bounds()
        .lower()
        .iter()
        .zip(p.var_bounds().upper())
        .map(|(&l, &h)| 0_f64.clamp(l, h))
        .collect();

    for &j in ints {
        x[j] = p.var_bounds().upper()[j].min(1.);
    }
    let rows = p.row_bounds();

    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);

        if let ([j], [1.]) = (cols, a)
            && fixed[*j as usize]
        {
            x[*j as usize] = x[*j as usize].clamp(rows.lower()[r], rows.upper()[r]);
        }
    }
    // A closed gate forces the entire tail to zero. Removing these
    // coordinates from the projections avoids oscillating at the bounds.
    for &(j, _, t, _) in &costs {
        if x[j] == 0. {
            flow[t] = false;
            fixed[t] = true;
            x[t] = 0.;
        }
    }

    // A lower bound involving only switches and one auxiliary variable
    // recovers the minimum start-up charge or a transition indicator.
    let mut projected = Vec::new();

    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);

        if cols.iter().any(|&j| flow[j as usize]) {
            let d = cols
                .iter()
                .zip(a)
                .filter(|&(&j, _)| flow[j as usize])
                .map(|(_, v)| v * v)
                .sum::<f64>();

            if !d.is_normal() {
                return None;
            }
            projected.push((r, d));
            continue;
        }

        let mut single = None;
        let mut sum = 0.;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if fixed[j] {
                sum += v * x[j];
            } else if single.replace((j, v)).is_some() {
                single = None;
                break;
            }
        }
        if let Some((j, v)) = single {
            let rhs = if v > 0. {
                rows.lower()[r]
            } else {
                rows.upper()[r]
            };
            x[j] = x[j].max((rhs - sum) / v);
        }
    }

    // Project normally first. Over-relax slow sequences of nearly
    // parallel ramp and balance rows after the initial sweeps.
    for sweep in 0..4096 {
        let step = if sweep < 64 { 1. } else { 1.5 };

        if stop() {
            return None;
        }

        let mut worst = 0_f64;

        for &(r, d) in &projected {
            let (cols, a) = p.constraints().row(r);
            let sum = cols
                .iter()
                .zip(a)
                .map(|(&j, v)| x[j as usize] * v)
                .sum::<f64>();

            let diff = sum.clamp(rows.lower()[r], rows.upper()[r]) - sum;

            if diff == 0. {
                continue;
            }
            worst = worst.max(diff.abs());

            for (&j, &v) in cols.iter().zip(a) {
                let j = j as usize;

                if flow[j] {
                    x[j] = (x[j] + step * diff * v / d)
                        .clamp(p.var_bounds().lower()[j], p.var_bounds().upper()[j]);
                }
            }
        }

        if worst < 1e-9 {
            break;
        }
    }

    for (j, k, t, a) in costs {
        x[k] = if x[j] == 0. {
            0.
        } else {
            (x[t] / a).powi(2) / x[j]
        };
    }
    Some(x)
}

#[cfg(test)]
fn generator(periods: usize, initial: bool, hold: usize) -> Unit {
    let cells = (0..periods)
        .map(|_| Cell {
            gate: 0,
            flow: 1,
            epi: 2,
            start: 3,
            charge: 4,
            capacity: 5,
            fee: 2.,
            initial,
        })
        .collect();
    Unit {
        cells,
        low: 1.,
        range: 4.,
        fixed: 3.,
        linear: 4.,
        square: 16.,
        fee: 2.,
        initial,
        hold,
        up: 2,
        down: 2,
        rise: 1.,
        fall: 1.,
        from: if initial { 2. } else { 0. },
        to: if initial { 3. } else { 0. },
    }
}
