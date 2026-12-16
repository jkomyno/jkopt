//! Recover a feasible dispatch from a continuous relaxation. Allocate
//! each period's flow to sources with the lowest thresholds, reconstruct
//! piecewise linear states, then check every original row.

use super::{Incumbent, Problem, candidate, certificate};
use crate::Csr;
use std::collections::BTreeMap;

struct Source {
    flow: usize,
    cap: f64,
    level: usize,
    gate: usize,
    balance: usize,
    initial: Option<usize>,
    current: Vec<usize>,
    next: Vec<usize>,
}

struct Model<'a> {
    p: &'a Problem,
    columns: Csr<f64>,
    binary: Vec<bool>,
}

impl Model<'_> {
    fn terms(&self, i: usize) -> impl Iterator<Item = (usize, f64)> {
        let (cols, a) = self.p.constraints().row(i);
        cols.iter().zip(a).map(|(&j, &v)| (j as usize, v))
    }

    fn rows(&self, j: usize) -> impl Iterator<Item = usize> {
        self.columns.row(j).0.iter().map(|&i| i as usize)
    }

    fn equality(&self, i: usize) -> bool {
        self.p.row_bounds().lower()[i] == self.p.row_bounds().upper()[i]
    }

    fn source(&self, switch: usize) -> Option<(usize, Source)> {
        let [a, b] = self.columns.row(switch).0 else {
            return None;
        };
        let (a, b) = (*a as usize, *b as usize);
        let (link, gate) = if self.p.constraints().row(a).0.len() == 2 {
            (a, b)
        } else {
            (b, a)
        };

        let rows = self.p.row_bounds();

        if self.p.constraints().row(link).0.len() != 2
            || self.p.constraints().row(gate).0.len() > 34
            || rows.upper()[link] != 0.
            || !rows.lower()[gate].is_finite()
        {
            return None;
        }

        let (flow, scale) = self.terms(link).find(|&(j, _)| j != switch)?;
        let cap = -self.terms(link).find(|&(j, _)| j == switch)?.1 / scale;

        if self.columns.row(flow).0.len() != 3
            || self.binary[flow]
            || scale <= 0.
            || cap <= 0.
            || self.p.objective()[flow] != 0.
        {
            return None;
        }

        let level = self.terms(gate).find(|&(_, v)| v > 0.)?.0;
        let current: Vec<_> = self
            .terms(gate)
            .filter_map(|(j, v)| (v < 0. && j != switch).then_some(j))
            .collect();

        if !(2..=32).contains(&current.len()) {
            return None;
        }

        let demand = self.rows(flow).find(|&r| {
            self.p.constraints().row(r).0.len() <= 256
                && self.equality(r)
                && rows.lower()[r] > 0.
                && self.terms(r).all(|(_, v)| v == 1.)
        })?;
        let balance = self.rows(flow).find(|&r| r != demand && self.equality(r))?;

        if self.p.constraints().row(balance).0.len() > 65 {
            return None;
        }

        let next: Vec<_> = self
            .terms(balance)
            .filter_map(|(j, v)| (v > 0.).then_some(j))
            .collect();

        if next.len() != current.len() {
            return None;
        }

        let initial = self.rows(current[0]).find(|&r| {
            self.p.constraints().row(r).0.len() == current.len()
                && self.equality(r)
                && rows.lower()[r] < 0.
                && self.terms(r).all(|(_, v)| v < 0.)
        });

        Some((
            demand,
            Source {
                flow,
                cap,
                level,
                gate,
                balance,
                initial,
                current,
                next,
            },
        ))
    }

    fn interpolate(&self, row: usize, weights: &[usize], x: &mut [f64]) -> Option<()> {
        let mut knots = Vec::new();

        for (j, a) in self.terms(row) {
            if weights.contains(&j) {
                knots.push((a, j));
                x[j] = 0.;
            }
        }
        if knots.len() != weights.len() {
            return None;
        }

        knots.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let residual = |x: &[f64]| {
            certificate::activity_minus(self.p, row, x, self.p.row_bounds().lower()[row])
        };
        let target = -residual(x);
        let pair = knots
            .windows(2)
            .find(|w| w[0].0 < w[1].0 && w[0].0 <= target && target <= w[1].0)?;
        let [(a, i), (b, j)] = *pair else { return None };
        x[j] = (target - a) / (b - a);
        x[i] = 1. - x[j];
        // Correct cancellation in balances with large state units.
        let (k, c) = if x[i] < x[j] { (i, a) } else { (j, b) };
        x[k] -= residual(x) / c;
        Some(())
    }

    // Keep the output fixed while changing the operating level. Two
    // breakpoints can mix only if their selector requirements agree.
    fn blend(&self, row: usize, x: &mut [f64]) -> Option<()> {
        let pool: Vec<_> = self
            .terms(row)
            .filter(|&(j, _)| self.p.objective()[j] != 0.)
            .collect();

        if !(2..=128).contains(&pool.len()) {
            return None;
        }

        let output = self.rows(pool[0].0).find(|&r| {
            self.equality(r)
                && self.p.constraints().row(r).0.len() == pool.len() + 1
                && self.terms(r).any(|(_, v)| v > 0. && v != 1.)
        })?;

        let mut target = 0.;
        let mut options = Vec::new();

        for &(j, head) in &pool {
            let value = self.terms(output).find(|&(k, _)| k == j)?.1;
            target += x[j] * value;
            x[j] = 0.;

            if self.columns.row(j).0.len() > 64 {
                return None;
            }

            let mut bits = Vec::new();

            for r in self.rows(j) {
                let cap = self.p.row_bounds().upper()[r];

                if cap == 0. || cap == 1. {
                    if self.p.constraints().row(r).0.len() > 256 {
                        return None;
                    }
                    for (k, v) in self.terms(r) {
                        if self.binary[k] && v.abs() == 1. {
                            if bits.len() >= 32 {
                                return None;
                            }
                            bits.push((k, v < 0.));
                        }
                    }
                }
            }
            options.push((j, value, head, bits));
        }

        let needed = -certificate::activity_minus(self.p, row, x, self.p.row_bounds().lower()[row]);

        // A vertex of the blend has at most three positive weights.
        // The weights sum to one and fix output. The required level
        // supplies a third equality only when it binds.
        let mut conflict = vec![0_u128; options.len()];

        for (i, (_, _, _, left)) in options.iter().enumerate() {
            for (j, (_, _, _, right)) in options.iter().enumerate().take(i) {
                if left.iter().any(|&(k, v)| right.contains(&(k, !v))) {
                    conflict[i] |= 1 << j;
                    conflict[j] |= 1 << i;
                }
            }
        }

        let mut best = f64::INFINITY;
        let mut choice = None;
        let cost = self.p.objective();
        let mut consider = |weights: [(usize, f64); 3]| {
            let value =
                self.p.sense().sign() * weights.iter().map(|&(i, w)| cost[i] * w).sum::<f64>();

            if value < best {
                best = value;
                choice = Some(weights);
            }
        };

        for (u, &(i, a, h, _)) in options.iter().enumerate() {
            if a == target && h >= needed {
                consider([(i, 1.), (i, 0.), (i, 0.)]);
            }
            for (v, &(j, b, g, _)) in options.iter().enumerate().skip(u + 1) {
                if conflict[u] & (1 << v) != 0 {
                    continue;
                }

                let t = (target - a) / (b - a);

                if (0. ..=1.).contains(&t) && (1. - t) * h + t * g >= needed - 1e-10 {
                    consider([(i, 1. - t), (j, t), (j, 0.)]);
                }
                for (w, &(k, c, f, _)) in options.iter().enumerate().skip(v + 1) {
                    if (conflict[u] | conflict[v]) & (1 << w) != 0 {
                        continue;
                    }

                    let det = (b - a) * (f - h) - (c - a) * (g - h);

                    if det == 0. {
                        continue;
                    }
                    let y = ((target - a) * (f - h) - (needed - h) * (c - a)) / det;
                    let z = ((needed - h) * (b - a) - (target - a) * (g - h)) / det;

                    if y > 0. && z > 0. && y + z < 1. {
                        consider([(i, 1. - y - z), (j, y), (k, z)]);
                    }
                }
            }
        }

        for (j, v) in choice? {
            x[j] += v;
        }
        Some(())
    }

    fn distribute(&self, demand: usize, sources: &[Source], x: &mut [f64]) -> Option<()> {
        let mut remaining = self.p.row_bounds().lower()[demand];
        let mut ranked = Vec::new();

        for s in sources {
            if let Some(i) = s.initial {
                self.interpolate(i, &s.current, x)?;
            }
            let mut required = self.p.row_bounds().lower()[s.gate];
            let mut scale = 0.;

            for (j, a) in self.terms(s.gate) {
                if j == s.level {
                    scale = a;
                } else if self.binary[j] {
                    required -= a;
                } else {
                    required -= a * x[j];
                }
            }
            ranked.push((required / scale, s));
        }

        ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
        let level = sources.first()?.level;

        if sources.iter().any(|s| s.level != level) {
            return None;
        }

        for (required, s) in ranked {
            let flow = remaining.min(s.cap);

            if flow > 0. {
                x[level] = x[level].max(required);
            }
            remaining -= flow;
            x[s.flow] = flow;
            self.interpolate(s.balance, &s.next, x)?;
        }

        for i in self.rows(level) {
            if self.p.row_bounds().lower()[i].is_finite()
                && self.terms(i).any(|(j, v)| j == level && v < 0.)
                && certificate::row_violation(self.p, self.p.row_bounds(), i, x) > 1e-8
            {
                self.blend(i, x)?;
            }
        }

        (remaining == 0.).then_some(())
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    point: &[f64],
    tolerance: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if ids.len() < 2
        || ids.len() >= p.num_vars() / 2
        || p.num_vars() > 100_000
        || p.constraints().nnz() > 1_000_000
        || stop()
    {
        return None;
    }
    let mut binary = vec![false; p.num_vars()];

    for &j in ids {
        if p.var_bounds().lower()[j] < 0.
            || p.var_bounds().upper()[j] > 1.
            || p.objective()[j] != 0.
        {
            return None;
        }
        binary[j] = true;
    }
    let model = Model {
        p,
        columns: p.constraints().transpose(),
        binary,
    };

    let mut periods = BTreeMap::new();

    for (idx, &j) in ids.iter().enumerate() {
        if idx.is_multiple_of(64) && stop() {
            return None;
        }

        if let Some((demand, s)) = model.source(j) {
            periods.entry(demand).or_insert_with(Vec::new).push(s);
        }
    }
    if periods.is_empty() {
        return None;
    }

    let mut x = point.to_vec();

    for (demand, sources) in periods {
        if stop() || sources.len() != p.constraints().row(demand).0.len() {
            return None;
        }
        model.distribute(demand, &sources, &mut x)?;
    }

    for (idx, &j) in ids.iter().enumerate() {
        if idx.is_multiple_of(64) && stop() {
            return None;
        }

        x[j] = 0.;

        if model
            .rows(j)
            .any(|i| certificate::row_violation(p, p.row_bounds(), i, &x) > tolerance)
        {
            x[j] = 1.;
        }
    }

    candidate(p, x, ids, tolerance)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    #[test]
    fn three_way_blend_can_meet_both_output_and_level_more_cheaply() {
        let p = Problem::minimize(
            vec![1., 5., 5., 0., 0.],
            Csr::from_triplets(
                3,
                5,
                [
                    (0, 0, 1.),
                    (0, 1, 3.),
                    (0, 2, 3.),
                    (0, 3, -1.),
                    (1, 0, 2.),
                    (1, 1, 1.),
                    (1, 2, 3.),
                    (1, 4, -1.),
                    (2, 0, 1.),
                    (2, 1, 1.),
                    (2, 2, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![0., 0., 1.], vec![f64::INFINITY, 0., 1.]).unwrap(),
            Bounds::nonnegative(5),
        )
        .unwrap();

        let model = Model {
            p: &p,
            columns: p.constraints().transpose(),
            binary: vec![false; 5],
        };

        let mut x = vec![1., 0., 0., 2., 2.];
        model.blend(0, &mut x).unwrap();
        assert_eq!(&x[..3], &[0.5, 0.25, 0.25]);
        assert_eq!(candidate(&p, x, &[], 0.).unwrap().objective, 3.);
    }

    #[test]
    fn changing_the_level_preserves_output_and_respects_exclusive_selectors() {
        // Breakpoints zero and one would be cheaper together, but
        // require opposite values of the same switch.
        let entries = [
            (0, 0, 3.),
            (0, 1, 3.),
            (0, 2, 3.),
            (0, 3, 1.),
            (0, 4, -1.),
            (1, 0, 1.),
            (1, 1, 3.),
            (1, 2, 5.),
            (1, 3, 2.),
            (1, 5, -1.),
            (2, 0, 1.),
            (2, 6, -1.),
            (3, 1, 1.),
            (3, 6, 1.),
            (4, 0, 1.),
            (4, 1, 1.),
            (4, 2, 1.),
            (4, 3, 1.),
        ];

        let inf = f64::INFINITY;
        let p = Problem::minimize(
            vec![1., 1., 5., 1., 0., 0., 0.],
            Csr::from_triplets(5, 7, entries).unwrap(),
            Bounds::new(vec![0., 0., -inf, -inf, 1.], vec![inf, 0., 0., 1., 1.]).unwrap(),
            Bounds::nonnegative(7),
        )
        .unwrap();

        let model = Model {
            p: &p,
            columns: p.constraints().transpose(),
            binary: vec![false, false, false, false, false, false, true],
        };

        let mut x = vec![0., 0., 0., 1., 3., 2., 1.];
        model.blend(0, &mut x).unwrap();
        assert_eq!(&x[..4], &[0.75, 0., 0.25, 0.]);
        assert_eq!(candidate(&p, x, &[6], 0.).unwrap().objective, 2.);
    }

    #[test]
    fn use_the_lowest_threshold_first_and_recheck_the_capacity() {
        // Each source starts at a different point on the same curve.
        // Its final state must increase by exactly the flow assigned.
        let mut entries = vec![(0, 1, 1.), (0, 7, 1.)];
        let mut lo = vec![1.5];
        let mut hi = lo.clone();

        for (i, initial) in [2., 1.5].into_iter().enumerate() {
            let j = 1 + 6 * i;
            let r = 1 + 6 * i;
            entries.extend([
                (r, j, 1.),
                (r, j + 1, -1.),
                (r + 1, 0, 1.),
                (r + 1, j + 1, -10.),
                (r + 1, j + 2, -1.),
                (r + 1, j + 3, -3.),
                (r + 2, j + 2, -1.),
                (r + 2, j + 3, -3.),
                (r + 3, j, -1.),
                (r + 3, j + 4, 1.),
                (r + 3, j + 5, 3.),
                (r + 4, j + 2, 1.),
                (r + 4, j + 3, 1.),
                (r + 5, j + 4, 1.),
                (r + 5, j + 5, 1.),
            ]);
            lo.extend([-f64::INFINITY, -10., -initial, initial, 1., 1.]);
            hi.extend([0., f64::INFINITY, -initial, initial, 1., 1.]);
        }

        let mut upper = vec![1.; 13];
        upper[0] = 2.;
        let mut p = Problem::minimize(
            vec![0.; 13],
            Csr::from_triplets(13, 13, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 13], upper.clone()).unwrap(),
        )
        .unwrap();

        let solve = |p: &Problem| trial(p, &[2, 8], &[0.; 13], 0., || false);
        let point = solve(&p).unwrap();
        assert_eq!((point.x[1], point.x[7]), (0.5, 1.));
        assert_eq!(point.violation, 0.);
        upper[0] = 1.75;
        p.set_var_bounds(Bounds::new(vec![0.; 13], upper).unwrap())
            .unwrap();
        assert!(solve(&p).is_none());
    }
}
