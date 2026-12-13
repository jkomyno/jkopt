//! Before the root LP, move a variable to the boundary of a violated row.
//! Incremental activities rank moves only. Recheck candidates from scratch.

use super::{Incumbent, Problem, candidate};
use crate::Csr;

struct Walk<'a> {
    p: &'a Problem,
    columns: Csr<f64>,
    x: Vec<f64>,
    integer: Vec<bool>,
    activity: Vec<f64>,
    weight: Vec<f64>,
    // Dense set of violated rows with O(1) insertion and swap removal.
    bad: Vec<usize>,
    position: Vec<usize>,
}

impl Walk<'_> {
    fn error(&self, i: usize, value: f64) -> f64 {
        let b = self.p.row_bounds();
        value.clamp(b.lower()[i], b.upper()[i]) - value
    }

    fn refresh(&mut self, i: usize) {
        let pos = self.position[i];

        if self.error(i, self.activity[i]).abs() > 1e-10 {
            if pos == usize::MAX {
                self.position[i] = self.bad.len();
                self.bad.push(i);
            }
        } else if pos != usize::MAX {
            self.bad.swap_remove(pos);

            if pos < self.bad.len() {
                self.position[self.bad[pos]] = pos;
            }
            self.position[i] = usize::MAX;
        }
    }

    fn change(&mut self, j: usize, value: f64) {
        let d = value - self.x[j];
        self.x[j] = value;

        for k in 0..self.columns.row(j).0.len() {
            let (rows, weights) = self.columns.row(j);
            let i = rows[k] as usize;
            self.activity[i] += d * weights[k];
            self.refresh(i);
        }
    }

    fn repair(&mut self, lo: &[f64], hi: &[f64], stop: &impl Fn() -> bool) -> Option<()> {
        let mut budget = 1_000_000usize;

        let mut tabu = vec![0; self.x.len()];
        let mut state = 1u32;

        for step in 0..20_000 {
            if self.bad.is_empty() {
                return Some(());
            }

            if stop() {
                return None;
            }

            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            let i = self.bad[state as usize % self.bad.len()];
            let gap = self.error(i, self.activity[i]);
            let (cols, values) = self.p.constraints().row(i);
            self.weight[i] = (self.weight[i] * 1.25).min(1e12);
            let mut best = (f64::INFINITY, f64::INFINITY);
            let mut chosen = None;

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;
                budget = budget.checked_sub(1)?;
                let raw = gap / a;
                let delta = if !self.integer[j] {
                    raw
                } else if raw > 0. {
                    raw.ceil()
                } else {
                    raw.floor()
                };

                let value = (self.x[j] + delta).clamp(lo[j], hi[j]);
                let d = value - self.x[j];

                if d == 0. || !value.is_finite() {
                    continue;
                }

                let (rows, weights) = self.columns.row(j);
                budget = budget.checked_sub(rows.len())?;
                let mut score = 0.;

                for (&r, &v) in rows.iter().zip(weights) {
                    let r = r as usize;
                    let y = self.activity[r];
                    score +=
                        self.weight[r] * (self.error(r, y + d * v).abs() - self.error(r, y).abs());
                }
                if tabu[j] > step && score >= 0. {
                    continue;
                }
                let key = (score, d * self.p.sense().sign() * self.p.objective()[j]);

                if key < best {
                    chosen = Some((j, value));
                    best = key;
                }
            }
            if let Some((j, value)) = chosen {
                self.change(j, value);
                tabu[j] = step + 5;
            }
        }
        None
    }

    // Spend the available slack on profitable columns. In covering
    // problems this also removes redundant choices after repair.
    fn improve(&mut self, lo: &[f64], hi: &[f64], stop: &impl Fn() -> bool) {
        let cost = self.p.objective();
        let b = self.p.row_bounds();
        let mut order: Vec<_> = (0..cost.len()).filter(|&j| cost[j] != 0.).collect();
        order.sort_unstable_by(|&j, &k| cost[k].abs().total_cmp(&cost[j].abs()).then(j.cmp(&k)));

        for j in order {
            if stop() {
                break;
            }

            let sign = -(self.p.sense().sign() * cost[j]).signum();
            let mut step = if sign > 0. {
                hi[j] - self.x[j]
            } else {
                self.x[j] - lo[j]
            };

            let (rows, values) = self.columns.row(j);

            for (&i, &a) in rows.iter().zip(values) {
                let i = i as usize;
                let v = a * sign;
                let rhs = if v > 0. { b.upper()[i] } else { b.lower()[i] };
                step = step.min((rhs - self.activity[i]) / v);
            }
            if self.integer[j] {
                step = step.floor();
            }
            if step > 0. && step.is_finite() {
                self.change(j, self.x[j] + sign * step);
            }
        }
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    lo: &[f64],
    hi: &[f64],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();
    let a = p.constraints();

    if n > 100_000 || m > 100_000 || a.nnz() > 500_000 || stop() {
        return None;
    }
    let mut integer = vec![false; n];

    for &j in ids {
        integer[j] = true;
    }

    let x: Vec<_> = lo.iter().zip(hi).map(|(&l, &h)| 0f64.clamp(l, h)).collect();

    let mut activity = vec![0.; m];
    a.mul_vec(&x, &mut activity);
    let mut walk = Walk {
        p,
        columns: a.transpose(),
        x,
        integer,
        activity,
        weight: (0..m)
            .map(|i| 1. / a.row(i).1.iter().fold(1f64, |s, a| s.max(a.abs())))
            .collect(),
        bad: vec![],
        position: vec![usize::MAX; m],
    };

    for i in 0..m {
        walk.refresh(i);
    }
    walk.repair(lo, hi, &stop)?;
    let seed = candidate(p, walk.x.clone(), ids, 0.)?;
    walk.improve(lo, hi, &stop);

    Some(
        candidate(p, walk.x, ids, 0.)
            .filter(|v| p.sense().sign() * (v.objective - seed.objective) < 0.)
            .unwrap_or(seed),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    #[test]
    fn signed_jumps_repair_integer_and_continuous_rows() {
        // -2x >= 7 forces an integer jump past -3.5, then y fills
        // the equality. Moving z uses the last half unit of slack.
        let p = Problem::maximize(
            vec![0., 0., 1.],
            Csr::from_triplets(
                3,
                3,
                [(0, 0, -2.), (1, 0, 1.), (1, 1, 1.), (2, 1, 1.), (2, 2, 1.)],
            )
            .unwrap(),
            Bounds::new(
                vec![7., 0.5, f64::NEG_INFINITY],
                vec![f64::INFINITY, 0.5, 5.],
            )
            .unwrap(),
            Bounds::new(vec![-10., 0., 0.], vec![0., 10., 10.]).unwrap(),
        )
        .unwrap();
        let b = p.var_bounds();
        let run = |stop: fn() -> bool| trial(&p, &[0], b.lower(), b.upper(), stop);
        assert!(run(|| true).is_none());
        let point = run(|| false).unwrap();
        assert_eq!(point.x, [-4., 4.5, 0.5]);
        assert_eq!(point.violation, 0.);
    }

    #[test]
    fn tiny_residual_in_cached_activity_is_not_a_feasible_point() {
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![1e-12]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();
        assert!(trial(&p, &[0], &[0.], &[1.], || false).is_none());
    }
}
