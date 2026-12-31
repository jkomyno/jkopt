//! Reversible bound propagation over approximate intervals. The intervals
//! guide primal heuristics only. They never restrict the search tree.

use super::Problem;
use crate::Csr;

#[derive(Clone, Copy)]
pub(super) struct Domain {
    pub(super) lo: f64,
    pub(super) hi: f64,
}

impl Domain {
    pub(super) fn value(self) -> f64 {
        0f64.clamp(self.lo, self.hi)
    }
}

#[derive(Default, Clone, Copy)]
pub(super) struct Row {
    pub(super) min: f64,
    pub(super) max: f64,
    pub(super) value: f64,
    pub(super) width: f64,
}

impl Row {
    fn can_tighten(&self, lo: f64, hi: f64) -> bool {
        self.max - lo < self.width || hi - self.min < self.width
    }

    fn update(&mut self, a: f64, old: Domain, new: Domain) {
        let l = a * (new.lo - old.lo);
        let u = a * (new.hi - old.hi);
        self.min += if a > 0. { l } else { u };
        self.max += if a > 0. { u } else { l };
        self.value += a * (new.value() - old.value());
    }
}

pub(super) struct Propagator<'a> {
    pub(super) p: &'a Problem,
    pub(super) columns: &'a Csr<f64>,
    pub(super) integer: &'a [bool],
    pub(super) vars: Vec<Domain>,
    pub(super) rows: Vec<Row>,
    pub(super) pending: Vec<u32>,
    pub(super) queued: Vec<bool>,
    pub(super) depth: u32,
    pub(super) saved: Vec<u32>,
    pub(super) trail: Vec<(u32, u32, Domain)>,
    pub(super) budget: usize,
}

impl<'a> Propagator<'a> {
    // Every row in `order` starts queued, the first on top.
    pub(super) fn new(
        p: &'a Problem,
        columns: &'a Csr<f64>,
        integer: &'a [bool],
        lo: &[f64],
        hi: &[f64],
        order: &[u32],
        budget: usize,
    ) -> Self {
        let mut state = Self {
            p,
            integer,
            vars: Vec::with_capacity(lo.len()),
            columns,
            rows: vec![Row::default(); p.num_rows()],
            pending: Vec::with_capacity(order.len()),
            queued: vec![false; p.num_rows()],
            trail: Vec::new(),
            saved: vec![0; p.num_vars()],
            depth: 0,
            budget,
        };
        state.restart(lo, hi, order, budget);
        state
    }

    // Rebuild every interval, including after an exhausted budget.
    // Undo alone may have stopped partway through the trail.
    pub(super) fn restart(&mut self, lo: &[f64], hi: &[f64], order: &[u32], budget: usize) {
        self.budget = budget;
        self.depth = 0;
        self.saved.fill(0);
        self.trail.clear();
        self.queued.fill(true);
        self.pending.clear();
        self.pending.extend(order.iter().rev());
        self.vars.clear();
        self.vars
            .extend(lo.iter().zip(hi).map(|(&lo, &hi)| Domain { lo, hi }));

        for (i, row) in self.rows.iter_mut().enumerate() {
            *row = Row::default();
            let (cols, values) = self.p.constraints().row(i);

            for (&j, &v) in cols.iter().zip(values) {
                let x = self.vars[j as usize];
                row.update(v, Domain { lo: 0., hi: 0. }, x);
                row.width = row.width.max(v.abs() * (x.hi - x.lo));
            }
        }
    }

    pub(super) fn set(&mut self, j: usize, new: Domain, save: bool) {
        // A variable may tighten many times before the next split.
        // Save its initial interval just once at each open decision.
        if save && self.saved[j] != self.depth {
            self.trail.push((j as u32, self.saved[j], self.vars[j]));
            self.saved[j] = self.depth;
        }
        let old = std::mem::replace(&mut self.vars[j], new);
        let (rows, values) = self.columns.row(j);
        self.budget = self.budget.saturating_sub(rows.len());

        let b = self.p.row_bounds();

        for (&index, &a) in rows.iter().zip(values) {
            let i = index as usize;
            let row = &mut self.rows[i];
            row.update(a, old, new);

            // Only rollback widens a domain between row scans.
            if !save {
                row.width = row.width.max(a.abs() * (new.hi - new.lo));
            } else if !self.queued[i] && row.can_tighten(b.lower()[i], b.upper()[i]) {
                self.pending.push(index);
                self.queued[i] = true;
            }
        }
    }

    pub(super) fn undo(&mut self, mark: usize) {
        for i in self.pending.drain(..) {
            self.queued[i as usize] = false;
        }
        while self.trail.len() > mark {
            let Some((j, level, old)) = self.trail.pop() else {
                break;
            };
            self.saved[j as usize] = level;
            self.set(j as usize, old, false);

            if self.budget == 0 {
                break;
            }
        }
    }

    pub(super) fn propagate(&mut self, stop: &impl Fn() -> bool) -> bool {
        let b = self.p.row_bounds();

        while let Some(i) = self.pending.pop() {
            if self.budget == 0 || stop() {
                self.budget = 0;
                return false;
            }

            let i = i as usize;
            self.queued[i] = false;
            let row = self.rows[i];
            // Moving away from either maximizing or minimizing endpoint
            // can spend at most the corresponding row slack.
            let down = row.max - b.lower()[i];
            let up = b.upper()[i] - row.min;

            if down < -1e-8 || up < -1e-8 {
                return false;
            }

            // Every term can move by at most width. If both slacks
            // cover that movement, no endpoint can be excluded.
            if down >= row.width && up >= row.width {
                self.budget -= 1;
                continue;
            }

            let mut width = 0f64;
            let (cols, values) = self.p.constraints().row(i);
            self.budget = self.budget.saturating_sub(cols.len() + 1);

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;
                let v = self.vars[j];

                if v.lo == v.hi || a == 0. {
                    continue;
                }
                let (l, u) = if a > 0. { (down, up) } else { (up, down) };
                let mut lo = v.hi - l / a.abs();
                let mut hi = v.lo + u / a.abs();

                if self.integer[j] {
                    lo = (lo - 1e-8).ceil();
                    hi = (hi + 1e-8).floor();
                }
                lo = lo.max(v.lo);
                hi = hi.min(v.hi);

                if lo > hi {
                    if self.integer[j] || (lo - hi) * a.abs() > 1e-8 {
                        return false;
                    }
                    // The same continuous endpoint computed from opposite
                    // ends of the interval can round in opposite directions.
                    // Limit the discrepancy in row units. The final candidate
                    // must still pass the original feasibility check.
                    lo = lo.midpoint(hi).clamp(v.lo, v.hi);
                    hi = lo;
                }

                if lo > v.lo + 1e-9 || hi < v.hi - 1e-9 {
                    self.set(j, Domain { lo, hi }, true);
                }
                let v = self.vars[j];
                width = width.max(a.abs() * (v.hi - v.lo));
            }
            self.rows[i].width = width;
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    #[test]
    fn restart_after_interruption_forgets_all_fixings_and_pending_rows() {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(2, 3, [(0, 0, 1.), (0, 1, -1.), (1, 1, 1.), (1, 2, 1.)]).unwrap(),
            Bounds::equal_to(vec![0., 1.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();
        let columns = p.constraints().transpose();
        let b = p.var_bounds();
        let mut s = Propagator::new(&p, &columns, &[true; 3], b.lower(), b.upper(), &[0, 1], 100);
        assert!(s.propagate(&|| false));
        s.depth = 1;
        s.set(0, Domain { lo: 1., hi: 1. }, true);
        assert!(!s.propagate(&|| true));
        assert_eq!(s.budget, 0);
        assert_ne!(s.saved[0], 0);
        let capacity = s.trail.capacity();

        let hi = [1., 1., 0.];
        let mut fresh = Propagator::new(&p, &columns, &[true; 3], b.lower(), &hi, &[1, 0], 100);
        s.restart(b.lower(), &hi, &[1, 0], 100);
        assert_eq!(s.depth, 0);
        assert_eq!(s.saved, fresh.saved);
        assert_eq!(s.queued, fresh.queued);
        assert_eq!(s.pending, fresh.pending);
        assert!(s.trail.is_empty());
        assert_eq!(s.trail.capacity(), capacity);
        assert!(fresh.propagate(&|| false));
        assert!(s.propagate(&|| false));
        assert_eq!(s.budget, fresh.budget);

        for (v, w) in s.vars.iter().zip(&fresh.vars) {
            assert_eq!((v.lo, v.hi), (w.lo, w.hi));
        }
        assert_eq!(s.vars[0].lo, 1.);
    }
}
