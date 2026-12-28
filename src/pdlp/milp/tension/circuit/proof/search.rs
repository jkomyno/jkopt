//! Prove a lower bound by excluding every integral schedule below a
//! decreasing target. Reoptimize only a working subset of cuts. The subset
//! can change freely since each terminal decision is checked against
//! its actual basis rows and the current branch path.

use super::{Basis, Budget, Model, Phases, Point, Row, project, split};

struct Pool {
    rows: Vec<Row>,
    end: usize,
    front: Vec<usize>,
    pinned: Vec<bool>,
    keep: usize,
    window: usize,
}

impl Pool {
    fn new(model: &Model, rows: Vec<Row>, basis: &Basis) -> Self {
        let n = model.edges.len();
        let end = rows.len();
        let mut pinned = vec![false; end];
        pinned[..2 * n].fill(true);

        for (&j, &w) in basis.tight[..n].iter().zip(&basis.price) {
            if w > 1e-6 {
                pinned[j] = true;
            }
        }

        let window = model.n;
        let mut front = Vec::with_capacity(n + window);
        front.extend((2 * n..end).filter(|&j| pinned[j]));

        Self {
            rows,
            end,
            keep: front.len(),
            front,
            pinned,
            window,
        }
    }

    fn touch(&mut self, j: usize) {
        if j >= self.end || self.pinned[j] {
            return;
        }
        let recent = &mut self.front[self.keep..];

        if let Some(i) = recent.iter().position(|&k| k == j) {
            recent[..=i].rotate_right(1);
        } else {
            if recent.len() == self.window {
                self.front.pop();
            }
            self.front.insert(self.keep, j);
        }
    }

    // Always check the bounds and path. Use the priced and recent
    // inequalities to refine small violations, then allow one pass
    // over the entire pool per child.
    fn violated(&self, model: &Model, x: &Point, scan: &mut bool) -> Option<usize> {
        let mut most = 1e-6;
        let mut index = None;

        for (i, (&value, e)) in x.iter().zip(&model.edges).enumerate() {
            if -value > most {
                most = -value;
                index = Some(2 * i);
            }
            if value - f64::from(e.width) > most {
                most = value - f64::from(e.width);
                index = Some(2 * i + 1);
            }
        }
        if most < 0.05 {
            for &j in &self.front {
                let v = self.rows[j].violation(x);

                if v > most {
                    most = v;
                    index = Some(j);
                }
            }
        }
        for (j, r) in self.rows[self.end..].iter().enumerate() {
            let v = r.violation(x);

            if v > most {
                most = v;
                index = Some(self.end + j);
            }
        }

        if index.is_none() && *scan {
            *scan = false;

            for (j, row) in self.rows[..self.end]
                .iter()
                .enumerate()
                .skip(2 * model.edges.len())
            {
                let v = row.violation(x);

                if v > most {
                    most = v;
                    index = Some(j);
                }
            }
        }

        index
    }

    // Some(true) is a checked cutoff, Some(false) asks for another
    // disjunction. Any failure to certify a leaf abandons this proof.
    fn closed(
        &mut self,
        model: &Model,
        basis: &mut Basis,
        target: i64,
        budget: &mut Budget<'_>,
    ) -> Option<bool> {
        budget.begin()?;

        let mut scan = true;

        for pivot in 0..4096 {
            if basis.z >= target as f64 - 0.5 {
                return (basis.certify(model, &self.rows) >= target).then_some(true);
            }

            let Some(j) = self.violated(model, &basis.x, &mut scan) else {
                return Some(false);
            };
            self.touch(j);
            budget.pivot()?;

            if pivot == 0 {
                basis.fix(model, &self.rows, target);
            }

            let r = &self.rows[j];
            let a = basis.direction(r);
            let Some(k) = basis.leaving(&a[..model.edges.len()]) else {
                return basis.contradicts(model, &self.rows, &a, r).then_some(true);
            };

            let delta = f64::from(r.rhs) - r.activity(&basis.x);
            basis.replace(a, delta, j, r.stride, k);
        }
        None
    }
}

pub(super) fn prove(
    original: &Model,
    root: (Vec<Row>, Basis),
    mut target: i64,
    budget: &mut Budget<'_>,
    lower: &mut i64,
    mut evaluate: impl FnMut(&Phases) -> Option<i64>,
) -> Option<()> {
    if *lower >= target || budget.nodes == 0 || (budget.stop)() {
        return None;
    }
    let mut projection = project::reduce(original, root, budget)?;
    let mut splits = split::circuits(original, &projection);
    let model = &projection.model;
    let mut rows = std::mem::take(&mut projection.rows);

    for r in &mut rows {
        r.stride = r.stride(model);
    }

    let mut current = Basis::new(model);
    current.solve(model, &rows, &(0..rows.len()).collect::<Vec<_>>(), budget)?;
    *lower = (*lower).max(current.certify(model, &rows));

    if *lower >= target {
        return Some(());
    }

    let mut pool = Pool::new(model, rows, &current);
    let mut pending = Vec::new();
    let mut parents: Vec<Basis> = Vec::new();
    let mut closed = false;

    loop {
        // Only a first child needs a copy. For a second child swap
        // the saved parent back in and reuse the storage on descent.
        let (choice, high, first) = if closed {
            let Some((choice, high, len)) = pending.pop() else {
                *lower = target;
                return Some(());
            };
            pool.rows.truncate(len);
            std::mem::swap(&mut current, &mut parents[pending.len()]);
            (choice, high, false)
        } else {
            if pool.rows.len() - pool.end >= 256 || pending.len() >= 96 {
                return None;
            }

            let Some(choice) = split::choose(&splits, model.period, &current.x) else {
                // A leaf may exhibit a better timetable. Earlier cutoffs
                // and fixed slacks still hold for a smaller target.
                let phases = projection.phases(original, &current.x)?;
                target = target.min(evaluate(&phases)?);

                if current.certify(model, &pool.rows) < target {
                    return None;
                }
                closed = true;
                continue;
            };
            let high = choice.fraction >= 0.5;

            if pending.len() == parents.len() {
                parents.push(current.clone());
            } else {
                parents[pending.len()].restore(&current);
            }

            (choice, high, true)
        };

        let mut row = choice.branch(&splits, high);
        row.stride = row.stride(model);
        let z = current.z;

        pool.rows.push(row);
        closed = pool.closed(model, &mut current, target, budget)?;
        let gap = target as f64 - z;
        let gain = if closed {
            gap
        } else {
            (current.z - z).min(gap)
        };
        choice.record(&mut splits, high, gain, closed);

        if first {
            pending.push((choice, !high, pool.rows.len() - 1));
        }
    }
}
