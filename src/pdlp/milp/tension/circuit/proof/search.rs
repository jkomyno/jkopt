//! Prove a lower bound by excluding every integral schedule below a
//! decreasing target. Reoptimize only a working subset of cuts. The subset
//! can change freely since each terminal decision is checked against
//! its actual basis rows and the current branch path.

use super::{Basis, Budget, Model, Phases, Row, Violation, project, split};

struct Pool {
    rows: Vec<Row>,
    start: usize,
    end: usize,
    front: Vec<usize>,
    window: usize,
}

impl Pool {
    fn new(model: &Model, rows: Vec<Row>) -> Self {
        // The set of useful cycles changes as windings become fixed.
        // Keep a small window proportional to the number of events.
        let window = 3 * model.n / 2;

        Self {
            start: 2 * model.edges.len(),
            end: rows.len(),
            rows,
            front: Vec::with_capacity(window),
            window,
        }
    }

    fn touch(&mut self, j: usize) {
        if !(self.start..self.end).contains(&j) {
            return;
        }

        if let Some(i) = self.front.iter().position(|&k| k == j) {
            self.front[..=i].rotate_right(1);
        } else {
            if self.front.len() == self.window {
                self.front.pop();
            }
            self.front.insert(0, j);
        }
    }

    // Let recent cuts compete with the bounds and branch path on every
    // pivot. Allow one pass over the entire pool per child.
    fn violated(&self, mut worst: Violation, basis: &Basis, scan: &mut bool) -> Option<usize> {
        let x = &basis.x;

        for &j in &self.front {
            let row = &self.rows[j];

            // Only the current basis can confirm that a cut is tight.
            // A stale slot just costs an extra dot product.
            if basis.tight(row.slot as usize) == j {
                continue;
            }

            worst.consider(j, row.violation(x));
        }
        for (j, r) in self.rows[self.end..].iter().enumerate() {
            if basis.tight(r.slot as usize) == self.end + j {
                continue;
            }

            worst.consider(self.end + j, r.violation(x));
        }

        if worst.row.is_none() && *scan {
            *scan = false;

            for (j, row) in self.rows[self.start..self.end].iter().enumerate() {
                worst.consider(self.start + j, row.violation(x));
            }
        }

        worst.row
    }

    // Some(true) is a checked cutoff, Some(false) asks for another
    // disjunction. Any failure to certify a leaf abandons this proof.
    fn closed(
        &mut self,
        model: &Model,
        basis: &mut Basis,
        target: i64,
        first_child: bool,
        budget: &mut Budget<'_>,
    ) -> Option<bool> {
        budget.begin()?;

        let mut scan = true;
        let mut pending = super::basis::Pending::new(Some(target));
        let mut work = super::basis::Direction::new();
        let a = &mut work.0;

        let mut bounds = if first_child {
            Violation::NONE
        } else {
            basis.violated_bound()
        };

        for pivot in 0..4096 {
            if basis.at_cutoff(target) {
                return (basis.certify(model, &self.rows) >= target).then_some(true);
            }

            // On descent the parent has passed every bound, recent
            // cut and path check. Only the new inequality can fail
            // until the first pivot. On rollback the cut list may
            // have changed in the sibling, so always price it again.
            let last = self.rows.len() - 1;
            let row = if pivot == 0 && first_child && self.rows[last].violation(&basis.x) > 1e-6 {
                Some(last)
            } else {
                self.violated(bounds, basis, &mut scan)
            };
            let Some(j) = row else {
                pending.finish(basis);
                return Some(false);
            };
            self.touch(j);
            budget.pivot()?;

            let r = &self.rows[j];
            pending.direction(basis, r, a);
            let Some(k) = basis.leaving(&a[..model.edges.len()]) else {
                return basis.contradicts(model, &self.rows, a, r).then_some(true);
            };

            let delta = f64::from(r.rhs) - r.activity(&basis.x);
            bounds = basis.replace(a, delta, j, r.stride, k, Some(&mut pending));
            self.rows[j].slot = k as u8;
        }
        None
    }
}

struct Sibling {
    choice: split::Choice,
    len: usize,
    target: i64,
    // Minimum of the certified bounds of this and all earlier siblings.
    lower: i64,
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
    let first = 2 * model.edges.len();
    current.solve(model, &rows, first..rows.len(), budget)?;
    *lower = (*lower).max(current.certify(model, &rows));

    if *lower >= target {
        return Some(());
    }

    let mut pool = Pool::new(model, rows);
    let mut pending: Vec<Sibling> = Vec::new();

    let mut closed = false;

    loop {
        // Save on the first child and roll back before the second.
        // Changes in the second child belong to the next outer fork.
        let (choice, first) = if closed {
            let Some(sibling) = pending.pop() else {
                *lower = target;
                return Some(());
            };
            pool.rows.truncate(sibling.len);
            current.restore();

            if target < sibling.target {
                current.fix(model, &pool.rows, target);
            }

            (sibling.choice, false)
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

            // The parent certificate can fix the same slacks in both
            // subtrees. Revisit it on restore only for a tighter cutoff.
            current.fix(model, &pool.rows, target);
            current.save();

            (choice, true)
        };

        // Try the closer multiple first, the other on restore.
        let high = first == (choice.fraction >= 0.5);
        let row = choice.branch(&splits, high);
        let z = current.z;

        // The global bound can rise only when every other open
        // subtree also has a stronger bound. As soon as one blocks
        // an increase, skip pricing siblings until its rollback.
        let mut other = pending.last().map_or(target, |s| s.lower.min(target));

        if first && other > *lower {
            let alternative = choice.branch(&splits, !high);
            other = other.min(current.alternative(model, &pool.rows, &alternative, target));
        }

        pool.rows.push(row);
        let outcome = pool.closed(model, &mut current, target, first, budget);

        if other > *lower {
            // Even a partially optimized basis can supply a checked
            // dual bound. A closed subtree has no cheaper schedule.
            let certified = if outcome == Some(true) {
                target
            } else {
                current.certify(model, &pool.rows)
            };
            *lower = (*lower).max(other.min(certified));

            if *lower >= target {
                return Some(());
            }
        }

        closed = outcome?;
        let gap = target as f64 - z;
        let gain = if closed {
            gap
        } else {
            (current.z - z).min(gap)
        };
        choice.record(&mut splits, high, gain, closed);

        if first {
            pending.push(Sibling {
                choice,
                len: pool.rows.len() - 1,
                target,
                lower: other,
            });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::Edge;
    use super::*;

    #[test]
    fn restoring_a_parent_reprices_pivoted_cuts_and_branch_rows() {
        let model = Model {
            n: 3,
            period: 10,
            edges: (0..2)
                .map(|j| Edge {
                    a: j,
                    b: j + 1,
                    origin: 0,
                    width: 7,
                    price: 1,
                    column: j,
                })
                .collect(),
        };
        let mut basis = Basis::new(&model);
        let mut budget = Budget {
            nodes: 10,
            steps: 100,
            stop: &|| false,
        };

        let mut cut = Row::new(2);
        cut.push(1, 1).unwrap();
        let cut = cut.finish().unwrap();

        for recent in [true, false] {
            let mut rows = model.bounds(0);
            let index = rows.len();

            if recent {
                rows.push(cut);
            }
            let mut pool = Pool::new(&model, rows);

            if recent {
                pool.touch(index);
            } else {
                pool.rows.push(cut);
            }

            basis.save();
            assert_eq!(
                pool.closed(&model, &mut basis, 5, false, &mut budget),
                Some(false)
            );
            assert_eq!(pool.rows[index].slot, 1);
            assert_eq!(basis.tight(1), index);
            assert_eq!(basis.x[1], 2.);
            basis.restore();
            assert_ne!(basis.tight(1), index);
            let mut scan = false;
            assert_eq!(
                pool.violated(basis.violated_bound(), &basis, &mut scan),
                Some(index)
            );

            // The very same pivot now proves the cutoff. Leave the
            // primal point alone and certify from the new dual basis.
            basis.save();
            assert_eq!(
                pool.closed(&model, &mut basis, 2, !recent, &mut budget),
                Some(true)
            );
            assert_eq!(basis.certify(&model, &pool.rows), 2);
            assert_eq!(basis.x[1], 0.);
            basis.restore();
            assert_eq!(basis.certify(&model, &pool.rows), 0);

            // A floating estimate by itself cannot close a branch.
            basis.save();
            basis.z = 1.75;
            assert_eq!(pool.closed(&model, &mut basis, 2, false, &mut budget), None);
            basis.restore();
        }
    }
}
