//! Prove a lower bound by excluding every integral schedule below a
//! decreasing target. Reoptimize only a working subset of cuts. The subset
//! can change freely since each terminal decision is checked against
//! its actual basis rows and the current branch path.

use super::basis::{Pending, Step};
use super::{Basis, Budget, Model, Phases, Row, Violation, project, split};

const RECENT: usize = 3 * super::LIMIT / 2;

struct Pool {
    rows: Vec<Row>,
    start: usize,
    end: usize,
    front: [u16; RECENT],
    used: usize,
    window: usize,
    // Closed children may stop partway through an update batch.
    // Reuse the storage, discarding the batch before each child LP.
    pending: Pending,
}

impl Pool {
    fn new(model: &Model, rows: Vec<Row>) -> Self {
        // The set of useful cycles changes as windings become fixed.
        // Keep a small window proportional to the number of events.
        let window = 3 * model.n / 2;
        debug_assert!((1..=RECENT).contains(&window));

        Self {
            start: 2 * model.edges.len(),
            end: rows.len(),
            rows,
            front: [0; RECENT],
            used: 0,
            window,
            pending: Pending::new(),
        }
    }

    fn touch(&mut self, j: usize) {
        if !(self.start..self.end).contains(&j) {
            return;
        }

        let j = u16::try_from(j).expect("bounded cut pool");
        let pos = self.front[..self.used]
            .iter()
            .position(|&k| k == j)
            .unwrap_or_else(|| {
                self.used = (self.used + 1).min(self.window);
                self.used - 1
            });

        // On a miss the last slot is either unused or the oldest cut.
        self.front[..=pos].rotate_right(1);
        self.front[0] = j;
    }

    // Let recent cuts compete with the bounds and branch path on every
    // pivot. Allow one pass over the entire pool per child.
    fn violated(&self, mut worst: Violation, basis: &Basis, scan: &mut bool) -> Option<usize> {
        for &key in &self.front[..self.used] {
            let j = usize::from(key);
            basis.price_cut(&mut worst, j, &self.rows[j]);
        }
        for (i, row) in self.rows[self.end..].iter().enumerate() {
            basis.price_cut(&mut worst, self.end + i, row);
        }

        if worst.row.is_none() && *scan {
            *scan = false;

            for (i, row) in self.rows[self.start..self.end].iter().enumerate() {
                basis.price_cut(&mut worst, self.start + i, row);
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
        work: &mut super::basis::Direction,
        budget: &mut Budget<'_>,
    ) -> Option<bool> {
        budget.begin()?;

        let mut scan = true;

        self.pending.reset();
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
            let prepared = pivot == 0 && first_child && self.rows[last].violation(&basis.x) > 1e-6;
            let row = if prepared {
                Some(last)
            } else {
                self.violated(bounds, basis, &mut scan)
            };
            let Some(j) = row else {
                self.pending.finish(basis);
                return Some(false);
            };
            self.touch(j);

            let remaining = budget.remaining_after_pivot()?;

            let r = &self.rows[j];

            if !prepared {
                self.pending.direction(basis, r, a);
            }

            let delta = f64::from(r.rhs) - r.activity(&basis.x);
            let gap = target as f64 - basis.z;
            let step = basis.pricing(&a[..model.edges.len()], |y| {
                delta * y >= gap - 0.5 && basis.priced(model, &self.rows, r, a, y) >= target
            });

            if let Step::Cutoff = step {
                return Some(true);
            }

            budget.steps = remaining;

            let Step::Exchange(k) = step else {
                return basis.contradicts(model, &self.rows, a, r).then_some(true);
            };

            bounds = basis.replace(a, delta, j, r.stride, k, &mut self.pending);
            self.rows[j].slot = k as u8;
        }
        None
    }
}

// If the second child already has a certificate we need neither
// a checkpoint nor a rollback. Defer the gain observation so that
// the first child still sees only evidence from earlier searches.
enum Resume {
    Restore {
        len: u16,
        target: i64,
        checkpoint: super::basis::Checkpoint,
    },
    Record {
        z: f64,
    },
}

struct Sibling {
    choice: split::Choice,
    resume: Resume,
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
    let end = rows.len();
    current.solve(model, &mut rows, (first..end).collect(), budget)?;
    *lower = (*lower).max(current.certify(model, &rows));

    if *lower >= target {
        return Some(());
    }

    let mut pool = Pool::new(model, rows);
    let mut pending: Vec<Sibling> = Vec::new();

    let mut work = super::basis::Direction::new();
    let mut closed = false;

    loop {
        let returning = closed;
        let choice = if returning {
            let Some(sibling) = pending.pop() else {
                *lower = target;
                return Some(());
            };
            let choice = sibling.choice;

            match sibling.resume {
                Resume::Record { z } => {
                    choice.record(&mut splits, choice.fraction < 0.5, target as f64 - z, true);
                    continue;
                }
                Resume::Restore {
                    len,
                    target: previous,
                    checkpoint,
                } => {
                    pool.rows.truncate(usize::from(len));
                    current.restore(checkpoint);

                    if target < previous {
                        current.fix(model, &pool.rows, target);
                    }
                }
            }

            choice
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
            choice
        };

        let mut high = (choice.fraction >= 0.5) != returning;
        let mut row = choice.branch(&splits, high);
        let z = current.z;
        let mut other = pending.last().map_or(target, |s| s.lower.min(target));
        let mut resume = None;

        if !returning {
            if budget.nodes == 0 || budget.steps == 0 || (budget.stop)() {
                return None;
            }

            current.fix(model, &pool.rows, target);
            current.direction(&row, &mut work.0);

            let opposite = choice.branch(&splits, !high);
            let [near, far] = current.screen(model, &pool.rows, &row, &opposite, target, &work.0);

            if near {
                choice.record(&mut splits, high, target as f64 - z, true);
                high = !high;

                if far {
                    choice.record(&mut splits, high, target as f64 - z, true);
                    closed = true;
                    continue;
                }

                row = opposite;

                for v in &mut work.0[..model.edges.len()] {
                    *v = -*v;
                }
            } else if far {
                resume = Some(Resume::Record { z });
            } else {
                // If an earlier sibling blocks a global improvement
                // we need no additional bound for the second child.
                if other > *lower {
                    other = other.min(current.alternative(model, &pool.rows, &opposite, target));
                }

                let len = pool.rows.len().try_into().ok()?;

                resume = Some(Resume::Restore {
                    len,
                    target,
                    checkpoint: current.save(),
                });
            }
        }

        pool.rows.push(row);
        let outcome = pool.closed(model, &mut current, target, !returning, &mut work, budget);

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

        if let Some(resume) = resume {
            pending.push(Sibling {
                choice,
                resume,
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
    fn recent_cuts_move_to_the_front_and_evict_only_the_oldest() {
        let model = Model {
            n: 2,
            period: 10,
            edges: Vec::new(),
        };
        let mut pool = Pool::new(&model, vec![Row::new(1); 6]);

        for (row, want) in [
            (3, &[3][..]),
            (1, &[1, 3]),
            (3, &[3, 1]),
            (4, &[4, 3, 1]),
            (3, &[3, 4, 1]),
            (5, &[5, 3, 4]),
            (6, &[5, 3, 4]),
            (4, &[4, 5, 3]),
        ] {
            pool.touch(row);
            assert_eq!(&pool.front[..pool.used], want);
        }
    }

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

        let mut work = super::super::basis::Direction::new();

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

            let cp = basis.save();
            assert_eq!(
                pool.closed(&model, &mut basis, 5, false, &mut work, &mut budget),
                Some(false)
            );
            assert_eq!(pool.rows[index].slot, 1);
            assert_eq!(basis.tight(1), index);
            assert_eq!(basis.x[1], 2.);
            basis.restore(cp);
            assert_ne!(basis.tight(1), index);
            let mut scan = false;
            assert_eq!(
                pool.violated(basis.violated_bound(), &basis, &mut scan),
                Some(index)
            );

            // The same constraint now proves the cutoff directly.
            // Neither the old dual basis nor the pivot budget changes.
            let cp = basis.save();
            let steps = budget.steps;

            basis.direction(&cut, &mut work.0);
            assert_eq!(
                pool.closed(&model, &mut basis, 2, !recent, &mut work, &mut budget),
                Some(true)
            );
            assert_eq!(basis.certify(&model, &pool.rows), 0);
            assert_ne!(basis.tight(1), index);
            assert_eq!(budget.steps, steps);
            assert_eq!(basis.x[1], 0.);
            basis.restore(cp);
            assert_eq!(basis.certify(&model, &pool.rows), 0);

            // Inflate the proposed price without changing the model.
            // Paying for the residual prevents the spurious cutoff.
            let cp = basis.save();
            basis.price[1] = 100.;
            assert_eq!(
                pool.closed(&model, &mut basis, 5, false, &mut work, &mut budget),
                None
            );
            assert_eq!(budget.steps, steps - 1);
            basis.restore(cp);

            // A floating estimate by itself cannot close a branch.
            let cp = basis.save();
            basis.z = 1.75;
            assert_eq!(
                pool.closed(&model, &mut basis, 2, false, &mut work, &mut budget),
                None
            );
            basis.restore(cp);
        }
    }
}
