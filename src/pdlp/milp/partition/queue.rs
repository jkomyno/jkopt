//! A bounded best-bound frontier for large binary partitions.

use super::{Problem, Simplex};
use crate::pdlp::{Backend, Solver, simplex::PartitionBasis};
use std::rc::Rc;

#[derive(Clone, Copy)]
pub(in crate::pdlp::milp) enum Decision {
    Pair(usize, usize),
    Column(usize),
}

use Decision::{Column, Pair};

struct Child {
    bound: f64,
    path: Vec<(Decision, bool)>,
    parent: Rc<PartitionBasis>,
}

#[derive(Default)]
pub(in crate::pdlp::milp) struct Queue {
    current: Vec<(Decision, bool)>,
    open: Vec<Child>,
    removed: Vec<usize>,
}

impl Queue {
    // Ryan-Foster branching. In a partition the mass shared between
    // two rows is either zero or one. Favor balanced disjunctions and
    // pairs with mass spread across several alternative columns.
    pub(in crate::pdlp::milp) fn propose(
        &self,
        solver: &Solver,
        m: usize,
        x: &[f64],
        stop: impl Fn() -> bool,
    ) -> Option<Decision> {
        if self.open.len() + 2 > (4 * m).min(1024) || self.current.len() >= 32 {
            return None;
        }

        let Backend::Simplex(simplex) = &solver.backend else {
            return None;
        };

        let a = solver.problem().constraints();

        let mut mass = vec![0.; m];

        let mut largest = vec![0_f64; m];
        let mut best = None;
        let mut score = 0.;
        let mut work = a.nnz().saturating_mul(64);

        'rows: for i in 0..m {
            if stop() {
                return None;
            }

            mass.fill(0.);
            largest.fill(0.);

            for &col in a.row(i).0 {
                let v = x[col as usize];

                if v <= 0. {
                    continue;
                }

                let rows = simplex.column_rows(col as usize);

                if work < rows.len() {
                    break 'rows;
                }
                work -= rows.len();

                for &row in rows {
                    let j = row as usize;

                    if j > i && j < m {
                        mass[j] += v;
                        largest[j] = largest[j].max(v);
                    }
                }
            }

            for j in i + 1..m {
                let v = mass[j];

                if v > 1e-6 && v < 1. - 1e-6 {
                    let weight = v * (1. - v) * (1. + v - largest[j]);

                    if weight > score {
                        score = weight;
                        best = Some(Pair(i, j));
                    }
                }
            }
        }
        best
    }

    pub(in crate::pdlp::milp) fn split(&mut self, pair: Decision, bound: f64, simplex: &Simplex) {
        let parent = Rc::new(simplex.partition_basis());

        for together in [false, true] {
            let mut path = self.current.clone();
            path.push((pair, together));
            self.open.push(Child {
                bound,
                path,
                parent: Rc::clone(&parent),
            });
        }
    }

    // Follow the rounded child in place during a dive. Otherwise
    // compare both children with all open bounds.
    pub(in crate::pdlp::milp) fn column(
        &mut self,
        j: usize,
        up: bool,
        dive: bool,
        bound: f64,
        simplex: &Simplex,
    ) -> bool {
        // A saved basis keeps one basic index, weight and status per
        // row. Cap their combined row count even for tall systems.
        let limit = (1 << 20) / simplex.basis().1.len().max(1);

        if self.open.len() + 2 > limit.min(1024) || self.current.len() >= 64 {
            return false;
        }
        self.split(Column(j), bound, simplex);

        if dive {
            let k = self.open.len() - 2 + usize::from(up);
            self.current = self.open.swap_remove(k).path;

            if !up {
                self.removed.push(j);
            }
        }
        true
    }

    // Together excludes the symmetric difference, apart excludes the
    // intersection. Undo only live columns removed by the previous path,
    // preserving zeros proved at the root even across overlapping pairs.
    fn apply(&mut self, p: &Problem, lo: &mut [f64], hi: &mut [f64]) {
        for j in self.removed.drain(..) {
            hi[j] = 1.;
        }

        let a = p.constraints();

        for &(choice, together) in &self.current {
            let (i, j) = match choice {
                Column(j) => {
                    if together {
                        lo[j] = 1.;
                    } else {
                        hi[j] = 0.;
                        self.removed.push(j);
                    }

                    continue;
                }
                Pair(i, j) => (i, j),
            };

            for (u, v) in [(i, j), (j, i)] {
                let other = a.row(v).0;

                for &col in a.row(u).0 {
                    let k = col as usize;

                    if hi[k] > 0. && other.binary_search(&col).is_ok() != together {
                        hi[k] = 0.;
                        self.removed.push(k);
                    }
                }

                if !together {
                    break;
                }
            }
        }
    }

    pub(in crate::pdlp::milp) fn next(
        &mut self,
        lo: &mut [f64],
        hi: &mut [f64],
        solver: &mut Solver,
    ) -> Option<f64> {
        let (k, _) = self
            .open
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| a.bound.total_cmp(&b.bound))?;
        let Child {
            bound,
            path,
            parent,
        } = self.open.swap_remove(k);

        if let Backend::Simplex(simplex) = &mut solver.backend {
            simplex.restore_partition(&solver.problem, &parent);
        }

        for &(decision, _) in &self.current {
            if let Column(j) = decision {
                lo[j] = 0.;
            }
        }
        self.current = path;
        self.apply(solver.problem(), lo, hi);

        Some(bound)
    }

    pub(in crate::pdlp::milp) fn lower(&self, bound: f64) -> f64 {
        self.open.iter().fold(bound, |b, node| b.min(node.bound))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn pair_paths_partition_covers_and_preserve_root_zeros() {
        // All nonempty subsets of three rows, plus a disabled duplicate.
        let masks = [1, 2, 3, 4, 5, 6, 7, 7];
        let entries = masks.iter().enumerate().flat_map(|(j, &mask)| {
            (0..3)
                .filter(move |i| mask & (1 << i) != 0)
                .map(move |i| (i, j, 1.))
        });

        let mut hi = vec![1.; 8];
        hi[7] = 0.;
        let p = Problem::minimize(
            vec![1.; 8],
            Csr::from_triplets(3, 8, entries).unwrap(),
            Bounds::equal_to(vec![1.; 3]).unwrap(),
            Bounds::new(vec![0.; 8], hi.clone()).unwrap(),
        )
        .unwrap();

        let mut queue = Queue::default();
        let mut visits = [0; 128];

        for a in [true, false] {
            for b in [true, false] {
                queue.current = vec![(Pair(0, 1), a), (Pair(1, 2), b)];
                queue.apply(&p, &mut [0.; 8], &mut hi);
                assert_eq!(hi[7], 0.);

                for (mask, count) in visits.iter_mut().enumerate() {
                    if (0..7).all(|j| mask & (1 << j) == 0 || hi[j] == 1.) {
                        *count += 1;
                    }
                }
            }
        }

        for (mask, count) in visits.iter().enumerate() {
            let x: Vec<_> = (0..8).map(|j| f64::from(mask & (1 << j) != 0)).collect();

            if (0..3).all(|i| p.constraints().row_dot(i, &x) == 1.) {
                assert_eq!(*count, 1, "cover {mask}");
            }
        }
    }
}
