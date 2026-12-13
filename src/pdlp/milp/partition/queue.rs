//! A bounded best-bound frontier for large binary partitions.

use super::Simplex;
use crate::pdlp::simplex::PartitionBasis;
use std::rc::Rc;

struct Child {
    bound: f64,
    path: Vec<(usize, f64)>,
    parent: Rc<PartitionBasis>,
}

#[derive(Default)]
pub(in crate::pdlp::milp) struct Queue {
    current: Vec<(usize, f64)>,
    open: Vec<Child>,
}

impl Queue {
    // Once the queue is full, finish a subtree by depth-first search
    // before switching again. Only unfixed binary columns can branch.
    pub(in crate::pdlp::milp) fn split(&mut self, j: usize, bound: f64, simplex: &Simplex) -> bool {
        if self.open.len() >= 255 || self.current.len() >= 32 {
            return false;
        }

        let parent = Rc::new(simplex.partition_basis());

        for v in [0., 1.] {
            let mut child = self.current.clone();
            child.push((j, v));
            self.open.push(Child {
                bound,
                path: child,
                parent: Rc::clone(&parent),
            });
        }
        true
    }

    pub(in crate::pdlp::milp) fn next(
        &mut self,
        lo: &mut [f64],
        hi: &mut [f64],
        solver: &mut crate::pdlp::Solver,
    ) -> Option<f64> {
        let (k, _) = self
            .open
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| a.bound.total_cmp(&b.bound))?;
        let Child {
            bound,
            path: child,
            parent,
        } = self.open.swap_remove(k);

        if let crate::pdlp::Backend::Simplex(simplex) = &mut solver.backend {
            simplex.restore_partition(&solver.problem, &parent);
        }

        for &(j, _) in &self.current {
            lo[j] = 0.;
            hi[j] = 1.;
        }
        for &(j, v) in &child {
            lo[j] = v;
            hi[j] = v;
        }
        self.current = child;

        Some(bound)
    }

    pub(in crate::pdlp::milp) fn lower(&self, bound: f64) -> f64 {
        self.open.iter().fold(bound, |b, node| b.min(node.bound))
    }
}
