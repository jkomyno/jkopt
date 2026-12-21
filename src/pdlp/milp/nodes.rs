//! Open nodes parked outside the current plunge, ordered by their bounds.

use super::Branch;
use crate::pdlp::simplex::PackedBasis;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::rc::Rc;

/// Parked nodes take about 170 bytes each with their decisions. Beyond
/// this count the search backtracks depth-first until parked nodes close.
const CAPACITY: usize = 1 << 20;

/// Parent bases of parked nodes may hold this many bytes in total. A node
/// parked beyond it resumes from the basis of the last node solved.
const BASES: usize = 64 << 20;

/// One branching decision on the way from the root box to an open node.
/// Siblings share the decisions above them.
struct Change {
    col: usize,
    value: f64,
    bounds: (f64, f64),
    parent_objective: f64,
    parent: Option<Rc<Change>>,
}

// A deep tree makes a long chain. Unlink it iteratively, not recursively.
impl Drop for Change {
    fn drop(&mut self) {
        let mut next = self.parent.take();

        while let Some(link) = next {
            next = Rc::into_inner(link).and_then(|mut change| change.parent.take());
        }
    }
}

struct Open {
    bound: f64,
    last: Rc<Change>,
    basis: Option<PackedBasis>,
}

impl PartialEq for Open {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Open {}

impl PartialOrd for Open {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

// The heap pops its maximum, so the weakest bound must compare greatest.
impl Ord for Open {
    fn cmp(&self, other: &Self) -> Ordering {
        other.bound.total_cmp(&self.bound)
    }
}

#[derive(Default)]
pub(super) struct Pool {
    heap: BinaryHeap<Open>,
    // The chain of the last resumed node and the path entries it covers.
    // Parking again links new decisions to it instead of copying it.
    resumed: Option<(Rc<Change>, usize)>,
    stored: usize,
}

// Exchange a decision with the box on its other side. Walk towards
// the root to undo a path and towards the leaf to replay it. A column
// can occur several times, each with a different parent interval.
fn swap_bounds(branch: &mut Branch, lo: &mut [f64], hi: &mut [f64]) {
    std::mem::swap(&mut branch.original.0, &mut lo[branch.col]);
    std::mem::swap(&mut branch.original.1, &mut hi[branch.col]);
}

impl Pool {
    /// Whether another park could exceed the node budget.
    pub fn full(&self) -> bool {
        self.heap.len() >= CAPACITY
    }

    /// Whether parked nodes can keep this many more bytes of parent bases.
    pub fn keeps(&self, bytes: usize) -> bool {
        self.stored + bytes <= BASES
    }

    /// The weakest bound of a parked node, or infinity.
    pub fn lower(&self) -> f64 {
        self.heap.peek().map_or(f64::INFINITY, |node| node.bound)
    }

    /// Restores the root box and parks every open sibling on the path.
    pub fn park(&mut self, path: &mut Vec<Branch>, lo: &mut [f64], hi: &mut [f64]) {
        for branch in path.iter_mut().rev() {
            swap_bounds(branch, lo, hi);
        }

        let (mut prefix, shared) = self
            .resumed
            .take()
            .map_or((None, 0), |(chain, len)| (Some(chain), len));

        debug_assert!(path[..shared].iter().all(|b| b.sibling.is_none()));

        // Only ancestors of a pending sibling need a new shared link.
        let Some(last) = path.iter().rposition(|b| b.sibling.is_some()) else {
            path.clear();
            return;
        };

        for (i, branch) in path.drain(..).enumerate().take(last + 1).skip(shared) {
            let link = |bounds, parent: &Option<Rc<Change>>| {
                Rc::new(Change {
                    col: branch.col,
                    value: branch.value,
                    bounds,
                    parent_objective: branch.parent_objective,
                    parent: parent.clone(),
                })
            };

            if let Some(sibling) = branch.sibling {
                let basis = branch.packed.filter(|basis| self.keeps(basis.bytes()));
                self.stored += basis.as_ref().map_or(0, PackedBasis::bytes);
                self.heap.push(Open {
                    bound: branch.bound,
                    last: link(sibling, &prefix),
                    basis,
                });
            }

            if i < last {
                prefix = Some(link(branch.original, &prefix));
            }
        }
    }

    /// Moves to the parked node with the weakest bound and returns that bound
    /// with its parent's basis, if kept. The path must be empty, so the box
    /// is the root box.
    pub fn resume(
        &mut self,
        path: &mut Vec<Branch>,
        lo: &mut [f64],
        hi: &mut [f64],
    ) -> Option<(f64, Option<PackedBasis>)> {
        debug_assert!(path.is_empty());
        let node = self.heap.pop()?;

        let mut link = Some(&node.last);
        while let Some(change) = link {
            path.push(Branch {
                col: change.col,
                value: change.value,
                original: change.bounds,
                sibling: None,
                saved: None,
                packed: None,
                parent_objective: change.parent_objective,
                bound: node.bound,
            });
            link = change.parent.as_ref();
        }

        path.reverse();

        for branch in path.iter_mut() {
            swap_bounds(branch, lo, hi);
        }

        self.resumed = Some((node.last, path.len()));
        self.stored -= node.basis.as_ref().map_or(0, PackedBasis::bytes);

        Some((node.bound, node.basis))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replay_repeated_column_and_park_again_with_shared_prefix() {
        let branch = |original, sibling, bound| Branch {
            col: 0,
            value: 0.5,
            original,
            sibling: Some(sibling),
            saved: None,
            packed: None,
            parent_objective: 0.,
            bound,
        };

        let mut path = vec![
            branch((0., 9.), (6., 9.), 4.),
            branch((0., 5.), (0., 2.), 1.),
        ];

        let mut lo = [3.];
        let mut hi = [5.];
        let mut pool = Pool::default();
        pool.park(&mut path, &mut lo, &mut hi);
        assert!(path.is_empty());
        assert_eq!((lo, hi), ([0.], [9.]));
        assert_eq!(pool.resume(&mut path, &mut lo, &mut hi).unwrap().0, 1.);
        assert_eq!((lo, hi), ([0.], [2.]));
        assert_eq!(path[1].original, (0., 5.));

        path.push(branch((0., 2.), (2., 2.), 2.));
        hi[0] = 1.;
        pool.park(&mut path, &mut lo, &mut hi);
        assert_eq!(pool.resume(&mut path, &mut lo, &mut hi).unwrap().0, 2.);
        assert_eq!((lo, hi), ([2.], [2.]));
        assert_eq!(path[2].original, (0., 2.));
        pool.park(&mut path, &mut lo, &mut hi);
        assert_eq!(pool.resume(&mut path, &mut lo, &mut hi).unwrap().0, 4.);
        assert_eq!((lo, hi), ([6.], [9.]));
        assert_eq!(path[0].original, (0., 9.));
        assert_eq!(path.len(), 1);
    }
}
