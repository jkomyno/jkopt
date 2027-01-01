//! Choose between redundant representations of the same column.
//! A free coordinate can link two distinct bounded columns. Assigning
//! its entries to either is exact, but one choice can merge prices in
//! the same row or break a repeated pattern in the rest of the matrix.
//! The scores here never drop a row or relax an equality.

use super::{Link, Problem, identity, join};
use std::cmp::Reverse;

#[derive(Clone, Copy)]
struct Edge {
    copy: u32,
    owner: u32,
    negative: bool,
}

impl Edge {
    fn apply(self, links: &mut [Link]) {
        let link = &mut links[self.copy as usize];
        link.source = self.owner;
        link.negative = self.negative;
    }
}

// Separate short links from larger sums. Keep equalities last, so
// a pair of boundary periods can match despite a missing balance.
type Profile = [u32; 3];

struct Patterns {
    // One compressed list for each owner or disputed copy.
    // The first n+1 words index the lists within the same allocation.
    rows: Vec<u32>,
    known: Vec<Profile>,
}

impl Patterns {
    fn gather(
        p: &Problem,
        links: &[Link],
        anchors: &[Anchor],
        counters: &mut [(u32, u32)],
        stop: &impl Fn() -> bool,
    ) -> Option<Self> {
        let a = p.constraints();
        let sources = |i: usize| {
            a.row(i)
                .0
                .iter()
                .map(|&j| links[j as usize].source as usize)
        };

        // Borrow the unused overlap counts to size the index exactly.
        for i in 0..p.num_rows() {
            if i % 512 == 0 && stop() {
                return None;
            }
            if identity(p, i).is_none() {
                for j in sources(i) {
                    if anchors[j].needed() {
                        counters[j].1 += 1;
                    }
                }
            }
        }

        let n = links.len();
        let mut total = u32::try_from(n.checked_add(1)?).ok()?;

        for (_, offset) in counters.iter_mut() {
            total = total.checked_add(*offset)?;
            *offset = total;
        }
        let mut rows = vec![0; total as usize];
        rows[n] = total;

        for (x, (_, offset)) in rows.iter_mut().zip(counters) {
            *x = std::mem::take(offset);
        }
        // Fill backward to keep every list sorted, including repeated
        // appearances through copies that already have a unique owner.
        for i in (0..p.num_rows()).rev() {
            if i % 512 == 0 && stop() {
                return None;
            }
            if identity(p, i).is_none() {
                for j in sources(i) {
                    if anchors[j].needed() {
                        rows[j] -= 1;
                        let next = rows[j] as usize;
                        rows[next] = i as u32;
                    }
                }
            }
        }
        let mut patterns = Self {
            rows,
            known: Vec::new(),
        };

        for (j, anchor) in anchors.iter().enumerate() {
            if anchor.neighbors != 0 && !anchor.split {
                patterns.known.push(patterns.profile(p, j as u32));
            }
        }
        patterns.known.sort_unstable();
        patterns.known.dedup();
        Some(patterns)
    }

    fn rows(&self, j: u32) -> &[u32] {
        let j = j as usize;
        &self.rows[self.rows[j] as usize..self.rows[j + 1] as usize]
    }

    fn profile(&self, p: &Problem, j: u32) -> Profile {
        let mut counts = [0; 3];
        let bounds = p.row_bounds();

        for &i in self.rows(j) {
            let i = i as usize;
            let k = if bounds.lower()[i] == bounds.upper()[i] {
                2
            } else {
                usize::from(p.constraints().row(i).0.len() > 2)
            };
            counts[k] += 1;
        }
        counts
    }

    fn matches(&self, key: Profile) -> (i8, i8) {
        let broad = self
            .known
            .binary_search_by(|v| v[..2].cmp(&key[..2]))
            .is_ok();
        (
            i8::from(broad),
            i8::from(self.known.binary_search(&key).is_ok()),
        )
    }
}

#[derive(Clone, Copy, Default)]
struct Anchor {
    // Count surviving links, excluding edges to a single free copy.
    neighbors: u32,
    split: bool,
    integer: bool,
}

impl Anchor {
    fn needed(self) -> bool {
        self.split || self.neighbors != 0
    }
}

pub(super) fn resolve(
    p: &Problem,
    ids: &[usize],
    links: &mut [Link],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    for (j, t) in links.iter_mut().enumerate() {
        t.source = j as u32;
        t.negative = false;
    }

    let mut edges = Vec::new();

    let mut anchors = vec![Anchor::default(); links.len()];
    let mut internal = Vec::new();

    for &j in ids {
        anchors[j].integer = true;
    }

    for i in 0..p.num_rows() {
        if i % 512 == 0 && stop() {
            return None;
        }
        let Some((mut a, mut b, negative)) = identity(p, i) else {
            continue;
        };

        if !links[a].free {
            std::mem::swap(&mut a, &mut b);
        }
        if !links[a].free {
            anchors[a].neighbors += 1;
            anchors[b].neighbors += 1;
        } else if links[b].free {
            internal.push(i as u32);
        } else {
            edges.push(Edge {
                copy: a as u32,
                owner: b as u32,
                negative,
            });
        }
    }

    edges.sort_unstable_by_key(|e| (e.copy, e.owner));
    edges.dedup_by_key(|e| (e.copy, e.owner));

    // Apply all unambiguous assignments first, independent of row
    // order. Their entries are part of the evidence for other choices.
    let mut choices = 0;

    for range in edges.chunk_by(|a, b| a.copy == b.copy) {
        if let [edge] = range {
            edge.apply(links);
        } else {
            choices += 1;
            anchors[range[0].copy as usize].split = true;

            for edge in range {
                let owner = &mut anchors[edge.owner as usize];
                owner.split = true;
                owner.neighbors += 1;
            }
        }
    }

    if choices != 0 {
        choose(p, links, &edges, &anchors, choices, stop)?;
    }

    for i in internal {
        let (a, b, negative) = identity(p, i as usize)?;
        join(links, a, b, negative);
    }
    Some(())
}

fn choose(
    p: &Problem,
    links: &mut [Link],
    edges: &[Edge],
    anchors: &[Anchor],
    choices: usize,
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let a = p.constraints();

    // Count the other decisions shared by two sets of rows without
    // comparing every pair. The copy index timestamps each counter.
    let mut overlap = vec![(u32::MAX, 0u32); links.len()];
    let patterns = Patterns::gather(p, links, anchors, &mut overlap, stop)?;
    let mut selected = Vec::with_capacity(choices);
    let mut budget = a.nnz().saturating_mul(8);

    for range in edges.chunk_by(|a, b| a.copy == b.copy) {
        if range.len() < 2 {
            continue;
        }

        if stop() {
            return None;
        }

        let copy = range[0].copy;
        let extra = patterns.profile(p, copy);

        for &r in patterns.rows(copy) {
            let cols = a.row(r as usize).0;
            budget = budget.checked_sub(cols.len())?;

            for &j in cols {
                let t = &mut overlap[links[j as usize].source as usize];

                if t.0 != copy {
                    *t = (copy, 0);
                }

                t.1 += 1;
            }
        }

        let mut best = None;

        for &edge in range {
            let before = patterns.profile(p, edge.owner);
            let after = std::array::from_fn(|i| before[i] + extra[i]);
            let (wide, all) = patterns.matches(after);
            let (old, prior) = patterns.matches(before);
            let mut merges = 0;
            let mut shared = 0u64;

            for &r in patterns.rows(edge.owner) {
                let cols = a.row(r as usize).0;
                budget = budget.checked_sub(cols.len())?;

                for &j in cols {
                    let k = links[j as usize].source;
                    let (stamp, n) = overlap[k as usize];

                    if k == copy {
                        merges += 1;
                    } else if stamp == copy && k != edge.owner {
                        shared += u64::from(n);
                    }
                }
            }
            // On a tie, attach a simple bound or two-term inequality
            // to a leaf. Prefer a well-connected anchor for balances
            // and larger sums. For a pure junction count all uses.
            let size = patterns.rows(edge.owner).len();
            let degree = anchors[edge.owner as usize].neighbors as i64;
            let connectivity = match extra {
                [0, 0, 0] => degree + size as i64,
                [_, 0, 0] => -degree,
                _ => degree,
            };

            // A nonnegative leaf with no cost is a private slack.
            // Moving uses onto it would make its defining row survive
            // singleton projection and split the other column in two.
            let j = edge.owner as usize;
            let slack = degree == 1
                && size == 0
                && !anchors[j].integer
                && p.objective()[j] == 0.
                && p.var_bounds().lower()[j] == 0.
                && p.var_bounds().upper()[j] == f64::INFINITY;

            let score = (
                Reverse(merges),
                !slack,
                wide - old,
                all - prior,
                // Expose an implied integral column in prices and choice
                // rows before using shared terms to break a tie.
                anchors[edge.owner as usize].integer,
                shared,
                connectivity,
                Reverse(size),
                // If both orientations fit the evidence equally well,
                // keep inequality uses together. This can join a gate
                // to its capacity row while preserving a column that
                // participates only in balances.
                extra[0] + extra[1] != 0 && before[0] + before[1] != 0,
            );

            if best.is_none_or(|(key, _)| score > key) {
                best = Some((score, edge));
            }
        }

        selected.push(best?.1);
    }

    for edge in selected {
        edge.apply(links);
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn transpose_keeps_repeated_owners_and_skips_identity_rows() {
        let p = Problem::minimize(
            vec![0.; 6],
            Csr::from_triplets(
                5,
                6,
                [
                    (0, 0, 1.),
                    (0, 1, -1.),
                    (1, 0, 3.),
                    (1, 1, 1.),
                    (1, 2, 6.),
                    (2, 4, 1.),
                    (2, 2, 1.),
                    (2, 1, 1.),
                    (3, 4, 1.),
                    (4, 2, 1.),
                    (4, 5, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![0., 0., 1., 0., 0.], vec![0., 3., 1., 4., 5.]).unwrap(),
            Bounds::new(vec![0.; 6], vec![5.; 6]).unwrap(),
        )
        .unwrap();

        let links = [0, 0, 2, 3, 4, 5].map(|source| Link {
            source,
            negative: false,
            free: false,
        });

        let mut anchors = [Anchor::default(); 6];
        anchors[0].neighbors = 1;
        anchors[2].split = true;
        anchors[5].neighbors = 1;
        let mut scratch = [(u32::MAX, 0); 6];
        let index = Patterns::gather(&p, &links, &anchors, &mut scratch, &|| false).unwrap();
        assert_eq!(index.rows(0), [1, 1, 2]);
        assert_eq!(index.rows(2), [1, 2, 4]);
        assert!(index.rows(4).is_empty());
        assert_eq!(index.rows(5), [4]);
        assert_eq!(index.known, [[0, 2, 1], [1, 0, 0]]);
        assert_eq!(scratch, [(u32::MAX, 0); 6]);
        let second = std::cell::Cell::new(false);
        assert!(
            Patterns::gather(&p, &links, &anchors, &mut scratch, &|| second.replace(true))
                .is_none()
        );
    }
}
