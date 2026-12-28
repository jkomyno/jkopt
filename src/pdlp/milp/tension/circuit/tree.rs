//! Recover the tree of a signed fundamental cycle matrix. Each column
//! starts as a separate edge. Within any component already joined, a
//! row must be a single directed path. Only the order of its disconnected
//! pieces remains to be chosen.

use super::{LIMIT, bits};

#[derive(Clone, Copy, Default)]
pub(super) struct Path {
    pub(super) edges: u64,
    pub(super) reversed: u64,
}

#[derive(Clone, Copy)]
pub(super) struct Forest {
    vertex: [u8; 2 * LIMIT],
    component: [u8; 2 * LIMIT],
}

impl Forest {
    fn join(&mut self, a: usize, b: usize) {
        let old = self.component[b];
        let new = self.component[a];

        for (v, c) in self.vertex.iter_mut().zip(&mut self.component) {
            if *v as usize == b {
                *v = a as u8;
            }

            if *c == old {
                *c = new;
            }
        }
    }

    fn ends(&self, path: Path) -> Option<(u128, u128)> {
        let (mut starts, mut ends) = (0_u128, 0_u128);

        for i in bits(path.edges) {
            let a = 2 * i + (path.reversed >> i & 1) as usize;
            starts |= 1_u128 << self.vertex[a];
            ends |= 1_u128 << self.vertex[a ^ 1];
        }

        if starts.count_ones() != path.edges.count_ones()
            || ends.count_ones() != path.edges.count_ones()
        {
            return None;
        }
        Some((starts & !ends, ends & !starts))
    }

    fn connect(
        self,
        paths: &[Path],
        remaining: &mut usize,
        stop: &dyn Fn() -> bool,
    ) -> Option<Self> {
        if *remaining == 0 || (remaining.is_multiple_of(32) && stop()) {
            return None;
        }

        *remaining -= 1;
        let mut choice = None;
        let mut size = u32::MAX;

        for &path in paths {
            let (mut starts, ends) = self.ends(path)?;
            let n = starts.count_ones();

            if n <= 1 {
                continue;
            }

            // No later join can reconnect two branches of the same
            // tree without introducing a cycle.
            let mut used = 0_u64;
            let source = starts;

            while starts != 0 {
                let v = starts.trailing_zeros() as usize;
                starts &= starts - 1;
                let b = 1_u64 << self.component[v];

                if used & b != 0 {
                    return None;
                }
                used |= b;
            }

            if n < size {
                size = n;
                choice = Some((source, ends));
            }
        }
        let Some((mut starts, mut ends)) = choice else {
            return Some(self);
        };

        // Choose which path follows the first piece, or place this
        // piece last by attaching a predecessor to its start.
        let first = starts.trailing_zeros() as usize;
        let mut last = None;
        let mut rest = ends;

        while rest != 0 {
            let v = rest.trailing_zeros() as usize;
            rest &= rest - 1;

            if self.component[v] == self.component[first] {
                last = Some(v);
                break;
            }
        }
        let last = last?;
        starts &= starts - 1;
        ends &= !(1_u128 << last);

        for (mut others, after) in [(starts, true), (ends, false)] {
            while others != 0 {
                let v = others.trailing_zeros() as usize;
                others &= others - 1;

                if *remaining == 0 {
                    return None;
                }

                let mut next = self;

                if after {
                    next.join(last, v);
                } else {
                    next.join(v, first);
                }
                if let Some(tree) = next.connect(paths, remaining, stop) {
                    return Some(tree);
                }
            }
        }
        None
    }

    pub(super) fn edge(&self, i: usize) -> (usize, usize) {
        (self.vertex[2 * i] as usize, self.vertex[2 * i + 1] as usize)
    }

    pub(super) fn chord(&self, path: Path) -> Option<(usize, usize)> {
        let (a, b) = self.ends(path)?;
        (a.count_ones() == 1 && b.count_ones() == 1)
            .then_some((b.trailing_zeros() as usize, a.trailing_zeros() as usize))
    }
}

pub(super) fn recover(width: usize, paths: &[Path], stop: &dyn Fn() -> bool) -> Option<Forest> {
    let mut frequency = [0; LIMIT];

    let mut intersections = vec![u64::MAX; width * width];

    for path in paths {
        for i in bits(path.edges) {
            frequency[i] += 1;

            for j in bits(path.edges & ((1 << i) - 1)) {
                intersections[i * width + j] &= path.edges;
            }
        }
    }

    // Every path through two edges contains the whole segment between
    // them. An intersection of size two therefore implies adjacency.
    let mut work = paths.to_vec();

    for i in 0..width {
        for j in 0..i {
            let edges = (1 << i) | (1 << j);

            if intersections[i * width + j] == edges {
                let p = paths.iter().find(|p| p.edges & edges == edges)?;
                work.push(Path {
                    edges,
                    reversed: p.reversed & edges,
                });
            }
        }
    }

    work.sort_unstable_by_key(|p| {
        (
            std::cmp::Reverse(bits(p.edges).map(|i| frequency[i]).sum::<usize>()),
            p.edges.count_ones(),
            p.edges,
            p.reversed.min(p.edges ^ p.reversed),
        )
    });
    let initial = Forest {
        vertex: std::array::from_fn(|i| i as u8),
        component: std::array::from_fn(|i| (i / 2) as u8),
    };
    let mut tree = initial.connect(&work, &mut 4096, stop)?;
    // Independent components can shift their clocks freely. Identify
    // one vertex in each with a common origin, preserving all paths.
    let root = tree.vertex[0] as usize;

    for i in 1..width {
        let v = tree.vertex[2 * i] as usize;

        if tree.component[v] != tree.component[root] {
            tree.join(root, v);
        }
    }

    let mut index = [u8::MAX; 2 * LIMIT];
    let mut count = 0;

    for v in &mut tree.vertex[..2 * width] {
        let slot = &mut index[*v as usize];

        if *slot == u8::MAX {
            *slot = count;
            count += 1;
        }

        *v = *slot;
    }

    (count as usize == width + 1).then_some(tree)
}
