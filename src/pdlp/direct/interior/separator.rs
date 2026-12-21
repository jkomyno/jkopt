//! Nested dissection of a sparse symmetric upper triangle.
//! Eliminate each side before the vertices that separate them.

use faer::sparse::SparseColMat;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    Outside,
    Left,
    Right,
    Boundary,
}

struct Graph<'a> {
    edges: Vec<&'a [usize]>,
    sorted: Vec<usize>,
    side: Vec<Side>,
    degree: Vec<usize>,
    queue: BinaryHeap<Reverse<(usize, usize)>>,
}

pub(super) fn order(matrix: &SparseColMat<usize, f64>) -> Option<Vec<usize>> {
    let n = matrix.ncols();

    if !(1024..=8192).contains(&n) || matrix.val().len() > 32 * n {
        return None;
    }
    // Store both directions consecutively by vertex. Use the offsets as
    // write cursors, then restore the row starts from the final offsets.
    let mut offsets = vec![0; n + 1];
    let adjacent = |j| {
        matrix.row_idx()[matrix.col_range(j)]
            .iter()
            .copied()
            .filter(move |&i| i != j)
    };

    for j in 0..n {
        for i in adjacent(j) {
            offsets[i + 1] += 1;
            offsets[j + 1] += 1;
        }
    }
    for j in 0..n {
        offsets[j + 1] += offsets[j];
    }
    let mut edges = vec![0; offsets[n]];

    for j in 0..n {
        for i in adjacent(j) {
            edges[offsets[i]] = j;
            offsets[i] += 1;
            edges[offsets[j]] = i;
            offsets[j] += 1;
        }
    }
    offsets.rotate_right(1);
    offsets[0] = 0;
    let mut graph = Graph {
        edges: offsets.windows(2).map(|p| &edges[p[0]..p[1]]).collect(),
        sorted: Vec::with_capacity(n),
        side: vec![Side::Outside; n],
        degree: vec![0; n],
        queue: BinaryHeap::new(),
    };

    let mut order: Vec<_> = (0..n).collect();
    graph.divide(&mut order, 0);
    Some(order)
}

impl Graph<'_> {
    fn divide(&mut self, vertices: &mut [usize], depth: usize) {
        if vertices.len() < 48 || depth >= 12 {
            vertices.sort_unstable_by_key(|&i| self.edges[i].len());
            return;
        }
        let mut best = vertices.len();
        let mut parts = (0, 0);
        let attempts = if depth < 2 { 4 } else { 1 };

        for start in 0..attempts {
            self.grow(vertices, vertices[start * vertices.len() / attempts]);
            let boundary = vertices
                .iter()
                .filter(|&&i| self.side[i] == Side::Boundary)
                .count();

            if boundary < best {
                best = boundary;
                self.sorted.clear();

                for side in [Side::Left, Side::Right, Side::Boundary] {
                    self.sorted
                        .extend(vertices.iter().copied().filter(|&i| self.side[i] == side));

                    if side == Side::Left {
                        parts = (self.sorted.len(), vertices.len() - boundary);
                    }
                }
            }
        }

        for &i in vertices.iter() {
            self.side[i] = Side::Outside;
        }

        if parts.0 == 0 || parts.0 == parts.1 {
            vertices.sort_unstable_by_key(|&i| self.edges[i].len());
            return;
        }

        vertices.copy_from_slice(&self.sorted);
        let (sides, boundary) = vertices.split_at_mut(parts.1);
        let (left, right) = sides.split_at_mut(parts.0);
        self.divide(left, depth + 1);
        self.divide(right, depth + 1);
        boundary.sort_unstable_by_key(|&i| self.edges[i].len());
    }

    fn grow(&mut self, vertices: &[usize], first: usize) {
        use Side::{Boundary, Left, Right};
        for &i in vertices {
            self.side[i] = Right;
        }

        for &i in vertices {
            self.degree[i] = self.edges[i]
                .iter()
                .filter(|&&j| self.side[j] == Right)
                .count();
        }

        self.queue.clear();

        let mut left = 0;
        let mut right = vertices.len();
        let mut seeds = std::iter::once(first).chain(vertices.iter().copied());

        while left < right {
            // Moving the cheapest boundary vertex introduces the fewest
            // additional neighbors into the separator.
            let i = if let Some(Reverse((degree, i))) = self.queue.pop() {
                if self.side[i] != Boundary || degree != self.degree[i] {
                    continue;
                }
                i
            } else {
                let Some(i) = seeds.find(|&i| self.side[i] == Right) else {
                    break;
                };

                right -= 1;
                i
            };
            let seed = self.side[i] == Right;
            self.side[i] = Left;
            left += 1;

            for &j in self.edges[i] {
                if self.side[j] != Right {
                    continue;
                }
                if seed {
                    self.degree[j] -= 1;
                }
                self.side[j] = Boundary;
                right -= 1;

                for &k in self.edges[j] {
                    if matches!(self.side[k], Right | Boundary) {
                        self.degree[k] -= 1;

                        if self.side[k] == Boundary {
                            self.queue.push(Reverse((self.degree[k], k)));
                        }
                    }
                }
                self.queue.push(Reverse((self.degree[j], j)));
            }
        }

        // Absorb a separator vertex into one side if this removes a
        // vertex or a single swap improves the balance.
        for _ in 0..8 {
            let mut changed = false;

            for &i in vertices {
                if self.side[i] != Boundary {
                    continue;
                }

                let mut l = self.edges[i]
                    .iter()
                    .copied()
                    .filter(|&j| self.side[j] == Left);

                let mut r = self.edges[i]
                    .iter()
                    .copied()
                    .filter(|&j| self.side[j] == Right);

                match (l.next(), r.next()) {
                    (None, _) => {
                        self.side[i] = Right;
                        right += 1;
                    }
                    (_, None) => {
                        self.side[i] = Left;
                        left += 1;
                    }
                    (Some(j), _) if left > right && l.next().is_none() => {
                        self.side[i] = Right;
                        self.side[j] = Boundary;
                        right += 1;
                        left -= 1;
                    }
                    (_, Some(j)) if right > left && r.next().is_none() => {
                        self.side[i] = Left;
                        self.side[j] = Boundary;
                        right -= 1;
                        left += 1;
                    }
                    _ => continue,
                }

                changed = true;
            }

            if !changed {
                break;
            }
        }
    }
}
