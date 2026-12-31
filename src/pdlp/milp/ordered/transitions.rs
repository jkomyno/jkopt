//! Some assignments specify an order by implications between incoming
//! and outgoing alternatives, for example time slots at transfer points.
//! Acyclic transitions away from one vertex force a single tour. Keep the
//! last link in the subset table to account for different transfer costs.

use super::super::{Incumbent, Problem, binary_mask, candidate, degrees};

mod read;

#[derive(Default, Clone, Copy)]
struct Arc {
    from: usize,
    to: usize,
    cost: i64,
    begin: usize,
    end: usize,
    group: usize,
}

struct Tour {
    arcs: Vec<Arc>,
    next: Vec<u16>,
    groups: usize,
    n: usize,
}

impl Tour {
    fn after(&self, j: usize) -> &[u16] {
        let arc = self.arcs[j];
        &self.next[arc.begin..arc.end]
    }

    /// The two degree partitions force a union of disjoint cycles.
    /// If breaking at one vertex leaves an acyclic transition graph,
    /// every cycle must contain it, so there is exactly one cycle.
    fn depot(&self, ids: &[usize], stop: &dyn Fn() -> bool) -> Option<usize> {
        let mut degree = vec![0; self.arcs.len()];
        let mut open = Vec::with_capacity(ids.len());

        // An unrestricted transfer point is a good place to break a
        // cycle. Always check the full acyclicity condition below.
        let mut counts = [[0usize; 3]; 16];

        for &j in ids {
            let arc = self.arcs[j];
            counts[arc.from][0] += 1;
            counts[arc.to][1] += 1;
            counts[arc.to][2] += arc.end - arc.begin;
        }

        let mut roots: [usize; 16] = std::array::from_fn(|i| i);
        roots[..self.n].sort_unstable_by_key(|&v| {
            let [a, b, allowed] = counts[v];
            std::cmp::Reverse((allowed << 10) / (a * b))
        });

        for &root in &roots[..self.n] {
            if stop() {
                return None;
            }

            degree.fill(0);

            for &j in ids {
                if self.arcs[j].to != root {
                    for &k in self.after(j) {
                        degree[k as usize] += 1;
                    }
                }
            }

            open.extend(ids.iter().copied().filter(|&j| degree[j] == 0));
            let mut count = 0;

            while let Some(j) = open.pop() {
                count += 1;

                if self.arcs[j].to != root {
                    for &k in self.after(j) {
                        degree[k as usize] -= 1;

                        if degree[k as usize] == 0 {
                            open.push(k as usize);
                        }
                    }
                }
            }
            if count == ids.len() {
                return Some(root);
            }
        }
        None
    }

    // Arrival costs can differ even when all remaining transfer choices
    // are identical. In that case the optimal suffix after the arrival
    // is a function only of its successor list and the unvisited set.
    fn layout(&mut self, ids: &[usize]) -> (usize, usize, usize) {
        if self.groups * 2 < ids.len() {
            (1 << (self.n - 2), self.groups, self.next.len())
        } else {
            // When there are few ties it is cheaper to keep each arc
            // separate and exclude its origin as well as its destination.
            let mut edges = 0;

            for &j in ids {
                self.arcs[j].group = j;
                edges += self.after(j).len();
            }
            (1 << (self.n - 3), self.arcs.len(), edges)
        }
    }
}

// Delete a bit whose value is known from the arc itself.
fn omit(mask: usize, i: usize) -> usize {
    let low = (1 << i) - 1;
    (mask & low) | ((mask >> 1) & !low)
}

const INF: i64 = i64::MAX;

struct Search<'a> {
    tour: Tour,
    root: usize,
    table: Vec<i64>,
    width: usize,
    work: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    /// Cheapest completion beginning with j, with the destinations in
    /// 'left' still to visit after j. The root is implicit.
    fn price(&mut self, j: usize, left: usize) -> Option<i64> {
        let arc = self.tour.arcs[j];

        if arc.to == self.root {
            return Some(if left == 0 { arc.cost } else { INF });
        }
        let mask = if self.width == 1 << (self.root - 1) {
            omit(left, arc.to)
        } else if arc.from == self.root {
            0
        } else {
            omit(omit(left, arc.from.max(arc.to)), arc.from.min(arc.to))
        };

        let slot = arc.group * self.width + mask;

        if self.table[slot] == i64::MIN {
            self.work += 1;

            if self.work.is_multiple_of(256) && (self.stop)() {
                return None;
            }
            self.table[slot] = self.choose(j, left)?.0;
        }
        let cost = self.table[slot];
        Some(if cost == INF { INF } else { cost + arc.cost })
    }

    fn choose(&mut self, j: usize, left: usize) -> Option<(i64, usize)> {
        let arc = self.tour.arcs[j];
        let mut best = (INF, 0);

        for i in arc.begin..arc.end {
            let k = self.tour.next[i] as usize;
            let v = self.tour.arcs[k].to;

            if (v == self.root && left == 0) || left & (1 << v) != 0 {
                let cost = self.price(k, left & !(1 << v))?;

                if cost < best.0 {
                    best = (cost, k);
                }
            }
        }
        Some(best)
    }

    fn minimum(&mut self, ids: &[usize]) -> Option<(i64, Vec<f64>)> {
        let mut best = (INF, 0);
        let full = (1 << self.root) - 1;

        for &j in ids {
            let arc = self.tour.arcs[j];

            if arc.from == self.root {
                let cost = self.price(j, full ^ (1 << arc.to))?;

                if cost < best.0 {
                    best = (cost, j);
                }
            }
        }
        let (cost, mut j) = best;

        if cost == INF {
            return None;
        }

        let mut x = vec![0.; self.tour.arcs.len()];
        let mut left = full;

        loop {
            x[j] = 1.;
            let v = self.tour.arcs[j].to;

            if v == self.root {
                break;
            }
            left ^= 1 << v;
            j = self.choose(j, left)?.1;
        }
        Some((cost, x))
    }
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    if !(6..=3072).contains(&ids.len())
        || p.num_rows() > 8192
        || p.constraints().nnz() > 1_000_000
        || stop()
    {
        return None;
    }
    let binary = binary_mask(p.var_bounds(), ids)?;
    let (mut tour, lift) = read::tour(p, ids, &binary, &stop)?;
    let depot = tour.depot(ids, &stop)?;
    // Number the depot last so that it takes no space in subset masks.
    let root = tour.n - 1;
    let renumber = |v| {
        if v == depot {
            root
        } else if v == root {
            depot
        } else {
            v
        }
    };

    for &j in ids {
        let arc = &mut tour.arcs[j];
        arc.from = renumber(arc.from);
        arc.to = renumber(arc.to);
    }
    let (width, groups, edges) = tour.layout(ids);
    let entries = groups * width;

    if entries > 1_000_000 || edges > 50_000_000 / width {
        return None;
    }

    let mut search = Search {
        tour,
        root,
        table: vec![i64::MIN; entries],
        width,
        work: 0,
        stop: &stop,
    };
    let (price, mut x) = search.minimum(ids)?;
    let constant = lift.expand(p, &mut x);
    let optimum = p.offset() + constant + p.sense().sign() * price as f64 * lift.tick;

    candidate(p, x, ids, 0.).filter(|point| point.objective == optimum)
}

#[cfg(test)]
mod tests;
