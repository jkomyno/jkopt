//! Rectangular layouts minimizing weighted Manhattan distances.
//! Vertex zero represents the container. Measure costs in half units
//! so that even and odd side lengths can be mixed without rounding.
//! Branch on a collision at the independently optimized positions of
//! the two axes. Each child inherits both optimal dual flows.

mod read;

use super::super::differences::Network;
use super::{Incumbent, Problem, candidate};

const K: usize = 13;

#[derive(Default)]
struct Axis {
    width: [i32; K],
    weight: [[i64; K]; K],
}

struct Layout {
    n: usize,
    axes: [Axis; 2],
}

impl Axis {
    fn network<'a>(&self, n: usize, stop: &'a dyn Fn() -> bool) -> Option<Network<'a, K>> {
        let span = self.width[0];
        let x = std::array::from_fn(|i| (span - self.width[i]) / 2);
        let mut net = Network::new(n, x, 2 * n * n, stop);

        for i in 1..n {
            net.push(0, i, span - self.width[i], i64::MAX)?;
            net.push(i, 0, 0, i64::MAX)?;

            for j in 0..i {
                let w = self.weight[i][j];

                if w == 0 {
                    continue;
                }

                // On an integer difference d, |2d-k| is the constant
                // hi-lo plus twice the distance to [lo,hi]. The
                // initial centered positions lie in every such interval.
                let k = self.width[i] - self.width[j];
                let lo = k.div_euclid(2);
                let hi = (k + 1).div_euclid(2);
                debug_assert!((lo..=hi).contains(&(x[j] - x[i])));
                net.bound += w * i64::from(hi - lo);
                net.push(i, j, hi, 2 * w)?;
                net.push(j, i, -lo, 2 * w)?;
            }
        }

        Some(net)
    }
}

struct Search<'a> {
    layout: &'a Layout,
    costs: [Network<'a, K>; 2],
    degree: [i64; K],
    best: i64,
    positions: [[i32; K]; 2],
}

impl Search<'_> {
    fn collision(&self) -> Option<(usize, usize)> {
        let [a, b] = &self.layout.axes;
        let [x, y] = &self.costs;
        let mut selected = None;
        let mut score = None;

        for i in 1..self.layout.n {
            for j in 1..i {
                let overlap = |axis: &Axis, net: &Network<'_, K>| {
                    let s = axis.width;
                    (net.x[i] + s[i] - net.x[j]).min(net.x[j] + s[j] - net.x[i])
                };
                let extent = overlap(a, x).min(overlap(b, y));

                if extent <= 0 {
                    continue;
                }
                // Give priority to pairs where both rectangles have
                // strong connections to the rest of the layout.
                let rank = (
                    self.degree[i].min(self.degree[j]),
                    self.degree[i] + self.degree[j] + a.weight[i][j] + b.weight[i][j],
                    extent,
                );

                if score.is_none_or(|old| rank > old) {
                    selected = Some((i, j));
                    score = Some(rank);
                }
            }
        }

        selected
    }

    fn visit(&mut self, oriented: u8) -> Option<()> {
        let value = self.costs[0].bound + self.costs[1].bound;

        if value >= self.best {
            return Some(());
        }
        let Some((i, j)) = self.collision() else {
            self.best = value;
            self.positions = [self.costs[0].x, self.costs[1].x];
            return Some(());
        };
        let first = usize::from(self.costs[0].bound > self.costs[1].bound);
        let original = self.costs[first].save();

        for axis in [first, 1 - first] {
            if axis != first {
                // Both of these hold at the relaxed optimum. Requiring
                // strict overlap excludes the two earlier alternatives.
                let s = &self.layout.axes[first].width;
                self.costs[first].push(i, j, s[i] - 1, i64::MAX)?;
                self.costs[first].push(j, i, s[j] - 1, i64::MAX)?;
            }
            let mark = self.costs[axis].save();
            let s = &self.layout.axes[axis].width;
            let x = &self.costs[axis].x;
            let mut directions = [(i, j), (j, i)];

            if 2 * x[i] + s[i] > 2 * x[j] + s[j] {
                directions.reverse();
            }
            for (u, v) in directions {
                let cutoff = self.best - self.costs[1 - axis].bound;

                if self.costs[axis].enforce(v, u, -s[u], cutoff)? {
                    self.visit(oriented | 1 << axis)?;
                }
                self.costs[axis].restore(mark);

                // The first orientation on an axis can be reflected.
                // All previous conditions there only require overlap.
                if oriented >> axis & 1 == 0 || self.best == value {
                    break;
                }
            }
        }
        self.costs[first].restore(original);
        Some(())
    }
}

impl Layout {
    fn solve(&self, stop: &dyn Fn() -> bool) -> Option<(i64, [[i32; K]; 2])> {
        let [a, b] = &self.axes;
        let mut search = Search {
            layout: self,
            costs: [a.network(self.n, stop)?, b.network(self.n, stop)?],
            degree: std::array::from_fn(|i| {
                a.weight[i][1..self.n]
                    .iter()
                    .chain(&b.weight[i][1..self.n])
                    .sum()
            }),
            best: i64::MAX,
            positions: [[0; K]; 2],
        };

        if stop() {
            return None;
        }

        search.visit(0)?;
        (search.best != i64::MAX).then_some((search.best, search.positions))
    }
}

pub(super) fn trial(p: &Problem, ids: &[usize], stop: &dyn Fn() -> bool) -> Option<Incumbent> {
    let model = read::Model::parse(p, ids)?;
    let (bound, positions) = model.layout.solve(stop)?;
    let x = model.expand(p, positions)?;
    let point = candidate(p, x, ids, 0.)?;
    (point.objective * 2. == bound as f64).then_some(point)
}

#[cfg(test)]
mod tests;
