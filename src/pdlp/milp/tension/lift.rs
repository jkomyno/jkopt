//! Choose unwrapped representatives on a spanning tree. A child can
//! always be shifted by whole periods, so this loses no phase choices.
//! Bound the other differences by shortest paths. Some retain holes
//! in their ranges. Those will be handled by the network search.

use super::{Gate, Lift, MAX_PERIOD, Model, N};

type Coordinates = Vec<(usize, i32)>;

const FAR: i32 = 1 << 26;

struct Relation {
    gate: Gate,
    // At most 2048 events at weight 8192, each below 64 steps.
    cost: [i32; MAX_PERIOD],
    origin: i32,
    span: i32,
}

impl Relation {
    fn window(&mut self) -> Option<()> {
        if self.gate.allowed == 0 {
            return None;
        }
        // Place the largest forbidden run outside the interval.
        let mut bits = self.gate.allowed;

        while bits != 0 {
            let at = bits.trailing_zeros() as i32;
            bits &= bits - 1;
            let span = self.gate.previous(at + self.gate.period - 1) - at;

            if span < self.span {
                self.span = span;
                self.origin = at;
            }
        }
        Some(())
    }

    fn price(&self, v: i32) -> i64 {
        i64::from(self.cost[v.rem_euclid(self.gate.period) as usize])
    }

    // Test the actual retained residues. A cost that jumps across a
    // period cannot be extended by a single affine function.
    fn affine(&self, lo: i32, hi: i32) -> Option<(i64, i64, bool)> {
        let start = self.price(lo);
        let rise = self.price(hi) - start;
        let width = i64::from((hi - lo).max(1));

        if rise % width != 0 {
            return None;
        }
        let slope = rise / width;
        let mut holes = false;

        for v in lo..=hi {
            let r = v.rem_euclid(self.gate.period);

            if self.gate.allowed >> r & 1 == 0 {
                holes = true;
            } else if i64::from(self.cost[r as usize]) != start + slope * i64::from(v - lo) {
                return None;
            }
        }
        Some((slope, start - slope * i64::from(lo), holes))
    }
}

struct Paths {
    n: usize,
    upper: Vec<i32>,
}

impl Paths {
    fn tree(n: usize, relations: &[Relation]) -> Option<Self> {
        let mut upper = vec![FAR; n * n];
        let mut group: Vec<_> = (0..n).collect();

        for j in 0..n {
            upper[j * n + j] = 0;
        }

        for r in relations {
            let (a, b) = (r.gate.a, r.gate.b);
            let (ga, gb) = (group[a], group[b]);

            if ga == gb {
                continue;
            }

            for v in &mut group {
                if *v == gb {
                    *v = ga;
                }
            }

            upper[a * n + b] = r.origin + r.span;
            upper[b * n + a] = -r.origin;
        }

        if group.iter().any(|&v| v != group[0]) {
            return None;
        }

        // The spanning tree gives finite bounds of magnitude below
        // 2*N*MAX_PERIOD on every pair. A loose sentinel is harmless.
        for k in 0..n {
            for i in 0..n {
                let left = upper[i * n + k];

                if left >= FAR / 2 {
                    continue;
                }
                for j in 0..n {
                    let through = left + upper[k * n + j];
                    upper[i * n + j] = upper[i * n + j].min(through);
                }
            }
        }
        Some(Self { n, upper })
    }

    // One new bound needs only paths through that arc. The old
    // distances to its tail and from its head remain valid.
    fn tighten(&mut self, a: usize, b: usize, w: i32) -> Option<bool> {
        let n = self.n;
        let d = &mut self.upper;

        if w >= d[a * n + b] {
            return Some(false);
        }
        if w + d[b * n + a] < 0 {
            return None;
        }
        for i in 0..n {
            let left = d[i * n + a] + w;

            if left >= d[i * n + b] {
                continue;
            }
            for j in 0..n {
                d[i * n + j] = d[i * n + j].min(left + d[b * n + j]);
            }
        }
        Some(true)
    }

    fn propagate(&mut self, relations: &[Relation], stop: &dyn Fn() -> bool) -> Option<()> {
        for _ in 0..16 {
            let mut changed = false;

            for (i, r) in relations.iter().enumerate() {
                if i % 64 == 0 && stop() {
                    return None;
                }

                let g = &r.gate;
                let lo = g.next(-self.upper[g.b * self.n + g.a]);
                let hi = g.previous(self.upper[g.a * self.n + g.b]);

                if lo > hi {
                    return None;
                }
                changed |= self.tighten(g.a, g.b, hi)?;
                changed |= self.tighten(g.b, g.a, -lo)?;
            }
            if !changed {
                return Some(());
            }
        }
        None
    }
}

impl Model {
    fn coordinates(&self, n: usize) -> Option<(usize, Coordinates)> {
        let mut coords = vec![(usize::MAX, 0); n];

        for e in &self.events {
            coords[e.a] = (e.a, 0);
            coords[e.b] = (e.b, 0);
        }

        for e in &self.events {
            if e.lo != e.hi {
                continue;
            }

            let (a, u) = coords[e.a];
            let (b, v) = coords[e.b];
            let d = (e.lo + u - v).rem_euclid(self.period);

            if a == b {
                if d != 0 {
                    return None;
                }

                continue;
            }

            for (j, offset) in &mut coords {
                if *j == b {
                    *j = a;
                    *offset = (*offset + d).rem_euclid(self.period);
                }
            }
        }

        let mut rank = vec![None; n];
        let mut count = 0;

        for (group, _) in &mut coords {
            if *group != usize::MAX {
                *group = *rank[*group].get_or_insert_with(|| {
                    count += 1;
                    count - 1
                });
            }
        }

        (count > 0 && count <= N).then_some((count, coords))
    }

    pub(super) fn lift(
        &self,
        columns: usize,
        stop: &dyn Fn() -> bool,
    ) -> Option<(Lift, Coordinates)> {
        let (n, coords) = self.coordinates(columns)?;
        let mut index = vec![u16::MAX; n * n];
        let mut relations = Vec::with_capacity(self.events.len());
        let mut offset = 0;
        let period = self.period;

        for e in &self.events {
            let (a, u) = coords[e.a];
            let (b, v) = coords[e.b];
            let delta = |d: i32| (v - u + d - e.lo).rem_euclid(period);
            offset += i64::from(e.lo) * e.weight;

            if a == b {
                if delta(0) > e.hi - e.lo {
                    return None;
                }
                offset += i64::from(delta(0)) * e.weight;
                continue;
            }
            let (i, j, sign) = if a < b { (a, b, 1) } else { (b, a, -1) };
            let k = &mut index[i * n + j];

            if *k == u16::MAX {
                *k = relations.len() as u16;
                relations.push(Relation {
                    gate: Gate {
                        a: i,
                        b: j,
                        allowed: u64::MAX >> (64 - period),
                        period,
                    },
                    cost: [0; MAX_PERIOD],
                    origin: 0,
                    span: period,
                });
            }
            let r = &mut relations[usize::from(*k)];

            for t in 0..period {
                let step = delta(sign * t);

                if step > e.hi - e.lo {
                    r.gate.allowed &= !(1_u64 << t);
                } else {
                    r.cost[t as usize] += e.weight as i32 * step;
                }
            }
        }

        drop(index);

        for r in &mut relations {
            r.window()?;
        }

        relations.sort_unstable_by_key(|r| (r.span, r.gate.a, r.gate.b));
        let mut paths = Paths::tree(n, &relations)?;
        paths.propagate(&relations, stop)?;
        let d = &paths.upper;
        let mut lift = Lift {
            initial: [0; N],
            gradient: vec![0; n],
            offset,
            intervals: Vec::with_capacity(relations.len()),
            gates: vec![],
        };
        lift.initial[..n].copy_from_slice(&d[..n]);
        // Rows with the shortest remaining interval branch first.
        relations.sort_unstable_by_key(|r| d[r.gate.a * n + r.gate.b] + d[r.gate.b * n + r.gate.a]);

        for r in relations {
            let (a, b) = (r.gate.a, r.gate.b);
            let (lo, hi) = (-d[b * n + a], d[a * n + b]);
            let (weight, constant, holes) = r.affine(lo, hi)?;
            lift.gradient[b] += weight;
            lift.gradient[a] -= weight;
            lift.offset += constant;
            lift.intervals.push((a, b, lo, hi));

            if holes {
                lift.gates.push(r.gate);
            }
        }
        Some((lift, coords))
    }
}
