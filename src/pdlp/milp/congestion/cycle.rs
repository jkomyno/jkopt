//! Peak traffic on a union of directed cycles. Every connected
//! component of positive demand must lie on one cycle. Erasing
//! vertices of other components from that cycle can only reduce
//! its loads. Conversely, disjoint cycles realize the independent
//! optima. Insert any idle vertices in one cycle at no extra cost.

use super::super::assignment::bits;
use super::{Incumbent, Model, N, Problem, candidate};

#[derive(Default)]
pub(super) struct Columns {
    pub(super) peak: usize,
    pub(super) load: [[u16; N]; N],
    pub(super) flow: [[[u16; N]; N]; N],
}

impl Model {
    // At vertex v, the outgoing load differs from the incoming
    // load by the net traffic of v. Start just after a heaviest
    // link. Every prefix now has nonpositive total net traffic,
    // so the maximum is precisely the load on the closing link.
    // These are the shipments from later to earlier vertices.
    fn order(&self, group: usize, net: &[i32; N], next: &mut [usize; N]) -> Option<u32> {
        let mut cost = [u32::MAX; 1 << N];
        let mut last = [0u8; 1 << N];
        cost[0] = 0;

        for subset in 1..=group {
            if subset & !group != 0 || bits(subset).map(|v| net[v]).sum::<i32>() > 0 {
                continue;
            }

            for v in bits(subset) {
                let prior = subset ^ (1 << v);

                if cost[prior] == u32::MAX {
                    continue;
                }

                let backward = bits(prior).map(|u| self.demand[v][u]).sum::<u32>();
                let value = cost[prior] + backward;

                if value < cost[subset] {
                    cost[subset] = value;
                    last[subset] = v as u8;
                }
            }
        }
        if cost[group] == u32::MAX {
            return None;
        }
        let mut mask = group;
        let mut following = usize::from(last[group]);
        let end = following;
        mask ^= 1 << end;

        while mask != 0 {
            let v = usize::from(last[mask]);
            next[v] = following;
            following = v;
            mask ^= 1 << v;
        }
        next[end] = following;

        Some(cost[group])
    }

    pub(super) fn cycles(&self) -> Option<(u32, [usize; N])> {
        // With just one fractional sender, the incoming degrees
        // force its remaining row to be integral as well.
        if self.fixed + 1 < self.n
            || self.out[..self.n]
                .iter()
                .chain(&self.incoming[..self.n])
                .any(|&v| v != 1)
        {
            return None;
        }

        let mut touch = [0; N];
        let mut net = [0i32; N];
        let mut idle = 0;

        for v in 0..self.n {
            for u in 0..self.n {
                let a = self.demand[v][u];
                let b = self.demand[u][v];
                net[v] += a as i32 - b as i32;

                if a + b > 0 {
                    touch[v] |= 1 << u;
                }
            }
            if touch[v] == 0 {
                idle |= 1 << v;
            }
        }

        let mut next = [0; N];
        let mut peak = 0;
        let mut rest = (1usize << self.n) - 1;

        while rest != 0 {
            let used = rest & !idle;
            let mut group = idle | used.isolate_lowest_one();
            idle = 0;
            let mut layer = group;

            while layer != 0 {
                layer = bits(layer).fold(0, |mask, i| mask | touch[i]) & !group;
                group |= layer;
            }

            peak = peak.max(self.order(group, &net, &mut next)?);
            rest &= !group;
        }

        Some((peak, next))
    }

    pub(super) fn routed(&self, p: &Problem, ids: &[usize]) -> Option<Incumbent> {
        let (peak, next) = self.cycles()?;

        let mut x = vec![0.; p.num_vars()];
        let mut load = [0u32; N];

        for s in 0..self.n {
            let mut amount = self.demand[s][..self.n].iter().sum::<u32>();
            let mut u = s;

            for _ in 1..self.n {
                let v = next[u];

                if v == s {
                    break;
                }
                x[usize::from(self.columns.flow[s][u][v])] = f64::from(amount);
                load[u] += amount;
                amount -= self.demand[s][v];
                u = v;
            }
            if amount != 0 {
                return None;
            }
        }
        for u in 0..self.n {
            let v = next[u];
            x[self.edge[u][v]] = 1.;
            x[usize::from(self.columns.load[u][v])] = f64::from(load[u]);
        }
        x[self.columns.peak] = f64::from(peak);
        let point = candidate(p, x, ids, 0.)?;
        (point.objective == f64::from(peak)).then_some(point)
    }
}
