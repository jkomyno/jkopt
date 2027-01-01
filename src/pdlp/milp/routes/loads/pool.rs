//! Enumerate simple routes, then intersect cut requirements to recover
//! the last route of a fleet. Visit one distance tier at a time until
//! no shorter fractional shipment is possible.

use super::{Budget, Cost, Fleet, K, N, NONE, Path, Plan, indices, price, read::Input};

const LIMIT: usize = 2048;
const WORDS: usize = LIMIT / 64;

// Each path is stored once. The two masks identify carriers that
// can use it at all, and carriers requiring no excess payment.
struct Network<'a> {
    f: &'a Fleet,
    gates: [u8; N * N],
    direct: [u32; N * N],
}

impl Network<'_> {
    fn append(&self, mut path: Path, e: usize) -> Option<Path> {
        path.available &= self.gates[e];

        if path.available == 0 {
            return None;
        }

        path.links |= 1 << e;
        path.len += 1;
        path.direct |= self.direct[e];

        for rule in &self.f.limits {
            if rule.terms[e] == 0 || rule.users & path.available == 0 {
                continue;
            }

            let used: u64 = indices(path.links).map(|k| u64::from(rule.terms[k])).sum();

            if used > u64::from(rule.bound) {
                if rule.soft {
                    path.cheap &= !rule.users;
                } else {
                    path.available &= !rule.users;
                }
            }
        }

        path.cheap &= path.available;
        (path.available != 0).then_some(path)
    }

    fn extend(
        &self,
        path: Path,
        last: usize,
        seen: u8,
        out: &mut Vec<Path>,
        b: &mut Budget<'_>,
    ) -> Option<()> {
        // Appending or prepending a stop preserves all old shipments
        // and cut crossings. Keep a route only if neither extension
        // retains every carrier that could use it without a surcharge.
        let mut maximal = path.len > 1;
        let unused = ((1u64 << self.f.n) - 1) & !u64::from(seen);
        b.spend(
            unused.count_ones() as usize * 2 * (1 + self.f.limits.len() * usize::from(path.len)),
        )?;

        for j in indices(unused) {
            if let Some(next) = self.append(path, last * N + j) {
                maximal &= next.cheap != path.cheap;
                self.extend(next, j, seen | 1 << j, out, b)?;
            }
        }

        if maximal
            && !indices(unused).any(|j| {
                self.append(path, j * N + usize::from(path.start))
                    .is_some_and(|p| p.cheap == path.cheap)
            })
        {
            if out.len() >= LIMIT {
                return None;
            }
            out.push(path);
        }
        Some(())
    }
}

impl Fleet {
    fn paths(&self, b: &mut Budget<'_>) -> Option<Vec<Path>> {
        let mut net = Network {
            f: self,
            gates: [0; N * N],
            direct: [0; N * N],
        };

        for (i, v) in self.vehicles.iter().enumerate() {
            for (e, &y) in v.gates.iter().enumerate() {
                if y != NONE {
                    net.gates[e] |= 1 << i;
                }
            }
        }
        for (j, o) in self.orders.iter().enumerate() {
            net.direct[o.source * N + o.target] |= 1 << j;
        }
        let mut out = Vec::with_capacity(self.n * self.n);
        let all = (1 << self.vehicles.len()) - 1;

        for j in 0..self.n {
            let p = Path {
                start: j as u8,
                len: 1,
                available: all,
                cheap: all,
                ..Path::default()
            };
            net.extend(p, j, 1 << j, &mut out, b)?;
        }

        out.sort_unstable_by_key(|r| {
            (
                r.cheap == 0,
                std::cmp::Reverse((r.direct.count_ones(), r.len)),
            )
        });

        Some(out)
    }
}

// One bit per order. Advancing one leg extends all shipments at
// once, including those that cannot change carriers at this stop.
struct Reach {
    allowed: [u32; N * N],
    start: [u32; N],
    target: [u32; N],
    transfer: [u32; N],
    orders: u32,
}

impl Reach {
    fn new(f: &Fleet) -> Self {
        let mut r = Self {
            allowed: [0; N * N],
            start: [0; N],
            target: [0; N],
            transfer: [0; N],
            orders: 0,
        };

        for (i, o) in f.orders.iter().enumerate() {
            let bit = 1 << i;
            r.orders |= bit;
            r.start[o.source] |= bit;
            r.target[o.target] |= bit;

            for (j, m) in r.transfer.iter_mut().enumerate() {
                if o.protected >> j & 1 == 0 {
                    *m |= bit;
                }
            }

            for (m, &j) in r.allowed.iter_mut().zip(&o.flow) {
                if j != NONE {
                    *m |= bit;
                }
            }
        }

        r
    }

    fn minimum(&self, plan: &Plan, limit: u64) -> Option<usize> {
        let mut common = self.start;
        let mut local = [[0; N]; K];
        let mut left = self.orders;
        let mut total = 0;

        while left != 0 {
            total += left.count_ones() as usize;
            let prev = common;

            if total as u64 > limit {
                return None;
            }

            let mut changed = 0u32;

            for (arrivals, p) in local.iter_mut().zip(&plan.paths[..plan.count]) {
                let on = *arrivals;

                for e in indices(p.links) {
                    let u = e / N;
                    let v = e % N;
                    let next = (prev[u] | on[u]) & self.allowed[e] & !on[v];
                    changed |= next;
                    arrivals[v] |= next;
                    common[v] |= next & self.transfer[v];
                    left &= !(next & self.target[v]);
                }
            }
            // If an unfinished order reached no new state then
            // this combination cannot deliver it at all.
            if left & !changed != 0 {
                return None;
            }
        }
        Some(total)
    }
}

impl super::Order {
    // A unit from the source to the target must visit each dominator
    // of the target. Splitting the trip between consecutive required
    // stops gives a valid crossing bound even when the carrier changes.
    fn stages(&self) -> u64 {
        let direct = self.source * N + self.target;

        if self.flow[direct] != NONE {
            return 1 << direct;
        }

        let mut must = [u8::MAX; N];
        must[self.source] = 0;
        let mut todo = 1u8 << self.source;

        while todo != 0 {
            let u = todo.trailing_zeros() as usize;
            todo &= todo - 1;
            let through = must[u] | (1 << u);

            for (v, old) in must.iter_mut().enumerate() {
                if self.flow[u * N + v] != NONE && *old & !through != 0 {
                    *old &= through;
                    todo |= 1 << v;
                }
            }
        }

        let mut chain = must[self.target];

        if chain == u8::MAX {
            return 1 << direct;
        }

        let mut end = self.target;
        let mut result = 0;

        // The dominators of one vertex are totally ordered. Each
        // earlier stop belongs to the sets of all later stops.
        while let Some(u) = indices(u64::from(chain)).max_by_key(|&u| must[u].count_ones()) {
            result |= 1 << (u * N + end);
            end = u;
            chain &= !(1 << u);
        }

        result
    }
}

struct Cut {
    links: u64,
    need: u16,
    most: u16,
    offset: u16,
    density: u16,
}

struct Catalog<'a> {
    fleet: &'a Fleet,
    pool: &'a [Path],
    cuts: Vec<Cut>,
    covers: Vec<u64>,
    words: usize,
    hard: bool,
    direct_fits: bool,
    reach: Reach,
    required: usize,
    tier: u64,
    skip: u64,
    scale: u64,
    heavy: u32,
    chosen: [u16; K],
    plans: Vec<[u16; K]>,
    overflow: bool,
}

impl<'a> Catalog<'a> {
    fn build(fleet: &'a Fleet, pool: &'a [Path], b: &mut Budget<'_>) -> Option<Self> {
        let mut cuts = Vec::with_capacity((1 << fleet.n) - 2);
        let mut all = 0;

        for route in pool {
            all |= route.links;
        }

        let mut demand = [0u32; N * N];
        let mut stages = 0;

        for o in &fleet.orders {
            let arcs = o.stages();
            stages |= arcs;

            for e in indices(arcs) {
                demand[e] += o.size;
            }
        }

        for mask in 1u64..(1 << fleet.n) - 1 {
            let sources = indices(mask).fold(0, |bits, j| bits | (0xffu64 << (N * j)));
            let side = sources & !(mask * 0x0101_0101_0101_0101);
            let volume: u32 = indices(stages & side).map(|k| demand[k]).sum();

            if volume == 0 {
                continue;
            }

            let links = all & side;
            // Each crossing needs distinct endpoints on both sides.
            let inside = mask.count_ones() as usize;
            let most = inside
                .min(fleet.n - inside)
                .min(links.count_ones() as usize);

            let need = volume.div_ceil(fleet.capacity).min(u32::from(u16::MAX)) as u16;
            cuts.push(Cut {
                links,
                need,
                most: need.min(most as u16),
                offset: 0,
                density: 0,
            });
        }

        // Sparse networks can induce the same crossing condition
        // from different stop sets. A stronger condition on a subset
        // of the links already pays for every crossing of a superset.
        if (all.count_ones() as usize) < fleet.n * (fleet.n - 1) {
            cuts.sort_unstable_by_key(|c| (std::cmp::Reverse(c.need), c.links.count_ones()));
            let mut used = 0;

            for k in 0..cuts.len() {
                let links = cuts[k].links;

                if cuts[..used].iter().any(|c| c.links & !links == 0) {
                    continue;
                }
                cuts.swap(k, used);
                used += 1;
            }
            cuts.truncate(used);
        }

        let words = pool.len().div_ceil(64);
        // A path can cross a cut at most N/2 times. For small
        // demands store only the thresholds we will ever query.
        let mut entries = 0;

        for cut in &mut cuts {
            cut.offset = entries as u16;
            entries += words * usize::from(cut.most);
        }
        let mut covers = vec![0; entries];
        // A word holds one bit per route. Extend the "at least j"
        // sets in descending order so each leg contributes once.
        b.spend(pool.len() * (cuts.len() + N))?;

        for (word, group) in pool.chunks(64).enumerate() {
            let mut edges = [0u64; N * N];

            for (j, p) in group.iter().enumerate() {
                for e in indices(p.links) {
                    edges[e] |= 1 << j;
                }
            }
            for c in &cuts {
                let mut sets = [0; N / 2];

                for e in indices(c.links) {
                    let hits = edges[e];

                    for j in (1..N / 2).rev() {
                        sets[j] |= sets[j - 1] & hits;
                    }
                    sets[0] |= hits;
                }
                for (j, hits) in sets.into_iter().take(usize::from(c.most)).enumerate() {
                    covers[c.offset as usize + j * words + word] = hits;
                }
            }
        }

        let mut required = 1;

        for c in &mut cuts {
            let low = c.offset as usize;
            let high = low + words * usize::from(c.most);
            let hits: u32 = covers[low..high].iter().map(|x| x.count_ones()).sum();
            c.density = (16 * hits / u32::from(c.need)) as u16;
            let most = (1..=usize::from(c.most)).rev().find(|&j| {
                let base = c.offset as usize + (j - 1) * words;
                covers[base..base + words].iter().any(|&v| v != 0)
            });
            let Some(most) = most else {
                required = K + 1;
                break;
            };
            c.most = most as u16;
            required = required.max((c.need as usize).div_ceil(most));
        }

        cuts.sort_unstable_by_key(|c| c.density);
        let direct_fits = demand.iter().all(|&d| d <= fleet.capacity);
        let mut heavy = 0;
        let mut scale = 1u64;

        for (i, o) in fleet.orders.iter().enumerate() {
            if o.size > fleet.capacity {
                heavy |= 1 << i;
                let d = u64::from(o.size);
                scale = (scale * (d / super::integral::gcd(d as i64, scale as i64) as u64))
                    .min(1 << 24);
            }
        }
        Some(Self {
            fleet,
            pool,
            cuts,
            covers,
            words,
            hard: true,
            direct_fits,
            reach: Reach::new(fleet),
            required,
            heavy,
            scale,
            tier: u64::MAX,
            skip: 0,
            chosen: [0; K],
            plans: Vec::with_capacity(8),
            overflow: false,
        })
    }

    // A shipment may have a direct link but too few carriers on it.
    // Every unit above the available direct capacity needs another
    // hop. Round down when the exact common scale would be too large.
    fn shortage(&self, plan: &Plan, direct: u32) -> u64 {
        let mut total = 0;

        for i in indices(u64::from(direct & self.heavy)) {
            let size = self.fleet.orders[i].size;
            let copies: u32 = plan.paths[..plan.count]
                .iter()
                .map(|p| p.direct >> i & 1)
                .sum();
            let extra = size.saturating_sub(copies * self.fleet.capacity);
            total += u64::from(extra) * self.scale / u64::from(size);
        }

        total
    }

    fn cost(&self, n: u64) -> Cost {
        Cost {
            num: n as i64,
            den: self.scale as i64,
        }
    }

    fn done(&self) -> bool {
        !self.plans.is_empty()
            && (self.hard
                || self.direct_fits
                    && self.tier == self.scale * self.fleet.orders.len() as u64
                    && self.overflow)
    }

    fn visit(
        &mut self,
        depth: usize,
        first: usize,
        plan: &mut Plan,
        direct: u32,
        b: &mut Budget<'_>,
    ) -> Option<()> {
        let left = plan.count - depth - 1;
        // Every commodity with its source inside and sink outside
        // requires its full load across the directed cut. Mask out
        // routes with too few crossings even if all later routes
        // supply the largest number available on that cut.
        b.spend(self.cuts.len() * (self.words + depth))?;

        let mut live = [u64::MAX; WORDS];
        let start = first / 64;
        let end = self.pool.len().div_ceil(64);
        live[start] <<= first % 64;

        for cut in &self.cuts {
            let have: u32 = plan.paths[..depth]
                .iter()
                .map(|p| (p.links & cut.links).count_ones())
                .sum();

            let possible = have as usize + left * usize::from(cut.most);

            if possible >= usize::from(cut.need) {
                continue;
            }
            let want = usize::from(cut.need) - possible;

            if want > usize::from(cut.most) {
                return Some(());
            }
            let offset = cut.offset as usize + (want - 1) * self.words;
            let mut any = 0;

            for (j, w) in live[start..end].iter_mut().enumerate() {
                *w &= self.covers[offset + start + j];
                any |= *w;
            }

            if any == 0 {
                return Some(());
            }
        }
        for (k, &word) in live[start..end].iter().enumerate() {
            for bit in indices(word) {
                let j = (start + k) * 64 + bit;

                if j >= self.pool.len() {
                    break;
                }
                self.chosen[depth] = j as u16;
                plan.paths[depth] = self.pool[j];

                if left != 0 {
                    let direct_left = (left + 1) * self.pool[j].direct.count_ones() as usize;

                    if self.tier != u64::MAX
                        && 2 * self.fleet.orders.len()
                            > (self.tier / self.scale) as usize
                                + direct.count_ones() as usize
                                + direct_left
                    {
                        return Some(());
                    }
                    self.visit(depth + 1, j, plan, direct | self.pool[j].direct, b)?;

                    if self.done() {
                        return Some(());
                    }

                    continue;
                }
                if self.hard {
                    self.plans.push(self.chosen);
                    return Some(());
                }
                let bound = 2 * self.fleet.orders.len()
                    - (direct | self.pool[j].direct).count_ones() as usize;

                let base = bound as u64 * self.scale;

                if base > self.tier {
                    continue;
                }
                let penalty = self.shortage(plan, direct | self.pool[j].direct);

                if base + penalty > self.tier {
                    continue;
                }
                b.spend(N * N * (plan.count + self.fleet.transfers.count_ones() as usize))?;
                let Some(hops) = self.reach.minimum(plan, (self.tier - penalty) / self.scale)
                else {
                    continue;
                };
                let hops = hops as u64 * self.scale + penalty;

                if hops > self.tier || hops < self.skip {
                    continue;
                }
                if hops < self.tier {
                    self.tier = hops;
                    self.plans.clear();
                    self.overflow = false;
                }
                if self.plans.len() >= 1024 {
                    self.overflow = true;
                } else {
                    self.plans.push(self.chosen);
                }
                if self.direct_fits
                    && self.tier == self.scale * self.fleet.orders.len() as u64
                    && plan.assign(&mut [0; K], 0, 0)
                {
                    self.plans.clear();
                    self.plans.push(self.chosen);
                    self.overflow = true;
                    return Some(());
                }
                if self.done() {
                    return Some(());
                }
            }
        }
        Some(())
    }
}

impl Catalog<'_> {
    // Exhaust the least possible distances first. Every other
    // assignment pays at least the next step on the lower-bound grid.
    fn evaluate(
        &mut self,
        plan: &mut Plan,
        store: &mut price::Paths,
        b: &mut Budget<'_>,
    ) -> Option<Option<(Plan, price::Shipment)>> {
        let mut best: Option<(Plan, price::Shipment)> = None;
        let mut lower = None;
        self.skip = 0;

        loop {
            self.plans.clear();
            self.tier = u64::MAX;
            self.overflow = false;
            self.visit(0, 0, plan, 0, b)?;

            if self.plans.is_empty() {
                break;
            }
            let floor = self.cost(self.tier);

            if self.overflow && lower.is_none_or(|x| floor.less(x)) {
                lower = Some(floor);
            }
            // Defer all remaining capacity LPs until every cheap
            // candidate on this tier has had a chance to set a cutoff.
            let mut end = self.plans.len();

            for exact in [false, true] {
                let mut pending = 0;

                for k in 0..end {
                    let chosen = self.plans[k];
                    let item = Plan {
                        paths: chosen.map(|i| self.pool[usize::from(i)]),
                        count: plan.count,
                    };

                    let ceiling = best.as_ref().map(|(_, old)| old.cost);

                    match store.evaluate(self.fleet, &item, ceiling, exact, b)? {
                        price::Outcome::Impossible => {}
                        price::Outcome::Bound(cost) => {
                            if ceiling.is_some_and(|x| !cost.less(x)) {
                                continue;
                            }

                            if exact {
                                if lower.is_none_or(|x| cost.less(x)) {
                                    lower = Some(cost);
                                }
                            } else {
                                self.plans[pending] = chosen;
                                pending += 1;
                            }
                        }
                        price::Outcome::Exact(load) => {
                            if best
                                .as_ref()
                                .is_none_or(|(_, old)| load.cost.less(old.cost))
                            {
                                best = Some((item, load.clone()));
                            }

                            if best.as_ref().is_some_and(|(_, x)| !floor.less(x.cost)) {
                                break;
                            }
                        }
                    }
                }

                if pending == 0 || best.as_ref().is_some_and(|(_, x)| !floor.less(x.cost)) {
                    break;
                }
                end = pending;
            }

            self.skip = self.tier + 1;
            let next = self.cost(self.skip);

            if best.as_ref().is_some_and(|(_, s)| !next.less(s.cost))
                || lower.is_some_and(|x| !next.less(x))
            {
                break;
            }
        }

        if lower.is_some_and(|x| best.as_ref().is_none_or(|(_, s)| x.less(s.cost))) {
            return None;
        }

        Some(best)
    }
}

impl Input {
    // The outer option covers unsupported models, interruption and
    // incomplete lower bounds. Only an exhausted search or an impossible
    // directed cut can certify infeasibility with Some(None).
    pub(super) fn prove(&self, b: &mut Budget<'_>) -> Option<Option<(Plan, price::Shipment)>> {
        let f = &self.fleet;
        let count = f.vehicles.len();
        let all = f.paths(b)?;
        let cheap = all.partition_point(|p| p.cheap != 0);
        let mut cat = Catalog::build(f, &all, b)?;

        if cat.required > count {
            return Some(None);
        }
        let mut plan = Plan {
            paths: [Path::default(); K],
            count: cat.required,
        };

        while plan.count < count {
            cat.visit(0, 0, &mut plan, 0, b)?;

            if !cat.plans.is_empty() {
                break;
            }

            plan.count += 1;
        }

        if cheap == 0 {
            return None;
        }

        cat.hard = false;
        cat.pool = &all[..cheap];
        let mut store = price::Paths::new(f);
        // The lowest fees for each fleet size give a lower bound,
        // even if the carriers are not interchangeable. The lift must
        // match those fees with distinct, penalty-free carriers.
        let mut best: Option<(Plan, price::Shipment)> = None;

        while plan.count <= count {
            if let Some((p, s)) = &best
                && self.no_more(p.count, s.cost, plan.count, Cost::whole(f.orders.len()))?
            {
                break;
            }
            if let Some((p, flow)) = cat.evaluate(&mut plan, &mut store, b)? {
                let cheaper = match &best {
                    Some((q, s)) => !self.no_more(q.count, s.cost, p.count, flow.cost)?,
                    None => true,
                };

                if cheaper {
                    best = Some((p, flow));
                }
            } else if cheap < all.len() && best.is_none() {
                // Without a witness on this or a smaller fleet we
                // cannot yet rule out paying for an excess.
                return None;
            }
            plan.count += 1;
        }
        Some(best)
    }
}

#[cfg(test)]
mod tests;
