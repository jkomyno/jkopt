//! For a fixed collection of routes the remaining variables split a
//! unit flow for each shipment. Price a congested leg by the extra
//! hops per unit of load needed to avoid it. Other legs only need
//! capacity checks if that price already certifies a feasible split.

use super::{Budget, Cost, Fleet, GOODS, K, N, Plan, indices};

mod dual;
#[cfg(test)]
mod tests;

const LEGS: usize = K * (N - 1);

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Portion {
    pub(super) order: usize,
    pub(super) path: u32,
    pub(super) amount: u32,
}

#[derive(Clone)]
pub(super) struct Shipment {
    pub(super) scale: u32,
    pub(super) parts: [Portion; GOODS + LEGS],
    pub(super) count: usize,
    pub(super) cost: Cost,
}

impl Portion {
    pub(super) fn share(&self, size: u32, scale: u32, den: i64) -> Option<i64> {
        let d = i128::from(size) * i128::from(scale);

        if i128::from(self.amount) > d {
            return None;
        }
        let qty = i128::from(self.amount) * i128::from(den);
        (qty % d == 0).then(|| (qty / d) as i64)
    }
}

impl Shipment {
    fn empty() -> Self {
        Self {
            scale: 1,
            parts: [Portion::default(); GOODS + LEGS],
            count: 0,
            cost: Cost::whole(0),
        }
    }
}

impl Plan {
    pub(super) fn legs(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.paths[..self.count]
            .iter()
            .enumerate()
            .flat_map(|(i, r)| indices(r.links).map(move |k| (i, k)))
    }
}

pub(super) struct Paths {
    starts: [u32; N],
    ends: [usize; LEGS],
    successors: [u32; LEGS],
    count: usize,
    offsets: [usize; GOODS + 1],
    paths: Vec<u32>,
    shipment: Shipment,
}

impl Paths {
    fn trace(
        &mut self,
        mut choices: u32,
        order: &super::Order,
        seen: u32,
        allowed: u32,
        b: &mut Budget<'_>,
    ) -> Option<()> {
        b.spend(choices.count_ones() as usize)?;

        while choices != 0 {
            let leg = choices.trailing_zeros() as usize;
            choices &= choices - 1;
            let path = seen | 1 << leg;
            let u = self.ends[leg];

            if u == order.target {
                if self.paths.len() >= 4096 {
                    return None;
                }
                self.paths.push(path);
            } else {
                let next = if order.protected >> u & 1 != 0 {
                    self.successors[leg]
                } else {
                    self.starts[u]
                };

                if next & path != 0 {
                    continue;
                }
                // Revisiting a transfer point can only introduce a
                // removable cycle in the relaxed network.
                self.trace(next & allowed, order, path, allowed, b)?;
            }
        }
        Some(())
    }

    fn enumerate(&mut self, f: &Fleet, p: &Plan, b: &mut Budget<'_>) -> Option<bool> {
        self.starts.fill(0);
        self.paths.clear();
        self.count = 0;
        let mut same = [0u32; K];

        for (leg, (v, e)) in p.legs().enumerate() {
            self.starts[e / N] |= 1 << leg;
            same[v] |= 1 << leg;
            self.ends[leg] = e % N;
            self.count += 1;
        }
        for (leg, (v, e)) in p.legs().enumerate() {
            let dest = e % N;
            self.successors[leg] = self.starts[dest] & same[v];
        }

        // Every nonnegative unit flow decomposes into paths and cycles.
        // Dropping cycles only frees capacity and lowers its hop price.
        for (i, order) in f.orders.iter().enumerate() {
            let first = self.paths.len();
            // Only arcs with split variables can carry this good.
            // A transfer can revisit a stop on a different carrier.
            // Such a detour may use a link missing from this order.
            let mut allowed = 0;

            for (j, (_, e)) in p.legs().enumerate() {
                if order.flow[e] != super::NONE {
                    allowed |= 1 << j;
                }
            }
            self.trace(self.starts[order.source] & allowed, order, 0, allowed, b)?;

            if self.paths.len() == first {
                return Some(false);
            }

            self.paths[first..].sort_unstable_by_key(|s| s.count_ones());
            self.offsets[i + 1] = self.paths.len();
        }
        Some(true)
    }

    fn options(&self, i: usize) -> &[u32] {
        &self.paths[self.offsets[i]..self.offsets[i + 1]]
    }

    fn impossible(&self, f: &Fleet, cut: u32) -> bool {
        let mut load = 0;
        let room = f.capacity * cut.count_ones();

        for (i, order) in f.orders.iter().enumerate() {
            let mut visits = cut.count_ones();

            for &p in self.options(i) {
                visits = visits.min((p & cut).count_ones());

                if visits == 0 {
                    break;
                }
            }
            load += order.size * visits;

            if load > room {
                return true;
            }
        }
        false
    }

    // Try all equally short alternatives before giving up on a
    // price. The prescribed amounts and lengths keep its cost fixed.
    fn assign(
        &self,
        parts: &mut [Portion],
        free: &mut [u32; LEGS],
        b: &mut Budget<'_>,
        left: &mut u32,
    ) -> Option<bool> {
        let Some((part, rest)) = parts.split_first_mut() else {
            return Some(true);
        };

        if *left == 0 {
            return Some(false);
        }

        *left -= 1;
        let length = part.path.count_ones();
        b.spend(self.options(part.order).len() * LEGS)?;

        for &path in self.options(part.order) {
            if path.count_ones() != length
                || indices(u64::from(path)).any(|e| free[e] < part.amount)
            {
                continue;
            }
            for e in indices(u64::from(path)) {
                free[e] -= part.amount;
            }
            if self.assign(rest, free, b, left)? {
                part.path = path;
                return Some(true);
            }
            for e in indices(u64::from(path)) {
                free[e] += part.amount;
            }
        }
        Some(false)
    }

    // Treat each shipment path as a parallel option with an upper
    // load. Whatever cannot fit on the options avoiding a leg must
    // travel on that leg. This reserves room against every other
    // shipment and can reduce their option bounds in the next pass.
    fn reserve(&self, f: &Fleet, cap: &mut [u32], b: &mut Budget<'_>) -> Option<bool> {
        let mut unavoidable = [[0; LEGS]; GOODS];

        for _ in 0..4 {
            b.spend((f.orders.len() + 2 * self.paths.len()) * LEGS)?;

            let mut used = [0; LEGS];

            for (i, o) in f.orders.iter().enumerate() {
                let mut through = [0; LEGS];
                let mut all = 0;

                for (&path, &a) in self.options(i).iter().zip(&cap[self.offsets[i]..]) {
                    all += a;

                    for k in indices(u64::from(path)) {
                        through[k] += a;
                    }
                }
                if all < o.size {
                    return Some(false);
                }

                for k in 0..self.count {
                    let need = o.size.saturating_sub(all - through[k]);
                    unavoidable[i][k] = need;
                    used[k] += need;

                    if used[k] > f.capacity {
                        return Some(false);
                    }
                }
            }

            let mut changed = false;

            for (i, locked) in unavoidable[..f.orders.len()].iter().enumerate() {
                for (&path, a) in self.options(i).iter().zip(&mut cap[self.offsets[i]..]) {
                    for k in indices(u64::from(path)) {
                        let room = f.capacity - used[k] + locked[k];

                        if room < *a {
                            *a = room;
                            changed = true;
                        }
                    }
                }
            }

            if !changed {
                break;
            }
        }
        Some(true)
    }

    // For one priced leg, removing a unit from an order means moving
    // it from the longest occupied crossing path to the shortest free
    // detour. The marginal prices for an order never decrease. Merge
    // these lists in price order until the leg is within capacity.
    fn release(
        &self,
        f: &Fleet,
        used: &mut [u32],
        cap: &[u32],
        leg: usize,
        mut excess: u32,
        b: &mut Budget<'_>,
    ) -> Option<bool> {
        while excess != 0 {
            b.spend(self.paths.len())?;

            let mut choice = None;

            for (i, o) in f.orders.iter().enumerate() {
                let range = self.offsets[i]..self.offsets[i + 1];
                let Some(from) = range
                    .clone()
                    .rfind(|&j| used[j] != 0 && self.paths[j] >> leg & 1 != 0)
                else {
                    continue;
                };

                let Some(to) = range
                    .into_iter()
                    .find(|&j| used[j] < cap[j] && self.paths[j] >> leg & 1 == 0)
                else {
                    continue;
                };
                let extra = self.paths[to].count_ones() - self.paths[from].count_ones();

                if choice.is_none_or(|(a, d, _, _)| extra * d < a * o.size) {
                    choice = Some((extra, o.size, from, to));
                }
            }

            let Some((_, _, from, to)) = choice else {
                return Some(false);
            };
            let amount = excess.min(used[from]).min(cap[to] - used[to]);
            used[from] -= amount;
            used[to] += amount;
            excess -= amount;
        }
        Some(true)
    }

    fn witness(&self, f: &Fleet, used: &[u32], scale: u32) -> Option<Shipment> {
        let pieces = self
            .paths
            .iter()
            .zip(used)
            .enumerate()
            .filter_map(|(i, (_, &n))| (n != 0).then_some((i, n)));
        self.collect(f, pieces, scale)
    }

    fn collect(
        &self,
        f: &Fleet,
        pieces: impl Iterator<Item = (usize, u32)>,
        scale: u32,
    ) -> Option<Shipment> {
        let mut out = Shipment::empty();
        out.scale = scale;
        let mut den = 1i64;

        for (index, amount) in pieces {
            let order = self.offsets[..f.orders.len()].partition_point(|&j| j <= index) - 1;
            *out.parts.get_mut(out.count)? = Portion {
                order,
                path: self.paths[index],
                amount,
            };

            out.count += 1;
            let d = i64::from(f.orders[order].size) * i64::from(scale);

            if i64::from(amount) != d {
                let extra = d / super::integral::gcd(d, i64::from(amount));
                den = (den / super::integral::gcd(den, extra)).checked_mul(extra)?;

                // Even the largest clock remains an exact
                // binary64 integer before the final division.
                if den > 1 << 48 {
                    return None;
                }
            }
        }

        let mut num = 0;

        for part in &out.parts[..out.count] {
            let share = part.share(f.orders[part.order].size, scale, den)?;
            num += share * i64::from(part.path.count_ones());
        }
        out.cost = Cost { num, den };
        Some(out)
    }

    // Keep storage for one candidate across all trials. Only a
    // strictly better incumbent needs to copy the shipment record.
    fn keep(&mut self, shipment: Shipment) -> Outcome<'_> {
        self.shipment = shipment;
        Outcome::Exact(&self.shipment)
    }

    fn price(
        &mut self,
        f: &Fleet,
        ceiling: Option<Cost>,
        exact: bool,
        b: &mut Budget<'_>,
    ) -> Option<Outcome<'_>> {
        let mut first = Shipment::empty();
        first.count = f.orders.len();

        for (i, order) in f.orders.iter().enumerate() {
            let path = self.options(i)[0];
            first.cost.num += i64::from(path.count_ones());
            first.parts[i] = Portion {
                order: i,
                path,
                amount: order.size,
            };
        }

        let settled = |x: Cost| ceiling.is_some_and(|cost| !x.less(cost));

        if settled(first.cost) {
            return Some(Outcome::Bound(first.cost));
        }
        if self.assign(
            &mut first.parts[..first.count],
            &mut [f.capacity; LEGS],
            b,
            &mut 64,
        )? {
            return Some(self.keep(first));
        }

        let mut bound = first.cost;
        // Transit traffic can force capacity across all carriers
        // visiting a stop even when no individual leg is required.
        let mut incoming = [0u32; N];

        for (j, &v) in self.ends[..self.count].iter().enumerate() {
            incoming[v] |= 1 << j;
        }
        b.spend(f.n * 2 * self.paths.len())?;

        if self
            .starts
            .iter()
            .chain(&incoming)
            .any(|&cut| cut != 0 && self.impossible(f, cut))
        {
            return Some(Outcome::Impossible);
        }

        let mut cap = [f.capacity; 512];

        if self.paths.len() > cap.len() {
            return self.residual(f, bound, exact, b);
        }
        if !self.reserve(f, &mut cap, b)? {
            return Some(Outcome::Impossible);
        }

        let mut used = [0; 512];
        let mut loads = [0; LEGS];

        for (i, o) in f.orders.iter().enumerate() {
            let mut left = o.size;

            for j in self.offsets[i]..self.offsets[i + 1] {
                used[j] = left.min(cap[j]);
                left -= used[j];

                for e in indices(u64::from(self.paths[j])) {
                    loads[e] += used[j];
                }

                if left == 0 {
                    break;
                }
            }
            if left != 0 {
                return Some(Outcome::Impossible);
            }
        }

        let mut any = false;

        for (j, &load) in loads[..self.count].iter().enumerate() {
            if load <= f.capacity {
                continue;
            }

            any = true;
            let mut plan = used;

            if !self.release(f, &mut plan, &cap, j, load - f.capacity, b)? {
                return Some(Outcome::Impossible);
            }
            let Some(mut out) = self.witness(f, &plan, 1) else {
                continue;
            };

            if settled(out.cost) {
                return Some(Outcome::Bound(out.cost));
            }
            if self.assign(
                &mut out.parts[..out.count],
                &mut [f.capacity; LEGS],
                b,
                &mut 64,
            )? {
                return Some(self.keep(out));
            }

            if bound.less(out.cost) {
                bound = out.cost;
            }
        }
        if !any && let Some(ok) = self.witness(f, &used, 1) {
            return Some(self.keep(ok));
        }

        // Two or three links may be unable to carry their unavoidable combined
        // traffic even though neither is individually overloaded.
        for i in 0..self.count {
            b.spend((i + i * i / 2) * self.paths.len())?;

            for j in 0..i {
                let pair = 1 << i | 1 << j;

                if self.impossible(f, pair) || (0..j).any(|k| self.impossible(f, pair | 1 << k)) {
                    return Some(Outcome::Impossible);
                }
            }
        }

        self.residual(f, bound, exact, b)
    }

    fn residual(
        &mut self,
        f: &Fleet,
        bound: Cost,
        exact: bool,
        b: &mut Budget<'_>,
    ) -> Option<Outcome<'_>> {
        if exact && let Some(result) = self.split(f, b) {
            return Some(match result {
                Some(load) => self.keep(load),
                None => Outcome::Impossible,
            });
        }
        // An unsupported denominator or pivot still leaves a
        // lower bound. Stop the search on a spent work budget.
        (b.left != 0).then_some(Outcome::Bound(bound))
    }
}

pub(super) enum Outcome<'a> {
    Impossible,
    Bound(Cost),
    Exact(&'a Shipment),
}

impl Paths {
    pub(super) fn new(f: &Fleet) -> Self {
        Self {
            starts: [0; N],
            ends: [0; LEGS],
            successors: [0; LEGS],
            count: 0,
            offsets: [0; GOODS + 1],
            paths: Vec::with_capacity(2 * f.orders.len()),
            shipment: Shipment::empty(),
        }
    }

    pub(super) fn evaluate(
        &mut self,
        f: &Fleet,
        plan: &Plan,
        ceiling: Option<Cost>,
        exact: bool,
        b: &mut Budget<'_>,
    ) -> Option<Outcome<'_>> {
        if self.enumerate(f, plan, b)? {
            self.price(f, ceiling, exact, b)
        } else {
            Some(Outcome::Impossible)
        }
    }
}
