//! Solve a weighted selection problem and explain failed selections
//! by positive cycles. The explanations are inequalities on the
//! original rewards, so later tries can reuse them after backtracking.

use super::cuts::{Cuts, Paid};
use super::{Arc, Choices, Clause, Distances, PORTS, SPAN, UNREACHED};

struct Undo {
    pos: u16,
    old: i32,
    reason: u64,
}

struct Level {
    clause: Clause,
    remaining: u8,
    conflict: u64,
    checkpoint: usize,
    live: usize,
}

enum Trial {
    Feasible,
    Conflict(u64),
    Overload(u64),
}

pub(super) struct Optimizer<'a> {
    choices: &'a Choices,
    graph: Distances,
    reason: Vec<u64>,
    trail: Vec<Undo>,
    cuts: Cuts,
    unit_weights: bool,
    levels: Vec<Level>,
    order: Vec<u16>,
    endpoints: Vec<u16>,
    // Cap cell updates, scans and repeated trials independently of
    // the wall clock. An exhausted budget returns to general MILP.
    work: u64,
    stop: &'a dyn Fn() -> bool,
}

impl<'a> Optimizer<'a> {
    pub(super) fn new(choices: &'a Choices, graph: Distances, stop: &'a dyn Fn() -> bool) -> Self {
        Self {
            reason: vec![0; graph.d.len()],
            order: Vec::with_capacity(choices.clauses.len()),
            endpoints: Vec::with_capacity(graph.n),
            graph,
            choices,
            trail: Vec::new(),
            cuts: Cuts::new(),
            unit_weights: choices.weights.iter().all(|&v| v <= 1),
            levels: Vec::new(),
            work: 1 << 29,
            stop,
        }
    }

    fn charge(&mut self, cost: usize) -> Option<()> {
        let before = self.work;
        self.work = self.work.checked_sub(cost as u64 + 1)?;

        if (self.work >> 16) != (before >> 16) && (self.stop)() {
            return None;
        }
        Some(())
    }

    fn undo(&mut self, checkpoint: usize) {
        while self.trail.len() > checkpoint {
            let item = self.trail.pop().expect("pending update");
            let pos = usize::from(item.pos);
            self.graph.d[pos] = item.old;
            self.reason[pos] = item.reason;
        }
    }

    // Read a path directly or via the origin. A new longest path
    // either avoids zero or separates into two distances incident
    // to zero. Only the former needs a separate matrix entry.
    fn value(&self, from: u16, to: u16) -> (i32, u64) {
        let i = usize::from(from) * self.graph.n;
        let j = usize::from(to);
        let direct = self.graph.d[i + j];
        let l = self.graph.d[i];
        let r = self.graph.d[j];

        if l != UNREACHED && r != UNREACHED && l + r > direct {
            (l + r, self.reason[i] | self.reason[j])
        } else {
            (direct, self.reason[i + j])
        }
    }

    // On clocks with a finite latest time, -d[i,0] is one
    // simultaneous potential. Mandatory paths and any supported
    // alternatives hold together on that face. Unbounded clocks
    // can still be recovered from the full network at the end.
    fn fits_latest(&self, e: Arc) -> bool {
        let last = self.graph.get(e.from, 0);
        let next = self.graph.get(e.to, 0);
        last != UNREACHED && next != UNREACHED && last - next >= e.lag
    }

    pub(super) fn supports(&self, e: Arc) -> bool {
        self.fits_latest(e) || self.value(e.from, e.to).0 >= e.lag
    }

    // No positive cycle was possible for this arc, so every path
    // improves by traversing a -> b at most once. Entries feeding
    // a and those reachable from b remain valid during this update.
    // Test its predecessor and successor sets before crossing them.
    // Paths through an unused endpoint were priced in the base graph.
    fn extend(&mut self, e: Arc, requires: u64) -> Option<()> {
        let mut from = [0u16; PORTS];
        let mut to = [0u16; PORTS];
        let mut left = 0;
        let mut right = 0;
        let n = self.graph.n;
        let a = usize::from(e.from);
        let b = usize::from(e.to);

        for &v in &self.endpoints {
            let before = self.graph.get(v, e.from);
            let after = self.graph.get(e.to, v);

            if before != UNREACHED && before + e.lag > self.graph.get(v, e.to) {
                from[left] = v;
                left += 1;
            }
            if after != UNREACHED && e.lag + after > self.graph.get(e.from, v) {
                to[right] = v;
                right += 1;
            }
        }
        self.charge(left * right + 2 * self.endpoints.len())?;
        let d = &mut self.graph.d;

        for &row in &from[..left] {
            let i = usize::from(row) * n;
            let part = d[i + a] + e.lag;
            let reason = self.reason[i + a] | requires;

            for &column in &to[..right] {
                let j = usize::from(column);
                let next = part + d[b * n + j];

                if next <= d[i + j] {
                    continue;
                }
                if !(-SPAN..=SPAN).contains(&next) || self.trail.len() >= 1 << 18 {
                    return None;
                }
                self.trail.push(Undo {
                    pos: (i + j) as u16,
                    old: d[i + j],
                    reason: self.reason[i + j],
                });
                self.reason[i + j] = reason | self.reason[b * n + j];
                d[i + j] = next;
            }
        }
        Some(())
    }

    // Branch first on the group with the fewest options. Break ties
    // by the fraction of the interval removed by imposing each arc.
    fn next(&mut self, mut count: usize) -> Option<Option<Level>> {
        loop {
            self.charge(count)?;

            let mut changed = false;
            let mut best = None;
            let mut rank = (u32::MAX, 0, 0);
            let mut live = 0;

            'groups: for k in 0..count {
                let index = self.order[k];
                let clause = self.choices.clauses[usize::from(index)];
                let mut reason = clause.requires;
                let mut remaining = 0u8;
                let mut score = 0_i64;
                let mut supported = false;

                for (j, arm) in self.choices.arms(clause).iter().enumerate() {
                    let e = arm.edge;
                    let lo = self.value(e.from, e.to).0;

                    if lo >= e.lag {
                        continue 'groups;
                    }

                    let (back, why) = self.value(e.to, e.from);

                    if back > -e.lag {
                        // This option would close a positive cycle.
                        reason |= why;
                        continue;
                    }

                    remaining |= 1 << j;
                    supported |= self.fits_latest(e);

                    if lo != UNREACHED && back != UNREACHED {
                        score += 1024 * i64::from(e.lag - lo) / i64::from(-back - lo);
                    }
                }

                // A sole surviving alternative is forced. Its explanation
                // also needs every path ruling out the other alternatives.
                if remaining.is_power_of_two() {
                    let e = self.choices.arms(clause)[remaining.trailing_zeros() as usize].edge;
                    self.extend(e, reason)?;
                    changed = true;
                    continue;
                }
                self.order.swap(k, live);
                live += 1;

                // Keep supported groups live. Another branch may move
                // the potential and make one of them fail later.
                if supported {
                    continue;
                }

                let key = (remaining.count_ones(), -score, index);

                if key < rank {
                    rank = key;
                    best = Some(Level {
                        clause,
                        remaining,
                        conflict: reason,
                        checkpoint: self.trail.len(),
                        live: 0,
                    });

                    if remaining == 0 {
                        break;
                    }
                }
            }

            if changed && best.as_ref().is_none_or(|v| v.remaining != 0) {
                count = live;
                continue;
            }
            if let Some(level) = &mut best {
                level.live = live;
            }
            return Some(best);
        }
    }

    fn descend(&mut self, mut level: Level) -> Option<usize> {
        let j = level.remaining.trailing_zeros() as usize;
        level.remaining &= level.remaining - 1;
        let arc = self.choices.arms(level.clause)[j].edge;
        self.extend(arc, level.clause.requires)?;
        let live = level.live;
        self.levels.push(level);

        Some(live)
    }

    // A successful trial leaves every block ready for reconstruction.
    // If even the mandatory clauses conflict, defer to general MILP.
    fn check(&mut self, mask: u64) -> Option<Trial> {
        self.charge(self.choices.clauses.len())?;
        self.undo(0);

        let mut start = 0;

        for block in self.choices.clauses.chunk_by(|a, b| a.block == b.block) {
            let end = start + block.len();
            let conflict = self.check_block(mask, start..end)?;

            if !matches!(conflict, Trial::Feasible) {
                return Some(conflict);
            }

            start = end;
        }
        Some(Trial::Feasible)
    }

    fn check_block(&mut self, mask: u64, range: std::ops::Range<usize>) -> Option<Trial> {
        self.levels.clear();
        self.order.clear();
        self.endpoints.clear();

        let mut used = [false; PORTS];
        used[0] = true;

        for i in range {
            let c = self.choices.clauses[i];

            if c.requires & mask != c.requires {
                continue;
            }

            self.order.push(i as u16);

            for opt in self.choices.arms(c) {
                used[usize::from(opt.edge.from)] = true;
                used[usize::from(opt.edge.to)] = true;
            }
        }
        for (i, &present) in used[..self.graph.n].iter().enumerate() {
            if present {
                self.endpoints.push(i as u16);
            }
        }

        if let Some(core) =
            super::capacity::conflict(self.choices, &self.graph, &self.endpoints[1..], &self.order)
        {
            return (core != 0).then_some(Trial::Overload(core));
        }
        let mut live = self.order.len();

        'visit: loop {
            let Some(level) = self.next(live)? else {
                return Some(Trial::Feasible);
            };

            if level.remaining != 0 {
                live = self.descend(level)?;
                continue;
            }

            let mut conflict = level.conflict;

            while let Some(mut earlier) = self.levels.pop() {
                self.undo(earlier.checkpoint);

                // Every use of this branch includes all its rewards.
                // If one is absent the contradiction is independent
                // of that choice and we can skip its other options.
                if conflict & earlier.clause.requires != earlier.clause.requires {
                    continue;
                }
                earlier.conflict |= conflict;

                if earlier.remaining != 0 {
                    live = self.descend(earlier)?;
                    continue 'visit;
                }

                conflict = earlier.conflict;
            }
            return (conflict != 0).then_some(Trial::Conflict(conflict));
        }
    }

    fn weight(&self, bit: u64) -> u64 {
        u64::from(self.choices.weights[bit.trailing_zeros() as usize])
    }

    // Every conflict still contained in the selection costs at
    // least one unlocked reward. Disjoint sets can be paid together.
    fn choose(
        &mut self,
        mask: u64,
        locked: u64,
        value: u64,
        target: u64,
        paid: &Paid,
    ) -> Option<Selection> {
        if value < target {
            return Some(Selection::Bound(value));
        }
        // Learning can only remove selections. Retry from the current
        // choices to avoid rebuilding the path from the root.
        let mut branch = loop {
            self.charge(self.cuts.len)?;

            let mut upper = value;
            let mut counted = 0;

            let mut fewest = u32::MAX;
            let mut branch = 0;

            for cut in self.cuts.remaining(paid) {
                let options = cut & !locked;

                if options == 0 {
                    return Some(Selection::Bound(0));
                }
                if options.count_ones() < fewest {
                    fewest = options.count_ones();
                    branch = options;
                }

                if options & counted == 0 {
                    counted |= options;
                    let mut price = 1;

                    if !self.unit_weights {
                        price = u64::MAX;
                        let mut rest = options;

                        while rest != 0 {
                            price = price.min(self.weight(rest));
                            rest &= rest - 1;
                        }
                    }
                    upper -= price;

                    if upper < target {
                        return Some(Selection::Bound(upper));
                    }
                }
            }
            if branch != 0 {
                break branch;
            }

            // A window overload already selects a small conflicting
            // set. Recheck cycle explanations to drop redundant bits.
            let (mut core, mut rest) = match self.check(mask)? {
                Trial::Feasible => return Some(Selection::Picked(mask)),
                Trial::Conflict(set) => (set, set),
                Trial::Overload(set) => (set, 0),
            };

            while rest != 0 {
                let bit = rest.isolate_lowest_one();

                match self.check(core ^ bit)? {
                    Trial::Feasible => {}
                    Trial::Conflict(set) => core = set,
                    Trial::Overload(set) => {
                        core = set;
                        break;
                    }
                }
                rest = (rest & (rest - 1)) & core;
            }
            self.cuts.insert(core)?;
        };

        // Branch on the first reward omitted from this conflict.
        // Lock earlier alternatives to avoid visiting a set twice.
        let mut locked = locked;
        let mut best = 0;

        // A conflict learned in one child may change the next vote.
        let mut next = [0; 64];

        while branch != 0 {
            let mut bit = branch.isolate_lowest_one();
            let mut rest = branch & (branch - 1);
            let mut score = if rest == 0 {
                0
            } else {
                self.cuts.votes(paid, bit)
            };

            while rest != 0 {
                let other = rest.isolate_lowest_one();
                let votes = self.cuts.votes(paid, other);

                if votes * self.weight(bit) > score * self.weight(other) {
                    bit = other;
                    score = votes;
                }

                rest &= rest - 1;
            }
            self.cuts.pay(paid, bit, &mut next);

            match self.choose(mask ^ bit, locked, value - self.weight(bit), target, &next)? {
                Selection::Picked(set) => return Some(Selection::Picked(set)),
                Selection::Bound(bound) => best = best.max(bound),
            }
            locked |= bit;
            branch ^= bit;
        }

        Some(Selection::Bound(best))
    }

    pub(super) fn maximum(&mut self) -> Option<u64> {
        let all = self.choices.all;
        let total = self.choices.weights.iter().copied().map(u64::from).sum();
        let mut target = total;

        loop {
            if (self.stop)() {
                return None;
            }
            match self.choose(all, 0, total, target, &[0; 64])? {
                Selection::Bound(upper) => {
                    if upper >= target {
                        return None;
                    }
                    target = upper;
                }
                Selection::Picked(mask) => {
                    return Some(mask);
                }
            }
        }
    }
}

enum Selection {
    Bound(u64),
    Picked(u64),
}

#[test]
fn paths_through_the_origin_recover_every_length_and_explanation() {
    use super::OptionArc;

    let mut draw = crate::pdlp::milp::random_index(635211);
    let mut omitted = 0;

    for _ in 0..40 {
        let n = 5 + draw(10);
        let mut full = Distances::new(n);
        let mut options = Vec::new();

        for j in 0..n {
            let from = j as u16;
            let to = ((j + 1) % n) as u16;
            options.push(OptionArc {
                edge: Arc { from, to, lag: 0 },
                column: 0,
            });

            if draw(5) != 0 {
                full.insert(Arc {
                    from,
                    to: 0,
                    lag: -6,
                });
            }
            if draw(5) != 0 {
                full.insert(Arc {
                    from: 0,
                    to: from,
                    lag: -6,
                });
            }
            if draw(2) != 0 {
                full.insert(Arc {
                    from,
                    to,
                    lag: -(draw(8) as i32),
                });
            }
        }
        let mut choices = Choices {
            clauses: Vec::new(),
            options,
            all: 0,
            weights: [0; 64],
        };
        full.close(&|| false).unwrap();
        let base = full.d.clone();
        let projected = full.project(&mut choices, &|| false).unwrap();
        assert_eq!(projected.n, n);
        omitted += projected
            .d
            .iter()
            .zip(&full.d)
            .filter(|(a, b)| a != b)
            .count();

        let mut search = Optimizer::new(&choices, projected, &|| false);
        search.endpoints.extend(0..n as u16);

        let mut optional = Vec::new();

        for _ in 0..48 {
            let from = draw(n) as u16;
            let to = draw(n) as u16;
            let lag = draw(19) as i32 - 9;

            if full.get(from, to) >= lag || full.get(to, from) > -lag {
                continue;
            }
            let edge = Arc { from, to, lag };
            search.extend(edge, 1 << optional.len()).unwrap();
            optional.push(edge);
            full.insert(edge);
            full.close(&|| false).unwrap();

            for a in 0..n as u16 {
                for b in 0..n as u16 {
                    assert_eq!(search.value(a, b).0, full.get(a, b));
                }
            }

            // Replaying the explanation alone must justify this distance.
            let from = draw(n) as u16;
            let to = draw(n) as u16;
            let (distance, reason) = search.value(from, to);
            let mut proof = Distances { n, d: base.clone() };

            for (k, &arc) in optional.iter().enumerate() {
                if reason & (1 << k) != 0 {
                    proof.insert(arc);
                }
            }

            proof.close(&|| false).unwrap();
            assert_eq!(proof.get(from, to), distance);
        }

        search.undo(0);

        for i in 0..n {
            for j in 0..n {
                assert_eq!(search.value(i as u16, j as u16), (base[i * n + j], 0));
            }
        }
    }
    assert!(omitted > 200);
}
