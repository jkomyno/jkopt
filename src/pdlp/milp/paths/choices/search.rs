//! Solve a weighted selection problem and explain failed selections
//! by positive cycles. The explanations are inequalities on the
//! original rewards, so later tries can reuse them after backtracking.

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

pub(super) struct Optimizer<'a> {
    choices: &'a Choices,
    graph: Distances,
    reason: Vec<u64>,
    trail: Vec<Undo>,
    cuts: Vec<u64>,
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
            cuts: Vec::new(),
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

    pub(super) fn implies(&self, e: Arc) -> bool {
        self.graph.get(e.from, e.to) >= e.lag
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
    fn next(&mut self, count: usize) -> Option<Level> {
        let mut best = None;
        let mut rank = (u32::MAX, 0, 0);
        let mut live = 0;
        let n = self.graph.n;

        'groups: for k in 0..count {
            let index = self.order[k];
            let clause = self.choices.clauses[usize::from(index)];
            let mut reason = clause.requires;
            let mut remaining = 0u8;
            let mut score = 0_i64;

            for (j, arm) in self.choices.arms(clause).iter().enumerate() {
                let e = arm.edge;
                let lo = self.graph.get(e.from, e.to);

                if lo >= e.lag {
                    continue 'groups;
                }

                let pos = usize::from(e.to) * n + usize::from(e.from);
                let back = self.graph.d[pos];

                if back > -e.lag {
                    // This option would close a positive cycle.
                    reason |= self.reason[pos];
                    continue;
                }

                remaining |= 1 << j;

                if lo != UNREACHED && back != UNREACHED {
                    score += 1024 * i64::from(e.lag - lo) / i64::from(-back - lo);
                }
            }

            self.order.swap(k, live);
            live += 1;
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
        if let Some(level) = &mut best {
            level.live = live;
        }
        best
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

    // A nonempty mask is a set of rewards that cannot coexist. Zero
    // leaves a consistent graph for reconstruction. Abort on a globally
    // inconsistent mandatory clause instead of inferring feasibility.
    fn check(&mut self, mask: u64) -> Option<u64> {
        self.charge(self.choices.clauses.len())?;
        self.undo(0);
        self.levels.clear();
        self.order.clear();
        self.endpoints.clear();

        let mut used = [false; PORTS];

        for (i, &c) in self.choices.clauses.iter().enumerate() {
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

        let mut live = self.order.len();

        'visit: loop {
            self.charge(live)?;
            let Some(level) = self.next(live) else {
                return Some(0);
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
            return (conflict != 0).then_some(conflict);
        }
    }

    fn weight(&self, bit: u64) -> u64 {
        u64::from(self.choices.weights[bit.trailing_zeros() as usize])
    }

    // Every conflict still contained in the selection costs at
    // least one unlocked reward. Disjoint sets can be paid together.
    fn choose(&mut self, mask: u64, locked: u64, value: u64, target: u64) -> Option<Selection> {
        if value < target {
            return Some(Selection::Bound(value));
        }

        self.charge(self.cuts.len())?;

        let mut upper = value;
        let mut counted = 0;
        let mut count = [0u16; 64];
        let mut fewest = u32::MAX;
        let mut branch = 0;

        for &cut in &self.cuts {
            if cut & mask != cut {
                continue;
            }
            let mut options = cut & !locked;

            if options == 0 {
                return Some(Selection::Bound(0));
            }
            if options.count_ones() < fewest {
                fewest = options.count_ones();
                branch = options;
            }

            let mut cheapest = u32::MAX;
            let group = options;

            while options != 0 {
                let j = options.trailing_zeros() as usize;
                cheapest = cheapest.min(self.choices.weights[j]);
                count[j] += 1;
                options &= options - 1;
            }
            if group & counted == 0 {
                counted |= group;
                upper -= u64::from(cheapest);

                if upper < target {
                    return Some(Selection::Bound(upper));
                }
            }
        }
        if branch == 0 {
            return Some(Selection::Picked(mask));
        }

        // Branch on the first reward omitted from this conflict.
        // Lock earlier alternatives to avoid visiting a set twice.
        let mut locked = locked;
        let mut best = 0;

        while branch != 0 {
            let mut bit = branch.isolate_lowest_one();
            let mut rest = branch & (branch - 1);
            let votes = |v: u64| u64::from(count[v.trailing_zeros() as usize]);

            while rest != 0 {
                let next = rest.isolate_lowest_one();

                if votes(next) * self.weight(bit) > votes(bit) * self.weight(next) {
                    bit = next;
                }

                rest &= rest - 1;
            }
            match self.choose(mask ^ bit, locked, value - self.weight(bit), target)? {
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
            match self.choose(all, 0, total, target)? {
                Selection::Bound(upper) => {
                    if upper >= target {
                        return None;
                    }
                    target = upper;
                }
                Selection::Picked(mask) => {
                    let mut core = self.check(mask)?;

                    if core == 0 {
                        return Some(mask);
                    }
                    // Recheck the explanation on its own endpoints.
                    // Removing redundant decisions strengthens the
                    // inequality for every future selection.
                    let mut rest = core;

                    while rest != 0 {
                        let bit = rest.isolate_lowest_one();
                        let smaller = self.check(core ^ bit)?;

                        if smaller != 0 {
                            core = smaller;
                        }
                        rest = (rest & (rest - 1)) & core;
                    }
                    if self.cuts.len() >= 4096 {
                        return None;
                    }
                    self.cuts.push(core);
                }
            }
        }
    }
}

enum Selection {
    Bound(u64),
    Picked(u64),
}
