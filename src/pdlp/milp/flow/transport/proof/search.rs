//! Match the allocations at every margin. The active indices of
//! each unassigned endpoint stay in increasing order of loss. Filter
//! only the neighbors of the chosen endpoint and reuse the storage
//! above the parent's slice when trying another quantity.

use super::{Budget, N, Pattern, members};

#[derive(Clone, Copy, Default)]
struct Domain {
    offset: usize,
    first: u16,
    len: u16,
}

#[derive(Clone, Copy, Default)]
struct Group {
    start: usize,
    offset: usize,
    words: usize,
}

// Each directed lane has a bit set per positive quantity that actually
// occurs. Slot zero is the union, complemented to test an idle lane.
#[derive(Clone, Copy)]
struct Support {
    offset: usize,
    amounts: u64,
}

fn rank(mask: u64, pos: usize) -> usize {
    (mask & ((1 << pos) - 1)).count_ones() as usize
}

struct Search<'a> {
    support: &'a [Support],
    neighbors: &'a [u64],
    profiles: &'a [Pattern],
    groups: &'a [Group; N],
    active: Vec<u64>,
    current: [u16; N],
    chosen: [u16; N],
    best: i64,
}

impl Search<'_> {
    fn minimum(&self, domain: Domain) -> i64 {
        self.profiles[usize::from(domain.first)].loss
    }

    // Test a block of 64 nearby alternatives together.
    fn retain(
        &mut self,
        i: usize,
        j: usize,
        d: Domain,
        amount: u8,
        limit: i64,
        budget: &mut Budget<'_>,
    ) -> Option<Domain> {
        let group = self.groups[j];
        let item = self.support[group.offset + rank(self.neighbors[j], i)];
        let bit = 1u64 << amount;

        if item.amounts & bit == 0 {
            return Some(Domain::default());
        }
        let masks = item.offset + rank(item.amounts, amount as usize) * group.words;
        let invert = if amount == 0 { u64::MAX } else { 0 };

        budget.take(group.words)?;

        let mut next = Domain {
            offset: self.active.len(),
            ..Domain::default()
        };

        for k in 0..group.words {
            let from = group.start + k * 64;
            let old = self.active[d.offset + k];
            let seen = self.active[masks + k];
            let bits = old & (seen ^ invert);

            if next.len == 0 && bits != 0 {
                let first = from + bits.trailing_zeros() as usize;

                if self.profiles[first].loss >= limit {
                    return Some(Domain::default());
                }
                next.first = first as u16;
            }
            next.len += bits.count_ones() as u16;
            self.active.push(bits);
        }
        Some(next)
    }

    fn visit(
        &mut self,
        open: u64,
        loss: i64,
        domains: &[Domain; N],
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        if open == 0 {
            self.best = loss;
            self.chosen = self.current;
            return Some(());
        }

        let mut bound = loss;
        let mut next = (u16::MAX, 0);

        for i in members(open) {
            let d = domains[i];
            bound += self.minimum(d);

            if bound >= self.best {
                return Some(());
            }

            next = next.min((d.len, i));
        }
        let i = next.1;
        let local = domains[i];
        let others = bound - self.minimum(local);
        let remaining = open ^ (1 << i);
        let mark = self.active.len();
        let group = self.groups[i];
        budget.take(open.count_ones() as usize + usize::from(local.len) + group.words)?;

        'word: for k in 0..group.words {
            'option: for bit in members(self.active[local.offset + k]) {
                self.active.truncate(mark);
                self.current[i] = (group.start + k * 64 + bit) as u16;
                let choice = &self.profiles[usize::from(self.current[i])];
                let mut floor = others + choice.loss;

                if floor >= self.best {
                    break 'word;
                }

                let mut filtered = *domains;
                // Positive shipments have fewer compatible choices on
                // most lanes. Detect their contradictions first.
                let links = remaining & self.neighbors[i];
                let zeros = members(links & !choice.used).map(|j| (j, 0));

                for (j, amount) in choice
                    .shipments()
                    .filter(|(j, _)| links & (1 << j) != 0)
                    .chain(zeros)
                {
                    let d = domains[j];
                    let prior = self.minimum(d);
                    let limit = self.best - floor + prior;
                    filtered[j] = self.retain(i, j, d, amount, limit, budget)?;

                    if filtered[j].len == 0 {
                        continue 'option;
                    }
                    floor += self.minimum(filtered[j]) - prior;
                }
                self.visit(remaining, loss + choice.loss, &filtered, budget)?;
            }
        }

        self.active.truncate(mark);
        Some(())
    }
}

pub(super) fn join(
    profiles: &[Pattern],
    start: &[usize],
    slack: i64,
    budget: &mut Budget<'_>,
) -> Option<Option<(i64, [u16; N])>> {
    let n = start.len() - 1;
    let mut domains = [Domain::default(); N];
    let mut links = [0u64; N];

    for i in 0..n {
        if start[i] >= start[i + 1] {
            return Some(None);
        }
        // An edge with zero shipment in every allocation at both
        // endpoints is already consistent in every descendant.
        let local = &profiles[start[i]..start[i + 1]];
        budget.take(local.len())?;
        let used = local.iter().fold(0, |mask, p| mask | p.used);
        links[i] |= used;

        for j in members(used) {
            links[j] |= 1 << i;
        }
    }

    let mut groups = [Group::default(); N];
    let mut count = 0;

    for i in 0..n {
        groups[i] = Group {
            start: start[i],
            offset: count,
            words: (start[i + 1] - start[i]).div_ceil(64),
        };

        count += links[i].count_ones() as usize;
    }
    let mut support = vec![
        Support {
            offset: 0,
            amounts: 1
        };
        count
    ];

    let mut size = 0;
    let mut scratch = 0;

    for i in 0..n {
        let group = groups[i];
        let local = &profiles[start[i]..start[i + 1]];
        budget.take(local.len() * links[i].count_ones() as usize)?;

        for p in local {
            for (j, q) in p.shipments() {
                support[group.offset + rank(links[i], j)].amounts |= 1 << q;
            }
        }

        for item in &mut support[group.offset..][..links[i].count_ones() as usize] {
            item.offset = size;
            size += group.words * item.amounts.count_ones() as usize;
        }
        let offset = size;
        size += group.words;
        // An assigned neighbor filters each open group at most once
        // down a branch. Siblings reuse the same space.
        scratch += group.words * links[i].count_ones() as usize;
        domains[i] = Domain {
            offset,
            first: start[i] as u16,
            len: local.len() as u16,
        };
    }
    budget.take(size)?;
    let mut active = Vec::with_capacity(size + scratch);
    active.resize(size, 0);

    for i in 0..n {
        let group = groups[i];
        let offset = domains[i].offset;
        let local = &profiles[start[i]..start[i + 1]];

        for (k, choice) in local.iter().enumerate() {
            let bit = 1 << (k % 64);
            active[offset + k / 64] |= bit;

            for (j, q) in choice.shipments() {
                let item = support[group.offset + rank(links[i], j)];
                active[item.offset + k / 64] |= bit;
                active[item.offset + k / 64 + rank(item.amounts, q as usize) * group.words] |= bit;
            }
        }
    }
    let mut search = Search {
        neighbors: &links[..n],
        groups: &groups,
        support: &support,
        profiles,
        active,
        current: [0; N],
        chosen: [0; N],
        best: slack + 1,
    };
    search.visit(u64::MAX >> (N - n), 0, &domains, budget)?;
    Some((search.best <= slack).then_some((search.best, search.chosen)))
}
