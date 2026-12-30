//! Match the allocations at every margin. The active indices of
//! each unassigned endpoint stay in increasing order of loss. Filter
//! only the neighbors of the chosen endpoint and reuse the storage
//! above the parent's slice when trying another quantity.

use super::{Budget, N, Pattern, members};

#[derive(Clone, Copy, Default)]
struct Domain {
    start: usize,
    len: usize,
}

struct Search<'a> {
    neighbors: &'a [u64],
    profiles: &'a [Pattern],
    active: Vec<u16>,
    current: [u16; N],
    chosen: [u16; N],
    best: i64,
}

impl Search<'_> {
    fn minimum(&self, domain: Domain) -> i64 {
        self.profiles[usize::from(self.active[domain.start])].loss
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
        let mut next = (usize::MAX, 0);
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
        budget.take(open.count_ones() as usize + local.len)?;
        'option: for k in local.start..local.start + local.len {
            self.active.truncate(mark);
            self.current[i] = self.active[k];
            let choice = &self.profiles[usize::from(self.current[i])];
            let mut floor = others + choice.loss;
            if floor >= self.best {
                break;
            }
            let mut filtered = *domains;
            // Positive shipments have fewer compatible choices on
            // most lanes. Detect their contradictions first.
            let links = remaining & self.neighbors[i];
            let used = members(links).fold(0u64, |set, j| {
                set | (u64::from(choice.quantity[j] != 0) << j)
            });
            for j in members(used).chain(members(links ^ used)) {
                let d = domains[j];
                let prior = self.minimum(d);
                let limit = self.best - floor + prior;
                let start = self.active.len();
                budget.take(d.len)?;
                for z in d.start..d.start + d.len {
                    let id = self.active[z];
                    let other = &self.profiles[usize::from(id)];
                    if other.loss >= limit {
                        break;
                    }
                    if other.quantity[i] == choice.quantity[j] {
                        self.active.push(id);
                    }
                }
                if start == self.active.len() {
                    continue 'option;
                }
                filtered[j] = Domain {
                    start,
                    len: self.active.len() - start,
                };
                floor += self.minimum(filtered[j]) - prior;
            }
            self.visit(remaining, loss + choice.loss, &filtered, budget)?;
        }
        self.active.truncate(mark);
        Some(())
    }
}

pub(super) fn join(
    neighbors: &[u64],
    profiles: &[Pattern],
    start: &[usize; N + 1],
    slack: i64,
    budget: &mut Budget<'_>,
) -> Option<Option<(i64, [u16; N])>> {
    let n = neighbors.len();
    let mut domains = [Domain::default(); N];
    let mut links = [0u64; N];
    for i in 0..n {
        if start[i] >= start[i + 1] {
            return Some(None);
        }
        // An edge with zero shipment in every allocation at both
        // endpoints is already consistent in every descendant.
        let local = &profiles[start[i]..start[i + 1]];
        let unseen = neighbors[i] & !links[i];
        budget.take(local.len() * unseen.count_ones() as usize)?;
        for j in members(unseen) {
            if local.iter().any(|p| p.quantity[j] != 0) {
                links[i] |= 1 << j;
                links[j] |= 1 << i;
            }
        }
        domains[i] = Domain {
            start: start[i],
            len: start[i + 1] - start[i],
        };
    }
    let mut active = Vec::with_capacity(2 * profiles.len());
    active.extend(0..profiles.len() as u16);
    let mut search = Search {
        neighbors: &links[..n],
        profiles,
        active,
        current: [0; N],
        chosen: [0; N],
        best: slack + 1,
    };
    search.visit(u64::MAX >> (N - n), 0, &domains, budget)?;
    Some((search.best <= slack).then_some((search.best, search.chosen)))
}
