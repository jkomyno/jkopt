//! Minimize the maximum load after relaxing all but the assignment and
//! load rows. Every remaining placement of one job has the same demand
//! wherever it is active. The caller checks any plan in the full model.

use super::TRIES;

// A job's placement masks never change. Only the remaining room
// and periods already charged to that job differ between siblings.
#[derive(Clone, Copy)]
struct State {
    load: [usize; 64],
    peak: usize,
    reserved: [u64; 64],
    open: u64,
}

impl State {
    fn blocked(&self, n: usize, weight: usize, limit: usize) -> u64 {
        if self.peak + weight < limit {
            return 0;
        }

        let mut mask = 0;

        for (i, &r) in self.load[..n].iter().enumerate() {
            mask |= u64::from(r + weight >= limit) << i;
        }
        mask
    }

    fn charge(&mut self, job: usize, weight: usize, mask: u64) {
        let mut extra = mask & !self.reserved[job];
        self.reserved[job] |= mask;

        while extra != 0 {
            let i = extra.trailing_zeros() as usize;
            self.load[i] += weight;
            self.peak = self.peak.max(self.load[i]);
            extra &= extra - 1;
        }
    }
}

struct Choices<'a> {
    groups: &'a [Vec<usize>],
    periods: usize,
    weight: [usize; 64],
    mask: Vec<u64>,
}

struct Search {
    lower: usize,
    limit: usize,
    left: usize,
    plan: [usize; 64],
}

enum Step {
    Conflict,
    Complete,
    Branch(usize),
}

impl Choices<'_> {
    // Every formerly discarded placement still lacks room. A placement
    // using the common periods alone dominates all its alternatives as
    // far as capacities are concerned. Check the original rows afterwards.
    fn propagate(&self, node: &mut State, selected: &mut [usize], limit: usize) -> Step {
        loop {
            let mut changed = false;
            let mut branch = Step::Complete;
            let mut score = usize::MAX;
            let mut open = node.open;

            while open != 0 {
                let k = open.trailing_zeros() as usize;
                open &= open - 1;
                let weight = self.weight[k];
                let blocked = node.blocked(self.periods, weight, limit) & !node.reserved[k];
                let mut available = self.groups[k]
                    .iter()
                    .copied()
                    .filter(|&j| self.mask[j] & blocked == 0);
                let Some(first) = available.next() else {
                    return Step::Conflict;
                };
                let mut common = self.mask[first];
                let mut count = 1;

                for j in available {
                    common &= self.mask[j];
                    count += 1;
                }
                if common != node.reserved[k] {
                    node.charge(k, weight, common);
                    changed = true;
                }
                if common == self.mask[first] {
                    node.open &= !(1 << k);
                    selected[k] = first;
                } else if count * 65536 / weight < score {
                    branch = Step::Branch(k);
                    score = count * 65536 / weight;
                }
            }

            if !changed {
                return branch;
            }
        }
    }

    // The limit is exclusive. A completed branch can tighten it for
    // every sibling. False means some subtree remains unexplored.
    fn place(
        &self,
        mut node: State,
        selected: &mut [usize],
        search: &mut Search,
        stop: &impl Fn() -> bool,
    ) -> bool {
        if node.peak >= search.limit {
            return true;
        }

        if search.left == 0 || stop() {
            return false;
        }
        search.left -= 1;
        let k = match self.propagate(&mut node, selected, search.limit) {
            Step::Conflict => return true,
            Step::Complete => {
                search.limit = node.peak;
                search.plan[..self.groups.len()].copy_from_slice(&selected[..self.groups.len()]);
                return true;
            }
            Step::Branch(k) => k,
        };
        node.open &= !(1 << k);
        let weight = self.weight[k];
        let blocked = node.blocked(self.periods, weight, search.limit) & !node.reserved[k];

        for &j in &self.groups[k] {
            if self.mask[j] & blocked != 0 {
                continue;
            }

            let mut next = node;
            next.charge(k, weight, self.mask[j]);
            selected[k] = j;

            if !self.place(next, selected, search, stop) {
                return false;
            }

            if search.limit == search.lower || node.peak >= search.limit {
                break;
            }
        }
        true
    }
}

// Try the certified pair bound first. If it cannot be attained
// quickly, small products admit a separate search for the minimum.
// Only finishing that search can raise the lower bound.
pub(super) fn minimum(
    groups: &mut [Vec<usize>],
    loads: &[(Vec<u16>, usize)],
    lower: usize,
    stop: impl Fn() -> bool,
) -> Option<(usize, [usize; 64])> {
    let count = groups.iter().fold(1usize, |v, g| v.saturating_mul(g.len()));
    let small = count <= TRIES * 64;

    if lower == 0 && !small {
        return None;
    }

    let mut node = State {
        load: [0; 64],
        peak: 0,
        reserved: [0; 64],
        open: u64::MAX >> (64 - groups.len()),
    };

    for (r, (_, fixed)) in node.load.iter_mut().zip(loads) {
        *r = *fixed;
        node.peak = node.peak.max(*fixed);
    }
    let mut mask = vec![0u64; loads[0].0.len()];
    let mut weight = [0; 64];

    for (k, group) in groups.iter_mut().enumerate() {
        let mut w = 0;

        for &j in group.iter() {
            for (i, (load, _)) in loads.iter().enumerate() {
                if load[j] != 0 {
                    if w != 0 && w != load[j] {
                        return None;
                    }
                    w = load[j];
                    mask[j] |= 1 << i;
                }
            }
        }
        weight[k] = usize::from(w.max(1));
        // Use fewer periods first so later jobs have more room.
        group.sort_unstable_by_key(|&j| mask[j].count_ones());
    }
    let choices = Choices {
        groups,
        periods: loads.len(),
        mask,
        weight,
    };

    let mut selected = [0; 64];
    let mut search = Search {
        limit: lower + 1,
        lower,
        left: 256,
        plan: [0; 64],
    };
    choices.place(node, &mut selected, &mut search, &stop);

    if search.limit != lower {
        if !small || stop() {
            return None;
        }

        search.limit = usize::MAX;
        search.left = TRIES;

        if !choices.place(node, &mut selected, &mut search, &stop) {
            return None;
        }
    }
    (lower..usize::MAX)
        .contains(&search.limit)
        .then_some((search.limit, search.plan))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tightening_the_peak_matches_all_assignments() {
        let mut next = super::super::super::random_index(285679);

        for case in 0..192 {
            let mut groups: Vec<_> = (0..6)
                .map(|k| (3 * k..3 * k + 3).collect::<Vec<_>>())
                .collect();

            let weights: [u16; 6] = std::array::from_fn(|_| (1 + next(65535)) as u16);
            let loads: Vec<_> = (0..1 + next(12))
                .map(|_| {
                    let row = (0..18)
                        .map(|j| {
                            if next(4) > case % 4 {
                                weights[j / 3]
                            } else {
                                0
                            }
                        })
                        .collect::<Vec<_>>();
                    (row, next(65536))
                })
                .collect();

            let cost = |plan: &[usize]| {
                loads
                    .iter()
                    .map(|(row, fixed)| {
                        fixed + plan.iter().map(|&j| usize::from(row[j])).sum::<usize>()
                    })
                    .max()
                    .unwrap()
            };

            let best = (0..3_usize.pow(6))
                .map(|mut code| {
                    let plan: [usize; 6] = std::array::from_fn(|k| {
                        let j = 3 * k + code % 3;
                        code /= 3;
                        j
                    });
                    cost(&plan)
                })
                .min()
                .unwrap();

            for lower in [0, best / 2, best] {
                let (value, plan) = minimum(&mut groups, &loads, lower, || false).unwrap();
                assert_eq!(value, best, "case {case}");
                assert_eq!(cost(&plan[..6]), best);

                for (i, g) in groups.iter().enumerate() {
                    assert!(g.contains(&plan[i]));
                }
            }
        }
    }

    #[test]
    fn all_periods_and_jobs_fit_in_their_masks() {
        let mut groups: Vec<_> = (0..64).map(|k| vec![k]).collect();
        let loads = vec![(vec![u16::MAX; 64], 65535); 64];
        let best = 65 * 65535;
        let (value, plan) = minimum(&mut groups, &loads, best, || false).unwrap();
        assert_eq!(value, best);
        assert!(plan.iter().copied().eq(0..64));
    }

    #[test]
    fn mixed_demands_and_unfinished_searches_never_raise_the_bound() {
        let mut jobs = [vec![0, 1]];
        let rows = [(vec![7, 0], 4), (vec![0, 9], 0)];
        assert!(minimum(&mut jobs, &rows, 0, || false).is_none());
        let rows = [(vec![7, 0], 4), (vec![0, 7], 0)];
        assert!(minimum(&mut jobs, &rows, 0, || true).is_none());
        let calls = std::cell::Cell::new(0);
        let stopped = || {
            calls.set(calls.get() + 1);
            calls.get() >= 4
        };
        assert!(minimum(&mut jobs, &rows, 0, stopped).is_none());
        assert_eq!(minimum(&mut jobs, &rows, 0, || false).unwrap().0, 7);
    }

    #[test]
    fn large_weights_can_force_the_minimum_above_the_pair_bound() {
        let mut jobs: Vec<_> = (0..16).map(|k| vec![2 * k, 2 * k + 1]).collect();
        let mut a = vec![0; 32];
        let mut b = a.clone();

        for k in 0..13 {
            a[k * 2] = u16::MAX;
            b[k * 2 + 1] = u16::MAX;
        }
        let lower = super::super::pair(&jobs, &a, &b, 0, 0);
        assert_eq!(lower, (13 * 65535usize).div_ceil(2));
        let (value, _) = minimum(&mut jobs, &[(a, 0), (b, 0)], lower, || false).unwrap();
        assert_eq!(value, 7 * 65535);
    }
}
