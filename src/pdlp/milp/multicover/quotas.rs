//! Unit-price covering with binary choices and divisible resources.
//! Group rows that use the same divisible resources. Every fixed binary
//! assignment leaves integer shortfalls in units of the input demands.
//! The largest shortfall is at least the ceiling of their average. This
//! argument leaves the divisible variables free to take any real values.

use super::super::{Incumbent, Problem, candidate, rounding};

mod components;

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();

    if ids.is_empty() || ids.len() >= n || n > 64 || p.num_rows() > 256 || stop() {
        return None;
    }
    let sign = p.sense().sign();
    let vars = p.var_bounds();

    if !(0..n).all(|j| vars.lower()[j] == 0. && vars.upper()[j] == 1. && p.objective()[j] == sign) {
        return None;
    }

    let binary = ids.iter().fold(0u64, |set, &j| set | 1 << j);
    let bounds = p.row_bounds();
    let mut rows = Vec::with_capacity(p.num_rows());
    let mut unit = 1;

    for i in 0..p.num_rows() {
        let (cols, values) = p.constraints().row(i);
        let a = *values.first()?;

        if a == 0. || !values.iter().all(|&x| x == a) {
            return None;
        }
        let rhs = if a > 0. {
            bounds.lower()[i]
        } else {
            bounds.upper()[i]
        };

        if !rhs.is_finite() {
            return None;
        }
        let (lo, hi) = rounding::quotient(rhs, a);

        if lo != hi || !(0.5..=64.).contains(&lo) || (2. * lo).fract() != 0. {
            return None;
        }
        if lo.fract() != 0. {
            unit = 2;
        }

        let mask = cols.iter().fold(0u64, |set, &j| set | 1 << j);
        rows.push((mask, (2. * lo) as u32));
    }
    if let Some(x) = components::solve(&rows, binary, n, &stop) {
        return candidate(p, x, ids, 0.);
    }

    if unit == 1 {
        for (_, v) in &mut rows {
            *v /= 2;
        }
    }

    // Only the required coverage contributes to the bound. Check any
    // unused upper limits and the original row scaling on the witness.
    let model = Cover::new(&rows, binary, unit)?;
    let plan = model.search(&stop)?;

    if stop() {
        return None;
    }

    let x = (0..n)
        .map(|j| {
            f64::from((plan.selected >> j) & 1 != 0) + 0.5 * f64::from((plan.half >> j) & 1 != 0)
        })
        .collect();

    candidate(p, x, ids, 0.)
}

const BLOCKS: usize = 64;
const GROUPS: usize = 16;
const GROUP_WIDTH: usize = 20;

#[derive(Clone, Copy, Debug)]
struct Row {
    items: u64,
    need: u32,
}

impl Row {
    fn missing(self, selected: u64, unit: u32) -> u32 {
        self.need
            .saturating_sub(unit * (self.items & selected).count_ones())
    }
}

struct Block {
    resources: u64,
    rows: Vec<Row>,
    demand: u32,
}

impl Block {
    fn supplied(&self, full: u64, half: u64, unit: u32) -> u32 {
        unit * (self.resources & full).count_ones()
            + unit * (self.resources & half).count_ones() / 2
    }

    fn count(&self, selected: u64) -> u32 {
        self.rows
            .iter()
            .map(|r| (r.items & selected).count_ones())
            .sum()
    }
}

// For two rows whose other groups have constant combined coverage,
// replacing one group in a representative mask gives their exact sum.
struct Pair {
    first: u64,
    second: u64,
    need: u32,
    block: usize,
}

impl Pair {
    fn minimum(&self, selection: u64, unit: u32) -> u32 {
        let hits = (self.first & selection).count_ones() + (self.second & selection).count_ones();
        self.need.saturating_sub(unit * hits).div_ceil(2)
    }
}

struct Group {
    items: u64,
    pairs: Vec<Pair>,
}

struct Cover {
    unit: u32,
    blocks: Vec<Block>,
    groups: Vec<Group>,
    disjoint: Vec<(usize, usize)>,
    resources: u64,
    start: u32,
    first: u32,
}

fn bits(mut set: u64) -> impl Iterator<Item = u64> {
    std::iter::from_fn(move || {
        let b = set.isolate_lowest_one();
        set ^= b;
        (b != 0).then_some(b)
    })
}

impl Cover {
    fn new(rows: &[(u64, u32)], binary: u64, unit: u32) -> Option<Self> {
        let mut blocks: Vec<Block> = Vec::new();
        let mut resources = 0;
        let mut all = 0;
        let mut first = 0;
        let mut start = 0;

        for &(mask, need) in rows {
            if need == 0 || need > unit * mask.count_ones() {
                return None;
            }
            let r = mask & !binary;
            resources |= r;
            all |= mask;
            start = start.max(need);

            if r == 0 {
                first = first.max(need.div_ceil(unit));
            }

            // Keep each pure binary requirement as a separate equation
            // on counts, even when it shares no divisible resources.
            let i = blocks
                .iter()
                .position(|b| r != 0 && b.resources == r)
                .unwrap_or(blocks.len());

            if i == blocks.len() {
                if i == BLOCKS {
                    return None;
                }

                blocks.push(Block {
                    resources: r,
                    rows: Vec::new(),
                    demand: 0,
                });
            }
            blocks[i].rows.push(Row {
                items: mask & binary,
                need,
            });
            blocks[i].demand += need;
        }

        let mut free = all & binary;

        if free == 0 || resources == 0 || first == 0 {
            return None;
        }
        for pure in [true, false] {
            let mut degrees = [0u32; 64];
            let mut required = 0;

            for &(mask, need) in rows {
                if !pure || mask & !binary == 0 {
                    required += need;

                    for col in bits(mask) {
                        degrees[col.trailing_zeros() as usize] += 1;
                    }
                }
            }
            let degree = degrees.into_iter().max()?;

            if pure {
                first = first.max(required.div_ceil(unit * degree));
                start = start.max(first * unit);
            } else {
                // A divisible allocation need not cost a whole tick.
                start = start.max(required / degree);
            }
        }

        // Equal numbers of hits in every block make the aggregate
        // shortfall invariant under exchanges inside a group.
        let mut groups = Vec::new();

        while free != 0 {
            if groups.len() >= GROUPS {
                return None;
            }

            let lead = free.isolate_lowest_one();
            let mut items = 0;

            for column in bits(free) {
                if blocks.iter().all(|b| b.count(lead) == b.count(column)) {
                    items |= column;
                }
            }

            if items.count_ones() as usize > GROUP_WIDTH {
                return None;
            }
            groups.push(Group {
                items,
                pairs: Vec::new(),
            });
            free &= !items;
        }

        groups.sort_unstable_by_key(|g| g.items.count_ones());

        let mut disjoint = Vec::new();

        for (i, b) in blocks.iter().enumerate() {
            if b.resources == 0 {
                continue;
            }
            for (j, other) in blocks[..i].iter().enumerate() {
                if other.resources != 0 && b.resources & other.resources == 0 {
                    disjoint.push((j, i));
                }
            }

            for (j, &a) in b.rows.iter().enumerate() {
                for &e in &b.rows[..=j] {
                    let mut changes = groups.iter().enumerate().filter(|(_, group)| {
                        let m = group.items;
                        // All columns contribute zero, one or two to the pair.
                        (a.items | e.items) & m != 0
                            && (a.items ^ e.items) & m != m
                            && (a.items & e.items) & m != m
                    });

                    if let Some((g, _)) = changes.next()
                        && changes.next().is_none()
                    {
                        groups[g].pairs.push(Pair {
                            first: a.items,
                            second: e.items,
                            need: a.need + e.need,
                            block: i,
                        });
                    }
                }
            }
        }

        Some(Self {
            unit,
            blocks,
            groups,
            disjoint,
            resources,
            first,
            start,
        })
    }
}

struct Work<'a> {
    left: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Work<'_> {
    fn spend(&mut self, n: usize) -> Option<()> {
        let was = self.left;
        self.left = was.checked_sub(n)?;
        (was / 32768 == self.left / 32768 || !(self.stop)()).then_some(())
    }
}

type Needs = [u32; BLOCKS];

#[derive(Default, Debug, Clone, Copy)]
struct Plan {
    selected: u64,
    half: u64,
}

struct Search<'a> {
    cover: &'a Cover,
    work: Work<'a>,
    options: Vec<Vec<u64>>,
    filtered: Vec<Vec<u64>>,
    allocations: Vec<(u32, u64, u64)>,
    possible: bool,
    solution: Option<Plan>,
}

impl Cover {
    // Disjoint supports have to pay both shortfalls. Overlapping
    // supports can supply two rows with the same divisible allocation.
    fn within(&self, need: &Needs, limit: u32) -> bool {
        self.disjoint
            .iter()
            .all(|&(i, j)| need[i] + need[j] <= limit)
    }

    fn demands(&self, selection: u64, limit: u32, complete: bool) -> Option<Needs> {
        let mut need = [0; BLOCKS];

        for (i, b) in self.blocks.iter().enumerate() {
            let d = if complete {
                b.rows
                    .iter()
                    .map(|r| r.missing(selection, self.unit))
                    .max()?
            } else {
                b.demand
                    .saturating_sub(self.unit * b.count(selection))
                    .div_ceil(b.rows.len() as u32)
            };

            if d > limit || d > self.unit * b.resources.count_ones() {
                return None;
            }
            need[i] = d;
        }
        self.within(&need, limit).then_some(need)
    }

    fn search(&self, stop: &dyn Fn() -> bool) -> Option<Plan> {
        let mut search = Search {
            cover: self,
            work: Work {
                left: 100_000_000,
                stop,
            },
            options: (0..self.groups.len()).map(|_| Vec::new()).collect(),
            filtered: (0..self.groups.len()).map(|_| Vec::new()).collect(),
            allocations: Vec::new(),
            possible: false,
            solution: None,
        };

        // Measure prices in ticks (one or two per whole item). If a
        // solution costs less than t+1 ticks, every integer lower bound
        // on its divisible spending is at most t minus its binary cost.
        // Advance only after ruling out every such assignment. At level
        // t a witness costing exactly t therefore proves optimality.
        for t in self.start..=self.start + 4 * self.unit {
            for k in self.first..=t / self.unit {
                search.counts(0, 0, k, t - self.unit * k)?;

                if search.solution.is_some() {
                    return search.solution;
                }
            }
            if search.possible {
                return None;
            }
        }
        None
    }
}

// Enumerate k-subsets of an arbitrary column mask from high to low.
// Advance the omitted columns in ascending order. Move their lowest
// movable bit up by one slot, packing any lower bits at the bottom.
fn choices(items: u64, count: u32) -> impl Iterator<Item = u64> {
    let mut low = [0u64; GROUP_WIDTH + 1];

    for (i, b) in bits(items).enumerate() {
        low[i + 1] = low[i] | b;
    }
    let mut skip = Some(low[(items.count_ones() - count) as usize]);
    std::iter::from_fn(move || {
        let omitted = skip?;
        // The negation masks out positions below the lowest omitted bit.
        let pivot = (items & !omitted & omitted.wrapping_neg()).isolate_lowest_one();
        skip = (pivot != 0).then(|| {
            let below = pivot - 1;
            let left = (omitted & below).count_ones() - 1;
            (omitted & !below) | pivot | low[left as usize]
        });
        Some(items ^ omitted)
    })
}

impl Search<'_> {
    // The first k members of each group stand for all k-subsets.
    // Replace those representatives when testing individual rows.
    fn counts(&mut self, i: usize, base: u64, count: u32, limit: u32) -> Option<()> {
        if i == self.cover.groups.len() {
            if count == 0 {
                self.profile(base, limit)?;
            }
            return Some(());
        }
        let mut free = self.cover.groups[i].items;
        self.work.spend(1)?;

        let mut base = base;

        for left in (0..=count).rev() {
            self.counts(i + 1, base, left, limit)?;

            if self.solution.is_some() || free == 0 {
                break;
            }
            base |= free.isolate_lowest_one();
            free ^= free.isolate_lowest_one();
        }
        Some(())
    }

    fn profile(&mut self, base: u64, limit: u32) -> Option<()> {
        let c = self.cover;
        self.work.spend(c.blocks.len())?;
        let Some(need) = c.demands(base, limit, false) else {
            return Some(());
        };

        let mut size = 1usize;

        for (g, list) in c.groups.iter().zip(&mut self.options) {
            let count = (base & g.items).count_ones();

            list.clear();

            if count == 0 || count == g.items.count_ones() {
                list.push(base & g.items);
                continue;
            }

            // Other groups are represented by arbitrary members of the
            // chosen cardinality. Each retained pair sees their exact sum.
            let fixed = base & !g.items;

            for choice in choices(g.items, count) {
                self.work.spend(g.pairs.len() + 1)?;

                let mut required = need;
                let fits = g.pairs.iter().all(|p| {
                    let d = p.minimum(fixed | choice, c.unit);
                    let i = p.block;
                    required[i] = required[i].max(d);
                    d <= limit && d <= c.unit * c.blocks[i].resources.count_ones()
                });

                if fits && c.within(&required, limit) {
                    list.push(choice);
                }
            }

            if list.is_empty() {
                return Some(());
            }
            size = size.saturating_mul(list.len());
        }

        // Exhaust small Cartesian products. For larger ones keep the
        // price level open even if the subsequent construction fails.
        if size <= 4096 {
            self.work.spend(size * 64)?;
            let probe = |x| c.demands(x, limit, true).is_some();
            let Some(x) = Self::combine(&self.options, 0, &mut size, &probe) else {
                return Some(());
            };

            if limit == 0 {
                self.solution = Some(Plan {
                    selected: x,
                    half: 0,
                });
                return Some(());
            }
        }

        self.possible = true;
        self.witness(base, limit, &need)
    }

    fn combine(
        lists: &[Vec<u64>],
        x: u64,
        left: &mut usize,
        test: &impl Fn(u64) -> bool,
    ) -> Option<u64> {
        if let Some((list, rest)) = lists.split_first() {
            for &a in list {
                if *left == 0 {
                    break;
                }
                if let Some(hit) = Self::combine(rest, x | a, left, test) {
                    return Some(hit);
                }
            }
            return None;
        }

        *left -= 1;
        test(x).then_some(x)
    }

    fn distribute(
        &mut self,
        free: u64,
        left: u32,
        full: u64,
        half: u64,
        need: &Needs,
    ) -> Option<()> {
        if left == 0 {
            self.work.spend(self.cover.blocks.len())?;

            let mut score = 0;

            for (b, &d) in self.cover.blocks.iter().zip(need) {
                let v = b.supplied(full, half, self.cover.unit);

                if v < d {
                    return Some(());
                }
                score += u32::from(v > 0);
            }
            self.allocations.push((score, full, half));
        } else if left <= 2 * free.count_ones() {
            let b = free.isolate_lowest_one();
            let rest = free ^ b;

            if left >= 2 {
                self.distribute(rest, left - 2, full | b, half, need)?;
            }
            self.distribute(rest, left - 1, full, half | b, need)?;
            self.distribute(rest, left, full, half, need)?;
        }
        Some(())
    }

    // Half units are only a way to find witnesses. The necessary
    // conditions above hold for all real resource amounts in [0,1].
    fn witness(&mut self, base: u64, limit: u32, need: &Needs) -> Option<()> {
        let c = self.cover;

        if limit > 3 * c.unit || c.resources.count_ones() > 16 {
            return Some(());
        }

        self.allocations.clear();
        self.distribute(c.resources, 2 * limit / c.unit, 0, 0, need)?;
        self.allocations
            .sort_unstable_by_key(|r| std::cmp::Reverse(r.0));

        'trial: for &(_, full, half) in self.allocations.iter().take(32) {
            let mut supply = [0u32; BLOCKS];

            for (a, b) in supply.iter_mut().zip(&c.blocks) {
                *a = b.supplied(full, half, c.unit);
            }

            let mut size = 1usize;

            for ((g, list), kept) in c.groups.iter().zip(&self.options).zip(&mut self.filtered) {
                let fixed = base & !g.items;

                kept.clear();
                self.work.spend(list.len() * (g.pairs.len() + 1))?;

                for &option in list {
                    if g.pairs
                        .iter()
                        .all(|p| p.minimum(fixed | option, c.unit) <= supply[p.block])
                    {
                        kept.push(option);
                    }
                }

                if kept.is_empty() {
                    continue 'trial;
                }
                size = size.saturating_mul(kept.len());
            }

            self.filtered.sort_unstable_by_key(|l| l.len());
            let mut left = size.min(4096);
            self.work.spend(left * 64)?;
            let fits = |x| {
                c.blocks
                    .iter()
                    .zip(&supply)
                    .all(|(b, &v)| b.rows.iter().all(|r| r.missing(x, c.unit) <= v))
            };

            if let Some(x) = Self::combine(&self.filtered, 0, &mut left, &fits) {
                self.solution = Some(Plan {
                    selected: x | full,
                    half,
                });
                break;
            }
        }
        Some(())
    }
}

#[cfg(test)]
mod tests;
