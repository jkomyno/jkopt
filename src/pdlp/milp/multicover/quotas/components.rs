//! After fixing the binary columns, a component with at most three
//! divisible resources has only singleton, pair and total requirements.
//! For a given total each pair is an upper bound on the opposite value.
//! For larger components, seek a feasible point and a matching price.

use super::{Work, bits};

struct Component {
    columns: [u64; 3],
    capacity: [u32; 3],
    need: [u32; 8],
    point: [u32; 3],
}

impl Component {
    fn new(mask: u64) -> Self {
        let mut columns = [0; 3];
        for (slot, bit) in columns.iter_mut().zip(bits(mask)) {
            *slot = bit;
        }
        Self {
            columns,
            capacity: columns.map(|b| if b == 0 { 0 } else { 4 }),
            need: [0; 8],
            point: [0; 3],
        }
    }

    fn subset(&self, mask: u64) -> usize {
        self.columns
            .iter()
            .enumerate()
            .fold(0, |s, (i, &b)| s | (usize::from(mask & b != 0) << i))
    }

    // Write l_i for the singleton and p_i for the opposite pair.
    // Total t is feasible iff the intervals [l_i, min(u_i,t-p_i)]
    // are nonempty and their sum contains t. Expand the upper sum
    // over all subsets of the three pair bounds. A single pair just
    // requires p_i <= u_j+u_k, already checked during branching.
    fn minimum(&mut self) -> u32 {
        let low = [self.need[1], self.need[2], self.need[4]];
        let pair = [self.need[6], self.need[5], self.need[3]];
        let sum = pair.iter().sum::<u32>();
        // Demands in quarter units are even, including after any
        // integral contributions. The three-pair bound is exact.
        let mut t = self.need[7].max(sum / 2).max(low.iter().sum());
        for i in 0..3 {
            t = t
                .max(low[i] + pair[i])
                .max((sum - pair[i]).saturating_sub(self.capacity[i]));
        }

        let mut left = t - low.iter().sum::<u32>();
        for i in 0..3 {
            let upper = self.capacity[i].min(t - pair[i]);
            let more = left.min(upper - low[i]);
            self.point[i] = low[i] + more;
            left -= more;
        }
        debug_assert_eq!(left, 0);
        t
    }
}

struct Row {
    items: u64,
    group: usize,
    subset: usize,
    need: u32,
    mandatory: u32,
}

#[derive(Default, Clone, Copy)]
struct Shortfall {
    amount: u32,
    columns: u64,
}

impl Shortfall {
    fn total(&self, amount: u32, columns: u64) -> u32 {
        self.amount + amount.saturating_sub(4 * (self.columns & columns).count_ones())
    }
}

struct Search<'a> {
    resources: u64,
    rows: Vec<Row>,
    components: Vec<Component>,
    best: u32,
    unresolved: u32,
    active: Vec<Shortfall>,
    point: Vec<f64>,
    work: Work<'a>,
}

impl Search<'_> {
    // Price up to three unmet rows at a time. At unit prices subtract
    // one capacity for every repeated occurrence. At half prices the
    // only excess is from a resource present in all three rows.
    fn overlapping(&mut self, chosen: u64, cost: u32, mut lower: u32) -> Option<()> {
        let active = &self.active;
        let m = active.len();
        self.work.spend(m * m * m / 6 + m * m + 1)?;
        for (i, r) in active.iter().enumerate() {
            for (j, a) in active[..i].iter().enumerate() {
                let twice = r.columns & a.columns;
                let either = r.columns | a.columns;
                let both = r.amount + a.amount;
                lower = lower.max(r.total(a.amount, a.columns));
                for b in &active[..j] {
                    let sum = both + b.amount;
                    let excess = 4 * (twice & b.columns).count_ones();
                    let overlap = 4 * (twice.count_ones() + (either & b.columns).count_ones());
                    lower = lower
                        .max(sum.saturating_sub(excess) / 2)
                        .max(sum.saturating_sub(overlap));
                }
            }
            if lower + cost >= self.best {
                return Some(());
            }
        }
        // The grid below only proposes an upper bound. Even if no
        // witness is found, retain the lower bound for this assignment.
        // Another assignment may subsequently meet or improve it.
        self.unresolved = self.unresolved.min(cost + lower);
        let unit = if lower.is_multiple_of(2) { 2 } else { 1 };
        let active = &mut self.active;
        let mut x = [0u32; 64];
        let mut price = cost;
        while price < self.best {
            self.work.spend(active.len() * 8 + 1)?;
            let mut degrees = [0u32; 64];
            let mut available = 0;
            for r in active.iter() {
                if r.amount > 0 {
                    debug_assert_ne!(r.columns, 0);
                    available |= r.columns;
                    for b in bits(r.columns) {
                        degrees[b.trailing_zeros() as usize] += r.amount;
                    }
                }
            }
            if available == 0 {
                self.best = price;
                for (j, v) in self.point.iter_mut().enumerate() {
                    *v = f64::from(chosen & (1 << j) != 0) + 0.25 * f64::from(x[j]);
                }
                return Some(());
            }
            let b = bits(available).max_by_key(|&b| degrees[b.trailing_zeros() as usize])?;
            let j = b.trailing_zeros() as usize;
            price += unit;
            x[j] += unit;
            for r in active.iter_mut() {
                if r.columns & b != 0 {
                    r.amount = r.amount.saturating_sub(unit);
                    if x[j] == 4 {
                        r.columns ^= b;
                    }
                }
            }
        }
        Some(())
    }

    fn visit(&mut self, chosen: u64, mut free: u64) -> Option<()> {
        self.work.spend(self.rows.len() + 1)?;
        let cost = 4 * chosen.count_ones();
        if cost >= self.best {
            return Some(());
        }
        for c in &mut self.components {
            c.need.fill(0);
        }

        self.active.clear();
        let mut max_need = 0;
        let mut first = Shortfall::default();
        let mut second = Shortfall::default();
        let mut useful = 0;
        let mut forced = 0;
        let mut width = u32::MAX;
        for r in &self.rows {
            let fixed = (chosen & r.items).count_ones();
            let short = r.need.saturating_sub(4 * fixed);
            // Charge a pair of rows for the sum of their shortfalls,
            // less at most one unit for each remaining common column.
            // Compare against the two largest earlier shortfalls.
            let a = first.total(short, r.items);
            let b = second.total(short, r.items);
            let due = short.max(a).max(b);
            if cost + due >= self.best {
                return Some(());
            }
            max_need = max_need.max(due);

            // A switch outside the priced rows costs a full extra unit.
            if cost + due + 4 >= self.best {
                free &= r.items
                    | if due == short {
                        0
                    } else if due == a {
                        first.columns
                    } else {
                        second.columns
                    };
            }
            let current = Shortfall {
                amount: short,
                columns: r.items & (self.resources | free),
            };
            if short > first.amount {
                second = first;
                first = current;
            } else if short > second.amount {
                second = current;
            }
            if fixed < r.mandatory {
                let add = r.mandatory - fixed;
                let choices = r.items & free;
                let n = choices.count_ones();
                if n < add || cost + 4 * add >= self.best {
                    return Some(());
                }
                if n - add + 1 < width {
                    forced = choices;
                    width = n - add + 1;
                }
            } else if forced == 0 && short > 0 {
                if self.components.is_empty() {
                    self.active.push(Shortfall {
                        amount: short,
                        columns: r.items & self.resources,
                    });
                } else {
                    let need = &mut self.components[r.group].need[r.subset];
                    *need = (*need).max(short);
                }
                useful |= r.items;
            }
        }

        if forced == 0 {
            if self.components.is_empty() {
                self.overlapping(chosen, cost, max_need)?;
            } else {
                let price = cost
                    + self
                        .components
                        .iter_mut()
                        .map(Component::minimum)
                        .sum::<u32>();
                if price < self.best {
                    self.best = price;
                    self.point.fill(0.);
                    for b in bits(chosen) {
                        self.point[b.trailing_zeros() as usize] = 1.;
                    }
                    for c in &self.components {
                        for (&b, &v) in c.columns.iter().zip(&c.point) {
                            if b != 0 {
                                self.point[b.trailing_zeros() as usize] = f64::from(v) / 4.;
                            }
                        }
                    }
                }
            }
            // Only switches touching a positive shortfall can reduce
            // this allocation. Every extra switch costs four quarters.
            forced = useful & free;
            width = forced.count_ones();
        }

        if cost + first.amount + 4 >= self.best {
            free &= first.columns;
        }
        if cost + second.amount + 4 >= self.best {
            free &= second.columns;
        }
        let lead = first.columns;
        forced &= free;
        // Branch on the first additional switch in the chosen row.
        // Leave enough later columns to meet its mandatory count.
        for bit in bits(forced & lead)
            .chain(bits(forced & !lead))
            .take(width as usize)
        {
            if cost + max_need.max(4) >= self.best {
                break;
            }
            free ^= bit;
            self.visit(chosen | bit, free)?;
        }
        Some(())
    }
}

pub(super) fn solve(
    rows: &[(u64, u32)],
    binary: u64,
    n: usize,
    stop: &dyn Fn() -> bool,
) -> Option<Vec<f64>> {
    let mut support = Vec::<u64>::new();
    for &(mask, _) in rows {
        let mut s = mask & !binary;
        if s == 0 {
            continue;
        }
        support.retain(|&other| {
            if s & other == 0 {
                return true;
            }
            s |= other;
            false
        });
        if s.count_ones() > 3 {
            // For a large connected cover, prefer the block counts to
            // branching on individual switches and repricing triples.
            if binary.count_ones() > 32 {
                return None;
            }
            support.clear();
            break;
        }
        support.push(s);
    }

    let components = support
        .iter()
        .copied()
        .map(Component::new)
        .collect::<Vec<_>>();
    let mut clauses = Vec::with_capacity(rows.len());
    for &(mask, half) in rows {
        let divisible = mask & !binary;
        let (group, subset) = if divisible == 0 || components.is_empty() {
            (0, 0)
        } else {
            let g = support.iter().position(|&s| s & divisible != 0)?;
            (g, components[g].subset(divisible))
        };
        clauses.push(Row {
            items: mask,
            group,
            subset,
            need: half * 2,
            mandatory: half.div_ceil(2).saturating_sub(divisible.count_ones()),
        });
    }
    clauses.sort_unstable_by_key(|r| std::cmp::Reverse(r.need));
    let mut search = Search {
        resources: !binary,
        rows: clauses,
        components,
        best: u32::MAX,
        unresolved: u32::MAX,
        active: Vec::with_capacity(if support.is_empty() { rows.len() } else { 0 }),
        point: vec![0.; n],
        work: Work {
            left: 2_000_000,
            stop,
        },
    };
    search.visit(0, binary)?;
    (search.best <= search.unresolved && search.best < u32::MAX && !stop()).then_some(search.point)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn every_three_resource_face_matches_exhaustive_quarter_allocations() {
        let mut c = Component::new(0b111);
        let mut count = 0;
        for mut code in 0..(27 * 125 * 7) {
            for (i, need) in c.need.iter_mut().enumerate().skip(1) {
                let radix = 2 * i.count_ones() + 1;
                *need = 2 * (code % radix);
                code /= radix;
            }
            let mut best = 12;
            for x in 0..=4 {
                for y in 0..=4 {
                    for z in 0..=4 {
                        let amount = [0, x, y, x + y, z, x + z, y + z, x + y + z];
                        if amount.iter().zip(c.need).all(|(&have, want)| have >= want) {
                            best = best.min(x + y + z);
                        }
                    }
                }
            }
            assert_eq!(c.minimum(), best);
            let [x, y, z] = c.point;
            assert!(x <= 4 && y <= 4 && z <= 4);
            assert_eq!(x + y + z, best);
            let amount = [0, x, y, x + y, z, x + z, y + z, x + y + z];
            assert!(amount.iter().zip(c.need).all(|(&have, want)| have >= want));
            count += 1;
        }
        assert_eq!(count, 23625);
    }
}
