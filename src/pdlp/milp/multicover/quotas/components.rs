//! After fixing the binary columns, a component with at most three
//! divisible resources has only singleton, pair and total requirements.
//! For a given total each pair is an upper bound on the opposite value.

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

struct Search<'a> {
    rows: Vec<Row>,
    components: Vec<Component>,
    best: u32,
    point: Vec<f64>,
    work: Work<'a>,
}

impl Search<'_> {
    fn visit(&mut self, chosen: u64, mut free: u64) -> Option<()> {
        self.work.spend(self.rows.len() + 1)?;
        let cost = 4 * chosen.count_ones();
        if cost >= self.best {
            return Some(());
        }
        for c in &mut self.components {
            c.need.fill(0);
        }

        let mut useful = 0;
        let mut forced = 0;
        let mut width = u32::MAX;
        for r in &self.rows {
            let fixed = (chosen & r.items).count_ones();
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
            } else if forced == 0 && 4 * fixed < r.need {
                let need = &mut self.components[r.group].need[r.subset];
                *need = (*need).max(r.need - 4 * fixed);
                useful |= r.items;
            }
        }

        if forced == 0 {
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
            // Only switches touching a positive shortfall can reduce
            // this allocation. Every extra switch costs four quarters.
            forced = useful & free;
            width = forced.count_ones();
        }

        // Branch on the first additional switch in the chosen row.
        // Leave enough later columns to meet its mandatory count.
        for bit in bits(forced).take(width as usize) {
            if cost + 4 >= self.best {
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
            return None;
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
        let (group, subset) = if divisible == 0 {
            (0, 0)
        } else {
            let g = support.iter().position(|&s| s & divisible != 0)?;
            (g, components[g].subset(divisible))
        };
        clauses.push(Row {
            items: mask & binary,
            group,
            subset,
            need: half * 2,
            mandatory: half.div_ceil(2).saturating_sub(divisible.count_ones()),
        });
    }
    let mut search = Search {
        rows: clauses,
        components,
        best: u32::MAX,
        point: vec![0.; n],
        work: Work {
            left: 2_000_000,
            stop,
        },
    };
    search.visit(0, binary)?;
    (search.best < u32::MAX && !stop()).then_some(search.point)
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
