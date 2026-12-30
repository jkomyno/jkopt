//! Replace short binary inequalities by minimal forbidden assignments.
//! Each assignment only joins its own columns in the interaction graph.
//! Longer rows remain intact and use ordinary activity checks.

use super::{Prefix, Problem, Step, WIDTH, bits};

const LOWER: u8 = 16;
const LAST: u16 = 1 << WIDTH;

// An upper bound becomes a knapsack after reversing its negative
// coefficients. Its minimal covers are exactly the minimal partial
// assignments that violate it. The lower bound works symmetrically.
fn covers(v: &[f64], lo: f64, hi: f64) -> Option<u32> {
    // One bit per subset, 16 bits per side.
    if v.len() > 4 {
        return None;
    }

    let mut pos = 0.;
    let mut neg = 0.;
    let mut smallest = f64::INFINITY;

    for &a in v {
        pos += a.max(0.);
        neg += a.min(0.);
        smallest = smallest.min(a.abs());
    }
    let top = hi.floor() - neg;
    let low = pos - lo.ceil();

    if top < 0. || low < 0. {
        return None;
    }

    let width = pos - neg;
    let end = 1usize << v.len();

    if low.min(top) >= width - smallest {
        let full = 1u32 << (end - 1);
        return Some((u32::from(top < width) * full) | ((u32::from(low < width) * full) << 16));
    }

    // Excluding the smallest weight gives the largest proper subset.
    // A cover is minimal exactly when that subset is within capacity.
    let mut codes = 0;

    for part in 1..end {
        let mut sum = 0.;
        let mut min = f64::INFINITY;
        let mut rest = part;

        while rest != 0 {
            let a = v[rest.trailing_zeros() as usize].abs();
            min = min.min(a);
            sum += a;
            rest &= rest - 1;
        }
        if sum > top && sum - min <= top {
            codes |= 1 << part;
        }
        if sum > low && sum - min <= low {
            codes |= 1 << (part + 16);
        }
    }
    Some(codes)
}

// Zero denotes the unmodified row. In every other code the low four
// bits name a minimal cover and LOWER selects the reversed inequality.
pub(super) struct Closing {
    pub(super) id: u16,
    at: u8,
    part: u8,
}

impl Closing {
    pub(super) fn whole(id: u16) -> Self {
        Self { id, at: 0, part: 0 }
    }

    fn positions(&self) -> impl Iterator<Item = usize> {
        bits(u128::from(self.part & (LOWER - 1)))
    }

    fn rule(self, p: &Problem, order: &[usize], steps: &[Step]) -> Rule {
        if self.part == 0 {
            return Rule {
                mask: 0,
                bad: self.id,
            };
        }
        let (cols, vs) = p.constraints().row(usize::from(self.id));
        let mut r = Rule { mask: 0, bad: 0 };

        for k in self.positions() {
            let pos = order[cols[k] as usize];
            let bit = if pos == self.at as usize {
                LAST
            } else {
                steps[pos].bit
            };

            debug_assert_ne!(bit, 0);
            r.mask |= bit;

            if (vs[k] > 0.) == (self.part < LOWER) {
                r.bad |= bit;
            }
        }

        r
    }
}

pub(super) fn include(p: &Problem, i: usize, adj: &mut [u128], local: &mut Vec<Closing>) {
    let (cols, vs) = p.constraints().row(i);
    let b = p.row_bounds();
    let mut connect = |mask: u128, row: Closing| {
        for j in bits(mask) {
            adj[j] |= mask ^ (1u128 << j);
        }

        local.push(row);
    };

    if let Some(codes) = covers(vs, b.lower()[i], b.upper()[i]) {
        for part in bits(u128::from(codes)) {
            let row = Closing {
                part: part as u8,
                ..Closing::whole(i as u16)
            };
            let mask = row.positions().fold(0u128, |m, k| m | (1u128 << cols[k]));
            connect(mask, row);
        }
    } else {
        let mask = cols.iter().fold(0u128, |m, &j| m | (1u128 << j));
        connect(mask, Closing::whole(i as u16));
    }
}

pub(super) fn schedule(
    p: &Problem,
    local: &mut [Closing],
    order: &[usize],
    steps: &mut [Step],
) -> Option<()> {
    for row in &mut *local {
        let (cols, _) = p.constraints().row(usize::from(row.id));
        let at = if row.part == 0 {
            cols.iter().map(|&j| order[j as usize]).max()?
        } else {
            row.positions().map(|k| order[cols[k] as usize]).max()?
        };
        row.at = at as u8;
        // At most 2048 source rows, each yielding at most 30 nonempty
        // subsets across both sides.
        steps[at].closing += 1;
    }

    local.sort_unstable_by_key(|row| row.at);
    Some(())
}

// A mask includes the new bit LAST and the earlier choices needed at
// this step. With a zero mask the second word holds a source row id.
pub(super) struct Rule {
    mask: u16,
    bad: u16,
}

pub(super) fn compile(
    p: &Problem,
    local: Vec<Closing>,
    order: &[usize],
    steps: &[Step],
) -> Vec<Rule> {
    local.into_iter().map(|r| r.rule(p, order, steps)).collect()
}

impl Rule {
    // Bit 0 allows skipping this choice, bit 1 allows taking it.
    fn options(&self, p: &Problem, j: usize, prefix: &Prefix) -> u8 {
        if self.mask != 0 {
            let pattern = prefix.active & self.mask;
            return u8::from(pattern != self.bad) + 2 * u8::from((pattern | LAST) != self.bad);
        }
        let i = usize::from(self.bad);
        let bounds = p.row_bounds();
        let (cols, vs) = p.constraints().row(i);
        let mut sum = 0.;
        let mut last = 0.;

        for (&k, &v) in cols.iter().zip(vs) {
            if k as usize == j {
                last = v;
            } else if prefix.assignment[k as usize / 64] & (1u64 << (k % 64)) != 0 {
                sum += v;
            }
        }

        let allowed = bounds.lower()[i]..=bounds.upper()[i];
        u8::from(allowed.contains(&sum)) + 2 * u8::from(allowed.contains(&(sum + last)))
    }
}

pub(super) fn choices(p: &Problem, rows: &[Rule], j: usize, prefix: &Prefix) -> u8 {
    let mut allow = 3;

    for row in rows {
        allow &= row.options(p, j, prefix);

        if allow == 0 {
            break;
        }
    }
    allow
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn short_conflicts_and_whole_rows_match_all_masks() {
        for n in 1..=6 {
            for signs in 0..1 << n {
                let weights: Vec<_> = (0..n)
                    .map(|k| {
                        let a = ((3 * k + signs) % 5 + 1) as f64;

                        if signs & (1 << k) == 0 { a } else { -a }
                    })
                    .collect();

                for (lo, hi) in [
                    (-2.25, 4.125),
                    (0., 0.),
                    (0.75, f64::INFINITY),
                    (f64::NEG_INFINITY, -1.25),
                    (-50., 50.),
                    (50., 70.),
                ] {
                    let p = Problem::minimize(
                        vec![0.; n],
                        Csr::from_triplets(
                            1,
                            n,
                            weights.iter().enumerate().map(|(k, &v)| (0, k, v)),
                        )
                        .unwrap(),
                        Bounds::new(vec![lo], vec![hi]).unwrap(),
                        Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
                    )
                    .unwrap();

                    let mut adj = vec![0; n];
                    let mut local = Vec::new();
                    include(&p, 0, &mut adj, &mut local);
                    let mut steps = vec![Step::default(); n];
                    super::super::plan(&adj, &mut steps).unwrap();
                    let mut order = vec![0; n];

                    for (k, step) in steps.iter().enumerate() {
                        order[step.column as usize] = k;
                    }
                    schedule(&p, &mut local, &order, &mut steps).unwrap();
                    let rules = compile(&p, local, &order, &steps);

                    for mask in 0u64..1 << n {
                        let mut prefix = Prefix::default();
                        let mut rows = rules.as_slice();
                        let mut valid = true;

                        for step in &steps {
                            let j = step.column as usize;
                            let (here, rest) = rows.split_at(usize::from(step.closing));
                            rows = rest;
                            let take = mask >> j & 1;
                            valid &= choices(&p, here, j, &prefix) & (1 << take) != 0;
                            prefix.active =
                                (prefix.active & step.keep) | if take != 0 { step.bit } else { 0 };

                            prefix.assignment[0] |= take << j;
                        }
                        assert!(rows.is_empty());
                        let sum = weights
                            .iter()
                            .enumerate()
                            .filter(|(k, _)| mask >> k & 1 != 0)
                            .map(|(_, a)| *a)
                            .sum::<f64>();
                        assert_eq!(
                            valid,
                            (lo..=hi).contains(&sum),
                            "{weights:?} [{lo},{hi}] at {mask}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn implications_require_no_edge_between_the_dependents() {
        // x + y <= 3 z is equivalent to x <= z, y <= z.
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.), (0, 2, -3.)]).unwrap(),
            Bounds::at_most(vec![0.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();

        let mut adj = [0; 3];
        let mut local = Vec::new();
        include(&p, 0, &mut adj, &mut local);
        assert_eq!(adj, [4, 4, 3]);
        assert_eq!(local.len(), 2);
    }
}
